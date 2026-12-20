#!/usr/bin/env python3
"""
Per-glitch mass displacement, coherence, and Penrose-style self-energy E_G.

Reads the output of crust_vorticity_rd.py (run with --snap-every ~2) and,
for each detected glitch, compares the fields just before and just after it.

Why vortex cores carry the displaced mass
-----------------------------------------
The model superfluid is incompressible, and its glitch flow is mostly
azimuthal, so the bulk mass density barely changes in a glitch: a literal
E_G of the bulk fluid is ~0.  What does relocate is the vortex lines.  Each
vortex has a core of radius ~xi in which the superfluid density is depleted,
i.e. a line mass deficit  lambda = rho_n * pi * xi^2  per unit length.
Moving vortices therefore moves real mass deficits:

    Delta rho(x) = -lambda * Delta n_v(x),     n_v = omega / kappa

and the Penrose / Diosi gravitational self-energy of the difference between
the pre- and post-glitch mass distributions is

    E_G = G * Int Int  Delta rho(x) Delta rho(y) / |x - y|  d^3x d^3y,
    tau = hbar / E_G.

The vortex lines are straight along z with length L (crust thickness), so the
3D integral is done with the exact kernel for two parallel segments.

Important caveats
-----------------
* This is an *analogy metric*.  In Orch-OR, E_G is between two branches of a
  quantum superposition; here it is between two classical states (before and
  after the glitch).  Computing it does not imply that the glitch is an
  objective-reduction event.
* The model is dimensionless, and its spin-down rate and diffusivities are not
  Vela's.  The physical scale (patch radius R, crust thickness L, density,
  core radius, rotation rate) is set by the command-line options below, and
  E_G depends strongly on it (roughly as R^4).

Metrics for each glitch
-----------------------
  size         -Delta Omega_s / Omega_s
  f_unpinned   fraction of all vortices that unpinned during the glitch
  f_moved      (1/2) Int |Delta omega| dA / Int omega dA   (net relocated)
  A_part       area participation (Int|Dw|)^2 / (pi Int Dw^2);  1 = uniform
  C_J          angular-momentum coherence |Int r Du_phi| / Int r |Du_phi|;
               1 = every fluid element moves in the same sense
  E_G, tau     Penrose self-energy and hbar / E_G for the physical scaling

Usage:
    python scripts/glitch_mass_displacement.py default regime1 \
        [--R 100 --L 1000 --rho 1e17 --xi 10e-15 --Omega 70.34]
    # the conventions of the paper: 1% core depletion, Penrose's factor 1/2, Vela's 2016 amplitude
    python scripts/glitch_mass_displacement.py default --R 12000 --f-core 1e-2 --penrose --amp 1e-4
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from crust_vorticity_rd import GlitchModel, Params  # noqa: E402

G = 6.674e-11
HBAR = 1.0546e-34
H = 6.626e-34
M_N = 1.675e-27
KAPPA = H / (2 * M_N)            # quantum of circulation for Cooper pairs [m^2/s]
TAU_ORCH = 0.025                 # Orch-OR reference: 40 Hz gamma, ~25 ms


# --------------------------------------------------------------------------
def coarsen(q, fr, fp):
    nr, nphi = q.shape
    return q.reshape(nr // fr, fr, nphi // fp, fp).sum(axis=(1, 3))


def line_kernel(s, L):
    """Int Int dz dz' / |x-y| for two parallel segments of length L, separation s."""
    return 2.0 * (L * np.arcsinh(L / s) - np.sqrt(L**2 + s**2) + s)


class EGCalculator:
    """E_G for a coarse-grained vortex-number change on the model grid."""

    def __init__(self, g, R, L, fr=2, fp=4):
        self.fr, self.fp = fr, fp
        nrc, npc = g.nr // fr, g.nphi // fp
        rc = (np.arange(nrc) + 0.5) * fr * g.dr * R
        pc = (np.arange(npc) + 0.5) * fp * g.dphi
        Rc, Pc = np.meshgrid(rc, pc, indexing="ij")
        x, y = (Rc * np.cos(Pc)).ravel(), (Rc * np.sin(Pc)).ravel()
        area = (rc * fr * g.dr * R * fp * g.dphi)[:, None] * np.ones((1, npc))
        s = np.hypot(x[:, None] - x[None, :], y[:, None] - y[None, :])
        # self-term: mean separation inside a cell of area A is ~0.5 sqrt(A)
        np.fill_diagonal(s, 0.5 * np.sqrt(area.ravel()))
        self.K = line_kernel(s, L) / L**2           # per (mass_i * mass_j)

    def __call__(self, dN_cells, line_mass_total):
        """dN_cells: change in vortex count per fine cell; returns E_G [J]."""
        M = coarsen(dN_cells, self.fr, self.fp).ravel() * line_mass_total
        return G * M @ self.K @ M


# --------------------------------------------------------------------------
def analyse(run_tag, results, phys):
    d = np.load(Path(results) / f"glitch_rd_{run_tag}.npz")
    meta = json.load(open(Path(results) / f"glitch_rd_{run_tag}.json"))
    p = Params(**meta["params"])
    model = GlitchModel(p)
    g = model.g
    A = g.area[:, None] * np.ones((1, g.nphi))        # dimensionless cell areas
    st = d["snap_t"]
    if np.median(np.diff(st)) > 5:
        raise SystemExit(f"{run_tag}: snapshots every {np.median(np.diff(st)):.0f}; "
                         "rerun crust_vorticity_rd.py with --snap-every 2")

    R, L = phys["R"], phys["L"]
    Om = phys["Omega"]
    lam = phys.get("f_core", 1.0) * phys["rho"] * np.pi * phys["xi"] ** 2   # core mass deficit per length [kg/m]
    m_line = lam * L                                  # per vortex [kg]
    # vortex count in a cell = omega_phys * area_phys / kappa
    to_N = Om * R**2 / KAPPA
    eg = EGCalculator(g, R, L)

    out = []
    for k, gl in enumerate(meta["glitches"]):
        i0 = max(np.searchsorted(st, gl["t_start"]) - 1, 0)
        i1 = min(np.searchsorted(st, gl["t_end"]), len(st) - 1)
        w0 = (d["snap_w_pin"][i0] + d["snap_w_free"][i0]).astype(float)
        w1 = (d["snap_w_pin"][i1] + d["snap_w_free"][i1]).astype(float)
        dw = w1 - w0
        # velocities relative to crust before/after
        u = []
        for w, t in ((w0, st[i0]), (w1, st[i1])):
            psihat = model.stream(w - 2.0 * model.Omega_c(t))
            u.append(model.velocity(psihat)[2])
        du = u[1] - u[0] + (model.Omega_c(st[i1]) - model.Omega_c(st[i0])) * g.r[:, None]

        Ntot = np.sum(w0 * A)
        mask = (d["t"] >= gl["t_start"]) & (d["t"] <= gl["t_end"])
        f_unpin = np.trapezoid(d["unpin_rate"][mask], d["t"][mask]) / Ntot
        f_moved = 0.5 * np.sum(np.abs(dw) * A) / Ntot
        A_part = np.sum(np.abs(dw) * A) ** 2 / (np.pi * np.sum(dw**2 * A))
        rr = g.r[:, None]
        C_J = abs(np.sum(rr * du * A)) / np.sum(rr * np.abs(du) * A)

        dN = dw * A * to_N                            # vortex-number change per cell
        N_moved = 0.5 * np.abs(dN).sum()
        E_G = eg(-dN, m_line)                         # mass deficit = -m_line * dN
        E_G *= phys.get("eg_factor", 1.0)           # 0.5 for Penrose's convention
        if phys.get("amp"):                          # rescale the model glitch to an observed size
            E_G *= (phys["amp"] / gl["size"]) ** 2
            N_moved *= phys["amp"] / gl["size"]
        out.append(dict(
            glitch=k + 1, t_start=gl["t_start"], t_end=gl["t_end"],
            duration=gl["t_end"] - gl["t_start"], size=gl["size"],
            f_unpinned=f_unpin, f_moved=f_moved, A_part=A_part, C_J=C_J,
            N_vortices_total=Ntot * to_N, N_moved=N_moved,
            mass_deficit_moved_kg=N_moved * m_line,
            E_G_J=E_G, tau_s=HBAR / E_G,
            duration_s=(gl["t_end"] - gl["t_start"]) / Om,
            snap_t0=float(st[i0]), snap_t1=float(st[i1])))
    return out, dict(model=model, d=d, eg=eg, to_N=to_N, m_line=m_line)


def tau_vs_R(run_tag, results, phys, R_values):
    """tau(R) for each glitch: E_G scales with the physical patch radius."""
    rows = []
    for R in R_values:
        res, _ = analyse(run_tag, results, dict(phys, R=R))
        rows.append([r["tau_s"] for r in res])
    return np.array(rows)


# --------------------------------------------------------------------------
def figure(runs_res, ctx, phys, R_values, taus, path, d_v):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import TwoSlopeNorm

    run0 = list(runs_res)[0]
    res, c = runs_res[run0], ctx[run0]
    g, d = c["model"].g, c["d"]
    ng = min(len(res), 4)
    fig = plt.figure(figsize=(3.1 * ng + 0.5, 7.0))
    gs = fig.add_gridspec(2, ng, height_ratios=[1, 1.05])

    pe = np.append(g.phi, 2 * np.pi) - 0.5 * g.dphi
    RE, PE = np.meshgrid(g.rf, pe, indexing="ij")
    X, Y = RE * np.cos(PE), RE * np.sin(PE)
    st = d["snap_t"]
    for k in range(ng):
        r = res[k]
        i0, i1 = np.searchsorted(st, r["snap_t0"]), np.searchsorted(st, r["snap_t1"])
        dw = (d["snap_w_pin"][i1] + d["snap_w_free"][i1]
              - d["snap_w_pin"][i0] - d["snap_w_free"][i0]).astype(float)
        v = np.abs(dw).max()
        ax = fig.add_subplot(gs[0, k])
        ax.pcolormesh(X, Y, dw, cmap="RdBu_r", norm=TwoSlopeNorm(0, -v, v), shading="flat")
        ax.set_aspect("equal"); ax.set_axis_off()
        ax.set_title(f"Glitch {r['glitch']}  (t={r['t_start']:.0f})\n"
                     f"ΔΩ/Ω={r['size']:.3f}, C_J={r['C_J']:.2f}", fontsize=9)
    fig.text(0.01, 0.97, f"{run0}: change in vortex density Δω across each glitch "
             "(red = vortices arrive, blue = vortices leave)", fontsize=10, va="top")

    ax = fig.add_subplot(gs[1, :])
    for j in range(taus.shape[1]):
        ax.loglog(R_values, taus[:, j], "o-", ms=3, lw=1.2, label=f"{run0} glitch {j+1}")
    ax.set_ylim(taus.min() / 10, TAU_ORCH * 100)
    ax.axhline(TAU_ORCH, color="C3", ls="--", lw=1)
    ax.text(R_values[-1], TAU_ORCH * 1.6, "Orch-OR reference τ ≈ 25 ms (40 Hz)",
            color="C3", fontsize=9, ha="right")
    ax.axvline(phys["R"], color="0.6", lw=0.8, ls=":")
    ax.axvspan(R_values[0], d_v, color="0.85", lw=0)
    ax.text(d_v * 1.15, taus.min() * 3, "← below inter-vortex\n    spacing: continuum\n    model invalid",
            fontsize=8, color="0.35")
    ax.set_xlabel("physical radius of modelled crust patch R [m]")
    ax.set_ylabel(r"$\tau = \hbar / E_G$ [s]")
    ax.set_title(f"Penrose self-energy timescale of the vortex-core mass redistribution "
                 f"(L={phys['L']:.0f} m, ρ={phys['rho']:.0e} kg/m³, ξ={phys['xi']*1e15:.0f} fm, "
                 f"Ω={phys['Omega']} rad/s)", fontsize=9)
    ax.legend(fontsize=8, ncol=2)
    ax.grid(True, which="both", alpha=0.25)
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    fig.savefig(path, dpi=130)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("runs", nargs="+", help="run presets, e.g. default regime1")
    ap.add_argument("--nr", type=int, default=64)
    ap.add_argument("--results", default="results")
    ap.add_argument("--R", type=float, default=100.0, help="patch radius [m]")
    ap.add_argument("--L", type=float, default=1000.0, help="vortex length / crust thickness [m]")
    ap.add_argument("--rho", type=float, default=1e17, help="superfluid neutron density [kg/m^3]")
    ap.add_argument("--xi", type=float, default=10e-15, help="vortex core radius [m]")
    ap.add_argument("--Omega", type=float, default=70.34, help="spin rate [rad/s] (Vela)")
    ap.add_argument("--f-core", type=float, default=1.0,
                    help="fractional density deficit of a vortex core (1 = emptied; ~1e-2 from the Bernoulli dip)")
    ap.add_argument("--penrose", action="store_true",
                    help="use Penrose's E_G = (G/2) int int (halves E_G; doubles tau)")
    ap.add_argument("--amp", type=float, default=None,
                    help="rescale each glitch's vortex redistribution to this superfluid dOmega_s/Omega "
                         "(Vela 2016: 1.9e-5 to 1.0e-4)")
    ap.add_argument("--fig", default="figures/glitch_mass_displacement.png")
    a = ap.parse_args()
    phys = dict(R=a.R, L=a.L, rho=a.rho, xi=a.xi, Omega=a.Omega, f_core=a.f_core,
                eg_factor=0.5 if a.penrose else 1.0, amp=a.amp)

    allres, ctx = {}, {}
    for run in a.runs:
        tag = f"{run}_nr{a.nr}"
        res, c = analyse(tag, a.results, phys)
        allres[run], ctx[run] = res, c
        print(f"\n== {run}  (R={a.R} m, L={a.L} m; "
              f"{res[0]['N_vortices_total']:.2e} vortices in patch) ==")
        print(f"{'#':>2} {'size':>7} {'f_unpin':>8} {'f_moved':>8} {'A_part':>7} "
              f"{'C_J':>5} {'N_moved':>9} {'M_def[kg]':>9} {'E_G[J]':>9} {'tau[s]':>9}")
        for r in res:
            print(f"{r['glitch']:>2} {r['size']:7.4f} {r['f_unpinned']:8.4f} {r['f_moved']:8.4f} "
                  f"{r['A_part']:7.3f} {r['C_J']:5.2f} {r['N_moved']:9.2e} "
                  f"{r['mass_deficit_moved_kg']:9.2e} {r['E_G_J']:9.2e} {r['tau_s']:9.2e}")
        with open(Path(a.results) / f"glitch_mass_{tag}.json", "w") as fh:
            json.dump(dict(physical_scaling=phys, kappa=KAPPA, glitches=res), fh, indent=2)

    d_v = np.sqrt(KAPPA / (2 * a.Omega))             # inter-vortex spacing [m]
    R_values = np.logspace(np.log10(d_v / 2), 3, 15)
    taus = tau_vs_R(f"{a.runs[0]}_nr{a.nr}", a.results, phys, R_values)
    figure(allres, ctx, phys, R_values, taus, a.fig, d_v)
    slope, icpt = np.polyfit(np.log(R_values), np.log(taus[:, 0]), 1)
    R25 = np.exp((np.log(TAU_ORCH) - icpt) / slope)
    print(f"\nfigure: {a.fig}")
    print(f"tau ~ R^{slope:.2f};  inter-vortex spacing d_v = {d_v*1e6:.1f} um")
    print(f"glitch 1 of {a.runs[0]}: tau = {taus[0,0]:.2e} s at R = d_v/2;  "
          f"tau = 25 ms would need R ~ {R25:.1e} m ({R25/d_v:.1e} d_v)")


if __name__ == "__main__":
    main()
