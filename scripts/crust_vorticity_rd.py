#!/usr/bin/env python3
"""
Two-field (pinned / free) superfluid vorticity model of pulsar glitches.

Implements the 2D reaction-diffusion-advection model of
Perkins, Wood & Igoshev (2026), arXiv:2612.02115, Eqs. (10)-(18):

    d(w_pin)/dt  - D_pin  lap(w_pin)  = -Gamma                       (13)
    d(w_free)/dt - D_free lap(w_free) =  Gamma - div(v w_free)       (14)

    Gamma = k (f w - w_free),   w = w_pin + w_free                   (10)
    f     = x^9.1 / (1 + x^9.1),  x = |u_s - u_c| / v_crit           (11)
    u_s   = curl(psi e_z),  lap(psi) = -w,  v = u_s - Omega_c e_z x r (15)
    Omega_c(t) = 1 - Omega_dot t                                     (17)
    Omega_s    = (4/pi) int psi d^2r                                 (18)

Units: length R, time 1/Omega_0. Disk 0 <= r <= 1.
BCs at r = 1 (Eq. 16): psi = 0, d(w_pin)/dr = 0, w_free = 0.

Numerics (differs from the paper's Dedalus solver):
  * cell-centred finite volumes in r, Fourier (rfft) in phi;
  * diffusion and the Poisson problem solved implicitly mode-by-mode
    with precomputed inverse radial operators;
  * free-vorticity advection: conservative MUSCL/minmod fluxes, Heun RK2;
  * a polar filter removes azimuthal modes m > m_max * r so the
    coordinate singularity does not limit the time step.

Glitches are detected from Omega_s(t) as in the paper's Section 3.1.

Usage:
    python scripts/crust_vorticity_rd.py --run default --tmax 1500
    python scripts/crust_vorticity_rd.py --run regime2 --nr 128 --nphi 256
"""
from __future__ import annotations

import argparse
import json
import time
from dataclasses import dataclass, asdict
from pathlib import Path

import numpy as np

# --------------------------------------------------------------------------
# Parameters (Table 1 of arXiv:2612.02115)
# --------------------------------------------------------------------------
RUNS = {
    "default":  dict(D_free=1.0e-4, D_pin=5.0e-5, k=1.00, Omega_dot=1e-4, v_crit=0.0500),
    "regime1":  dict(D_free=1.0e-4, D_pin=5.0e-5, k=0.50, Omega_dot=1e-4, v_crit=0.0500),
    "regime2":  dict(D_free=1.0e-4, D_pin=1.0e-5, k=0.50, Omega_dot=1e-4, v_crit=0.0500),
    "regime3":  dict(D_free=1.0e-4, D_pin=5.0e-5, k=0.05, Omega_dot=1e-4, v_crit=0.0500),
    "large":    dict(D_free=1.1e-5, D_pin=5.5e-6, k=1.00, Omega_dot=1e-5, v_crit=0.0167),
}


@dataclass
class Params:
    D_free: float = 1.0e-4
    D_pin: float = 5.0e-5
    k: float = 1.0
    Omega_dot: float = 1e-4
    v_crit: float = 0.05
    f_exp: float = 9.1
    nr: int = 64
    nphi: int = 128
    dt: float = 0.02
    tmax: float = 1500.0
    noise: float = 1e-4
    seed: int = 0
    out_every: float = 0.5      # diagnostic cadence [1/Omega_0]
    snap_every: float = 50.0    # field snapshot cadence
    # Scarred pinning (an extension, not in Perkins et al.): a field S in [0, 1] that grows where vortices unpin,
    # dS/dt = scar_rate * f * (1 - S) - S / scar_tau, and changes the local critical lag to
    # v_crit * (1 - scar_amp * S). scar_amp > 0: unpinning damages the pinning (the next avalanche starts more easily
    # where the last one went); scar_amp < 0: it hardens it. scar_amp = 0 is the original model.
    scar_amp: float = 0.0
    scar_tau: float = float("inf")
    scar_rate: float = 0.2


# --------------------------------------------------------------------------
# Grid and operators
# --------------------------------------------------------------------------
class Grid:
    def __init__(self, nr: int, nphi: int):
        self.nr, self.nphi = nr, nphi
        self.dr = 1.0 / nr
        self.r = (np.arange(nr) + 0.5) * self.dr            # cell centres
        self.rf = np.arange(nr + 1) * self.dr               # faces, rf[0]=0
        self.dphi = 2 * np.pi / nphi
        self.phi = np.arange(nphi) * self.dphi
        self.m = np.arange(nphi // 2 + 1)
        self.area = self.r * self.dr * self.dphi            # cell areas (per ring)
        R, P = np.meshgrid(self.r, self.phi, indexing="ij")
        self.R, self.P = R, P
        # polar filter: keep |m| <= max(m_min, m_nyq * r)
        mkeep = np.maximum(4, np.floor(self.m[-1] * self.r)).astype(int)
        self.filt = (self.m[None, :] <= mkeep[:, None]).astype(float)

    def radial_laplacian(self, m: int, bc: str) -> np.ndarray:
        """Matrix of (1/r) d/dr(r d/dr) - m^2/r^2 on cell centres."""
        n, dr, r, rf = self.nr, self.dr, self.r, self.rf
        A = np.zeros((n, n))
        for j in range(n):
            if j > 0:
                c = rf[j] / (r[j] * dr**2)
                A[j, j - 1] += c
                A[j, j] -= c
            if j < n - 1:
                c = rf[j + 1] / (r[j] * dr**2)
                A[j, j + 1] += c
                A[j, j] -= c
            else:  # outer face r = 1
                if bc == "dirichlet":   # ghost = -f  ->  flux = -2 f / dr
                    A[j, j] -= 2 * rf[j + 1] / (r[j] * dr**2)
                elif bc == "neumann":
                    pass
                else:
                    raise ValueError(bc)
            A[j, j] -= m**2 / r[j] ** 2
        return A

    def inverse_ops(self, coef: float, bc: str) -> np.ndarray:
        """Stack over m of inv(I - coef * L_m); coef=None -> inv(L_m)."""
        mats = []
        for m in self.m:
            L = self.radial_laplacian(int(m), bc)
            M = L if coef is None else np.eye(self.nr) - coef * L
            mats.append(np.linalg.inv(M))
        return np.array(mats)                                  # (M, nr, nr)


def apply_inv(inv: np.ndarray, fhat: np.ndarray) -> np.ndarray:
    # inv: (M, nr, nr), fhat: (nr, M)
    return np.einsum("mij,jm->im", inv, fhat)


def minmod(a, b):
    return np.where(a * b > 0, np.sign(a) * np.minimum(np.abs(a), np.abs(b)), 0.0)


# --------------------------------------------------------------------------
# Model
# --------------------------------------------------------------------------
class GlitchModel:
    def __init__(self, p: Params):
        self.p = p
        g = self.g = Grid(p.nr, p.nphi)
        self.inv_poisson = g.inverse_ops(None, "dirichlet")
        self.inv_dpin = g.inverse_ops(p.dt * p.D_pin, "neumann")
        self.inv_dfree = g.inverse_ops(p.dt * p.D_free, "dirichlet")
        rng = np.random.default_rng(p.seed)
        self.t = 0.0
        self.w_pin = 2.0 + p.noise * rng.standard_normal((p.nr, p.nphi))
        self.w_free = np.zeros((p.nr, p.nphi))
        self.S = np.zeros((p.nr, p.nphi))          # pinning scars (0 unless scar_amp != 0)

    # --- kinematics -------------------------------------------------------
    def Omega_c(self, t):
        return 1.0 - self.p.Omega_dot * t

    def stream(self, w):
        g = self.g
        what = np.fft.rfft(w, axis=1)
        psihat = apply_inv(self.inv_poisson, -what)
        return psihat

    def velocity(self, psihat):
        """Inertial superfluid velocity (u_r, u_phi) at cell centres."""
        g = self.g
        psi = np.fft.irfft(psihat, n=g.nphi, axis=1)
        dpsi_dphi = np.fft.irfft(1j * g.m[None, :] * psihat, n=g.nphi, axis=1)
        u_r = dpsi_dphi / g.r[:, None]
        # d psi / dr: centred inside; quadratic stencils at the ends,
        # using the wall value psi(1) = 0 (exact for solid-body rotation)
        dr = g.dr
        dpsi_dr = np.empty_like(psi)
        dpsi_dr[1:-1] = (psi[2:] - psi[:-2]) / (2 * dr)
        dpsi_dr[0] = (-3 * psi[0] + 4 * psi[1] - psi[2]) / (2 * dr)
        # nodes r_{N-2}, r_{N-1}, 1 at spacings dr, dr/2; derivative at r_{N-1}
        dpsi_dr[-1] = (psi[-2] * (-1 / 3) + psi[-1] * (-1.0)) / dr
        u_phi = -dpsi_dr
        return psi, u_r, u_phi

    def Omega_s(self, psi):
        """Eq. (18) applied to psi (call with the deviation psi' to get Omega_s - Omega_c)."""
        return 4.0 / np.pi * np.sum(psi * self.g.area[:, None])

    # --- right-hand side (explicit part) -----------------------------------
    def explicit_rhs(self, w_pin, w_free, t):
        p, g = self.p, self.g
        w = w_pin + w_free
        # Solve for the deviation from crust solid-body rotation: the
        # solid-body part (w = 2 Omega_c, psi = Omega_c (1-r^2)/2) is exact,
        # so v = u_s - u_c comes straight from psi' with lap psi' = -(w - 2 Omega_c).
        Oc = self.Omega_c(t)
        psihat = self.stream(w - 2.0 * Oc)
        psi, v_r, v_phi = self.velocity(psihat)              # relative to crust
        x = np.hypot(v_r, v_phi) / (p.v_crit * (1.0 - p.scar_amp * self.S))
        xa = x ** p.f_exp
        f = xa / (1.0 + xa)
        Gamma = p.k * (f * w - w_free)
        adv = self.advection(w_free, v_r, v_phi)
        return -Gamma, Gamma - adv, dict(psi=psi, f=f, Gamma=Gamma, x=x)

    def advection(self, q, v_r, v_phi):
        """div(v q) by finite volumes, MUSCL-minmod upwinding."""
        g = self.g
        # ---- radial faces j+1/2 for j = 0..nr-2 (inner face r=0 and wall r=1 carry no flux)
        dq = np.zeros_like(q)
        dq[1:-1] = minmod(q[1:-1] - q[:-2], q[2:] - q[1:-1])
        qL = q[:-1] + 0.5 * dq[:-1]
        qR = q[1:] - 0.5 * dq[1:]
        vf = 0.5 * (v_r[:-1] + v_r[1:])
        Fr = np.where(vf > 0, vf * qL, vf * qR) * g.rf[1:-1, None]   # r * flux
        div_r = np.zeros_like(q)
        div_r[:-1] += Fr
        div_r[1:] -= Fr
        div_r /= (g.r[:, None] * g.dr)
        # ---- azimuthal faces k+1/2 (periodic)
        qp = np.roll(q, -1, axis=1)
        qm = np.roll(q, 1, axis=1)
        dqp = minmod(q - qm, qp - q)
        qL = q + 0.5 * dqp
        qR = qp - 0.5 * np.roll(dqp, -1, axis=1)
        vf = 0.5 * (v_phi + np.roll(v_phi, -1, axis=1))
        Fp = np.where(vf > 0, vf * qL, vf * qR)
        div_p = (Fp - np.roll(Fp, 1, axis=1)) / (g.r[:, None] * g.dphi)
        return div_r + div_p

    # --- time step ---------------------------------------------------------
    def filter(self, q):
        qh = np.fft.rfft(q, axis=1) * self.g.filt
        return qh

    def diffuse(self, q, inv):
        return np.fft.irfft(apply_inv(inv, self.filter(q)), n=self.g.nphi, axis=1)

    def step(self):
        dt, t = self.p.dt, self.t
        a1, b1, d1 = self.explicit_rhs(self.w_pin, self.w_free, t)
        if self.p.scar_amp != 0.0:
            self.S = self.S + dt * (self.p.scar_rate * d1["f"] * (1.0 - self.S) - self.S / self.p.scar_tau)
        p1 = self.w_pin + dt * a1
        f1 = self.w_free + dt * b1
        a2, b2, _ = self.explicit_rhs(p1, f1, t + dt)
        p2 = self.w_pin + 0.5 * dt * (a1 + a2)
        f2 = self.w_free + 0.5 * dt * (b1 + b2)
        self.w_pin = self.diffuse(p2, self.inv_dpin)
        self.w_free = self.diffuse(f2, self.inv_dfree)
        self.t += dt

    def diagnostics(self):
        g = self.g
        w = self.w_pin + self.w_free
        _, _, d = self.explicit_rhs(self.w_pin, self.w_free, self.t)
        A = g.area[:, None]
        return dict(
            t=self.t,
            Omega_c=self.Omega_c(self.t),
            Omega_s=self.Omega_c(self.t) + self.Omega_s(d["psi"]),
            N_pin=float(np.sum(self.w_pin * A)),
            N_free=float(np.sum(self.w_free * A)),
            N_tot=float(np.sum(w * A)),
            unpin_rate=float(np.sum(np.maximum(d["Gamma"], 0) * A)),
            f_mean=float(np.sum(d["f"] * A) / np.pi),
            x_max=float(d["x"].max()),
        )


# --------------------------------------------------------------------------
# Glitch detection (Section 3.1)
# --------------------------------------------------------------------------
def detect_glitches(t, Om, Omega_dot, min_dur=16.0, refractory=32.0,
                    on=1.5, off=1.0):
    dOm = np.gradient(Om, t)
    glitches, in_g, start, last_end = [], False, 0, -np.inf
    for i in range(len(t)):
        rate = abs(dOm[i])
        if not in_g and rate > on * Omega_dot and t[i] - last_end > refractory and dOm[i] < 0:
            in_g, start = True, i
        elif in_g and rate < off * Omega_dot:
            in_g = False
            if t[i] - t[start] >= min_dur:
                glitches.append(dict(
                    t_start=float(t[start]), t_end=float(t[i]),
                    size=float(-(Om[i] - Om[start]) / Om[start])))
                last_end = t[i]
    return glitches


# --------------------------------------------------------------------------
# Driver
# --------------------------------------------------------------------------
def run(p: Params, outdir: Path, tag: str, verbose=True):
    model = GlitchModel(p)
    nsteps = int(round(p.tmax / p.dt))
    every = max(1, int(round(p.out_every / p.dt)))
    snap = max(1, int(round(p.snap_every / p.dt)))
    rows, snaps = [], []
    t0 = time.time()
    for n in range(nsteps + 1):
        if n % every == 0:
            rows.append(model.diagnostics())
        if n % snap == 0:
            snaps.append((model.t, model.w_pin.astype(np.float32), model.w_free.astype(np.float32),
                          model.S.astype(np.float32)))
        if verbose and n % (50 * every) == 0 and n:
            d = rows[-1]
            el = time.time() - t0
            print(f"t={d['t']:8.1f}  Om_s-Om_c={d['Omega_s']-d['Omega_c']:+.3e}  "
                  f"N_free/N={d['N_free']/d['N_tot']:.3e}  x_max={d['x_max']:.2f}  "
                  f"[{el:.0f}s, ETA {el*(nsteps-n)/n:.0f}s]", flush=True)
        if n < nsteps:
            model.step()
        if not np.isfinite(model.w_free).all():
            raise FloatingPointError(f"blow-up at t={model.t}")

    ts = {k: np.array([r[k] for r in rows]) for k in rows[0]}
    gl = detect_glitches(ts["t"], ts["Omega_s"], p.Omega_dot)
    outdir.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(
        outdir / f"glitch_rd_{tag}.npz", **ts,
        snap_t=np.array([s[0] for s in snaps]),
        snap_w_pin=np.array([s[1] for s in snaps]),
        snap_w_free=np.array([s[2] for s in snaps]),
        snap_S=np.array([s[3] for s in snaps]),
        r=model.g.r, phi=model.g.phi)
    with open(outdir / f"glitch_rd_{tag}.json", "w") as fh:
        json.dump(dict(params=asdict(p), n_glitches=len(gl), glitches=gl), fh, indent=2)
    return ts, gl, model


def plot(ts, gl, model, path: Path, title: str):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    g = model.g
    fig = plt.figure(figsize=(11, 7))
    ax1 = fig.add_subplot(2, 2, (1, 2))
    ax1.plot(ts["t"], ts["Omega_s"] - ts["Omega_c"], lw=0.8, label=r"$\Omega_s-\Omega_c$")
    for gg in gl:
        ax1.axvspan(gg["t_start"], gg["t_end"], color="C3", alpha=0.2, lw=0)
    ax1.set_xlabel(r"$t\ [\Omega_0^{-1}]$")
    ax1.set_ylabel(r"lag $[\Omega_0]$")
    ax1.set_title(f"{title}: {len(gl)} glitches")
    ax1.legend(loc="upper left")
    pe = np.append(g.phi, 2 * np.pi) - 0.5 * g.dphi
    RE, PE = np.meshgrid(g.rf, pe, indexing="ij")
    X, Y = RE * np.cos(PE), RE * np.sin(PE)
    for i, (q, lab) in enumerate([(model.w_pin, r"$\omega_{pin}$"),
                                  (model.w_free, r"$\omega_{free}$")]):
        ax = fig.add_subplot(2, 2, 3 + i)
        pc = ax.pcolormesh(X, Y, q, shading="flat", cmap="viridis")
        ax.set_aspect("equal"); ax.set_axis_off()
        ax.set_title(f"{lab} at t={model.t:.0f}")
        fig.colorbar(pc, ax=ax, shrink=0.8)
    fig.tight_layout()
    fig.savefig(path, dpi=130)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--run", default="default", choices=RUNS)
    ap.add_argument("--nr", type=int, default=64)
    ap.add_argument("--nphi", type=int, default=128)
    ap.add_argument("--dt", type=float, default=0.02)
    ap.add_argument("--tmax", type=float, default=1500.0)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--snap-every", type=float, default=50.0,
                    help="field snapshot cadence; use ~2 for glitch_mass_displacement.py")
    ap.add_argument("--v-crit", type=float, default=None,
                    help="override the preset's critical lag (sets glitch size; tag gets _vc<value>)")
    ap.add_argument("--scar-amp", type=float, default=0.0, help="scarred pinning: fractional change of v_crit where S = 1")
    ap.add_argument("--scar-tau", type=float, default=float("inf"), help="scar healing time [1/Omega_0]")
    ap.add_argument("--scar-rate", type=float, default=0.2, help="scar growth rate per unit unpinned fraction")
    ap.add_argument("--outdir", default="results")
    ap.add_argument("--figdir", default="figures")
    a = ap.parse_args()
    preset = dict(RUNS[a.run])
    if a.v_crit is not None:
        preset["v_crit"] = a.v_crit
    p = Params(**preset, nr=a.nr, nphi=a.nphi, dt=a.dt, tmax=a.tmax, seed=a.seed,
               snap_every=a.snap_every, scar_amp=a.scar_amp, scar_tau=a.scar_tau, scar_rate=a.scar_rate)
    tag = f"{a.run}_nr{a.nr}" + (f"_vc{a.v_crit:g}" if a.v_crit is not None else "") \
        + (f"_scar{a.scar_amp:+g}_tau{a.scar_tau:g}" if a.scar_amp != 0.0 else "")
    ts, gl, model = run(p, Path(a.outdir), tag)
    print(f"\n{len(gl)} glitches detected")
    for gg in gl:
        print(f"  t={gg['t_start']:7.1f}-{gg['t_end']:7.1f}  dOmega/Omega={gg['size']:.3e}")
    plot(ts, gl, model, Path(a.figdir) / f"glitch_rd_{tag}.png", a.run)


if __name__ == "__main__":
    main()
