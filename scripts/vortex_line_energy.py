#!/usr/bin/env python3
"""
Diosi-Penrose self-energy of a displaced vortex line, in closed form.

A quantized vortex in the neutron superfluid of the inner crust has a core of radius xi
in which the density is lowered by a fraction f, so it carries a line mass deficit

    lambda = f * rho_n * pi * xi^2     [kg/m]

Superposing a segment of length L with a copy displaced by b displaces that deficit. With
the core modelled as a Gaussian of width xi, and the Diosi-Penrose smearing length a added
in quadrature (s^2 = xi^2 + a^2), the self-energy of the difference is exactly

    E_G = 2 G lambda^2 L I(b, s),
    I(b, s) = int_0^inf (1 - J0(k b)) exp(-k^2 s^2) dk / k = (gamma + ln x + E1(x)) / 2,
    x = b^2 / (4 s^2),

in Penrose's convention E_G = (G/2) int int dr dr' / |x - y| (the one in which a uniform
sphere far from its copy has E_G = (6/5) G M^2 / R). Limits:
    b << s :  E_G = G lambda^2 L b^2 / (4 s^2)        (suppressed by the square)
    b >> s :  E_G = 2 G lambda^2 L [ln(b/2s) + gamma/2] (two parallel line masses)

The figure shows tau = hbar/E_G against the coherently displaced length for three kinds of
move (one pinning site, one vortex spacing) and two smearing lengths, and the "ladder" that
connects the 0.73 mm of scripts/glitch_mass_displacement.py to the 270 m of the paper
"From Before the Big Bang to the Quantum Minds of Dead Stars".

Usage:
    python scripts/vortex_line_energy.py                 # figure + table
    python scripts/vortex_line_energy.py --f 1e-2 --rho 1e17 --xi 10e-15
"""
from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
from scipy.special import exp1

G = 6.674e-11
HBAR = 1.0546e-34
H = 6.626e-34
M_N = 1.675e-27
C = 2.998e8
KAPPA = H / (2 * M_N)
GAMMA_E = 0.5772156649015329
T_PLANCK = np.sqrt(HBAR * G / C**5)
TAU_ORCH = 0.025          # s, the 40 Hz gamma period of Orch OR
A_FM, A_GS = 1e-15, 0.54e-10   # Penrose's nucleon scale; the Gran Sasso lower bound (Donadi et al. 2021)


def I_line(b, s):
    """(gamma + ln x + E1(x))/2 with x = b^2/(4 s^2); series x/2 for tiny x."""
    x = np.asarray(b, float) ** 2 / (4.0 * s * s)
    with np.errstate(divide="ignore"):
        full = 0.5 * (GAMMA_E + np.log(np.where(x > 0, x, 1.0)) + exp1(np.where(x > 0, x, 1.0)))
    return np.where(x < 1e-8, x / 2.0, full)


def line_mass(f, rho, xi):
    return f * rho * np.pi * xi**2


def E_per_length(b, a, f=1e-2, rho=1e17, xi=10e-15):
    """Penrose self-energy per metre of a line segment displaced by b [J/m]."""
    s = np.sqrt(xi**2 + a**2)
    return 2.0 * G * line_mass(f, rho, xi) ** 2 * I_line(b, s)


def vortex_spacing(Omega):
    return np.sqrt(KAPPA / (2.0 * Omega))


def length_for(tau, b, a, **kw):
    """Coherent segment length that reduces in time tau."""
    return HBAR / (tau * E_per_length(b, a, **kw))


def ladder(Omega=70.34, f=1e-2, rho=1e17, xi=10e-15, ell=50e-15):
    """The 25 ms length under four successive assumptions."""
    dv = vortex_spacing(Omega)
    E_full = E_per_length(dv, 0.0, f=1.0, rho=rho, xi=xi)
    return [
        ("core emptied (f = 1), moved one spacing, E_G without 1/2", HBAR / (TAU_ORCH * 2 * E_full)),
        ("with Penrose's factor 1/2", HBAR / (TAU_ORCH * E_full)),
        (f"core depleted by f = {f:g}", HBAR / (TAU_ORCH * f**2 * E_full)),
        (f"hop of one pinning site ({ell*1e15:.0f} fm) instead of one spacing",
         length_for(TAU_ORCH, ell, A_FM, f=f, rho=rho, xi=xi)),
    ]


def figure(path, Omega, f, rho, xi, ell):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    dv = vortex_spacing(Omega)
    L = np.logspace(-12, 22, 300)
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(12, 4.8), gridspec_kw=dict(width_ratios=[1.35, 1]))
    cases = [(ell, A_FM, "C0", f"one pinning site ({ell*1e15:.0f} fm), a = 1 fm"),
             (ell, A_GS, "C1", "one pinning site, a = 0.54 Å"),
             (dv, A_FM, "C3", f"one vortex spacing ({dv*1e6:.0f} µm), either a")]
    for b, a, col, lab in cases:
        lo = HBAR / (L * E_per_length(b, a, f=f * 10, rho=rho, xi=xi))
        hi = HBAR / (L * E_per_length(b, a, f=f / 10, rho=rho, xi=xi))
        mid = HBAR / (L * E_per_length(b, a, f=f, rho=rho, xi=xi))
        ax.fill_between(L, lo, hi, color=col, alpha=0.15, lw=0)
        ax.loglog(L, mid, color=col, lw=2, label=lab)
    for y, lab in ((T_PLANCK, "Planck time"), (TAU_ORCH, "25 ms (Orch OR)"), (4.35e17, "age of the universe")):
        ax.axhline(y, color="0.75", lw=1, zorder=0)
        ax.text(1e21, y * 3, lab, ha="right", fontsize=8, color="0.35")
    ax.set_xlim(1e-12, 1e22); ax.set_ylim(1e-46, 1e28)
    ax.set_xlabel("length of vortex line displaced coherently, L [m]")
    ax.set_ylabel(r"$\tau = \hbar/E_G$ [s]")
    ax.set_title(f"Closed-form line energy (ρ = {rho:.0e} kg/m³, ξ = {xi*1e15:.0f} fm, f = {f:g}; bands f×10±1)",
                 fontsize=9)
    ax.legend(fontsize=8, loc="lower left")
    ax.grid(True, which="major", alpha=0.25)

    rows = ladder(Omega, f, rho, xi, ell)
    y = np.arange(len(rows))[::-1]
    bx.barh(y, [r[1] for r in rows], color=["0.6", "C0", "C2", "C3"], height=0.6)
    for yy, (lab, v) in zip(y, rows):
        txt = f"{v*1e3:.2f} mm" if v < 1 else f"{v:.0f} m"
        bx.text(v * 1.4, yy, txt, va="center", fontsize=9)
    bx.set_yticks(y); bx.set_yticklabels([r[0] for r in rows], fontsize=8)
    bx.set_xscale("log"); bx.set_xlim(1e-4, 1e5)
    bx.set_xlabel("length of one vortex that reduces in 25 ms [m]")
    bx.set_title("One length under four assumptions", fontsize=9)
    bx.grid(True, axis="x", alpha=0.25)
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return rows


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--f", type=float, default=1e-2, help="fractional density deficit of the core")
    ap.add_argument("--rho", type=float, default=1e17, help="superfluid neutron density [kg/m^3]")
    ap.add_argument("--xi", type=float, default=10e-15, help="core radius [m]")
    ap.add_argument("--ell", type=float, default=50e-15, help="pinning-site spacing [m]")
    ap.add_argument("--Omega", type=float, default=70.34, help="spin rate [rad/s] (Vela)")
    ap.add_argument("--fig", default="figures/vortex_line_tau.png")
    a = ap.parse_args()
    rows = figure(Path(a.fig), a.Omega, a.f, a.rho, a.xi, a.ell)
    lam = line_mass(a.f, a.rho, a.xi)
    print(f"lambda = {lam:.2e} kg/m, vortex spacing = {vortex_spacing(a.Omega)*1e6:.1f} um")
    for k, A in (("a = 1 fm", A_FM), ("a = 0.54 A", A_GS)):
        E = E_per_length(a.ell, A, f=a.f, rho=a.rho, xi=a.xi)
        print(f"{k}: E_G per metre for one hop = {E:.2e} J/m; 25 ms needs {HBAR/(TAU_ORCH*E):.3g} m; "
              f"1 nm takes {HBAR/(1e-9*E)/3.156e7:.3g} yr")
    print("ladder (25 ms length):")
    for lab, v in rows:
        print(f"  {lab:60s} {v:.3e} m")
    print(f"figure: {a.fig}")


if __name__ == "__main__":
    main()
