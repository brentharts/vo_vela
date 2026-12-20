#!/usr/bin/env python3
"""
The creep floor: the fewest Diosi-Penrose reductions per second a spinning-down neutron star can have,
if gravity ends the superpositions of vortex creep at all.

As a star spins down its vortex array must thin. With n_v = 2 Omega / kappa lines per unit area and the
outward drift v_r = s |Omega_dot| / (2 Omega), the rate at which (vortex length x pinning-site hops) is
produced in a crust shell between R_in and R is

    H_L = pi^2 (R^4 - R_in^4) |Omega_dot| / (4 kappa ell),

independent of Omega. If all creep of a time t were one coherent superposition of "moved" and "not moved",
its energy would be E_1 H_L t (E_1: line energy per metre of one hop, scripts/vortex_line_energy.py), and it
would reduce when E_1 H_L t^2 = hbar. So gravity ends creep at least

    f_* = sqrt(E_1 H_L / hbar)

times a second, or never (if the crust decoheres the creep faster than 1/f_*). Splitting the star into N
independent patches raises the count to sqrt(N) f_*.

The figure maps f_* on the P-Pdot diagram (|Omega_dot| = 2 pi Pdot / P^2) for the two smearing lengths.

Usage:
    python scripts/creep_floor.py
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import vortex_line_energy as vle  # noqa: E402

YR = 3.15576e7
STARS = {  # name: (P [s], Pdot)
    "Crab": (0.0337, 4.21e-13),
    "Vela": (0.08932827, 1.24823e-13),
    "1 s, 10 Myr": (1.0, 1.0 / (2 * 1e7 * YR)),
    "dead star\n(5 s, 1 Gyr)": (5.0, 5.0 / (2 * 1e9 * YR)),
}


def H_L(Omega_dot, R=12e3, dR=1e3, ell=50e-15):
    return np.pi**2 * (R**4 - (R - dR) ** 4) * np.abs(Omega_dot) / (4 * vle.KAPPA * ell)


def f_star(P, Pdot, a, R=12e3, dR=1e3, ell=50e-15, **kw):
    Omd = 2 * np.pi * Pdot / P**2
    return np.sqrt(vle.E_per_length(ell, a, **kw) * H_L(Omd, R, dR, ell) / vle.HBAR)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--fig", default="figures/creep_floor.png")
    ap.add_argument("--N-ns", type=float, default=1e19, help="neutron stars in the observable universe")
    a = ap.parse_args()

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    P = np.logspace(-2.5, 1.3, 220)
    Pd = np.logspace(-19, -10, 240)
    PP, PD = np.meshgrid(P, Pd)
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.9), sharey=True)
    for ax, (A, lab) in zip(axes, ((vle.A_FM, "a = 1 fm"), (vle.A_GS, "a = 0.54 Å"))):
        F = np.log10(f_star(PP, PD, A))
        cs = ax.contourf(PP, PD, F, levels=np.arange(2, 15.5, 0.5), cmap="viridis", extend="both")
        cl = ax.contour(PP, PD, F, levels=np.arange(3, 15, 2), colors="white", linewidths=0.7)
        ax.clabel(cl, fmt=lambda v: f"10$^{{{int(v)}}}$/s", fontsize=8)
        for tc in (1e3, 1e5, 1e7, 1e9):
            ax.plot(P, P / (2 * tc * YR), color="0.85", lw=0.8, ls=(0, (3, 3)))
            if P[-1] / (2 * tc * YR) < 1e-10:
                ax.text(P[-1] / 1.1, P[-1] / (2 * tc * YR) * 1.4, f"{tc:.0e} yr", fontsize=7, color="0.9", ha="right")
        for name, (p, pd) in STARS.items():
            v = f_star(p, pd, A)
            ax.plot(p, pd, "o", ms=7, mfc="white", mec="k")
            right = p >= 1.0
            ax.annotate(f"{name}: {v:.1e}/s", (p, pd), xytext=(-6 if right else 6, 4), textcoords="offset points",
                        fontsize=8, color="white", ha="right" if right else "left")
        ax.set_xscale("log"); ax.set_yscale("log"); ax.set_ylim(1e-19, 1e-10)
        ax.set_xlabel("spin period P [s]")
        ax.set_title(f"creep floor f$_*$, {lab}", fontsize=10)
    axes[0].set_ylabel("period derivative Ṗ")
    fig.colorbar(cs, ax=axes, shrink=0.9, label="log$_{10}$ f$_*$ [reductions per second]")
    fig.savefig(a.fig, dpi=150, bbox_inches="tight")

    for name, (p, pd) in STARS.items():
        print(f"{name.replace(chr(10), ' '):24s} f*(1 fm) = {f_star(p, pd, vle.A_FM):.2e}/s   "
              f"f*(0.54 A) = {f_star(p, pd, vle.A_GS):.2e}/s   coherence needed {1/f_star(p, pd, vle.A_FM):.1e} s")
    p, pd = STARS["dead star\n(5 s, 1 Gyr)"]
    human = 8.2e9 * 40
    for A, lab in ((vle.A_FM, "1 fm"), (vle.A_GS, "0.54 A")):
        tot = a.N_ns * f_star(p, pd, A)
        print(f"census, a = {lab}: {a.N_ns:.0e} dead stars x f* = {tot:.1e}/s = {tot/human:.1e} x humanity (3.3e11/s)")
    print(f"figure: {a.fig}")


if __name__ == "__main__":
    main()
