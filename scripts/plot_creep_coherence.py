#!/usr/bin/env python3
"""
Is the creep floor a count, or zero? The coherence time that decides it.

Gravity ends the superpositions of vortex creep at least f_* times a second only if they stay coherent for
t_* = 1/f_* (scripts/creep_floor.py). At fixed crust geometry f_* depends on the star only through its spin-down
rate |Omega_dot|, so the whole P-Pdot diagram collapses onto one line per smearing length:

    t_* = sqrt(hbar / (E_1 H_L))  proportional to  |Omega_dot|^(-1/2).

A pinned vortex whose decoherence time lies above the line has the floor f_* = 1/t_*. Below it the floor is zero.
No one has computed that decoherence time; when someone does, --t-dec draws it.

Bands: core depletion f from 1e-3 to 1e-1 (t_* is proportional to 1/f).

Usage:
    python scripts/plot_creep_coherence.py
    python scripts/plot_creep_coherence.py --t-dec 1e-9     # mark a candidate decoherence time [s]
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))
import creep_floor as cf  # noqa: E402
import vortex_line_energy as vle  # noqa: E402

F_CORE = 1e-2


def t_star(Omega_dot, a, f=F_CORE, ell=50e-15):
    return np.sqrt(vle.HBAR / (vle.E_per_length(ell, a, f=f) * cf.H_L(Omega_dot, ell=ell)))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--t-dec", type=float, default=None, help="decoherence time of a pinned vortex to mark [s]")
    ap.add_argument("--fig", default=str(ROOT / "figures/creep_coherence.png"))
    a = ap.parse_args()

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    Od = np.logspace(-18, -7.5, 200)
    fig, ax = plt.subplots(figsize=(8.5, 5.4))
    for A, col, ls, lab in ((vle.A_GS, "#b4541a", "-", "a = 0.54 Å (Gran Sasso bound)"),
                            (vle.A_FM, "#1f5fa8", "--", "a = 1 fm (excluded in Diósi's dynamics)")):
        ax.fill_between(Od, t_star(Od, A, 1e-1), t_star(Od, A, 1e-3), color=col, alpha=0.15, lw=0)
        ax.plot(Od, t_star(Od, A), color=col, ls=ls, lw=2, label=lab)
        for name, (P, Pdot) in cf.STARS.items():
            od = 2 * np.pi * Pdot / P**2
            ax.plot(od, t_star(od, A), "o", ms=7, mfc="white", mec=col, mew=1.6, zorder=3)
    for name, (P, Pdot) in cf.STARS.items():
        od = 2 * np.pi * Pdot / P**2
        ax.axvline(od, color="0.85", lw=1, zorder=0)
        ax.text(od, 1.4e-2, name, ha="center", va="bottom", fontsize=9, color="0.2")
        print(f"  {name.replace(chr(10), ' '):24s} |Omega_dot| = {od:.2e} rad/s^2   "
              f"t*(0.54 A) = {t_star(od, vle.A_GS):.1e} s   t*(1 fm) = {t_star(od, vle.A_FM):.1e} s")
    ax.text(2e-9, 3e-6, "Above the line: creep stays coherent long enough,\nand gravity ends it at least 1/t$_*$ times a second",
            ha="right", fontsize=9.5, bbox=dict(fc="white", ec="none", pad=1.5))
    ax.text(1.5e-18, 2.5e-15, "Below the line: creep decoheres first,\nand the floor is zero", fontsize=9.5,
            bbox=dict(fc="white", ec="none", pad=1.5))
    if a.t_dec:
        ax.axhline(a.t_dec, color="k", lw=1.2, ls=":")
        ax.text(Od[-1], a.t_dec * 1.3, f"decoherence time {a.t_dec:.0e} s", ha="right", fontsize=9)
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlim(1e-18, 3e-8); ax.set_ylim(1e-15, 1e-2)
    ax.set_xlabel("spin-down rate |dΩ/dt| [rad s$^{-2}$]", fontsize=10)
    ax.set_ylabel("coherence time the floor needs, t$_*$ [s]", fontsize=10)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    fig.legend(*ax.get_legend_handles_labels(), loc="lower center", ncols=2, frameon=False, fontsize=9.5)
    fig.tight_layout(rect=(0, 0.06, 1, 1))
    fig.savefig(a.fig, dpi=150)
    print(f"figure: {a.fig}")
    return fig


if __name__ == "__main__":
    main()
