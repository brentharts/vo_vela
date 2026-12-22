#!/usr/bin/env python3
"""
The ladder of Diosi-Penrose reduction times, from the Planck time to the age of the universe.

One row per system, tau = hbar/E_G on a log axis. Everything involving a vortex or a nucleon is computed here
from scripts/vortex_line_energy.py and scripts/creep_floor.py. Two rows are not:

  * the Vela glitch is the range over the four default glitches scaled to the 2016 event, printed by
        python scripts/glitch_mass_displacement.py default --R 12000 --f-core 1e-2 --penrose --amp A
    for A = 1e-4 (shortest) and A = 1.9e-5 (longest);
  * Orch OR's 25 ms is that theory's own premise at a = 1 fm, not a result; at a = 0.54 A the preprint counts it
    as argued excluded, so it has no open marker.

Filled markers: a = 1 fm (Penrose's nucleon scale; excluded within Diosi's dynamics). Open: a = 0.54 A (the Gran
Sasso lower bound). Black: the smearing length changes the time by less than a factor of two.

Usage:
    python scripts/plot_reduction_ladder.py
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

YR = cf.YR
T_UNIVERSE = 4.35e17                    # s
TAU_GLITCH = (9.3e-29, 3.9e-27)         # s, see the docstring
HOP = 50e-15                            # m, one pinning site
FM, GS, ANY = "a = 1 fm", "a = 0.54 Å", "a hardly matters"


def tau_line(L, b, a):
    return vle.HBAR / (L * vle.E_per_length(b, a))


def tau_nucleon(a):
    """One nucleon far from its copy, smeared over a: E_G = G m^2 / (sqrt(pi) a)."""
    return vle.HBAR * np.sqrt(np.pi) * a / (vle.G * vle.M_N**2)


def rows(Omega=70.34):
    dv = vle.vortex_spacing(Omega)
    both = lambda fn: {FM: fn(vle.A_FM), GS: fn(vle.A_GS)}                          # noqa: E731
    dead = cf.STARS["dead star\n(5 s, 1 Gyr)"]
    L25 = vle.length_for(vle.TAU_ORCH, HOP, vle.A_FM)
    return [
        ("Vela 2016 glitch / no glitch", {ANY: TAU_GLITCH}),
        ("All creep in a dead star, if coherent", both(lambda a: 1 / cf.f_star(*dead, a))),
        (f"1 km vortex line moved one spacing ({dv*1e6:.3g} µm)", {ANY: tau_line(1e3, dv, vle.A_FM)}),
        ("Orch OR: 2×10¹⁰ tubulins (premise)", {FM: vle.TAU_ORCH}),
        (f"{float(f'{L25:.2g}'):.0f} m of one vortex, one 50 fm hop", both(lambda a: tau_line(L25, HOP, a))),
        ("1 nm of one vortex, one 50 fm hop", both(lambda a: tau_line(1e-9, HOP, a))),
        ("One nucleon, separated from its copy", both(tau_nucleon)),
    ]


def pretty(t):
    if t >= YR:
        n, u = t / YR, "yr"
    elif t >= 86400:
        n, u = t / 86400, "days"
    elif t >= 1 or t < 1e-10:
        n, u = t, "s"
    else:
        n, u = next((t / k, u) for k, u in ((1e-3, "ms"), (1e-6, "µs"), (1e-9, "ns"), (1e-12, "ps")) if t >= k)
    if 0.1 <= n < 1000:
        return f"{n:.2g} {u}" if n < 100 else f"{n:.0f} {u}"
    e = int(np.floor(np.log10(n)))
    sup = str(e).translate(str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹"))
    return f"{n/10**e:.1f}×10{sup} {u}"


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--fig", default=str(ROOT / "figures/reduction_ladder.png"))
    a = ap.parse_args()

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    data = rows()
    n = len(data)
    fig, ax = plt.subplots(figsize=(10, 5.2))
    style = {FM: dict(marker="o", mfc="#1f5fa8", mec="#1f5fa8"), GS: dict(marker="o", mfc="white", mec="#1f5fa8"),
             ANY: dict(marker="D", mfc="k", mec="k")}
    for x, lab in ((vle.T_PLANCK, "Planck\ntime"), (vle.TAU_ORCH, "25 ms"), (T_UNIVERSE, "age of the\nuniverse")):
        ax.axvline(x, color="0.8", lw=1, zorder=0)
        ax.text(x, n - 0.35, lab, ha="center", va="bottom", fontsize=9, color="0.35")
    for i, (lab, vals) in enumerate(data):
        y = n - 1 - i
        pts = []
        for key, v in vals.items():
            if isinstance(v, tuple):
                ax.plot(v, [y, y], color="k", lw=5, solid_capstyle="round")
                txt = f"{pretty(v[0])} to {pretty(v[1])}"
                pts.append(v[1])
            else:
                ax.plot([v], [y], ls="", ms=8, mew=1.6, zorder=3, **style[key])
                txt = pretty(v)
                pts.append(v)
            ax.annotate(txt, (np.sqrt(v[0] * v[1]) if isinstance(v, tuple) else v, y), xytext=({FM: 9, GS: -9, ANY: 0}[key], 9),
                        textcoords="offset points", ha={FM: "right", GS: "left", ANY: "center"}[key], fontsize=9, color="0.2",
                        bbox=dict(fc="white", ec="none", pad=0.6))
        if len(pts) == 2:
            ax.plot(pts, [y, y], color="#1f5fa8", lw=1.2, alpha=0.5, zorder=1)
        print(f"  {lab:52s} " + "   ".join(
            f"{k}: {pretty(v) if not isinstance(v, tuple) else pretty(v[0]) + ' to ' + pretty(v[1])}"
            for k, v in vals.items()))
    ax.set_yticks(range(n)); ax.set_yticklabels([d[0] for d in data][::-1], fontsize=10)
    ax.set_xscale("log"); ax.set_xlim(1e-46, 1e24); ax.set_ylim(-0.6, n - 0.4)
    ax.set_xticks([10.0**k for k in range(-40, 21, 10)])
    ax.minorticks_off(); ax.tick_params(axis="y", length=0)
    ax.set_xlabel(r"reduction time $\tau=\hbar/E_G$ [s]", fontsize=10)
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)
    for key in (FM, GS, ANY):
        ax.plot([], [], ls="", ms=8, mew=1.6, label=key, **style[key])
    fig.legend(*ax.get_legend_handles_labels(), loc="lower center", ncols=3, frameon=False, fontsize=10)
    fig.tight_layout(rect=(0, 0.06, 1, 1))
    fig.savefig(a.fig, dpi=150)
    print(f"figure: {a.fig}")
    return fig


if __name__ == "__main__":
    main()
