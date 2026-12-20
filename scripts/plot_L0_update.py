#!/usr/bin/env python3
"""
L0 from the Vela post-glitch periodicities, before and after the observed periods were corrected
to Grover et al. (2025): G1 = 315 +/- 1 d (previously 314.1 +/- 0.2 d), G3a = 344.0 +/- 0.7 d, G3b = 153.5 +/- 0.7 d.

Reads results/L0_bayesian_results.json, results/L0_grid_search_results.json and
analysis/systematic_uncertainties_results.json (rerun the analyses first: make analysis).

Note: each glitch's effective vortex length is set from its own observed period (src/observations.py),
so the three constraints are not independent and the joint interval is optimistic.

Usage:
    python scripts/plot_L0_update.py
"""
from __future__ import annotations

import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent


def main(fig_path=ROOT / "figures/L0_update.png"):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    b = json.load(open(ROOT / "results/L0_bayesian_results.json"))["inference"]
    g = json.load(open(ROOT / "results/L0_grid_search_results.json"))
    s = json.load(open(ROOT / "analysis/systematic_uncertainties_results.json"))["final_result"]
    rows = [
        ("before: G1, 314.1 ± 0.2 d (stat.)", 60.5, 1.5, 1.5, "C3"),
        ("G1, 315 ± 1 d (stat.)", b["L0_median_MeV"], b["L0_median_MeV"] - b["L0_16_MeV"], b["L0_84_MeV"] - b["L0_median_MeV"], "C0"),
        ("G1, stat. and sys. in quadrature", s["L0"], s["total_error"], s["total_error"], "C0"),
        ("G3a, 344.0 ± 0.7 d", g["individual"]["G3a"]["L0_MAP"], g["individual"]["G3a"]["L0_MAP"] - g["individual"]["G3a"]["L0_16"],
         g["individual"]["G3a"]["L0_84"] - g["individual"]["G3a"]["L0_MAP"], "C2"),
        ("G3b, 153.5 ± 0.7 d", g["individual"]["G3b"]["L0_MAP"], g["individual"]["G3b"]["L0_MAP"] - g["individual"]["G3b"]["L0_16"],
         g["individual"]["G3b"]["L0_84"] - g["individual"]["G3b"]["L0_MAP"], "C2"),
        ("joint G1 + G3a + G3b (not independent)", g["joint"]["L0_MAP"], g["joint"]["L0_MAP"] - g["joint"]["L0_16"],
         g["joint"]["L0_84"] - g["joint"]["L0_MAP"], "0.4"),
    ]
    fig, ax = plt.subplots(figsize=(8.5, 3.8))
    for i, (lab, c, lo, hi, col) in enumerate(rows[::-1]):
        ax.errorbar([c], [i], xerr=[[lo], [hi]], fmt="o", color=col, capsize=4, ms=7,
                    mfc="white" if "before" in lab else col)
        ax.text(c + hi + 1.0, i, f"{c:.1f} +{hi:.1f} −{lo:.1f}", va="center", fontsize=8)
    ax.set_yticks(range(len(rows))); ax.set_yticklabels([r[0] for r in rows[::-1]], fontsize=9)
    ax.axhline(len(rows) - 1.5, color="0.8", lw=0.8)
    ax.set_xlabel(r"$L_0$ [MeV] (68% intervals)")
    ax.set_xlim(35, 90); ax.grid(axis="x", alpha=0.25)
    ax.set_title("L0 from Vela post-glitch periodicities, before and after the period correction", fontsize=10)
    fig.tight_layout(); fig.savefig(fig_path, dpi=150)
    for r in rows:
        print(f"  {r[0]:45s} {r[1]:.1f} +{r[3]:.1f} -{r[2]:.1f}")
    print(f"figure: {fig_path}")


if __name__ == "__main__":
    main()
