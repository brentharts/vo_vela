#!/usr/bin/env python3
"""
The four Vela glitches of 2016-2024 and their post-glitch periodicities (Grover et al. 2025, arXiv:2506.02100),
with the values this repository used before they were corrected.

Reads data/vela/glitches/vela_glitches_2016_2024.csv and vela_glitch_oscillations.csv.

Usage:
    python scripts/vela_glitch_history.py
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from data.load_data import load_vela_glitch_list, load_vela_glitches  # noqa: E402

# values in this repository before 2026-12-20, for comparison
OLD = {"G1": (57736, 1.6e-6, 314.1, 0.2), "G3a": (59467, 1.1e-6, 344.0, 1.5), "G3b": (59467, 1.1e-6, 153.0, 2.0)}


def main(fig_path="figures/vela_glitch_history.png"):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    gl = load_vela_glitch_list()
    osc = load_vela_glitches()
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(12, 4.4), gridspec_kw=dict(width_ratios=[1.4, 1]))
    yrs = 2016.95 + (gl["Date_MJD"] - 57734.4) / 365.25
    ax.vlines(yrs, 0, gl["Delta_nu_over_nu"] * 1e6, color="C0", lw=3)
    ax.plot(yrs, gl["Delta_nu_over_nu"] * 1e6, "o", color="C0", ms=8)
    for x, (_, r) in zip(yrs, gl.iterrows()):
        ax.text(x, r["Delta_nu_over_nu"] * 1e6 + 0.25, f"{r['Glitch']}\n{r['Date_Cal']}\n{r['Delta_nu_over_nu']*1e6:.3f}",
                ha="center", fontsize=8)
    for i in range(1, len(gl)):
        ax.annotate("", xy=(yrs[i], 0.25), xytext=(yrs[i - 1], 0.25),
                    arrowprops=dict(arrowstyle="<->", color="0.5", lw=0.8))
        ax.text((yrs[i] + yrs[i - 1]) / 2, 0.32, f"{gl['Waiting_days'][i]:.0f} d", ha="center", fontsize=8, color="0.3")
    for k, (mjd, size, *_rest) in OLD.items():
        if k == "G3b":
            continue
        ax.plot(2016.95 + (mjd - 57734.4) / 365.25, size * 1e6, "x", color="C3", ms=8, mew=1.5)
    ax.plot([], [], "x", color="C3", label="values used here before the correction")
    ax.set_ylim(0, 3.2); ax.set_xlim(2016.3, 2025.2)
    ax.set_ylabel(r"$\Delta\nu/\nu$ [$10^{-6}$]"); ax.set_xlabel("year")
    ax.set_title("Vela glitches, Sep 2016 - Jan 2025 (Grover et al. 2025, Table 2)", fontsize=10)
    ax.legend(fontsize=8, loc="upper left"); ax.grid(alpha=0.25)

    y = np.arange(len(osc))[::-1]
    bx.errorbar(osc["Period_days"], y, xerr=osc["Period_err_days"], fmt="o", color="C0", capsize=4,
                label="Grover et al. (2025)")
    bx.errorbar([OLD[k][2] for k in osc["Glitch"]], y - 0.18, xerr=[OLD[k][3] for k in osc["Glitch"]], fmt="x",
                color="C3", capsize=4, label="used here before")
    for yy, (_, r) in zip(y, osc.iterrows()):
        bx.text(r["Period_days"] + 12, yy + 0.12, f"{r['Period_days']:.1f} ± {r['Period_err_days']:.1f} d, "
                f"{r['Significance_sigma']:.1f}σ", fontsize=8)
    bx.set_yticks(y); bx.set_yticklabels(osc["Glitch"])
    bx.set_xlim(100, 470); bx.set_ylim(-0.7, len(osc) - 0.3)
    bx.set_xlabel("periodicity in the post-glitch residuals [days]")
    bx.set_title("Post-glitch periodicities", fontsize=10)
    bx.legend(fontsize=8, loc="lower right"); bx.grid(alpha=0.25)
    fig.tight_layout(); fig.savefig(fig_path, dpi=150)
    print(gl.to_string(index=False)); print(osc[["Glitch", "Period_days", "Period_err_days", "Significance_sigma"]].to_string(index=False))
    print(f"figure: {fig_path}")


if __name__ == "__main__":
    main()
