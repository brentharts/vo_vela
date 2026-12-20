#!/usr/bin/env python3
"""Compare superfluid-crust lag traces across runs of crust_vorticity_rd.py.

Usage: python scripts/plot_glitch_regimes.py default regime1 regime2 [--nr 64]
"""
import argparse
import json
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

LABELS = {
    "default": "Default (k=1.0)",
    "regime1": "Regime I (k=0.5): large, quasi-periodic",
    "regime2": "Regime II (k=0.5, low $D_{pin}$): small, irregular",
    "regime3": "Regime III (k=0.05)",
    "large": "Large domain",
}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("runs", nargs="+")
    ap.add_argument("--nr", type=int, default=64)
    ap.add_argument("--results", default="results")
    ap.add_argument("--out", default="figures/glitch_regimes.png")
    a = ap.parse_args()

    fig, axes = plt.subplots(len(a.runs), 1, figsize=(10, 2.4 * len(a.runs)),
                             sharex=True, squeeze=False)
    for ax, run in zip(axes[:, 0], a.runs):
        tag = f"{run}_nr{a.nr}"
        d = np.load(Path(a.results) / f"glitch_rd_{tag}.npz")
        meta = json.load(open(Path(a.results) / f"glitch_rd_{tag}.json"))
        ax.plot(d["t"], d["Omega_s"] - d["Omega_c"], lw=0.9, color="0.15")
        for g in meta["glitches"]:
            ax.axvspan(g["t_start"], g["t_end"], color="C3", alpha=0.25, lw=0)
        sizes = ", ".join(f"{g['size']:.3f}" for g in meta["glitches"])
        ax.set_title(f"{LABELS.get(run, run)}   —   ΔΩ/Ω: {sizes}",
                     fontsize=10, loc="left")
        ax.set_ylabel(r"$\Omega_s-\Omega_c$")
        ax.spines[["top", "right"]].set_visible(False)
    axes[-1, 0].set_xlabel(r"$t\ [\Omega_0^{-1}]$")
    fig.tight_layout()
    fig.savefig(a.out, dpi=130)
    print(a.out)


if __name__ == "__main__":
    main()
