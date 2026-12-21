#!/usr/bin/env python3
"""Does the crust remember? Spatial correlation between the redistribution patterns of successive glitches.

Orch OR distinguishes a bare reduction (proto-experience) from an orchestrated sequence, in which what happens next
depends on what happened before. A minimal physical proxy is memory: whether the vortex redistribution of one glitch
resembles the next. For each run, the change in total vorticity across every detected glitch is computed, and the
area-weighted Pearson correlation between patterns is taken for every pair, raw and after the best rotation in
azimuth (the pattern could recur at another angle). Pairs from different runs serve as the baseline for chance.

    python scripts/glitch_memory.py --results ../vo_runs/results default_nr64 regime2_nr64 \
        --results ../vo_runs/res_seed default_nr64 --results ../vo_runs/res default_nr128
Writes figures/glitch_memory.png and results/glitch_memory.json.
"""
import argparse, json, sys
from itertools import combinations
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent.parent

def patterns(rdir, tag):
    d = np.load(Path(rdir) / f"glitch_rd_{tag}.npz"); m = json.loads((Path(rdir) / f"glitch_rd_{tag}.json").read_text())
    st, r = d["snap_t"], d["r"]
    w = lambda i: d["snap_w_pin"][i] + d["snap_w_free"][i]
    out = []
    for g in m["glitches"]:
        i0 = max(int(np.searchsorted(st, g["t_start"])) - 1, 0); i1 = min(int(np.searchsorted(st, g["t_end"])) + 1, len(st) - 1)
        dw = (w(i1) - w(i0)).astype(float)
        if dw.shape[0] != 64:                       # bring every grid to 64 x 128 for comparison
            fr, fp = dw.shape[0] // 64, dw.shape[1] // 128
            if fr >= 1 and fp >= 1:
                dw = dw.reshape(64, fr, 128, fp).mean(axis=(1, 3))
            else:
                dw = np.repeat(np.repeat(dw, 64 // dw.shape[0], 0), 128 // dw.shape[1], 1)
        out.append(dict(run=f"{Path(rdir).name}/{tag}", t=g["t_start"], size=g["size"], dw=dw))
    return out

def corr(a, b, wgt):
    a = a - np.average(a, weights=wgt); b = b - np.average(b, weights=wgt)
    return float(np.sum(wgt * a * b) / np.sqrt(np.sum(wgt * a * a) * np.sum(wgt * b * b)))

def best_rot(a, b, wgt):
    return max(corr(a, np.roll(b, k, axis=1), wgt) for k in range(b.shape[1]))

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--results", nargs="+", action="append", required=True, metavar=("DIR", "TAG"))
    a = ap.parse_args()
    gl = [p for grp in a.results for tag in grp[1:] for p in patterns(grp[0], tag)]
    r = (np.arange(64) + 0.5) / 64; wgt = np.repeat(r[:, None], 128, 1)
    rows = []
    for i, j in combinations(range(len(gl)), 2):
        same = gl[i]["run"] == gl[j]["run"]
        rows.append(dict(i=i, j=j, same_run=same, successive=same and j == i + 1,
                         raw=corr(gl[i]["dw"], gl[j]["dw"], wgt), rotated=best_rot(gl[i]["dw"], gl[j]["dw"], wgt)))
    succ = [x for x in rows if x["successive"]]; other = [x for x in rows if not x["same_run"]]
    summ = {k: dict(raw_median=float(np.median([x["raw"] for x in v])), rotated_median=float(np.median([x["rotated"] for x in v])), n=len(v))
            for k, v in (("successive glitches, same run", succ), ("glitches from different runs", other))}
    (ROOT / "results").mkdir(exist_ok=True)
    (ROOT / "results" / "glitch_memory.json").write_text(json.dumps(dict(summary=summ, pairs=rows,
        glitches=[dict(run=g["run"], t=g["t"], size=g["size"]) for g in gl]), indent=2) + "\n")
    for k, v in summ.items(): print(f"{k:32s} n={v['n']:3d}  raw r = {v['raw_median']:+.2f}   best-rotation r = {v['rotated_median']:+.2f}")
    fig, ax = plt.subplots(figsize=(6.4, 4))
    for x0, (lab, v, c) in enumerate((("successive,\nsame run", succ, "#f47230"), ("different\nruns", other, "#257de0"))):
        for k, key in enumerate(("raw", "rotated")):
            y = [p[key] for p in v]; xx = x0 * 3 + k + np.random.default_rng(0).uniform(-0.15, 0.15, len(y))
            ax.scatter(xx, y, s=18, color=c, alpha=0.8 if key == "raw" else 0.45)
            ax.hlines(np.median(y), x0 * 3 + k - 0.3, x0 * 3 + k + 0.3, color="k", lw=1.5)
    ax.set_xticks([0, 1, 3, 4]); ax.set_xticklabels(["successive\nraw", "successive\nbest rotation", "different runs\nraw", "different runs\nbest rotation"], fontsize=8)
    ax.axhline(0, color="0.7", lw=0.8); ax.set_ylabel("pattern correlation r")
    ax.set_title("Does the crust remember its last glitch?", loc="left", fontsize=11)
    fig.tight_layout(); fig.savefig(ROOT / "figures" / "glitch_memory.png", dpi=150)
    print("wrote figures/glitch_memory.png, results/glitch_memory.json")

if __name__ == "__main__":
    main()
