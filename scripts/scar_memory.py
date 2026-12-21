#!/usr/bin/env python3
"""Scarred pinning: can the crust remember where its last glitch went?

Compares runs of scripts/crust_vorticity_rd.py with and without --scar-amp. For each run: the glitches (start-up
glitch dropped), their sizes and waiting times, the coefficient of variation of each, the size-to-next-wait
correlation, and memory, the area-weighted correlation between the redistribution patterns of successive glitches
(raw; no rotation is needed, since scars do not move). The chance level is the correlation between glitches of
different runs. Vela 2016-2024 (data/vela/glitches/vela_glitches_2016_2024.csv) is the comparison for regularity.

    python scripts/scar_memory.py --results ../vo_runs/scar default_nr64 default_nr64_scar+0.3_tau300 ...
Writes figures/scar_memory.png and results/scar_memory.json.
"""
import argparse, json, sys
from itertools import combinations
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))
from glitch_memory import corr  # noqa: E402


def load(rdir, tag):
    d = np.load(Path(rdir) / f"glitch_rd_{tag}.npz")
    m = json.loads((Path(rdir) / f"glitch_rd_{tag}.json").read_text())
    st = d["snap_t"]
    w = lambda i: d["snap_w_pin"][i] + d["snap_w_free"][i]          # noqa: E731
    gl = m["glitches"][1:]                                           # drop the start-up glitch
    pats, scars = [], []
    for g in gl:
        i0 = max(int(np.searchsorted(st, g["t_start"])) - 1, 0)
        i1 = min(int(np.searchsorted(st, g["t_end"])) + 1, len(st) - 1)
        pats.append((w(i1) - w(i0)).astype(float))
        scars.append(d["snap_S"][i0].astype(float) if "snap_S" in d else None)
    return dict(tag=tag, p=m["params"], gl=gl, pats=pats, scars=scars, t=d["t"], lag=d["Omega_s"] - d["Omega_c"])


def label(p):
    if p.get("scar_amp", 0) == 0:
        return "no scars"
    return ("weakened" if p["scar_amp"] > 0 else "hardened") + f" pinning {abs(p['scar_amp']):.0%}, heals in {p['scar_tau']:g}"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--results", nargs="+", required=True, metavar=("DIR", "TAG"))
    a = ap.parse_args()
    runs = [load(a.results[0], t) for t in a.results[1:]]
    nr = runs[0]["pats"][0].shape[0]
    wgt = np.repeat(((np.arange(nr) + 0.5) / nr)[:, None], runs[0]["pats"][0].shape[1], 1)
    cross = [corr(x, y, wgt) for i, j in combinations(range(len(runs)), 2)
             for x in runs[i]["pats"] for y in runs[j]["pats"]]
    vela = pd.read_csv(ROOT / "data/vela/glitches/vela_glitches_2016_2024.csv", comment="#")
    out, rows = {}, []
    for r in runs:
        s = np.array([g["size"] for g in r["gl"]])
        t = np.array([g["t_start"] for g in r["gl"]])
        wait = np.diff(t)
        succ = [corr(r["pats"][k], r["pats"][k + 1], wgt) for k in range(len(r["pats"]) - 1)]
        follow = [corr(r["pats"][k], r["scars"][k], wgt) for k in range(len(r["pats"])) if r["scars"][k] is not None
                  and r["scars"][k].std() > 0]
        rnext = float(np.corrcoef(s[:-1], wait)[0, 1]) if len(wait) >= 3 else float("nan")
        res = dict(label=label(r["p"]), n=len(s), size_med=float(np.median(s)), cv_wait=float(wait.std() / wait.mean()),
                   cv_size=float(s.std() / s.mean()), r_size_next_wait=rnext,
                   memory_median=float(np.median(succ)) if succ else float("nan"), memory=succ,
                   follows_scars_median=float(np.median(follow)) if follow else float("nan"))
        out[r["tag"]] = res
        print(f"{res['label']:42s} n={res['n']:2d} size {res['size_med']:.3f}  CV wait {res['cv_wait']:.2f}  "
              f"CV size {res['cv_size']:.2f}  r(size,next wait) {rnext:+.2f}  memory {res['memory_median']:+.2f}  "
              f"follows scars {res['follows_scars_median']:+.2f}")
    vw = np.diff(vela["Date_MJD"].values)
    vs = vela["Delta_nu_over_nu"].values
    out["vela"] = dict(cv_wait=float(vw.std() / vw.mean()), cv_size=float(vs.std() / vs.mean()), n=len(vs))
    out["chance_memory"] = dict(median=float(np.median(cross)), p5=float(np.percentile(cross, 5)),
                                p95=float(np.percentile(cross, 95)), n=len(cross))
    print(f"chance (different runs): median {np.median(cross):+.2f}, 90% within {np.percentile(cross, 5):+.2f} to "
          f"{np.percentile(cross, 95):+.2f};  Vela CV wait {out['vela']['cv_wait']:.2f}, CV size {out['vela']['cv_size']:.2f}")
    (ROOT / "results").mkdir(exist_ok=True)
    (ROOT / "results" / "scar_memory.json").write_text(json.dumps(out, indent=2) + "\n")

    cols = ["#666666", "#f47230", "#ec4647", "#257de0", "#00b894"]
    fig = plt.figure(figsize=(12, 7.5))
    ax = fig.add_axes([0.06, 0.58, 0.9, 0.36])
    for c, r in zip(cols, runs):
        ax.plot(r["t"], r["lag"], color=c, lw=0.8, label=label(r["p"]))
    ax.set_xlabel("t (1/Ω₀)"); ax.set_ylabel("Ω_s − Ω_c"); ax.legend(frameon=False, fontsize=8, ncol=2)
    ax.set_title("(a) The lag, with and without scarred pinning", loc="left", fontsize=11)
    bx = fig.add_axes([0.06, 0.08, 0.42, 0.38])
    bx.axhspan(out["chance_memory"]["p5"], out["chance_memory"]["p95"], color="0.9", lw=0, label="chance, 90%")
    for x, (c, r) in enumerate(zip(cols, runs)):
        m = out[r["tag"]]["memory"]
        bx.scatter(np.full(len(m), x) + np.linspace(-0.12, 0.12, len(m)), m, color=c, s=22)
        bx.hlines(np.median(m), x - 0.3, x + 0.3, color="k")
    bx.set_xticks(range(len(runs))); bx.set_xticklabels([label(r["p"]).replace(" pinning ", " ").replace(", heals in ", "\nheals in ") for r in runs], fontsize=7.5)
    bx.set_ylabel("successive-pattern correlation"); bx.legend(frameon=False, fontsize=8)
    bx.set_title("(b) Memory: does the next glitch repeat the last?", loc="left", fontsize=11)
    cx = fig.add_axes([0.56, 0.08, 0.4, 0.38])
    for c, r in zip(cols, runs):
        o = out[r["tag"]]
        cx.scatter(o["cv_wait"], o["cv_size"], color=c, s=60)
        cx.annotate(label(r["p"]).replace(" pinning", "").replace(", heals in ", ", τ "), (o["cv_wait"], o["cv_size"]),
                    xytext=(6, 4), textcoords="offset points", fontsize=7.5, color=c)
    cx.scatter(out["vela"]["cv_wait"], out["vela"]["cv_size"], marker="*", s=200, color="k")
    cx.annotate("Vela 2016–2024", (out["vela"]["cv_wait"], out["vela"]["cv_size"]), xytext=(8, 4), textcoords="offset points", fontsize=8)
    cx.set_xlabel("CV of waiting times"); cx.set_ylabel("CV of glitch sizes"); cx.set_xlim(0.05, 0.45); cx.set_ylim(0.27, 0.45)
    cx.set_title("(c) Regularity against Vela", loc="left", fontsize=11)
    fig.savefig(ROOT / "figures" / "scar_memory.png", dpi=150)
    print("wrote figures/scar_memory.png, results/scar_memory.json")


if __name__ == "__main__":
    main()
