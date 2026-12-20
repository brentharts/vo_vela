#!/usr/bin/env python3
"""
Glitch-size and waiting-time statistics of the two-field model, against Vela.

Runs long simulations of crust_vorticity_rd.py (or reads them), discards the first glitch (the start-up
transient from zero lag), and compares, in dimensionless form, the regularity of the waiting times and
sizes with the four Vela glitches of 2016-2024 (Grover et al. 2025, Table 2):

    CV_wait = std(waiting time) / mean,  CV_size = std(size) / mean,
    and the correlation of each glitch's size with the waiting time before and after it.

A quasi-periodic glitcher has CV_wait well below 1 (a Poisson process has CV_wait = 1). Grover et al.
report a positive correlation between glitch size and the time to the next glitch for Vela's large
glitches over its full history; four glitches cannot test that, and the figure says so.

Long runs (about 20 min each at 64x128 on one core):
    python scripts/crust_vorticity_rd.py --run regime1 --tmax 6000 --snap-every 500 --outdir results/long
    python scripts/crust_vorticity_rd.py --run regime2 --tmax 6000 --snap-every 500 --outdir results/long
Then:
    python scripts/glitch_statistics.py --results results/long regime1 regime2
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
from data.load_data import load_vela_glitch_list  # noqa: E402


def stats(starts, sizes):
    w = np.diff(starts)
    s = np.asarray(sizes)
    out = dict(n=len(s), cv_wait=float(np.std(w) / np.mean(w)) if len(w) > 1 else np.nan,
               cv_size=float(np.std(s) / np.mean(s)), mean_wait=float(np.mean(w)) if len(w) else np.nan)
    if len(w) >= 5:                      # fewer pairs than this cannot carry a correlation
        from scipy.stats import pearsonr
        r1, p1 = pearsonr(s[:-1], w)
        r2, p2 = pearsonr(s[1:], w)
        out.update(r_size_next_wait=float(r1), p_size_next_wait=float(p1),
                   r_size_prev_wait=float(r2), p_size_prev_wait=float(p2))
    return out, w, s


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("runs", nargs="*", default=["regime1", "regime2"])
    ap.add_argument("--results", default="results/long")
    ap.add_argument("--nr", type=int, default=64)
    ap.add_argument("--fig", default="figures/glitch_statistics.png")
    a = ap.parse_args()

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    res_dir = Path(a.results)
    summary = {}
    fig = plt.figure(figsize=(12, 7.2))
    gs = fig.add_gridspec(2, 3, height_ratios=[1, 1.15], hspace=0.38, wspace=0.3)
    ax_lag = fig.add_subplot(gs[0, :])
    ax_sw = fig.add_subplot(gs[1, 0])
    ax_ws = fig.add_subplot(gs[1, 1])
    ax_cv = fig.add_subplot(gs[1, 2])
    cols = {"regime1": "C0", "regime2": "C1", "default": "C2", "regime3": "C4", "large": "C5"}
    for run in a.runs:
        tag = f"{run}_nr{a.nr}"
        meta = json.load(open(res_dir / f"glitch_rd_{tag}.json"))
        gl = meta["glitches"][1:]                        # drop the start-up glitch
        st = np.array([g["t_start"] for g in gl]); sz = np.array([g["size"] for g in gl])
        s, w, _ = stats(st, sz)
        summary[run] = s
        col = cols.get(run, "C7")
        lagfile = res_dir / f"glitch_rd_{tag}_lag.csv"
        npz = res_dir / f"glitch_rd_{tag}.npz"
        if npz.exists():
            d = np.load(npz)
            np.savetxt(lagfile, np.c_[d["t"][::4], (d["Omega_s"] - d["Omega_c"])[::4]], delimiter=",",
                       header="t,lag", comments="")
        if lagfile.exists():
            t, lag = np.loadtxt(lagfile, delimiter=",", skiprows=1, unpack=True)
            ax_lag.plot(t, lag, color=col, lw=0.9, label=f"{run}: {s['n']} glitches after start-up")
        ax_sw.plot(sz[:-1] / sz.mean(), w / w.mean(), "o", color=col, ms=5, alpha=0.8, label=run)
        ax_ws.plot(w / w.mean(), sz[1:] / sz.mean(), "o", color=col, ms=5, alpha=0.8, label=run)

    v = load_vela_glitch_list()
    vs, vw, vsz = stats(v["Date_MJD"].values, v["Delta_nu_over_nu"].values)
    summary["Vela 2016-2024"] = vs
    ax_sw.plot(vsz[:-1] / vsz.mean(), vw / vw.mean(), "*", color="k", ms=12, label="Vela 2016-2024")
    ax_ws.plot(vw / vw.mean(), vsz[1:] / vsz.mean(), "*", color="k", ms=12, label="Vela 2016-2024")

    ax_lag.set_xlabel(r"time [$1/\Omega_0$]"); ax_lag.set_ylabel(r"lag $\Omega_s-\Omega_c$")
    ax_lag.set_title("Long runs of the two-field model (Perkins, Wood & Igoshev 2026, Table 1 parameters)", fontsize=10)
    ax_lag.legend(fontsize=8, loc="upper right"); ax_lag.grid(alpha=0.25)
    ax_sw.set_xlabel("glitch size / mean"); ax_sw.set_ylabel("waiting time to the next / mean")
    rr = [f"{n}: r = {summary[n]['r_size_next_wait']:+.2f}" for n in summary if "r_size_next_wait" in summary[n]]
    ax_sw.set_title("size, then wait\n" + ", ".join(rr), fontsize=9); ax_sw.grid(alpha=0.25); ax_sw.legend(fontsize=7)
    ax_ws.set_xlabel("waiting time before / mean"); ax_ws.set_ylabel("glitch size / mean")
    rr = [f"{n}: r = {summary[n]['r_size_prev_wait']:+.2f}" for n in summary if "r_size_prev_wait" in summary[n]]
    ax_ws.set_title("wait, then size\n" + ", ".join(rr), fontsize=9); ax_ws.grid(alpha=0.25)
    names = list(summary)
    x = np.arange(len(names))
    ax_cv.bar(x - 0.18, [summary[n]["cv_wait"] for n in names], 0.36, label="CV of waiting times", color="0.35")
    ax_cv.bar(x + 0.18, [summary[n]["cv_size"] for n in names], 0.36, label="CV of sizes", color="0.7")
    ax_cv.axhline(1.0, color="C3", lw=1, ls="--"); ax_cv.text(len(names) - 0.5, 1.03, "Poisson waits", color="C3",
                                                              fontsize=8, ha="right")
    ax_cv.set_xticks(x); ax_cv.set_xticklabels([n.replace(" 2016-2024", "\n2016-24") for n in names], fontsize=8)
    ax_cv.set_title("regularity", fontsize=10); ax_cv.legend(fontsize=7, loc="upper left"); ax_cv.set_ylim(0, 1.2)
    fig.savefig(a.fig, dpi=150, bbox_inches="tight")

    out = ROOT / "results" / "glitch_statistics.json"
    json.dump(summary, open(out, "w"), indent=2)
    for k, s in summary.items():
        extra = "".join(f", {kk} = {s[kk]:+.2f} (p = {s['p' + kk[1:]]:.3f})" for kk in ("r_size_next_wait", "r_size_prev_wait")
                        if kk in s)
        print(f"{k:16s} n = {s['n']:3d}, CV(wait) = {s['cv_wait']:.2f}, CV(size) = {s['cv_size']:.2f}{extra}")
    print(f"figure: {a.fig}\nsummary: {out}")


if __name__ == "__main__":
    main()
