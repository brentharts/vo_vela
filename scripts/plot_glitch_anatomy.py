#!/usr/bin/env python3
"""
One simulated glitch, start to finish: where the vortices come loose, and what the lag does meanwhile.

Reads a run of scripts/crust_vorticity_rd.py saved with fine snapshots (--snap-every 2) and draws, for one glitch:
top, the free (unpinned) vorticity on the disk at five times; middle, the superfluid-crust lag with those times
marked; bottom, how many free vortices sit at each radius (free vorticity integrated over angle, times r).

Usage:
    python scripts/crust_vorticity_rd.py --run default --snap-every 2 --outdir ../vo_runs/results
    python scripts/plot_glitch_anatomy.py --results ../vo_runs/results --glitch 2
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--results", default=str(ROOT.parent / "vo_runs/results"))
    ap.add_argument("--tag", default="default_nr64")
    ap.add_argument("--glitch", type=int, default=2, help="1-based; 1 is the start-up glitch")
    ap.add_argument("--fig", default=str(ROOT / "figures/glitch_anatomy.png"))
    a = ap.parse_args()

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    src = Path(a.results) / f"glitch_rd_{a.tag}.npz"
    if not src.exists():
        raise SystemExit(f"{src} not found; make it with the first command under Usage in this file")
    d = np.load(src)
    meta = json.loads(src.with_suffix(".json").read_text())
    st = d["snap_t"]
    if np.median(np.diff(st)) > 5:
        raise SystemExit("snapshots too coarse; rerun crust_vorticity_rd.py with --snap-every 2")
    gl = meta["glitches"][a.glitch - 1]
    t0, t1 = gl["t_start"], gl["t_end"]
    pad = 0.8 * (t1 - t0)
    wf = d["snap_w_free"]
    r, phi = d["r"], d["phi"]
    dr, dphi = r[1] - r[0], phi[1] - phi[0]
    rf = np.append(r - dr / 2, 1.0)
    X, Y = (rf[:, None] * f(np.append(phi, 2 * np.pi) - dphi / 2) for f in (np.cos, np.sin))

    idx = [int(np.argmin(abs(st - t))) for t in np.linspace(t0 - 0.35 * (t1 - t0), t1 + 0.35 * (t1 - t0), 5)]
    win = np.where((st >= t0 - pad) & (st <= t1 + pad))[0]
    vmax = np.percentile(wf[idx], 99.5)

    fig = plt.figure(figsize=(10, 8), layout="constrained")
    gs = fig.add_gridspec(3, 5, height_ratios=[1.25, 0.9, 1.1])
    disks = []
    for k, i in enumerate(idx):
        ax = fig.add_subplot(gs[0, k])
        pc = ax.pcolormesh(X, Y, wf[i], cmap="magma", vmin=0, vmax=vmax, rasterized=True)
        ax.set_aspect("equal"); ax.axis("off")
        ax.set_title(f"{k+1}:  t = {st[i]:.0f}", fontsize=10)
        disks.append(ax)
    fig.colorbar(pc, ax=disks, shrink=0.8, extend="max", label="free vorticity [Ω₀]")

    bx = fig.add_subplot(gs[1, :])
    lag = d["Omega_s"] - d["Omega_c"]
    m = (d["t"] >= t0 - pad) & (d["t"] <= t1 + pad)
    bx.axvspan(t0, t1, color="0.92", lw=0)
    bx.plot(d["t"][m], lag[m], color="k", lw=1.6)
    for k, i in enumerate(idx):
        y = np.interp(st[i], d["t"], lag)
        bx.plot(st[i], y, "o", ms=7, mfc="white", mec="k", zorder=3)
        bx.annotate(str(k + 1), (st[i], y), xytext=(7, 5), textcoords="offset points", fontsize=10)
    bx.text((t0 + t1) / 2, 0.03, "detected glitch", transform=bx.get_xaxis_transform(), ha="center", fontsize=9,
            color="0.35")
    bx.set_ylabel("lag Ω$_s$ − Ω$_c$ [Ω₀]", fontsize=10)
    bx.margins(y=0.15)

    cx = fig.add_subplot(gs[2, :], sharex=bx)
    prof = (wf[win].sum(axis=2) * dphi * r).T        # integral over r gives the total free circulation
    pc2 = cx.pcolormesh(st[win], r, prof, cmap="magma", vmin=0, shading="nearest", rasterized=True)
    cx.set_xlim(st[win][0], st[win][-1])
    cx.set_ylabel("radius [disk radii]", fontsize=10)
    cx.set_xlabel("time [1/Ω₀]", fontsize=10)
    fig.colorbar(pc2, ax=cx, label="free vortices per unit\nradius [Ω₀ × disk radius]")
    plt.setp(bx.get_xticklabels(), visible=False)
    for ax in (bx,):
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
    fig.savefig(a.fig, dpi=150)
    j = np.unravel_index(prof.argmax(), prof.shape)
    print(f"glitch {a.glitch} of {a.tag}: t = {t0:.1f} to {t1:.1f}, dOmega/Omega = {gl['size']:.4f}")
    print(f"peak free vorticity per unit radius {prof.max():.3f} at r = {r[j[0]]:.2f}, t = {st[win][j[1]]:.0f}; "
          f"lag {np.interp(t0, d['t'], lag):.4f} -> {np.interp(t1, d['t'], lag):.4f}")
    ftot = d["N_free"] / d["N_tot"]
    print(f"largest free fraction in the glitch: {ftot[m].max():.1%}")
    print(f"figure: {a.fig}")
    return fig


if __name__ == "__main__":
    main()
