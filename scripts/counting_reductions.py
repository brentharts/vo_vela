#!/usr/bin/env python3
"""
What does "reductions per second" count?

Diosi's dynamics says that a superposition of two mass distributions loses its coherence as exp(-Lambda t), with
Lambda = E_G / hbar. For a vortex that may sit at one of two pinning sites (Z = +1 or -1) this is the master equation

    d rho / dt = (Lambda / 2) (Z rho Z - rho).

It fixes the average over many identical stars, not what happens in one of them. The same equation can be split
("unravelled") into random events in one star in infinitely many ways. One family, with one parameter b >= 0:

    two kinds of event, with operators sqrt(Lambda / 4) (Z + b) and sqrt(Lambda / 4) (Z - b),
    total event rate = Lambda (1 + b^2) / 2 in every state.

  b = 0       kicks: Z is applied at random times. The sign of the superposition flips, but no site is ever chosen.
  b = 1       choices: each event puts the vortex at one site (projectors). The closest to Penrose's picture.
  b -> inf    ever more, ever weaker events: in the limit a continuous drift to one site, the diffusive form of
              Diosi's own model, in which there are no separate events to count.

All give the same rho(t), so no measurement on the star tells them apart: see Wiseman and Diosi,
arXiv:quant-ph/0012016, on the freedom in choosing the unravelling. The number of events is a choice; the time 1/Lambda
is not.

The creep floor. If a superposition of creep grows so that Lambda(t) = f_*^2 t (scripts/creep_floor.py), then
  Penrose's criterion (one event when E_G t = hbar)                     one reduction per  1 / f_*
  choices at rate Lambda(t), each one resetting the superposition       one per            sqrt(pi/2) / f_* = 1.25 / f_*
  no events, only the coherence, exp(-f_*^2 t^2 / 2), down to 1/e       after              sqrt(2) / f_*    = 1.41 / f_*
So the time scale 1/f_* holds within a factor 1.4 in each reading. The count follows from it only once one event per
superposition is assumed.

Usage:
    python scripts/counting_reductions.py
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


def jumps(b, T, dt, runs, rng):
    """Unravelling b from (|+1> + |-1>)/sqrt2, with Lambda = 1. Returns t, <Z>(t), coherence 2 rho_+-(t) and event counts.

    With H = 0 the two kinds of event have equal and opposite drift terms, so the state is still between events.
    """
    n = round(T / dt)
    c = np.full((runs, 2), 2 ** -0.5)                                       # real amplitudes at the two sites
    Z = np.array([1.0, -1.0])
    z, coh, count = np.empty((n + 1, runs)), np.empty((n + 1, runs)), np.zeros(runs, int)
    z[0], coh[0] = 0.0, 1.0
    for i in range(1, n + 1):
        m = (c**2) @ Z
        r = 0.25 * dt * np.stack([1 + b * b + 2 * b * m, 1 + b * b - 2 * b * m], 1)      # probability of each kind
        if r.sum(1).max() > 0.2:
            raise ValueError("dt too large for this b")
        u = rng.random(runs)
        kind = np.where(u < r[:, 0], 1.0, np.where(u < r.sum(1), -1.0, 0.0))
        hit = kind != 0
        c[hit] *= Z[None] + b * kind[hit, None]
        c[hit] /= np.linalg.norm(c[hit], axis=1, keepdims=True)
        count += hit
        z[i], coh[i] = (c**2) @ Z, 2 * c[:, 0] * c[:, 1]
    return np.arange(n + 1) * dt, z, coh, count


def diffusion(T, dt, runs, rng):
    """The limit of many weak events: d<Z> = sqrt(2) (1 - <Z>^2) dW at Lambda = 1, exact through the log odds."""
    n = round(T / dt)
    site = rng.choice([1.0, -1.0], runs)                                    # the record drifts towards the site chosen
    y = np.cumsum(np.vstack([np.zeros(runs), 2 * site * dt + np.sqrt(2 * dt) * rng.standard_normal((n, runs))]), axis=0)
    return np.arange(n + 1) * dt, np.tanh(y), 1 / np.cosh(y)


def renewal(runs, rng):
    """Mean time to the first choice when Lambda(t) = t (f_* = 1), with a reset after each."""
    return float(np.sqrt(-2 * np.log(rng.random(runs))).mean())


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--runs", type=int, default=20000)
    ap.add_argument("--fig", default=str(ROOT / "figures/counting_reductions.png"))
    a = ap.parse_args()

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    rng = np.random.default_rng(3)
    T = 4.0
    BLUE, ORANGE, RED = "#1f5fa8", "#b8860b", "#b4541a"
    fam = [("kicks, b = 0", 0.0, BLUE, "-"), ("choices, b = 1", 1.0, RED, "--")]
    fig = plt.figure(figsize=(10, 4.6), layout="constrained")
    gs = fig.add_gridspec(3, 3, width_ratios=[1.15, 1, 1])
    bx, cx = fig.add_subplot(gs[:, 1]), fig.add_subplot(gs[:, 2])
    first = None
    for i, (lab, b, col, ls) in enumerate(fam + [("diffusion, b → ∞", None, ORANGE, ":")]):
        if b is None:
            t, z, coh = diffusion(T, 0.002, a.runs, rng)
        else:
            t, z, coh, _ = jumps(b, T, 0.01, a.runs, rng)
        mean, se = coh.mean(1), coh.std(1) / a.runs**0.5
        dev = float(np.abs(mean - np.exp(-t))[1:].max())
        print(f"  {lab:20s} averaged coherence differs from exp(-t) by at most {dev:.3f} (2 s.e. {2*se.max():.3f}); "
              f"share of stars at a site (|<Z>| > 0.99) at t = {T:g}: {np.mean(abs(z[-1]) > 0.99):.2f}")
        assert np.all(np.abs(mean - np.exp(-t)) < 5 * se + 0.01), "this unravelling does not average to the master equation"
        ax = fig.add_subplot(gs[i, 0], sharex=first, sharey=first)
        first = first or ax
        pick = np.r_[np.flatnonzero(z[-1] >= 0)[:2], np.flatnonzero(z[-1] < 0)[:1]] if b != 0 else [0]     # two to A, one to B
        for n_, j in enumerate(pick):
            if b == 0:
                y = np.sign(coh[:, j]) * 0.0
                ax.plot(t, y, color=col, lw=1.6)
                k = np.flatnonzero(np.diff(np.sign(coh[:, j])))
                ax.plot(t[k + 1], np.zeros(len(k)), "|", color="k", ms=11, mew=1.3)
                break
            ax.plot(t, z[:, j], color=col, lw=1.4, alpha=(1, 0.65, 0.4)[n_])
        ax.set_title(("a   " if i == 0 else "") + {0: "kicks: signs flip (ticks), no site chosen", 1: "choices: one event settles it",
                                                   2: "diffusion: a drift, no events"}[i], fontsize=9.5, loc="left", pad=3)
        ax.set_ylim(-1.15, 1.15); ax.set_yticks([-1, 0, 1]); ax.set_yticklabels(["site B", "both", "site A"], fontsize=9)
        ax.tick_params(labelbottom=i == 2)
        s = slice(None, None, len(t) // 14)
        bx.plot(t[s] + 0.03 * (i - 1), mean[s], ("o", "s", "^")[i], ms=5.5, mfc="white", mec=col, mew=1.5, label=lab.split(",")[0])
    ax.set_xlabel("time [ħ/E$_G$]", fontsize=10)
    tt = np.linspace(0, T, 200)
    bx.plot(tt, np.exp(-tt), color="k", lw=1, zorder=0, label="exp(−t)")
    bx.set_xlabel("time [ħ/E$_G$]", fontsize=10); bx.set_ylabel("coherence, averaged over stars", fontsize=10)
    bx.set_title("b   the averages agree", fontsize=10, loc="left"); bx.legend(frameon=False, fontsize=9)

    B = np.linspace(0, 5, 100)
    cx.plot(B, (1 + B**2) / 2, color="k", lw=1.4)
    for b in (0.0, 0.5, 1.0, 2.0, 3.0, 4.5):
        *_, count = jumps(b, 1.0, 0.01 / (1 + b * b), 4000, rng)
        print(f"  b = {b:3.1f}: {count.mean():.2f} events per hbar/E_G (formula {(1 + b*b)/2:.2f})")
        cx.plot(b, count.mean(), "o", ms=7, mfc="white", mec={0.0: BLUE, 1.0: RED}.get(b, "0.35"), mew=1.8, zorder=3)
    cx.annotate("kicks", (0, 0.5), xytext=(0, 9), textcoords="offset points", fontsize=9, color=BLUE)
    cx.annotate("choices", (1, 1), xytext=(8, -4), textcoords="offset points", fontsize=9, va="top", color=RED)
    cx.annotate("towards diffusion:\nno upper limit", (4.9, 12.6), xytext=(1.9, 11.2), fontsize=9, color=ORANGE, ha="center", va="center",
                arrowprops=dict(arrowstyle="->", color=ORANGE, lw=1.3))
    cx.set_xlabel("how the events are split, b", fontsize=10); cx.set_ylabel("events per ħ/E$_G$ in one star", fontsize=10)
    cx.set_title("c   the counts do not", fontsize=10, loc="left"); cx.set_ylim(-0.4, 13.5); cx.set_xlim(-0.15, 5.15)
    for ax in fig.axes:
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
    fig.savefig(a.fig, dpi=150)

    m = renewal(200000, rng)
    print(f"  growing creep superposition: mean time to a choice {m:.3f} / f_* (sqrt(pi/2) = {np.sqrt(np.pi/2):.3f})")
    p = cf.STARS["dead star\n(5 s, 1 Gyr)"]
    for A, lab in ((vle.A_GS, "a = 0.54 A"), (vle.A_FM, "a = 1 fm")):
        f = cf.f_star(*p, A)
        print(f"  dead star, {lab}: Penrose {f:.2e}/s; choices {f/np.sqrt(np.pi/2):.2e}/s; coherence down to 1/e in {np.sqrt(2)/f:.1e} s")
    print(f"figure: {a.fig}")


if __name__ == "__main__":
    main()
