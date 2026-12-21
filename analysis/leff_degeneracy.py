#!/usr/bin/env python3
"""How much of the L0 measurement is the effective-length calibration?

The forward model (analysis/measure_L0_bayesian.py, analysis/systematic_uncertainties.py) predicts the post-glitch
period from

    omega_0^2 = alpha (R/L_eff)^2 Omega kappa ln(b/xi) / R^2 = alpha Omega kappa ln(b/xi) / L_eff^2,

so at fixed L_eff:
  * R cancels exactly;
  * M is passed in but never used;
  * T enters only through the superfluid fraction f_s, which sets rho_n, which the frequency does not use
    (it matters only if T >= T_c, when the prediction is undefined).
L0 enters only through ln(b/xi), via the pairing gap, the Fermi velocity and the neutron fraction. That logarithm
moves slowly, so the period moves by about 0.13 d per MeV, 4e-4 of itself, while it moves in proportion to L_eff
and as alpha^(-1/2). The period therefore measures the combination L_eff / sqrt(alpha) x g(L0), and L_eff and alpha
are both calibrated (L_eff = 7.51 km x P/314.1 d, alpha_cf0 = 0.08). This script measures the trade.

    python analysis/leff_degeneracy.py      # results/leff_degeneracy.json, figures/L0_vs_Leff.png
"""
from __future__ import annotations

import contextlib
import io
import json
import sys
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
from src import constants as const                        # noqa: E402
from src.observations import OBS                          # noqa: E402

RHO = 0.6 * const.rho_0
T_NOM, R_NOM = 1.0e8, 12e5
OMEGA = const.Omega_Vela


def period(L0, L_eff, R=R_NOM, T=T_NOM):
    """Same chain as predict_period_enhanced in analysis/systematic_uncertainties.py."""
    global _pp
    try:
        return _pp(L0, L_eff, RHO, T, R, 1.4 * const.M_sun, OMEGA)
    except NameError:
        src = (ROOT / "analysis" / "systematic_uncertainties.py").read_text(encoding="utf-8")
        head = src.split("# G1 glitch (tightest constraint)")[0]
        ns: dict = {"__name__": "leff", "__file__": str(ROOT / "analysis" / "systematic_uncertainties.py")}
        with contextlib.redirect_stdout(io.StringIO()):
            exec(compile(head, "systematic_uncertainties_head", "exec"), ns)
        _pp = ns["predict_period_enhanced"]
        return _pp(L0, L_eff, RHO, T, R, 1.4 * const.M_sun, OMEGA)


def best_L0(P_obs, L_eff, grid):
    P = np.array([period(x, L_eff) for x in grid])
    good = np.isfinite(P)
    if not good.any():
        return np.nan
    P, g = P[good], grid[good]
    i = int(np.argmin(np.abs(P - P_obs)))
    return float(g[i]) if 0 < i < len(g) - 1 else np.nan      # nan: off the grid


def main():
    g1 = OBS["G1"]
    P_obs, sig, L_eff = g1["P_obs"], g1["sigma_P"], g1["L_eff"]
    grid = np.linspace(0.0, 150.0, 1501)

    P0 = period(60.0, L_eff)
    dPdL0 = (period(61.0, L_eff) - period(59.0, L_eff)) / 2
    dP_pct = period(60.0, L_eff * 1.01) - P0
    same = {k: period(60.0, L_eff, **{k: v}) - P0 for k, v in (("R", 1.2 * R_NOM), ("T", 1.2 * T_NOM))}
    L0_per_pct = dP_pct / abs(dPdL0)
    frac = np.linspace(0.97, 1.03, 61)
    curve = [best_L0(P_obs, L_eff * f, grid) for f in frac]
    L_06R = 0.6 * R_NOM
    out = dict(
        P_at_L0_60_days=P0, dP_dL0_days_per_MeV=dPdL0, dP_per_percent_Leff_days=dP_pct,
        L0_shift_per_percent_Leff_MeV=L0_per_pct,
        Leff_precision_for_10MeV_percent=10 / L0_per_pct,
        effect_of_R_plus20pct_days=same["R"], effect_of_T_plus20pct_days=same["T"],
        effect_of_M="M is not used by the forward model",
        L0_at_calibrated_Leff=best_L0(P_obs, L_eff, grid),
        L0_at_Leff_0p6R=best_L0(P_obs, L_06R, grid), Leff_0p6R_km=L_06R / 1e5,
        Leff_over_calibrated_for_0p6R=L_06R / L_eff,
        curve=dict(Leff_fraction=frac.tolist(), L0_MeV=curve),
        conclusion=("The G1 period fixes L_eff/sqrt(alpha) x g(L0). At fixed calibration a 1%% change in L_eff moves "
                    "the best-fitting L0 by about %.0f MeV, so the quoted +/-10 MeV needs L_eff known independently "
                    "to %.1f%%. R, M and T do not enter at fixed L_eff, which is why their systematic terms are zero."
                    % (L0_per_pct, 10 / L0_per_pct)),
    )
    (ROOT / "results").mkdir(exist_ok=True)
    (ROOT / "results" / "leff_degeneracy.json").write_text(json.dumps(out, indent=2) + "\n")

    print(f"G1: P_obs = {P_obs} +/- {sig} d, calibrated L_eff = {L_eff / 1e5:.3f} km")
    print(f"dP/dL0 = {dPdL0:+.3f} d/MeV; dP per +1% L_eff = {dP_pct:+.2f} d -> {L0_per_pct:.0f} MeV of L0 per 1% of L_eff")
    print(f"R +20%: dP = {same['R']:+.2e} d; T +20%: dP = {same['T']:+.2e} d; M: not used")
    print(f"for +/-10 MeV, L_eff must be known to {10 / L0_per_pct:.2f}%")
    print(f"best L0 at calibrated L_eff: {out['L0_at_calibrated_Leff']:.1f} MeV; at L_eff = 0.6 R = {L_06R / 1e5:.1f} km "
          f"({100 * (L_06R / L_eff - 1):+.1f}%): {out['L0_at_Leff_0p6R']} (nan = outside 0-150 MeV)")

    fig, ax = plt.subplots(figsize=(6.4, 4.2))
    x, y = 100 * (frac - 1), np.array(curve, dtype=float)
    ok = np.isfinite(y)
    # keep the branch continuous with the calibrated point; past its end no L0 in 0-150 MeV fits
    jump = np.where(np.abs(np.diff(y[ok])) > 20)[0]
    last = jump[0] + 1 if len(jump) else ok.sum()
    xs, ys = x[ok][:last], y[ok][:last]
    ax.plot(xs, ys, color="#1f77b4", lw=2, marker="o", ms=2.5)
    ax.text(0.02, 0.04, "outside %.1f%% to %+.1f%% no L$_0$ in 0-150 MeV\nreproduces the 315 d period" % (xs[0], xs[-1]),
            transform=ax.transAxes, fontsize=8, color="0.3")
    ax.axhspan(60.5 - 10.1, 60.5 + 10.1, color="#ff7f0e", alpha=0.2, lw=0, label="quoted L$_0$ = 60.5 ± 10.1 MeV")
    ax.axvline(0, color="0.6", lw=1, ls="--")
    ax.set_xlabel("change in the effective vortex length L$_{\\rm eff}$ (%)")
    ax.set_ylabel("best-fitting L$_0$ for G1 (MeV)")
    ax.set_title("The G1 period trades L$_0$ against L$_{\\rm eff}$", loc="left", fontsize=11)
    ax.set_ylim(0, 100)
    ax.legend(frameon=False, fontsize=9, loc="upper left")
    ax.text(0.98, 0.04, f"{L0_per_pct:.0f} MeV per 1% of L$_{{\\rm eff}}$", transform=ax.transAxes, ha="right", fontsize=9,
            color="0.3")
    fig.tight_layout()
    (ROOT / "figures").mkdir(exist_ok=True)
    fig.savefig(ROOT / "figures" / "L0_vs_Leff.png", dpi=150)
    print("wrote results/leff_degeneracy.json, figures/L0_vs_Leff.png")


if __name__ == "__main__":
    main()
