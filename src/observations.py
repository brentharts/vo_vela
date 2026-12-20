"""
Observed Vela post-glitch periodicities, read once from data/, for every analysis script.

The periods and their errors are those of Grover et al. (2025), arXiv:2506.02100
(data/vela/glitches/vela_glitch_oscillations.csv). Scripts used to hard-code
G1 = 314.1 +/- 0.2 d; the paper gives 315 +/- 1 d.

Effective vortex length. The clamped-free calibration (alpha_cf0 = 0.08 in src/vortex.py)
gives omega proportional to 1/L, so the oscillating length is proportional to the period:
L_eff = 7.51 km at 314.1 d, i.e. L_PER_DAY = 7.51e5 / 314.1 cm per day. The earlier
hard-coded lengths (7.51, 8.22, 3.66 km) follow this rule to four digits. Note that L_eff
is set from the observed period, so a fit of L0 to the same period is calibrated, not
independent: it measures how the period moves with L0 at fixed L_eff.
"""
from __future__ import annotations

import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from data.load_data import load_vela_glitches  # noqa: E402

L_PER_DAY = 7.51e5 / 314.1          # cm of oscillating vortex per day of period


def observed():
    """{'G1': {'P_obs', 'sigma_P', 'L_eff' [cm], 'mjd', 'significance'}, 'G3a': ..., 'G3b': ...}"""
    df = load_vela_glitches()
    out = {}
    for _, r in df.iterrows():
        out[r["Glitch"]] = dict(P_obs=float(r["Period_days"]), sigma_P=float(r["Period_err_days"]),
                                L_eff=L_PER_DAY * float(r["Period_days"]), mjd=float(r["Date_MJD"]),
                                significance=float(r["Significance_sigma"]))
    return out


OBS = observed()

if __name__ == "__main__":
    for k, v in OBS.items():
        print(f"{k}: P = {v['P_obs']:.1f} +/- {v['sigma_P']:.1f} d, L_eff = {v['L_eff']/1e5:.3f} km, "
              f"{v['significance']:.1f} sigma")
