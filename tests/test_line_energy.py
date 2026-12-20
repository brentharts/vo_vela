"""Tests for the closed-form vortex line energy (scripts/vortex_line_energy.py)."""
import sys
from pathlib import Path

import numpy as np
import pytest
from scipy import integrate
from scipy.special import j0

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "scripts"))
import vortex_line_energy as vle  # noqa: E402


@pytest.mark.parametrize("b", [0.3, 1.0, 5.0, 40.0])
def test_closed_form_matches_quadrature(b):
    s = 1.0
    f = lambda k: (1 - j0(k * b)) * np.exp(-(k * s) ** 2) / k
    num = sum(integrate.quad(f, lo, hi, limit=400)[0] for lo, hi in ((0, 1), (1, 4), (4, 12)))
    assert abs(num - float(vle.I_line(b, s))) / num < 1e-6


def test_limits():
    assert abs(float(vle.I_line(1e-3, 1.0)) - (1e-3) ** 2 / 8) < 1e-12
    big = 1e6
    assert abs(float(vle.I_line(big, 1.0)) - (np.log(big / 2) + vle.GAMMA_E / 2)) < 1e-9


def test_ladder_reproduces_both_estimates():
    rows = dict(vle.ladder())
    first = list(rows.values())[0]
    last = list(rows.values())[-1]
    assert 0.6e-3 < first < 0.9e-3          # the 0.73 mm of glitch_mass_displacement.py
    assert 200 < last < 350                 # the 270 m of the paper
