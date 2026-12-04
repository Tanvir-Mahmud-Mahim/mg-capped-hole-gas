"""Fast checks of the building blocks. Run with: python3 -m pytest -q tests"""
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "src"))

from holegas import materials as M  # noqa: E402
from holegas import transport as T  # noqa: E402


def test_polarization_charge_bfv():
    # Ambacher et al. (2000) give about 1.1e13 e/cm^2 at Al0.2Ga0.8N/GaN
    assert abs(abs(M.sheet_charge_cm2(0.2, "BFV")) - 1.10e13) < 0.03e13


def test_h_over_e2():
    assert abs(T.H_OVER_E2 - 25812.807) < 0.01


def test_erginsoy_closed_form():
    # g = pi p / (10 a_B N) for one band limited by neutral impurities
    p, n3, m = 1.0e13, 1.0e19, 1.9
    rate = T.erginsoy_inv_tau(n3, m)
    from holegas.prb.constants import HBAR, M0, Q
    g = p * 1e4 * Q ** 2 / (m * M0 * rate) * T.H_OVER_E2
    a_b = 0.0529177e-9 * 10.4 / m
    assert math.isclose(g, math.pi * p * 1e4 / (10 * a_b * n3 * 1e6), rel_tol=2e-3)
