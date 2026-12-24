"""Resistance that lattice vibrations (acoustic phonons) add to a hole gas, with the published strength.

Chaudhuri et al., arXiv:2106.15952 (Eq. 2), for the undoped GaN/AlN hole gas: mobility 16 e rho v^2 hbar^3 / (3 k_B T D^2 m^2 b), b = (33 m e^2 p / 8 hbar^2 eps)^(1/3),
rho = 6.15e3 kg/m^3, v = 7963 m/s, D = 6.2 eV, m = 2.0 m_0, eps = 8.9: about 60 cm^2/Vs at 300 K and 5e13 cm^-2. Below about 100 K the holes can no longer emit or absorb the
phonons they would need to turn round; bg() takes this into account (Bloch-Grueneisen for vibrations along the gas, equal to 1 when warm).
Up to 1.49.0/1.50.0 the strength was bounded instead by the nearly flat resistance of sample E (262 Ohm at 90 K). That was wrong: in E the interaction and interference
can hide the phonons. The published strength is 5.5 times larger, and no number is fitted. STRENGTH multiplies it (for tests)."""
import numpy as np

E, HB, KB, M0, E0 = 1.602176634e-19, 1.054571817e-34, 1.380649e-23, 9.1093837e-31, 8.8541878e-12
RHO, V, D, M, EPS = 6.15e3, 7963.0, 6.2, 2.0, 8.9
STRENGTH = 1.0
_u = np.linspace(1e-4, 1 - 1e-6, 4000)


def mu_warm(p, T):
    """phonon-limited mobility (cm^2/Vs) of a warm gas; p in cm^-2"""
    b = (33 * M * M0 * E ** 2 * p * 1e4 / (8 * HB ** 2 * EPS * E0)) ** (1 / 3)
    return 16 * E * RHO * V ** 2 * HB ** 3 / (3 * KB * T * (D * E) ** 2 * (M * M0) ** 2 * b) * 1e4


def bg(p, T, v=None):
    """share of the warm rate that is left at T"""
    z = 2 * HB * np.sqrt(2 * np.pi * p * 1e4) * (v or V) / KB / T
    x = z * _u
    n = 1 / np.expm1(np.clip(x, 1e-12, 700))
    w = _u ** 2 / np.sqrt(1 - _u ** 2)
    return float(np.sum(w * x ** 2 * n * (n + 1)) / np.sum(w))


def resistance(p, T):
    """added sheet resistance (Ohm)"""
    return STRENGTH * bg(p, T) / (E * p * mu_warm(p, T))
