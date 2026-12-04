"""Material parameters for coherent Al(x)Ga(1-x)N/GaN stacks on a relaxed GaN buffer.

Two sets of polarization constants are provided so that every result can be
checked against both:

* "BFV": Bernardini, Fiorentini and Vanderbilt, Phys. Rev. B 56, R10024 (1997)
  (spontaneous polarization and piezoelectric constants), with the elastic
  ratios C13/C33 used by Ambacher et al., J. Appl. Phys. 87, 334 (2000).
* "HSE": Dreyer, Janotti, Van de Walle and Vanderbilt, Phys. Rev. X 6, 021038
  (2016), zinc-blende-referenced spontaneous polarization and proper
  piezoelectric constants.

For a coherent interface both references give the same bound charge to first
order in the strain (Dreyer et al. 2016), so only the ZB-referenced numbers are
needed here.
"""

import numpy as np

# lattice constants (Angstrom), gaps at 300 K (eV), static dielectric constants
A_LAT = {"GaN": 3.189, "AlN": 3.112}
EG300 = {"GaN": 3.43, "AlN": 6.10}
EG_BOWING = 0.7          # eV, as in the misfit-polarization project
VBO_FRACTION = 0.3       # share of the gap difference in the valence band

CONSTANTS = {
    "BFV": {"GaN": {"Psp": -0.029, "e31": -0.49, "e33": 0.73, "C13": 103.0, "C33": 405.0},
            "AlN": {"Psp": -0.081, "e31": -0.60, "e33": 1.46, "C13": 108.0, "C33": 373.0}},
    "HSE": {"GaN": {"Psp": -0.035, "e31": -0.551, "e33": 1.020, "C13": 103.0, "C33": 405.0},
            "AlN": {"Psp": -0.090, "e31": -0.676, "e33": 1.569, "C13": 108.0, "C33": 373.0}},
}


def alloy(x, consts="BFV", vbo=VBO_FRACTION, a_sub=None):
    """Coherent Al(x)Ga(1-x)N on a relaxed substrate of in-plane lattice constant a_sub
    (Angstrom; default relaxed GaN). Returns the parameters that the solver needs.
    Band edges are relative to the unstrained GaN valence band maximum; the strain
    shift of the band edges is not included (it is small next to the offsets used)."""
    c = CONSTANTS[consts]
    lin = lambda k: x * c["AlN"][k] + (1 - x) * c["GaN"][k]
    a = x * A_LAT["AlN"] + (1 - x) * A_LAT["GaN"]
    a_s = A_LAT["GaN"] if a_sub is None else a_sub
    eps_xx = (a_s - a) / a                               # coherent on the substrate
    Ppz = 2 * eps_xx * (lin("e31") - lin("e33") * lin("C13") / lin("C33"))
    eg = x * EG300["AlN"] + (1 - x) * EG300["GaN"] - EG_BOWING * x * (1 - x)
    dEv = -vbo * (eg - EG300["GaN"])                     # AlGaN valence band lies lower
    return {"x": x, "P": lin("Psp") + Ppz, "Psp": lin("Psp"), "Ppz": Ppz,
            "Eg": eg, "Ev": dEv, "Ec": dEv + eg, "eps_r": 10.4 - 0.3 * x}


def gan():
    return alloy(0.0)


def sheet_charge_cm2(x, consts="BFV"):
    """Bound charge at the lower Al(x)Ga(1-x)N/GaN interface (AlGaN on top), in e/cm^2.
    The upper GaN/AlGaN interface carries the same charge with opposite sign."""
    s = gan_P(consts) - alloy(x, consts)["P"]
    return s / 1.602176634e-19 * 1e-4


def gan_P(consts="BFV"):
    return CONSTANTS[consts]["GaN"]["Psp"]
