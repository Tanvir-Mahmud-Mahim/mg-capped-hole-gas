"""How close can one neutral Mg come to the 2D quantum limit?

The strongest neutral Mg in the gas of sample E (heights 0.2 to 0.9 nm above the interface) is
computed with the hydrogen-like target of run_neutral_2d.py, as a fraction of the s-wave limit
4/k of the transport cross section, (a) against the acceptor radius a* (0.2 to 1.2 nm; the two
physical estimates are 0.29 nm, hydrogenic with m = 1.9 m0, and 0.41 nm, from E_A = 0.17 eV), and
(b) against the mass of the scattered hole (1 to 2.3 times 1.89 m0, the target kept fixed):
interactions can make the quasiparticle mass heavier at r_s = 6 to 16, by about 2.3 times in GaAs
hole gases (Sfigakis et al., arXiv:2602.12440).
usage: python3 scripts/run_strength_scan.py -> results/strength_scan.json"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "src"))
import run_neutral_2d as N  # noqa: E402
from holegas.prb import scatter2d as S2  # noqa: E402
from holegas.prb.constants import HBAR, M0  # noqa: E402

Z0 = (0.2, 0.4, 0.6, 0.9)
M_H, M_BAND = 1.9, 1.89


def strongest(k, m_scat, z, w, a):
    ha = HBAR ** 2 / (M_H * M0 * (a * 1e-9) ** 2)
    return max(N.sigma_centre(k, m_scat * M0, z, w, z0, a, ha) * k / 4 for z0 in Z0)


def main():
    pr = N.profile("Zheng E / Ng")
    z, w = pr["z"], pr["w"]
    sh = N.SH["Zheng E / Ng"]
    k = S2.fermi_wavevector((1 - sh["light_share"]) * N.SAMP["Zheng E / Ng"]["p2DHG"])
    out = {"sample": "Zheng E / Ng", "heights_nm": list(Z0), "radius_scan": {}, "mass_scan": {}}
    for a in (0.2, 0.29, 0.41, 0.55, 0.7, 0.9, 1.2):
        out["radius_scan"]["%.2f" % a] = round(strongest(k, M_BAND, z, w, a), 3)
        print("a* = %.2f nm: strongest / limit = %.3f" % (a, out["radius_scan"]["%.2f" % a]), flush=True)
    for a in (0.29, 0.41):
        row = {}
        for fm in (1.0, 1.5, 2.0, 2.3):
            row["%.1f" % fm] = round(strongest(k, fm * M_BAND, z, w, a), 3)
        out["mass_scan"]["a=%.2f" % a] = row
        print("a* = %.2f nm, mass factors 1 / 1.5 / 2 / 2.3:" % a, row, flush=True)
    json.dump(out, open(os.path.join(HERE, "..", "results", "strength_scan.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
