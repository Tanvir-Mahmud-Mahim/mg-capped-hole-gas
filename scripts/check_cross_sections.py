"""Exact (partial-wave) and Born transport cross sections of an ionized Mg acceptor at distance
d from a two-band hole gas of 1.2e13 cm^-2 (90 % heavy holes of 1.9 m0, 10 % light holes of
0.45 m0). Also checks k_F l = 6.75 for all centres at 0.5 nm with density equal to p (heavy
band), the value of the earlier test (6.73).
usage: python3 scripts/check_cross_sections.py -> results/cross_sections_p1.2e13.json"""
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "src"))
from holegas import transport as T  # noqa: E402
from holegas.prb import scatter2d as S  # noqa: E402

p = 1.2e13
gas = T.Gas([(0.9 * p, 1.9), (0.1 * p, 0.45)])
st = T.cross_section(gas, 0, -1, 0.5)
k = S.fermi_wavevector(0.9 * p)
print("check k_F l (earlier test 6.73):", k / (p * 1e4 * st))
ds = np.array([0.0, 0.25, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 4.0, 6.0, 8.0, 12.0])
t = time.time()
sig = {(b, d): T.cross_section(gas, b, -1, d) for b in (0, 1) for d in ds}
sig_b = {(b, d): T.cross_section(gas, b, -1, d, born=True) for b in (0, 1) for d in ds}
print("cross sections done in %.0f s" % (time.time() - t))
for b in (0, 1):
    print("band", b, ["%.2g" % (sig[(b, d)] * 1e9) for d in ds], "nm (exact)")
    print("      ", ["%.2g" % (sig_b[(b, d)] * 1e9) for d in ds], "nm (Born)")
json.dump({"p": p, "ds": ds.tolist(),
           "exact": {f"{b}_{d}": sig[(b, d)] for b in (0, 1) for d in ds},
           "born": {f"{b}_{d}": sig_b[(b, d)] for b in (0, 1) for d in ds}},
          open(os.path.join(HERE, "..", "results", "cross_sections_p1.2e13.json"), "w"))
