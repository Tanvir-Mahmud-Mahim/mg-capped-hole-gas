"""The orbital (interference) rise of g in a perpendicular field of 9 T at 10 K (run_wal_check.py), with the
fits redone with the full interaction correction (run_full_interaction.py): spin flips (r = 0.10, alpha 0.15;
r = 0.15, alpha 0.40), the standard collision rate (alpha fitted) and collisions 4 and 8 times faster
(alpha 1.5, 2). Only the interference part; Mg alignment and Zeeman effects are in run_inplane_check.py.
usage: python3 scripts/run_full_orbital.py -> results/full_orbital.json (a few minutes)"""
import json
import os
import sys
import warnings

import numpy as np

warnings.filterwarnings("ignore")
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import run_full_interaction as fi  # noqa: E402
import run_microscopic as rm  # noqa: E402
import run_scaling_theory as st  # noqa: E402
import run_wal_check as W  # noqa: E402

R = os.path.join(HERE, "..", "results")
HB, QE = 1.054571817e-34, 1.602176634e-19


def main():
    ext = st.curves((10.0, 70.0), 56.0)
    out = {}
    for lab, kw in {"spin flips r=0.10, alpha=0.15": dict(alpha=0.15, smag=0.10),
                    "spin flips r=0.15, alpha=0.40": dict(alpha=0.40, smag=0.15),
                    "standard rate, alpha fitted": dict(),
                    "collisions x4, alpha=1.5": dict(alpha=1.5, cphi=4.0),
                    "collisions x8, alpha=2": dict(alpha=2.0, cphi=8.0)}.items():
        o, p = fi.fit(ext, rm.MET, mode="full", **kw)
        F, aa, kc, gds = p
        kw2 = {k: v for k, v in kw.items() if k != "alpha"}
        row = {"F": o["F"], "alpha_meV_nm": o["alpha_meV_nm"], "dg_9T_10K": {}}
        for n in ("D", "E", "P3"):
            gd = gds[n]
            so = rm.tau_so_ratio(n, gd, aa)
            y = 0.0 if not np.isfinite(so) else 1 / so
            l = gd / rm.KF[n] * 1e-9
            btr = HB / (2 * QE * l ** 2)
            tpt = fi.g_full(10.0, rm.EF[n], gd, F, so=so, mode="full", **kw2)[1]
            row["dg_9T_10K"][n] = fi.r3(W.dg_curve(np.array([9.0 / btr]), 1 / tpt, y, kw.get("smag", 0.0))[0])
        out[lab] = row
        print(lab, row, flush=True)
    json.dump(out, open(os.path.join(R, "full_orbital.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
