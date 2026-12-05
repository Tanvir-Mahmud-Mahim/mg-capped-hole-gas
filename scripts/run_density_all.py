"""Model hole densities for every sample in data/samples.json, at the temperature of the
measurement, with and without the Mg measured in the barrier, for both sets of
polarization constants. usage: python3 scripts/run_density_all.py -> results/density_all.json"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "src"))
from holegas import build as B  # noqa: E402

S = json.load(open(os.path.join(HERE, "..", "data", "samples.json")))
OUT = os.path.join(HERE, "..", "results", "density_all.json")
out = json.load(open(OUT)) if os.path.exists(OUT) else {}
only = sys.argv[1:]          # optional sample names; results are merged into the json file
for name, s in S.items():
    if name.startswith("_") or "T_meas" not in s or (only and name not in only):     # data tables have no T_meas
        continue
    out.setdefault(name, {})
    for consts in ("BFV", "HSE"):
        for with_mg in ((False, True) if s.get("nMg_bar") else (False,)):
            key = "%s_%s" % (consts, "barrierMg" if with_mg else "noMg")
            if key in out[name]:
                continue
            if s.get("gan_on_aln"):
                mg = dict(t_mg=s["Mg_top_nm"], Na_mg=s["Mg_sheet"] / (s["Mg_top_nm"] * 1e-7)) if s.get("Mg_top_nm") else {}
                st = B.gan_on_aln(s["t_gan"], phi_B=2.2, consts=consts, T=float(s["T_meas"]), **mg)
            else:
                kw = dict(x_bar=s["x"], t_bar=s["t_bar"], t_p=s["t_p"], Na_p=s["Na_p"],
                          t_uid=s.get("t_uid", 0.0), t_pp=s.get("t_pp", 0.0), Na_pp=s.get("Na_pp", 0.0),
                          T=float(s["T_meas"]), phi_B=2.2, t_buf=250.0, consts=consts)
                if s.get("x_il"):
                    kw.update(x_interlayer=s["x_il"], t_interlayer=s["t_il"], interlayer_below=bool(s.get("il_below")))
                if with_mg:
                    kw["Na_bar"] = s["nMg_bar"] / (s["t_bar"] * 1e-7)
                st = B.stack(**kw)
            r = st.solve(tol=1e-5, max_outer=120)
            d = B.sheets(st, r) if not s.get("gan_on_aln") else {"p2DHG": r["pq_cm2"], "n2DEG": 0.0, "p_bulk": r["pc_cm2"]}
            out[name][key] = {"converged": r["converged"], "last_change_eV": r["last_change"], **d}
            json.dump(out, open(OUT, "w"), indent=1)
            print("%-22s %-14s conv=%s p2DHG=%.2e n2DEG=%.2e p_bulk=%.2e" % (name, key, r["converged"], d["p2DHG"], d["n2DEG"], d["p_bulk"]), flush=True)
