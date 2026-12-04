"""How interface-roughness-limited and neutral-Mg-limited conductance depend on hole density
(heavy band, m = 1.9 m0, two-band screening as in run_budget.py, Delta = 0.3 nm,
Lambda = 1.5 nm; neutral Mg 1e19 cm^-3, s = 1). Roughness: g falls with p (the field pressing
the holes on the interface grows with p); neutral: g = pi p / (10 a_B N) grows with p.
usage: python3 scripts/check_ir_density.py -> results/ir_vs_p.json"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
src = open(os.path.join(HERE, "run_budget.py")).read().split("out = {}")[0]
ns = {"__file__": os.path.join(HERE, "run_budget.py")}
exec(compile(src, "run_budget", "exec"), ns)
out = {}
for p in (2.9e12, 4.7e12, 9.6e12, 1.2e13):
    bands = [{"n_s_cm2": p, "m_over_m0": 1.9}]
    g_ir = ns["g_of"](bands, ns["ir_rate"](bands, p, 0.3e-9, 1.5e-9))
    g_n = ns["g_of"](bands, ns["erginsoy"](bands, 1e19, 1))
    out["%.1e" % p] = {"g_roughness": g_ir, "g_neutral": g_n}
    print("p=%.1e  g(roughness 0.3 nm) = %.1f   g(neutral Mg 1e19) = %.2f" % (p, g_ir, g_n))
json.dump(out, open(os.path.join(HERE, "..", "results", "ir_vs_p.json"), "w"), indent=1)
