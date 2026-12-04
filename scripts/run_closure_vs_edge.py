"""How much the closure test depends on the size of the corrections to the Drude conductance.

run_closure.py adds quantum corrections of 0.51 to 0.95 (in e^2/h) to the measured g to get the Drude g
behind the data. The mobility-edge picture (run_mobility_edge.py), fitted only to B and C, gives another
estimate of that Drude g, g_D: the value that the edge reduces to the measured g at the resistance
minimum. Here the lowest g that the Mg can give with every other allowance at its edge (closure.json,
and mg_in_aln.json for D with the AlN on top and Mg in it) is compared with both targets. For D the
impurity-limited g_D is g_D / 0.91 (phonons at most 9 per cent at 60 to 80 K, as in run_closure.py).
usage: python3 scripts/run_closure_vs_edge.py -> results/closure_vs_edge.json"""
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
R = os.path.join(HERE, "..", "results")
CL = json.load(open(os.path.join(R, "closure.json")))
ME = json.load(open(os.path.join(R, "mobility_edge.json")))["predictions"]
AL = json.load(open(os.path.join(R, "mg_in_aln.json")))


def r3(x):
    return float("%.3g" % x)


rows = {"Zheng E / Ng": ("Zheng E / Ng", CL["Zheng E / Ng"]["g_limit_all_allowances"], 1.0),
        "Zheng D, AlN below": ("Zheng D", CL["Zheng D AlN below"]["g_limit_all_allowances"], 0.91),
        "Zheng D, AlN on top": ("Zheng D", CL["Zheng D"]["g_limit_all_allowances"], 0.91),
        "Zheng D, AlN on top, Mg in AlN": ("Zheng D", AL["AlN on top, Mg in AlN"]["g_all_allowances"], 0.91),
        "Patelli 860C": ("P3", CL["Patelli 860C"]["g_limit_all_allowances"], 1.0)}
out = {}
for lab, (mkey, g_all, ph) in rows.items():
    gd = sorted(v["g_drude"] / ph for v in ME[mkey]["model"].values())
    ck = {"Zheng E / Ng": "Zheng E / Ng", "Patelli 860C": "Patelli 860C"}.get(lab, "Zheng D")
    tq = CL[ck]["drude_target_with_phonons"]
    out[lab] = {"g_lowest_from_Mg": g_all,
                "target_quantum_corrections": tq, "ratio_quantum_corrections": [r3(g_all / tq[1]), r3(g_all / tq[0])],
                "target_mobility_edge": [r3(x) for x in gd], "ratio_mobility_edge": [r3(g_all / gd[1]), r3(g_all / gd[0])]}
    print(lab, out[lab])
json.dump(out, open(os.path.join(R, "closure_vs_edge.json"), "w"), indent=1)
