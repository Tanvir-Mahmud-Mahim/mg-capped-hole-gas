"""How far is a real etched GaN p-channel from the limit that heat sets?

Resistance of the channel under the gate (Kim et al., Solid-State Electron. 238, 109407 (2026), data/gan_etched_gate_kims2026.json) per square, against the same wafer where it is not etched
and against the heat part of 1e13 holes per cm^2. The number of holes under the gate is not known, so the last ratio is only a comparison of sizes.
usage: python3 scripts/run_etched_gate.py -> results/etched_gate.json"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import run_clean_heat as ch  # noqa: E402

r3 = lambda v: float("%.3g" % v)  # noqa: E731


def main():
    d = json.load(open(os.path.join(HERE, "..", "data", "gan_etched_gate_kims2026.json")))
    L = d["gate length (um)"] * 1e-3
    v = [c[0] / L for c in d["channel (kOhm mm) at 0.05, 0.03, 0.02 mA/mm"]]        # kOhm per square at 25 C
    heat = ch.resistance(1e13, 290) / 1e3
    o = {"channel under the gate, 25 C (MOhm per square)": [r3(x / 1e3) for x in v], "over the layers not etched": [r3(x / d["sheet resistance not etched (kOhm)"]["25"]) for x in v],
         "heat part of 1e13 holes, 290 K (kOhm)": r3(heat), "channel over this heat part": [r3(x / heat) for x in v]}
    w = json.load(open(os.path.join(HERE, "..", "data", "gan_cold_pfet_wangyj2023.json")))["transistor with AlN, 300 K"]
    c = (w["on-resistance at -12 V (Ohm mm)"] - 2 * w["contact (Ohm mm)"] - w["source and drain sides (um)"] * 1e-3 * w["sheet resistance (Ohm)"]) / (w["gate length (um)"] * 1e-3)
    o["transistor of Wang et al. (2023), channel (MOhm per square), over the layers not etched"] = [r3(c / 1e6), r3(c / w["sheet resistance (Ohm)"])]
    json.dump(o, open(os.path.join(HERE, "..", "results", "etched_gate.json"), "w"), indent=1)
    return o


if __name__ == "__main__":
    print(json.dumps(main(), indent=1))
