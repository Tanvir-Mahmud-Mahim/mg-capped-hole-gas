"""Would one and the same spread of Al fit all wafers?

run_al_mixing.py and run_al_room.py compare each gas with its own range. But what is uncertain (how strongly neutral Mg and charges scatter, the quantum effects, the strength of the Al scattering) is mostly common to all gases.
Here the same position inside the ranges is taken for every gas: a (0 to 1) moves all Drude g from the low to the high end, b (0 to 1) all calculated g of the known centres, for every a and b.
Needed: N = pi p / 2 (1/g_D - 1/g_all), small centres at the quantum limit. Given: the 1 nm tail of Al at U = 0.8 eV, not hidden (the strongest case). need = N / given says how much of the strongest 1 nm tail a gas asks for;
a common factor for the strength of the Al scattering drops out of the ratio between two gases. P1 to P4 are pieces of one wafer and share one tail.
usage: python3 scripts/run_al_common.py -> results/al_common.json (about 10 min)"""
import json
import os

import numpy as np
import run_al_mixing as am
import run_graded_interface as G

P = {"P1": 6.3, "P2": 7.0, "P3": 9.1}                                            # 1e12 cm^-2, P1 as in budget_xc.json; P4 (7.4) lies between P2 and P3 and is read off a line

if __name__ == "__main__":
    mix, mc, bx, f = am.load("al_mixing.json"), am.load("missing_count.json"), am.load("budget_xc.json"), os.path.join(am.R, "al_common.json")
    out = {"tail 1 nm": {n: v for n, v in (json.load(open(f))["tail 1 nm"] if os.path.exists(f) else {}).items() if n in P}}          # finished stacks are kept; delete the file to repeat them
    for n, p in P.items():
        if n in out["tail 1 nm"]:
            continue
        lo, hi = 1e18, 3e19
        for _ in range(10):
            nb = np.sqrt(lo * hi)
            lo, hi = (nb, hi) if G.solve(G.make("Patelli 860C", False, 0.0, nb=nb), 0.0)["p"] < p * 1e12 else (lo, nb)
        kw = G.make("Patelli 860C", False, 0.0, nb=nb)
        ref, o = G.solve(kw, 0.0), G.solve(kw, 1.0)
        dI, left = o["I"] - ref["I"], bx[n]["alloy_rate_left_if_hidden"]
        out["tail 1 nm"][n] = [am.r3(v) for v in (am.centres(dI, 1.87, 0.6) * left, am.centres(dI, 1.87, 0.6), am.centres(dI, 1.87, 0.8))] + [am.r3(ref["p"] / 1e12), bool(o["converged"])]
        print(n, out["tail 1 nm"][n], flush=True)
    a2, a3 = (np.array(out["tail 1 nm"][n][:3]) for n in ("P2", "P3"))
    out["tail 1 nm"]["P4"] = [am.r3(v) for v in a2 + (a3 - a2) * (7.4 - 7.0) / (9.1 - 7.0)]
    PIECES = ("P1", "P2", "P3", "P4")
    for n in ("C", "D, AlN below", "D, AlN on top", "E"):
        out["tail 1 nm"][n] = mix[n]["tail 1 nm"]["centres added (1e12 cm^-2), U = 0.6 eV hidden, 0.6, 0.8"]
    b = mix["room in B and P1 (1e12 cm^-2)"]["B"]["tail 1 nm"]
    out["tail 1 nm"]["B"] = b
    key = "missing small centres at the quantum limit (1e12 cm^-2)"
    ab = np.linspace(0, 1, 21)
    A, Bb = np.meshgrid(ab, ab, indexing="ij")
    need = {}
    for n, t in out["tail 1 nm"].items():
        gd, ga = bx[n]["g_Drude"], bx[n]["g_all"]
        x = 1 / (gd[0] + A * (gd[1] - gd[0])) - 1 / (ga[0] + Bb * (ga[1] - ga[0]))
        c = mc[n][key][1] / (1 / gd[0] - 1 / ga[1])                            # pi p / 2, from the stored upper end
        need[n] = c * x / t[2]
    out["need, in units of the strongest 1 nm tail: smallest, middle, largest"] = {n: [am.r3(v) for v in (x.min(), x[10, 10], x.max())] for n, x in need.items()}
    wafer = np.mean([need[n] for n in PIECES], axis=0)
    out["one wafer, mean of P1 to P4"] = [am.r3(v) for v in (wafer.min(), wafer[10, 10], wafer.max())]
    out["difference between a gas and the wafer of P1 to P4, same assumptions: smallest, middle, largest"] = {n: [am.r3(v) for v in ((need[n] - wafer).min(), (need[n] - wafer)[10, 10], (need[n] - wafer).max())] for n in need if n not in PIECES}
    ok = wafer > 0
    out["ratio to the wafer of P1 to P4 where that needs any: smallest, middle"] = {n: [am.r3((need[n][ok] / wafer[ok]).min()), am.r3(need[n][10, 10] / wafer[10, 10])] for n in need if n not in PIECES}
    room = mix["room in B and P1 (1e12 cm^-2)"]                                  # how long a tail each gas asks for in the middle of the ranges, at the strongest scattering of the Al
    wide = {n: (room[n] if n in room else mix[n]) for n in ("B", "P1", "C", "D, AlN below", "D, AlN on top", "E")}
    out["length of the tail (nm) asked for in the middle of the ranges; share of the gap that 2 nm fill"] = {}
    for n, v in wide.items():
        N = [0.0] + [(v["tail %s nm" % w] if n in room else v["tail %s nm" % w]["centres added (1e12 cm^-2), U = 0.6 eV hidden, 0.6, 0.8"])[2] for w in ("0.5", "1", "2")]
        mid = need[n][10, 10] * out["tail 1 nm"][n][2] if n != "P1" else wafer[10, 10] * out["tail 1 nm"]["P1"][2]
        out["length of the tail (nm) asked for in the middle of the ranges; share of the gap that 2 nm fill"][n] = [am.r3(np.interp(mid, N, [0, 0.5, 1, 2])) if mid <= N[-1] else "more than 2", am.r3(N[-1] / mid)]
    json.dump(out, open(f, "w"), indent=1)
    print(json.dumps(out, indent=1))
