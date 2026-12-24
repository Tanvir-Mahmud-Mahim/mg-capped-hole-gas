"""How much does the calculated conductance of C depend on how fast the holes lose their phase?

Stuck holes conduct only when something scrambles their phase (hopping), so g falls when this gets rare. Elsewhere we take a damping of 0.3 to 1 k_B T, about the rate of hole-hole collisions in a
metal. In a gas of stuck holes this rate is not known and may be far lower. Here the settled sheets of run_spin_sheets.py are used with dampings from 0.05 to 1 k_B T.
Two kinds of disorder: 'known' centres only (site energies of neutral Mg and alloy, W = 23.4 meV) and 'extra', strong enough to give the measured g at 100 K (W = 70 meV).
Limits: the levels of a sheet are 0.1 meV apart (0.06 k_B T at 20 K), so smaller dampings mean nothing. 'size': equal spins, linear screening, sheets of 40 x 40 against 56 x 56 sites.
usage: python3 scripts/run_phase_breaking.py main sheets [pair] | size sheets -> results/phase_breaking.json"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import run_quantum_uneven as Q  # noqa: E402
import run_spin_sheets as ss  # noqa: E402

OUT = os.path.join(HERE, "..", "results", "phase_breaking.json")
CS = (0.05, 0.1, 0.3, 1.0)
ss.CS, ss.TS = CS, (100.0, 20.0)
r3 = np.vectorize(lambda v: float("%.3g" % v))


def size_job(a):
    K, W, L, seed = a
    S = Q.Sheet(K, L, K["A"], W, seed)
    out = []
    for T in ss.TS:
        V = np.fft.ifft2(np.fft.fft2(S.ext) / np.maximum(S.linear(T)[1], 0.3)).real
        out.append(ss.kubo(S, np.array([V, V]), T))
    return out


if __name__ == "__main__":
    from multiprocessing import Pool
    mode, ns, pair = sys.argv[1], int(sys.argv[2]), "pair" in sys.argv
    K = Q.kernel("C")
    K["A"] = 1.25
    K = Q.thick(K, Q.PAIR if pair else 1.0)
    dens = lambda k: k[..., 0] ** 2 / k[..., 1] + k[..., 1]  # noqa: E731
    if mode == "main":
        S0 = Q.Sheet({**K, "slabs": []}, 40, K["A"], 0.0, 0)
        clean = np.array([ss.kubo(S0, np.zeros((2, 40, 40)), T) for T in ss.TS])
    o = json.load(open(OUT)) if os.path.exists(OUT) else {}
    o["damping / k_B T"], o["T_K"] = CS, ss.TS
    for W, lab in ((70.0, "extra"), (23.4, "known")):
        with Pool(2) as pool:
            if mode == "main":
                r = pool.map(ss.job, [(K, W, s) for s in range(ns)], chunksize=1)
                g = {k: np.array([[t[k] for t in a] for a in r])for k in ("free", "equal")}
            else:
                g = {"%d x %d sites" % (L, L): np.array(pool.map(size_job, [(K, W, L, s) for s in range(ns)], chunksize=1))for L in (40, 56)}
        for k, v in g.items():
            key = "%s, %s%s, %s" % (mode, lab, ", pair" if pair else "", k)
            o[key] = {"sheets": ns, "g (T, damping)": r3(v[..., 0].mean(0)).tolist(), "error": r3(v[..., 0].std(0) / ns ** 0.5).tolist()}
            if mode == "main":
                rng = np.random.default_rng(1)
                bs = np.array([v[rng.integers(0, ns, ns)].mean(0) for _ in range(400)])
                o[key]["Hall over clean (T, damping)"] = r3(dens(v.mean(0)) / dens(clean)).tolist()
                o[key]["error of that"] = r3((dens(bs) / dens(clean)).std(0)).tolist()
                o[key]["unpaired"] = r3(np.mean([[t["unpaired"] for t in a] for a in r], 0)).tolist()
            print(key, o[key], flush=True)
        json.dump(o, open(OUT, "w"), indent=1)
