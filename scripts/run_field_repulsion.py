"""What does a magnetic field do to holes that are locked in place by their repulsion?

The settled sheets of run_screened_exchange.py for C and B (stuck: many holes locked by exchange; moving: cooled from 100 K) are put into a field of up to about 15 T, as in run_exchange_hall.py. Two effects are included:
 the phase that the field adds to every hop (this is what undoes interference), and the energy that it gives to the spins (g factor 2, up and down shifted by half of 2 mu_B B each).
The states themselves are kept as they were without the field, so a slow turning of the locked spins is left out. g without the share of a clean sheet taken out, damping 0.3 and 1 k_B T. A whole number of flux quanta must go through a repeating sheet, so the fields are fixed by its size.
Measured, for comparison: -1.3 % at 15 T in sample P of Yamada et al. 2024 at 1.6 to 5 K (run_field_test.py). That gas is colder and has more holes than C and B, so sign and size can be compared, not more.
usage: python3 scripts/run_field_repulsion.py name:W:mode:L:sheets:T ... -> results/field_repulsion.json (about 1 h for the runs listed in ALL; no argument runs them)"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import run_exchange as X  # noqa: E402
import run_exchange_hall as EH  # noqa: E402
import run_quantum_uneven as Q  # noqa: E402
import run_screened_exchange as SX  # noqa: E402

OUT = os.path.join(HERE, "..", "results", "field_repulsion.json")
MUB, PHI0 = 0.0578838, 4135.6677                                                  # meV/T, T nm^2
ALL = ("C:130:stopped:18:12:20", "B:50:stopped:18:12:20", "C:130:screened:18:12:20", "B:50:screened:18:12:20", "C:130:stopped:18:12:10", "B:50:stopped:18:12:10", "C:130:stopped:24:4:20")


def fluxes(n, L):
    b = PHI0 / (L * 0.53 / Q.kernel(n)["kF"]) ** 2
    return b, [f for f in range(1, 9) if f * b < 17.5]


def job(a):
    n, W, seed, mode, L, T = a
    Ts = (T,) if mode == "stopped" else tuple(t for t in SX.TS if t > T) + (T,)
    Hs = SX.sheet((n, W, seed, 0.5, Ts, L, mode + " hamiltonians"))[-1][0]
    num, kT, (b, fl), out = Q.Sheet(Q.kernel(n), L, 0.53 / Q.kernel(n)["kF"], W, seed, True).num, Q.KB * T, fluxes(n, L), []
    for f in [0] + fl:
        for z in (0, 1):
            out.append(EH.kubo([h + s * z * MUB * b * f * np.eye(L * L) for h, s in zip(Hs, (1, -1))], L, num, kT, f)[:, 0])
    return np.array(out).reshape(-1, 2, 2)                                           # field, without and with spins, damping


def main(key):
    from multiprocessing import Pool
    n, W, mode, L, ns, T = key.split(":")
    L, ns, T = int(L), int(ns), float(T)
    with Pool(2) as pool:
        r = np.array(pool.map(job, [(n, float(W), 40 + s, mode, L, T) for s in range(ns)], chunksize=1))
    b, fl = fluxes(n, L)
    c = lambda q: 100 * (q.mean(0)[1:] / q.mean(0)[:1] - 1)  # noqa: E731
    e = np.array([c(r[np.random.default_rng(k).integers(0, ns, ns)]) for k in range(400)]).std(0)
    v = {"field (T)": [X.r3(b * f) for f in fl], "g without field, damping 0.3 and 1 k_B T": [X.r3(q) for q in r.mean(0)[0, 0]],
         "change of g (%), phase of the hops only": [[X.r3(q), X.r3(w)] for q, w in zip(c(r)[:, 0, 0], e[:, 0, 0])], "change of g (%), with the spins": [[X.r3(q), X.r3(w)] for q, w in zip(c(r)[:, 1, 0], e[:, 1, 0])],
         "the same with damping 1 k_B T": [[X.r3(q) for q in c(r)[:, z, 1]] for z in (0, 1)]}
    o = json.load(open(OUT)) if os.path.exists(OUT) else {}
    o[key] = v
    json.dump(o, open(OUT, "w"), indent=1)
    print(key, json.dumps(v), flush=True)


if __name__ == "__main__":
    for k in sys.argv[1:] or ALL:
        main(k)
