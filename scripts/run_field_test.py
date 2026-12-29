"""Does interference stop the holes where g is below 1? A magnetic field undoes interference, so it should then make the gas conduct better.

data: sample P of Yamada et al. 2024 (data/gan_field_yamada2024.json), a GaN hole gas with g = 0.65 at room temperature: g in the cold and its change up to 15 T.
expected: conductance of squares of a gas of single holes among random obstacles (square lattice, step 0.8 nm, wide clean leads on two sides, transmission by recursive Green functions, both spins), with interference and nothing else.
   The field enters as a phase of the hops. Strength of the obstacles W (in units of the hop) and size L of the square (the length over which a hole keeps its phase) are not known, so all pairs that give the measured typical g in the cold (0.03 to 0.25) are used, and of these the ones that
   start from g of 0.5 or more in small squares of 16 nm, as interference that does the whole job must. Densities 1.0 and 1.3e13 cm^-2 (oscillations, Hall); the mass drops out. Change of the mean of ln g with the field in the same obstacles. Left out: spins turned by the field, and repulsion between the holes.
check: a clean strip must carry two units of g per open channel, and the result must not depend on the sign of the field.
spins: the same for the settings in which interference does the whole job, with the energy that the field gives to the spins (up and down holes shifted by half of g_s mu_B B each, g_s = 2 and 4, 1.74 and 3.5 meV at 15 T).
usage: python3 scripts/run_field_test.py [data check expected spins] -> results/field_test.json (about 35 min on two cores)"""
import json
import os
import sys
from multiprocessing import Pool

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "..", "results", "field_test.json")
A, H, QE, PHI0 = 0.8, 25812.807, 1.602176634e-19, 4135.667696                    # nm, ohm, C, T nm^2
r3 = lambda v: float("%.3g" % v)  # noqa: E731


def transmission(eps, E, flux):
    """g (both spins) of a rectangle; eps: energies of the sites (M rows, L columns), E above the band edge, both in units of the hop; flux per cell in flux quanta"""
    M, L = eps.shape
    y, n, one = np.arange(M) - (M - 1) / 2, np.arange(1, M + 1), np.eye(M)
    H0 = 4 * one - np.eye(M, k=1) - np.eye(M, k=-1)
    U = np.sqrt(2 / (M + 1)) * np.sin(np.pi * np.outer(n, n) / (M + 1))
    x = (E - 4 + 2 * np.cos(np.pi * n / (M + 1))) / 2 + 0j
    q = np.sqrt(x ** 2 - 1)
    a, b = x + q, x - q
    S = (U * np.where(np.abs(x) < 1, np.where(a.imag < 0, a, b), np.where(np.abs(a) < 1, a, b))) @ U.T   # lead
    gam, V = 1j * (S - S.conj().T), np.exp(2j * np.pi * flux * y)
    g = np.linalg.inv(E * one - H0 - np.diag(eps[:, 0]) - S - (S if L == 1 else 0))
    G = g
    for j in range(1, L):
        g = np.linalg.inv(E * one - H0 - np.diag(eps[:, j]) - (V.conj()[:, None] * g) * V[None, :] - (S if j == L - 1 else 0))
        G = -(G * V[None, :]) @ g
    return 2 * float(np.real(np.trace(gam @ G @ gam @ G.conj().T)))


def sample(a):
    seed, L, W, E, fields = a
    eps = W * (np.random.default_rng(seed).random((L, L)) - 0.5)
    return [transmission(eps, E, b * A * A / PHI0) for b in fields]


def data():
    d = json.load(open(os.path.join(HERE, "..", "data", "gan_field_yamada2024.json")))["P"]
    q = d["room temperature, Hall"]
    R = {float(k): np.mean(v) for k, v in d["R_xx at 1.6 to 5 K (kOhm), Fig. 2(a), field up and field down"].items()}
    return {"g at room temperature": r3(QE * q["p_1e13"] * 1e13 * q["mobility"] * H), "g in the cold, R_xx per square, or raw (4.53 times more)": [r3(H / R[0] / 1e3), r3(H / R[0] / 1e3 / 4.532)],
            "change of the conductance at 1, 5, 10, 15 T (%)": [r3(100 * (R[0] / R[b] - 1)) for b in (1, 5, 10, 15)]}


def check():
    e, E = np.zeros((20, 20)), 0.52
    n = int(np.sum(np.abs((E - 4 + 2 * np.cos(np.pi * np.arange(1, 21) / 21)) / 2) < 1))
    x = [sample((3, 30, 5.0, E, (b,)))[0] for b in (15, -15)]
    return {"clean strip": [r3(transmission(e, E, 0)), 2 * n], "15 T and -15 T": [r3(v) for v in x]}


def expected(fields=(0, 5, 15)):
    o, keep, full = {}, [], []
    with Pool(2) as P:
        for p in (1.3, 1.0):
            E = 2 * np.pi * p * 0.1 * A ** 2                                          # E_F over the hop, the same for every mass
            for W in (4, 4.5, 5, 6):
                for L in (20, 30, 45, 65, 100, 150):
                    number = 200 if L < 100 else 100
                    x = np.log(np.maximum(P.map(sample, [(s, L, W, E, fields) for s in range(number)]), 1e-30))
                    d = x[:, 1:] - x[:, :1]
                    g, c, e = float(np.exp(x[:, 0].mean())), d.mean(0), d.std(0) / number ** 0.5
                    first = g if L == 20 else first
                    o["p %g, W %g, L %g nm" % (p, W, L * A)] = {"typical g": r3(g), "change of ln g at 5 and 15 T": [r3(v) for v in c], "error": [r3(v) for v in e]}
                    if 0.03 < g < 0.25:
                        keep.append((g, *c))
                        if first >= 0.5:
                            full.append((g, *c))
                    print(p, W, L * A, r3(g), c.round(3), e.round(3), flush=True)
    for lab, k in {"typical g of 0.03 to 0.25": keep, "and g of 0.5 or more in 16 nm": full}.items():
        k = np.array(k)
        o[lab] = {"settings": len(k), "change of the conductance at 5 T (%), least, median, most": [r3(100 * (np.exp(f(k[:, 1])) - 1)) for f in (np.min, np.median, np.max)],
                  "at 15 T (%)": [r3(100 * (np.exp(f(k[:, 2])) - 1)) for f in (np.min, np.median, np.max)]}
    return o


def spin_job(a):
    seed, L, W, E, B, shifts = a
    eps = W * (np.random.default_rng(seed).random((L, L)) - 0.5)
    return [transmission(eps, E, 0)] + [sum(transmission(eps, E * (1 + s * d), B * A * A / PHI0) for s in (1, -1)) / 2 for d in shifts]


def spins(B=15, number=100):
    o = {}
    with Pool(2) as P:
        for p, W, L in ((1.3, 4.5, 100), (1.3, 4.5, 150), (1.0, 4, 150)):
            E, EF = 2 * np.pi * p * 0.1 * A ** 2, 2 * np.pi * 38.1 / 1.9 * p * 0.1            # over the hop; meV for a mass of 1.9
            sh = [g * 0.0578838 * B / 2 / EF for g in (0, 2, 4)]
            x = np.log(np.maximum(P.map(spin_job, [(s, L, W, E, B, sh) for s in range(number)]), 1e-30))
            d = x[:, 1:] - x[:, :1]
            o["p %g, W %g, L %g nm" % (p, W, L * A)] = {"g grows at 15 T by a factor of, g_s = 0, 2, 4": [r3(v) for v in np.exp(d.mean(0))], "error of the logarithm": [r3(v) for v in d.std(0) / number ** 0.5]}
    return o


if __name__ == "__main__":
    out = json.load(open(OUT)) if os.path.exists(OUT) else {}
    for part in sys.argv[1:] or ("data", "check", "expected", "spins"):
        out[part] = {"data": data, "check": check, "expected": expected, "spins": spins}[part]()
        json.dump(out, open(OUT, "w"), indent=1)
        print(part, json.dumps(out[part], indent=0)[:9000], flush=True)
