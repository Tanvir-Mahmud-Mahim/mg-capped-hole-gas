"""Were the holes of L as cold as the thermometer, and does the theory expect L to turn?

1. Warm holes. The vibrations that scatter the holes are also the ones that cool them. So the measured heat part fixes, without a model of the vibrations, how much power the holes can hand over.
   Allen, Phys. Rev. Lett. 59, 1460 (1987): with the strength G(w) of holes and vibrations (alpha^2 F)
       hbar/tau(T)  = 4 pi kT int dw/w G(w) (x / sinh x)^2, x = w / 2kT          (fitted to the heat part, 20 to 290 K, G >= 0 on a grid)
       P per hole   = 4 pi / hbar * N0 / p * int dw w^2 G(w) [n(w, Th) - n(w, T)], N0 / p = 1 / (2 E_F)
   The resistance weighs collisions by the change of direction (between 0 and 2), the cooling does not, so the power is good to about a factor of 2 either way (given as a range of 0.5 to 2).
   The power in a strip of length d at a voltage V along the sheet is P = e mu (V/d)^2.
   Li et al. do not print the voltage of their contact series. Their Fig. 3(c) shows that at 2 K the current of the transistor starts only near 3 to 4 V, and the series has gaps of 4 to 32 um.
2. Turn. Resistance of L from the theory of the spins (F of the six gases, one g_D set by the reading at 50 K) plus the heat part: where it is lowest, and how much it changes on the way down.
3. Spins that turn in all directions. The calculation gives a loss of spin in the plane of the layer only (0.3 to 0.5 % along the axis). Which equal loss per collision in all three directions would give the change of g
   below 50 K that is measured in Y1, Y2 (mean of both methods) and L, and what would the same number do to P1, P2 and P3?
usage: python3 scripts/run_warm_holes.py -> results/warm_holes.json"""
import json
import os

import numpy as np
import run_new_gases as n
import run_spin_tests as s
import run_spin_theory as t
from scipy.optimize import brentq, nnls

KB, HB, QE, M0 = 0.0861733, 0.6582120, 1.602176634e-19, 9.1093837e-31          # meV/K, meV ps
M, MU, R = 1.9, 1 / (1.602176634e-19 * 1e13 * 18900.0), n.R                 # cold mobility of L, cm^2/Vs
W = np.geomspace(0.2, 120, 60)                                                # meV
DW = np.gradient(W)
r3 = n.r3


def bose(w, T):
    return 1 / np.expm1(np.minimum(w / (KB * T), 600))


def strength():
    """G(w) from the heat part of the clean gases (1/mobility in Vs/cm^2), smallest G that fits"""
    T = np.array([20, 30, 40, 50, 70, 90, 110, 130, 150, 180, 210, 250, 290.0])
    gam = HB * n.heat(T) * 1e4 * QE / (M * M0) * 1e-12                          # hbar/tau in meV
    A = np.array([4 * np.pi * KB * T_ / W * (W / (2 * KB * T_) / np.sinh(np.minimum(W / (2 * KB * T_), 300))) ** 2 * DW for T_ in T])
    sm = 0.02 * np.diff(np.eye(len(W)), 2, axis=0) * gam.mean()                 # keeps G smooth
    B = np.r_[A / gam[:, None], sm / gam.mean()]
    G = nnls(B, np.r_[np.ones(len(T)), np.zeros(len(sm))])[0]
    return G, T, gam, A @ G


def power(G, Th, T, ef):
    """W per hole"""
    return 4 * np.pi / HB / (2 * ef) * np.sum(W ** 2 * G * (bose(W, Th) - bose(W, T)) * DW) * 1e-3 * QE * 1e12


def hole_temperature(G, P, T, ef, c=1.0):
    return brentq(lambda x: c * power(G, x, T, ef) - P, T, 400)


def main():
    G, T, gam, fitted = strength()
    ef, (Wt, split) = s.ef_of(1.0), s.w_of(1e13, 0.8)
    o = {"heat part hbar/tau (meV), from data and fitted": [[float(a), r3(b), r3(c)] for a, b, c in zip(T, gam, fitted)], "E_F (meV)": r3(ef), "power that keeps the holes at Th while the crystal is at 2 K (W per hole)": {str(x): float("%.2g" % power(G, x, 2.0, ef)) for x in (5, 10, 15, 20, 30)}}
    o["hole temperature at 2 K in a strip, at V along the sheet: middle, and with 2 and 0.5 times the cooling (K)"] = {
        "%g V, %g um" % (V, d): [r3(hole_temperature(G, QE * MU * (V / (d * 1e-4)) ** 2, 2.0, ef, c)) for c in (1, 2, 0.5)] for d in (4, 32) for V in (0.1, 1, 3)}
    F = json.load(open(os.path.join(R, "spin_theory.json")))["six gases, computed"]["F"]
    th = lambda gd, y: t.g_theory(y, ef, gd, F, Wt + (split / (2 * ef / gd)) ** 2 * np.array([1, 0.5, 0.5]))[0]  # noqa: E731
    Rh = lambda y: n.heat(np.array([y]))[0] / (QE * 1e13)  # noqa: E731
    gd = brentq(lambda v: n.ch.H / th(v, 50.0) + Rh(50.0) - 20030.0, 0.9, 6)
    x = np.array([2, 3, 4, 5, 7, 10, 12, 15, 20, 25, 30, 40, 50, 60, 80.0])
    r = np.array([n.ch.H / th(gd, y) + Rh(y) for y in x])
    o["theory of the spins for L, g_D set at 50 K"] = {"g_D": r3(gd), "T and resistance (kOhm)": [[float(a), r3(b / 1e3)] for a, b in zip(x, r)], "lowest at (K)": float(x[r.argmin()]),
                                                        "measured at 50 and 2 K": [20.0, 18.9]}
    y = json.load(open(os.path.join(R, "new_gases.json")))["g without heat, mean of both methods, less its value at 100 K"]
    l_ = json.load(open(os.path.join(R, "cold_logic.json")))["g without heat"]["density 1.0 at all T"]
    c_ = json.load(open(os.path.join(R, "clean_heat.json")))["cold"]["g without heat"]
    at = lambda q, T_: dict(map(tuple, q))[T_]  # noqa: E731
    cases = {"Y1": (1.5, 0.17, 10, 50, at(y["Y1"], 10.0) - at(y["Y1"], 50.0), 1.37), "Y2": (2.4, 0.8, 10, 50, at(y["Y2"], 10.0) - at(y["Y2"], 50.0), 1.95), "L": (1.0, 0.8, 2, 50, l_[0] - l_[1], l_[1])}
    for m, p, lo in (("P1", 0.68, 16), ("P2", 0.70, 4.4), ("P3", 0.91, 4.4)):
        q = dict(map(tuple, c_[m]))
        hi = 16.0 if lo < 16 else 32.0
        cases[m] = (p, 0.17, lo, hi, q[float(lo)] - q[hi], q[hi])
    o["spin lost per collision, the same in all directions, that gives the measured change of g; change measured, with the calculated loss of spin, and with 0.05 and 0.1 in all directions"] = b = {}
    for m, (p, x_, lo, hi, ch, g0) in cases.items():
        e_, w_ = s.ef_of(p), s.w_of(p * 1e13, x_)[0]

        def change(w):
            f = lambda v, T_: t.g_theory(T_, e_, v, F, w)[0]  # noqa: B023,E731
            v = brentq(lambda v: f(v, hi) - g0, 0.9, 8)  # noqa: B023
            return f(v, lo) - f(v, hi)
        ws = np.geomspace(0.003, 0.4, 25)
        cs = np.array([change(np.full(3, w)) for w in ws])
        i = np.flatnonzero((cs[:-1] < ch) & (cs[1:] >= ch))
        need = float(np.exp(np.interp(ch, cs[i[0]:i[0] + 2], np.log(ws[i[0]:i[0] + 2])))) if len(i) else None
        b[m] = [None if need is None else r3(need), r3(ch), r3(change(w_)), r3(change(np.full(3, 0.05))), r3(change(np.full(3, 0.1))), "largest possible " + str(r3(cs.max()))]
    json.dump(o, open(os.path.join(R, "warm_holes.json"), "w"), indent=1)
    return o


if __name__ == "__main__":
    print(json.dumps(main(), indent=1))
