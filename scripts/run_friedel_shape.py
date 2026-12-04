"""How the interaction correction behaves when T is not small against T_F.

The Zala-Narozhny-Aleiner term used in run_microscopic.py, delta g = K g k T / E_F, is the low-temperature
limit (T << T_F) of the scattering of holes by the density ripple (Friedel oscillation) that each centre
sets up in the gas; heat smears the ripple. To see how far the linear form holds, we compute that smearing
at any T in the simplest setting where it can be done exactly: Born scattering by short-range centres,
screened by the gas with the static polarizability at temperature T (Maldague's integral over the T = 0
form), conductivity averaged over hole energies at fixed density. The ratio of this conductivity to the
same with the screening frozen at its T = 0 form isolates the effect of the smeared ripple. Its fall with
t = T/T_F is fitted at small t to get the slope a, and S(t) = (1 - ratio)/a is the shape of the
correction, S(t) = t at small t. q_s/(2 k_F) = 2.5, 3.5 and 5 bracket the gases here (thin-gas form
factor included roughly in the lower values).
usage: python3 scripts/run_friedel_shape.py -> results/friedel_shape.json (about 6 min)"""
import json
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
R = os.path.join(HERE, "..", "results")


def pi0(q, mu):
    """Normalized 2D static polarizability at T = 0; rows chemical potentials mu (units E_F), q in k_F."""
    k = np.sqrt(np.clip(mu, 0, None))[:, None]
    qq = q[None, :]
    r = np.where(qq > 2 * k, np.sqrt(np.clip(1 - (2 * k / qq) ** 2, 0, 1)), 0.0)
    return np.where(mu[:, None] > 0, 1.0 - r, 0.0)


def pi_t(q, t, mu):
    m = np.linspace(max(1e-6, mu - 40 * t), mu + 40 * t, 6001)
    w = 1 / (4 * t * np.cosh((mu - m) / (2 * t)) ** 2)
    return np.trapezoid(pi0(q, m) * w[:, None], m, axis=0)


def sigma(t, qs, frozen=False):
    mu = t * np.log(np.expm1(1 / t))
    Es = np.linspace(max(1e-3, mu - 25 * t), mu + 30 * t, 300)
    th = np.linspace(1e-4, np.pi, 200)
    out = []
    for E in Es:
        q = 2 * np.sqrt(E) * np.sin(th / 2)
        P = pi0(q, np.array([1.0]))[0] if frozen else pi_t(q, t, mu)
        eps = 1 + qs / q * P
        out.append(E / np.trapezoid((1 - np.cos(th)) / eps ** 2, th))
    x = np.clip((Es - mu) / t, -300, 300)
    mdf = np.exp(x) / (t * (1 + np.exp(x)) ** 2)
    return np.trapezoid(np.array(out) * mdf, Es) / np.trapezoid(mdf, Es)


def main():
    ts = [0.01, 0.02, 0.04, 0.07, 0.1, 0.15, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 1.0, 1.2, 1.5]
    out = {}
    for r in (2.5, 3.5, 5.0):
        rat = np.array([sigma(t, 2 * r) / sigma(t, 2 * r, frozen=True) for t in ts])
        rat = rat / rat[0]
        tt = np.array(ts)
        sel = tt <= 0.1
        a = -np.polyfit(tt[sel] - 0.01, rat[sel] - 1, 1)[0]
        S = (1 - rat) / a + 0.01
        out[str(r)] = {"t": ts, "ratio": [float("%.5g" % v) for v in rat], "slope_a": float("%.4g" % a),
                       "S": [float("%.4g" % v) for v in S],
                       "S_over_t_at": {str(v): float("%.3g" % (S[ts.index(v)] / v)) for v in (0.2, 0.35 if 0.35 in ts else 0.3, 0.5, 0.6, 1.0, 1.5)}}
        print(r, out[str(r)]["slope_a"], out[str(r)]["S_over_t_at"], flush=True)
    json.dump(out, open(os.path.join(R, "friedel_shape.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
