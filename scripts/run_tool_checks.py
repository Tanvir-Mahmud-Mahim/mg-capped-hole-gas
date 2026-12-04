"""Independent checks of the two outside tools used for B and C and for the measurement plan.

1. hamop (recursive Green function transmission). A separate code written here: the full Green function
   of the disordered L x L square-lattice sample is inverted directly, with the exact self-energy of
   clean semi-infinite strip leads built from their transverse modes. Compared on the same disorder
   configurations, and in the clean limit, where T must equal the number of open channels.
2. labplan (error bars and rejection chances of the gated-sample plan). The Jacobian is taken here by
   central differences, the Fisher matrix and error bars formed by hand, the two cross fits done with
   scipy from several starting points, and the chance of rejection checked by simulating 300 data sets.
usage: python3 scripts/run_tool_checks.py -> results/tool_checks.json (about 10 min; needs hamop, labplan)"""
import json
import os
import sys

import numpy as np
from scipy.optimize import least_squares
from scipy.stats import chi2, ncx2

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
R = os.path.join(HERE, "..", "results")


# ---------------------------------------------------------------- 1. transmission
def strip(M):
    H = np.zeros((M, M))
    for i in range(M):
        H[i, (i + 1) % M] = H[(i + 1) % M, i] = -1.0
    return H


def lead_self_energy(E, M):
    """Exact retarded self-energy of a semi-infinite periodic strip (hopping -1) on its surface layer."""
    n = np.arange(M)
    U = np.exp(2j * np.pi * np.outer(np.arange(M), n) / M) / np.sqrt(M)
    eps = -2 * np.cos(2 * np.pi * n / M)
    x = E - eps
    g = np.where(np.abs(x) < 2, (x - 1j * np.sqrt(np.maximum(4 - x * x, 0))) / 2,
                 (x - np.sign(x) * np.sqrt(np.maximum(x * x - 4, 0))) / 2)
    return U @ np.diag(g) @ U.conj().T              # hopping^2 g, hopping = 1 in magnitude


def t_direct(E, layers):
    M, N = layers[0].shape[0], len(layers)
    H = np.zeros((M * N, M * N))
    for i, h in enumerate(layers):
        H[i * M:(i + 1) * M, i * M:(i + 1) * M] = h
        if i + 1 < N:
            H[i * M:(i + 1) * M, (i + 1) * M:(i + 2) * M] = -np.eye(M)
            H[(i + 1) * M:(i + 2) * M, i * M:(i + 1) * M] = -np.eye(M)
    S = lead_self_energy(E, M)
    A = (E + 1e-12j) * np.eye(M * N) - H
    A[:M, :M] -= S
    A[-M:, -M:] -= S
    G = np.linalg.inv(A)
    Gam = 1j * (S - S.conj().T)
    G1N = G[:M, -M:]
    return float(np.real(np.trace(Gam @ G1N @ Gam @ G1N.conj().T)))


def check_transmission():
    from hamop.negf import transmission
    E, out = -1.0, {}
    for M in (8, 16, 24):
        nopen = int(np.sum(np.abs(E + 2 * np.cos(2 * np.pi * np.arange(M) / M)) < 2))
        clean = [strip(M)] * M
        out["clean M=%d" % M] = {"open_channels": nopen, "this_code": round(t_direct(E, clean), 9),
                                 "hamop": round(float(np.real(transmission([E], clean, [-np.eye(M)] * (M - 1),
                                                                           strip(M), -np.eye(M))[0])), 9)}
    rng = np.random.default_rng(5)
    dev, rows = 0.0, []
    for M, W in ((8, 4.0), (16, 5.5), (16, 7.0), (24, 6.0), (32, 6.5)):
        for _ in range(5):
            lay = [strip(M) + np.diag(rng.uniform(-W / 2, W / 2, M)) for _ in range(M)]
            a = t_direct(E, lay)
            b = float(np.real(transmission([E], lay, [-np.eye(M)] * (M - 1), strip(M), -np.eye(M))[0]))
            dev = max(dev, abs(a - b) / max(abs(a), 1e-300))
            rows.append([M, W, float("%.6g" % a), float("%.6g" % b)])
    out["disordered_samples"] = rows
    out["largest_relative_difference"] = float("%.3g" % dev)
    return out


# ---------------------------------------------------------------- 2. measurement plan
def check_plan():
    import run_microscopic as rm
    import run_microscopic_ext as x
    from labplan import Model, information, rejection_chance
    FULL = dict(loops=True, shape="3.5")
    b = json.load(open(os.path.join(R, "microscopic_ext.json")))["six_all_refinements_10_70K"]
    efE, pE = rm.EF["E"], rm.PDEN["E"]
    Ts, fs = [4.0, 8.0, 15.0, 25.0, 40.0, 60.0], [0.6, 0.8, 1.0, 1.2]
    X = np.array([[T, f] for f in fs for T in Ts])
    sig = 0.03

    def lnR_A(th, xx=X):
        F, lna, lngd = th
        v = []
        for T, f in xx:
            ef, gd = efE * f, np.exp(lngd) * f
            kf = np.sqrt(2 * np.pi * pE * f * 1e-14)
            so = max(((2 * ef / gd) / (2 * np.exp(lna) * kf)) ** 2, 1.01)
            v.append(np.log(x.H_E2 / x.g_model(T, ef, gd, F, so=so, **FULL)[0]))
        return np.array(v)

    def lnR_B(th, xx=X):
        lnrc, znu, a, fc = th
        return lnrc + a * (fc - xx[:, 1]) * xx[:, 0] ** (-1.0 / znu)

    thA = np.array([b["F"], np.log(b["alpha_meV_nm"]), np.log(b["g_D"]["E"])])
    yA = lnR_A(thA)
    # Fisher matrix by central differences
    J = np.zeros((len(X), 3))
    for j, h in enumerate((1e-3, 1e-3, 1e-3)):
        d = np.zeros(3)
        d[j] = h
        J[:, j] = (lnR_A(thA + d) - lnR_A(thA - d)) / (2 * h)
    cov = np.linalg.inv(J.T @ J / sig ** 2)
    own = dict(zip(("F", "ln_alpha", "ln_gD"), [float("%.3g" % s) for s in np.sqrt(np.diag(cov))]))
    A = Model("microscopic", lambda th, xx: lnR_A(th, xx), param_names=("F", "ln_alpha", "ln_gD"), reference="run_microscopic_ext.py")
    B = Model("transition", lambda th, xx: lnR_B(th, xx), param_names=("ln_Rc", "z_nu", "a", "f_c"), reference="scaling form")
    lab = {k: float("%.3g" % v) for k, v in information(A, theta=thA, x=X, sigmas=sig)["sigma"].items()}
    # B fitted to A's noise-free readings, from many starts
    best = None
    for lnrc in (8.0, 9.5, 11.0):
        for znu in (1.0, 2.0, 4.0, 8.0):
            for a in (-5.0, -1.0, 1.0, 5.0):
                for fc in (0.8, 1.0, 1.3):
                    r = least_squares(lambda th: (lnR_B(th) - yA) / sig, [lnrc, znu, a, fc],
                                      bounds=([0, 0.2, -100, 0.2], [20, 50, 100, 3]))
                    if best is None or r.cost < best.cost:
                        best = r
    lamB = float(2 * best.cost)
    yB = lnR_B(best.x)
    bestA = None
    for st in (thA, thA + [0.05, 0.3, 0.1], thA + [-0.05, -0.3, -0.1], thA + [0.1, -0.5, 0.2]):
        r = least_squares(lambda th: (lnR_A(th) - yB) / sig, st, diff_step=1e-3)
        if bestA is None or r.cost < bestA.cost:
            bestA = r
    lamA = float(2 * bestA.cost)
    crit = chi2.ppf(0.99, len(X) - 4)
    powB = float(ncx2.sf(crit, len(X) - 4, lamB))
    critA = chi2.ppf(0.99, len(X) - 3)
    powA = float(ncx2.sf(critA, len(X) - 3, lamA))
    # simulation: 300 data sets from A, fit B, count rejections at the 1 % level
    rng = np.random.default_rng(1)
    rej = 0
    for _ in range(300):
        y = yA + sig * rng.standard_normal(len(X))
        r = least_squares(lambda th: (lnR_B(th) - y) / sig, best.x,
                          bounds=([0, 0.2, -100, 0.2], [20, 50, 100, 3]))
        rej += 2 * r.cost > crit
    labB = rejection_chance(A, thA, B, list(best.x), X, sig)
    return {"error_bars_this_code": own, "error_bars_labplan": lab,
            "noncentrality_B_fitted_to_A_this_code": float("%.4g" % lamB),
            "noncentrality_B_labplan": float("%.4g" % labB["noncentrality"]),
            "best_B_fit": [float("%.4g" % v) for v in best.x],
            "noncentrality_A_fitted_to_B_this_code": float("%.4g" % lamA),
            "chance_reject_B_if_A": powB, "chance_reject_A_if_B": powA,
            "simulated_rejections_of_B_out_of_300": int(rej)}


def main():
    out = {"transmission": check_transmission()}
    print(json.dumps(out["transmission"], indent=1)[:1500], flush=True)
    out["plan"] = check_plan()
    print(json.dumps(out["plan"], indent=1))
    json.dump(out, open(os.path.join(R, "tool_checks.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
