"""Model potentials for a hole scattered by a neutral Mg acceptor, built on the hydrogen analogy.

A neutral acceptor (Mg plus its bound hole) scatters a slow hole as a hydrogen atom scatters a
slow electron. Accurate electron-hydrogen s-wave phase shifts (singlet and triplet, infinite proton
mass) are taken from Servais and Dohet-Eraly, arXiv:2404.04191 (2024), Table II; they agree with
Schwartz, Phys. Rev. 124, 1468 (1961) and Bhatia and Temkin (2001). In units of the effective Bohr
radius a* and Hartree Ha* = hbar^2/(m a*^2), each spin channel is represented by a spherical well
(singlet: attractive, one bound state, like H-) or step (triplet: repulsive) whose depth and radius
are fitted to these phase shifts for k a* = 0.1 to 0.5 and to the scattering lengths 5.965 and 1.769 a0 (Schwartz). Check: the 3D spin-averaged transport cross
section of the fitted model is compared with Erginsoy's 20 a*/k.
usage: python3 scripts/fit_neutral_model.py -> results/neutral_model.json"""
import json
import os

import numpy as np
from scipy.optimize import least_squares
from scipy.special import spherical_jn, spherical_yn

HERE = os.path.dirname(os.path.abspath(__file__))
K = np.array([0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8])
SINGLET = np.array([2.55374, 2.06699, 1.69684, 1.41557, 1.20109, 1.04113, 0.93098, 0.88773])
TRIPLET = np.array([-0.20303, -0.42408, -0.64172, -0.84735, -1.03683, -1.20839, -1.36169, -1.49725])


def delta_l(k, U, R, l):
    """3D phase shift (mod pi) of a spherical well (U > 0 attractive depth, U < 0 step) of radius
    R, units hbar = m = 1, from matching the logarithmic derivative at r = R."""
    q2 = k * k + 2.0 * U
    if q2 > 0:
        q = np.sqrt(q2)
        jin = spherical_jn(l, q * R)
        djin = q * spherical_jn(l, q * R, derivative=True)
        L = djin / jin
    else:                                   # evanescent inside: modified spherical Bessel i_l
        q = np.sqrt(-q2)
        from scipy.special import spherical_in
        L = q * spherical_in(l, q * R, derivative=True) / spherical_in(l, q * R)
    j, dj = spherical_jn(l, k * R), k * spherical_jn(l, k * R, derivative=True)
    y, dy = spherical_yn(l, k * R), k * spherical_yn(l, k * R, derivative=True)
    # u = j - tan(d) y ; L = (dj - t dy)/(j - t y)
    t = (dj - L * j) / (dy - L * y)
    return np.arctan(t)


def wrap(d):
    return (d + np.pi / 2) % np.pi - np.pi / 2


A_S, A_T = 5.9654, 1.7686          # scattering lengths (a0), Schwartz 1961
KFIT = K <= 0.5                     # the holes have k a* = 0.05 to 0.3, so fit the low-k part


def fit(target, U0, R0, a_exact):
    def res(p):
        ph = wrap(np.array([delta_l(k, p[0], p[1], 0) for k in K[KFIT]]) - target[KFIT])
        a = -np.tan(delta_l(1e-5, p[0], p[1], 0)) / 1e-5
        return np.append(ph, 0.1 * (a - a_exact))     # 0.1 a* in length ~ 0.02 rad in phase
    r = least_squares(res, [U0, R0], bounds=([-50, 0.3], [50, 6]))
    return r.x, float(np.sqrt(np.mean(r.fun ** 2)))


(Us, Rs), rms_s = fit(SINGLET, 0.5, 2.5, A_S)
(Ut, Rt), rms_t = fit(TRIPLET, -5.0, 1.8, A_T)


def bound_states(U, R):
    """Number of s bound states of an attractive well: K R / pi rounded up from 1/2."""
    return int(np.floor(np.sqrt(2 * U) * R / np.pi + 0.5)) if U > 0 else 0


def sigma_tr_3d(k, U, R, lmax=6):
    d = np.array([delta_l(k, U, R, l) for l in range(lmax + 1)])
    return 4 * np.pi / k ** 2 * sum((l + 1) * np.sin(d[l] - d[l + 1]) ** 2 for l in range(lmax))


check = []
for k in (0.1, 0.2, 0.3, 0.4, 0.5):
    s3 = 0.25 * sigma_tr_3d(k, Us, Rs) + 0.75 * sigma_tr_3d(k, Ut, Rt)
    s_exact_s = 4 * np.pi / k ** 2 * (0.25 * np.sin(SINGLET[K == k][0]) ** 2 + 0.75 * np.sin(TRIPLET[K == k][0]) ** 2)
    check.append({"k": k, "model_sigma_tr": s3, "accurate_s_wave_only": s_exact_s, "erginsoy_20_over_k": 20 / k})
    print("k a* = %.1f   model sigma_tr = %.1f a*^2   accurate s-wave = %.1f   Erginsoy 20/k = %.1f"
          % (k, s3, s_exact_s, 20 / k))
# scattering lengths of the fitted wells (k -> 0)
a_s = -np.tan(delta_l(1e-5, Us, Rs, 0)) / 1e-5
a_t = -np.tan(delta_l(1e-5, Ut, Rt, 0)) / 1e-5
out = {"singlet": {"U_Ha": Us, "R_a": Rs, "rms_rad": rms_s, "bound_states": bound_states(Us, Rs), "scattering_length_a": a_s},
       "triplet": {"U_Ha": Ut, "R_a": Rt, "rms_rad": rms_t, "scattering_length_a": a_t},
       "check_3d": check,
       "source": "e-H s-wave phase shifts, Servais and Dohet-Eraly arXiv:2404.04191 Table II"}
print(json.dumps({k: v for k, v in out.items() if k != "check_3d"}, indent=1))
json.dump(out, open(os.path.join(HERE, "..", "results", "neutral_model.json"), "w"), indent=1)
