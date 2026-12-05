"""The interaction correction of Zala, Narozhny and Aleiner at any T tau / hbar (not only its ballistic limit).

Zala, Narozhny and Aleiner, Phys. Rev. B 64, 214204 (2001), Eqs. (2.16):
  delta sigma_C = (e^2/pi hbar) (T tau/hbar) [1 - (3/8) f(T tau)] - (e^2/2 pi^2 hbar) ln(E_F/T)
  delta sigma_T = (3 F/(1 + F)) (e^2/pi hbar) (T tau/hbar) [1 - (3/8) t(T tau; F)]
                  - 3 (1 - ln(1 + F)/F) (e^2/2 pi^2 hbar) ln(E_F/T)
with F = F_0^sigma. In units of e^2/h (e^2/pi hbar = 2 e^2/h, e^2/2 pi^2 hbar = e^2/(pi h)) and with
x = k T tau/hbar = g_D (k T/E_F)/2 for one band (g_D = 2 E_F tau/hbar):
  delta g = 2x[1 - (3/8) f(x)] + (6F/(1+F)) x [1 - (3/8) t(x;F)] - (1/pi)[1 + 3(1 - ln(1+F)/F)] ln(E_F/kT).
For x >> 1 the linear terms give K g_D k T/E_F, K = 1 + 3F/(1+F), the form used so far; for x << 1 the
logarithm (Altshuler-Aronov with the Fermi-liquid triplet factor) takes over.

The crossover functions, Eqs. (3.35) and (3.43) there:
  f(x) = (8/3) int_0^inf dz [d/dz(z coth z) - 1] { (xz/pi) H(2xz) ln 2 + (1/pi)[1 + H(2xz)] arctan(1/2xz)
         + (xz/2pi)[1/2 + H(2xz)] ln(1 + 1/(2xz)^2) + (2/pi) arctan(2xz) - 1 },   H(u) = 1/(4 + u^2);
  t(x;F) the same with H -> H + h_1 (and an added h_4 term) in the first bracket, 1 + H -> 1 + H + (2xz)^2 h_3
  in the second and 1/2 + H -> 1/2 + H + h_2 in the third, with h_1 ... h_5 of Eqs. (3.41b-f) (functions of
  2xz and F through Ht(u;y) = 1/((1+y)^2 + (u y)^2) with y = F and y = 1 + 2F).
Checks (check_crossover): f reproduces the printed asymptotes of Eqs. (2.17a,b) (f = 1 - 0.7216 x
+ (pi/6) x ln x at small x; the large-x form), and t reproduces the printed x ln x term of its small-x
asymptote, (pi/18)(3 + 1/(1+F)) x ln x, for every F, and t(0) = 1. Our copy of h_1 ... h_5 was read from a
machine transcription of the second half of the paper; with it the linear coefficient of t differs from
the printed gamma_2 by exactly (pi/3) ln(1+F)/(1+F) (as if the printed gamma_3 had -(5/2 - 5F) for
-(5/2 - 2F)). We therefore bracket t by two choices: the integral ('t_int') and t = f ('t_f', the F -> inf
limit, the singlet form); the fits are reported for both.

Spin flips (rate 1/tau_s) remove the spin-carrying (triplet) channels at k T below hbar/tau_s; option
'tsup' multiplies the triplet linear term by kT/(kT + hbar/tau_s) and replaces E_F/kT in the triplet
logarithm by E_F/(kT + hbar/tau_s) (rough forms, as in run_microscopic_ext).

Hall coefficient (Zala, Narozhny and Aleiner, Phys. Rev. B 64, 201201 (2001), Eqs. (18)-(20), interpolation
formulas; interference leaves R_H unchanged): in units of e^2/h,
  delta R_H / R_H = (2/(pi g_D)) [1 + 3 h(x;F)] ln(1 + (11 pi/192)/x),
  h = 1 - (1/F) ln[(1 + F + x G(F))/(1 + x)],  ln G(F) = (4/11)[-5 f_3 - 12 f_2 - 3 f_1 + 4 f_0](F),
  f_j(F) = F^-j (ln(1+F) + sum_{n=1}^{j} (-F)^n/n).
"""
import numpy as np

_Z = np.concatenate([np.linspace(1e-8, 1e-3, 200, endpoint=False), np.geomspace(1e-3, 40.0, 8000)])


def _kern(z):
    z = np.asarray(z, float)
    out = np.empty_like(z)
    s = z < 1e-3
    out[s] = 2 * z[s] / 3 - 1 - 2 * z[s] ** 3 / 45
    zz = z[~s]
    out[~s] = 1 / np.tanh(zz) - zz / np.sinh(zz) ** 2 - 1
    return out


_K = _kern(_Z)


def _H(u):
    return 1 / (4 + u * u)


def _Ht(u, y):
    return 1 / ((1 + y) ** 2 + (u * y) ** 2)


def f_cross(x):
    u = 2 * x * _Z
    xz = x * _Z
    b = (xz / np.pi) * _H(u) * np.log(2) + (1 / np.pi) * (1 + _H(u)) * np.arctan(1 / u) \
        + (xz / (2 * np.pi)) * (0.5 + _H(u)) * np.log1p(1 / u ** 2) + (2 / np.pi) * np.arctan(u) - 1
    return 8 / 3 * np.trapezoid(_K * b, _Z)


def t_cross(x, F):
    u = 2 * x * _Z
    xz = x * _Z
    H = _H(u)
    h1 = _Ht(u, 1 + 2 * F) * (5 + 6 * F - 4 * (2 + 3 * F) * H)
    h2 = h1 + _Ht(u, F) * (-0.5 * (1 + F) + F * u * u * (0.5 - (1 + F) * _Ht(u, F)))
    h3 = _Ht(u, 1 + 2 * F) * (-1 - 2 * F + (2 + 3 * F) * H) + F / 2 * _Ht(u, F) * (1 + F * u * u * _Ht(u, F))
    h5 = (2 * F - 1) * _Ht(u, 1 + 2 * F) + _Ht(u, F) ** 2 * ((0.5 - 2 * F) * (1 + F) ** 2 - F * F * u * u * (0.5 + 2 * F))
    h4 = _Ht(u, F) * ((5 * F - 3) / 2 + (1 - F * F) / F * np.log1p(F)) + h5 * (1 + F) / F * np.log1p(F)
    b = (xz / np.pi) * ((H + h1) * np.log(2) + h4) + (1 / np.pi) * (1 + H + u * u * h3) * np.arctan(1 / u) \
        + (xz / (2 * np.pi)) * (0.5 + H + h2) * np.log1p(1 / u ** 2) + (2 / np.pi) * np.arctan(u) - 1
    return 8 / 3 * np.trapezoid(_K * b, _Z)


# tables
_LX = np.linspace(np.log(1e-4), np.log(300.0), 160)
_FT = np.array([f_cross(np.exp(v)) for v in _LX])
_FG = np.round(np.arange(-0.75, 0.3001, 0.025), 4)
_TT = np.array([[t_cross(np.exp(v), F if abs(F) > 1e-6 else 1e-6) for v in _LX] for F in _FG])


def f_tab(x):
    return float(np.interp(np.log(max(x, 1e-4)), _LX, _FT, right=_FT[-1] * np.exp(_LX[-1]) / max(x, 1e-4)))


def t_tab(x, F):
    lx = np.log(max(x, 1e-4))
    i = int(np.clip(np.searchsorted(_FG, F) - 1, 0, len(_FG) - 2))
    w = (F - _FG[i]) / (_FG[i + 1] - _FG[i])
    a = np.interp(lx, _LX, _TT[i])
    b = np.interp(lx, _LX, _TT[i + 1])
    return float((1 - w) * a + w * b)


def delta_g(kT, ef, gd, F, S=None, tvar="t_int", hts=0.0, tsup=False, log=True):
    """ZNA interaction correction in e^2/h. kT, ef, hts (hbar/tau_s) in meV. S: smeared k T/E_F for the
    linear terms (None: k T/E_F)."""
    tt = kT / ef
    x = gd * tt / 2
    xs = gd * (tt if S is None else S) / 2
    fx = f_tab(x)
    tx = fx if tvar == "t_f" else (1.0 if tvar == "t_one" else t_tab(x, F))
    sup = kT / (kT + hts) if tsup else 1.0
    lin = 2 * xs * (1 - 3 * fx / 8) + 6 * F / (1 + F) * xs * (1 - 3 * tx / 8) * sup
    if not log:
        return lin
    lg = -(1 / np.pi) * (np.log(ef / kT) + 3 * (1 - np.log1p(F) / F) * np.log(ef / (kT + (hts if tsup else 0.0))))
    return lin + lg


def _fj(F, j):
    return (np.log1p(F) + sum((-F) ** n / n for n in range(1, j + 1))) / F ** j


def G_hall(F):
    return np.exp(4 / 11 * (-5 * _fj(F, 3) - 12 * _fj(F, 2) - 3 * _fj(F, 1) + 4 * _fj(F, 0)))


def hall_rel(kT, ef, gd, F):
    """delta R_H / R_H from the interaction (ZNA Hall interpolation), g_D in e^2/h."""
    x = gd * kT / ef / 2
    h = 1 - np.log((1 + F + x * G_hall(F)) / (1 + x)) / F
    return 2 / (np.pi * gd) * (1 + 3 * h) * np.log1p(11 * np.pi / 192 / x)


def check_crossover():
    from scipy.integrate import quad
    g1 = 0.9375482543158437 / np.pi + np.pi / 6 * (0.5772156649015329 + np.log(2) / 3)
    rows = {"f": [], "t_xlnx_coefficient": [], "t_linear_vs_printed": []}
    for x in (1e-3, 1e-2, 30.0, 100.0):
        small = 1 - g1 * x + np.pi / 6 * x * np.log(x)
        large = -1 / (3 * np.pi * x) * (2 * (np.log(x) - 1) * np.log(2) - 3.5 * np.log(2 * x))
        rows["f"].append({"x": x, "f": float("%.5g" % f_cross(x)), "printed_asymptote": float("%.5g" % (small if x < 1 else large))})
    for F in (-0.37, -0.2, 0.3, 1.0):
        xs = np.array([1e-5, 3e-5, 1e-4, 3e-4])
        ts = np.array([t_cross(v, F) for v in xs])
        A = np.vstack([xs, xs * np.log(xs)]).T
        c = np.linalg.lstsq(A, ts - 1, rcond=None)[0]
        g3 = 1 - (5 * F - 3) / (1 + F) - (2.5 - 2 * F) * np.log1p(F) / F
        a = 1 / (1 + F)
        g2 = 0.9375482543158437 / (3 * np.pi) * (3 + a) - np.pi * g3 / (9 * (1 + F)) \
            + np.pi / 18 * (0.5772156649015329 * (3 + a) + np.log(2) * (1 + 3 * a))
        rows["t_xlnx_coefficient"].append({"F": F, "numerical": float("%.4g" % c[1]),
                                           "printed": float("%.4g" % (np.pi / 18 * (3 + a)))})
        rows["t_linear_vs_printed"].append({"F": F, "numerical_minus_gamma2": float("%.4g" % c[0]),
                                            "printed_minus_gamma2": float("%.4g" % -g2),
                                            "difference": float("%.4g" % (c[0] + g2)),
                                            "pi_over_3_ln(1+F)/(1+F)": float("%.4g" % (np.pi / 3 * np.log1p(F) / (1 + F)))})
    # numerical integration check of the fast z-grid against adaptive quadrature
    def fq(x):
        def br(z):
            u = 2 * x * z
            return (x * z / np.pi) * _H(u) * np.log(2) + (1 / np.pi) * (1 + _H(u)) * np.arctan(1 / u) \
                + (x * z / (2 * np.pi)) * (0.5 + _H(u)) * np.log1p(1 / u ** 2) + (2 / np.pi) * np.arctan(u) - 1
        return 8 / 3 * quad(lambda z: _kern(np.array([z]))[0] * br(z), 1e-12, np.inf, limit=500)[0]
    rows["grid_vs_quad"] = [{"x": x, "grid": float("%.6g" % f_cross(x)), "quad": float("%.6g" % fq(x))} for x in (0.01, 0.3, 3.0)]
    rows["Hall_G_small_F_check"] = [{"F": F, "G": float("%.6g" % G_hall(F)), "1+F+3F^2/22": float("%.6g" % (1 + F + 3 * F * F / 22))}
                                    for F in (-0.05, 0.05)]
    return rows
