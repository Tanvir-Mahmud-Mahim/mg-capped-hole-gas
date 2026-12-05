"""What the magnetoresistance should look like, and what the published antilocalization of
GaN/AlGaN/GaN hole gases says about their spin-orbit coupling.

1. Yamada et al., Appl. Phys. Lett. 124, 262102 (2024) (accepted manuscript, NIMS repository) estimate the
   spin-orbit constant from the field B_min of the conductance minimum, alpha ~ sqrt(hbar^3 e B_min)/m*,
   with B_min ~ 40 mT and an assumed heavy-hole mass of 1.2 (or 0.4) m0, giving 0.53 (1.6) meV nm. Here
   (a) the formula is checked against their numbers; (b) the conductance minimum is located in the
   Hikami-Larkin-Nagaoka (HLN) form used by our model (the same convention as run_microscopic:
   tau/tau_so = (2 alpha k_F / (hbar/tau))^2, triplet rate x + 4y/3, singlet rate x), which gives
   B_min / B_so for any ratio of phase-breaking to spin-orbit field; with B_so = 2 alpha^2 m^2/(e hbar^3)
   in this convention (D'yakonov-Perel relaxation, D = v^2 tau / 2) this turns B_min = 40 mT into alpha for
   the Shubnikov-de Haas heavy-hole mass 1.9 m0 (Chang et al. 2026) and for their 1.2 m0; (c) their
   printed Hall densities and mobilities give their dimensionless conductance g.
2. Condition for an antilocalization dip with spin-flip (magnetic) scattering. From the small-field
   expansion of the HLN form, the magnetoconductance starts downward only if the triplet rate exceeds
   sqrt(3) times the singlet rate: y > (sqrt(3) - 1) x / (4/3) + (2 sqrt(3) - 2/3) s / (4/3), with x, y, s
   = tau over tau_phi, tau_so, tau_s. Checked numerically.
3. For D, E and P3, the magnetoconductance g(B) - g(0) at 10 and 20 K from the interference term
   of the fitted model (tau_phi held at its zero-field value; the field dependence of the interaction term,
   Zeeman effects and the alignment of the Mg spins are left out, so at 9 to 14 T this is the interference
   part only), for (i) spin flips r = 0.10 with alpha = 0.15
   and r = 0.15 with alpha = 0.40 (the best pair) and (ii) no spin flips with faster collisions,
   c_phi = 4 with alpha = 1.5 and c_phi = 8 with alpha = 2, and the standard rate with its alpha.
   B_tr = hbar / (2 e l^2), l = g_D / k_F. Reports whether a dip appears, where and how deep, and the
   rise at 1, 3, 9 and 14 T, against the full interference correction (removed only near B_tr).
usage: python3 scripts/run_wal_check.py -> results/wal_check.json (a few minutes)"""
import json
import os
import sys

import numpy as np
from scipy.special import digamma

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import run_microscopic as rm  # noqa: E402
import run_microscopic_ext as x  # noqa: E402
import run_scaling_theory as st  # noqa: E402

R = os.path.join(HERE, "..", "results")
HB, QE, M0 = 1.054571817e-34, 1.602176634e-19, 9.1093837015e-31
H_OVER_E2 = 25812.807
FULL = dict(loops=True, shape="3.5")


def r3(v):
    return float("%.3g" % v)


def L(xr, b):
    """Field form of ln(1 + 1/x): psi(1/2 + (1+x)/b) - psi(1/2 + x/b), b = B / B_tr."""
    return digamma(0.5 + (1 + xr) / b) - digamma(0.5 + xr / b)


def corr_B(b, xx, y, s):
    xt, xs = xx + 4 * y / 3 + 2 * s / 3, xx + 2 * s
    return -(1 / np.pi) * (1.5 * L(xt, b) - 0.5 * L(xs, b))


def dg_curve(bs, xx, y, s):
    c0 = -(1 / np.pi) * (1.5 * np.log1p(1 / (xx + 4 * y / 3 + 2 * s / 3)) - 0.5 * np.log1p(1 / (xx + 2 * s)))
    return np.array([corr_B(b, xx, y, s) for b in bs]) - c0


def part_yamada():
    Bmin = 0.040
    out = {"B_min_T": Bmin}
    out["their_formula_check"] = {str(m): r3(np.sqrt(HB ** 3 * QE * Bmin) / (m * M0) / QE * 1e12)
                                  for m in (1.2, 0.4)}            # printed: 0.53 (1.2) and 1.6 (0.4)
    # B_min / B_so in the HLN form (B in units of B_so; B_tr >> B_so, so the cutoff is irrelevant)
    rows = []
    for r in (0.0, 0.03, 0.1, 0.3, 0.5, 0.7):
        bp, bso = r, 1.0
        Bs = np.logspace(-3, 2, 6000)

        def Y(b):
            return np.log(b) + digamma(0.5 + 1 / b)
        dg = (1 / np.pi) * (1.5 * Y(Bs / (bp + 4 * bso / 3)) - 0.5 * Y(Bs / max(bp, 1e-9)))
        i = int(np.argmin(dg))
        rows.append({"Bphi_over_Bso": r, "Bmin_over_Bso": r3(Bs[i])})
    out["Bmin_over_Bso"] = rows
    ratios = [q["Bmin_over_Bso"] for q in rows if q["Bphi_over_Bso"] <= 0.7]
    al = {}
    for m in (1.9, 1.2):
        a = [np.sqrt(QE * HB ** 3 * (Bmin / rr) / 2) / (m * M0) / QE * 1e12 for rr in ratios]
        al[str(m)] = [r3(min(a)), r3(max(a))]
    out["alpha_meV_nm_from_Bmin"] = al
    # their samples (Table 1: Hall density, Hall mobility)
    out["their_g"] = {"P": r3(1.3e17 * QE * 12e-4 * H_OVER_E2), "H": r3(0.32e17 * QE * 7e-4 * H_OVER_E2)}
    return out


def part_condition():
    """Numerical check of the dip condition at a few points."""
    rows = []
    for xx, s in ((1e-3, 0.0), (1e-3, 0.05), (0.01, 0.1), (0.003, 0.15)):
        ycrit = ((np.sqrt(3) - 1) * xx + (2 * np.sqrt(3) - 2 / 3) * s) / (4 / 3)
        res = {}
        for f in (0.7, 1.3):
            y = max(f * ycrit, 1e-6)
            bs = np.array([1e-6, 2e-6])
            d = dg_curve(bs, xx, y, s)
            res[str(f)] = "dip" if d[0] < 0 else "no dip"
        rows.append({"x": xx, "s": s, "y_crit": r3(ycrit), "at_0.7_y_crit": res["0.7"], "at_1.3_y_crit": res["1.3"]})
    return rows


def part_samples():
    ext = st.curves((10.0, 70.0), 56.0)
    cases = {"spin flips r=0.10, alpha=0.15": dict(alpha=0.15, smag=0.10, cphi=1.0),
             "spin flips r=0.15, alpha=0.40": dict(alpha=0.40, smag=0.15, cphi=1.0),
             "no flips, standard rate (alpha fitted)": dict(alpha=None, smag=0.0, cphi=1.0),
             "no flips, c_phi=4, alpha=1.5": dict(alpha=1.5, smag=0.0, cphi=4.0),
             "no flips, c_phi=8, alpha=2": dict(alpha=2.0, smag=0.0, cphi=8.0)}
    out = {}
    for lab, c in cases.items():
        o, p, res = x.fit(ext, rm.MET, alpha=c["alpha"], ph=1.0, smag=c["smag"], cphi=c["cphi"], **FULL)
        F, a, gds = p[0], p[1], p[4]
        row = {"F": o["F"], "alpha": r3(a), "rms_lnR": o["rms_lnR"], "samples": {}}
        for n in ("D", "E", "P3"):
            gd, ef, kf = gds[n], rm.EF[n], rm.KF[n]
            so = rm.tau_so_ratio(n, gd, a)
            y = 0.0 if not np.isfinite(so) else 1 / so
            l_nm = gd / kf
            Btr = HB / (2 * QE * (l_nm * 1e-9) ** 2)
            srow = {"g_D": r3(gd), "B_tr_T": r3(Btr), "tau_over_tau_so": r3(y), "tau_over_tau_s": c["smag"]}
            for T in (10.0, 20.0):
                gm, tpt, _, _ = x.g_model(T, ef, gd, F, so=so, cphi=c["cphi"], smag=c["smag"], **FULL)
                xx = 1 / tpt
                Bs = np.concatenate([np.linspace(0.002, 0.2, 100), np.linspace(0.21, 14.0, 400)])
                d = dg_curve(Bs / Btr, xx, y, c["smag"])
                i = int(np.argmin(d))
                srow["T%.0f" % T] = {"tau_over_tau_phi": r3(xx),
                                     "dip": bool(d[i] < -1e-6),
                                     "B_min_T": (r3(Bs[i]) if d[i] < -1e-6 else None),
                                     "dip_depth": (r3(d[i]) if d[i] < -1e-6 else 0.0),
                                     "dg_at_0.1T": r3(d[np.argmin(abs(Bs - 0.1))]),
                                     "dg_at_1T": r3(d[np.argmin(abs(Bs - 1.0))]),
                                     "dg_at_3T": r3(d[np.argmin(abs(Bs - 3.0))]),
                                     "dg_at_9T": r3(d[np.argmin(abs(Bs - 9.0))]),
                                     "dg_at_14T": r3(d[-1]),
                                     "dg_full_removal": r3(dg_curve(np.array([1e6]), xx, y, c["smag"])[0])}
            row["samples"][n] = srow
        out[lab] = row
        print(lab, json.dumps(row)[:400], flush=True)
    return out


def main():
    out = {"yamada_2024": part_yamada(), "dip_condition_check": part_condition()}
    print(json.dumps(out, indent=1), flush=True)
    out["model_magnetoconductance"] = part_samples()
    json.dump(out, open(os.path.join(R, "wal_check.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
