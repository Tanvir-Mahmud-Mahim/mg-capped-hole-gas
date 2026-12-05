"""Do the neutral Mg acceptors also break the phase of the holes?

A neutral Mg holds one hole, so it carries a spin. Our model of neutral Mg (run_neutral_2d.py) already
treats it like a hydrogen atom, with different singlet and triplet phase shifts. Wherever the two differ, a
passing hole can swap its spin with the bound one. Spin-flip scattering of this kind breaks the phase of
both the singlet and the triplet parts of the interference correction and does not depend on temperature
(Hikami, Larkin and Nagaoka 1980: it adds 2/tau_s to the singlet and 2/(3 tau_s) to the triplet rate).

1. For each sample with a computed profile, the spin-flip cross section of every neutral Mg in the gas,
   sigma_flip = (1/8) int |f_t - f_s|^2 dtheta = (1/2k) sum_m sin^2(delta_t,m - delta_s,m) (sum over all m,
   spin-1/2 picture of the hole and of the bound hole, unpolarized), and the rate hbar/tau_flip; also the
   ratio of sigma_flip to the transport cross section. The rate from the neutral Mg we compute is a lower
   bound; if the scattering still missing in D and E (Letter) comes from centres like neutral Mg, the
   ratio applies to the whole momentum rate. So the computed range for r = tau/tau_s is from
   (hbar/tau_flip)/(hbar/tau) to sigma_flip/sigma_tr. HLN's magnetic rate counts the three spin
   components; for an exchange coupling the flips are two thirds of it, so r may be up to 1.5 times
   larger.
2. The six gases (10 to 70 K, all refinements, standard dephasing rate) with r fixed on a grid, alpha
   and F free; the same with the triplet interaction term also cut by k T / (k T + hbar/tau_s).
3. B and C, and all eight with one F, at the best r and its alpha.
4. The gated-sample plan (T = 4 to 60 K, densities 0.6 to 1.2 of E, 3 per cent readings): can it tell
   spin flips (a rate fixed in temperature) from collisions eight times faster (a rate growing with T)?
usage: python3 scripts/run_spin_flip.py -> results/spin_flip.json (about 40 min;
       'python3 scripts/run_spin_flip.py late' redoes parts 3 and 4; '... alpha' adds part 5)
5. The spin-orbit strength the six gases allow with spin flips (r = 0.07 to 0.15), alpha from 0.1 to 2."""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "src"))
import run_neutral_2d as N  # noqa: E402
import run_microscopic as rm  # noqa: E402
import run_microscopic_ext as x  # noqa: E402
import run_scaling_theory as st  # noqa: E402
from holegas import transport as T  # noqa: E402
from holegas.prb import scatter2d as S2  # noqa: E402
from holegas.prb.constants import HBAR, M0, Q  # noqa: E402

R = os.path.join(HERE, "..", "results")
FULL = dict(loops=True, shape="3.5")


def r3(v):
    return float("%.3g" % v)


def channel_phases(k, m_kg, z, w, z0, a_nm, ha_J):
    d = {}
    for spin in ("singlet", "triplet"):
        U, Rw = N.MOD[spin]["U_Ha"], N.MOD[spin]["R_a"] * a_nm
        rho = np.linspace(1e-4, Rw * 1.0001, 400)
        V = -N.v2d(rho, z, w, z0, U, Rw) * ha_J
        d[spin] = T.phase_shifts(k, m_kg, rho * 1e-9, V, m_max=5)
    return d


def part_rates():
    out = {}
    for name, below in (("Zheng E / Ng", False), ("Zheng D", False), ("Zheng D", True), ("Patelli 860C", False),
                        ("Zheng B", False), ("Zheng C", False)):
        pr = N.profile(name, below)
        z, w, n0, dz = pr["z"], pr["w"], pr["n0"], pr["dz"]
        s, sh = N.SAMP[name], N.SH[name]
        p = s["p2DHG"] * (1 - sh["light_share"])
        mk = sh["m_heavy"] * M0
        k = S2.fermi_wavevector(p)
        sel = (n0 > 1e-6) & (z > (0.0 if name == "Patelli 860C" else -6)) & (z < 8)
        zs, ns, step = z[sel][::2], n0[sel][::2], 2 * dz
        row = {}
        for alab, a in N.A_STAR.items():
            ha = HBAR ** 2 / (N.M_H * M0 * (a * 1e-9) ** 2)
            tr = fl = 0.0
            for z0, nn in zip(zs, ns):
                d = channel_phases(k, mk, z, w, z0, a, ha)
                tr += nn * (0.25 * T.sigma_tr(k, d["singlet"]) + 0.75 * T.sigma_tr(k, d["triplet"]))
                D = d["triplet"] - d["singlet"]
                fl += nn * (np.sin(D[0]) ** 2 + 2 * np.sum(np.sin(D[1:]) ** 2)) / (2 * k)
            v, dens = HBAR * k / mk, 1e27 * step * 1e-9
            row[alab] = {"k_a": r3(k * a * 1e-9), "hbar_over_tau_neutral_meV": r3(HBAR * v * tr * dens / Q * 1e3),
                         "hbar_over_tau_flip_meV": r3(HBAR * v * fl * dens / Q * 1e3),
                         "sigma_flip_over_sigma_tr": r3(fl / tr)}
        key = name + (" AlN below" if below else "")
        out[key] = row
        print(key, row, flush=True)
    return out


def hbar_tau_meV(name, gd):
    return 2 * rm.EF[name] / gd


def part_fits():
    ext = st.curves((10.0, 70.0), 56.0)
    out = {}
    for sup in (False, True):
        rows = []
        for r in (0.0, 0.01, 0.02, 0.04, 0.07, 0.1, 0.15, 0.25):
            o, p, res = x.fit(ext, rm.MET, ph=1.0, smag=r, trip_sup=sup, **FULL)
            row = {"r": r, "F": o["F"], "alpha": o["alpha_meV_nm"], "rms_lnR": o["rms_lnR"],
                   "chi2": r3(float(np.sum(res.fun ** 2))), "n": o["n_points"],
                   "hbar_over_tau_s_meV": {n: r3(r * hbar_tau_meV(n, p[4][n])) for n in rm.MET}}
            rows.append(row)
            print(sup, row, flush=True)
        best = min(rows, key=lambda q: q["chi2"])
        s2 = best["chi2"] / (best["n"] - 8)
        out["triplet interaction cut" if sup else "interaction term unchanged"] = {
            "rows": rows, "best": best,
            "within_two_sigma": [[q["r"], q["F"], q["alpha"]] for q in rows if q["chi2"] - best["chi2"] <= 4 * s2]}
    return out


def part_bc(r, a):
    """B and C, and all eight with one F (20 to 70 K), at the spin-flip ratio r and spin-orbit strength a of
    the best six-gas fit (alpha is held: B and C alone hardly fix it)."""
    std = st.curves()
    out = {}
    o = x.fit(std, ["B", "C"], alpha=a, fit_klc=True, ph=1.0, smag=r, **FULL)[0]
    out["B and C"] = {"F": o["F"], "klc": o["klc"], "rms_lnR": o["rms_lnR"]}
    o = x.fit(std, x.ALL, alpha=a, fit_klc=True, ph=1.0, smag=r, **FULL)[0]
    out["all eight, one F"] = {"F": o["F"], "klc": o["klc"], "rms_lnR": o["rms_lnR"]}
    print(out, flush=True)
    return out


def part_plan(r, a_sf, a_fast=1.5, c_fast=8.0):
    """Can the gated sample of run_followups.py tell 'spin flips by neutral Mg' (rate fixed in time) from
    'collisions eight times faster' (rate growing with T)? Each model is fitted (four parameters, several
    starts) to the noise-free readings of the other; the chi^2 excess gives the chance of rejection at 1 %."""
    from scipy.optimize import least_squares
    from scipy.stats import chi2, ncx2
    b = json.load(open(os.path.join(R, "microscopic_ext.json")))["six_all_refinements_10_70K"]
    efE, pE = rm.EF["E"], rm.PDEN["E"]
    Ts, fs = [4.0, 8.0, 15.0, 25.0, 40.0, 60.0], [0.6, 0.8, 1.0, 1.2]
    X = np.array([[t, f] for f in fs for t in Ts])

    def make(kind):
        def lnR(th, xx):
            F, lna, lngd, lnq = th
            v = []
            for t, f in xx:
                ef, gd = efE * f, np.exp(lngd) * f
                kf = np.sqrt(2 * np.pi * pE * f * 1e-14)
                so = max(((2 * ef / gd) / (2 * np.exp(lna) * kf)) ** 2, 1.01)
                kw = dict(smag=np.exp(lnq)) if kind == "flip" else dict(cphi=np.exp(lnq))
                v.append(np.log(x.H_E2 / x.g_model(t, ef, gd, F, so=so, **kw, **FULL)[0]))
            return np.array(v)
        return lnR

    sig = 0.03
    thA = np.array([b["F"], np.log(a_sf), np.log(b["g_D"]["E"]), np.log(r)])
    thB = np.array([b["F"], np.log(a_fast), np.log(b["g_D"]["E"]), np.log(c_fast)])
    lo, hi = [-0.8, np.log(0.01), np.log(0.5), np.log(1e-3)], [0.3, np.log(20.0), np.log(20.0), np.log(50.0)]

    def lam(kind_fit, y, starts):
        f = make(kind_fit)
        best = None
        for s0 in starts:
            res = least_squares(lambda th: (f(th, X) - y) / sig, np.clip(s0, np.array(lo) + 1e-6, np.array(hi) - 1e-6),
                                bounds=(lo, hi), diff_step=1e-3)
            if best is None or res.cost < best.cost:
                best = res
        return float(2 * best.cost), best.x

    yA, yB = make("flip")(thA, X), make("fast")(thB, X)
    sh = [np.zeros(4), np.array([0.02, 0.5, 0.05, 0.7]), np.array([-0.02, -0.5, -0.05, -0.7])]
    l1, p1 = lam("fast", yA, [thB + d for d in sh])          # fast collisions fitted to spin-flip readings
    l2, p2 = lam("flip", yB, [thA + d for d in sh])          # spin flips fitted to fast-collision readings
    dof = len(X) - 4
    crit = chi2.ppf(0.99, dof)
    out = {"chi2_excess_fast_collisions_fitted_to_spin_flips": r3(l1),
           "chance_to_reject_fast_collisions": r3(float(ncx2.sf(crit, dof, l1))),
           "chi2_excess_spin_flips_fitted_to_fast_collisions": r3(l2),
           "chance_to_reject_spin_flips": r3(float(ncx2.sf(crit, dof, l2))),
           "best_fit_params_1": [r3(v) for v in p1], "best_fit_params_2": [r3(v) for v in p2]}
    # how much E rises from 40 K to 4 K in each picture
    for lab, kind, th in (("spin flips", "flip", thA), ("fast collisions", "fast", thB)):
        lr = make(kind)(th, np.array([[4.0, 1.0], [40.0, 1.0]]))
        out["R(4K)/R(40K) of E, " + lab] = r3(float(np.exp(lr[0] - lr[1])))
    print(out, flush=True)
    return out


def part_alpha():
    """Spin-orbit strength the six gases allow once spin flips are included (r = 0.07, 0.1, 0.15)."""
    ext = st.curves((10.0, 70.0), 56.0)
    rows = []
    for r in (0.07, 0.1, 0.15):
        for a in (0.1, 0.2, 0.3, 0.5, 0.8, 1.2, 2.0):
            o, p, res = x.fit(ext, rm.MET, alpha=a, ph=1.0, smag=r, **FULL)
            rows.append({"r": r, "alpha": a, "F": o["F"], "chi2": r3(float(np.sum(res.fun ** 2)))})
            print(rows[-1], flush=True)
    return rows


def main():
    if len(sys.argv) > 1 and sys.argv[1] == "alpha":
        out = json.load(open(os.path.join(R, "spin_flip.json")))
        out["alpha_scan_with_spin_flips"] = part_alpha()
        json.dump(out, open(os.path.join(R, "spin_flip.json"), "w"), indent=1)
        return
    if len(sys.argv) > 1 and sys.argv[1] == "late":          # redo parts 3 and 4 only
        out = json.load(open(os.path.join(R, "spin_flip.json")))
        bst = out["six_gases_10_70K"]["interaction term unchanged"]["best"]
        out["B_C_and_all_eight_at_best_r"] = {"r": bst["r"], "alpha": bst["alpha"], **part_bc(bst["r"], bst["alpha"])}
        out["gated_plan_spin_flips_or_fast_collisions"] = part_plan(bst["r"], bst["alpha"])
        json.dump(out, open(os.path.join(R, "spin_flip.json"), "w"), indent=1)
        return
    out = {"computed_rates": part_rates()}
    json.dump(out, open(os.path.join(R, "spin_flip.json"), "w"), indent=1)
    out["six_gases_10_70K"] = part_fits()
    json.dump(out, open(os.path.join(R, "spin_flip.json"), "w"), indent=1)
    bst = out["six_gases_10_70K"]["interaction term unchanged"]["best"]
    out["B_C_and_all_eight_at_best_r"] = {"r": bst["r"], "alpha": bst["alpha"], **part_bc(bst["r"], bst["alpha"])}
    out["gated_plan_spin_flips_or_fast_collisions"] = part_plan(bst["r"], bst["alpha"])
    json.dump(out, open(os.path.join(R, "spin_flip.json"), "w"), indent=1)
    out["alpha_scan_with_spin_flips"] = part_alpha()
    json.dump(out, open(os.path.join(R, "spin_flip.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
