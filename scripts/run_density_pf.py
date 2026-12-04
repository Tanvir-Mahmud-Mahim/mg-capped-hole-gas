"""Field-lowered Mg level in the barrier (Poole-Frenkel lowering dE = sqrt(e F / (pi eps0 eps_r))).
A fully self-consistent loop with field-dependent levels oscillates in our solver, so we make a
one-step estimate around the field-ionized solution of run_density_sims.py: solve with the barrier
Mg level at 0.02 eV, take the local field in the barrier from the valence-band slope (grid points
within 0.3 nm of a heterointerface excluded), lower the zero-field level by dE (floor 0.02 eV),
and recount the ionized barrier Mg at the same potential. Each Mg atom that stays neutral removes
one hole, so p_PF = p(0.02 eV) - (extra neutral barrier Mg). Cap Mg from SIMS in the last 10 nm.
usage: python3 scripts/run_density_pf.py -> results/density_pf.json"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "src"))
from holegas import build as B  # noqa: E402

E, EPS0, KB = 1.602176634e-19, 8.8541878128e-12, 8.617333262e-5
S = json.load(open(os.path.join(HERE, "..", "data", "samples.json")))
OUT = os.path.join(HERE, "..", "results", "density_pf.json")
T = 150.0


def barrier_field(st, r, bar):
    F = np.abs(np.gradient(r["Ev"], st.z * 1e-9))
    zb = st.z[bar]
    inner = (zb > zb.min() + 0.3) & (zb < zb.max() - 0.3)
    for zi in [st.z_bot, st.z_top] + ([st.z_il] if hasattr(st, "z_il") else []):
        inner &= np.abs(zb - zi) > 0.3
    return np.interp(zb, zb[inner], F[bar][inner])


def ionized(na, ev, ea):
    """Ionized acceptors (same units as na) for E_v - E_F = ev (eV) and level depth ea (eV)."""
    x = (ev + ea) / (KB * T)
    return na * np.exp(-np.logaddexp(0.0, x + np.log(4.0)))


out = {}
for name in ("Zheng B", "Zheng C", "Zheng D", "Zheng D AlN below", "Zheng E / Ng"):
    s = S[name.replace(" AlN below", "")]
    for consts in ("BFV", "HSE"):
        kw = dict(x_bar=s["x"], t_bar=s["t_bar"], t_p=s["t_p"], Na_p=s["Na_p"], T=T, phi_B=2.2,
                  t_buf=250.0, consts=consts, Na_bar=s["nMg_bar"] / (s["t_bar"] * 1e-7),
                  t_pint=10.0, Na_pint=s["N_Mg_interface"])
        if s.get("x_il"):
            kw.update(x_interlayer=s["x_il"], t_interlayer=s["t_il"], interlayer_below=name.endswith("below"))
        st = B.stack(**kw)
        bar = (st.z > st.z_bot) & (st.z < st.z_top) & st.inc_acc & (st.Na > 0)
        ea0 = st.Ea[bar].copy()
        st.Ea[bar] = 0.02
        r = st.solve(tol=1e-5, max_outer=150)
        d = B.sheets(st, r)
        F = barrier_field(st, r, bar)
        eps_r = 10.4 - 0.3 * s["x"]
        ea_pf = np.clip(ea0 - np.sqrt(E * F / (np.pi * EPS0 * eps_r)), 0.02, None)
        ev = r["Ev"][bar]
        na = st.Na[bar]
        dzcm = st.dz * 1e-7
        ion_bound = float(ionized(na, ev, 0.02).sum() * 1e-6 * dzcm)
        ion_pf = float(ionized(na, ev, ea_pf).sum() * 1e-6 * dzcm)
        ion_0 = float(ionized(na, ev, ea0).sum() * 1e-6 * dzcm)
        p_pf = d["p2DHG"] - (ion_bound - ion_pf)
        key = "%s_%s" % (name, consts)
        out[key] = {"p_bound": d["p2DHG"], "p_PF_estimate": p_pf, "p_meas": s["p2DHG"],
                    "barrier_Mg_ionized_bound": ion_bound, "barrier_Mg_ionized_PF": ion_pf,
                    "barrier_Mg_ionized_zero_field_level_same_potential": ion_0,
                    "field_MV_cm_min_mean_max": [float(F.min() / 1e8), float(F.mean() / 1e8), float(F.max() / 1e8)],
                    "PF_level_eV_min_max": [float(ea_pf.min()), float(ea_pf.max())],
                    "zero_field_level_eV": float(ea0.max())}
        print("%-26s p(bound)=%.2e  p(PF)=%.2e  meas=%.2e  ratio %.2f  F %.2f/%.2f/%.2f MV/cm  level %.3f-%.3f (zero field %.3f)"
              % (key, d["p2DHG"], p_pf, s["p2DHG"], p_pf / s["p2DHG"], *out[key]["field_MV_cm_min_mean_max"],
                 *out[key]["PF_level_eV_min_max"], ea0.max()), flush=True)
json.dump(out, open(OUT, "w"), indent=1)
