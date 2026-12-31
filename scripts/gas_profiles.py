"""Hole profiles used by the transport scripts: self-consistent Schroedinger-Poisson with the SIMS
cap profile and the barrier Mg level lowered by the local field (build.field_lowered_levels).
Returns z (nm, 0 at the cap/barrier interface, cap at z > 0), |psi|^2 (nm^-1, the normalized
hole density), neutral Mg (nm^-3), the model sheet density (cm^-2), the grid step (nm) and the
barrier mask with its Al fraction (for alloy scattering), ionized Mg and donors (nm^-3), and the
hole subband energies (eV, measured from the Fermi level, positive = empty).
mg_in_il=True (sample D): the barrier Mg of SIMS spread evenly over the AlGaN and its AlN layer."""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "src"))
from holegas import build as B  # noqa: E402

SAMP = json.load(open(os.path.join(HERE, "..", "data", "samples.json")))


def profile(name, below=False, p_target=None, mg_in_il=False):
    s = SAMP[name]
    if name == "Patelli 860C":             # cap Mg near the barrier from SIMS (data/samples.json); uniform barrier Mg set to give the measured p
        lo, hi = 1e18, 2e19
        for _ in range(18):
            nb = np.sqrt(lo * hi)
            st = B.stack(x_bar=0.2, t_bar=18.0, t_p=100.0, Na_p=2e19, Na_bar=nb, T=150.0, t_buf=250.0, t_pint=10.0, Na_pint=s["N_Mg_interface"])
            r = st.solve(tol=1e-5, max_outer=400, hook=B.field_lowered_levels(st))
            p = B.sheets(st, r)["p2DHG"]
            pt = p_target or s["p2DHG"]
            lo, hi = (nb, hi) if p < pt else (lo, nb)
            if abs(p / pt - 1) < 0.02:
                break
        x_al = 0.2
    else:
        kw = dict(x_bar=s["x"], t_bar=s["t_bar"], t_p=s["t_p"], Na_p=s["Na_p"], T=150.0, t_buf=250.0,
                  Na_bar=s["nMg_bar"] / (s["t_bar"] * 1e-7), t_pint=10.0, Na_pint=s["N_Mg_interface"])
        if s.get("x_il"):
            kw.update(x_interlayer=s["x_il"], t_interlayer=s["t_il"], interlayer_below=below)
            if mg_in_il:            # barrier Mg spread evenly over AlGaN and AlN (same total as SIMS)
                nb = s["nMg_bar"] / ((s["t_bar"] + s["t_il"]) * 1e-7)
                kw.update(Na_bar=nb, Na_interlayer=nb)
        st = B.stack(**kw)
        r = st.solve(tol=1e-5, max_outer=400, hook=B.field_lowered_levels(st))
        x_al = s["x"]
    z = r["z"] - st.z_top
    pz = r["p_quantum"]
    w = pz / (pz.sum() * st.dz)
    n0 = np.nan_to_num((st.Na - r["Na_ionized"]) * 1e-27)
    # AlGaN alloy region: inside the barrier but not in a binary AlN interlayer
    alloy = (r["z"] > st.z_bot) & (r["z"] < st.z_top)
    if hasattr(st, "z_il"):
        t_il = s["t_il"]
        il = ((r["z"] > st.z_il) & (r["z"] < st.z_il + t_il)) if not below else (r["z"] < st.z_il)
        il &= (r["z"] > st.z_bot) & (r["z"] < st.z_top)
        alloy &= ~il
    nd_ion = np.nan_to_num(st.Nd * 1e-27)            # donors in the cap (compensation), taken as ionized
    return {"z": z, "w": w, "n0": np.clip(n0, 0, None), "p_model": B.sheets(st, r)["p2DHG"], "dz": st.dz,
            "alloy_mask": alloy, "x_al": x_al, "na_ion": np.nan_to_num(r["Na_ionized"] * 1e-27), "nd": nd_ion,
            "barrier": (r["z"] > st.z_bot) & (r["z"] < st.z_top),
            "Eh_eV": np.asarray(r["Eh"]), "Ev_minus_EF_eV": np.asarray(r["Ev"])}
