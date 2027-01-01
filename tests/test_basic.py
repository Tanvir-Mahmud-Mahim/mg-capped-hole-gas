"""Fast checks of the building blocks. Run with: python3 -m pytest -q tests"""
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "src"))
sys.path.insert(0, os.path.join(HERE, "..", "scripts"))

from holegas import materials as M  # noqa: E402
from holegas import transport as T  # noqa: E402


def test_polarization_charge_bfv():
    # Ambacher et al. (2000) give about 1.1e13 e/cm^2 at Al0.2Ga0.8N/GaN
    assert abs(abs(M.sheet_charge_cm2(0.2, "BFV")) - 1.10e13) < 0.03e13


def test_h_over_e2():
    assert abs(T.H_OVER_E2 - 25812.807) < 0.01


def test_erginsoy_closed_form():
    # g = pi p / (10 a_B N) for one band limited by neutral impurities
    p, n3, m = 1.0e13, 1.0e19, 1.9
    rate = T.erginsoy_inv_tau(n3, m)
    from holegas.prb.constants import HBAR, M0, Q
    g = p * 1e4 * Q ** 2 / (m * M0 * rate) * T.H_OVER_E2
    a_b = 0.0529177e-9 * 10.4 / m
    assert math.isclose(g, math.pi * p * 1e4 / (10 * a_b * n3 * 1e6), rel_tol=2e-3)


def test_unitary_limit_2d():
    # an isotropic scatterer at resonance (delta_0 = pi/2, all other phases zero) has sigma_tr = 4/k
    import numpy as np
    k = 7.5e8
    d = np.zeros(6)
    d[0] = np.pi / 2
    assert math.isclose(T.sigma_tr(k, d), 4.0 / k, rel_tol=1e-12)


def test_field_lowered_levels_converge():
    # sample E (Ng et al.): self-consistent field-lowered barrier Mg levels, BFV constants
    from holegas import build as B
    st = B.stack(x_bar=0.25, t_bar=12.0, t_p=85.0, Na_p=3e19, Na_bar=1.3e13 / 12e-7, T=150.0,
                 t_buf=250.0, t_pint=10.0, Na_pint=1.2e19)
    r = st.solve(tol=1e-5, max_outer=400, hook=B.field_lowered_levels(st))
    p = B.sheets(st, r)["p2DHG"]
    assert st.pf_history[-1] < 1e-5
    assert abs(p / 1.029e13 - 1) < 0.01


def test_antilocalization_dip_condition_and_yamada_formula():
    # the small-field dip condition of the interference form and the Yamada et al. estimate
    import os
    import sys
    import numpy as np
    sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "scripts"))
    import run_wal_check as W
    for xx, s in ((1e-3, 0.0), (0.01, 0.1)):
        yc = ((np.sqrt(3) - 1) * xx + (2 * np.sqrt(3) - 2 / 3) * s) / (4 / 3)
        assert W.dg_curve(np.array([1e-6]), xx, 1.3 * yc, s)[0] < 0      # dip
        assert W.dg_curve(np.array([1e-6]), xx, 0.7 * yc, s)[0] > 0      # no dip
    a = np.sqrt(W.HB ** 3 * W.QE * 0.040) / (1.2 * W.M0) / W.QE * 1e12    # meV nm
    assert abs(a - 0.53) < 0.05


def test_inplane_rates_reduce_to_zero_field_form():
    # the Kashuba-Glazman-Fal'ko rates with spin-1/2 Mg give our zero-field interference correction at B = 0,
    # and an in-plane field that aligns the Mg spins makes the gas more resistive (stronger interference)
    import os
    import sys
    import numpy as np
    sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "scripts"))
    import run_inplane_check as I
    for xx, s in ((0.03, 0.1), (0.06, 0.15)):
        ours = -(1 / np.pi) * (1.5 * np.log1p(1 / (xx + 2 * s / 3)) - 0.5 * np.log1p(1 / (xx + 2 * s)))
        assert abs(I.delta_g(1e-9, 10.0, xx, s, 2.0, 12.0, 2.0) - ours) < 1e-6
    d0 = I.delta_g(1e-9, 4.0, 0.012, 0.1, 2.0, 12.0, 2.6)
    assert I.delta_g(9.0, 4.0, 0.012, 0.1, 2.0, 12.0, 2.6) < d0


def test_full_interaction_correction_limits():
    # crossover function f against the printed limits of Zala, Narozhny and Aleiner (2001), the high-T
    # limit of the full correction, and the Hall function G(F) against its printed expansion
    import os
    import sys
    import numpy as np
    sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "scripts"))
    import zna_full as z
    g1 = 0.9375482543158437 / np.pi + np.pi / 6 * (0.5772156649015329 + np.log(2) / 3)
    assert abs(z.f_cross(0.01) - (1 - g1 * 0.01 + np.pi / 6 * 0.01 * np.log(0.01))) < 1e-3
    x = 100.0
    large = -1 / (3 * np.pi * x) * (2 * (np.log(x) - 1) * np.log(2) - 3.5 * np.log(2 * x))
    assert abs(z.f_cross(x) / large - 1) < 0.06
    F, ef, gd = -0.4, 10.0, 2.0
    kT = 2 * ef * 200.0 / gd                     # x = 200
    lin = z.delta_g(kT, ef, gd, F, log=False)
    assert abs(lin / (2 * 200.0 * (1 + 3 * F / (1 + F))) - 1) < 0.02
    for F in (-0.05, 0.05):
        assert abs(z.G_hall(F) - (1 + F + 3 * F * F / 22)) < 1e-4


def test_full_interaction_results():
    import json
    import os
    R = os.path.join(os.path.dirname(__file__), "..", "results")
    d = json.load(open(os.path.join(R, "full_interaction.json")))
    six = d["six_gases_10_70K"]
    assert -0.47 < six["full, t integral, standard collisions"]["F"] < -0.43
    assert -0.42 < six["full, t = f, standard collisions"]["F"] < -0.38
    assert six["full, t integral, standard collisions"]["rms_lnR"] < 0.06
    hall = d["hall_density"]
    for n in ("P1", "P2", "P3", "P4"):
        assert 0.97 < hall["six with edge, full"][n]["pH_ratio_low_over_high"] < 1.03
        assert hall["measured_P_pH_24K_over_80K"][n] > 1.02
    bc = json.load(open(os.path.join(R, "bc_robust.json")))
    for n in ("B", "C"):
        assert bc[n]["edge_alone"]["rms_lnR"] < 0.07


def test_hall_temperature_and_bracket_results():
    import json
    import os
    R = os.path.join(os.path.dirname(__file__), "..", "results")
    h = json.load(open(os.path.join(R, "hall_temperature.json")))
    for n in ("P1", "P2", "P3", "P4"):
        d = h["data"][n]
        assert d["scatter_48_80K_rms"] < 0.03
        assert max(d["Hall_angle_at_0.8T"]) < 0.01
        assert h["interaction_correction"][n]["F_needed_at_24K"] < -0.6
    lh = h["light_hole_share"]
    assert lh["order_of_rise_at_24K"]["measured"] != lh["order_of_rise_at_24K"]["light holes, r=3.6"]
    assert abs(h["P3_with_resistance_of_its_Hall_run"]["F"] - h["P3_with_resistance_of_its_Hall_run"]["printed_R_fit_F"]) < 0.01
    b = json.load(open(os.path.join(R, "bracket_checks.json")))
    t = b["t_forced_to_printed_small_x_limit"]
    for F, v in t["limit_check"].items():
        assert abs(v["fitted_linear_and_xlnx"][0] - v["printed"][0]) < 0.05 * abs(v["printed"][0]) + 0.02
    assert -0.56 < t["standard collisions"]["F"] < -0.48
    for r in ("r=2.0", "r=4.5"):
        assert -0.49 < b["thermal_light_holes_in_conductance"][r]["F"] < -0.44


def test_wang_gas_check():
    # the newest gas (Wang et al. 2026), not used to build the model
    import json
    import os
    R = os.path.join(os.path.dirname(__file__), "..", "results")
    w = json.load(open(os.path.join(R, "wang_check.json")))
    d = w["data"]
    assert 0.6 < d["g_at_minimum"] < 0.7 and 1.7 < d["rise_20K_over_90K"] < 2.0
    assert all(0.95 < v < 1.05 for v in d["Hall_R_over_read_R_41_to_80K"])
    ep = {k: v for k, v in w["edge_picture_30_90K"].items() if k.startswith("p=")}
    assert all(0.8 < v["klc_best"] < 1.0 and v["rms_lnR"] < 0.05 for v in ep.values())
    assert all(v["rise_20K_with_klc_of_C"] > 1.6 for v in ep.values())
    for row in w["models_20_70K"].values():
        assert row["edge alone, g_D free"]["rms_lnR_20_70K"] < 0.04
        assert row["six metallic gases, no edge"]["rms_lnR_20_70K"] > 2 * row["edge alone, g_D free"]["rms_lnR_20_70K"]        # limits here and below: with phonons.py (1.52.0)
    assert min(w["hopping_bound"]["margin"].values()) > 15
    dens = w["density_model"]
    assert max(v["p2DHG"] for k, v in dens.items() if "barrier Mg 0 " in k) < 2e12
    assert max(v["p2DHG"] for k, v in dens.items() if "field-ionized" in k) > 1.2e13


def test_t_reading_mass_and_hall_cause():
    # the other reading of one printed coefficient of t, the heavier cyclotron mass, and the Hall-rise candidates
    import json
    import os
    R = os.path.join(os.path.dirname(__file__), "..", "results")
    b = json.load(open(os.path.join(R, "bracket_checks.json")))
    a = b["t_alt_h5_single_coefficient"]
    for F, v in a["limit_check"].items():
        assert abs(v["fitted_linear_and_xlnx"][0] - v["printed"][0]) < 0.05 * abs(v["printed"][0]) + 0.02
    t_int = [v[0] for v in a["values_t_int_t_alt_f"]["-0.45"].values()]
    assert all(x > y for x, y in zip(t_int, t_int[1:])) and max(t_int) < 1
    assert max(v[1] for v in a["values_t_int_t_alt_f"]["-0.45"].values()) > 1
    assert -0.50 < a["standard collisions"]["F"] < -0.46
    m = b["heavy_mass_2.6"]
    assert -0.49 < m["F"] < -0.45
    m = b["heavy_mass_1.61"]
    assert -0.46 < m["F"] < -0.43 and m["rms_lnR"] < 0.055
    h = json.load(open(os.path.join(R, "hall_cause.json")))
    lay = h["patches"]["layered_exact_vs_formula"]
    assert all(abs(x - y) < 0.005 for x, y in lay.values())
    for n, d in h["patches"]["metallic_P1_P4"].items():
        assert d["k_24K"] < d["k_80K"] and d["change_of_pH_24K_over_80K_for_s"]["0.2"] < 0
    for n, d in h["patches"]["insulating_B_C_edge_picture"].items():
        assert d["k_20K"] > d["k_70K"] and d["change_of_pH_20K_over_70K_for_s"]["0.2"] > 0.04
    f = h["F_changing_with_T"]
    assert f["F_free_to_change"]["F_24K"] > f["F_free_to_change"]["F_70K"]
    assert f["F_free_to_change"]["rms_lnR"] < 0.055
    for k in ("F_24K_held_at_-0.62", "F_24K_held_at_-0.73", "F_24K_held_at_-0.85"):
        assert f[k]["rms_lnR"] > 0.25
    assert h["P3_two_runs"]["R_Hall_run_over_printed_R"][0] == [24, 1.08]
    pp = h["parallel_path"]
    for n in ("P1", "P3"):                       # gases that grow more conductive on cooling
        assert pp[n]["constant_path_needed"] == "no constant path gives the rise"
        assert max(pp[n]["ratio_for_constant_path_g_0.05_0.15"]) < 1
    for n in ("P2", "P4"):
        assert pp[n]["constant_path_needed"]["share_of_current_at_48K"] > 0.3
    for n in pp:
        assert pp[n]["growing_path_g_at_24K_if_absent_at_48K"] < 0.2
        assert max(pp[n]["electron_path_g_at_24K"].values()) < 0.05
    # screened charged centres (Das Sarma and Hwang 2005): too small a share to move the Hall factor
    sc = h["screened_charges"]
    for k, v in sc.items():
        if k.startswith("measured"):
            continue
        assert v["charged_share_of_drude_resistance"] < 0.06
        assert [x for kk, x in v.items() if kk.startswith("max_change")][0] < 0.005
    assert min(sc["measured_rise_P1_P4_24K_over_48K"]) > 1.03
    from run_hall_cause import hall_factor
    assert abs(hall_factor(0.0, 1, 0.3) - 1) < 1e-9
    assert hall_factor(1e6, 1, 48 / 124) / hall_factor(1e6, 1, 24 / 124) > 1.05   # charges alone would matter


def test_mg_clusters():
    # atom-probe Mg clusters (Lanjani et al. 2026): too few to scatter, and the densities need single Mg
    import json
    import os
    R = os.path.join(os.path.dirname(__file__), "..", "results")
    c = json.load(open(os.path.join(R, "mg_clusters.json")))
    for n, row in c["density"].items():
        assert row["f=1"]["over_measured"] > 0.8
        assert row["f=0.425"]["over_measured"] < 0.5
    for lab in ("D", "E"):
        for d, v in c["scattering"][lab].items():
            if d.startswith("d="):
                assert min(v["short_by_max"]) > 5
    # charged clusters in the barrier: even fully charged, too weak for E, D (AlN on top) and P3
    ch = c["charged"]
    assert abs(ch["Mg_per_cluster"] - 92) < 1
    for key in ("Zheng D", "Zheng E / Ng", "Patelli 860C"):
        assert min(ch["samples"][key]["short_by"]) > 4


def test_main_fit_reruns_from_data():
    # the six-gas fit (F = -0.455) is redone from the curves in data/ (Zhang Fig. 3b plotted points, Patelli SI
    # tables): first the stored parameters give the stored misfit, then a fresh fit returns the same F
    import json
    sys.path.insert(0, os.path.join(HERE, "..", "scripts"))
    import numpy as np
    import run_full_interaction as fi
    import run_scaling_theory as st
    R = os.path.join(HERE, "..", "results")
    s = json.load(open(os.path.join(R, "full_interaction.json")))["six_gases_10_70K"]["full, t integral, standard collisions"]
    ext = st.curves((10.0, 70.0), 56.0)
    r = np.concatenate([np.log(fi.model_R(n, ext[n][:, 0], s["g_D"][n], s["F"], s["alpha_meV_nm"], mode="full")
                               / ext[n][:, 1]) for n in fi.MET])
    assert r.size == s["n_points"]
    assert abs(np.sqrt(np.mean(r ** 2)) - s["rms_lnR"]) < 0.002
    o, _ = fi.fit(ext, fi.MET, mode="full")                 # about 40 s
    assert abs(o["F"] - s["F"]) < 0.002 and abs(o["rms_lnR"] - s["rms_lnR"]) < 0.001


def test_second_hole_uses_exact_radii():
    # bulk binding of a second hole on a neutral Mg, converted with the exact radii 0.2896 and 0.407 nm
    import json
    sys.path.insert(0, os.path.join(HERE, "..", "scripts"))
    import run_aplus as A
    b = json.load(open(os.path.join(HERE, "..", "results", "aplus.json")))["bulk"]
    e3 = A.bound3d()
    for k, a in A.RADII.items():
        assert abs(b["meV"][k] / (e3 * 0.0762 / 1.9 / a ** 2 * 1e3) - 1) < 0.005
    assert abs(b["meV"]["0.41"] - 6.12) < 0.01


def test_fine_grid_six_band():
    # kpenvelope's sparse top-state solver (0.42+) on the fixed potential of E: the stored grid study is
    # converged (splitting within 1 %, light share within 0.2 points) and a fresh 0.1 nm solve repeats it
    import json
    import pytest
    pytest.importorskip("scipy")
    kpe = pytest.importorskip("kpenvelope")
    if tuple(int(v) for v in kpe.__version__.split(".")[:2]) < (0, 42):
        pytest.skip("needs kpenvelope 0.42 or later")
    sys.path.insert(0, os.path.join(HERE, "..", "scripts"))
    import run_fine_grid as fg
    from kpenvelope.solver import set_eigensolver
    d = json.load(open(os.path.join(HERE, "..", "results", "fine_grid.json")))
    s = [r["split_kF_meV"] for r in d["rows"]]
    ls = [r["light_share"] for r in d["rows"]]
    assert max(s) / min(s) - 1 < 0.01 and max(ls) - min(ls) < 0.002
    assert 0.09 < min(ls) and max(ls) < 0.12
    old = set_eigensolver("sparse")
    try:
        r = fg.run(0.1, (-8.0, 12.0))
    finally:
        set_eigensolver(old)
    assert abs(r["split_kF_meV"] - d["rows"][0]["split_kF_meV"]) < 2e-4
    assert abs(r["light_share"] - d["rows"][0]["light_share"]) < 2e-4


def test_hall_spin_and_dipole_checks():
    # version 1.32.0: (1) a 1/T (Curie) Hall term fits P3 and P4 within their scatter but not P2; Mg spins
    # 2.3 % aligned at 24 K and 0.8 T; (2) random-alloy dipoles in the barrier give at most 3.3 % of the
    # Drude scattering of D, E and P3; both recomputed from the script and compared with the stored file
    import json
    sys.path.insert(0, os.path.join(HERE, "..", "scripts"))
    import run_hall_spin as hs
    d = json.load(open(os.path.join(HERE, "..", "results", "hall_spin.json")))
    c = hs.part_curie()
    for k in ("P1", "P2", "P3", "P4"):
        assert abs(c[k]["1/T (Curie)"]["rms"] - d["curie_hall"][k]["1/T (Curie)"]["rms"]) < 1e-4
    assert c["P3"]["1/T (Curie)"]["rms"] < c["P3"]["scatter_48_80K_rms"]
    assert c["P4"]["1/T (Curie)"]["rms"] < c["P4"]["scatter_48_80K_rms"]
    assert c["P2"]["1/T (Curie)"]["rms"] > 3 * c["P2"]["scatter_48_80K_rms"]
    assert abs(float(hs.alignment(0.8, 24.0)) - 0.0232) < 2e-4
    assert abs(c["field_sweep"]["4 K"]["anomalous_over_linear"][-1] - 0.586) < 2e-3
    b = [c[k]["bias_needed_per_aligned_spin"] for k in ("P1", "P2", "P3", "P4")]
    assert 0.007 < min(x["s=1"] for x in b) and max(x["s=0.4"] for x in b) < 0.075
    dp = hs.part_dipole()
    for k in ("D", "E", "P3"):
        assert dp[k]["largest_share_of_Drude_rate"] <= 0.034
        assert dp[k]["largest_share_of_Drude_rate"] == d["dipole_scattering"][k]["largest_share_of_Drude_rate"]


def test_graded_interface_alloy():
    # Al tailing into the cap (atom probe, Mazumder et al. 2012): stored results are consistent (abrupt
    # alloy rate equals the budget's, k of the abrupt case equals run_scaling_p.py), and a fresh solve of
    # sample B reproduces the stored rise of alloy scattering for a 1 nm tail
    import json
    sys.path.insert(0, os.path.join(HERE, "..", "scripts"))
    R = os.path.join(HERE, "..", "results")
    d = json.load(open(os.path.join(R, "graded_interface.json")))
    for k in ("Zheng B", "Zheng C", "Zheng D AlN below", "Zheng E / Ng", "Patelli 860C"):
        assert abs(d["quantum_limit_bound"][k]["abrupt_alloy_rate_check"] - 1) < 1e-6
        r = d["cases"][k]["graded"]["w=1.0 nm"]["alloy_rate_ratio"]
        assert 2.3 < r < 5.0
    ks = d["density_slope_P3"]
    sp = json.load(open(os.path.join(R, "scaling_p.json")))["k"]["alloy"]
    assert abs(ks["w=0.0 nm"]["k"] - sp) < 0.11            # graded_interface.json still has the nominal cap Mg at the barrier (2e19), scaling_p.json the measured 1.25e19
    assert -0.8 < ks["w=1.0 nm"]["k"] < -0.7 and -0.6 < ks["w=2.0 nm"]["k"] < -0.5
    import holegas.build as hb
    import run_graded_interface as G
    orig = hb.layer

    def layer_with_x(name, t, x, *a, **k):
        L = orig(name, t, x, *a, **k)
        L._x = x
        return L
    G.B.layer = layer_with_x
    try:
        kw = G.make("Zheng B", False, 0.0)
        a, g = G.solve(kw, 0.0), G.solve(kw, 1.0)
    finally:
        G.B.layer = orig
    assert abs(a["p"] - d["cases"]["Zheng B"]["p_abrupt"]) / a["p"] < 1e-3
    assert abs(g["I"] / a["I"] - d["cases"]["Zheng B"]["graded"]["w=1.0 nm"]["alloy_rate_ratio"]) < 0.02


def test_plateau_cap_al():
    # Al spread evenly over the first 1 to 3 nm of the cap at a quarter to a third of the barrier Al
    # (electron microscopy of MOCVD caps, Papamichail et al. 2024): the alloy rise and the quantum-limit
    # bound match the 1 to 2 nm tails, and a fresh solve of sample B reproduces the stored rate
    import json
    sys.path.insert(0, os.path.join(HERE, "..", "scripts"))
    R = os.path.join(HERE, "..", "results")
    d = json.load(open(os.path.join(R, "graded_interface.json")))
    for k in ("Zheng E / Ng", "Zheng D AlN below", "Patelli 860C"):
        v = d["plateau"]["cases"][k]
        b = d["quantum_limit_bound"][k]
        assert all(e["converged"] for e in v.values())
        assert all(2.4 < e["alloy_rate_ratio"] < 4.5 for e in v.values())
        lo = min(e["g_ql_U=0.8"] for e in v.values())
        hi = max(e["g_ql_U=0.6"] for e in v.values())
        assert lo > 0.97 * b["w=2.0 nm, U=0.8"] and hi < 1.03 * b["w=1.0 nm, U=0.6"]
    import holegas.build as hb
    import run_graded_interface as G
    orig = hb.layer

    def layer_with_x(name, t, x, *a, **k):
        L = orig(name, t, x, *a, **k)
        L._x = x
        return L
    G.B.layer = layer_with_x
    try:
        o = G.solve(G.make("Zheng B", False, 0.0), 0.0, plateau=(1.0 / 3.0, 1.0))
    finally:
        G.B.layer = orig
    st = d["plateau"]["cases"]["Zheng B"]["share=0.33, t=1 nm"]
    assert abs(o["I"] / st["I_per_nm"] - 1) < 0.01


def test_interlayer_alloy_d():
    # MOCVD 'AlN' interlayers come out as Al0.47Ga0.53N (atom probe, Mazumder et al. 2013): for sample D the
    # quantum-limit bound and density barely change against a pure AlN layer
    import json
    d = json.load(open(os.path.join(HERE, "..", "results", "graded_interface.json")))
    il, qb = d["interlayer_047"]["cases"], d["quantum_limit_bound"]
    for k in ("Zheng D", "Zheng D AlN below"):
        assert all(e["converged"] for e in il[k].values())
        assert abs(il[k]["w=0 nm"]["g_ql_U=0.6"] / qb[k]["w=0 nm, U=0.6"] - 1) < 0.05
        assert abs(il[k]["w=1 nm"]["g_ql_U=0.8"] / qb[k]["w=1.0 nm, U=0.8"] - 1) < 0.05
        assert abs(il[k]["w=0 nm"]["p"] / d["cases"][k]["p_abrupt"] - 1) < 0.01


def test_density_deeper_mg():
    # barrier Mg 0.04 eV deeper or shallower than 0.17 + 0.34 x eV (Hall on MOCVD p-Al0.25Ga0.75N gives
    # about 0.295 eV, Lanjani thesis 2025): the unshifted run reproduces run_density_pf_sc.py and the
    # densities move by at most 7 %
    import json
    d = json.load(open(os.path.join(HERE, "..", "results", "density_deeper_mg.json")))
    for k, v in d.items():
        r0 = v["shift=+0.00 eV"]["ratio"]
        assert abs(r0 / v["ratio_reference"] - 1) < 1e-3
        for s in ("shift=+0.04 eV", "shift=-0.04 eV"):
            assert v[s]["converged"] and abs(v[s]["ratio"] / r0 - 1) < 0.07


def test_zhang_points_are_the_plotted_markers():
    # Zhang et al. measured B, D and E from 20 K and plotted markers every 20 K for B and D: no reading in between
    import json
    d = json.load(open(os.path.join(HERE, "..", "data", "zhang2026_fig3b_RT_digitized.json")))
    assert [q[0] for q in d["B"]][:4] == [20, 40, 60, 80] == [q[0] for q in d["D"]][:4]
    assert [q[0] for q in d["C"]][:5] == [15, 20, 30, 40, 60]
    assert min(q[0] for q in d["E"]) == 20
    r = dict(map(tuple, d["D"]))
    assert abs(r[20] / r[60] - 1.22) < 0.02


def test_theory_against_flat_line():
    # the theory must beat a flat line per gas overall, and is not claimed to fit E, P2 and P4 better than one
    import json
    d = json.load(open(os.path.join(HERE, "..", "results", "flat_line_test.json")))
    th = d["theory"]["theory, t integral"]
    assert th["rms"] < 0.75 * d["flat"]["rms"]
    assert all(th["per_gas"][n] < d["flat"]["per_gas"][n] for n in ("D", "P1", "P3"))
    assert all(th["per_gas"][n] > d["flat"]["per_gas"][n] for n in ("E", "P2", "P4"))
    m, c = d["g_lowest_over_56K_measured"], th["g_lowest_over_56K"]
    assert all((m[n] - 1) * (c[n] - 1) > 0 for n in ("D", "P1", "P2", "P3"))
    assert d["theory"]["no interaction, alpha = 0.26 (largest computed)"]["rms"] > 2.5 * d["flat"]["rms"]      # 4 times with the published vibrations (up to 1.75.0)
    for v in d["hall_split_24_56K"].values():
        assert v["density"]["slope"] < 0 and v["mobility"]["24K_over_mean_48_56K"] < 1.02


def test_uneven_density_fit():
    """Resistance and Hall density of B and C together: the numbers quoted in the Letter."""
    import json
    d = json.load(open(os.path.join(HERE, "..", "results", "hall_patches.json")))
    for n, s, k in (("B", 0.679, 2.19), ("C", 0.996, 1.41)):
        r = d["patches"][n]
        assert abs(r["s"] - s) < 0.02 and abs(r["klc"] - k) < 0.02
        assert r["rms_ln"] < 0.012 and r["rms_ln_other_larger_networks"] < 0.0145
        g = r["gases"][n]
        assert abs(g["Hall_over_100K"][0] / g["Hall_over_100K_measured"][0] - 1) < 0.04
        assert g["Hall_over_100K_at_20_40K_if_stuck_holes_give_none"][0] < 0.3
    assert d["patches"]["D"]["rms_ln"] > 0.05
    assert abs(d["network_check_k3_s0.1"]["network"] - d["network_check_k3_s0.1"]["formula"]) < 0.005


def test_hall_followups():
    """Checks behind the uneven-density picture: stuck holes, the role of the barrier Mg, what stays unexplained."""
    import json
    R = os.path.join(HERE, "..", "results")
    f = json.load(open(os.path.join(R, "hall_followups.json")))
    q = json.load(open(os.path.join(R, "hall_quantum.json")))
    for n in "BC":
        assert f["strict"][n]["Hall_over_100K"][0] < 0.9 < 1.1 < f["strict"][n]["Hall_measured"][0]   # wrong direction
        d = f["barrier"][n]["density_over_as_measured"]
        assert d["barrier Mg x 0.5"] < 0.4 and d["barrier Mg x 1.5"] > 1.5
        assert abs(d["Al fraction +0.02"] - 1) < 0.01 and abs(d["Al fraction -0.02"] - 1) < 0.01
    assert all(f["above_g1"][n]["s free"]["Hall"][0] < 1.06 for n in ("P1", "P2", "P3", "P4"))
    assert all(abs(v - 1) < 0.01 for v in q["clean"]["damping 0.3 kT"]["Hall_over_true_density"])
    for k in ("W = 3.5", "W = 4.5", "W = 5.5"):
        assert q[k]["sheets"] == 100
        assert all(0.87 < v < 0.99 for v in q[k]["damping 0.3 kT"]["Hall_over_true_density"])


def test_uneven_density_above_g1():
    """One uneven density for the resistance and the Hall density of D, E and P1 to P4: the numbers of the Letter."""
    import json
    d = json.load(open(os.path.join(HERE, "..", "results", "uneven_all.json")))
    t = d["tests"]
    assert t["uneven"]["rms_Hall"] < 0.5 * t["even"]["rms_Hall"]
    assert -0.001 < t["uneven"]["rms_R"] - t["even"]["rms_R"] < 0.005            # the resistance is not described better
    assert t["network"]["E"]["Hall_rise"] > 1.05 and t["uneven"]["change"]["E"]["Hall_measured"] == 1.0   # wrong for E
    assert abs(t["network"]["D"]["Hall_rise"] - t["uneven"]["change"]["D"]["Hall_measured"]) < 0.05
    assert all(v["rms_R"] < 0.022 and -0.465 < v["F"] < -0.415 for v in t["even_own_F"]["c = 1"].values())


def test_network_hall():
    """The Hall part of the resistor network: a uniform gas, and patches only a few cells wide against the same patches on cells four times finer
    (the old average over the fields failed the second test by up to 20 %)."""
    import numpy as np
    sys.path.insert(0, os.path.join(HERE, "..", "scripts"))
    import run_hall_patches as hp
    g = np.full((16, 16), 0.7)
    a, b = hp.network(lambda v: g, lambda v: g * g / 2.0, g, 16)
    assert abs(a - 0.7) < 1e-12 and abs(a * a / b - 2.0) < 1e-10
    out = []
    u0 = hp.level_field(48, 3.0, 1, 0.9, "lognormal")
    for k in (1, 4):
        u = np.repeat(np.repeat(u0, k, 0), k, 1)
        g = u ** 3
        a, b = hp.network(lambda v: g, lambda v: g * g / u, u, 48 * k)  # noqa: B023
        out.append(a * a / b)
    assert abs(out[0] / out[1] - 1) < 0.03


def test_random_mg():
    """Single Mg ions at random places, holes that repel each other: the numbers of the Letter and Fig. 4."""
    import json
    R = os.path.join(HERE, "..", "results")
    import numpy as np
    sys.path.insert(0, os.path.join(HERE, "..", "scripts"))
    import run_ion_spread as sp
    assert abs(sp.xc_length(0.029, corr=False) - 2 * (8 * np.pi ** 3 * 0.029) ** -0.5) < 1e-3     # exchange term of Allison et al. (2006), Eq. (1)
    s = json.load(open(os.path.join(R, "ion_spread.json")))
    m = json.load(open(os.path.join(R, "ion_maps.json")))
    u = json.load(open(os.path.join(R, "uneven_predicted.json")))
    x = json.load(open(os.path.join(R, "extra_checks.json")))
    for n, k in (("B", "Zheng B"), ("C", "Zheng C"), ("E", "Zheng E / Ng")):
        assert abs(s[n]["mean_height"] / (x[k]["puddles"]["density_rms_cm2"] / x[k]["p_cm2"]) - 1) < 0.02        # as before without the additions
        assert s[n]["full q<kF"] > s[n]["free q<kF"] > s[n]["profile q<kF"]
    for c in ("1", "1.5", "2"):
        assert m["B full cut=%s m=1" % c]["rms_ln"] < 0.03 < 0.08 < m["C full cut=%s m=1" % c]["rms_ln"]
        assert 1.24 < m["B full cut=%s m=1" % c]["Hall_over_100K"]["20"] < 1.34 and 1.23 < m["C full cut=%s m=1" % c]["Hall_over_100K"]["20"] < 1.34
        assert all(1.17 < m["%s %s cut=%s m=1" % (n, w, c)]["Hall_over_100K"]["20"] < 1.325 for n in "BC" for w in ("thick", "thick pair"))
    for w, k in u["network"].items():
        assert k["E"]["Hall_rise"] < 1.025 and k["P3"]["Hall_rise"] < 1.05 and (1.07 if w[:5] == "thick" else 1.09) < k["D"]["Hall_rise"] < 1.28
    b = u["best"]
    assert all(b[k]["rms_Hall"] < 0.8 * b["even"]["rms_Hall"] for k in b if k.endswith("below"))


def test_grouped_mg():
    """Mg ions in groups at one depth, holes that mirror them (superseded by run_ion_maps.py), and the scattering by groups."""
    import json
    R = os.path.join(HERE, "..", "results")
    m = json.load(open(os.path.join(R, "grouped_maps.json")))
    g = json.load(open(os.path.join(R, "grouped_mg.json")))
    assert m["B"]["1"]["rms_ln"] > 0.03 and m["C"]["1"]["rms_ln"] > 0.1
    assert m["B"]["8"]["rms_ln"] < 0.01 and m["C"]["16"]["rms_ln"] < 0.01
    for n in ("B", "C", "D, AlN below"):
        assert all(0.7 < v < 2 for v in g[n]["scattering_grouped_over_single"].values())


def test_budget_with_holes_that_keep_apart():
    """The disorder budget, Table S3 and Fig. 3(a): charges, all known centres, the steps left over, and two cross-checks."""
    import json
    import numpy as np
    R = os.path.join(HERE, "..", "results")
    sys.path.insert(0, os.path.join(HERE, "..", "scripts"))
    import run_budget_xc as bx
    b = json.load(open(os.path.join(R, "budget_xc.json")))
    q = json.load(open(os.path.join(R, "quantum_uneven.json")))
    old = json.load(open(os.path.join(R, "budget.json")))
    for n in ("B", "C", "D, AlN below", "D, AlN on top", "E", "P1", "P2", "P3", "P4"):
        lo, hi = b[n]["g_charged_thin"]
        t1, t2 = b[n]["g_charged_thick"]                             # thickness put in in two ways; 1.5 to 2.8 times stronger than with the average repulsion alone
        assert b[n]["g_charged"] == [min(t1), max(t2)] 
        s = " 100 K" if n in "BC" else ""
        av = np.mean(q["scatter" + s][n]["average repulsion only"]["g"])
        assert all(1.4 < av / np.mean(q["scatter" + s + ", " + w][n]["holes keep apart"]["g"]) < 2.85 for w in ("thick", "thick pair"))
        a, c = b[n]["g_charged_average_repulsion_only"]
        assert 2.2 < a / hi and c / lo < 5.7                          # older form, thin gas and constant response beyond k_F
        assert max(b[n]["height_nm"]["holes keep apart"][w][1] for w in ("2 nm", "2.5 nm", "3 nm")) < 0.68
        assert b[n]["height_nm"]["average repulsion only"]["2 nm"][1] > 1.8 * b[n]["height_nm"]["holes keep apart"]["2 nm"][1]
    assert all(b[n]["all_over_Drude"][0] < 1.105 and b[n]["all_over_Drude"][1] > 2 for n in ("P1", "P2", "P3", "P4")) and b["P1"]["all_over_Drude"][0] < 1 and all(b[n]["all_over_Drude"][0] > 1.3 for n in ("C", "D, AlN below", "D, AlN on top", "E"))
    assert b["B"]["all_over_Drude"][0] < 1 < b["B"]["all_over_Drude"][1]     # B within the range
    u = b["GaN/AlN 190 cm2/Vs"]["holes keep apart"]
    assert 0.19 < u["2 nm"] < u["3 nm"] < 0.55
    k = np.array([b["anneal"]["k_all"][w] for w in ("2 nm", "3 nm")])
    assert -0.95 < k.min() and k.max() < 0.35
    # neutral Mg: heavy holes of B (no light holes) as in the old budget
    assert abs(b["B"]["g_neutral"][0] / old["Zheng B"]["g_neutral_lo"] - 1) < 0.01
    # roughness against a direct sum for a gas without thickness and without the holes' answer: f = 1 for a point-like profile at large q only, so test f itself
    z, w = np.array([0.0]), np.array([1.0])
    f = bx.hidden(z, w, 0.1, np.array([0.5]), False)[0]
    assert abs(f - 0.5 * 0.29 / 2 / (1 + 0.5 * 0.29 / 2)) < 1e-9
    # the self-consistent quantum density agrees with the linear response used for the maps
    for n in ("B", "C", "D, AlN below"):
        d = q["density"][n]["20 K"]
        assert abs(d["quantum, waves up to k_F, 2 k_F, all"][1] / d["linear, same"][1] - 1) < 0.16
    # independent holes: at most a small rise of the Hall density
    for n in ("hall B W=60", "hall C W=70"):
        for c in ("damping 0.3 kT", "damping 1.0 kT"):
            assert q[n][c]["rise 20 K over 100 K"][0] < 1.12


def test_steps_with_the_charge_that_moves():
    """run_steps.py: the matrix element against a direct sum, and the heights of Table S3."""
    import json
    import numpy as np
    R = os.path.join(HERE, "..", "results")
    sys.path.insert(0, os.path.join(HERE, "..", "scripts"))
    import run_steps as st
    s = json.load(open(os.path.join(R, "steps.json")))
    # a gas p at a wall with fixed charge sigma = p has no field in the barrier; far-reaching ripples (q -> 0) then move everything together, and the
    # wall and the charge must cancel up to the pull of the charges behind (none here): M(0)/h = -(e^2/2 eps)(sigma - p) = 0
    z, U = st.bare_gas(800.0, 0.1, 0.1, 1.9, 1.88, st.E2)
    M = st.one_hole(z, U, 800.0, 0.1, 1e-4)
    assert abs(M) < 0.06 * 2 * np.pi * st.E2 * 0.1
    for n in ("C", "D, AlN below", "E"):
        g = s[n]["g for 0.26 nm"]
        assert g["as calculated"]["2.5 nm"] > 5 * g["usual formula"]["2.5 nm"]
        a, b = s["corrugated"][n]["q=1.2/nm"]["first order"], s["corrugated"][n]["q=1.2/nm"]["h=0.05 nm"]
        assert abs(a / b - 1) < 0.06
    h = {n: [s[n]["height_nm closing the gap"]["with second order"][w] for w in ("2 nm", "2.5 nm", "3 nm")] for n in ("C", "D, AlN below", "D, AlN on top", "E")}
    assert min(v[0] for v in h["C"]) > 0.89 and min(v[0] for v in h["D, AlN below"] + h["E"]) > 0.34
    assert max(v[1] for v in h["D, AlN on top"]) < 0.41


def test_extra_donors_and_stls():
    """run_extra_donors.py: STLS code against the exact free gas; donors that close the gaps."""
    import json
    import numpy as np
    sys.path.insert(0, os.path.join(HERE, "..", "scripts"))
    import run_extra_donors as ed
    k, _, S = ed.stls(1e-4, lambda y: 1 + 0 * y)
    assert abs(np.interp(1.0, k, S) - 2 / np.pi * (np.arcsin(0.5) + 0.5 * np.sqrt(0.75))) < 5e-3
    d = json.load(open(os.path.join(HERE, "..", "results", "extra_donors.json")))
    for n, lim in (("C", 1.3), ("D, AlN below", 1.1), ("D, AlN on top", 1.1), ("E", 1.1)):
        assert 0.75 < d["theory"][n]["Born rate over that used"]["STLS with thickness"] < lim
        assert d["theory"][n]["Born rate over that used"]["average repulsion only"] < 0.25
    m = d["GaN/AlN, donors 1.6e19 in 3 nm"]
    assert m["average repulsion only"] > 2 * m["as used"] > 4 * max(m["measured, 1/(1/mu_without - 1/mu_with)"])


def test_strain_around_a_step():
    """run_steps.strain: wide ripples give no extra strain, and the two parts have opposite signs above the wall."""
    import numpy as np
    sys.path.insert(0, os.path.join(HERE, "..", "scripts"))
    import run_steps as st
    z = np.array([0.3, 0.6, 1.0, 2.0])
    a, b = st.strain(0.01, z, 0.25, st.DEF[0])
    assert np.abs(a).max() < 1 and np.abs(b).max() < 1
    a, b = st.strain(0.9, z, 0.25, st.DEF[0])
    assert (a < 0).all() and (b > 0).all() and np.abs(a + b).max() < 0.6 * np.abs(a).max() + 12
    # linear in the Al fraction (small strain)
    c, d = st.strain(0.9, z, 0.5, st.DEF[0])
    assert np.allclose(c, 2 * a) and np.allclose(d, 2 * b)


def test_spin_limit_and_spin_sheets():
    """run_spin_limit.py: the best gases stop improving on cooling in every variant; run_spin_sheets.py: exchange-correlation potential without polarization."""
    import json
    import numpy as np
    sys.path.insert(0, os.path.join(HERE, "..", "scripts"))
    d = json.load(open(os.path.join(HERE, "..", "results", "spin_limit.json")))
    fits = [r for v in d.values() if isinstance(v, list) for r in v]
    assert len(fits) == 48
    assert all(10 <= r["T of largest g"]["P1"] <= 16 and 12 <= r["T of largest g"]["P3"] <= 16 for r in fits)
    assert d["measured g(4.4 K)/g(24 K) of P2"] > max(r["g(4.4 K)/g(24 K) of P2"] for r in fits)
    for k, v in d["each gas alone"].items():
        rms = [r["rms"] for r in v]
        assert (np.argmin(rms) == 0) == (not k.endswith(" E"))
    import run_spin_sheets as ss
    n = np.array([0.02])
    assert abs(ss.v_xc(n, n)[0][0] / np.interp(0.04, ss.Q._n, ss.Q._vxc) - 1) < 1e-3
    s = json.load(open(os.path.join(HERE, "..", "results", "spin_sheets.json")))
    assert s["C W=70"]["unpaired share"][2] > 0.5 > s["B W=60"]["unpaired share"][2] and max(s["P3 W=73"]["unpaired share"]) < 0.08
    for n in ("C W=70", "B W=60"):
        for c in ("damping 0.3 kT", "damping 1 kT"):
            free, eq = s[n]["spins free"][c]["g"], s[n]["spins equal"][c]["g"]
            assert free[3] < free[2] and eq[3] > eq[2] and eq[3] > 1.7 * free[3]
    # free energy of a uniform gas without ions: levels and double counting give back the kinetic and exchange-correlation energy
    K = {**ss.Q.kernel("B"), "slabs": []}
    S = ss.Q.Sheet(K, 12, 1.5, 0.0, 0)
    n0 = S.num / (12 * 1.5) ** 2
    v = float(ss.v_xc(np.array([n0 / 2]), np.array([n0 / 2]))[0][0])
    F0, F1 = ss.free_energy(S, np.zeros((2, 12, 12)), 40.0), ss.free_energy(S, np.full((2, 12, 12), v), 40.0)
    assert abs(F0 - F1) < 1e-6 * abs(F0)


def test_second_hole_on_neutral_mg():
    """energy of a charge in the gas: free-energy difference close to the linear response for a small charge; stored results: caught holes drop out of the Hall density"""
    import json
    import numpy as np
    import run_aplus_gas as ag
    K = ag.Q.kernel("E")
    K["A"] = 0.53 / K["kF"]
    r = np.arange(0.005, 12, 0.01)
    n = np.exp(-r ** 2 / 2 / 0.9 ** 2)
    n = 0.1 * n / np.sum(2 * np.pi * r * n * 0.01)                 # a tenth of a hole
    d, lin, n0, err = ag.push(K, r, n, 100.0, 20)
    assert abs(d / lin - 1) < 0.15 and d < 0 and err < 0.01
    o = json.load(open(os.path.join(HERE, "..", "results", "aplus_gas.json")))
    for h in o["Hall"]:
        if h["random site energies (meV)"] == 0:
            assert abs(h["Hall density over true density"][1] - h["share of holes not captured"]) < 0.06
        elif h["share of holes not captured"] < 0.6:
            assert h["Hall density over true density"][1] < 0.8
    share = {k: [v["captured share at 20, 60, 100, 150 K"][0] for v in a.values()] for k, a in o["captured"].items()}
    assert min(share["B, thin"] + share["B, thick"]) > max(share["C, thin"] + share["C, thick"]) > max(share["E, thin"] + share["E, thick"])


def test_thickness_of_the_gas():
    """exchange reduced by the thickness: no change for a thin gas; less for a thicker one; energy ratio of an exponential form factor against direct integration; stored results"""
    import json
    import numpy as np
    import run_quantum_uneven as qu
    q = np.linspace(0, 12, 2401)
    K = {"p": 0.05, "q": q, "F": np.ones_like(q), "x": 0.0}
    a = qu.thick(K)
    assert abs(a["x"] / qu.sp.xc_length(0.05) - 1) < 1e-2 and np.allclose(a["vxc"], qu._vxc)
    b, c = qu.thick({**K, "F": np.exp(-0.5 * q)}), qu.thick({**K, "F": np.exp(-1.0 * q)})
    assert 0 < c["x"] < b["x"] < a["x"]
    kF = np.sqrt(2 * np.pi * 0.05)
    # in real space: the hole around each hole is (2 J1(kF r)/(kF r))^2, and F = exp(-q d) means 1/sqrt(r^2 + d^2) in place of 1/r
    from scipy.special import j1
    R = np.linspace(1e-3, 400, 400000) / kF
    h = (2 * j1(kF * R) / (kF * R)) ** 2 * R
    direct = np.sum(h / np.sqrt(R ** 2 + 0.25)) / np.sum(h / R)
    assert abs(np.interp(0.05, qu._n, b["ratio"]) / direct - 1) < 0.01
    s = json.load(open(os.path.join(HERE, "..", "results", "spin_sheets.json")))
    for n in ("C W=70, thick", "C W=70, thick pair", "B W=60, thick", "B W=60, thick pair"):
        v = s[n]
        assert v["unpaired share"][2] > 0.4 > 0.05 > v["unpaired share"][0]
        assert all(v["spins free"][c]["g"][3] < 0.5 * v["spins equal"][c]["g"][3] for c in ("damping 0.3 kT", "damping 1 kT"))
    p = s["P3 W=73, thick"]
    assert p["unpaired share"][2] < 0.2 and all(p["spins free"][c]["g"][2] > p["spins free"][c]["g"][1] > p["spins free"][c]["g"][0] for c in ("damping 0.3 kT", "damping 1 kT"))


def test_monte_carlo_fields_and_energies():
    """limits and tabulated values of the fits to quantum Monte Carlo data; the response of a sheet follows the field; reduction of the energy by the thickness"""
    import json
    import numpy as np
    import run_ion_spread as sp
    import run_quantum_uneven as qu
    import run_spin_sheets as ss
    assert abs(sp.qmc_field(np.array([0.5]), 1e-3)[1] - 1 / np.pi) < 1e-6                                # exchange only
    for rs in (2.0, 5.0, 9.0):
        g, A = sp.qmc_field(np.array([1e-3, 1.0, 2.0, 2.5]), rs)
        n = 1 / (np.pi * (rs * sp.AB) ** 2)
        assert abs(A / (np.sqrt(2 * np.pi * n) * sp.xc_length(n)) - 1) < 1e-3 and abs(g[0] - 1) < 1e-2 and np.all(np.abs(g - 1) < 0.25)   # compressibility; linear up to 2.5 k_F
        assert abs(ss.spin_field(np.array([1e-3]), rs)[0] - 1) < 1e-2 and np.all(np.abs(ss.spin_field(np.array([0.5, 1.0, 1.5]), rs) - 1) < 0.12)
    for (rs, z), v in {(1, 0): -0.221097, (5, 0): -0.0989, (10, 0): -0.0605, (5, 1): -0.0279, (10, 1): -0.0194}.items():   # Ry, from libxc (LDA_C_2D_AMGB)
        assert abs(ss.amgb(rs, z) - v) < 1.5e-4
    K = qu.kernel("E")
    a, b = qu.thick(K), qu.thick(K, qu.PAIR)
    assert 0 < b["x"] < a["x"] < K["x"]
    f = sp.thick_field(*sp.charges("Zheng E / Ng", False, K["p"])[:2], K["p"])
    S = qu.Sheet({**a, "slabs": []}, 12, 0.53 / K["kF"], 0.0, 0)
    chi, eps = S.linear(20.0)
    i = S.q > 0
    assert np.allclose(eps[i], (1 + (S.v - 2 * np.pi * qu.E2 / np.where(i, S.q, 1) * f(np.where(i, S.q, 1))) * chi)[i], rtol=2e-2)
    t = json.load(open(os.path.join(HERE, "..", "results", "thickness.json")))
    assert all(1.3 < v["ratio"] < 1.4 for n, v in t.items() if n != "B")


def test_missing_centres_and_width():
    """the number of small centres at the quantum limit, and the width of the site energies against the weak-scattering limit; exact g of a sheet with weak site energies"""
    import json
    import numpy as np
    import run_missing_count as mc
    import run_together as tg
    n = mc.count(1.0, (1.0, 1.0), (1e9, 1e9))
    assert abs(n[0] - np.pi / 2) < 1e-6                                   # g = 1 needs pi/2 centres per hole
    assert mc.count(1.0, (2.0, 3.0), (1.0, 2.5))[0] == 0
    # 1/tau = 4 hbar/m per centre and unit area, g = 2 pi hbar p tau/m: the same g by another road
    p, N = 0.047, 0.05
    assert abs(2 * np.pi * p / (4 * N) - np.pi * p / 2 / N) < 1e-12
    K = {"p": 0.09}
    W = tg.width(K, 5.0, 0.7)
    assert abs(2 * np.pi * tg.Q.HB2M * 0.09 / (W ** 2 / 12 * 0.49 / tg.Q.HB2M) - 5.0) < 1e-9
    o = json.load(open(os.path.join(HERE, "..", "results", "missing_count.json")))
    k = "missing small centres at the quantum limit (1e12 cm^-2)"
    assert o["C"][k][0] > 2.4 and o["E"][k][0] > 2.4 and o["P1"][k][0] == 0 and all(o[q][k][0] < 0.4 for q in ("P2", "P3", "P4"))
    q = o["near and far from Mg"]                                         # as much is missing 10 to 20 nm from the doped cap as among the Mg
    a, b = [[np.mean(v) for v in q[n].values()] for n in ("among Mg", "10 to 20 nm from the doped cap")]
    assert 3.9 < min(a) and max(a) < 6.2 and 4.8 < min(b) and max(b) < 10 and abs(q["no Mg at the interface, all scattering"]["G1"] - 3.68) < 0.1
    z = o["Si and O that would fill the gap, if they scatter as at the GaN/AlN interface"]
    assert abs(z["atoms there (1e12 cm^-2)"] - 4.8) < 0.01 and all(2.4 < v < 2.8 for v in z["centres at the limit per atom"])
    c = o["charges, scattering over calculated"]                          # B allows less than half of the factor seen at the GaN/AlN interface
    assert all(u < 0.5 * w for u, w in zip(c["largest factor the Drude g allows"]["B"], c["at the GaN/AlN interface"]))
    v = [x for q_ in z["needed (1e12 cm^-2)"].values() for x in q_]
    assert len(v) == 16 and 0.6 < min(v) and max(v) < 4.2
    # N = e / (4 hbar mu) against g = pi p / (2 N) with g = h p mu / e
    p_, mu = 5e16, 0.002
    N_ = 1.602177e-19 / (4 * 1.0545718e-34 * mu)
    assert abs(np.pi * p_ / 2 / N_ / (6.62607e-34 * p_ * mu / 1.602177e-19) - 1) < 1e-4
    r = json.load(open(os.path.join(HERE, "..", "results", "together.json")))
    assert all(0.7 < v < 1.05 for n in r for q in r[n]["g together over adding the rates"] for v in q)


def test_known_centres_do_not_make_an_insulator():
    """with the known centres only, few spins of B and C are unpaired and C stays a conductor at every damping; with the extra disorder unpaired spins hold the holes back"""
    import json
    s = json.load(open(os.path.join(HERE, "..", "results", "spin_sheets.json")))
    for n in ("B W=22.5, thick", "B W=22.5, thick pair", "C W=23.4, thick", "C W=23.4, thick pair"):
        assert s[n]["unpaired share"][1] < 0.3
        assert all(v["g"][1] > 0.9 * v["g"][0] for v in s[n]["spins free"].values())
    d = json.load(open(os.path.join(HERE, "..", "results", "phase_breaking.json")))
    g = lambda k: d[k]["g (T, damping)"]  # noqa: E731
    assert min(g("main, known, free")[1]) > 1.4
    assert max(g("main, extra, free")[1]) < 0.3 and min(g("main, extra, free")[1]) < 0.06 and min(g("main, extra, equal")[1]) > 0.5
    a, b = g("size, extra, 40 x 40 sites")[1], g("size, extra, 56 x 56 sites")[1]
    assert all(1 < y / x < 1.4 for x, y in zip(a, b))


def test_phonons():
    """published strength: about 60 cm^2/Vs at 300 K and 5e13 cm^-2; warm and cold limits; what the correction changes"""
    import json
    import phonons as ph
    assert abs(ph.mu_warm(5e13, 300) - 60) < 1
    assert abs(ph.mu_warm(5e13, 100) / ph.mu_warm(5e13, 300) - 3) < 1e-9 and abs(ph.mu_warm(4e13, 100) / ph.mu_warm(5e12, 100) - 0.5) < 1e-9
    assert abs(ph.bg(1.2e13, 2000) - 1) < 2e-3 and ph.bg(1.2e13, 10) < 0.05
    assert abs(ph.bg(1.2e13, 4) / ph.bg(1.2e13, 2) - 2 ** 3) < 0.3                    # rate ~ T^4 when cold (vibrations along the gas only), the warm rate ~ T
    d = json.load(open(os.path.join(HERE, "..", "results", "phonons.json")))
    r = {float(k): v["rms"] for k, v in d["strength"].items()}
    assert r[1.0] < r[0.0] and min(r, key=r.get) in (1.5, 2.0) and r[4.0] > r[0.0]
    assert all(-0.47 < v["F"] < -0.42 and v["rms"] < 0.024 for v in d["own F"].values())
    assert all(d["edge"][n]["with"]["rms"] < d["edge"][n]["without phonons"]["rms"] for n in "BC")


def test_spacer_series():
    """the five gases read from T. Zhang et al. (2025): the three panels agree; X1 follows the crossover; the cap Mg is too far to be the cause; what the stacks can hold"""
    import json
    import numpy as np
    x = json.load(open(os.path.join(HERE, "..", "data", "samples.json")))["Zhang T 2025"]
    d = json.load(open(os.path.join(HERE, "..", "results", "spacer_series.json")))
    for n in ("X1", "X2", "X3", "X4", "X5"):
        a = np.array(x[n]["T_R_p_mu"][:5], float)
        assert np.all(np.abs(a[:, 1] * a[:, 2] * a[:, 3] * 1.602e-19 - 1) < (0.055 if n == "X1" else 0.035))
    assert abs(x["X5"]["T_R_p_mu"][0][3] / 49.67 - 1) < 0.01 and abs(x["X2"]["T_R_p_mu"][0][2] / 5.23e13 - 1) < 0.01
    m = {n: v for n, v in d["data"]["lowest resistance"].items() if not v["still falling"]}
    assert set(m) == {"B", "C", "D", "E", "P2", "P4", "Wa", "X1"} and m["X1"]["g"] < 1.65
    T = {n: sum(v["within 1.5 %"]) / 2 for n, v in m.items()}
    assert T["C"] > T["X1"] > T["B"] > T["Wa"] > T["D"] > max(T["P2"], T["P4"], T["E"])
    cap = {"X4": 4.1, "X5": 4.1, "S": 1.0, "Pa": 3.0}
    for n, c in d["charged"].items():
        assert min(min(v) for v in c["g of charged centres alone"].values()) > 5 * max(c["Drude g without phonons"])
        assert max(c["neutral Mg that Eq. (1) would need (1e19 cm^-3)"]) > 0.85 * cap[n]
    for n in ("X2", "X3"):
        assert d["density"][n]["measured"] > 1.4 * d["density"][n]["most, cap Mg in the AlGaN and AlN"]


def test_far_gases_steps_and_turning():
    """steps can close the gap of X5 (AlN at the holes) but not of X4, S and Pa; the order of the turning temperatures is not chance; neither picture gives the temperatures"""
    import json
    s = json.load(open(os.path.join(HERE, "..", "results", "spacer_series.json")))["steps"]
    h = {n: [x for L in ("1.5 nm", "2 nm", "2.5 nm", "3 nm") for x in v["height that closes the gap (nm)"][L]] for n, v in s.items()}
    assert max(h["X5"]) < 0.26 and min(h["X4"]) > 1.2 and min(h["S"]) > 0.4 and min(h["Pa"]) > 3
    assert all(min(x for t in s[n]["variants, height (nm)"].values() for v in t.values() for x in v) > 0.3 for n in ("X4", "S", "Pa"))
    assert all(s[n]["over Drude g"][0] > 4 for n in s)                                   # charges and alloy alone leave a gap in all four
    t = json.load(open(os.path.join(HERE, "..", "results", "turning.json")))
    assert t["order"]["gases"] == 10 and t["order"]["rank correlation"] < -0.93 and int(t["order"]["random orders that do as well"].split()[0]) < 20
    m = t["measured (K)"]
    for v in t["interference and interaction"].values():
        assert v["D"] is None and all(v[n] < m[n][0] for n in ("P2", "P4"))
    assert all(v > m[n][1] for n in ("X1", "Wa") for v in t["energy edge"][n].values())


def test_one_sample_with_a_gate():
    """MoS2 with a gate (Baugher et al. 2013): the temperature of the lowest resistance falls with g in both samples, and the crossover lies where the authors put it (0.8 and 0.3 h/e^2)"""
    import json
    d = json.load(open(os.path.join(HERE, "..", "results", "turning.json")))["one sample with a gate (MoS2)"]
    for s, gc in (("one layer", 1 / 0.8), ("two layers", 1 / 0.3)):
        v = sorted(d[s].values(), key=lambda q: q["g"])
        T = [q["T_K"] for q in v]
        assert all(a >= b for a, b in zip(T, T[1:])) and T[0] > 280 and v[-1]["limit"] == "coldest"
        turn = [q["g"] for q in v if q["limit"] != "coldest"]
        none = [q["g"] for q in v if q["limit"] == "coldest"]
        assert max(turn) < gc < min(none)
    a, b = d["one layer"]["50 V"], d["two layers"]["-50 V"]
    assert a["limit"] is None and b["limit"] is None and abs(a["g"] - b["g"]) < 0.05


def test_figure_text_size():
    """text in the figures of the papers is at least 8 pt on paper (indices and powers aside); needs the figures (scripts/make_figures.py) and pymupdf"""
    import pytest
    pymupdf = pytest.importorskip("pymupdf")
    for n, w in (("fig1", 510), ("fig2", 510), ("fig3", 510), ("fig4", 246), ("figS4", 510), ("figS8", 286), ("figS9", 510)):
        p = os.path.join(HERE, "..", "figures", n + ".pdf")
        if not os.path.exists(p):
            pytest.skip("figures not made")
        page = pymupdf.open(p)[0]
        k = w * 72 / 72.27 / page.rect.width
        size = [s["size"] * k for b in page.get_text("dict")["blocks"] for l in b.get("lines", []) for s in l["spans"] if s["text"].strip()]
        assert abs(k - 1) < 0.03 and all(v > 7.8 or 5.4 < v < 6.6 for v in size)


def test_other_materials():
    """single gated samples: two one-layer MoS2 samples share one line (Castillo Arvelo et al. 2023), and in WSe2 (Stanley et al. 2020) the best temperature never rises with g over 21 gate voltages"""
    import json
    t = json.load(open(os.path.join(HERE, "..", "results", "turning.json")))
    s = t["two more one-layer MoS2 samples"]
    assert len(s["steps compared"]) == 4 and s["largest difference between M1 and M2"] < 0.1
    for v in s["best temperature, range of g"].values():
        assert all(a[0] > b[0] and a[2] <= b[1] + 0.001 for a, b in zip(v, v[1:]))
    # the first sample (Baugher et al.) on the same line
    m1 = s["best temperature, range of g"]["M1"]
    for v in t["one sample with a gate (MoS2)"]["one layer"].values():
        q = [r[0] for r in m1 if r[1] - 0.02 <= v["g"] <= r[2] + 0.02]
        assert not q or v["within 1.5 %"][0] - 15 <= max(q) <= v["within 1.5 %"][1] + 45 or v["limit"] == "coldest" and q == [20]
    e = s["Fermi energy (meV)"]
    assert e["M1 at the crossover, g = 1.4"] < 0.6 * min(e["P1"], e["P2"], e["P4"])
    w = sorted(t["one WSe2 sample with a gate"], key=lambda v: v["g"])
    T = [v["T_K"] for v in w]
    assert len(w) == 21 and all(a >= b for a, b in zip(T, T[1:])) and T[0] == 90 and T[-1] == 1.8
    assert 0.47 < max(v["g"] for v in w if v["limit"] is None) < 0.6 < min(v["g"] for v in w if v["limit"] == "coldest") + 0.01
    # ReS2 (Pradhan et al. 2015) and WS2 (Ovchinnikov et al. 2014): the best temperature never rises with g beyond the reading error
    o = t["one sample each of ReS2 and WS2 with a gate"]
    assert [len(o["ReS2"]), len(o["WS2"])] == [14, 13]
    T = [v["T_K"] for v in o["ReS2"]]
    assert all(a >= b for a, b in zip(T, T[1:])) and T[0] == 350 and T[-1] == 20 and o["ReS2"][-1]["g"] < 4.6 and o["ReS2"][-2]["T_K"] == 100
    e = [v["within the reading error"] for v in o["WS2"]]
    assert all(b[0] <= a[1] and b[0] <= a[0] + 40 for a, b in zip(e, e[1:])) and max(e[-1]) < 80 and min(e[0]) > 200
    # an activated form fitted to the cold readings turns too cold
    a = t["activated form, turning temperature"]
    assert 60 < a["B"]["D_K"] < 75 and 90 < a["C"]["D_K"] < 105
    # MoSe2 (Kim et al. 2026): holes and electrons of one sample; g at the critical densities of the authors, from the density and mobility they give
    m = t["electrons and holes of one MoSe2 sample"]
    T = [v["T_K"] for v in m["holes"]]
    assert len(T) == 14 and all(a >= b for a, b in zip(T, T[1:])) and T[0] == 12.5 and T[-1] == 2.15 and all(a["g"] < b["g"] for a, b in zip(m["holes"], m["holes"][1:]))
    assert 1.8 < max(v["g"] for v in m["holes"] if v["limit"] is None) < 2.0 and min(v["g"] for v in m["electrons"] if v["limit"] == "coldest") > 4
    assert abs(m["g at the critical density of the authors, holes, 2 K"] - 1.94) < 0.02 and abs(m["g at the critical density of the authors, electrons, 2 K"] - 2.06) < 0.02
    r = t["repulsion"]
    assert abs(r["rank correlation of the turning temperature with the density"]) < 0.2 and r["r_s"]["B"] > 2 * r["r_s"]["Wa"]
    # how steeply the resistance rises below the turning point: B against Wa, and no simple link with the number of carriers in ReS2 and WSe2
    r = t["rise of the resistance down to a quarter of the turning temperature"]
    assert r["B"]["rise"] > 1.5 * r["Wa"]["rise"] and abs(r["B"]["g"] - r["Wa"]["g"]) < 0.07
    a = [v["rise"] for v in r["ReS2"] if abs(v["g"] - 0.84) < 0.01]
    b = [v["rise"] for v in r["WSe2"] if 0.32 < v["g"] < 0.41]
    assert len(a) == 1 and a[0] > 7 and len(b) == 2 and max(b) < 1.4


def test_scale_of_the_turning_temperature():
    """curves without a turning point warm up at a temperature T_w that gives the scale of the turning temperature of the more resistive curves of the same material"""
    import itertools
    import json
    import numpy as np
    t = json.load(open(os.path.join(HERE, "..", "results", "turning.json")))
    s = t["scale of the turning temperature"]
    w = s["best curve, risen to 1.5 times"]["T_K"]
    y = s["turning temperature at 0.3, 0.5, 0.7 g_c"]
    r = [y[n][1] / w[n] for n in w]
    assert len(r) == 6 and 0.6 < min(r) and max(r) < 1.1 and max(w.values()) > 25 * min(w.values())
    assert all(c >= 0.7 for k, v in s.items() if "risen" in k for c in v["rank correlation with the turning temperature at 0.3, 0.5, 0.7 g_c"])
    # the true pairing fits best
    a, b = np.log([w[n] for n in w]), np.log([y[n][1] for n in w])
    assert sum((np.array(p) - a).std() <= (b - a).std() + 1e-9 for p in itertools.permutations(b)) == 1
    # the electrons of MoSe2 are an exception
    e = s["best curves of MoSe2, 46 and 50 in g"]
    assert abs(e["risen to 1.5 times (K)"]["electrons"] - 11.4) < 0.5 and abs(e["risen to 1.5 times (K)"]["holes"] - w["MoSe2, holes"]) < 0.3
    assert e["electrons at half g_c turn at or above (K)"] == 19.3 and e["ratio, electrons, at least"] > 1.6
    # the turning point vanishes within a factor of 2.4 of the rule k_F l = 1 once the bands are counted
    b = t["the usual rule for the crossover and the number of bands"]
    v = [x for n in ("GaN", "WSe2", "MoS2, one layer", "MoSe2, holes", "MoSe2, electrons") for x in b[n]["over the rule k_F l = 1"]]
    assert min(v) > 0.47 and max(v) < 2.35 and b["GaN"]["over the rule k_F l = 1"] == [1.65, 1.89]
    # no usual law of the cold rise lets the turning temperature be calculated better than to a factor of 2
    c = t["turning temperature calculated from the warm rise of the best curve and the cold rise of a poorer one"]
    assert len(c) == 4 and all(v["curves"] == 29 and 2 <= v["typical factor off (rms)"] < 2.8 and v["within a factor of 1.5"] <= 13 for v in c.values())
    g = s["GaN"]["gases without Mg at the interface: g, temperatures at which R has risen to 1.25, 1.5, 2 times"]
    assert abs(g["A"][2] - 86) < 3 and abs(g["B"][2] - 88) < 3 and abs(g["C2026"][2] - 37) < 3
    v = t["warm rise of the resistance"]
    assert all(0.7 < v[n]["ratio"] < 1.95 for n in ("B", "E", "P2", "P3", "P4")) and all(v[n]["ratio"] > 2.3 for n in ("D", "P1", "X1", "X4", "X5"))
    m = v["MoSe2 holes, 1.99e12 cm^-2"]
    assert m["vibrations at most (ohm)"] < 0.07 * m["measured (ohm)"]


def test_hall_density_rises_only_near_mg():
    import json
    import run_hall_near_mg as rh
    o = json.load(open(os.path.join(HERE, "..", "results", "hall_near_mg.json")))
    a, b = o["near, Hall density cold over warm [T cold, T warm, ratio]"], o["far or no Mg"]
    assert len(a) == 10 and sum(v[2] > 1.03 for v in a.values()) == 9 and abs(a["E"][2] - 1) < 0.02
    assert all(v[2] < 0.95 for v in b.values())
    # one kind of hole gives the true density, and more mobile light holes always too little
    assert rh.hall(0.115, 1.0) == 1.0 and all(rh.hall(0.115, r) < 1 for r in (1.5, 3, 6)) and abs(rh.hall(0.115, 5) - 0.567) < 0.01
    g = o["gas on bulk AlN"]
    assert abs(g["R has risen 1.25, 1.5, 2 times at (K)"][1] - 71.4) < 2 and abs(g["g"] - 25.6) < 0.3


def test_figures_do_not_clash():
    """no text of the printed figures touches another text, a symbol, a line, a coloured area, a tick or the frame, and no symbol is cut (figstyle.clashes, written by make_figures.py)"""
    import json
    c = json.load(open(os.path.join(HERE, "..", "results", "figure_clashes.json")))
    assert len(c) == 12 and not any(c.values())


def test_turning_point_from_the_other_curves():
    """the code finds the turning point of made-up curves that follow its two assumptions exactly; the published curves; and B and C with the slope of MoSe2 holes"""
    import json
    import numpy as np
    import run_turning_predict as tp
    T, cs = np.geomspace(1.0, 200.0, 60), []
    for g0 in (0.1, 0.2, 0.4, 0.7, 1.1, 60.0):                                  # slope 1.2 ln(1 + 1.5/g), warm loss (T/60)^2
        u, y = np.log(g0), []
        for a in range(len(T)):
            if a:
                for _ in range(50):
                    u += np.log(T[a] / T[a - 1]) / 50 * 1.2 * np.log1p(1.5 * np.exp(-u))
            y.append(u - (T[a] / 60) ** 2)
        cs.append((T, np.exp(np.array(y)) if g0 < 50 else 60 * np.exp(-(T / 60) ** 2)))
    o = tp.predict(cs, 50.0)
    assert len(o) >= 4 and all(abs(np.log(v[3] / v[2])) < 0.08 for v in o)
    d = json.load(open(os.path.join(HERE, "..", "results", "turning_predict.json")))
    s = d["calculated"]["score"]["MoSe2 holes, ReS2 and GaN"]
    assert s["curves"] == 23 and s["within 25 %"] >= 19 and s["typical factor off (rms)"] < 1.3
    assert d["calculated"]["score"]["MoS2, one layer"]["typical factor off (rms)"] > 2 and d["guess, line through the other curves"]["MoSe2 holes, ReS2 and GaN"]["typical factor off (rms)"] < 1.2
    e = d["B and C with the slope of other materials"]["all forms and the whole range of g_c"]
    assert all(e[n]["MoSe2, holes"]["over measured, 30 to 140 K"][0] > 1 / 1.52 and e[n]["MoSe2, holes"]["over measured, 30 to 140 K"][1] < 1.5 for n in "BC") and e["C"]["WSe2"]["over measured, 30 to 140 K"][1] > 2.5


def test_growth_and_mg_between_the_sites():
    import json
    m = json.load(open(os.path.join(HERE, "..", "results", "missing_count.json")))["growth of the GaN channel alone, Wu et al. 2024 (1e12 cm^-2)"]
    assert abs(m["2 K"]["difference"] - 3.4) < 0.2 and 7 < m["2 K"]["high ratio, all scattering"] < 7.3
    d = json.load(open(os.path.join(HERE, "..", "results", "donor_limit.json")))
    # donors that stay constant with depth: B agrees with the Drude g, C does not; at the limit set by the hole number only D with its AlN below reaches it
    c, m = d["constant donors"], d["limit"]
    assert c["B, 0.07"]["over the Drude g"][0] < 1 < c["B, 0.07"]["over the Drude g"][1] and c["C, 0.1"]["over the Drude g"][0] > 1.25
    assert m["D, AlN below, charge 1"]["over the Drude g"][0] < 1 and min(m[k]["over the Drude g"][0] for k in ("C, charge 1", "E, charge 1", "D, AlN on top, charge 1")) > 1.1
    # the charged Mg that goes with the donors is not near the holes
    p = d["partners"]["C, 0.1, ionized Mg and donors (1e12 cm^-2) from, to (nm)"]
    assert p["0-6"][0] < 0.05 * p["0-6"][1]


def test_constant_donors_option():
    """build.stack with Nd_cap: the same donor density everywhere in the cap, and nothing else changes"""
    import numpy as np
    from holegas import build as B
    kw = dict(x_bar=0.2, t_bar=15.0, t_p=60.0, Na_p=3e19, Na_bar=3e18, t_pint=10.0, Na_pint=6e18, T=150.0)
    a, b = B.stack(**kw), B.stack(Nd_cap=2e18, **kw)
    cap = np.arange(len(a.Nd)) * a.dz > a.z_top + 0.5
    assert np.allclose(b.Nd[cap], b.Nd[cap][0]) and abs(b.Nd[cap][0] / b.Na[cap][0] - 2e18 / 6e18) < 1e-6 and np.allclose(a.Na, b.Na)


def test_dislocations_and_strongest_case():
    """run_dislocations.py: the disc formula against a resistor network; only C stays out of reach when all known causes are taken at their strongest"""
    import json
    import run_dislocations as rd
    r, real = rd.network(0.1, 17.0, seeds=2)
    assert abs(r / rd.rise(real) - 1) < 0.08
    d = json.load(open(os.path.join(HERE, "..", "results", "dislocations.json")))
    assert 16 < d["near the Mg"]["C"]["f = 3"]["radius (nm)"] < 19 and d["near the Mg"]["C"]["f = 3"]["share and rise of R at 1e9, 3e9, 1e10 per cm^2"][2][1] < 1.25
    s = d["strongest"]
    assert s["C"]["ratio"] > 1.2 and all(s[n]["ratio"] < 1 for n in s if n != "C")


def test_scaling_slope():
    """run_turning_predict.scaling: finds b of made-up curves; b of B and C lies near those of MoSe2 holes and ReS2"""
    import json
    import numpy as np
    import run_turning_predict as tp
    x = np.linspace(-3, -0.2, 20)
    assert abs(tp.fit("b ln(g_c/g)", x, -0.7 * x)[0] - 0.7) < 1e-3
    b = json.load(open(os.path.join(HERE, "..", "results", "turning_predict.json")))["scaling, b = 1/(z nu)"]
    assert abs(b["GaN, B and C only"]["b"] - 0.66) < 0.03 and abs(b["MoSe2, holes"]["b"] - 0.75) < 0.04 and b["WSe2"]["b"] < 0.5


def test_growth_adds_neutral_defects():
    """run_neutral_test.py: readings agree with each other; poorer samples scatter more without fewer holes; charges near the holes take them"""
    import json
    import run_neutral_test as nt
    d, p = json.load(open(nt.OUT)), nt.pairs()
    assert all(abs(a / b - 1) < 0.05 for a, b in p["check of 1/(e mu R) against Fig. 4(a)"].values())
    for k, v in p.items():
        if k.startswith(("Wu", "Chaudhuri")):
            assert v == d["pairs"][k] and v["poorer over better"] > 1 and v["scattering, poorer over better"] > 1.4
    v = p["Wu, 100 K"]
    assert v["extra centres in the poorer one (1e12 cm^-2)"] > 4 * v["holes, better and poorer sample (1e12 cm^-2)"][0]
    s = d["strength"]
    need = v["extra centres in the poorer one (1e12 cm^-2)"] / max(s["thin, charge 1"]["centres at the limit per defect"])
    assert need > 1.5 * v["holes, better and poorer sample (1e12 cm^-2)"][0] and max(s["C, charge 1"]["centres at the limit per defect"]) < 1.4
    assert all(r["holes lost per charge, spread over %g nm" % h] > 0.85 for r in d["taken"].values() for h in (1, 5))


def test_hole_counts_do_not_decide():
    """run_neutral_test.py, counts: for the GaN/AlN samples the numbers of holes at 300 and 100 K allow both answers; charges scattering 5 times more would contradict B and not explain E"""
    import json
    import run_neutral_test as nt
    d, c = json.load(open(nt.OUT))["counts"], nt.counts()
    assert c == d
    cold = d["A over B and C, 100 K, Fig. 3"]
    assert min(cold) < 0.9 and max(cold) > 1.1 and min(d["A over B and C, 300 K, Table I"]) > 1
    assert abs(d["expected A over the others if only the known donors (4.8e12 cm^-2) take one hole each"][0] - (1 - 4.8 / 48.6)) < 2e-3
    g = d["g of the charges alone if they scattered 5 times more, and the Drude g"]
    assert max(g["B"]["g"]) < min(g["B"]["Drude"]) and min(g["E"]["g"]) > 2 * max(g["E"]["Drude"])


def test_al_mixing():
    """run_al_mixing.py: number of scatterers against the textbook alloy rate, and hardly any holes lost"""
    import json
    import numpy as np
    import run_al_mixing as am
    q, hb, m0 = 1.602176634e-19, 1.054571817e-34, 9.1093837015e-31
    m, I = 1.87 * m0, 0.02
    rate = m * (0.7 * q) ** 2 * am.OMEGA * 1e-27 * I * 1e9 / hb ** 3                    # 1/tau = m U^2 Omega int x(1-x) w^2 dz / hbar^3
    assert abs(am.centres(I, 1.87, 0.7) * 1e16 * 4 * hb / m / rate - 1) < 0.01
    d = json.load(open(os.path.join(HERE, "..", "results", "al_mixing.json")))
    for n in ("C", "D, AlN below", "D, AlN on top", "E", "X4", "X5", "S"):
        assert 0.97 < d[n]["tail 1 nm"]["holes over abrupt"] < 1.05 and d[n]["tail 1 nm"]["converged"]
    assert d["C"]["tail 1 nm"]["share of the gap"][1] < 0.5 < 1 < d["E"]["tail 1 nm"]["share of the gap"][1]
    s = json.load(open(os.path.join(HERE, "..", "results", "dislocations.json")))["strongest"]["C"]
    assert 0.9 < s["ratio, with Al spread over 1 nm"] < 1


def test_warm_share_and_uneven_barrier():
    """run_warm_share.py: a seventh to two fifths of the resistance of X4 and X5 at 90 K is heat (0.75 to 1.25 times the part of clean gases; half or more if one stretched the vibrations instead); X4 misses more than point defects would give; an uneven barrier needs far more Al variation than measured"""
    import json
    import run_warm_share as ws
    f = {n: ws.fits(n) for n in ("X4", "X5")}
    assert all(0.45 < v["thermal share at 90 K"] < 0.75 for n in f for v in f[n].values()) and max(v["worst misfit (%)"] for v in f["X4"].values()) < 1.3
    d = json.load(open(os.path.join(HERE, "..", "results", "warm_share.json")))
    a, b = (d["left"][n]["missing small centres (1e12 cm^-2)"] for n in ("X4", "X5"))
    assert a[0] / b[1] > 1.6 and all(0.13 < v < 0.41 for n in ("X4", "X5") for v in d["left"][n]["thermal share of R"])
    al = json.load(open(os.path.join(HERE, "..", "results", "al_mixing.json")))
    k = "centres added (1e12 cm^-2), U = 0.6 eV hidden, 0.6, 0.8"
    assert 2.9 < al["X4"]["tail 1 nm"][k][2] / al["X5"]["tail 1 nm"][k][2] < 4.1 and al["GaN on AlN"]["tail 0.2 nm"][k][0] > 1.0
    u = json.load(open(os.path.join(HERE, "..", "results", "uneven_barrier.json")))
    assert min(v["holes keep apart"]["rms dx that fills the gap"][0] for n in ("C", "D, AlN below", "E") for v in u[n].values() if isinstance(v, dict)) > 0.045


def test_measured_al_profile():
    """run_measured_al.py: barrier at its nominal Al, sharp on the side of the channel, spread on the side of the holes for every blur; in the middle of its strength it gives 50 to 80 % of what X4 and X5 miss"""
    import json
    import numpy as np
    import run_measured_al as ma
    f = ma.fit_all()
    assert abs(f["Al fraction of the barrier"] - 0.15) < 0.01
    for k, v in f.items():
        if k.startswith("blur"):
            assert 2.0 < v["tail towards the holes, 10 to 90 % (nm)"] < 2.8 and v["tail towards the channel below, 10 to 90 % (nm)"] < 0.7
    # a made-up sharp profile must not give a tail
    p, xb = [0.6, 4.1, 0.3, 0.6, 20.5, 0.7, 0.05, 0.05], 0.15
    z = np.arange(0, 33, 0.1)
    y = np.interp(z, ma.U, ma.blur(ma.shape(p, xb), 0.45))
    e = np.interp(23.0, z, y)
    assert e < 0.03 < 0.2 < np.interp(23.0, *ma.read())
    d = json.load(open(ma.OUT))["scatter"]
    for n in ("X4", "X5"):
        v = d[n + ", blur 0.45 nm"]
        lo, hi = v["missing (1e12 cm^-2)"]
        assert 0.5 * hi < v["centres (1e12 cm^-2), U = 0.6 eV hidden, 0.6, 0.7, 0.8"][2] < 0.85 * lo and abs(v["holes over measured"] - 1) < 0.04


def test_exchange_stops_the_holes():
    """run_exchange.py: a small sheet runs and agrees with itself; stored curves follow B and C within a factor of two, exchange is needed, and the best gases keep conducting"""
    import json
    import numpy as np
    import run_exchange as rx
    r = np.array(rx.sheet(("C", 130.0, 3, 0.5, (100.0, 40.0), 12)))
    assert r[0, 2] < 0.2 and r[1, 1] < r[0, 1] and r[1, 4] > r[0, 4]
    d = json.load(open(rx.OUT))
    k = "g, damping 0.3 and 1 k_B T"
    z = json.load(open(os.path.join(HERE, "..", "data", "zhang2026_fig3b_RT_digitized.json")))
    for n, key in (("B", "B, W = 50 meV"), ("C", "C, W = 130 meV")):
        m = {t: 25812.807 / v for t, v in z[n]}
        q = np.array([np.array(g) / np.interp(t, sorted(m), [m[a] for a in sorted(m)]) for t, g in zip(d["map"][key]["T_K"], d["map"][key][k])])
        assert 0.49 < q.min() and q.max() < 2.05
    assert min(d["weak"]["C, W = 150 meV, A = 0"][k][-1]) > max(d["weak"]["C, W = 150 meV, A = 0"][k][0])
    e = d["map"]["E, W = 145 meV"]
    assert e[k][-1][0] > e[k][1][0] and e["unpaired"][-1] < 0.05


def test_al_sims_limit():
    """run_measured_al.sims: longest Al tail that SIMS allows in B, C and D"""
    import run_measured_al as ma
    s = ma.sims()
    assert all(1.9 < s[n]["longest tail towards the holes: length, 10 to 90 % (nm)"][1] < 2.5 for n in "BCD")


def test_measured_al_in_x2_and_x3():
    """run_measured_al.sisters: X2 is covered by the measured Al and the neutral Mg of its cap, X3 only with Al at its strongest; the density used is far below the Hall density"""
    import json
    import numpy as np
    m = json.load(open(os.path.join(HERE, "..", "results", "measured_al.json")))["sisters"]
    for n in ("X2", "X3"):
        p, hall = m[n]["holes, calculated and Hall (1e12 cm^-2)"]
        assert hall > 2 * p
        # the needed scattering is pi p / (2 g) with g between the measured one and the one without quantum effects
        lo, hi = m[n]["all scattering that is needed"]
        g = 25.8128 / {"X2": 13.9, "X3": 11.9}[n]
        assert hi < np.pi * p / 2 / g and lo < hi
    a, b = m["X2"]["together"], m["X2"]["all scattering that is needed"]
    assert a[0] < b[0] and a[2] > b[1]
    a, b = m["X3"]["together"], m["X3"]["all scattering that is needed"]
    assert b[0] < a[2] < b[1] and 0.65 < a[1] / b[1] < a[1] / b[0] < 0.85


def test_exchange_in_an_endless_plane_and_its_calculated_strength():
    """run_screened_exchange.py: repulsion of an endless plane whatever the sheet; response of the states against a small change of the potential; stored results do not depend on the size"""
    import json
    import numpy as np
    import run_exchange as X
    import run_quantum_uneven as Q
    import run_screened_exchange as s
    from scipy.linalg import eigh
    K = Q.kernel("B")
    a = 0.53 / K["kF"]
    v1, v2 = s.plane_v(K, 8, a), s.plane_v(K, 16, a)
    assert np.abs(v1[:4, :4] - v2[:4, :4]).max() < 0.05
    assert abs(v2[7, 0] * 7 * a / Q.E2 - 1) < 0.03                                                                       # e^2/(eps r) far away
    # response: density change of a 5 x 5 sheet at fixed chemical potential
    H = np.random.default_rng(1).normal(size=(25, 25))
    H, kT, mu, d = (H + H.T) * 10, 5.0, -20.0, 1e-3 * np.random.default_rng(2).normal(size=25)

    def dens(H):
        E, U = eigh(H)
        return 2 * (U ** 2) @ (1 / (1 + np.exp((E - mu) / kT)))
    e = eigh(H)
    assert np.allclose((dens(H - np.diag(d)) - dens(H + np.diag(d))) / 2, s.response([e, e], mu, kT) @ d, rtol=1e-4, atol=1e-9)
    o = json.load(open(os.path.join(HERE, "..", "results", "screened_exchange.json")))
    for n in ("C:130", "B:50"):
        p, q = (np.array(o["%s:fixed:0.3:%d:6" % (n, L)]["g, damping 0.3 and 1 k_B T"]) for L in (18, 24))
        assert np.all(np.abs(np.log(p / q)) < 0.3)
    # stuck state with the calculated strength at 20 K: right order of the four gases, within a factor of three; the moving state is far off for C and B; one fitted strength stops D as well
    k = "g, damping 0.3 and 1 k_B T"
    at20 = lambda key: np.array(o[key][k][o[key]["T_K"].index(20.0)])  # noqa: E731
    meas = {"C:130": 0.0318, "B:50": 0.141, "D, AlN below:160": 0.868, "E:185": 1.68}
    stuck = [at20(n + ":stopped:0.5:18:6").mean() for n in meas]
    assert np.all(np.diff(stuck) > 0) and max(abs(np.log(a / b)) for a, b in zip(stuck, meas.values())) < np.log(3)
    assert at20("C:130:screened:0:24:4").min() > 20 * 0.0318 and at20("B:50:screened:0:24:4").min() > 5 * 0.141
    assert at20("D, AlN below:160:fixed:0.3:18:6:all").max() < 0.868 / 5
    assert min(o["energies, C"]["stopped minus conducting (meV per hole)"]) > 0                                          # the estimate favors the moving state


def test_exact_sheets_against_full_diagonalization():
    """run_exact_sheets.py: conductance and spin of four holes on 3 x 3 sites from the Lanczos method against all states; one_body against the same without repulsion"""
    import numpy as np
    import run_exact_sheets as x
    import run_quantum_uneven as Q
    S, h, v = x.setup("C", 93, 40, 3)
    L, T, kT = 3, 150.0, Q.KB * 150.0
    for w in (0 * v, v):
        i, j, H, e = x.pairs(h, w)
        n = len(i)
        U = w[np.ix_(i, i)] + w[np.ix_(i, j)] + w[np.ix_(j, i)] + w[np.ix_(j, j)] + e[:, None] + e[None, :]
        E, X = np.linalg.eigh(np.kron(H.toarray(), np.eye(n)) + np.kron(np.eye(n), H.toarray()) + np.diag(U.ravel()))
        b, g = np.exp(-(E - E[0]) / kT), 0.0
        for k in x.current(h, L):
            K = x.pair_op(k, 9).toarray()
            M = X.T @ (np.kron(K, np.eye(n)) + np.kron(np.eye(n), K)) @ X
            g += np.sum(b[:, None] * M ** 2 * kT / (kT ** 2 + (E[:, None] - E[None, :]) ** 2)) / 2
        g *= 2 * np.pi / b.sum() / kT / 9
        s = x.spin2([X[:, a].reshape(n, n) for a in range(12)], (i, j), 9)
        if w.any():
            assert np.allclose(s, np.round(s), atol=1e-6) and abs(x.exact(h, w, (T,), L, seeds=20, m=40)[0][0] / g - 1) < 0.05
        else:
            assert abs(x.one_body(h, h, T, L, m=9)[0] / g - 1) < 1e-9


def test_hall_density_of_a_clean_sheet_with_exchange_code():
    """run_exchange_hall.py: a clean sheet gives the true density"""
    import numpy as np
    import run_exchange_hall as x
    import run_quantum_uneven as Q
    r = x.job(("C", 0, 0, "clean", 12, (60.0,), 2))
    K = Q.kernel("C")
    assert np.abs(x.ratio(r, K["p"] * (12 * 0.53 / K["kF"]) ** 2, 2) - 1).max() < 0.02


def test_heat_part():
    """run_heat_part.py: gases without Mg are near the published strength, ordered by their resistance; Mg-capped ones 4 to 6 times; P3 disagrees with itself"""
    import json
    o = json.load(open(os.path.join(HERE, "..", "results", "heat_part.json")))
    c = [(v["cold"][1], v["measured over published rise"]) for k, v in o["control"].items() if k[0] != "X"]
    assert [b for _, b in sorted(c)] == sorted(b for _, b in c) and 0.8 < min(b for _, b in c) and max(b for _, b in c) < 2.3
    s = o["alpha at the largest calculated value"]["strength of the vibrations"]
    assert all(4.0 < v < 6.5 for v in s.values()) and all(o["edge"][n]["strength free"]["strength"] > 5 for n in ("X1", "Wa"))
    q = o["P1 to P4, g from p mu over g from R"]
    assert abs(q["P3"]["24 K"] - 1) > 0.05 and all(abs(v - 1) < 0.003 for n in ("P1", "P2", "P4") for v in q[n].values())


def test_heat_law():
    """run_heat_law.py: one c for gases with and without Mg beats the other laws, holds for gases that were not used, and the cold adds resistance only at small g"""
    import json
    import numpy as np
    import run_heat_law as hl
    o = json.load(open(os.path.join(HERE, "..", "results", "heat_law.json")))
    G = hl.gases()
    law = hl.fit(G, hl.FIT, "c T^2 R0", 90, 205)
    assert abs(law["fitted"][0] - 0.198) < 0.005 and law["rms (%)"] < 2.6
    assert all(hl.fit(G, hl.FIT, m, 90, 205)["rms (%)"] > 2 * law["rms (%)"] for m in ("vibrations alone", "one stronger strength of the vibrations", "c T^2 R0 without vibrations"))
    # a made-up set of gases that follows the law gives its c back
    H = {n: (np.stack([a[:, 0], 5e3 * (1 + 3e-5 * a[:, 0] ** 2) + hl.ph(p, a[:, 0])], 1), p) for n, (a, p) in G.items() if n in ("P1", "X4", "G1")}
    assert abs(hl.fit(H, list(H), "c T^2 R0", 90, 205)["fitted"][0] - 0.3) < 1e-3
    new = o["fits"]["new gases, R0 from the coldest point"]
    assert max(abs(v - 1) for v in new["E, 100 to 200 K"]["law over measured, c = 2.0e-05"]) < 0.025 and max(abs(v - 1) for n in ("Shao A", "Shao B", "Pardon") for v in new[n]["law over measured, c = 2.0e-05"]) < 0.09
    c = {n: v["measured over law, coldest"] for n, v in o["cold"].items()}
    assert all(max(c[n]) < 1.04 for n in ("G1", "G2", "G3", "P1")) and all(min(c[n]) > 1.13 for n in ("P4", "E", "P2", "D")) and min(c["D"]) > max(c["P2"]) > max(c["E"])
    e = o["edge"]
    assert abs(e["X1"]["law, c = 2.0e-5"]["lowest resistance at (K)"] - 126) < 10 and 85 <= e["Wa"]["law, c = 2.0e-5"]["lowest resistance at (K)"] <= 100


def test_heat_origin():
    """run_heat_origin.py: over 13 gases the added resistance grows as the disorder; the known theory and the frozen lattice give the right form but too little; warm holes do not scatter more at neutral Mg"""
    import json
    import numpy as np
    import run_heat_origin as ho
    o = json.load(open(ho.OUT))
    g = ho.gases()["powers"]["without X2, X3 (density unclear) and Ch (vibrations dominate)"]
    assert g["gases"] == 13 and abs(g["R0^m"]["powers"][0] - 1) < 0.12 and g["scatter if proportional to R0"] < 0.27
    t = {n: v for n, v in o["theory"].items() if isinstance(v, dict) and "at most, share of measured" in v}
    p = {n: v["p (cm^-2)"] for n, v in o["gases"]["each"].items()}
    assert max(v["at most, share of measured"] for v in t.values()) < 0.8 and all(t[n]["at most, share of measured"] < 0.11 for n in t if p[n] > 3e13)
    f = [v for k, v in o["frozen"].items()]
    x = np.array([v["extra over R0"] for v in f if v["heat law, 2.0 to 2.4e-5 T^2"][0] < 0.3])
    assert len(x) == 3 and 0.03 < x.min() and x.max() < 0.13 and np.ptp(x.mean(1)) < 0.04
    assert all(abs(v - 1) < 0.06 for q in o["smear"].values() for v in q["R at 100, 150, 200 K over 20 K"])


def test_al_signal_of_e():
    """data/al_sims_ng2023.json: longest tail of the Al towards the holes in E that the blurred SIMS signal allows"""
    import json
    import numpy as np
    d = json.load(open(os.path.join(HERE, "..", "data", "al_sims_ng2023.json")))
    lv, s = np.array(d["levels, decades below the highest signal"]), np.array(d["cap side, s"]) * 12 / 43
    k = (lv >= 0.6) & (lv <= 2.5)
    lam = abs(np.polyfit(lv[k] * np.log(10), s[k], 1)[0])
    assert 3.0 < lam * np.log(9) < 3.6 and np.all(np.diff(s) < 0)


def test_uneven_disorder_and_six_holes():
    """run_uneven_disorder.py: uneven scattering does not raise the Hall density of C; run_six_holes.py: agrees with run_exact_sheets.py for four holes, and the stored conductance does not fall on cooling"""
    import json
    import numpy as np
    import run_exact_sheets as ex
    import run_six_holes as sh
    R = os.path.join(HERE, "..", "results")
    u = json.load(open(os.path.join(R, "uneven_disorder.json")))
    assert all(v["g_D, (kl)_c, spread of the scattering"][2] < 0.35 for v in u.values()) and all(v["Hall density at 20 K over 100 K"] < 1.55 < v["measured"] for k, v in u.items() if k[0] == "C")
    S, h, v = ex.setup("C", 93.0, 40, 4, 4)
    a, b = sh.exact(h, v, (100.0,), 4, 2, seeds=2, m=40)[0], ex.exact(h, v, (100.0,), 4, seeds=2, m=40)[0][0]
    assert abs(a / b - 1) < 0.01
    s = json.load(open(os.path.join(R, "six_holes.json")))
    assert all(q["g"][0] > 0.6 * q["g"][-1] for q in s.values()) and any("6 holes" in k for k in s)


def test_heat_and_disorder_without_density():
    """run_heat_origin.py rates: with the density taken out, dirtier gases still gain more scattering on warming; three samples of one laboratory show it directly; clean gases gain more than the law; the extra resistance in the cold does not need one c"""
    import json
    import numpy as np
    import run_heat_origin as ho
    r = ho.rates()
    s = r["slope, without the cleanest and X2, X3"]
    assert 0.6 < s["slope"] < 1.05 and s["slope"] - 2 * s["error"] > 0.4 and r["slope, only gases with a Mg-doped cap"]["slope"] > 2.5 * r["slope, only gases with a Mg-doped cap"]["error"]
    for v in r["one lab"].values():
        assert v["300 K"] > 1.4 * v["300 K, if heat added the same scattering"] and v["77 K"] > 2.3
    # by hand: resistance ratio of samples A and B at 300 K from the table
    assert abs(r["one lab"]["resistance of A over B"]["300 K"] - (14.8 * 4.86) / (5.11 * 5.48)) < 0.01
    assert min(r["clean gases, mobility at 300 K by the law over measured"].values()) > 2
    c = {n: v["measured over law, coldest"] for n, v in r["cold, with the c of each gas alone"].items()}
    assert max(c[n] for n in ("G1", "G2", "G3", "P1", "P3")) < 1.05 < 1.1 < min(c[n] for n in ("P4", "P2", "E, warm part of Ng et al."))
    assert np.all(np.array(list(r["cold mobility, mobility of the scattering that heat adds at 100 K (cm^2/Vs)"].values())) > 0)


def test_clean_heat():
    """run_clean_heat.py: heat adds the same scattering to three clean gases and about as much to Mg-capped ones; without it six gases lose conductance on cooling along one logarithm; GaN/AlN gases on a straight line"""
    import json
    import numpy as np
    import run_clean_heat as ch
    d = json.load(open(ch.OUT))
    # by hand from the readings of Yu et al.: e p (R(290 K) - R(10 K))
    y = json.load(open(os.path.join(HERE, "..", "data", "gan_heat_curves.json")))["Yu 2024"]
    v = [1.602177e-19 * y[n]["p"][0] * 1e13 * (y[n]["R_ohm"][-1] - y[n]["R_ohm"][0]) for n in ch.NAMES]
    assert max(v) / min(v) < 1.05 and abs(np.mean(v) / ch.rate(290.0) - 1) < 1e-6
    assert abs(1 / (1.602177e-19 * y["26 nm"]["p"][0] * 1e13 * y["26 nm"]["R_ohm"][0]) - 273) < 5          # mobility printed in the text
    assert d["yu"]["spread between the three gases, 50 to 290 K (%)"][1] < 10
    s, e = d["amount"]["power of a against the scattering without heat, all gases of low density"]
    assert s + 3 * e < 0.6 and 0.9 < d["amount"]["Mg-capped gases"]["mean, scatter, smallest, largest"][0] < 1.3
    C = ch.curves()
    o = ch.fit(C, ch.SIX, 16, 130)
    assert abs(o["a"][0] - 0.96) < 0.01 and abs(o["k"][0] - 0.77) < 0.01 and max(o["rms (%)"].values()) < 2.75
    assert max(ch.fit(C, ch.SIX, 16, 130, k=0.0)["rms (%)"].values()) > 9
    # a made-up gas gives its numbers back
    T = np.arange(16, 131, 6.0)
    M = {"Z": (np.stack([T, ch.H / (2.0 + 0.6 / np.pi * np.log(T / 100)) + ch.resistance(7e12, T, 1.3)], 1), 7e12)}
    q = ch.fit(M, ("Z",), 16, 130)
    assert abs(q["a"][0] - 1.3) < 0.01 and abs(q["k"][0] - 0.6) < 0.01
    x = d["cold"]["resistance without heat"]
    assert all(x[n]["coldest over warm, heat x 0.85, 1, 1.15"][0] > 1.03 for n in ch.SIX if n != "P3")       # P3 was cooled to 4.4 K and improves again below 16 K
    p1 = d["cold"]["other shapes of the heat part"]["T^2"]["P1"]
    assert p1["k"][0] < 0 and p1["rms (%)"]["P1"] < 0.3                      # the limit named in the Letter: P1 alone does not prove the loss


def test_dense_gases_heat():
    """run_clean_heat.py dense and hiding: added resistance against the cold one in seven GaN/AlN gases; charged defects would scatter less when warm"""
    import run_clean_heat as ch
    o = ch.dense()
    for T, a, b in (("100 K", 0.17, 0.03), ("200 K", 0.54, 0.06), ("300 K", 0.97, 0.07)):
        s = o[T]["added per ohm of cold resistance"]
        assert abs(s[0] - a) < 0.01 and s[1] < b and o[T]["scatter if the same in all (ohm)"] > 3 * o[T]["misfit (ohm)"]
    assert min(v[1] for v in o["one gas left out, added per ohm at 100, 200, 300 K"].values()) > 0.5
    h = ch.hiding()
    assert all(v[-1] < 0.8 for k, v in h.items() if k[:6] == "charge") and 1.3 < h["short-range defects, hidden, scattering at 100, 200, 300 K over cold"][-1] < 1.5


def test_turning_points_from_g_and_density():
    """run_clean_heat.py turning: one heat part and one loss for all gases give the turning points of six gases within 25 %; the misses named in the Letter stay misses"""
    import numpy as np
    import run_clean_heat as ch
    o = ch.turning()
    q = o["calculated over measured"]
    assert all(0.74 < q[n] < 1.26 for n in ("C", "X1", "D", "E", "P2", "P4")) and q["Wa"] > 1.6 and q["B"] < 0.7
    assert o["P1"]["calculated, a = 1, k = 0.82"][1] > 16                      # P1 should have turned, but improves down to 16 K
    assert all(abs(v["calculated, a = 1, k = 0.82"][0] - v["calculated, a = 0.96, k = 0.77"][0]) <= 3 for v in o.values() if isinstance(v, dict) and "p (cm^-2)" in v)
    w = [v for n, v in o["measured turning point times g (K)"].items() if n in q]
    assert min(w) > 49 and max(w) < 81 and all(abs(v / 65 - 1) < 0.25 for v in w)
    # near the minimum (h/e^2) k / (pi g^2) = T dR_heat/dT, g without heat
    T, p, g1 = 60.0, 1e13, None
    s = (ch.resistance(p, T + 5) - ch.resistance(p, T - 5)) / 10
    g1 = np.sqrt(ch.H * 0.82 / np.pi / (T * s))
    g = ch.H / (ch.H / g1 + ch.resistance(p, T))
    assert abs(ch.turning_point(g, p)[0] / T - 1) < 0.12


def test_heat_part_against_bulk():
    """run_clean_heat.py bulk: the heat part is as strong as in bulk GaN within a factor of two; the constants of the layer formula are too weak there too"""
    import run_clean_heat as ch
    o = ch.bulk()
    v = [d["clean heat part over it"] for k, q in o.items() if isinstance(q, dict) for d in q.values() if isinstance(d, dict)]
    assert len(v) == 7 and 0.8 < min(v) and max(v) < 1.9
    assert all(b > 2 * m for b, m in zip(o["constants of phonons.py, bulk mobility at 100, 200, 300 K (cm^2/Vs)"][1:], (86, 31)))


def test_ten_gases_one_by_one():
    """run_clean_heat.py cold: heat and loss free for each of ten gases; the scatter explains the misses of the common rule"""
    import run_clean_heat as ch
    C = ch.curves()
    assert C["Wa"][0][-1, 0] > 200 and abs(C["Wa"][0][-1, 1] / 46.6e3 - 1) < 0.01        # by hand: 1/(e 1.174e13 11.42)
    o = json_of("clean_heat")["cold"]["ten gases one by one, a and k free"]
    b = ch.fit(C, ("B",), 40, 150)
    assert abs(b["k"][0] - o["B"]["k"][0]) < 0.01 and abs(b["a"][0] - 0.6) < 0.02 and b["rms (%)"]["B"] < 0.5
    g = [v for v in o.values() if isinstance(v, dict)]
    assert len(g) == 10 and all(v["k"][0] - 2 * v["k"][1] > 0 for v in g) and max(v["rms (%)"] for v in g) < 2.5
    assert abs(o["a, mean and scatter"][0] - 1.0) < 0.05 and abs(o["k, mean and scatter"][0] - 0.86) < 0.03
    t = json_of("clean_heat")["turning"]["mean and scatter factor"][1]
    assert abs(t / o["scatter factor of k/a, and of the turning point that follows (power 0.6)"][1] - 1) < 0.1


def test_bulk_mobility_readings():
    """data/gan_bulk_mobility.json against the values printed by Horita et al. (2017), and the heat part against bulk"""
    import json
    import numpy as np
    d = json.load(open(os.path.join(HERE, "..", "data", "gan_bulk_mobility.json")))
    a = np.array(d["samples"]["Mg 6.5e16 cm^-3"])
    assert all(abs(np.interp(T, *a.T) - m) < 0.3 for T, m in ((200, 86), (300, 31), (400, 14))) and "retracted" in d["ref"]
    q = json_of("clean_heat")["bulk"]["measured bulk mobility, full curve"]
    x = q["clean heat part over 1/mobility of bulk GaN"]
    assert all(1.75 < v < 2.1 for v in x[:6]) and x[-1] < 1.4 and abs(np.subtract(*q["power of T, 130 to 230 K, heat part and bulk"])) < 0.15


def json_of(n):
    import json
    return json.load(open(os.path.join(HERE, "..", "results", n + ".json")))


def test_errors_alone():
    """run_clean_heat.py errors: a few artificial sets reproduce the stored scatter roughly; the data have more scatter in k, and in a only because of Wa"""
    import run_clean_heat as ch
    o = json_of("clean_heat")["errors"]
    q = ch.errors(sets=12, seed=5)
    assert abs(q["k, from errors"][0] - o["k, from errors"][0]) < 0.06 and abs(q["ten gases, from errors"][0] - o["ten gases, from errors"][0]) < 0.09
    s = o["sets with a scatter as large as the data: a of nine, a of ten, k of ten"]
    assert s[0] > 0.2 and s[1] < 0.02 and s[2] < 0.02
    assert not o["a, 1 to 99 % of single gases"][0] < 2.12 < o["a, 1 to 99 % of single gases"][1]


def test_balance_in_mose2():
    """run_clean_heat.py mose2: ten hole curves, nothing fitted; the failures are kept"""
    import numpy as np
    import run_clean_heat as ch
    o = ch.mose2()
    n, lo, hi, m = o["holes: curves that turn, smallest, largest, mean ratio"]
    assert n == 10 and lo > 1.15 and hi < 1.35
    up = [v for v in o["holes"].values() if isinstance(v["measured (K)"], str)]
    assert len(up) == 4 and all(5 < v["calculated (K)"] < 8 for v in up)
    e = [v for v in o["electrons"].values() if str(v["measured (K)"]).startswith("above")]
    assert len(e) == 5 and all(float(v["measured (K)"].split()[1]) > v["calculated (K)"] for v in e)
    # by hand for one curve: at the calculated turning point the slopes of heat part and loss cancel
    d = json_like("mose2_kim2026.json")
    b = np.array(d["best curves"]["holes"]["6.22"])
    T = o["holes"]["1.49"]["calculated (K)"]
    r = np.interp([T * 0.9, T, T * 1.1], b[:, 0], 1e3 * b[:, 1]) * 6.22 / 1.49
    s = (r[2] - r[0]) / np.log(1.1 / 0.9)
    g = ch.H / (ch.H / o["holes"]["1.49"]["largest g"] - (r[1] - 1e3 * b[0, 1] * 6.22 / 1.49))
    assert abs(ch.H * 0.82 / np.pi / g ** 2 / s - 1) < 0.35


def json_like(n):
    import json
    return json.load(open(os.path.join(HERE, "..", "data", n)))


def test_heat_part_in_mos2():
    """run_clean_heat.py mos2: densities against the values printed by Baugher et al. (2013), the heat part at four densities, and by hand at 300 K"""
    import numpy as np
    import run_clean_heat as ch
    o = ch.mos2()
    b, m = o["B2, two layers"], o["M1, one layer"]
    assert abs(b["capacitance from the slope (nF/cm^2)"] - 13) < 1
    assert all(abs(b["density (1e13 cm^-2)"][v] - n) < 0.03 for v, n in (("0", 0.7), ("25", 0.9), ("50", 1.1), ("75", 1.3)))
    assert b["heat part"]["scatter (%)"][1] < 6 and b["heat part"]["scatter (%)"][2] < 2 and max(m["heat part"]["scatter (%)"][1:]) < 7
    d = np.array(json_like("mos2_baugher2013.json")["two layers"]["75"])
    assert abs(1.602e-19 * 1.29e13 * (np.interp(299, d[:, 0], d[:, 1]) - 1302) * 1e3 - b["heat part"]["75"]["added"][2]) < 0.05
    assert 0.4 < b["turning"]["-50"]["ratio"] < 0.6 and 2.4 < m["turning"]["-50"]["ratio"] < 3      # the balance itself is poor here
    h = ch.mose2()["heat part of the curves above the crossover"]
    assert h["2.32"]["added"][0] > 4 * h["6.22"]["added"][0]                                      # and in MoSe2 the heat part is not the same


def test_mooij_rule():
    """run_clean_heat.py mooij: a hidden loss against a weaker heat part, two numbers per gas each"""
    import numpy as np
    import run_clean_heat as ch
    o = ch.mooij()
    weak, loss = o["rms over the ten gases (%), weakened heat and loss"]
    assert 9 < weak < 10 and 2.5 < loss < 3.2 and len(o["loss fits better in"]) >= 8
    q = o["heat needed by seven gases without a loss, with k = 0.77, with k = 0.82"]
    assert q["mean"][0] < 0.55 and 0.9 < q["mean"][2] < 1.05 and q["scatter"][2] < 0.6 * q["scatter"][0]
    # by hand for D, without any fit routine: straight line of R against the clean heat part between 40 and 150 K
    a, p = ch.curves()["D"]
    m = (a[:, 0] >= 40) & (a[:, 0] <= 150)
    assert abs(np.polyfit(ch.resistance(p, a[m, 0]), a[m, 1], 1)[0] - q["D"][0]) < 0.06
    six = np.array([[o[n]["weakened heat, no loss: a, rms (%)"][1], o[n]["full heat, loss: k, rms (%)"][1]] for n in ch.SIX])
    assert np.allclose(np.sqrt((six ** 2).mean(0)), (3.3, 1.2), atol=0.1)


def test_mooij_plot_and_limit():
    """run_clean_heat.py mooij: temperature coefficient at 100 K of 18 gases, and a lower limit of the free path as a third reason"""
    import numpy as np
    import run_clean_heat as ch
    c = ch.coefficient()
    lo, hi = c["most resistive gas with a positive, least resistive with a negative one (kohm)"]
    assert c["number"] == 18 and c["rank correlation"] < -0.7 and 40 < lo < hi < 43
    z = c["zero from the balance at 0.5, 1, 2e13 cm^-2 (kohm)"]
    assert z[0] > lo > z[1] > z[2]
    for w in ((69, 145), (60, 130), (79, 121)):                              # the signs do not depend on the range; Wa is about zero
        d = ch.coefficient(lo=w[0], hi=w[1])["resistance (kohm), coefficient (% per K)"]
        assert all(v[1] > 0 for v in d.values() if v[0] < 30) and all(v[1] < 0 for n, v in d.items() if v[0] > 30 and n != "Wa") and abs(d["Wa"][1]) < 0.1
    a = ch.curves()["C"][0]                                                  # by hand: C, readings at 80, 100 and 120 K
    r = np.interp([80, 100, 120], a[:, 0], a[:, 1])
    assert abs(100 * (r[2] - r[0]) / 40 / r[1] - d["C"][1]) < 0.03
    C = ch.curves()
    u = np.array([ch.limit(C, n, *w) for n, w in ch.WINDOW.items()])
    assert 13 < np.sqrt((u ** 2).mean()) < 15


def test_numbers_of_the_letter():
    """numbers printed in the Letter against the stored results"""
    import run_clean_heat as ch
    R = json_of
    c = R("clean_heat")
    q = [v[0] for v in c["theory"]["interference alone"]["change of g on cooling (%), calculated and measured"].values()]
    assert round(-max(q)) == 11 and round(-min(q)) == 41
    s = R("steps")
    h = [s["E"]["height_nm closing the gap"][k][w][0] for k in ("as calculated", "with second order", "fixed charge -20 %") for w in ("2 nm", "2.5 nm", "3 nm")]
    assert 0.35 < min(h) < 0.45 and min(s["C"]["height_nm closing the gap"]["with second order"][w][0] for w in ("2 nm", "2.5 nm", "3 nm")) > 0.9
    b = R("budget_xc")
    g = ("B", "C", "D, AlN below", "D, AlN on top", "E", "P1", "P2", "P3", "P4")
    x = [b[n]["g_charged_average_repulsion_only"][i] / b[n]["g_charged_thick"][j][i] for n in g for j in (0, 1) for i in (0, 1)]
    assert 1.3 < min(x) < 1.45 and 2.95 < max(x) < 3.05
    assert round(min(b[n]["g_all"][0] for n in g), 1) == 1.6 and round(max(b[n]["g_all"][1] for n in g), 1) == 8.1
    far = [v for n in ("C", "D, AlN below", "D, AlN on top", "E") for v in b[n]["all_over_Drude"]]
    assert round(min(far), 1) in (1.3, 1.4) and round(max(far), 1) == 5.7
    p = R("hall_patches")
    assert all(abs(p["patches"][n]["gases"][n]["Hall_over_100K"][0] / m - 1) < 0.031 for n, m in (("B", 1.40), ("C", 1.77)))
    m = p["split"]["B"]
    assert abs(m["Hall_mobility_cm2Vs"][m["T_K"].index(100)] - 53) < 1 and all(1.5 < p["split"][n]["Hall_density_20K_over_barrier_Mg"] < 1.6 for n in "CD")
    o = ch.amount()
    a = [v["a (k = 0, 0.77, 0.82)"][1] for n, v in o.items() if n[:2] not in ("Yu", "E", "g ", "Mg", "po")]
    assert len(a) == 15 and 0.6 < min(a) and max(a) < 2.1 and o["Mg-capped gases"]["number"] == 11


def test_turning_points_from_other_gases():
    """turning points of eight gases with the loss of the two that do not turn"""
    import run_clean_heat as ch
    o = json_of("clean_heat")["turntest"]
    a = o["k from P1 and P3 alone"]
    k = ch.fit(ch.curves(), ("P1", "P3"), 16, 130, a=1.0)["k"]
    assert abs(k[0] - a["k"][0]) < 0.002 and 0.60 < k[0] < 0.63
    v = list(a["over measured"].values())
    assert len(v) == 8 and 0.47 < min(v) and max(v) < 2 and a["within 25 %"] == 6 and a["chance"] < 0.005
    r = o["simpler rules, each gas from the other seven, typical factor"]
    assert r["A / g"] < a["typical factor"] < r["one temperature for all"] < r["density alone"]
    b = o["one density for all, k = 0.82"]["typical factor"]
    assert b < o["k from the six gases, 0.82"]["typical factor"]


def test_second_heat_part_at_aln():
    """the rule of the seven GaN/AlN gases, worked out here again from the stored points, for X2 to X5 and X1"""
    import numpy as np
    import run_clean_heat as ch
    c = json_of("clean_heat")
    T = (100, 150, 200)
    AB = []
    for t in T:
        q = np.array(c["dense"]["%d K" % t]["points"])
        AB.append(np.polyfit(q[:, 0], q[:, 1], 1)[::-1])
    A, B = np.array(AB).T
    C, miss = ch.curves(), {}
    for n in ("X1", "X2", "X3", "X4", "X5"):
        D, p = C[n][0], ch.HALL.get(n, C[n][1])
        m = np.array(T) <= D[-1, 0] + 3
        R = np.interp(np.array(T)[m], *D.T)
        r0 = np.geomspace(5e3, 6e4, 4000)[:, None]
        e = np.log((r0 * (1 + B[m]) + A[m] * 5e13 / p) / R)
        miss[n] = 100 * np.sqrt((e ** 2).mean(1).min())
    assert max(miss[n] for n in ("X2", "X3", "X4", "X5")) < 1.6 and miss["X1"] > 8
    s = c["second"]["six gases, 16 to 130 K"]["k, a, b free"]
    assert abs(s["b"][0]) < 0.05 and s["b"][1] < 0.2 and 0.72 < s["k"][0] < 0.78


def test_loss_shape_and_warmth():
    """warming of a gas against exact limits; the loss with and without it; the shapes of the loss"""
    import numpy as np
    import run_warm_gas as w
    p = 7e12
    TF = np.pi * w.HB ** 2 * p * 1e4 / w.M / w.KB
    assert 100 < TF < 108 and all(abs(w.factor(p, t, lambda k, e: np.ones_like(e)) - 1) < 1e-4 for t in (10, 60, 130))
    assert abs(w.factor(p, 10, lambda k, e: 1 / e) - (1 + np.pi ** 2 / 3 * (10 / TF) ** 2)) < 1e-4           # cold gas, rate 1/E
    assert abs(w.factor(p, 3000, lambda k, e: 1 / e) / (2 * 3000 / TF) - 1) < 0.02                              # hot gas
    d = json_of("warm_gas")
    g = [v for n in ("P1", "P2", "P3", "P4", "D", "E") for v in d["warm"][n]["change of g from 16 to 130 K by warming"]]
    assert -0.01 < min(g) and max(g) < 0.25 * d["warm"]["P1"]["by the loss, k = 0.82"]
    s = w.shapes()
    a = "rms (%), six gases, 16 to 130, 16 to 60, 40 to 130 K"
    assert abs(s["ln T"][a][0] - s["sqrt T"][a][0]) < 0.3 and s["T"][a][1] < s["ln T"][a][1]
    f = [s[k]["loss from six gases"]["typical factor"] for k in ("ln T", "sqrt T", "T")]
    assert f[0] < f[1] < f[2] and all(v > 0 for k in s for v in s[k]["each of ten gases alone, heat part free, c"].values())


def test_common_loss():
    """one loss for all gases; the logarithm of the theory; numbers of the Letter"""
    import numpy as np
    import run_common_loss as cl
    d = json_of("common_loss")
    assert abs(cl.size(-0.454) - 1) < 0.01 and abs(cl.size(-1e-6) - 2) < 1e-3 and 1.0 < min(d["theory"]["k from it"].values()) and max(d["theory"]["k from it"].values()) < 1.21
    # fit of made-up readings gives back what went in
    T = np.linspace(20, 130, 12)
    R = cl.H / (1.8 + 0.7 * cl.SHAPE["logarithm"](T)) + 1.1 * cl.ch.rate(T) / (cl.QE * 7e12)
    assert np.allclose(cl.fit(T, R, 7e12, cl.SHAPE["logarithm"]), [1.8, 0.7, 1.1], atol=1e-3)
    q = d["laws"]["ten gases"]
    m, own = q["one k for all"]["misfit (%)"], q["own k for each gas"]["misfit (%)"]
    eight = [n for n in cl.N if n not in ("B", "Wa")]
    assert max(m[n] for n in eight) < 1.65 and max(m[n] - own[n] for n in eight) < 0.62 and 0.8 < q["one k for all"]["numbers of the law"][0] < 0.85
    g = d["groups"]["logarithm"]["other seven, E P1 P3"]
    assert abs(g[0] - 0.91) < 0.01 and abs(g[1] - 0.59) < 0.01 and all(d["groups"][q_]["difference and its error"][0] < 0.05 for q_ in ("square root", "straight line"))
    r = [v["rank correlation"] for k, v in d["order"].items() if "F" in k]
    assert len(r) == 16 and 0.02 < min(r) and 0.70 < max(r) < 0.72


def test_clean_gases_do_not_lose():
    """run_clean_loss.py: the clean gases alone give no loss; a loss put into artificial data is found again; the full theory gives the same F as in the Mg-capped gases"""
    import json
    import numpy as np
    import run_clean_loss as c
    d = json.load(open(c.OUT))
    k, e, _ = c.fit(c.R, 130)
    w = d["own"]["same shape, up to 130 K, scale 10 %"]["k"]
    assert abs(k - w[0]) < 0.02 and abs(k) < 1.5 * e < 0.5
    r = c.H / (c.H / c.R[:, :1] + 0.82 / np.pi * np.log(c.T / 10)) + c.ch.MEAN / (c.ch.QE * c.P0[:, None] * 1e13)
    assert abs(c.fit(r, 130)[0] - 0.82) < 0.05
    lo, mid, hi = d["own"]["k over all"]
    assert lo > -0.9 and abs(mid) < 0.1 and hi < 0.75
    t = c.T[c.T <= 130]
    q = {F: c.match(c.R[:, c.T <= 130], c.surfaces(F, t, c.R[:, c.T <= 130]), t)[0] for F in (-0.25, -0.33, -0.42, -0.47)}
    assert min(q, key=q.get) == -0.42 and q[-0.25] > 60 and abs(d["full"]["up to 130 K, same shape"]["F"] + 0.42) < 0.01
    assert abs(d["joint"]["t_int"]["F of the six gases, step by step"][-1] + 0.42) < 0.01


def test_field_undoes_interference():
    """run_field_test.py: a clean strip carries whole channels; the field raises g in every setting, the measured g falls"""
    import json
    import numpy as np
    import run_field_test as f
    assert abs(f.transmission(np.zeros((20, 20)), 0.52, 0) - 8) < 1e-9 and abs(f.transmission(np.zeros((21, 9)), 0.3, 0) % 2) < 1e-9
    a, b = (f.sample((5, 25, 5.0, 0.52, (s,)))[0] for s in (15, -15))
    assert abs(a / b - 1) < 1e-9
    d = json.load(open(f.OUT))
    assert d["data"] == f.data() and d["data"]["change of the conductance at 1, 5, 10, 15 T (%)"][-1] < -1.2
    e = d["expected"]
    assert all(min(v["change of ln g at 5 and 15 T"]) > 0 for v in e.values() if "typical g" in v)
    assert e["typical g of 0.03 to 0.25"]["at 15 T (%)"][0] > 7 and e["and g of 0.5 or more in 16 nm"]["at 15 T (%)"][0] > 100


def test_field_on_locked_holes():
    """run_field_repulsion.py: one flux quantum fits the size of the sheets; locked holes change by less than 10 %, interference alone would at least double g also with spins"""
    import json
    import run_field_repulsion as f
    b, fl = f.fluxes("C", 18)
    assert abs(b - 13.4) < 0.1 and fl == [1]
    d = json.load(open(f.OUT))
    assert set(d) == set(f.ALL)
    last = [v["change of g (%), with the spins"][-1][0] for k, v in d.items() if "stopped" in k]
    assert all(-10 < q < 0 for q in last)
    s = json.load(open(os.path.join(HERE, "..", "results", "field_test.json")))["spins"]
    assert all(min(v["g grows at 15 T by a factor of, g_s = 0, 2, 4"]) > 2 for v in s.values())


def test_second_heat_part_of_dense_gases():
    """run_new_platforms.py: the rule on Q1 and Q2 calculated again, and the numbers of the papers"""
    import json
    import numpy as np
    import run_new_platforms as n
    h = n.heat()
    assert h["Q1, 100 to 225 K, Hall density at 100 K"]["rule of the GaN/AlN gases"]["rms (%)"] < 1.8
    assert h["Q2, 100 to 225 K, Hall density at 100 K"]["rule of the GaN/AlN gases"]["rms (%)"] < 3.2
    d = json.load(open(n.OUT))
    g, s = d["second"]["gases"], d["second"]["groups"]
    A, B = n.rule()
    T, R, p = n.all_gases()["Q1"]
    assert abs(n.share(T, R, p, B)[0] - g["Q1"]["b"]) < 0.01
    assert s["not at AlN, fewer"]["weighted mean of b"] < 0.1 and 0.8 < s["not at AlN, more"]["weighted mean of b"] < 1.3
    c = s["sum of squared errors, 23 gases"]
    assert c["b = 1 above 1.46e13, 0 below"] < 24 and c["b = 1 at AlN, 0 elsewhere"] > 36
    t = d["turning"]
    assert 85 <= t["Wa, k = 0.82, b = 1"]["lowest resistance at (K)"] <= 100 and t["eight turning points, k = 0.614"]["within 25 %"] == 7
    w = n.D["conventional data"]
    m, q, r = (dict(map(tuple, w[k])) for k in ("T, mobility (cm2/Vs)", "T, density (1e13 cm^-2)", "T, R_sh (kOhm)"))
    assert max(abs(1e-3 / (1.602e-19 * q[k] * 1e13 * m[k]) / r[k] - 1) for k in (100, 150, 200) if k in m and k in q and k in r) < 0.02


def test_undoped_layers_etched_to_three_depths():
    """run_threshold.py fifth: the numbers of the Supplement"""
    import json
    import run_threshold as t
    from holegas import build
    d = json.load(open(t.OUT))["fifth"]
    a, b, c = d["Al 0.2, Mg in the barrier 0"]
    n, v = d["charge of the outer face of Al0.05GaN (1e12 cm^-2), shift (V)"]
    assert abs(n - 2.67) < 0.02 and abs(v - 0.905) < 0.01
    assert 0.15 < c - b < 0.35 and abs(b + v - a - 0.07) < 0.03 and abs(b - a + 0.83) < 0.02
    s = build.stack(0.2, 23.0, 5.0, 1e15, t_pp=5.0, Na_pp=1e15, x_pp=0.05, x_interlayer=1.0, t_interlayer=2.0)
    assert s.z_top == 325.0


def test_undoped_gan_under_a_gate():
    """run_threshold.py third, fourth"""
    import json
    import run_threshold as t
    f = t.fourth()
    c = f["charge of the interface, constants BFV"]
    assert 0.25 < c["slope from it alone (V/nm)"] < 0.29 and all(4 < v < 6 for v in c["charge in the GaN that gives the rest (1e18 cm^-3)"][1:])
    d = json.load(open(t.OUT))["third"]
    assert abs(d["5 nm GaN, 15 nm barrier, Mg in the barrier 0"][0] + 0.78) < 0.02 and abs(d["5 nm GaN, 15 nm barrier, Mg in the barrier 4e+12"][0] - 0.135) < 0.02


def test_threshold_of_a_gate():
    """run_threshold.py: field at the surface against Gauss' law, one point of the stored curves, and the statements of the papers"""
    import json
    import numpy as np
    import run_threshold as t
    V, p, near = t.point((15.0, 5e18, 4e12, 3.0, {}))
    assert 1e10 < near < p < 1e14 and -5 < V < 5
    d = json.load(open(t.OUT))
    m = d["fit"]["cap 5e+18, barrier 4e+12"]["threshold (V), offset 0.2 V"]
    assert max(abs(a - b) for a, b in zip(m, t.MEASURED.values())) < 0.4
    assert d["fit"]["cap 3e+19, barrier 3e+12"]["steps (V), measured 3.0 and 3.0"][0] > 8.5
    n = d["vary"]["as used, no Mg in the GaN"]
    assert max(n) < -0.9 and n[2] - n[0] < 0.7 and m[2] - m[0] > 5
    assert d["second"]["cap 1e+19, barrier 0"] > 10 and d["second"]["cap 2e+18, barrier 0"] < 0.2


def test_strength_of_heat():
    """run_new_platforms.py strength: the numbers of the papers, and the law of the dense gases fitted again"""
    import json
    import run_new_platforms as n
    d = json.load(open(n.OUT))["strength"]
    g = d["gases"]
    f = {k: v["strength of the heat part"] for k, v in g.items()}
    few = [k for k, v in g.items() if v["p (1e13)"] <= 1.46 and not k.startswith("Yu")]
    assert len(f) == 28 and len(few) == 12
    assert all(0.67 < f[k] < 1.225 for k in few if k != "B") and abs(f["B"] - 0.33) < 0.01
    lo = [k for k, v in g.items() if v["p (1e13)"] > 1.46 and v["cold mobility (cm2/Vs)"] < 45]
    hi = [k for k, v in g.items() if v["p (1e13)"] > 1.46 and v["cold mobility (cm2/Vs)"] >= 45]
    assert len(lo) == 8 and all(1.5 < f[k] < 3.4 for k in lo) and len(hi) == 5 and all(0.52 < f[k] <= 1.3 for k in hi)
    c = list(d["strength with the calculated density"].values())
    assert 1.1 <= min(c) and max(c) <= 2.0
    A, Rs = n.factor()
    assert abs(Rs / 1e3 - d["R* (kohm)"]) < 0.02 and abs(A(300) - 3280) < 30
    assert d["GaN/AlN, one factor at all T"]["rms (%)"] < d["GaN/AlN, six slopes"]["rms (%)"] + 0.4 < d["GaN/AlN, defects, as T^2"]["rms (%)"]
    assert all(d["%s, one number, rms (%%)" % k] < 3.35 for k in ("X2", "X3", "X4", "X5", "Q1", "Q2")) and d["X1, one number, rms (%)"] > 10
    assert 85 <= d["Wa, lowest resistance at (K), k = 0.82"][0] <= 100


def test_loss_without_mg():
    """run_new_platforms.py no_mg and two_kinds: the numbers of the papers, calculated again"""
    import json
    import run_new_platforms as n
    d = json.load(open(n.OUT))
    a, s = n.no_mg(), d["no_mg"]
    assert a["fits within 0.5 %"] == s["fits within 0.5 %"] and a["fits within 0.5 %"]["number"] == 22
    lo, mid, hi = a["fits within 0.5 %"]["k, lowest, middle, highest"]
    assert abs(lo) < 0.05 and 0.25 < mid < 0.35 and 0.55 < hi < 0.65
    m, z, big = a["fits within 0.5 %"]["misfit, middle, own k, k = 0, k = 0.82"]
    assert 2.5 < z / m < 3.5 and 6 < big / m < 6.6
    t = a["theory"]
    k = [t["%s holes, F = -0.414" % p]["k, 20 to 100 K"] for p in ("2.3e+13", "5e+13")]
    assert 0.15 < min(k) and max(k) < 0.53 and 2.5 < a["g at 20 K"] < 2.7
    w = d["two_kinds"]
    assert w["rms (%), nine numbers"] > w["rms (%), one factor, seven numbers"] + 3


def test_what_one_factor_can_mean():
    """run_new_platforms.py light: the numbers of the Supplement, calculated again"""
    import json
    import run_new_platforms as n
    a = n.light()
    assert a == json.load(open(n.OUT))["light"]
    assert abs(a["PdCoO2, heat part at 250 K, most over least disordered film"] - 1.2) < 0.01
    x, y = (a["%s, moving holes seen over calculated, error, expected with the factor" % q] for q in ("S1d", "S1c"))
    assert [round(v, 1) for v in x] == [0.9, 0.2, 0.8] and [round(v, 1) for v in y] == [1.4, 0.6, 0.5]
    assert a["piezo, 100 K"] < 0.01
    k, e, f, t = a["Wa: k, error, strength of heat, k if only part of the area carried current"]
    assert 2.0 < f < 2.2 and t - 0.92 > 3 * e * f


def test_measured_heavy_and_light_holes():
    """run_new_platforms.py real_holes: the numbers of the papers, calculated again"""
    import json
    import run_new_platforms as n
    a = n.real_holes()
    assert a == json.load(open(n.OUT))["real_holes"]
    assert a["holes in all (1e13)"] == 5.25 and abs(a["Hall count (1e13)"] - 3.07) < 0.01 and 300 < a["sheet resistance (ohm)"] < 320
    lo, hi = a["factor from two kinds, measured numbers, lowest and highest"]
    assert 0.98 < lo and hi < 1.15
    q = [v for k in a if "gas of Dill" in k for v in a[k]]
    assert len(q) == 5 and all(abs(v[2] - 1) < 0.125 for v in q)


def test_active_share_of_the_mg():
    """run_data_checks.py: what changes if part of the Mg is blocked, the numbers of the papers"""
    import json
    import run_data_checks as c
    d = json.load(open(c.OUT))
    f, s = c.fit(), c.scatter()
    assert f == d["fit"] and s == d["scatter"]
    assert all(0.785 < v["share"] < 0.83 for v in f.values())
    h = [v[k]["holes over measured, by active share"] for v in d["density"].values() for k in ("BFV", "HSE")]
    assert 0.67 < min(v["0.8"] for v in h) and max(v["0.8"] for v in h) < 0.90 and 0.93 < min(v["1"] for v in h) and max(v["1"] for v in h) < 1.07
    n = [v[k]["needed if SIMS is 30 % too low"] for v in d["density"].values() for k in ("BFV", "HSE")]
    assert 0.71 < min(n) and max(n) < 0.82
    g = {k: s[k]["by active share"]["0.8"]["over the Drude g"] for k in s if k != "P1, not annealed"}
    assert g["B"][0] < 1 and all(1.09 < g[k][0] < 1.265 for k in ("P1", "P2", "P3", "P4")) and 1.49 < min(g[k][0] for k in ("C", "D, AlN below", "D, AlN on top", "E"))
    w = {k: s[k]["neutral atoms scatter more than charged ones down to a share of"] for k in g}
    assert w["B"] is None and abs(w["C"] - 0.81) < 0.01 and all(w[k] < 0.451 for k in w if k not in ("B", "C"))


def test_wrong_hall_counts():
    """run_data_checks.py counts and limits: the loss with a free heat part does not depend on the count; the limits of the Supplement"""
    import json
    import run_clean_heat as ch
    import run_data_checks as c
    d = json.load(open(c.OUT))
    k = [ch.fit(c.scaled(s), ch.SIX, 16, 130)["k"][0] for s in (0.6, 1.0, 1.7)]
    assert max(k) - min(k) < 0.003 and all(v["gases with a loss"] >= 7 for q, v in d["counts"].items() if q[0].isdigit())
    assert all(min(v["k of each gas, heat part free"].values()) > 0.3 for q, v in d["counts"].items() if q[0].isdigit())
    q = d["limits"]
    assert q["seven of eight turning temperatures within 25 %"] == [0.743, 1.313] and q["heat as in clean gases, mean strength 0.75 to 1.25"] == [0.774, 1.29]
    s = json.load(open(os.path.join(HERE, "..", "data", "contact_checks.json")))["sources"]
    assert len(s) == 11 and [sum(v["checks"][i] == 1 for v in s) for i in range(3)] == [10, 4, 1]


def test_shifted_table_of_patelli():
    """P2 and P3: the corrected resistances are the printed ones, one and three rows colder, and agree with the second table of the same paper at 77 K; P3 below 16 K does not follow the loss"""
    import json
    import numpy as np
    d = json.load(open(os.path.join(HERE, "..", "data", "samples.json")))
    c, o = d["Patelli_SI_hall_vs_T"], d["Patelli_SI_as_printed"]
    for n, k, r77 in (("780C", 1, 18073.3), ("860C", 3, 14995.3)):
        new = {r[0]: r[1] for r in c[n]}
        old = [r[1] for r in o[n]]
        assert abs(np.interp(77, sorted(new), [new[t] for t in sorted(new)]) / r77 - 1) < 0.025
        cold = [v for t, v in sorted(new.items()) if t > 8]
        assert cold[:8] == old[old.index(cold[0]):][:8] and abs(new[80] - r77) < 1
    h = json_of("clean_heat")
    v = {round(a): b for a, b in h["cold"]["g without heat"]["P3"]}
    assert v[4] - v[16] > 0.2 and h["theory"]["with P3 at 4.4 and 8 K, alpha = 0.26"]["rms"] > 1.3 * h["theory"]["alpha = 0.26"]["rms"]


def test_holes_per_mg_and_hydrogen():
    """Fig. S1: holes per Mg atom in the barrier, and what heating the wafer of Patelli et al. changes"""
    import json
    import numpy as np
    S = json.load(open(os.path.join(HERE, "..", "data", "samples.json")))
    p = json_of("hall_patches")["Hall_density_cm2"]
    r = {(n, t): p[n][t] / S[k]["nMg_bar"] for n, k in (("B", "Zheng B"), ("C", "Zheng C"), ("D", "Zheng D"), ("E", "Zheng E / Ng")) for t in ("20", "100")}
    assert all(0.79 < r[n, "100"] < 0.97 for n in "BCDE") and all(1.5 < r[n, "20"] < 1.6 for n in "CD") and r["E", "20"] < 1
    d = json.load(open(os.path.join(HERE, "..", "data", "gan_anneal_patelli2026.json")))
    h = d["hydrogen in the cap (cm^-2), read from their Fig. 4(a) at 200 dpi"]
    assert all(0.89 < 1 - h[n] / h["P1"] < 0.945 for n in ("P2", "P3", "P4"))
    R = lambda n, t: float(np.interp(t, *np.array(sorted((q[0], q[1]) for q in d["tables"][n] if q[1])).T))  # noqa: E731
    assert all(2.2 < R("P1", 489) / R(n, 489) < 2.6 for n in ("P2", "P4"))


def test_link_between_spin_and_motion():
    """run_spin_link.py: numbers of the papers; limits of the interference term"""
    import numpy as np
    import run_wal_check as wc
    d = json_of("spin_link")
    a, b = d["alpha = 0.26"], d["alpha free"]
    assert 0.70 < b["alpha (meV nm)"] < 0.78 and b["rms (%)"] < 0.75 * a["rms (%)"]
    m, c = b["P2, change of g from 16 to 4.4 K, measured and calculated"]
    assert abs(m - c) < 0.03 and b["P3, change of g from 16 to 4.4 K, measured and calculated"][1] < 0.05 < 0.2 < b["P3, change of g from 16 to 4.4 K, measured and calculated"][0]
    # strongest link: only the singlet part is left, and it raises g by (1 / 2 pi) ln(T1 / T2) when the phase breaking goes as T
    f = lambda x: -(1 / np.pi) * (1.5 * np.log1p(1 / (x + 4 * 1e6 / 3)) - 0.5 * np.log1p(1 / x))  # noqa: E731
    assert abs((f(1e-6) - f(1e-6 * 16 / 4.4)) - np.log(16 / 4.4) / (2 * np.pi)) < 1e-4
    assert abs(d["largest gain by interference, 16 to 4.4, 16 to 8, 8 to 4.4 K"][0] - np.log(16 / 4.4) / (2 * np.pi)) < 1e-3 and d["measured gain, same steps"]["P3"] == [0.234, 0.07, 0.164]
    q = d["repulsion term made smaller, six gases, alpha = 0.26"]
    assert abs(q["1"]["F"] + 0.414) < 0.002 and abs(q["0.5"]["F"] + 0.50) < 0.01 and q["0.5"]["rms (%)"] < q["1"]["rms (%)"]
    # a small field lowers g with the strong link and raises it with the weak one
    k = "P3, magnetic field at 4.4 K"
    assert b[k]["change there"] < -0.015 and 1.5 < b[k]["g lowest at (T)"] < 2.1 and min(a[k]["change of g at 0.1, 0.3, 1, 3, 9 T"]) > 0
    assert wc.dg_curve([1e-3], 0.02, 0.0, 0.0)[0] > 0


def test_collisions_turn_the_spin():
    """run_spin_mixing.py, run_spin_theory.py, run_spin_tests.py: the check against Golub and Pedersen (2002), limits, numbers of the papers"""
    import numpy as np
    import run_spin_mixing as sm
    import run_spin_theory as st
    # hard-wall well of their Fig. 1 at p a^2 = 0.8: 0.13 in the plane, 0.19 along the axis; the number of holes is kept
    psi, z = sm.luttinger(0.8, nz=61, N=16)
    v = sm.rates(psi, np.ones(len(z))).real
    assert abs(v[0]) < 1e-9 and abs(v[1] - 0.13) < 0.01 and abs(v[2] - v[1]) < 1e-6 and abs(v[3] - 0.19) < 0.012
    # another choice of the two states at each angle changes nothing
    rng = np.random.default_rng(1)
    U = [np.linalg.qr(rng.standard_normal((2, 2)) + 1j * rng.standard_normal((2, 2)))[0] for _ in psi]
    w = sm.rates(np.array([np.tensordot(u, q, 1) for u, q in zip(U, psi)]), np.ones(len(z))).real
    assert np.allclose(v[:4], w[:4], atol=1e-8)
    m, t, c = json_of("spin_mixing"), json_of("spin_theory"), json_of("spin_tests")
    inp = [m[n]["all depths"]["three spin rates, collisions only"][1] for n in ("D", "E", "P1", "P2", "P3", "P4")]
    assert 0.028 < min(inp) < 0.030 and 0.079 < max(inp) < 0.081
    a, b = t["six gases, no link"], t["six gases, computed"]
    assert abs(a["F"] + 0.414) < 0.002 and abs(b["F"] + 0.384) < 0.002 and abs(a["rms (%)"] - 2.30) < 0.02 and abs(b["rms (%)"] - 1.68) < 0.02
    better = [k for k, q in c["vary"].items() if isinstance(q, dict) and q["rms (%)"][1] < q["rms (%)"][0]]
    assert len([q for q in c["vary"].values() if isinstance(q, dict)]) - len(better) == 1 and "mass 2.6" not in better
    f = c["field"]
    assert abs(f["six gases, no link, P2"]["change of g at 0.3, 1, 3, 9 T"][2] - 0.166) < 0.003 and abs(f["six gases, computed, P2"]["change of g at 0.3, 1, 3, 9 T"][2] - 0.009) < 0.002
    # without turning the interference term is the textbook one, ln(tau_phi / tau) / pi; with fast turning in the plane it no longer depends on tau_phi
    g = lambda x, w: -(np.sum(np.log1p(1 / (x + np.array(w)))) - np.log1p(1 / x)) / 2 / np.pi  # noqa: E731
    assert abs((g(1e-6, [0, 0, 0]) - g(1e-5, [0, 0, 0])) + np.log(10) / np.pi) < 1e-4 and abs(g(1e-6, [0, 0.5, 0.5]) - g(1e-5, [0, 0.5, 0.5])) < 1e-4
    assert st.spin_rates("P2", 2.64)[1] > 20 * st.spin_rates("P2", 2.64)[0]


def test_repulsion_at_low_conductance():
    """run_repulsion_law.py and the reading of P1 at 8 K: rule of Minkov et al. (2007), numbers of the papers, same theory in both scripts"""
    import numpy as np
    import run_microscopic as rm
    import run_repulsion_law as rl
    import run_spin_theory as st
    assert abs(st.weaker(2.0) - (1 - 2 / np.pi)) < 1e-12 and st.weaker(1.0) == 0 and st.weaker(1e6) > 0.999 and st.LAW
    w = st.spin_rates("P2", 2.53)
    assert abs(st.g_theory(8.0, rm.EF["P2"], 2.53, -0.384, w)[0] - rl.g_law(8.0, rm.EF["P2"], 2.53, -0.384, w, rl.alpha_i(2.53))) < 1e-6
    r, t, c = json_of("repulsion_law"), json_of("spin_theory"), json_of("spin_tests")
    q = r["law, spins turn"]
    assert abs(q["F or shift"] - t["six gases, computed"]["F"]) < 0.001 and min(q["alpha_i"].values()) > 0.34 and max(q["alpha_i"].values()) < 0.60
    assert all(-0.475 < v < -0.435 for v in q["F of InGaAs at the same conductance"].values()) and r["all, spins turn"]["rms (%)"] > 7
    m, k = q["P2, g(4.4 K) - g(16 K), measured, calculated"]
    assert abs(m - k) < 0.005 and r["law, spins fixed"]["P2, g(4.4 K) - g(16 K), measured, calculated"][1] < -0.22
    for h in ("full", "law"):                                  # F that grows on cooling lifts P2 more than P3
        f = r["F flows on cooling, %s, six gases with P3 to 4.4 K" % h]
        assert f["P2, g(4.4 K) - g(16 K), measured, calculated"][1] > f["P3, g(4.4 K) - g(16 K), measured, calculated"][1] > 0.1
    p = c["p1"]
    assert abs(p["measured"] - p["six gases, computed"]) < 0.005 and abs(p["measured"] - p["six gases, no link"]) > 3 * p["error if each reading is known to 0.5 %"]


def test_why_a_gas_turns_near_65_over_g():
    """the closed form agrees with the full calculation, and the balance gives nearly the measured power of g but too strong a dependence on the number of holes"""
    import json
    import numpy as np
    import run_clean_heat as ch
    import run_turn_law as tl
    n, c = tl.heat_power()
    assert 1.4 < n < 1.55
    for g in (0.5, 1.0, 1.6):
        assert abs(tl.closed(g, 1e13, n, c) / ch.turning_point(g, 1e13)[0] - 1) < 0.12
    # made-up gases that follow 65 K / g exactly give the power back
    x = np.geomspace(0.4, 1.7, 8)
    assert abs(tl.power(x, 65 / x)["power of g"] + 1) < 1e-9
    o = json.load(open(os.path.join(HERE, "..", "results", "turn_law.json")))
    m = o["measured, eight gases"]["68 % range, gases drawn at random"]
    assert m[0] < -1 < m[1] and all(-1.25 < v < -1.1 for v in o["balance, full calculation, power of g at p = 0.6, 1, 1.4e13"])
    b = o["powers of g and p together"][0]["power of p"]
    assert o["balance, closed form, power of p"] - b[0] > 3 * b[1]
    # the dependence on p shows only if exactly B and Wa are left out, and other materials do not all follow
    q = o["power of p with two gases left out, largest first"]
    assert set(q[0][1]) == {"B", "Wa"} and q[0][0] > 0.55 and q[1][0] < 0.3
    m = o["other materials: curves, power of g measured, calculated"]
    assert all(abs(v[1] + 0.59) < 0.02 and -0.57 < v[2] < -0.33 for v in m["MoSe2 holes"].values())
    assert all(v[1] - v[2] > 0.1 for v in m["ReS2"].values()) and all(v[1] - v[2] < -0.7 for v in m["WSe2"].values())


def test_etched_gate():
    """the etched channel of Kim et al. is far above the layers that are not etched and above the heat part"""
    import run_etched_gate as eg
    o = eg.main()
    a, b = o["channel under the gate, 25 C (MOhm per square)"], o["over the layers not etched"]
    assert 3.3 < min(a) and max(a) < 4.4 and 38 < min(b) and max(b) < 51 and min(o["channel over this heat part"]) > 100


def test_two_new_gases():
    """Wang et al. 2023, not used for the rules: heat part and loss describe them from 50 to 225 K, the rule for dense gases and the cold part fail"""
    import numpy as np
    import run_new_gases as ng
    # made-up data that follow the model give their strength of heat back
    T = np.array([50, 75, 100, 150, 200, 225.0])
    assert abs(ng.fit(T, ng.curve(T, 1.5, ng.K, 0.8, 1.5e13), 1.5e13)[1] - 0.8) < 1e-3
    o = ng.main()
    q = [v for v in o.values() if isinstance(v, dict) and "density (1e13)" in v]
    assert len(q) == 4
    for v in q:
        a, b = v["misfit with one number, clean heat, with the loss and without (%)"]
        assert a < 4.3 and b > 7.7
        assert 0.7 < v["strength of heat, k = 0.82 (0.48, 1.16)"][0] < 0.95 < 1.7 < v["strength expected by the rule for dense gases"]
        assert v["g without heat, 10 K less 50 K, measured"] > -0.1 and v["the same by the theory, spins turn"] < -0.28


def test_rows_of_p3_against_the_preprint():
    """the corrected temperatures of P3 agree with the figure of the authors' preprint, the printed ones do not"""
    import json
    import numpy as np
    import run_clean_heat as ch
    d = json.load(open(os.path.join(HERE, "..", "data", "gan_anneal_patelli2026.json")))
    q, ours = d["check of the rows of P3"], ch.curves()["P3"][0]
    r = np.interp(q["T_K"], ours[:, 0], ours[:, 1] / 1e3)
    assert np.all(abs(r - q["kOhm"]) < 0.5)
    printed = {v[0]: v[1] for v in d["tables"]["P3"]}
    assert abs(printed[24.0] / 1e3 - q["kOhm"][2]) > 1.5


def test_cold_logic_gas():
    """Li et al. 2026, not used for the rules: the printed values are met, heat as in clean gases, the loss stops below 50 K and the gas does not turn"""
    import json
    import run_cold_logic as cl
    d = json.load(open(os.path.join(HERE, "..", "data", "gan_cold_logic_lit2026.json")))
    r = d["contact series"]["sheet resistance"]
    assert abs(r[0] - 18.9) < 0.1 and abs(r[-1] - 46.9) < 0.1 and abs(d["Hall, with AlN"]["density"][0] - 1.0) < 0.01
    assert r == sorted(r)
    o = cl.main()
    assert abs(o["strength of heat and misfit with the loss; without, 50 to 200 K"][0][0] - 1.09) < 0.02
    a, b, la, lb = o["g without heat: 150 to 50 K, 50 to 2 K; logarithm"]
    assert abs(a - la) < 0.03 and b > -0.08 and lb < -0.8
    assert o["theory 50 to 2 K, spins turn"] < -0.28 and o["65 K / g at the largest g, and the balance (K)"][1] > 45


def test_one_spread_of_al_for_all():
    """with the same assumptions for all gases D, E and C need more Al than the wafer of P1 to P4"""
    import json
    o = json.load(open(os.path.join(HERE, "..", "results", "al_common.json")))
    q = o["ratio to the wafer of P1 to P4 where that needs any: smallest, middle"]
    assert all(q[n][0] > 1.4 for n in ("C", "D, AlN below", "D, AlN on top", "E"))
    assert 1.8 < q["E"][1] < 2.1 and 1.8 < q["D, AlN below"][1] < 2.1 and q["C"][0] > 3.8


def test_warm_holes():
    """the strength of holes and vibrations found from the heat part gives that heat part back, and the power rises with the temperature of the holes"""
    import numpy as np
    import run_warm_holes as wh
    G, T, gam, fitted = wh.strength()
    assert np.all(G >= 0) and np.all(abs(fitted / gam - 1) < 0.05)
    P = [wh.power(G, x, 2.0, 12.6) for x in (5, 10, 20, 40)]
    assert P == sorted(P) and abs(wh.power(G, 2.0, 2.0, 12.6)) < 1e-30
    assert abs(wh.hole_temperature(G, P[2], 2.0, 12.6) - 20) < 0.01


def test_spins_with_both_levels():
    """with the light level the spin turns faster in the plane, hardly along the axis, and the number of holes is kept"""
    import json
    d = json.load(open(os.path.join(HERE, "..", "results", "spin_two_levels.json")))
    for v in d.values():
        a, b = v["slow rates, top level alone"], v["both levels"]
        assert abs(a[0]) < 1e-12 and abs(b[0]) < 1e-12
        assert 2.3 < b[2] / a[2] < 3.1 and b[1] < 0.007
    f = json.load(open(os.path.join(HERE, "..", "results", "spin_two_fit.json")))
    assert f["six gases, one level"]["rms (%)"] < f["six gases, both levels"]["rms (%)"] < 2.1


def test_stronger_spin_splitting():
    """a splitting as large as the largest reported one removes the mismatch of L, but the six gases do not allow it"""
    import json
    d = json.load(open(os.path.join(HERE, "..", "results", "spin_splitting.json")))["alpha (meV nm)"]
    c = {a: d[a]["change of g when cold, measured and calculated"] for a in d}
    assert d["0.53"]["rms (%)"] < 2.3 < d["2.0"]["rms (%)"]
    assert abs(c["2.0"]["L"][1] - c["2.0"]["L"][0]) < 0.02 and c["0.0"]["L"][1] < -0.2
    assert c["2.0"]["P2"][1] > 0 > c["2.0"]["P2"][0]
