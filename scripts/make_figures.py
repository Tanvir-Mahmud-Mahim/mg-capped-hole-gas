"""Figures of the Letter (fig1-fig3) and of the Supplemental Material (figS1-figS7).

Inputs (produced by the scripts in this folder, or copied from the papers with their sources):
  data/samples.json                          measured values with provenance
  data/zhang2026_fig3b_RT_digitized.json     R(T) of samples B-E read from Zhang et al. Fig. 3(b)
  results/band_profile_E.json                run_band_profile.py
  results/budget.json                        run_budget.py
  results/sixband_shares.json                run_sixband_shares.py
  results/density_all.json, density_sims.json, check_sampleD_aln.json
  results/density_pf_sc.json                 run_density_pf_sc.py
  results/spacer_design.json                 run_spacer_design.py
  results/anneal_scaling.json                fit_anneal_scaling.py
  results/neutral_sigma_E.json               run_neutral_sigma_E.py
  results/scaling_p.json, overlap_sixband.json  run_scaling_p.py, run_overlap_sixband.py
  results/scaling_fit.json                   run_scaling_theory.py
  results/microscopic.json                   run_microscopic.py
  results/flat_line_test.json, mobility_edge.json, wang_check.json  run_flat_line_test.py, run_mobility_edge.py, run_wang_check.py (Figs. 2, S4)
usage: python3 scripts/make_figures.py  -> figures/*.pdf, *.png (1000 dpi)
"""
import json
import os
import sys

import numpy as np
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle
from matplotlib.ticker import FixedFormatter, FixedLocator, NullFormatter
from scipy.interpolate import PchipInterpolator

import figstyle as F
from figstyle import plt

sys.path.insert(0, os.path.join(F.ROOT, "src"))
R = os.path.join(F.ROOT, "results")
S = json.load(open(os.path.join(F.ROOT, "data", "samples.json")))
H_E2 = 25812.807                                   # h/e^2 in ohm
G_LO, G_HI = H_E2 / 15640.6, H_E2 / 13686.4       # crossover band: highest g that rises, lowest g that falls


def load(name):
    return json.load(open(os.path.join(R, name)))


BUD = load("budget.json")
SH = load("sixband_shares.json")

# colours and markers by low-temperature trend
COL = {"M": "#0072B2", "F": "#56B4E9", "U": "#E69F00", "I": "#D55E00", "X": "0.45"}
MK = {"M": "o", "F": "o", "U": "D", "I": "s", "X": "v"}
FILLED = {"M": True, "F": True, "U": False, "I": False, "X": False}
TRENDS = {"M": "falls", "F": "stays flat", "U": "rises slightly", "I": "rises strongly"}

# name, label, trend
SAMPLES = [("Zheng B", "B", "I"), ("Zheng C", "C", "I"), ("Zheng D", "D", "U"), ("Zheng E / Ng", "E", "F"),
           ("Patelli pristine", "P1", "M"), ("Patelli 780C", "P2", "U"), ("Patelli 860C", "P3", "M"),
           ("Patelli 900C", "P4", "U")]


def g_of(name):
    return H_E2 / S[name]["R_low"]


def low_t_curves(t_z, t_p):
    """Points of B to E up to t_z (plotted markers of Zhang et al. Fig. 3(b)) and of P1 to P4 up to t_p (printed)."""
    dz = json.load(open(os.path.join(F.ROOT, "data", "zhang2026_fig3b_RT_digitized.json")))
    tr = {lab: t for _, lab, t in SAMPLES}
    out = {k: (np.array([q for q in dz[k] if q[0] <= t_z]), tr[k]) for k in "BCDE"}
    for key, lab in (("pristine", "P1"), ("780C", "P2"), ("860C", "P3"), ("900C", "P4")):
        out[lab] = (np.array([q for q in S["Patelli_SI_tables"][key] if q[0] <= t_p]), tr[lab])
    return out


def mark(ax, x, y, tr, ms=5, **kw):
    ax.plot(x, y, MK[tr], color=COL[tr], mfc=COL[tr] if FILLED[tr] else "white", ms=ms, mew=1.0, **kw)


# ---------------------------------------------------------------- Fig. 1
C_CAP, C_BAR, C_GAN, C_SI, C_AU = "#E8D5EE", "#CFE6C8", "#E9E9E9", "#C9C9C9", "#D9A93A"
C_HOLE, C_MG0, C_MGM = "#0072B2", "#7B3294", "#D55E00"


def neutral_mg(ax, x, y):
    """Neutral Mg: an acceptor holding its hole (ring with a small bound hole)."""
    ax.plot(x, y, "o", ms=6.2, mfc="white", mec=C_MG0, mew=0.8, zorder=4)
    ax.plot(x + 0.055, y + 0.105, "o", ms=1.9, color=C_HOLE, mew=0, zorder=5)


def ionized_mg(ax, x, y):
    ax.plot(x, y, "o", ms=6.2, mfc="white", mec=C_MGM, mew=0.8, zorder=4)
    ax.plot(x, y, "_", ms=3.4, color=C_MGM, mew=0.9, zorder=5)


def hole(ax, x, y):
    ax.plot(x, y, "o", ms=2.7, color=C_HOLE, mew=0, zorder=5)


def device(ax, aspect=1.0):
    ax.set_xlim(0, 10.4)
    ax.set_xlim(-0.15, 10.4)
    ax.set_ylim(-0.35, 10)
    ax.axis("off")
    x0, x1 = 0.05, 4.75
    xc = (x0 + x1) / 2
    y_h = 5.75                                              # where the holes sit
    for y0, y1, c in ((0.55, 1.45, C_SI), (1.45, 4.05, C_GAN), (4.05, y_h, C_BAR), (y_h, 8.75, C_CAP)):
        ax.add_patch(Rectangle((x0, y0), x1 - x0, y1 - y0, fc=c, ec="0.35", lw=0.6, zorder=1))
    ax.text(xc, 1.0, "Si wafer", ha="center", va="center", fontsize=8)
    ax.text(xc, 2.75, "undoped GaN", ha="center", va="center", fontsize=8)
    ax.text(xc, 5.25, r"barrier, Al$_{0.25}$Ga$_{0.75}$N, 12 nm", ha="center", va="center", fontsize=8)
    ax.text(xc, 4.55, r"Mg $1.3\times10^{13}$ cm$^{-2}$", ha="center", va="center", fontsize=8)
    ax.text(xc, 8.2, "cap, GaN, 85 nm", ha="center", va="center", fontsize=8)
    ax.text(xc, 7.55, r"Mg $3\times10^{19}$ cm$^{-3}$,", ha="center", va="center", fontsize=8)
    ax.text(xc, 6.9, r"about $10^{19}$ near the barrier", ha="center", va="center", fontsize=8)
    ax.text(x0 + 0.12, y_h + 0.42, "hole gas", ha="left", va="center", fontsize=8, color=C_HOLE)
    for yb in (2.0, 1.0):                       # break marks: layers not to scale
        ax.plot([x0 - 0.08, x0 + 0.12], [yb - 0.08, yb + 0.08], color="0.2", lw=0.6, zorder=3)
        ax.plot([x1 - 0.12, x1 + 0.08], [yb - 0.08, yb + 0.08], color="0.2", lw=0.6, zorder=3)
    for cx in (0.2, x1 - 0.75):
        ax.add_patch(Rectangle((cx, 8.75), 0.6, 0.3, fc=C_AU, ec="0.3", lw=0.5, zorder=2))
    ax.text(xc, 9.0, "metal contacts", ha="center", va="center", fontsize=8)
    ax.add_patch(Rectangle((x0, y_h), x1 - x0, 0.1, fc=C_HOLE, ec="none", zorder=3))
    ax.text(x0, 0.0, "layers not to scale", fontsize=8, color="0.35", style="italic")

    # magnified interface, drawn to scale: a 10 nm x 10 nm window seen from the side, with one
    # symbol for each hole and each Mg atom expected in a 10 nm deep slice (counts from the
    # calculated profile of Fig. 1(b); polarization charge from materials.sheet_charge_cm2)
    d = load("band_profile_E.json")
    z = np.array(d["z_nm"])
    ph = np.array(d["p_cm3"]) * 1e-21                       # nm^-3
    na = np.array(d["Na_cm3"]) * 1e-21
    ni = np.array(d["Na_ion_cm3"]) * 1e-21
    dz = float(z[1] - z[0])
    area = 100.0                                            # nm^2 (10 nm x 10 nm)
    win = (z > -5) & (z < 5)
    cap, bar = (z > 0) & (z < 5), (z > -5) & (z < 0)
    n_h = int(round(ph[win].sum() * dz * area))
    n_cap0 = int(round((na - ni)[cap].sum() * dz * area))
    n_bar_ion = int(round(ni[bar].sum() * dz * area))
    n_bar0 = int(round((na - ni)[bar].sum() * dz * area))
    from holegas import materials as M
    n_sig = int(round(abs(M.sheet_charge_cm2(d.get("x_bar", 0.25), "BFV")) * 1e-14 * area))
    yI, s = 5.35, 0.62                                       # interface at y = 5.35; 0.62 y-units per nm
    wx = 10 * s * aspect                                    # 10 nm in x-units
    bx1 = 9.15
    bx0 = bx1 - wx
    ytop, ybot = yI + 5 * s, yI - 5 * s
    ax.add_patch(Rectangle((bx0, yI), wx, ytop - yI, fc=C_CAP, ec="none", zorder=0))
    ax.add_patch(Rectangle((bx0, ybot), wx, yI - ybot, fc=C_BAR, ec="none", zorder=0))
    ax.add_patch(Rectangle((bx0, ybot), wx, ytop - ybot, fc="none", ec="0.35", lw=0.6, zorder=6))
    for yy in (ytop, ybot):
        ax.plot([x1, bx0], [y_h + 0.05, yy], color="0.55", lw=0.5, ls=(0, (2, 2)), zorder=0)
    L90 = next(L for L in np.arange(0.5, 4.0, 0.1) if ph[np.abs(z) < L].sum() / ph.sum() >= 0.9)
    L90 = round(float(L90), 1)                              # 90 % of the holes within |z| < L90
    ax.add_patch(Rectangle((bx0, yI - L90 * s), wx, 2 * L90 * s, fc=C_HOLE, alpha=0.13, ec="none", zorder=1))
    rng = np.random.default_rng(7)
    placed = []

    def put(zn, tries=400):
        """Lateral position (x-units) not too close to symbols already placed."""
        for _ in range(tries):
            xx = rng.uniform(bx0 + 0.25, bx1 - 0.25)
            yy = yI + zn * s
            if all(((xx - a) / 0.42) ** 2 + ((yy - b) / 0.62) ** 2 > 1.0 for a, b in placed) and not (yy > ytop - 0.75 and xx < bx0 + 1.0) and not (yy < ybot + 0.75 and xx < bx0 + 1.4):
                placed.append((xx, yy))
                return xx, yy
        placed.append((xx, yy))
        return xx, yy

    def sample(weight, mask, n):
        w = np.where(mask, weight, 0.0)
        c = np.cumsum(w) / w.sum()
        return np.interp((np.arange(n) + rng.uniform(0.2, 0.8, n)) / n, c, z)

    for zz in sample(na - ni, cap & (z > 0.35) & (z < 4.6), n_cap0):
        neutral_mg(ax, *put(zz))
    for zz in sample(ni, bar & (z < -0.5) & (z > -4.6), n_bar_ion):
        ionized_mg(ax, *put(zz))
    for zz in sample(na - ni, bar & (z < -0.3) & (z > -4.6), n_bar0):
        neutral_mg(ax, *put(zz))
    for zz in sample(ph, win & (np.abs(z) > 0.25), n_h):
        hole(ax, *put(zz))
    # the interface, drawn as one dash per fixed polarization charge (-sigma)
    seg = wx / n_sig
    for i in range(n_sig):
        xa = bx0 + i * seg + 0.2 * seg
        ax.plot([xa, xa + 0.6 * seg], [yI, yI], color="0.15", lw=1.6, solid_capstyle="butt", zorder=6)
    ax.text(bx0 + 0.08, ytop - 0.1, "cap", fontsize=8, va="top")
    ax.text(bx0 + 0.08, ybot + 0.08, "barrier", fontsize=8, va="bottom")
    # bracket for the band holding 90 % of the holes (right of the box); 5 nm scale bar below the box
    xr = bx1 + 0.12
    ax.plot([xr, xr], [yI - L90 * s, yI + L90 * s], color=C_HOLE, lw=0.8)
    for yy in (yI - L90 * s, yI + L90 * s):
        ax.plot([xr - 0.06, xr + 0.06], [yy, yy], color=C_HOLE, lw=0.8)
    ax.text(xr + 0.08, yI + 0.12, "90%", fontsize=8, ha="left", va="bottom", color=C_HOLE)
    ax.text(xr + 0.08, yI - 0.12, "\u00b1%.1f nm" % L90, fontsize=8, ha="left", va="top", color=C_HOLE)
    ysb = ybot - 0.42
    ax.plot([bx1 - 5 * s * aspect, bx1], [ysb, ysb], color="0.3", lw=0.8)
    for xx in (bx1 - 5 * s * aspect, bx1):
        ax.plot([xx, xx], [ysb - 0.06, ysb + 0.06], color="0.3", lw=0.8)
    ax.text(bx1 - 5 * s * aspect - 0.08, ysb, "5 nm", fontsize=8, ha="right", va="center", color="0.3")
    ly1, ly2 = 0.95, 0.2
    lx, lx2 = bx0 - 0.25, bx0 + 1.9
    hole(ax, lx + 0.1, ly1)
    ax.text(lx + 0.3, ly1, "hole", fontsize=8, va="center")
    neutral_mg(ax, lx2 + 0.1, ly1)
    ax.text(lx2 + 0.3, ly1, "neutral Mg", fontsize=8, va="center")
    ionized_mg(ax, lx + 0.1, ly2)
    ax.text(lx + 0.3, ly2, "charged Mg", fontsize=8, va="center")
    ax.plot([lx2 - 0.02, lx2 + 0.22], [ly2, ly2], color="0.15", lw=1.6, solid_capstyle="butt")
    ax.text(lx2 + 0.3, ly2, "fixed charge", fontsize=8, va="center")
    ax.text(bx0 + wx / 2, 9.22, "the interface, enlarged", ha="center", va="center",
            fontsize=8)
    return {"holes": n_h, "cap_neutral_Mg": n_cap0, "barrier_ionized_Mg": n_bar_ion, "barrier_neutral_Mg": n_bar0,
            "polarization_charges": n_sig}


def fig1():
    fig = plt.figure(figsize=(7.0, 2.5))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.95, 1.0], wspace=0.36, left=0.0, right=0.93, bottom=0.17, top=0.95)
    a = fig.add_subplot(gs[0])
    pos = a.get_position()
    aspect = (pos.height * 2.62 / 10.35) / (pos.width * 7.0 / 10.55)    # x-units per y-unit for equal inches
    counts = device(a, aspect)
    print("Fig. 1(a) symbol counts per 10 nm x 10 nm x 10 nm:", counts)
    a.text(0.0, 1.0, "(a)", transform=a.transAxes, fontsize=10, fontweight="bold", va="bottom")
    b = fig.add_subplot(gs[1])
    d = load("band_profile_E.json")
    z, ev, p, na, ion = (np.array(d[k]) for k in ("z_nm", "Ev_eV", "p_cm3", "Na_cm3", "Na_ion_cm3"))
    tb = d["t_bar"]
    m = (z > -tb - 5) & (z < 15)
    b.axvspan(-tb, 0, color=C_BAR, lw=0, gid="back")
    b.axvspan(0, 15, color=C_CAP, lw=0, gid="back")
    b.axhline(0, color="0.4", lw=0.6, ls="--", gid="back")
    b.plot(z[m], ev[m], color="k", lw=1.1)
    b.set_xlim(-tb - 5, 15)
    b.set_ylim(-2.5, 0.85)
    b.set_yticks([-2, -1, 0])
    b.set_xlabel("Distance from the interface (nm)")
    b.set_ylabel("Energy of the valence band (eV)")
    for x_, t in ((-tb - 2.5, "GaN"), (-tb / 2, "barrier"), (7.5, "cap")):
        b.text(x_, 0.58, t, ha="center", va="center", fontsize=8)
    e = b.twinx()
    e.fill_between(z[m], 0, p[m] / 1e19, color=C_HOLE, alpha=0.4, lw=0)
    e.plot(z[m], na[m] / 1e19, color=C_MG0, lw=1.0)
    e.plot(z[m], ion[m] / 1e19, color=C_MGM, lw=1.0, ls=(0, (2, 1.2)))
    e.set_ylim(0, 14)
    e.set_yticks([0, 5, 10])
    e.set_ylabel(r"Density ($10^{19}$ cm$^{-3}$)")
    b.tick_params(right=False)
    b.text(8.2, -0.45, "valence band", ha="center", va="center", fontsize=8)
    e.text(2.4, 6.2, "holes", ha="left", va="center", fontsize=8, color=C_HOLE)
    e.text(11.8, 3.9, "all Mg", ha="center", va="center", fontsize=8, color=C_MG0)
    e.text(-5.4, 2.1, "charged Mg", ha="center", va="center", fontsize=8, color=C_MGM)
    F.label(b, "(b)", x=-0.2)
    F.save(fig, "fig1", F.WIDE)


# ---------------------------------------------------------------- Fig. 2
def lowest_resistance(a, calc=True):
    """temperature of the lowest resistance against g for all gases with a minimum (spacer_series.json); arrows: still falling at the coldest point; open circles: from g and density alone with the balance of heat and loss (results/clean_heat.json, turning; Wa with the stronger heat part of dense, disordered gases)"""
    d, tu = load("spacer_series.json")["data"]["lowest resistance"], load("clean_heat.json")["turning"]
    dense = load("new_platforms.json")["strength"]["Wa, lowest resistance at (K), k = 0.82"][0]      # many holes and strong disorder: heat acts more strongly
    a.axvspan(G_LO, G_HI, color="0.86", lw=0, gid="back")
    tr = {**{lab: t for _, lab, t in SAMPLES}, "Wa": "I", "X1": "U"}
    lab = {"B": (0.50, 108, "right"), "C": (0.28, 150, "right"), "Wa": (0.75, 91, "left"), "X1": (0.73, 122, "left"), "D": (1.16, 68, "left"), "P2": (1.53, 52, "center"),
           "P4": (1.655, 11, "center"), "E": (1.80, 53, "left"), "P1": (1.99, 13, "left"), "P3": (2.36, 12, "left")}
    for n, (x_, y_, ha) in lab.items():
        v = d[n]
        if v["still falling"]:
            a.errorbar(v["g"], v["coldest point"], yerr=9, uplims=True, fmt="o", color=COL["M"], ms=2.8, mew=0, lw=0.8, capsize=1.8)
        else:
            lo, hi = v["within 1.5 %"]
            y = (lo + hi) / 2
            if n == "C":                                              # readings end here: the true value may be higher
                a.errorbar(v["g"], y, yerr=9, lolims=True, fmt="none", color=COL[tr[n]], lw=0.8, capsize=1.8)
            a.errorbar(v["g"], y, yerr=[[y - lo], [hi - y]], fmt="o", color=COL[tr[n]], ms=2.8, mew=0, lw=0.8)
        if calc:
            y = dense if n == "Wa" else tu[n]["calculated, a = 1, k = 0.82"][0]
            a.plot(v["g"], y, "o", mfc="none", mec="0.25", mew=0.7, ms=4.4, zorder=5)
        a.text(x_, y_, n, fontsize=8.5, va="center", ha=ha, color=COL[tr[n]])
    if calc:                                                     # L, not used for any rule (run_cold_logic.py): still improving at 2 K
        q = load("cold_logic.json")
        a.errorbar(q["g"][0], 2.0, yerr=9, uplims=True, fmt="o", color="#009E73", ms=2.8, mew=0, lw=0.8, capsize=1.8)
        a.plot(q["g"][0], q["65 K / g at the largest g, and the balance (K)"][1], "o", mfc="none", mec="0.25", mew=0.7, ms=4.4, zorder=5)
        a.text(1.28, 2, "L", fontsize=8.5, va="center", ha="right", color="#009E73")
    a.text(G_HI + 0.06, 164, "crossover", fontsize=8, va="center", ha="left", color="0.3")
    if calc:
        a.text(0.47, 154, "calculated", fontsize=8, va="center", ha="left", color="0.25")
    a.text(0.18, 28, "more resistive\nwhen colder", fontsize=8, va="center", ha="left", color="0.35")
    a.set_xlim(0.10, 2.75)
    a.set_ylim(-10, 180)
    a.set_yticks([0, 40, 80, 120, 160])
    a.set_xlabel("Largest conductance $g$")
    a.set_ylabel("Temperature at which\na gas conducts best (K)", linespacing=1.05)


def curves_of_g(b):
    """g(T), the plotted or printed points only"""
    b.axhspan(G_LO, G_HI, color="0.86", lw=0, zorder=0, gid="back")
    for lab, (arr, tr) in low_t_curves(110.0, 80.0).items():
        g = H_E2 / arr[:, 1]
        b.plot(arr[:, 0], g, ls="-" if lab[0] == "P" else (0, (3, 1.5)), color=COL[tr], lw=0.9)
        b.plot(arr[:, 0], g, "o", color=COL[tr], ms=2.4, mew=0)
    wt = load("wang_check.json")["trace_20_100K"]
    b.plot(wt[0], H_E2 / np.array(wt[1]), ls=(0, (1, 1.2)), color=COL["I"], lw=1.1)
    for lab, x_, y_ in (("P3", 28, 2.11), ("P1", 10.5, 1.83), ("P2", 6, 1.31), ("P4", 88, 1.46), ("E", 107, 1.60),
                        ("D", 107, 1.02), ("Wa", 107, 0.79), ("B", 107, 0.56), ("C", 107, 0.33)):
        b.text(x_, y_, lab, fontsize=9, va="center", ha="center", color=COL[{**{q: t for _, q, t in SAMPLES}, "Wa": "I"}[lab]])
    b.set_xlim(0, 114)
    b.set_ylim(-0.06, 2.65)
    b.set_xlabel("Temperature (K)")
    b.set_ylabel("Conductance $g$")


def taken_apart(a, n="D"):
    """measured resistance of one gas, split into what heat adds (that of clean gases with the same number of holes, nothing fitted) and the rest"""
    import run_clean_heat as ch
    x, p = ch.curves()[n]
    x = x[x[:, 0] <= 150]
    t = np.linspace(x[0, 0], x[-1, 0], 200)
    tot, h = np.interp(t, *x.T) / 1e3, ch.resistance(p, t) / 1e3
    a.fill_between(t, 0, tot - h, color="#56B4E9", alpha=0.45, lw=0, gid="back")
    a.fill_between(t, tot - h, tot, color="#E69F00", alpha=0.55, lw=0, gid="back")
    a.plot(*(x / [1, 1e3]).T, "o-", color="k", ms=3.2, mew=0, lw=1.0)
    a.set_xlim(0, 155)
    a.set_ylim(0, 36)
    a.set_yticks([0, 10, 20, 30])
    a.set_xticks([0, 50, 100, 150])
    a.set_xlabel("Temperature (K)")
    a.set_ylabel(r"Sheet resistance (k$\Omega$)")


def fig2():
    fig, ((a, b), (c, d)) = plt.subplots(2, 2, figsize=(7.0, 4.4), gridspec_kw={"wspace": 0.24, "hspace": 0.34})
    curves_of_g(a)
    lowest_resistance(b)
    taken_apart(c)
    c.text(80, 32.6, "sample D, measured", fontsize=9, ha="center", va="center")
    c.text(118, 22.6, "added by heat", fontsize=9, ha="center", va="center", color="#8a5a00", gid="in")
    c.text(75, 10, "the rest, larger in the cold", fontsize=9, ha="center", va="center", color="#004f7c", gid="in")
    without_heat(d)
    for q, lab in ((a, "(a)"), (b, "(b)"), (c, "(c)"), (d, "(d)")):
        F.label(q, lab, x=-0.13)
    F.save(fig, "fig2", F.WIDE)


def without_heat(c):
    """g of the six gases above g = 1 when the heat part of clean gases of the same density is taken out, against the logarithm of the temperature, each from its own value at 100 K. Line: one slope for all, 0.82 ln(T) / pi (results/clean_heat.json, a = 1)"""
    d = load("clean_heat.json")["cold"]
    k, g1, tr = d["a = 1"]["k"][0], d["a = 1"]["g at 100 K without heat"], {q: t for _, q, t in SAMPLES}
    T = np.array([14, 230.0])
    c.plot(T, k / np.pi * np.log(T / 100), "-", color="0.45", lw=1.0, gid="back")
    for n, m in (("P3", "o"), ("P1", "s"), ("E", "D"), ("P4", "o"), ("P2", "s"), ("D", "^")):
        v = np.array([q for q in d["g without heat"][n]])
        c.plot(v[:, 0], v[:, 1] - g1[n], m, color=COL[tr[n]], ms={"^": 3.6, "D": 2.8}.get(m, 3.0), mew=0, label=n)
    y = load("new_gases.json")["g without heat, mean of both methods, less its value at 100 K"]          # not fitted
    for n, m in (("Y1", "+"), ("Y2", "x")):
        v = np.array(y[n])
        c.plot(v[:, 0], v[:, 1], m, color="#009E73", ms=4.4, mew=1.0, label=n)
    c.set_xscale("log")
    c.set_xlim(3.8, 260)
    c.set_ylim(-0.68, 0.62)
    c.xaxis.set_major_locator(FixedLocator([5, 10, 20, 50, 100, 200]))
    c.xaxis.set_major_formatter(FixedFormatter(["5", "10", "20", "50", "100", "200"]))
    c.xaxis.set_minor_locator(FixedLocator([4, 6, 7, 8, 9, 30, 40, 60, 70, 80, 90]))
    c.xaxis.set_minor_formatter(NullFormatter())
    c.set_yticks([-0.6, -0.3, 0, 0.3, 0.6])
    c.set_xlabel("Temperature (K)")
    c.set_ylabel("Change of $g$ without heat")
    c.legend(loc="upper left", frameon=False, fontsize=9, ncol=2, columnspacing=0.8, handletextpad=0.1, borderaxespad=0.2, labelspacing=0.3)
    c.text(228, -0.53, "line: one loss for all", fontsize=9, ha="right", va="center", color="0.35")


def figS10():
    """change of g on cooling of the six gases above g = 1 (numbers of Table S5); for the slides and the lesson page"""
    fig, c = plt.subplots(figsize=(2.3, 3.0))
    # (c) change of g from 56 K (60 K for D and E) to the lowest temperature (results/flat_line_test.json)
    ft = load("flat_line_test.json")
    order = ["D", "P2", "E", "P4", "P1", "P3"]
    rows = (("measured", ft["g_lowest_over_56K_measured"], "o", "k", "k"),
            ("both effects", ft["theory"]["theory, t integral"]["g_lowest_over_56K"], "s", "#0072B2", "white"),
            ("interference only", ft["theory"]["no interaction, alpha = 0.26 (largest computed)"]["g_lowest_over_56K"], "v", "#D55E00", "white"))
    c.axhline(0, color="0.5", lw=0.6, ls="--")
    for lab, d, mk, col, fc in rows:
        c.plot(np.arange(6) + {"o": -0.19, "s": 0.19, "v": 0}[mk], [100 * (d[n] - 1) for n in order], mk, color=col, mfc=fc, ms=3.6, mew=0.9, label=lab)
    c.set_xticks(range(6))
    c.set_xticklabels(order)
    c.tick_params(axis="x", top=False)
    c.set_xlim(-0.5, 5.5)
    c.set_ylim(-68, 62)
    c.set_ylabel("Change of $g$ on cooling (%)", labelpad=0)
    c.legend(loc="upper left", frameon=False, fontsize=8, handletextpad=0.3, borderaxespad=0.2)
    F.save(fig, "figS10")


# ---------------------------------------------------------------- Fig. 3
def fig3():
    fig, (a, b, c) = plt.subplots(1, 3, figsize=(7.0, 2.35), gridspec_kw={"width_ratios": [1.5, 0.95, 0.95], "wspace": 0.36})
    # (a) what makes up the measured resistance: middle of the ranges in results/budget_xc.json (run_budget_xc.py); D, mean of both AlN placements.
    X = load("budget_xc.json")
    names = [(["P4"], "P4"), (["P3"], "P3"), (["P2"], "P2"), (["P1"], "P1"), (["E"], "E"), (["D, AlN below", "D, AlN on top"], "D"), (["C"], "C"), (["B"], "B")]
    cols = ["#009E73", "#CC79A7", "#E69F00", "#999999", "#56B4E9"]
    # heat part of clean gases at the temperature at which g is read, and the Drude g of B and C (results/clean_heat.json, run_clean_heat.py share)
    hs = load("clean_heat.json")["share"]
    heat = lambda k, n: hs[n]["share of heat"]  # noqa: E731
    gD = dict({n: hs[n]["Drude g"] for n in "BC"}, **load("spin_theory.json")["six gases, computed"]["g_D"])                # B and C estimated, the others from the theory with turning spins
    drude = lambda k, n: np.mean([X[k]["g_measured"] / v for v in np.atleast_1d(gD[n])])  # noqa: E731
    for i, (keys, lab) in enumerate(names):
        w = np.mean([[np.mean(X[k]["shares_of_measured_R"][q]) for q in ("neutral", "charged", "alloy")]
                     + [heat(k, lab), 1 - heat(k, lab) - drude(k, lab)] for k in keys], 0) * 100
        w = w * min(1, 100 / w.sum())
        x = 0
        for w_, co in zip(w, cols):
            a.barh(i, w_, 0.66, left=x, color=co, lw=0)
            x += w_
        if x < 99.5:
            a.barh(i, 100 - x, 0.66, left=x, color="0.95", ec="0.55", lw=0.4, hatch="////")
    a.set_yticks(range(len(names)))
    a.set_yticklabels([lab for _, lab in names])
    a.tick_params(axis="y", length=0)
    a.set_xlim(0, 100)
    a.set_ylim(-0.55, 10.4)
    a.set_xlabel("Share of the measured resistance (%)")
    h = [Patch(color=co, label=t) for co, t in zip(cols, ("neutral Mg", "charged Mg and donors", "random Al and Ga", "heat", "quantum effects"))]
    h.append(Patch(fc="0.95", ec="0.55", lw=0.4, hatch="////", label="not explained"))
    a.legend(handles=h, loc="upper left", frameon=False, fontsize=8, ncol=2, columnspacing=0.6, handlelength=1.1, borderaxespad=0.3, labelspacing=0.3)
    F.label(a, "(a)", x=-0.1)

    # (b) the measured Al profile of a sister sample of X4 and X5 (data/al_profile_zhangt2025.json) and where the holes of X4 sit in it (results/measured_al.json, run_measured_al.py)
    m = load("measured_al.json")
    d = json.load(open(os.path.join(F.ROOT, "data", "al_profile_zhangt2025.json")))
    top = m["fit"]["blur 0.45 nm"]["parameters"][4] + 1.5
    h, al = np.array(d["position_nm"]) - top, 100 * np.array(d["Al_fraction"])
    z, _, w = (np.array(v) for v in m["scatter"]["X4, blur 0.45 nm"]["profile: height, Al fraction, holes per nm"])
    b.fill_between(z, 0, w / w.max() * 34, color=C_HOLE, alpha=0.25, lw=0)
    k = (h > -24) & (h < 13)
    b.plot(h[k], np.clip(al[k], 0, None), color="k", lw=1.0)
    b.set_xlim(-24, 13)
    b.set_xticks([-20, -10, 0])
    b.set_ylim(0, 86)
    b.set_xlabel("Height above the AlN (nm)")
    b.set_ylabel("Measured Al (%)", labelpad=2)
    b.text(-21.8, 56, "sharp", fontsize=8, color="0.25")
    b.plot([-19.4, -18.4], [54, 22], color="0.45", lw=0.6)
    b.text(11.8, 71, "spread out", fontsize=8, color="0.25", ha="right")
    b.plot([5.2, 1.2], [68, 39], color="0.45", lw=0.6)
    b.text(3.8, 27, "holes", fontsize=8, color=C_HOLE, ha="left", va="center")
    b.text(-9.5, 22, "barrier", fontsize=8, color="0.3", ha="center", va="bottom")
    F.label(b, "(b)", x=-0.24)

    # (c) the test: scattering that X2 to X5 need, and what the measured Al (in X2 also the neutral Mg) gives, results/measured_al.json
    need, give = {}, {}
    for n in ("X2", "X3"):
        v = m["sisters"][n]
        need[n], give[n] = v["all scattering that is needed"], v["together"]
    for n in ("X4", "X5"):
        v = m["scatter"][n + ", blur 0.45 nm"]
        q = v["centres (1e12 cm^-2), U = 0.6 eV hidden, 0.6, 0.7, 0.8"]
        need[n], give[n] = v["missing (1e12 cm^-2)"], [q[0], q[2], q[3]]
    for i, n in enumerate(need):
        c.bar(i - 0.17, need[n][1] - need[n][0], 0.26, bottom=need[n][0], color="0.45", lw=0, label="missing" if i == 0 else None)
        c.bar(i + 0.17, give[n][2] - give[n][0], 0.26, bottom=give[n][0], color="#56B4E9", alpha=0.55, lw=0, label="Al can give" if i == 0 else None)
        c.plot([i + 0.04, i + 0.30], [give[n][1]] * 2, color="#0072B2", lw=1.6)
    c.set_xticks(range(4))
    c.set_xticklabels(list(need))
    c.tick_params(axis="x", length=0)
    c.set_xlim(-0.55, 3.55)
    c.set_ylim(0, 24)
    c.set_ylabel("Small defects ($10^{12}$ cm$^{-2}$)", labelpad=2)
    c.legend(loc="upper right", frameon=False, fontsize=8, handlelength=1.2, borderaxespad=0.3, labelspacing=0.3)
    F.label(c, "(c)", x=-0.22)
    F.save(fig, "fig3", F.WIDE)


def fig_pairs():
    """two pairs of samples that differ in growth (Fig. 3(c) of versions 1.68.0 and 1.69.0), for the lesson"""
    fig, c = plt.subplots(figsize=(3.0, 3.0))
    # (c) pairs of samples that differ in growth: the poorer one over the better one, results/neutral_test.json (run_neutral_test.py)
    t = load("neutral_test.json")["pairs"]
    w, ch = t["Wu, 100 K"], [t["Chaudhuri, A21 and " + n] for n in ("B21", "C21")]
    key, ex = "holes, better and poorer sample (1e12 cm^-2)", "extra centres in the poorer one (1e12 cm^-2)"
    if_charged = lambda v: max(0, 1 - v[ex] / v[key][0])  # noqa: E731
    rows = [("scattering", "#999999", w["scattering, poorer over better"], np.mean([v["scattering, poorer over better"] for v in ch])),
            ("holes, measured", C_HOLE, w["poorer over better"], np.mean([v["poorer over better"] for v in ch])),
            ("holes, if charged", "w", if_charged(w), np.mean([if_charged(v) for v in ch]))]
    for i, (lab, co, *v) in enumerate(rows):
        c.bar(np.arange(2) + (i - 1) * 0.27, v, 0.24, color=co, ec="0.35" if co == "w" else co, lw=0.8, hatch="////" if co == "w" else None, label=lab)
    c.text(0.27, 0.04, "0", fontsize=8, ha="center", va="bottom")
    c.axhline(1, color="k", lw=0.6, ls=(0, (4, 3)))
    c.set_xticks([0, 1])
    c.set_xticklabels(["Undoped GaN\nunder a Mg cap", "GaN on AlN,\nno Mg"])
    c.tick_params(axis="x", length=0)
    c.set_xlim(-0.5, 1.5)
    c.set_ylim(0, 4.6)
    c.set_ylabel("Poorer sample over better one", labelpad=2)
    c.legend(loc="upper left", frameon=False, fontsize=8, handlelength=1.2, borderaxespad=0.3, labelspacing=0.3)
    F.save(fig, "figS14", 3.0)


def fig_neutral():
    """how strongly one neutral Mg scatters (Fig. 3(b) up to version 1.68.0), for the lesson"""
    fig, b = plt.subplots(figsize=(3.3, 2.8))
    # (b) how strongly one neutral Mg scatters a heavy hole, against its height, sample E
    d = load("neutral_sigma_E.json")
    z0 = np.array(d["z0_nm"])
    zp = np.array(d["profile_z_nm"])
    ps = np.array(d["psi2_per_nm"])
    b.fill_between(zp, 0, ps / ps.max(), color=C_HOLE, alpha=0.18, lw=0, label="where the holes sit")
    lo = np.minimum(d["hydrogenic 0.29 nm"]["average"], d["from E_A 0.41 nm"]["average"])
    hi = np.maximum(d["hydrogenic 0.29 nm"]["average"], d["from E_A 0.41 nm"]["average"])
    b.fill_between(z0, lo, hi, color="k", alpha=0.35, lw=0)
    b.plot(z0, 0.5 * (lo + hi), color="k", lw=0.9, label="one neutral Mg")
    b.axhline(1.0, color="#D55E00", lw=0.8)
    b.text(5.8, 1.03, "most possible", fontsize=8, color="#D55E00", ha="right", va="bottom")
    b.axvline(0, color="0.5", lw=0.5)
    b.text(-0.25, 1.2, "barrier", fontsize=8, color="0.3", ha="right", va="center")
    b.text(0.25, 1.2, "cap", fontsize=8, color="0.3", ha="left", va="center")
    b.set_xlim(-4, 6)
    b.set_xticks([-2, 0, 2, 4, 6])
    b.set_ylim(0, 1.6)
    b.set_xlabel("Height above the interface (nm)")
    b.set_ylabel("Scattering by one neutral Mg")
    b.legend(loc="upper right", frameon=False, fontsize=8, handlelength=1.4, borderaxespad=0.3)

    F.save(fig, "figS13", 3.3)


# ---------------------------------------------------------------- SM figures
# All figures are drawn at the size they are printed (F.save with a width), so that no text is smaller than 8 pt on paper (indices and powers aside).
SM_FONT = {}
TXT = 8                                           # in-plot text, pt


def fig4():
    """(a) Hall density of B and C on cooling: measured, calculated above single Mg ions placed at random (band, both gases, waves up to
    k_F to 2 k_F), and with the spread of the density fitted (lines). (b) Rise of the Hall density of eight gases, measured and calculated
    above random Mg ions with no number fitted to the unevenness (bars, same range)."""
    d, im, up = load("hall_patches.json"), load("ion_maps.json"), load("uneven_predicted.json")["network"]
    up = {k: v for k, v in up.items() if k.startswith("thick")}
    fig, (a, b) = plt.subplots(1, 2, figsize=(3.4, 2.05), gridspec_kw={"wspace": 0.46, "width_ratios": [1.0, 1.12]})
    blue = "#0072B2"
    cuts = {n: [im["%s %s cut=%s m=1" % (n, w, c)]["Hall_over_100K"] for w in ("thick", "thick pair") for c in ("1", "1.5", "2")] for n in "BC"}
    t = np.arange(20.0, 100.1, 1.0)
    cur = np.array([PchipInterpolator(sorted(float(k) for k in c), [c[k] for k in sorted(c, key=float)])(t) for n in "BC" for c in cuts[n]])
    a.fill_between(t, cur.min(0), cur.max(0), color=blue, alpha=0.35, lw=0)
    for n in "BC":
        ph = {float(t_): v for t_, v in d["Hall_density_cm2"][n].items() if float(t_) <= 100}
        for t_, v in ph.items():
            a.plot(t_, v / ph[100.0], "o" if n == "C" else "D", color=COL["I"], ms=2.6 if n == "C" else 2.2, mew=0)
        c = d["patches"][n]["gases"][n]
        y = PchipInterpolator(c["curve_T"], c["curve_Hall"])(t)
        a.plot(t[t >= 30], y[t >= 30], color="k", lw=0.8)
        a.plot(t[t <= 30], y[t <= 30], color="k", lw=0.8, ls=(0, (2, 1.4)))
    for lab, x_, y_ in (("C", 12.5, 1.71), ("B", 12.5, 1.32)):
        a.text(x_, y_, lab, fontsize=8.5, ha="center", va="center")
    a.text(48, 1.78, "fitted", fontsize=8, ha="left", va="center")
    a.text(48, 1.60, "random Mg", fontsize=8, ha="left", va="center", color=blue)
    a.set_ylim(0.95, 1.95)
    a.set_xlim(3, 108)
    a.set_xticks([20, 40, 60, 80, 100])
    a.set_xlabel("Temperature (K)")
    a.set_ylabel("Hall density / value at 100 K")
    meas, calc = {}, {}
    for n in "BC":
        ph = d["Hall_density_cm2"][n]
        meas[n] = ph["20"] / ph["60"]
        calc[n] = [c["20"] / c["60"] for c in cuts[n]]
    for n in ("D", "P1", "P3", "P4", "P2", "E"):
        v = [up[k][n] for k in up]
        meas[n], calc[n] = v[0]["measured"], [q["Hall_rise"] for q in v]
    order = ["C", "B", "D", "P1", "P3", "P4", "P2", "E"]
    b.axhline(0, color="0.5", lw=0.6, ls="--")
    for i, n in enumerate(order):
        lo, hi = 100 * (min(calc[n]) - 1), 100 * (max(calc[n]) - 1)
        b.bar(i, max(hi - lo, 1.0), 0.5, bottom=min(lo, (lo + hi) / 2 - 0.5), color=blue, alpha=0.45, lw=0, label="random Mg" if i == 0 else None)
    b.plot(range(8), [100 * (meas[n] - 1) for n in order], "o", color="k", ms=3.4, label="measured")
    b.set_xticks(range(8))
    b.set_xticklabels(order, fontsize=8)
    b.tick_params(axis="x", top=False)
    b.set_xlim(-0.7, 7.6)
    b.set_ylim(-5, 66)
    b.set_ylabel("Rise on cooling (%)", labelpad=2)
    b.legend(loc="upper right", frameon=False, fontsize=8, handletextpad=0.4, borderaxespad=0.2, handlelength=0.9)
    F.label(a, "(a)", x=-0.3)
    F.label(b, "(b)", x=-0.28)
    F.save(fig, "fig4", F.COLUMN)
    print({n: (round(100 * (meas[n] - 1), 1), [round(100 * (v - 1), 1) for v in calc[n]]) for n in order})


def figS1():
    """Density: model against measured for samples B to E, four model versions (3 and 4 shown as one range)."""
    fig, ax = plt.subplots(figsize=(3.25, 2.75))
    den = load("density_all.json")
    sims = load("density_sims.json")
    pf = load("density_pf_sc.json")
    dal = load("check_sampleD_aln.json")
    names = [("Zheng B", "B"), ("Zheng C", "C"), ("Zheng D", "D"), ("Zheng E / Ng", "E")]
    for n, lab in names:
        meas = S[n]["p2DHG"]
        v0 = [den[n]["%s_barrierMg" % c]["p2DHG"] for c in ("BFV", "HSE")]
        if n == "Zheng D":
            v0 += [dal[k]["p2DHG"] for k in dal]
        v1 = [sims["%s_%s_zerofield" % (k, c)]["p2DHG"] for c in ("BFV", "HSE")
              for k in ([n] + (["Zheng D AlN below"] if n == "Zheng D" else []))]
        v2 = [sims["%s_%s_fieldion" % (k, c)]["p2DHG"] for c in ("BFV", "HSE")
              for k in ([n] + (["Zheng D AlN below"] if n == "Zheng D" else []))]
        v2 += [pf["%s_%s" % (k, c)]["p_sc"] for c in ("BFV", "HSE")
               for k in ([n] + (["Zheng D AlN below"] if n == "Zheng D" else []))]
        for v, c, mk, dx in ((v0, "0.6", "s", 0.93), (v1, F.C["orange"], "D", 1.0), (v2, F.C["ecr"], "o", 1.07)):
            y = np.sqrt(min(v) * max(v))
            ax.errorbar(meas * dx, y, yerr=[[y - min(v)], [max(v) - y]], fmt=mk, color=c, ms=3.6, capsize=1.5,
                        elinewidth=0.7)
        ax.text(meas * 1.17, meas * 0.62, lab, fontsize=TXT + 0.4, va="center")
    for n, lab in (("Nakajima 2010", "Nakajima"), ("Chaudhuri A", "GaN/AlN")):
        meas = S[n].get("p2DHG", 1.01e13)
        if n == "Nakajima 2010":
            meas = 1.1e13 - 9e11
        v = [den[n]["%s_noMg" % c]["p2DHG"] for c in ("BFV", "HSE")]
        y = np.sqrt(min(v) * max(v))
        ax.errorbar(meas, y, yerr=[[y - min(v)], [max(v) - y]], fmt="^", color="k", ms=3.6, capsize=1.5, elinewidth=0.7)
        if lab == "Nakajima":
            ax.annotate(lab, xy=(meas, y * 1.04), xytext=(2.7e13, 3.4e12), fontsize=TXT, ha="center", va="top",
                        arrowprops=dict(arrowstyle="-", color="0.4", lw=0.5, shrinkA=1, shrinkB=3))
        else:
            ax.text(meas * 0.88, y * 1.25, lab, fontsize=TXT, ha="right", va="center")
    t = np.array([1e12, 1e14])
    ax.plot(t, t, "k", lw=0.6)
    ax.fill_between(t, t / 1.1, t * 1.1, color="0.88", lw=0)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(2e12, 8e13)
    ax.set_ylim(1e12, 8e13)
    for axis in (ax.xaxis, ax.yaxis):
        axis.set_major_locator(FixedLocator([3e12, 1e13, 3e13]))
        axis.set_major_formatter(FixedFormatter([r"$3\times10^{12}$", r"$10^{13}$", r"$3\times10^{13}$"]))
        axis.set_minor_formatter(NullFormatter())
    ax.set_xlabel(r"Measured $p$ (cm$^{-2}$)")
    ax.set_ylabel(r"Model $p$ (cm$^{-2}$)")
    h = [Line2D([], [], marker="s", ls="", color="0.6", ms=3.6, label="(1) even cap Mg"),
         Line2D([], [], marker="D", ls="", color=F.C["orange"], ms=3.6, label="(2) measured cap Mg"),
         Line2D([], [], marker="o", ls="", color=F.C["ecr"], ms=3.6, label="(3)-(4) Mg level lowered by the field"),
         Line2D([], [], marker="^", ls="", color="k", ms=3.6, label="no Mg (references)")]
    ax.legend(handles=h, loc="upper left", frameon=False, borderaxespad=0.3, handletextpad=0.3)
    F.save(fig, "figS1")


def figS2():
    """Light-hole share from the six-band calculation."""
    fig, ax = plt.subplots(figsize=(3.25, 2.05))
    for n, lab, tr in (("Zheng B", "B", "I"), ("Zheng C", "C", "I"), ("Zheng D", "D", "U"), ("Zheng E / Ng", "E", "F"),
                       ("Patelli 860C", "P3", "M"), ("Shao A", "S", "M")):
        d = SH[n]
        mark(ax, d["p"] / 1e13, 100 * d["light_share"], tr, ms=4.5)
        ax.text(d["p"] / 1e13 + 0.03, 100 * d["light_share"] + 0.8, lab, fontsize=TXT + 0.4)
    ax.set_xlabel(r"Hole density $p$ ($10^{13}$ cm$^{-2}$)")
    ax.set_ylabel("Light-hole share (%)")
    ax.set_xlim(0, 1.5)
    ax.set_ylim(-1, 15)
    F.save(fig, "figS2")


def figS7():
    """Thick spacer, no Mg in the barrier: calculated hole density."""
    fig, ax = plt.subplots(figsize=(2.27, 1.85))
    sd = load("spacer_design.json")
    cols = {0.20: "#56B4E9", 0.25: "#0072B2", 0.30: "#009E73", 0.35: "#E69F00"}
    for x in (0.20, 0.25, 0.30, 0.35):
        rows = [r for r in sd["grid"] if abs(r["x"] - x) < 1e-6]
        tt, pp = [r["t_bar"] for r in rows], [r["p2DHG"] for r in rows]
        ax.plot(tt, pp, "-o", color=cols[x], ms=2.4, lw=0.9)
        ax.text(tt[0] - 0.8, pp[0], "%.2f" % x, fontsize=TXT - 0.6, color=cols[x], ha="right", va="center")
    ax.text(12.6, 1.6e13, "Al fraction", fontsize=TXT - 0.6, ha="left", va="center")
    ref = sd["refs"]
    ax.plot(20.0, ref["Chowdhury IEDM 2020"]["p2DHG"], "*", color="k", ms=6, zorder=3)
    ax.text(21.5, ref["Chowdhury IEDM 2020"]["p2DHG"] * 0.78, "Chowdhury\net al.", fontsize=TXT - 0.6, va="top")
    ax.set_yscale("log")
    ax.set_xlim(8, 48)
    ax.set_ylim(3e11, 2.5e13)
    ax.set_xlabel("Barrier thickness (nm)")
    ax.set_ylabel(r"$p$ (cm$^{-2}$)")
    F.save(fig, "figS7")


def scale(ax):
    """temperature at which the poorer samples of a material turn against the temperature at which its best samples have warmed up (results/turning.json)"""
    t = load("turning.json")["scale of the turning temperature"]
    a, b, T = t["best curve, risen to 1.5 times"]["T_K"], t["first curve above g_c, risen to 1.5 times"]["T_K"], t["turning temperature at 0.3, 0.5, 0.7 g_c"]
    ax.plot([4, 500], [4, 500], color="0.6", lw=0.8, ls="--", gid="back")
    for n, lab, col, x_, y_, ha in (("MoSe2, holes", "MoSe$_2$, holes", "#D55E00", 14, 6.0, "left"), ("WSe2", "WSe$_2$", "#009E73", 37, 17, "left"), ("GaN", "GaN", "k", 70, 118, "right"),
                                    ("MoS2, two layers", "MoS$_2$, 2 layers", "#56B4E9", 82, 32, "left"), ("ReS2", "ReS$_2$", "0.35", 200, 82, "left"), ("MoS2, one layer", "MoS$_2$, 1 layer", "#0072B2", 200, 290, "right")):
        lo = load("hall_near_mg.json")["gas on bulk AlN"]["R has risen 1.25, 1.5, 2 times at (K)"][1] if n == "GaN" else a[n]     # third GaN gas without Mg
        ax.plot([lo, max(a[n], b[n])], [T[n][1]] * 2, color=col, lw=0.9)
        ax.plot([a[n]] * 2, [T[n][2], T[n][0]], color=col, lw=0.9)
        ax.plot(a[n], T[n][1], "o", color=col, ms=3.0, mew=0)
        ax.text(x_, y_, lab, color=col, fontsize=8, ha=ha, va="center")
    m = t["best curves of MoSe2, 46 and 50 in g"]                                                      # electrons, only a lower bound
    x, y = m["risen to 1.5 times (K)"]["electrons"], m["electrons at half g_c turn at or above (K)"]
    ax.annotate("", (x, 1.75 * y), (x, y), arrowprops=dict(arrowstyle="-|>", color="#D55E00", lw=0.9, mutation_scale=6, shrinkA=0, shrinkB=0))
    ax.plot(x, y, "o", mfc="w", mec="#D55E00", mew=0.9, ms=3.2)
    ax.text(4.8, 50, "MoSe$_2$,\nelectrons", color="#D55E00", fontsize=8, ha="left", va="center", linespacing=1.0)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(4, 1000)
    ax.set_ylim(4, 500)
    for x in (ax.xaxis, ax.yaxis):
        x.set_major_locator(FixedLocator([10, 100]))
        x.set_major_formatter(FixedFormatter(["10", "100"]))
        x.set_minor_formatter(NullFormatter())
    ax.set_xlabel("Best samples warm up (K)")
    ax.set_ylabel("Poorer samples turn (K)", labelpad=0)


def heat_needed(a):
    """heat part that seven gases measured both cold and warm would need, without (open) and with the loss in the cold (filled)"""
    # heat part that seven gases measured both cold and warm seem to need, without and with the loss (results/clean_heat.json, mooij)
    q = load("clean_heat.json")["mooij"]["heat needed by seven gases without a loss, with k = 0.77, with k = 0.82"]
    g = {n: v["g"] for n, v in load("spacer_series.json")["data"]["lowest resistance"].items()}
    a.axhspan(0.8, 1.2, color="0.88", lw=0, gid="back")
    a.axhline(1, color="0.5", lw=0.8, gid="back")
    for n in ("P1", "P2", "P3", "P4", "D", "E", "X1"):
        a.plot(g[n], q[n][0], "o", mfc="white", mec="#D55E00", mew=0.9, ms=3.6)
        a.plot(g[n], q[n][2], "o", color="#0072B2", ms=3.9, mew=0)
    a.text(0.5, 1.42, "with the loss", color="#0072B2", fontsize=8, ha="left", va="center")
    a.text(0.5, 0.08, "without the loss", color="#D55E00", fontsize=8, ha="left", va="center")
    a.set_xlim(0.4, 2.6)
    a.set_ylim(-0.05, 1.6)
    a.set_xticks([1, 2])
    a.set_yticks([0, 0.5, 1, 1.5])
    a.set_yticklabels(["0", "0.5", "1", "1.5"])
    a.set_xlabel("Largest conductance $g$")
    a.set_ylabel("Heat part needed,\nover clean gases", labelpad=1)


def figS9():
    """what heat does: (a) scattering that heat adds to three clean gases and to holes in bulk GaN (data/gan_heat_curves.json, gan_bulk_mobility.json); (b) resistance that heat adds to seven dense gases without Mg against their cold resistance at three temperatures (results/clean_heat.json, dense), lines: A(T) (1 + R0 / R*) with one R* (results/new_platforms.json, strength);
    (c) strength of the heat part in every gas alone, 1 = as in the clean gases, against the mobility of the cold gas; line, f0 (1 + mu* / mu0) for the dense gases (the same file)"""
    d, q = load("clean_heat.json")["dense"], load("new_platforms.json")["strength"]
    fig, (c0, a, b) = plt.subplots(1, 3, figsize=(7.1, 1.9), gridspec_kw={"wspace": 0.36})
    heat_part(c0)
    x, A = np.array([0, 10.6]), dict(zip((60, 100, 150, 200, 260, 300), q["A (kohm) at 60, 100, 150, 200, 260, 300 K, over the clean heat part of the low density gases"][0]))
    for T, col, y in ((300, "#D55E00", 10.9), (200, "#E69F00", 5.4), (100, "#0072B2", 0.45)):
        v = np.array(d["%d K" % T]["points"]) / 1e3
        a.plot(x, A[T] * (1 + x / q["R* (kohm)"]), "-", color=col, lw=1.0, gid="back")
        a.plot(v[:, 0], v[:, 1], "o", color=col, ms=3.4, mew=0)
        a.text(10.2, {300: 11.2, 200: 4.6, 100: 1.25}[T], "%d K" % T, fontsize=8.5, ha="right", va="center", color=col)
    a.set_xlim(0, 10.8)
    a.set_ylim(0, 16.5)
    a.set_xticks([0, 5, 10])
    a.set_yticks([0, 5, 10, 15])
    a.set_xlabel(r"Resistance when cold (k$\Omega$)")
    a.set_ylabel(r"Added by heat (k$\Omega$)", labelpad=2)
    f0, m = q["order of 28 gases, f0 (1 + mu* / mu0) above 1.46e13, one strength below"]["fitted"][:2]
    t = np.geomspace(9, 1000, 100)
    b.axhline(1, color="0.6", lw=0.7, ls=(0, (4, 3)), gid="back")
    b.plot(t, f0 * (1 + m / t), "-", color="#0072B2", lw=1.0, gid="back")
    for n, v in q["gases"].items():
        de = v["p (1e13)"] > 1.46
        col = "#0072B2" if de else "#D55E00"
        b.errorbar([v["cold mobility (cm2/Vs)"]], [v["strength of the heat part"]], yerr=[v["error"]], fmt="o", color=col, mec=col, mfc=col if de else "w", ms=3.4, mew=0.9, lw=0.8)
    y = load("new_gases.json")
    for n in ("without AlN", "with AlN"):                     # two gases read after the line was fitted, mean of two methods, range of k as error
        v = [y["%s, %s" % (n, m)] for m in ("Hall", "TLM")]
        f = np.mean([q_["strength of heat, k = 0.82 (0.48, 1.16)"] for q_ in v], 0)
        b.errorbar([np.mean([q_["cold mobility (cm2/Vs)"] for q_ in v])], [f[0]], yerr=[[f[0] - f[1]], [f[2] - f[0]]], fmt="s", color="#009E73", mec="#009E73", ms=3.8, mew=0.9, lw=0.8, zorder=5)
    b.text(1100, 2.8, "Y1, Y2", fontsize=8.5, va="center", ha="right", color="#009E73")
    b.set_xscale("log")
    b.set_xlim(7.5, 1300)
    b.set_ylim(0, 4.3)
    b.set_xticks([10, 100, 1000])
    b.set_xticklabels(["10", "100", "1000"])
    b.set_yticks([0, 1, 2, 3, 4])
    b.set_xlabel("Mobility of the cold gas (cm$^2$/Vs)")
    b.set_ylabel("Strength of heat", labelpad=2)
    b.text(1100, 3.9, "many holes", fontsize=8.5, va="center", ha="right", color="#0072B2")
    b.text(1100, 3.35, "few holes", fontsize=8.5, va="center", ha="right", color="#D55E00")
    for z, lab in ((c0, "(a)"), (a, "(b)"), (b, "(c)")):
        F.label(z, lab, x=-0.2)
    F.save(fig, "figS9", F.WIDE)


def heat_part(b):
    """scattering that heat adds to the three clean gases of Yu et al. (2024), 1/mobility above that at 10 K, 1/mobility of holes in lightly doped bulk GaN (Horita et al. 2017)"""
    import run_clean_heat as ch
    d = np.array(ch.js("gan_bulk_mobility.json")["samples"]["Mg 6.5e16 cm^-3"])
    k = d[:, 0] < 330
    b.plot(d[k, 0], 1e3 / d[k, 1], "-", color="0.35", lw=1.1)
    for i, (m, c) in enumerate((("s", "#0072B2"), ("o", "#D55E00"), ("^", "#009E73"))):
        b.plot(ch.TY, 1e3 * ch.ADD[i], m, color=c, ms={"^": 3.6}.get(m, 3.0), mew=0, zorder=3)
    b.text(18, 35, "three clean\nGaN gases", fontsize=8.5, color="0.15", ha="left", va="center", linespacing=1.05)
    b.text(303, 8.5, "bulk GaN", fontsize=8.5, color="0.35", ha="right", va="center")
    b.set_xlim(0, 312)
    b.set_ylim(-2, 43)
    b.set_xticks([0, 100, 200, 300])
    b.set_yticks([0, 20, 40])
    b.set_xlabel("Temperature (K)")
    b.set_ylabel("Scattering that\nheat adds", labelpad=1)


def materials(a):
    """temperature of the lowest resistance against g in single samples of other materials whose g is changed with a gate (results/turning.json)"""
    t = load("turning.json")
    two, more = t["two more one-layer MoS2 samples"]["best temperature, range of g"], t["one sample each of ReS2 and WS2 with a gate"]
    m1, m2 = {q[0]: q for q in two["M1"]}, {q[0]: q for q in two["M2"]}
    mo = [(np.mean([(q[k][1] + q[k][2]) / 2 for q in (m1, m2) if k in q]), k) for k in (220, 180, 150, 120)] + [(m1[90][2], 90), (m1[20][1], 20)]
    ser = {"WSe$_2$": ([(v["g"], v["T_K"]) for v in t["one WSe2 sample with a gate"] if 0.05 < v["g"] < 0.65], "#009E73"),
           "WS$_2$": ([(v["g"], np.sqrt(np.prod(v["within the reading error"]))) for v in more["WS2"] if v["g"] < 0.9 and v["limit"] != "warmest"], "#CC79A7"),
           "MoS$_2$": (mo, "#0072B2"),
           "MoSe$_2$": ([(v["g"], v["T_K"]) for v in t["electrons and holes of one MoSe2 sample"]["holes"] if v["g"] < 2.5], "#D55E00"),
           "ReS$_2$": ([(v["g"], v["T_K"]) for v in more["ReS2"] if v["limit"] != "warmest"], "0.35")}
    for x, col in ser.values():
        x = np.array(sorted(x))
        a.plot(x[:, 0], x[:, 1], "o-", color=col, ms=2.4, mew=0, lw=0.9)
        a.errorbar(x[-1, 0], x[-1, 1], yerr=0.28 * x[-1, 1], uplims=True, fmt="none", color=col, lw=0.9, capsize=1.8)
    q = np.array([[v["largest g"], v["calculated (K)"]] for v in load("clean_heat.json")["mose2"]["holes"].values()])
    a.plot(q[:, 0], q[:, 1], "o", mfc="none", mec="0.2", mew=0.7, ms=3.2, zorder=4)
    for (n, (_, col)), x_, y_ in zip(ser.items(), (0.055, 0.12, 1.8, 2.75, 2.7), (30, 190, 33, 2.6, 190)):
        a.text(x_, y_, n, fontsize=8, color=col, ha="left", va="center")
    a.set_xscale("log")
    a.set_yscale("log")
    a.set_xlim(0.045, 9)
    a.set_ylim(1, 600)
    a.set_xticks([0.1, 1])
    a.set_xticklabels(["0.1", "1"])
    a.set_yticks([1, 10, 100])
    a.set_yticklabels(["1", "10", "100"])
    a.set_xlabel("Largest conductance $g$")
    a.set_ylabel("Temperature of\nlowest resistance (K)", labelpad=0)


def figS12():
    """Hall density of X2 to X5 (Zhang T. et al. 2025), with the thickness of their undoped layers"""
    fig, b = plt.subplots(figsize=(3.0, 1.85))
    x = json.load(open(os.path.join(F.ROOT, "data", "samples.json")))["Zhang T 2025"]
    for n, col, t in (("X2", "#D55E00", "0 nm"), ("X3", "#E69F00", "5 nm"), ("X4", "#0072B2", "10 nm"), ("X5", "#56B4E9", "15 nm")):
        v = np.array([[r[0], r[2]] for r in x[n]["T_R_p_mu"]])
        b.plot(v[:, 0], v[:, 1] / 1e13, "o-", color=col, ms=2.4, lw=0.8)
        b.text(206, v[-1, 1] / 1e13 + {"X2": 0.32, "X3": -0.28}.get(n, 0), t, color=col, fontsize=TXT, va="center")
    b.set_xlim(75, 240)
    b.set_xticks([100, 150, 200])
    b.set_ylim(0, 5.9)
    b.set_xlabel("Temperature (K)")
    b.set_ylabel(r"Hall density (10$^{13}$ cm$^{-2}$)", labelpad=2)
    F.save(fig, "figS12", 0.44 * F.WIDE)


def loss_of_each(a):
    """size of the loss in the cold of ten gases and of three clean ones (results/clean_loss.json, all settings) and of one poor gas without Mg (results/new_platforms.json, no_mg), each alone, with its error, in the order of their largest g; the common value and what the theory of a good metal expects (results/common_loss.json)"""
    d, low = load("common_loss.json"), load("spacer_series.json")["data"]["lowest resistance"]
    n = sorted(d["data"]["logarithm"]["loss c"], key=lambda q: low[q]["g"])
    e = d["errors"]["logarithm"]
    c, s = e["common value, weighted, and its error"]
    a.axhspan(c - s, c + s, color="#56B4E9", alpha=0.45, lw=0, gid="back")
    t = [d["theory"]["k from it"][q] for q in n]
    a.plot(range(10), t, "-", color="#D55E00", lw=1.2, gid="back")
    a.errorbar(range(10), [d["data"]["logarithm"]["loss c"][q] for q in n], yerr=[e["error of single gases (half of 16 to 84 %)"][q] for q in n], fmt="o", color="k", ms=3.4, mew=0, lw=0.9)
    m = load("clean_loss.json")["own"]["k over all"]
    a.errorbar([11.9], [m[1]], yerr=[[m[1] - m[0]], [m[2] - m[1]]], fmt="o", mfc="w", mec="k", color="k", ms=4.2, mew=0.9, lw=0.9)
    q = load("new_platforms.json")["no_mg"]["fits within 0.5 %"]["k, lowest, middle, highest"]              # GaN/AlN with Si and O, g = 2.6
    a.errorbar([10.5], [q[1]], yerr=[[q[1] - q[0]], [q[2] - q[1]]], fmt="o", mfc="w", mec="k", color="k", ms=4.2, mew=0.9, lw=0.9)
    a.axhline(0, color="0.6", lw=0.6, ls=(0, (4, 3)), gid="back")
    a.text(12.6, 1.32, "theory", fontsize=TXT, color="#D55E00", ha="right", va="center")
    a.text(-0.3, 0.55, "one loss for all", fontsize=TXT, color="#0072B2", ha="left", va="center")
    a.text(4.6, 1.68, "each gas alone", fontsize=TXT, color="k", ha="center", va="center")
    a.set_xlim(-0.6, 12.8)
    a.set_ylim(-1.0, 1.95)
    a.set_yticks([-1, -0.5, 0, 0.5, 1, 1.5])
    a.set_xticks([*range(10), 11.2])
    a.set_xticklabels([*n, "no Mg"])
    a.tick_params(axis="x", length=0)
    a.set_xlabel("Gas, in the order of its conductance")
    a.set_ylabel("Size of the loss $k$")


def figS16():
    """(a) loss of each gas (loss_of_each); (b) temperature of the lowest resistance against g in single samples of other materials (materials)"""
    fig, (a, c) = plt.subplots(1, 2, figsize=(7.1, 1.84), gridspec_kw={"wspace": 0.27, "width_ratios": [1.35, 1.0]})
    loss_of_each(a)
    materials(c)
    F.label(a, "(a)", x=-0.125)
    F.label(c, "(b)", x=-0.19)
    F.save(fig, "figS16", F.WIDE)


def figS17():
    """Two checks of the data. (a) Holes counted with the Hall effect over the Mg atoms in the barrier (B to E). (b) Holes in the four pieces of one wafer, as grown (much hydrogen) and heated (little)."""
    fig, (a, b) = plt.subplots(1, 2, figsize=(3.4, 2.28), gridspec_kw={"wspace": 0.42})
    holes_per_mg(a)
    hydrogen(b)
    F.label(a, "(a)", x=-0.3)
    F.label(b, "(b)", x=-0.26)
    F.save(fig, "figS17", F.COLUMN)


def fig_spin():
    """How collisions turn the spin of a hole. (a) Share of its spin that a hole loses per collision, against the number of holes (results/spin_tests.json, spin_mixing.json). (b) g of P2 and P3 without the heat part, and the theory
    with and without this turning (results/spin_theory.json, fit of the six gases)."""
    import run_microscopic as rm
    import run_spin_theory as st
    fig, (a, b) = plt.subplots(1, 2, figsize=(3.4, 1.8), gridspec_kw={"wspace": 0.42})
    d = load("spin_tests.json")["well"]["against density (1e13)"]
    p = np.array([float(k) for k in d])
    v = np.array([d[k][:3] for k in d])
    x = np.geomspace(0.1, 5, 200)
    a.plot(x, 100 * PchipInterpolator(np.log(p), v[:, 1])(np.log(x)), "-", color="0.25", lw=1.1)
    a.plot(x, 100 * PchipInterpolator(np.log(p), v[:, 0])(np.log(x)), "--", color="0.5", lw=0.9)
    tr = {lab: t for _, lab, t in SAMPLES}
    for n in rm.MET:
        mark(a, rm.PDEN[n] * 1e-13, 100 * st.W[n][1], tr[n], ms=3, zorder=3)
    a.text(0.92, 9.6, "P1 to P4", fontsize=8, ha="left", va="center")
    a.text(1.42, 4.0, "D, E", fontsize=8, ha="left", va="center")
    a.text(0.62, 18.5, "in the\nplane", fontsize=8, ha="left", va="center", color="0.2", linespacing=1.0)
    a.text(0.35, 2.75, "along\nthe axis", fontsize=8, ha="center", va="center", color="0.4", linespacing=1.0)
    a.set_xscale("log")
    a.set_xlim(0.1, 6)
    a.set_ylim(0, 23)
    a.set_yticks([0, 5, 10, 15, 20])
    a.set_xticks([0.2, 1, 5])
    a.set_xticklabels(["0.2", "1", "5"])
    a.xaxis.set_minor_formatter(NullFormatter())
    a.set_xlabel(r"Holes (10$^{13}$ cm$^{-2}$)")
    a.set_ylabel("Spin lost per collision (%)")
    spin_curves(b)
    F.label(a, "(a)", x=-0.26)
    F.label(b, "(b)", x=-0.28)
    F.save(fig, "fig_spin", F.COLUMN)


def spin_curves(b, ms=3, size=8.5, lw=0.9):
    """g of P2 and P3 without heat, and the theory with (full) and without (dashed) spins that turn in collisions"""
    import run_clean_heat as ch
    import run_microscopic as rm
    import run_spin_theory as st
    tr = {lab: t for _, lab, t in SAMPLES}
    f, (_, low) = load("spin_theory.json"), st.curves()
    T = np.geomspace(4.2, 58, 40)
    for n in ("P2", "P3"):
        t, r = low[n].T
        cold = (t < 12) & (n == "P3")
        g = ch.H / (r - ch.resistance(ch.PD[n], t))
        for lab, ls in (("six gases, no link", (0, (2.5, 1.5))), ("six gases, computed", "-")):
            q = f[lab]
            b.plot(T, [st.g_theory(u, rm.EF[n], q["g_D"][n], q["F"], st.spin_rates(n, q["g_D"][n]) if q["m"] else np.zeros(3))[0] for u in T], ls=ls, color="0.25", lw=lw, zorder=1)
        mark(b, t[~cold], g[~cold], tr[n], ms=ms, zorder=3)
        b.plot(t[cold], g[cold], "o", color=COL[tr[n]], mfc="white", ms=ms, mew=1.0, zorder=3)
    b.text(23, 2.42, "P3", fontsize=size, ha="center", va="center")
    b.text(23, 1.44, "P2", fontsize=size, ha="center", va="center")
    b.set_xscale("log")
    b.set_xlim(3.6, 70)
    b.set_ylim(1.3, 2.55)
    b.set_yticks([1.4, 1.6, 1.8, 2.0, 2.2, 2.4])
    b.set_xticks([5, 10, 50])
    b.set_xticklabels(["5", "10", "50"])
    b.xaxis.set_minor_formatter(NullFormatter())
    b.set_xlabel("Temperature (K)")
    b.set_ylabel("$g$ without heat")


def fig_spin_slide():
    """panel (b) of fig_spin alone, larger, for the slides"""
    fig, b = plt.subplots(figsize=(3.3, 2.5))
    spin_curves(b, ms=4.2, size=10, lw=1.2)
    b.text(8.2, 1.85, "full line: spins turn\ndashed: they do not", fontsize=9, ha="left", va="center", color="0.25", linespacing=1.2)
    F.save(fig, "fig_spin_slide", 3.3)


def holes_per_mg(a, size=8.0, ms=3.2, lw=1.0):
    d, mg = load("hall_patches.json")["Hall_density_cm2"], {n: S[k]["nMg_bar"] for n, k in (("B", "Zheng B"), ("C", "Zheng C"), ("D", "Zheng D"), ("E", "Zheng E / Ng"))}
    a.axhspan(1, 2, color="0.92", lw=0, gid="back")
    a.axhline(1, color="0.35", lw=0.8 * lw, gid="back")
    a.text(75, 1.62, "more holes than\nMg atoms", fontsize=size, ha="center", va="center", color="0.25", linespacing=1.05)
    for n, co in (("B", "#D55E00"), ("C", "#D55E00"), ("D", "#E69F00"), ("E", "#0072B2")):
        t = sorted((float(q), v / mg[n]) for q, v in d[n].items())
        a.plot(*zip(*t), "o-", color=co, ms=ms, lw=lw, mew=0)
        if n == "C":
            a.text(t[0][0] + 1, t[0][1] + 0.095, n, fontsize=size + 0.5, ha="center", va="center", color=co)
        else:
            a.text(t[0][0] - 5, t[0][1] - 0.05 * (n == "D"), n, fontsize=size + 0.5, ha="right", va="center_baseline", color=co)
    a.set_xlim(0, 150)
    a.set_ylim(0.6, 1.8)
    a.set_xticks([0, 50, 100])
    a.set_yticks([0.6, 0.8, 1.0, 1.2, 1.4, 1.6, 1.8])
    a.set_xlabel("Temperature (K)")
    a.set_ylabel("Holes per Mg atom")


def hydrogen(b, size=8.0, lw=1.1):
    t = json.load(open(os.path.join(F.ROOT, "data", "gan_anneal_patelli2026.json")))["tables"]
    for n, co in (("P2", "#0072B2"), ("P3", "#0072B2"), ("P4", "#0072B2"), ("P1", "#D55E00")):
        v = np.array(sorted((r[0], r[3] * 1e-18) for r in t[n] if r[3] and 20 <= r[0] <= 500))
        g = np.arange(24, 500.1, 12.0)
        y = np.array([np.median(v[np.abs(v[:, 0] - q) < 9, 1]) if (np.abs(v[:, 0] - q) < 9).any() else np.nan for q in g])
        k = np.isfinite(y)
        b.plot(g[k], y[k], color=co, lw=lw)
    b.text(300, 2.75, "heated,\nlittle hydrogen", fontsize=size, ha="right", va="center", color="#0072B2", linespacing=1.05)
    b.text(490, 0.43, "as grown,\nmuch hydrogen", fontsize=size, ha="right", va="center", color="#D55E00", linespacing=1.05)
    b.set_xlim(0, 510)
    b.set_ylim(0, 4)
    b.set_xticks([0, 200, 400])
    b.set_yticks([0, 1, 2, 3, 4])
    b.set_xlabel("Temperature (K)")
    b.set_ylabel("Holes ($10^{13}$ cm$^{-2}$)", labelpad=3)


def figS8():
    """Holes of C that repel each other above random Mg (run_phase_breaking.py), with the known centres only and with the disorder made strong enough to give the measured g at 100 K:
    (a) share of unpaired spins, (b) g on cooling, with the measured g. Bands: both ways to put in the thickness of the gas and dampings of 0.05 to 1 k_B T."""
    d = load("phase_breaking.json")
    T = np.array(d["T_K"])
    fig, (a, b) = plt.subplots(1, 2, figsize=(4.0, 2.1), gridspec_kw={"wspace": 0.46})
    for w, col in (("extra", "#D55E00"), ("known", "#0072B2")):
        rows = [d["main, %s, free" % w], d["main, %s, pair, free" % w]]
        u = 100 * np.array([r["unpaired"] for r in rows])
        g = np.concatenate([np.array(r["g (T, damping)"]).T for r in rows])
        for x, y in ((a, u), (b, g)):
            x.fill_between(T, y.min(0), y.max(0), color=col, alpha=0.3, lw=0)
            x.plot(T, y.mean(0) if x is a else np.exp(np.log(y).mean(0)), "-", color=col, lw=1.0)
    r = np.array(json.load(open(os.path.join(F.ROOT, "data", "zhang2026_fig3b_RT_digitized.json")))["C"])
    r = r[(r[:, 0] <= 100) & (r[:, 0] >= 20)]
    b.plot(r[:, 0], H_E2 / r[:, 1], "o-", color="k", ms=2.4, mew=0, lw=0.8)
    a.set_ylim(-3, 100)
    a.set_ylabel("Unpaired spins (%)")
    a.text(102, 90, "extra disorder", color="#D55E00", fontsize=TXT, va="center", ha="right")
    a.text(102, 70, "known causes", color="#0072B2", fontsize=TXT, va="center", ha="right")
    b.set_yscale("log")
    b.set_ylim(0.012, 10)
    b.set_yticks([0.1, 1])
    b.set_yticklabels(["0.1", "1"])
    b.set_ylabel("Conductance $g$")
    b.text(102, 6.2, "known causes", color="#0072B2", fontsize=TXT, va="center", ha="right")
    b.text(102, 0.062, "extra disorder", color="#D55E00", fontsize=TXT, va="center", ha="right")
    b.text(102, 0.026, "measured", fontsize=TXT, va="center", ha="right")
    for x in (a, b):
        x.set_xlabel("Temperature (K)")
        x.set_xlim(0, 108)
    F.label(a, "(a)", x=-0.24, y=1.05)
    F.label(b, "(b)", x=-0.24, y=1.05)
    F.save(fig, "figS8", 0.56 * F.WIDE)


def figS5():
    """Anneal series of Patelli et al.: Hall mobility against hole density, with the slopes
    expected for neutral Mg, alloy disorder and interface roughness."""
    an = load("anneal_scaling.json")
    fig, ax = plt.subplots(figsize=(2.27, 1.85))
    labs = ["P1", "P2", "P3", "P4"]
    for T, c, mk in (("24K", F.C["ecr"], "o"), ("80K", F.C["bulk"], "s")):
        p = np.array(an[T]["p_cm2"]) / 1e12
        mu = np.array(an[T]["mu"])
        ax.plot(p, mu, mk, color=c, ms=3.2)
        pp = np.linspace(6.0, 9.6, 50)
        k = an[T]["k"]
        a0 = np.exp(np.mean(np.log(mu)) - k * np.mean(np.log(p)))
        ax.plot(pp, a0 * pp ** k, "-", color=c, lw=0.8)
        if T == "24K":
            for x_, y_, l_ in zip(p, mu, labs):
                below = l_ in ("P2", "P4")
                ax.text(x_, y_ + (-4.0 if below else 3.0), l_, fontsize=TXT - 0.6, ha="center",
                        va="top" if below else "bottom")
    ax.text(9.55, 64.0, "24 K", color=F.C["ecr"], fontsize=TXT - 0.6, ha="right", va="bottom")
    ax.text(9.55, 47.5, "80 K", color=F.C["bulk"], fontsize=TXT - 0.6, ha="right", va="top")
    sc = load("scaling_p.json")["k"]
    pp = np.linspace(6.0, 9.6, 50)
    kn = 0.5 * (sc["neutral hydrogenic 0.29 nm"] + sc["neutral from E_A 0.41 nm"])
    for amp, kk, ls, col, lab, yl in ((76.0, kn, (0, (1, 1.2)), "#009E73", "neutral Mg", 82),
                                     (46.0, sc["alloy"], (0, (5, 1.5, 1, 1.5)), "#E69F00", "alloy", 24),
                                     (40.0, an["k_roughness"], (0, (3, 1.5)), "0.4", "roughness", 11)):
        ax.plot(pp, amp * (pp / 6.0) ** kk, ls=ls, color=col, lw=0.9)   # reference slopes only; heights arbitrary
        ax.text(6.08, yl, lab, fontsize=TXT - 0.6, color=col if col != "0.4" else "0.3", ha="left", va="bottom")
    ax.set_xlabel(r"Hole density $p$ ($10^{12}$ cm$^{-2}$)")
    ax.set_ylabel(r"Hall mobility (cm$^2$/Vs)")
    ax.set_xlim(6.0, 9.6)
    ax.set_ylim(8, 100)
    F.save(fig, "figS5")


def figS6():
    """Single-field Hall density against the light/heavy mobility ratio, sample E."""
    fig, ax = plt.subplots(figsize=(2.27, 1.85))
    r = np.logspace(-1, 2.3, 400)
    ov = load("overlap_sixband.json")
    for name, ls in (("Zheng E / Ng", "-"), ("Zheng D", (0, (3, 1.5)))):
        f = ov[name]["n_light"] / (ov[name]["n_light"] + ov[name]["n_heavy"])
        ax.plot(r, (1 - f + f * r) ** 2 / (1 - f + f * r ** 2), ls=ls, color="k", lw=0.9,
                label="%s" % ("D" if name == "Zheng D" else "E"))
    lo = (12.0 / 13.0) / 1.3                            # p_Hall / (1.3 n_Mg,Br) for E, SIMS error 30 %
    ax.axhspan(lo, 1.02, color="#CFE6C8", lw=0, zorder=0)
    ax.text(0.13, 0.76, "allowed by data", fontsize=TXT - 0.6, color="0.25", va="bottom", ha="left")
    rs = ov["Zheng E / Ng"]["mu_light_over_heavy_short_range_with_interband"]
    ax.axvline(rs, color="#009E73", lw=0.8, ls=":")
    ax.text(rs * 1.2, 0.80, "calculated", fontsize=TXT - 0.6, color="0.2", va="center")
    ax.set_xscale("log")
    ax.set_xlim(0.1, 200)
    ax.set_ylim(0.15, 1.05)
    ax.xaxis.set_major_locator(FixedLocator([1, 10, 100]))
    ax.xaxis.set_major_formatter(FixedFormatter(["1", "10", "100"]))
    ax.set_xlabel("Light / heavy mobility")
    ax.set_ylabel("Hall / true density")
    ax.legend(loc="lower left", frameon=False, handlelength=1.6)
    F.save(fig, "figS6")


def figS3():
    """Scaling collapse of the low-temperature R(T) curves (results/scaling_fit.json, run_scaling_theory.py)."""
    sf = load("scaling_fit.json")["best"]
    zv, rc = sf["z_nu"], sf["R_c_ohm"]
    rt = S["Patelli_SI_tables"]
    dz = json.load(open(os.path.join(F.ROOT, "data", "zhang2026_fig3b_RT_digitized.json")))
    cur = {k: np.array(dz[k]) for k in ("B", "C", "D", "E")}
    for lab, key in (("P1", "pristine"), ("P2", "780C"), ("P3", "860C"), ("P4", "900C")):
        cur[lab] = np.array(rt[key])
    win = {k: (20, 70) for k in ("B", "C", "D", "E")}
    win.update({k: (0, 56) for k in ("P1", "P2", "P3", "P4")})
    tr = {lab: t for _, lab, t in SAMPLES}
    fig, ax = plt.subplots(figsize=(2.6, 2.0))
    x = np.geomspace(0.05, 60, 200)
    ax.plot(x, np.exp(x ** (-1 / zv)), "-", color="0.4", lw=0.7, zorder=1)
    ax.plot(x, np.exp(-x ** (-1 / zv)), "-", color="0.4", lw=0.7, zorder=1)
    ax.axhline(1.0, color="0.6", lw=0.5, ls="--", zorder=0)
    for lab, a in cur.items():
        A = sf["A"][lab]
        if lab == "P2":
            continue
        m = (a[:, 0] >= win[lab][0]) & (a[:, 0] <= win[lab][1])
        T0 = abs(A) ** zv
        mark(ax, a[m, 0] / T0, a[m, 1] / rc, tr[lab], ms=2.8, zorder=2)
        if lab in ("B", "C", "D"):
            off = {"B": (-6, -5), "C": (-6, 3), "D": (-4, 7)}[lab]
            ax.annotate(lab, xy=(a[m, 0][0] / T0, a[m, 1][0] / rc), xytext=off, textcoords="offset points",
                        fontsize=TXT, va="top" if lab == "B" else "bottom", ha="right")
    ax.text(30, 0.6, "P1, P3, P4, E", fontsize=TXT, ha="right", va="top")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(0.05, 60)
    ax.set_ylim(0.3, 300)
    ax.set_xlabel(r"$T/T_0$")
    ax.set_ylabel(r"$R_{\rm sh}/R_c$")
    F.save(fig, "figS3")


def fig_two_effects():
    """interference and interaction for E, each alone and both (Fig. S2(c) up to version 1.70.0), for the lesson"""
    import run_full_interaction as rf
    ft, cur = load("flat_line_test.json"), low_t_curves(120.0, 80.0)
    fig, c = plt.subplots(figsize=(3.0, 2.4))
    th = ft["theory"]["theory, t integral"]
    gd, Fv, al = th["g_D"]["E"], th["F"], th["alpha_meV_nm"]
    T = np.linspace(18.0, 72.0, 40)
    g = lambda **k: H_E2 / rf.model_R("E", T, gd, Fv, al, **k)  # noqa: E731
    c.axhline(gd, color="0.5", lw=0.6, ls="--")
    c.text(20, gd + 0.04, "neither", fontsize=TXT, va="bottom")
    c.plot(T, g(mode="full", wl=False), "-", color=COL["M"], lw=0.9, label="interaction only")
    c.plot(T, g(mode="full"), "-", color="k", lw=1.0, label="both")
    c.plot(T, g(mode="none"), "-", color=COL["I"], lw=0.9, label="interference only")
    arr, tr = cur["E"]
    arr = arr[arr[:, 0] <= 70]
    mark(c, arr[:, 0], H_E2 / arr[:, 1], tr, ms=3.4, zorder=3)
    c.set_xlim(10, 80)
    c.set_ylim(0.35, 3.4)
    c.set_xlabel("Temperature (K)")
    c.set_ylabel("$g$ of sample E")
    c.legend(loc="lower left", frameon=False, borderaxespad=0.2, labelspacing=0.25, handlelength=1.4)
    F.save(fig, "figS15", 3.0)


def figS4():
    """(a) The six gases above g = 1 with the theory (results/spin_theory.json); (b) B and C with
    their low-energy holes unable to move (results/mobility_edge.json); (c) four gases at 20 K, measured and in the two states calculated with exchange."""
    import run_clean_heat as ch
    import phonons
    import run_mobility_edge as me
    import run_microscopic as rm
    import run_spin_theory as st
    fig, (a, bb, c) = plt.subplots(1, 3, figsize=(7.0, 1.85), gridspec_kw={"wspace": 0.36})
    cur = low_t_curves(120.0, 80.0)
    # (a) the six gases above g = 1 with the theory and the computed spin rates (results/spin_theory.json); P3 is fitted from 16 K, its two colder readings are open
    th = load("spin_theory.json")["six gases, computed"]
    for i, lab in enumerate(["D", "P2", "P4", "E", "P1", "P3"]):
        arr, tr = cur[lab]
        arr = arr[arr[:, 0] <= (56 if lab[0] == "P" else 70)]
        up = 0.38 * i
        T = np.linspace(arr[0, 0], arr[-1, 0], 40)
        a.plot(T, [H_E2 / (H_E2 / st.g_theory(t, rm.EF[lab], th["g_D"][lab], th["F"], st.spin_rates(lab, th["g_D"][lab]))[0] + ch.resistance(ch.PD[lab], t)) + up for t in T], "-", color="0.2", lw=0.8, zorder=1)
        cold = (arr[:, 0] < 12) & (lab == "P3")
        mark(a, arr[~cold, 0], H_E2 / arr[~cold, 1] + up, tr, ms=3, zorder=2)
        a.plot(arr[cold, 0], H_E2 / arr[cold, 1] + up, "o", color=COL[tr], mfc="white", ms=2.8, mew=0.8, zorder=2)
        a.text(74, H_E2 / arr[-1, 1] + up, lab, fontsize=8, va="center", ha="left")
    a.set_xlim(0, 88)
    a.set_ylim(0.6, 4.35)
    a.set_xlabel("Temperature (K)")
    a.set_ylabel("$g$ (curves shifted)")
    F.label(a, "(a)", x=-0.24)
    fits = load("mobility_edge.json")["fits"]
    for lab, name in (("B", "Zheng B"), ("C", "Zheng C")):
        arr, tr = cur[lab]
        mark(bb, arr[:, 0], arr[:, 1] / 1e3, tr, ms=3.4, zorder=2)
        f = fits[name]
        T = np.linspace(17.0, 100.0, 60)
        y = me.model_R(T, f["EF_meV"], f["g_meas"], f["T_min_K"], f["klc_best"])[0] * H_E2 / 1e3 + np.array([phonons.resistance({"B": 2.9e12, "C": 4.7e12}[lab], t) for t in T]) / 1e3
        bb.plot(T[T >= 30], y[T >= 30], "-", color="0.25", lw=0.8)
        bb.plot(T[T <= 30], y[T <= 30], ls=(0, (2, 1.5)), color="0.25", lw=0.8)
        bb.text(120, arr[-1, 1] / 1e3 * {"B": 0.72, "C": 1.5}[lab], lab, fontsize=TXT + 0.4, va="center", ha="center")
    bb.set_yscale("log")
    bb.set_xlim(0, 135)
    bb.set_ylim(20, 3500)
    bb.set_xlabel("Temperature (K)")
    bb.set_ylabel(r"Sheet resistance (k$\Omega$)", labelpad=1)
    F.label(bb, "(b)", x=-0.24)
    # (c) the four gases at 20 K, measured and in the two states of the calculation with exchange (results/screened_exchange.json)
    ex, k20 = load("screened_exchange.json"), "g, damping 0.3 and 1 k_B T"
    for i, (lab, W) in enumerate((("C", "C:130"), ("B", "B:50"), ("D", "D, AlN below:160"), ("E", "E:185"))):
        for mode, x, col, name in (("stopped:0.5", -0.13, "#0072B2", "many holes stuck"), ("screened:0", 0.13, "0.6", "all holes move")):
            v = next(ex[k] for k in ("%s:%s:%d:%d" % (W, mode, L, n) for L, n in ((24, 6), (24, 4), (18, 6))) if k in ex)
            g = v[k20][v["T_K"].index(20.0)]
            e = v["error"][v["T_K"].index(20.0)]
            c.plot([i + x] * 2, [min(g) - e[int(np.argmin(g))], max(g) + e[int(np.argmax(g))]], "-", color=col, lw=5, solid_capstyle="butt", label=name if i == 0 else None)
        arr = cur[lab][0]
        c.plot(i, H_E2 / arr[np.argmin(np.abs(arr[:, 0] - 20.0)), 1], "o", color="k", ms=4, zorder=4, label="measured" if i == 0 else None)
    c.set_yscale("log")
    c.set_xlim(-0.6, 3.6)
    c.set_ylim(0.012, 40)
    c.set_xticks(range(4))
    c.set_xticklabels(["C", "B", "D", "E"])
    c.tick_params(axis="x", which="both", length=0)
    c.set_ylabel("$g$ at 20 K", labelpad=1)
    c.legend(loc="upper left", frameon=False, borderaxespad=0.2, labelspacing=0.25, handlelength=1.0)
    F.label(c, "(c)", x=-0.24)
    F.save(fig, "figS4", F.WIDE)


if __name__ == "__main__":
    fig1()
    fig2()
    fig3()
    fig_spin()
    fig_spin_slide()
    fig_neutral()
    fig_pairs()
    fig_two_effects()
    fig4()
    plt.rcParams.update(SM_FONT)
    figS1()
    figS2()
    figS3()
    figS4()
    figS5()
    figS6()
    figS7()
    figS8()
    figS9()
    figS10()
    figS12()
    figS16()
    figS17()
    bad = {n: F.CLASHES[n] for n in ("fig1", "fig2", "fig3", "fig4", "figS4", "figS8", "figS9", "figS10", "figS16", "figS17", "fig_spin", "fig_spin_slide")}
    json.dump(bad, open(os.path.join(R, "figure_clashes.json"), "w"), indent=1)
    print("clashes in the figures:", {n: v for n, v in bad.items() if v} or "none")
    print("figures written to", F.FIG)
