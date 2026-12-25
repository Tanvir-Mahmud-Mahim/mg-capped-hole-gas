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
    ax.set_ylim(0, 10)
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
    ax.text(x0, 0.1, "layers not to scale", fontsize=8, color="0.35", style="italic")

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
            if all(((xx - a) / 0.30) ** 2 + ((yy - b) / 0.42) ** 2 > 1.0 for a, b in placed):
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
    fig = plt.figure(figsize=(7.0, 2.75))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.95, 1.0], wspace=0.36, left=0.0, right=0.93, bottom=0.17, top=0.95)
    a = fig.add_subplot(gs[0])
    pos = a.get_position()
    aspect = (pos.height * 2.75 / 10.0) / (pos.width * 7.0 / 10.4)    # x-units per y-unit for equal inches
    counts = device(a, aspect)
    print("Fig. 1(a) symbol counts per 10 nm x 10 nm x 10 nm:", counts)
    a.text(0.0, 1.0, "(a)", transform=a.transAxes, fontsize=10, fontweight="bold", va="bottom")
    b = fig.add_subplot(gs[1])
    d = load("band_profile_E.json")
    z = np.array(d["z_nm"])
    ev = np.array(d["Ev_eV"])
    p = np.array(d["p_cm3"])
    na = np.array(d["Na_cm3"])
    ion = np.array(d["Na_ion_cm3"])
    tb = d["t_bar"]
    m = (z > -tb - 5) & (z < 15)
    b.axvspan(-tb, 0, color=C_BAR, lw=0)
    b.axvspan(0, 15, color=C_CAP, lw=0)
    b.plot(z[m], ev[m], color="k", lw=1.0)
    b.axhline(0, color="0.4", lw=0.6, ls="--")
    b.set_xlim(-tb - 5, 15)
    b.set_ylim(-2.4, 0.9)
    b.set_xlabel("Distance from the interface (nm)")
    b.set_ylabel("Energy of the valence band (eV)")
    b.text(-tb / 2, 0.68, "barrier", ha="center", fontsize=8)
    b.text(7.5, 0.68, "cap", ha="center", fontsize=8)
    b.text(-tb - 2.5, 0.68, "GaN", ha="center", fontsize=8)
    b2 = b.twinx()
    b2.fill_between(z[m], 0, p[m] / 1e19, color=C_HOLE, alpha=0.35, lw=0)
    b2.plot(z[m], na[m] / 1e19, color=C_MG0, lw=0.9)
    b2.plot(z[m], ion[m] / 1e19, color=C_MGM, lw=0.9, ls=(0, (2, 1.2)))
    b2.set_ylim(0, 11.5)
    b2.set_ylabel(r"Density ($10^{19}$ cm$^{-3}$)")
    b.tick_params(right=False)
    h = [Line2D([], [], color="k", lw=1.0, label="valence band"),
         Patch(color=C_HOLE, alpha=0.35, label="holes"),
         Line2D([], [], color=C_MG0, lw=0.9, label="all Mg"),
         Line2D([], [], color=C_MGM, lw=0.9, ls=(0, (2, 1.2)), label="charged Mg")]
    b.legend(handles=h, loc="center right", bbox_to_anchor=(1.0, 0.44), frameon=False, fontsize=8, labelspacing=0.25,
             handlelength=1.6, borderaxespad=0.3)
    F.label(b, "(b)", x=-0.27)
    F.save(fig, "fig1", F.WIDE)


# ---------------------------------------------------------------- Fig. 2
def density_map(a):
    """g against hole density, all gases"""
    a.axhspan(G_LO, G_HI, color="0.86", lw=0, zorder=0)
    a.axhline(1.0, color="0.45", lw=0.6, ls="--", zorder=0)
    off = {"B": (0.84, 1.0, "right"), "C": (0.95, 0.5, "center"), "D": (1.16, 1.0, "left"), "E": (1.18, 1.0, "left")}
    for name, lab, tr in SAMPLES:
        x_, y_ = S[name]["p2DHG"], g_of(name)
        mark(a, x_, y_, tr)
        if lab in off:
            fx, fy, ha = off[lab]
            a.text(x_ * fx, y_ * fy, lab, fontsize=8, va="center", ha=ha)
    a.annotate("P1 to P4", xy=(6.6e12, 1.9), xytext=(2.6e12, 3.6), fontsize=8, ha="center", va="center", arrowprops=dict(arrowstyle="-", color="0.4", lw=0.5, shrinkA=1, shrinkB=3))
    a.plot(1.3e13, H_E2 / S["Shao A"]["R_low"], "o", color="0.45", ms=5)
    a.text(1.3e13, 1.55 * H_E2 / S["Shao A"]["R_low"], "S", fontsize=8, va="center", ha="center")
    a.plot(S["Pardon 2026"]["p2DHG"], H_E2 / S["Pardon 2026"]["R_low"], "o", color="0.45", ms=5)
    a.text(S["Pardon 2026"]["p2DHG"] * 0.95, 1.55 * H_E2 / S["Pardon 2026"]["R_low"], "Pa", fontsize=8, va="center", ha="center")
    mark(a, S["Wu 2024"]["p2DHG"], H_E2 / S["Wu 2024"]["R_low"], "X")
    a.text(S["Wu 2024"]["p2DHG"] * 1.12, H_E2 / S["Wu 2024"]["R_low"], "W", fontsize=8, va="center")
    wa = S["Wang 2026"]                                   # newest gas, not used to build the model
    a.errorbar(wa["p2DHG"], H_E2 / wa["R_low"], xerr=[[wa["p2DHG"] - wa["p_range"][0]], [wa["p_range"][1] - wa["p2DHG"]]],
               fmt="none", ecolor="0.4", elinewidth=0.6, capsize=0, zorder=1)
    mark(a, wa["p2DHG"], H_E2 / wa["R_low"], "I")
    a.text(wa["p2DHG"] * 1.35, H_E2 / wa["R_low"], "Wa", fontsize=8, va="center", ha="left")
    for n in ("X1", "X2", "X3", "X4", "X5"):                # Zhang T. et al. 2025, down to 90 K
        T_, R_, p_, _ = np.array([[np.nan if u is None else u for u in r] for r in S["Zhang T 2025"][n]["T_R_p_mu"]]).T
        y_ = H_E2 / np.nanmin(R_)
        if n == "X1":
            mark(a, p_[0], y_, "U")
            a.text(p_[0], y_ * 0.55, n, fontsize=8, va="center", ha="center")
        else:
            a.plot(p_[0], y_, "o", color="0.45", ms=3.6)
    a.text(3.6e13, 3.9, "X2 to X4", fontsize=8, va="center", ha="center")
    for name, lab, dy in (("Chaudhuri A", "no Mg", 1.0), ("Chaudhuri B", "Mg 3 nm off", 1.0)):
        a.plot(S[name]["p2DHG"], g_of(name), "o", color="k", ms=4.5)
        a.text(S[name]["p2DHG"] * 0.85, g_of(name) * dy, lab, fontsize=8, va="center", ha="right")
    yu = S["Yu 2024 N-polar"]
    a.plot(yu["p2DHG"], H_E2 / yu["R_low"], "s", color="k", ms=4.0)
    a.text(yu["p2DHG"] * 0.86, H_E2 / yu["R_low"], "Mg 5 nm off", fontsize=8, va="center", ha="right")
    a.set_xscale("log")
    a.set_yscale("log")
    a.set_xlim(5e11, 1.2e14)
    a.set_ylim(0.008, 60)
    a.set_xlabel(r"Hole density (cm$^{-2}$)")
    a.set_ylabel("Conductance $g$")
    a.text(5.6e11, G_HI * 1.08, "crossover", fontsize=8, va="bottom", ha="left", color="0.35")
    h = [Line2D([], [], marker=MK[t], ls="", color=COL[t], mfc=COL[t] if FILLED[t] else "white", ms=4.5, label=TRENDS[t])
         for t in ("M", "F", "U", "I")]
    a.legend(handles=h, loc="lower right", frameon=False, fontsize=8, title="On cooling, resistance",
             title_fontsize=8, borderaxespad=0.3, labelspacing=0.2, handletextpad=0.2)


def lowest_resistance(a):
    """temperature of the lowest resistance against g for all gases with a minimum (spacer_series.json); arrows: still falling at the coldest point"""
    d = load("spacer_series.json")["data"]["lowest resistance"]
    a.axvspan(G_LO, G_HI, color="0.86", lw=0)
    lab = {"B": (0.50, 110, "right"), "C": (0.47, 140, "left"), "Wa": (0.75, 91, "left"), "X1": (0.73, 130, "left"), "D": (1.16, 72, "left"), "P2": (1.45, 42, "right"),
           "P4": (1.56, 22, "right"), "E": (1.78, 48, "left"), "P1": (2.0, 12, "left"), "P3": (2.36, 25, "left")}
    for n, (x_, y_, ha) in lab.items():
        v = d[n]
        if v["still falling"]:
            a.errorbar(v["g"], v["coldest point"], yerr=9, uplims=True, fmt="o", color=COL["M"], ms=3.6, lw=0.8, capsize=1.8)
        else:
            lo, hi = v["within 1.5 %"]
            y = (lo + hi) / 2
            if n == "C":                                              # readings end here: the true value may be higher
                a.errorbar(v["g"], y, yerr=9, lolims=True, fmt="none", color=COL["I"], lw=0.8, capsize=1.8)
            a.errorbar(v["g"], y, yerr=[[y - lo], [hi - y]], fmt="o", color=COL["I"], mfc="white", ms=3.8, lw=0.8)
        a.text(x_, y_, n, fontsize=8.5, va="center", ha=ha)
    a.text((G_LO + G_HI) / 2, 152, "crossover", fontsize=8, va="center", ha="center", color="0.3")
    a.text(0.24, 34, "more resistive\nwhen colder", fontsize=8, va="center", ha="left", color="0.35")
    a.set_xlim(0.15, 2.75)
    a.set_ylim(0, 160)
    a.set_xlabel("Largest conductance $g$")
    a.set_ylabel("Temperature of lowest resistance (K)")


def fig2():
    fig, (a, b, c) = plt.subplots(1, 3, figsize=(7.0, 3.0), gridspec_kw={"wspace": 0.32, "width_ratios": [1.0, 0.95, 1.0]})
    b.axhspan(G_LO, G_HI, color="0.86", lw=0, zorder=0)
    b.axhline(1.0, color="0.45", lw=0.6, ls="--", zorder=0)
    lowest_resistance(a)
    F.label(a, "(a)", x=-0.2)

    # (b) g(T), the plotted or printed points only
    cur = low_t_curves(110.0, 80.0)
    for lab, (arr, tr) in cur.items():
        g = H_E2 / arr[:, 1]
        b.plot(arr[:, 0], g, ls="-" if lab[0] == "P" else (0, (3, 1.5)), color=COL[tr], lw=0.8)
        for t_, g_ in zip(arr[:, 0], g):
            mark(b, t_, g_, tr, ms=3)
    wt = load("wang_check.json")["trace_20_100K"]
    b.plot(wt[0], H_E2 / np.array(wt[1]), ls=(0, (1, 1.2)), color=COL["I"], lw=1.0)
    for lab, x_, y_ in (("P3", 24, 2.42), ("P1", 13, 2.05), ("P2", 5, 1.32), ("P4", 85, 1.36), ("E", 107, 1.60),
                        ("D", 107, 1.02), ("Wa", 107, 0.76), ("B", 107, 0.55), ("C", 107, 0.30)):
        b.text(x_, y_, lab, fontsize=8.5, va="center", ha="center")
    b.set_xlim(0, 115)
    b.set_ylim(0, 2.65)
    b.set_xlabel("Temperature (K)")
    b.set_ylabel("Conductance $g$")
    F.label(b, "(b)", x=-0.22)

    # (c) the same temperature within one sample of other materials
    materials(c)
    F.label(c, "(c)", x=-0.2)
    F.save(fig, "fig2", F.WIDE)


def figS10():
    """change of g on cooling of the six gases above g = 1 (numbers of Table S4); for the slides and the lesson page"""
    fig, c = plt.subplots(figsize=(2.3, 3.0))
    # (c) change of g from 56 K (60 K for D and E) to the lowest temperature (results/flat_line_test.json)
    ft = load("flat_line_test.json")
    order = ["D", "P2", "E", "P4", "P1", "P3"]
    rows = (("measured", ft["g_lowest_over_56K_measured"], "o", "k", "k"),
            ("both effects", ft["theory"]["theory, t integral"]["g_lowest_over_56K"], "s", "#0072B2", "white"),
            ("interference only", ft["theory"]["no interaction, alpha = 0.26 (largest computed)"]["g_lowest_over_56K"], "v", "#D55E00", "white"))
    c.axhline(0, color="0.5", lw=0.6, ls="--")
    for lab, d, mk, col, fc in rows:
        c.plot(range(6), [100 * (d[n] - 1) for n in order], mk, color=col, mfc=fc, ms=4, mew=0.9, label=lab)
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
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.0, 3.0), gridspec_kw={"width_ratios": [1.45, 1.0], "wspace": 0.22})
    # (a) what makes up the measured resistance: middle of the ranges in results/budget_xc.json (run_budget_xc.py); D, mean of both AlN placements.
    X = load("budget_xc.json")
    names = [(["P4"], "P4"), (["P3"], "P3"), (["P2"], "P2"), (["P1"], "P1"), (["E"], "E"), (["D, AlN below", "D, AlN on top"], "D"), (["C"], "C"), (["B"], "B")]
    cols = ["#009E73", "#CC79A7", "#E69F00", "#999999", "#56B4E9"]
    for i, (keys, lab) in enumerate(names):
        w = np.mean([[np.mean(X[k]["shares_of_measured_R"][q]) for q in ("neutral", "charged", "alloy")]
                     + [X[k]["share of lattice vibrations"], 1 - X[k]["share of lattice vibrations"] - np.mean([X[k]["g_measured"] / v for v in X[k]["g_Drude"]])] for k in keys], 0) * 100
        w = w * min(1, 100 / w.sum())
        x = 0
        for w_, c in zip(w, cols):
            a.barh(i, w_, 0.66, left=x, color=c, lw=0)
            x += w_
        if x < 99.5:
            a.barh(i, 100 - x, 0.66, left=x, color="0.95", ec="0.55", lw=0.4, hatch="////")
    a.set_yticks(range(len(names)))
    a.set_yticklabels([lab for _, lab in names])
    a.tick_params(axis="y", length=0)
    a.set_xlim(0, 100)
    a.set_ylim(-0.55, 9.6)
    a.set_xlabel("Share of the measured resistance (%)")
    h = [Patch(color=c, label=t) for c, t in zip(cols, ("neutral Mg", "charged Mg and donors", "random Al and Ga", "lattice vibrations", "quantum effects"))]
    h.append(Patch(fc="0.95", ec="0.55", lw=0.4, hatch="////", label="not explained"))
    a.legend(handles=h, loc="upper left", frameon=False, fontsize=8, ncol=3, columnspacing=0.8, handlelength=1.2, borderaxespad=0.3, labelspacing=0.3)
    F.label(a, "(a)", x=-0.08)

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
    b.text(5.85, 1.03, "most that is possible", fontsize=8, color="#D55E00", ha="right", va="bottom")
    b.axvline(0, color="0.5", lw=0.5)
    b.text(-0.15, 1.52, "barrier", fontsize=8, color="0.3", ha="right", va="center")
    b.text(0.15, 1.52, "cap", fontsize=8, color="0.3", ha="left", va="center")
    b.set_xlim(-4, 6)
    b.set_ylim(0, 1.6)
    b.set_xlabel("Height above the interface (nm)")
    b.set_ylabel("Scattering by one neutral Mg")
    b.legend(loc="upper right", frameon=False, fontsize=8, handlelength=1.4, borderaxespad=0.3)
    F.label(b, "(b)", x=-0.2)
    F.save(fig, "fig3", F.WIDE)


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
    fig, (a, b) = plt.subplots(1, 2, figsize=(3.4, 2.36), gridspec_kw={"wspace": 0.44})
    blue = "#0072B2"
    cuts = {n: [im["%s %s cut=%s m=1" % (n, w, c)]["Hall_over_100K"] for w in ("thick", "thick pair") for c in ("1", "1.5", "2")] for n in "BC"}
    t = np.arange(20.0, 100.1, 1.0)
    cur = np.array([PchipInterpolator(sorted(float(k) for k in c), [c[k] for k in sorted(c, key=float)])(t) for n in "BC" for c in cuts[n]])
    a.fill_between(t, cur.min(0), cur.max(0), color=blue, alpha=0.35, lw=0)
    for n in "BC":
        ph = {float(t_): v for t_, v in d["Hall_density_cm2"][n].items() if float(t_) <= 100}
        for t_, v in ph.items():
            mark(a, t_, v / ph[100.0], "I", ms=3.2)
        c = d["patches"][n]["gases"][n]
        y = PchipInterpolator(c["curve_T"], c["curve_Hall"])(t)
        a.plot(t[t >= 30], y[t >= 30], color="k", lw=0.8)
        a.plot(t[t <= 30], y[t <= 30], color="k", lw=0.8, ls=(0, (2, 1.4)))
    for lab, x_, y_ in (("C", 13, 1.80), ("B", 13, 1.41)):
        a.text(x_, y_, lab, fontsize=8.5, ha="center", va="center")
    a.text(48, 1.78, "fitted", fontsize=8, ha="left", va="center")
    a.text(48, 1.60, "random Mg", fontsize=8, ha="left", va="center", color=blue)
    a.set_ylim(0.95, 1.95)
    a.set_xlim(5, 108)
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
    b.set_ylabel("Rise on cooling (%)", labelpad=1)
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


def materials(a):
    """temperature of the lowest resistance against g: the GaN gases, and single samples of other materials whose g is changed with a gate (results/turning.json)"""
    t, low = load("turning.json"), load("spacer_series.json")["data"]["lowest resistance"]
    for n in ("B", "C", "Wa", "X1", "D", "P2", "P4", "E", "P1", "P3"):
        v = low[n]
        a.plot(v["g"], v["coldest point"] if v["still falling"] else np.mean(v["within 1.5 %"]), "o", color=COL["I"], mfc="white", ms=3.6, mew=0.9, zorder=4)
    up = dict(lolims=True, capsize=1.8, lw=0.8)
    dn = dict(uplims=True, capsize=1.8, lw=0.8)

    def series(rows, col, mk, line=True):
        rows = [v for v in rows if v["g"] < 8]
        x, y = [v["g"] for v in rows], []
        for v in rows:
            lo, hi = v["within 1.5 %"]
            y.append({"warmest": lo, "coldest": hi}.get(v["limit"], np.sqrt(lo * hi)))
        a.plot(x, y, "-" if line else "", color=col, lw=0.8)
        a.plot(x, y, mk, color=col, ms=3.6)
        ends = [i for i, v in enumerate(rows) if v["limit"] == "warmest"][-1:], [i for i, v in enumerate(rows) if v["limit"] == "coldest"][:1]
        for i in ends[0]:
            a.errorbar(x[i], y[i], yerr=0.35 * y[i], color=col, fmt="none", **up)
        for i in ends[1]:
            a.errorbar(x[i], y[i], yerr=0.3 * y[i], color=col, fmt="none", **dn)

    g = t["one sample with a gate (MoS2)"]
    blue, purple, green = "#0072B2", "#56B4E9", "#009E73"
    series(sorted(g["one layer"].values(), key=lambda v: v["g"]), blue, "s", line=False)
    series(sorted(g["two layers"].values(), key=lambda v: v["g"]), purple, "D")
    for n, mk in (("M1", "^"), ("M2", "v")):
        rows = [q for q in t["two more one-layer MoS2 samples"]["best temperature, range of g"][n] if q[0] > 60]
        a.plot([(q[1] + q[2]) / 2 for q in rows], [q[0] for q in rows], mk, color=blue, ms=3.6)
    m1 = {q[0]: q for q in t["two more one-layer MoS2 samples"]["best temperature, range of g"]["M1"]}
    a.plot([0.43, 0.6, 0.75, 0.93, 1.15, m1[90][2], m1[20][1]], [300, 220, 180, 150, 120, 90, 20], "-", color=blue, lw=0.8)          # through M1 and M2
    a.errorbar(m1[20][1], 20, yerr=6, color=blue, fmt="^", ms=3.6, **dn)
    w = [v for v in t["one WSe2 sample with a gate"] if v["g"] < 1]
    series(sorted(w, key=lambda v: v["g"]), green, "o")
    a.text(0.085, 185, "MoS$_2$,\none layer", fontsize=8, color=blue, ha="left", va="center")
    a.text(2.4, 190, "MoS$_2$,\ntwo layers", fontsize=8, color=purple, ha="left", va="center")
    a.text(0.075, 26, "WSe$_2$", fontsize=8, color=green, ha="left", va="center")
    a.text(2.5, 24, "GaN", fontsize=8, color=COL["I"], ha="left", va="center")
    a.set_xscale("log")
    a.set_yscale("log")
    a.set_xlim(0.05, 11)
    a.set_ylim(1, 600)
    a.set_xticks([0.1, 1, 10])
    a.set_xticklabels(["0.1", "1", "10"])
    a.set_yticks([1, 10, 100])
    a.set_yticklabels(["1", "10", "100"])
    a.set_xlabel("Largest conductance $g$")
    a.set_ylabel("Temperature of lowest resistance (K)", labelpad=0)


def figS9():
    """(a) g against hole density for all gases; (b) Hall density of X2 to X5 (Zhang T. et al. 2025), with their undoped layers."""
    fig, (a, b) = plt.subplots(1, 2, figsize=(5.0, 2.4), gridspec_kw={"wspace": 0.28, "width_ratios": [1.3, 1]})
    density_map(a)
    x = json.load(open(os.path.join(F.ROOT, "data", "samples.json")))["Zhang T 2025"]
    for n, col, t in (("X2", "#D55E00", "0 nm"), ("X3", "#E69F00", "5 nm"), ("X4", "#0072B2", "10 nm"), ("X5", "#56B4E9", "15 nm")):
        v = np.array([[r[0], r[2]] for r in x[n]["T_R_p_mu"]])
        b.plot(v[:, 0], v[:, 1] / 1e13, "o-", color=col, ms=2.6, lw=0.8)
        b.text(206, v[-1, 1] / 1e13 + {"X2": 0.27, "X3": -0.22}.get(n, 0), t, color=col, fontsize=TXT, va="center")
    b.set_xlim(75, 262)
    b.set_xticks([100, 150, 200])
    b.set_ylim(0, 5.8)
    b.set_xlabel("Temperature (K)")
    b.set_ylabel(r"Hall density (10$^{13}$ cm$^{-2}$)", labelpad=2)
    F.label(a, "(a)", x=-0.2)
    F.label(b, "(b)", x=-0.2)
    F.save(fig, "figS9", 0.70 * F.WIDE)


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
            x.plot(T, y.mean(0) if x is a else np.exp(np.log(y).mean(0)), "o-", color=col, ms=2.8, lw=0.9)
    r = np.array(json.load(open(os.path.join(F.ROOT, "data", "zhang2026_fig3b_RT_digitized.json")))["C"])
    r = r[(r[:, 0] <= 100) & (r[:, 0] >= 20)]
    b.plot(r[:, 0], H_E2 / r[:, 1], "s-", color="k", ms=2.6, lw=0.8)
    a.set_ylim(-3, 100)
    a.set_ylabel("Unpaired spins (%)")
    a.text(37, 72, "extra disorder", color="#D55E00", fontsize=TXT, va="center")
    a.text(35, 26, "known", color="#0072B2", fontsize=TXT, va="center")
    b.set_yscale("log")
    b.set_ylim(0.015, 8)
    b.set_yticks([0.1, 1])
    b.set_yticklabels(["0.1", "1"])
    b.set_ylabel("Conductance $g$")
    b.text(104, 5.6, "known", color="#0072B2", fontsize=TXT, va="center", ha="right")
    b.text(24, 0.42, "extra disorder", color="#D55E00", fontsize=TXT, va="center")
    b.text(104, 0.05, "measured", fontsize=TXT, va="center", ha="right")
    for x in (a, b):
        x.set_xlabel("Temperature (K)")
        x.set_xlim(0, 108)
    F.label(a, "(a)", x=-0.24)
    F.label(b, "(b)", x=-0.24)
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
    ax.xaxis.set_major_locator(FixedLocator([0.1, 1, 10, 100]))
    ax.xaxis.set_major_formatter(FixedFormatter(["0.1", "1", "10", "100"]))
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


def figS4():
    """(a) The six gases above g = 1 with the theory (results/flat_line_test.json); (b) B and C with
    their low-energy holes unable to move (results/mobility_edge.json); (c) the two effects for E."""
    import run_full_interaction as rf
    import phonons
    import run_mobility_edge as me
    ft = load("flat_line_test.json")
    fig, (a, bb, c) = plt.subplots(1, 3, figsize=(7.0, 2.2), gridspec_kw={"wspace": 0.36})
    cur = low_t_curves(120.0, 80.0)
    # (a) the six gases above g = 1 with the theory (results/flat_line_test.json, run_flat_line_test.py)
    th = load("flat_line_test.json")["theory"]["theory, t integral"]
    for i, lab in enumerate(["D", "P2", "P4", "E", "P1", "P3"]):
        arr, tr = cur[lab]
        arr = arr[arr[:, 0] <= (56 if lab[0] == "P" else 70)]
        up = 0.38 * i
        T = np.linspace(arr[0, 0], arr[-1, 0], 40)
        a.plot(T, H_E2 / rf.model_R(lab, T, th["g_D"][lab], th["F"], th["alpha_meV_nm"], mode="full") + up, "-", color="0.2", lw=0.8, zorder=1)
        mark(a, arr[:, 0], H_E2 / arr[:, 1] + up, tr, ms=3, zorder=2)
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
        bb.text(127, arr[-1, 1] / 1e3, lab, fontsize=TXT + 0.4, va="center", ha="center")
    bb.set_yscale("log")
    bb.set_xlim(0, 135)
    bb.set_ylim(30, 3500)
    bb.set_xlabel("Temperature (K)")
    bb.set_ylabel(r"Sheet resistance (k$\Omega$)", labelpad=1)
    F.label(bb, "(b)", x=-0.24)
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
    F.label(c, "(c)", x=-0.24)
    F.save(fig, "figS4", F.WIDE)


if __name__ == "__main__":
    fig1()
    fig2()
    fig3()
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
    print("figures written to", F.FIG)
