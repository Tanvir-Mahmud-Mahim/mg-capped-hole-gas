"""Figures of the Letter (fig1-fig3) and of the Supplemental Material (figS1-figS3).

Inputs (produced by the scripts in this folder, or copied from the papers with their sources):
  data/samples.json                          measured values with provenance
  data/zhang2026_fig3b_RT_digitized.json     R(T) of samples B-E read from Zhang et al. Fig. 3(b)
  results/band_profile_E.json                run_band_profile.py
  results/budget.json                        run_budget.py
  results/sixband_shares.json                run_sixband_shares.py
  results/density_all.json, density_sims.json, check_sampleD_aln.json
  results/spacer_design.json                 run_spacer_design.py
usage: python3 scripts/make_figures.py  -> figures/*.pdf, *.png (1000 dpi)
"""
import json
import os

import numpy as np
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle
from matplotlib.ticker import FixedFormatter, FixedLocator, NullFormatter

import figstyle as F
from figstyle import plt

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
TRENDS = {"M": "falls on cooling", "F": "flat", "U": "rises slightly", "I": "rises strongly"}

# name, label, trend
SAMPLES = [("Zheng B", "B", "I"), ("Zheng C", "C", "I"), ("Zheng D", "D", "U"), ("Zheng E / Ng", "E", "F"),
           ("Patelli pristine", "P1", "M"), ("Patelli 780C", "P2", "U"), ("Patelli 860C", "P3", "M"),
           ("Patelli 900C", "P4", "U")]


def g_of(name):
    return H_E2 / S[name]["R_low"]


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


def device(ax):
    ax.set_xlim(0, 10.4)
    ax.set_ylim(0, 10)
    ax.axis("off")
    x0, x1 = 0.05, 4.75
    xc = (x0 + x1) / 2
    for y0, y1, c in ((0.55, 1.75, C_SI), (1.75, 5.15, C_GAN), (5.15, 6.25, C_BAR), (6.25, 8.75, C_CAP)):
        ax.add_patch(Rectangle((x0, y0), x1 - x0, y1 - y0, fc=c, ec="0.35", lw=0.6, zorder=1))
    ax.text(xc, 1.15, "Si substrate", ha="center", va="center", fontsize=6.3)
    ax.text(xc, 3.45, "undoped GaN channel and buffer", ha="center", va="center", fontsize=6.3)
    ax.plot([x0 + 0.1, x1 - 0.7], [5.05, 5.05], color="0.45", lw=0.6, ls=(0, (2, 1.5)), zorder=2)
    ax.text(xc, 4.68, "no electron gas (depleted)", ha="center", va="center", fontsize=5.8, color="0.3")
    ax.text(xc, 5.90, r"Al$_{0.25}$Ga$_{0.75}$N:Mg, 12 nm", ha="center", va="center", fontsize=6.3)
    ax.text(xc, 5.50, r"Mg $1.3\times10^{13}$ cm$^{-2}$", ha="center", va="center", fontsize=5.8)
    ax.text(xc, 8.12, "p-GaN:Mg cap, 85 nm", ha="center", va="center", fontsize=6.3)
    ax.text(xc, 7.70, r"Mg $3\times10^{19}$ cm$^{-3}$", ha="center", va="center", fontsize=5.8)
    ax.text(xc, 7.32, r"(about $10^{19}$ in the last 10 nm)", ha="center", va="center", fontsize=5.8)
    ax.text(0.25, 6.62, "hole gas", ha="left", va="center", fontsize=5.8, color=C_HOLE)
    ax.text(x1 - 0.12, 6.62, r"$-\sigma$", ha="right", va="center", fontsize=6.3, color="0.25")
    ax.text(x1 - 0.12, 4.92, r"$+\sigma$", ha="right", va="center", fontsize=6.3, color="0.25")
    for yb in (2.3, 1.2):                       # break marks: layers not to scale
        ax.plot([x0 - 0.08, x0 + 0.12], [yb - 0.08, yb + 0.08], color="0.2", lw=0.6, zorder=3)
        ax.plot([x1 - 0.12, x1 + 0.08], [yb - 0.08, yb + 0.08], color="0.2", lw=0.6, zorder=3)
    for cx in (0.2, 3.95):
        ax.add_patch(Rectangle((cx, 8.75), 0.6, 0.3, fc=C_AU, ec="0.3", lw=0.5, zorder=2))
    ax.text(xc, 9.22, "Ni/Au contacts (van der Pauw)", ha="center", va="center", fontsize=5.8)
    ax.add_patch(Rectangle((x0, 6.25), x1 - x0, 0.1, fc=C_HOLE, ec="none", zorder=3))
    ax.text(x0, 0.12, "layers not to scale", fontsize=5.5, color="0.4", style="italic")

    # magnified interface: 10 nm window, interface at y = 5, 0.72 units per nm
    bx0, bx1, yI, s = 5.6, 10.35, 5.0, 0.72
    ytop, ybot = yI + 5 * s, yI - 5 * s
    ax.add_patch(Rectangle((bx0, yI), bx1 - bx0, ytop - yI, fc=C_CAP, ec="none", zorder=0))
    ax.add_patch(Rectangle((bx0, ybot), bx1 - bx0, yI - ybot, fc=C_BAR, ec="none", zorder=0))
    ax.add_patch(Rectangle((bx0, ybot), bx1 - bx0, ytop - ybot, fc="none", ec="0.35", lw=0.6, zorder=6))
    for yy in (ytop, ybot):
        ax.plot([x1, bx0], [6.3, yy], color="0.55", lw=0.5, ls=(0, (2, 2)), zorder=0)
    ax.text(bx0 + 0.1, ytop - 0.12, "cap", fontsize=6.0, va="top")
    ax.text(bx0 + 0.1, ybot + 0.1, "barrier", fontsize=6.0, va="bottom")
    ax.text(bx1 - 0.1, ybot + 0.1, "10 nm window", fontsize=5.5, va="bottom", ha="right", color="0.35")
    ax.add_patch(Rectangle((bx0, yI), bx1 - bx0, 1.3 * s, fc=C_HOLE, alpha=0.13, ec="none", zorder=1))
    ax.text(bx1 - 0.1, yI + 1.3 * s + 0.08, "90% of holes within 1.3 nm", fontsize=5.5, va="bottom", ha="right",
            color=C_HOLE)
    rng = np.random.default_rng(3)
    hx = np.linspace(bx0 + 0.3, bx1 - 0.3, 17) + rng.uniform(-0.08, 0.08, 17)
    hy = yI + s * np.clip(rng.gamma(3.0, 0.23, 17), 0.15, 1.2)
    for a_, b_ in zip(hx, hy):
        hole(ax, a_, b_)
    for a_, b_ in [(6.35, 7.6), (7.55, 6.85), (8.75, 7.95), (9.8, 6.95), (6.7, 6.4), (8.35, 5.62), (9.3, 7.85)]:
        neutral_mg(ax, a_, b_)
    neutral_mg(ax, 7.85, yI - 0.42)
    for a_, b_ in [(6.1, 3.85), (7.2, 2.75), (8.6, 3.55), (9.8, 2.45), (6.75, 1.95), (9.25, 4.1), (8.05, 1.9)]:
        ionized_mg(ax, a_, b_)
    ax.plot([bx0, bx1], [yI, yI], color="0.2", lw=0.8, zorder=6)
    for xx in np.linspace(bx0 + 0.25, bx1 - 0.25, 12):
        ax.text(xx, yI - 0.2, r"$-$", ha="center", va="center", fontsize=5.5, color="0.3", zorder=6)
    ly = 0.72
    hole(ax, 5.8, ly)
    ax.text(5.95, ly, "hole", fontsize=6.0, va="center")
    neutral_mg(ax, 6.8, ly)
    ax.text(7.03, ly, r"neutral Mg", fontsize=6.0, va="center")
    ionized_mg(ax, 8.75, ly)
    ax.text(8.98, ly, "ionized Mg", fontsize=6.0, va="center")
    ax.text((bx0 + bx1) / 2, 9.22, "interface, magnified", ha="center", va="center", fontsize=6.0)


def fig1():
    fig = plt.figure(figsize=(7.0, 2.75))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.62, 1.0], wspace=0.42, left=0.0, right=0.93, bottom=0.17, top=0.95)
    a = fig.add_subplot(gs[0])
    device(a)
    a.text(0.0, 1.0, "(a)", transform=a.transAxes, fontsize=9, fontweight="bold", va="bottom")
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
    b.set_ylabel(r"$E_v - E_F$ (eV)")
    b.text(-tb / 2, 0.68, "barrier", ha="center", fontsize=6.5)
    b.text(7.5, 0.68, "cap", ha="center", fontsize=6.5)
    b.text(-tb - 2.5, 0.68, "GaN", ha="center", fontsize=6.5)
    b.text(14.5, 0.05, r"$E_F$", ha="right", va="bottom", fontsize=6.5, color="0.3")
    b2 = b.twinx()
    b2.fill_between(z[m], 0, p[m] / 1e19, color=C_HOLE, alpha=0.35, lw=0)
    b2.plot(z[m], na[m] / 1e19, color=C_MG0, lw=0.9)
    b2.plot(z[m], ion[m] / 1e19, color=C_MGM, lw=0.9, ls=(0, (2, 1.2)))
    b2.set_ylim(0, 11.5)
    b2.set_ylabel(r"Density ($10^{19}$ cm$^{-3}$)")
    b.tick_params(right=False)
    h = [Line2D([], [], color="k", lw=1.0, label=r"$E_v-E_F$"),
         Patch(color=C_HOLE, alpha=0.35, label="holes"),
         Line2D([], [], color=C_MG0, lw=0.9, label="all Mg"),
         Line2D([], [], color=C_MGM, lw=0.9, ls=(0, (2, 1.2)), label="ionized Mg")]
    b.legend(handles=h, loc="center right", bbox_to_anchor=(1.0, 0.47), frameon=False, fontsize=6.0,
             handlelength=1.6, borderaxespad=0.3)
    F.label(b, "(b)", x=-0.27)
    F.save(fig, "fig1")


# ---------------------------------------------------------------- Fig. 2
def fig2():
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.0, 2.6), gridspec_kw={"wspace": 0.3})
    for ax in (a, b):
        ax.axhspan(G_LO, G_HI, color="0.86", lw=0, zorder=0)
        ax.axhline(1.0, color="0.45", lw=0.6, ls="--", zorder=0)
    off = {"B": (1.15, 1.0), "C": (1.15, 1.0), "D": (1.15, 0.86), "E": (1.15, 0.92),
           "P1": (0.55, 1.45), "P2": (0.4, 1.0), "P3": (0.75, 1.75), "P4": (0.6, 0.72)}
    for name, lab, tr in SAMPLES:
        x_, y_ = S[name]["p2DHG"], g_of(name)
        mark(a, x_, y_, tr)
        fx, fy = off[lab]
        if lab.startswith("P"):
            a.annotate(lab, xy=(x_, y_), xytext=(x_ * fx, y_ * fy), fontsize=6.5, ha="center", va="center",
                       arrowprops=dict(arrowstyle="-", color="0.4", lw=0.5, shrinkA=2.5, shrinkB=3))
        else:
            a.text(x_ * fx, y_ * fy, lab, fontsize=6.5, va="center", ha="left")
    a.plot(1.3e13, H_E2 / S["Shao A"]["R_low"], "o", color="0.45", ms=5)
    a.text(1.3e13 * 1.12, H_E2 / S["Shao A"]["R_low"], "S (77 K)", fontsize=6.5, va="center")
    mark(a, S["Wu 2024"]["p2DHG"], H_E2 / S["Wu 2024"]["R_low"], "X")
    a.text(S["Wu 2024"]["p2DHG"] * 1.12, H_E2 / S["Wu 2024"]["R_low"], "W (100 K)", fontsize=6.5, va="center")
    for name, lab, dy in (("Chaudhuri A", "GaN/AlN", 1.0), ("Chaudhuri B", "GaN/AlN, Mg 10 nm away", 1.0)):
        a.plot(S[name]["p2DHG"], g_of(name), "o", color="k", ms=4.5)
        a.text(S[name]["p2DHG"] * 0.85, g_of(name) * dy, lab, fontsize=6.0, va="center", ha="right")
    a.set_xscale("log")
    a.set_yscale("log")
    a.set_xlim(5e11, 1.2e14)
    a.set_ylim(0.1, 60)
    a.set_xlabel(r"Hole density $p$ (cm$^{-2}$)")
    a.set_ylabel(r"$g=(h/e^2)/R_{\rm sh}$ at low temperature")
    a.text(5.6e11, 1.08, r"$R_{\rm sh}=h/e^2$", fontsize=6.0, va="bottom", color="0.35")
    a.text(1.15e14, G_HI * 1.06, "crossover", fontsize=6.0, va="bottom", ha="right", color="0.35")
    h = [Line2D([], [], marker=MK[t], ls="", color=COL[t], mfc=COL[t] if FILLED[t] else "white", ms=4.5, label=TRENDS[t])
         for t in ("M", "F", "U", "I")]
    a.legend(handles=h, loc="upper left", frameon=False, fontsize=6.0, title=r"$R_{\rm sh}$ at low $T$",
             title_fontsize=6.0, borderaxespad=0.3)
    F.label(a, "(a)", x=-0.2)

    # (b) g(T)
    pt = S["Patelli_SI_tables"]
    lab_pos = {"P1": (16, 1.89, 0.0, 0.12), "P2": (4.4, 1.48, 0.0, -0.13), "P3": (24, 2.26, 0.0, 0.12)}
    for key, lab, tr in (("pristine", "P1", "M"), ("780C", "P2", "U"), ("860C", "P3", "M"), ("900C", "P4", "U")):
        arr = np.array(pt[key])
        b.plot(arr[:, 0], H_E2 / arr[:, 1], "-", color=COL[tr], lw=0.8)
        for t_, r_ in arr:
            mark(b, t_, H_E2 / r_, tr, ms=3)
        if lab in lab_pos:
            x_, y_, dx, dy = lab_pos[lab]
            b.text(x_ + dx, y_ + dy, lab, fontsize=6.5, va="center", ha="center")
        else:
            b.annotate(lab, xy=(24, H_E2 / arr[0, 1]), xytext=(13, 1.22), fontsize=6.5, ha="center", va="center",
                       arrowprops=dict(arrowstyle="-", color="0.4", lw=0.5, shrinkA=2, shrinkB=2.5))
    dz = json.load(open(os.path.join(F.ROOT, "data", "zhang2026_fig3b_RT_digitized.json")))
    for key, tr in (("B", "I"), ("C", "I"), ("D", "U"), ("E", "F")):
        arr = np.array([q for q in dz[key] if 20 <= q[0] <= 100])
        g = H_E2 / arr[:, 1]
        if key in ("D", "E"):                         # running median of 5 to damp the reading noise
            g = np.array([np.median(g[max(i - 2, 0):i + 3]) for i in range(len(g))])
        b.plot(arr[:, 0], g, ls=(0, (3, 1.5)), color=COL[tr], lw=0.9)
        b.text(102, g[-1], key, fontsize=6.5, va="center")
    b.set_xlim(0, 110)
    b.set_ylim(0, 2.65)
    b.set_xlabel("Temperature (K)")
    b.set_ylabel(r"$g=(h/e^2)/R_{\rm sh}$")
    h = [Line2D([], [], color="0.3", lw=0.8, marker="o", ms=2.5, label="printed values (P1 to P4)"),
         Line2D([], [], color="0.3", lw=0.9, ls=(0, (3, 1.5)), label="read from figure (B to E)")]
    b.legend(handles=h, loc="upper right", frameon=False, fontsize=6.0, borderaxespad=0.3)
    F.label(b, "(b)", x=-0.2)
    F.save(fig, "fig2")


# ---------------------------------------------------------------- Fig. 3
def fig3():
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.0, 2.6), gridspec_kw={"width_ratios": [1.35, 1.0], "wspace": 0.3})
    names = [("Zheng B", "B"), ("Zheng C", "C"), ("Zheng D", "D"), ("Zheng E / Ng", "E"), ("Patelli 860C", "P3")]
    xs = np.arange(len(names))
    w = 0.19
    c_bar, c_cmp, c_neu, c_all = "#56B4E9", "#CC79A7", "#009E73", "0.35"
    for i, (n, lab) in enumerate(names):
        r = BUD[n]
        a.bar(i - 1.5 * w, r["g_barrier"], w, color=c_bar, lw=0)
        a.bar(i - 0.5 * w, r["g_compensation"], w, color=c_cmp, lw=0)
        a.bar(i + 0.5 * w, r["g_neutral_s1"] - r["g_neutral_s4"], w, bottom=r["g_neutral_s4"], color=c_neu, lw=0)
        a.bar(i + 1.5 * w, r["g_known_s1"] - r["g_known_s4"], w, bottom=r["g_known_s4"], color=c_all, lw=0)
        a.plot(i + 1.5 * w, r["g_meas"], "_", color="k", ms=8, mew=1.6)
    a.axhline(1.0, color="0.45", lw=0.6, ls="--")
    a.set_yscale("log")
    a.set_ylim(0.2, 1500)
    a.set_xlim(-0.6, len(names) - 0.4)
    a.set_xticks(xs)
    a.set_xticklabels([lab for _, lab in names])
    a.tick_params(axis="x", top=False)
    a.set_ylabel(r"Conductance $g$")
    h = [Patch(color=c_bar, label="ionized Mg in barrier"), Patch(color=c_cmp, label="charged centres in gas"),
         Patch(color=c_neu, label="neutral Mg at interface"), Patch(color=c_all, label="all of these"),
         Line2D([], [], marker="_", ls="", color="k", ms=8, mew=1.6, label="measured")]
    a.legend(handles=h, loc="upper left", frameon=False, fontsize=6.0, ncol=3, columnspacing=0.9, handlelength=1.2,
             borderaxespad=0.3)
    F.label(a, "(a)", x=-0.13)

    # (b) Hall density against the light/heavy mobility ratio
    r = np.logspace(-1, 2.3, 400)
    f = SH["Zheng E / Ng"]["light_share"]
    b.plot(r, (1 - f + f * r) ** 2 / (1 - f + f * r ** 2), "-", color="k", lw=0.9)
    b.text(12, 0.47, "sample E,\n%.0f%% light holes" % (100 * f), fontsize=6.0, va="center")
    lo = (12.0 / 13.0) / 1.3                            # p_Hall / (1.3 n_Mg,Br) for E, SIMS error 30 %
    b.axhspan(lo, 1.02, color="#CFE6C8", lw=0, zorder=0)
    b.text(5.5, 0.725, "allowed by\ncharge balance", fontsize=6.0, color="0.25", va="bottom", ha="left")
    e = BUD["Zheng E / Ng"]
    r_lo = e["r_known_s4"]
    r_hi = max(e["r_known_s1"], e["r_with_IR_s1_L1.5"])
    b.axvspan(r_lo, r_hi, color="#56B4E9", alpha=0.3, lw=0, zorder=0)
    b.text(np.sqrt(r_lo * r_hi), 0.25, "all\nscatterers\nof Fig. 3(a)", fontsize=6.0, va="bottom", ha="center",
           color="0.2")
    for val, lab in ((e["r_barrier"], "charged centres alone"), (e["r_IR"], "roughness alone")):
        b.axvline(val, color="0.5", lw=0.6, ls=":")
        b.text(val / 1.1, 0.18, lab, fontsize=6.0, va="bottom", ha="right", rotation=90, color="0.25")
    b.set_xscale("log")
    b.set_xlim(0.1, 200)
    b.set_ylim(0.15, 1.05)
    b.xaxis.set_major_locator(FixedLocator([0.1, 1, 10, 100]))
    b.xaxis.set_major_formatter(FixedFormatter(["0.1", "1", "10", "100"]))
    b.set_xlabel(r"Light-hole / heavy-hole mobility")
    b.set_ylabel(r"Hall density / true density")
    F.label(b, "(b)", x=-0.2)
    F.save(fig, "fig3")


# ---------------------------------------------------------------- SM figures
def figS1():
    """Density: model against measured, three model versions for samples B to E."""
    fig, ax = plt.subplots(figsize=(3.4, 3.0))
    den = load("density_all.json")
    sims = load("density_sims.json")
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
        for v, c, mk, dx in ((v0, "0.6", "s", 0.94), (v1, F.C["orange"], "D", 1.0), (v2, F.C["ecr"], "o", 1.06)):
            y = np.sqrt(min(v) * max(v))
            ax.errorbar(meas * dx, y, yerr=[[y - min(v)], [max(v) - y]], fmt=mk, color=c, ms=3.5, capsize=1.5,
                        elinewidth=0.7)
        ax.text(meas * 1.15, meas * 0.62, lab, fontsize=6.5, va="center")
    for n, lab in (("Nakajima 2010", "Nakajima"), ("Chaudhuri A", "GaN/AlN")):
        meas = S[n].get("p2DHG", 1.01e13)
        if n == "Nakajima 2010":
            meas = 1.1e13 - 9e11
        v = [den[n]["%s_noMg" % c]["p2DHG"] for c in ("BFV", "HSE")]
        y = np.sqrt(min(v) * max(v))
        ax.errorbar(meas, y, yerr=[[y - min(v)], [max(v) - y]], fmt="^", color="k", ms=3.5, capsize=1.5, elinewidth=0.7)
        ax.text(meas * 0.88, y * 1.25, lab, fontsize=6.0, ha="right", va="center")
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
    h = [Line2D([], [], marker="s", ls="", color="0.6", ms=3.5, label="uniform cap Mg, zero-field Mg level"),
         Line2D([], [], marker="D", ls="", color=F.C["orange"], ms=3.5, label="cap Mg from SIMS, zero-field level"),
         Line2D([], [], marker="o", ls="", color=F.C["ecr"], ms=3.5, label="cap Mg from SIMS, field-ionized barrier"),
         Line2D([], [], marker="^", ls="", color="k", ms=3.5, label="undoped references")]
    ax.legend(handles=h, loc="upper left", frameon=False, fontsize=5.8, borderaxespad=0.3)
    F.save(fig, "figS1")


def figS2():
    """Light-hole share from the six-band calculation."""
    fig, ax = plt.subplots(figsize=(3.4, 2.3))
    for n, lab, tr in (("Zheng B", "B", "I"), ("Zheng C", "C", "I"), ("Zheng D", "D", "U"), ("Zheng E / Ng", "E", "F"),
                       ("Patelli 860C", "P", "M"), ("Shao A", "S", "M")):
        d = SH[n]
        mark(ax, d["p"] / 1e13, 100 * d["light_share"], tr)
        ax.text(d["p"] / 1e13 + 0.03, 100 * d["light_share"] + 0.7, lab, fontsize=6.5)
    ax.set_xlabel(r"Hole density $p$ ($10^{13}$ cm$^{-2}$)")
    ax.set_ylabel("Light-hole share (%)")
    ax.set_xlim(0, 1.5)
    ax.set_ylim(-1, 15)
    F.save(fig, "figS2")


def figS3():
    """Spacer design map: hole density with no Mg in the barrier."""
    fig, ax = plt.subplots(figsize=(3.4, 2.5))
    sd = load("spacer_design.json")
    cols = {0.20: "#56B4E9", 0.25: "#0072B2", 0.30: "#009E73", 0.35: "#E69F00"}
    for x in (0.20, 0.25, 0.30, 0.35):
        rows = [r for r in sd["grid"] if abs(r["x"] - x) < 1e-6]
        ax.plot([r["t_bar"] for r in rows], [r["p2DHG"] for r in rows], "-o", color=cols[x], ms=3, label=r"$x=%.2f$" % x)
    ref = sd["refs"]
    ax.plot(20.0, ref["Chowdhury IEDM 2020"]["p2DHG"], "*", color="k", ms=7)
    ax.text(21.0, ref["Chowdhury IEDM 2020"]["p2DHG"] * 0.8, "IEDM 2020 stack", fontsize=6.0, va="top")
    ax.plot(47.0, ref["Nakajima 2010"]["p2DHG"], "*", color="k", ms=7, clip_on=False)
    ax.plot(47.0, 1.1e13 - 9e11, "o", color="k", mfc="white", ms=4, clip_on=False)
    ax.annotate("Nakajima stack", xy=(47.0, ref["Nakajima 2010"]["p2DHG"]), xytext=(40.5, 3.0e12), fontsize=6.0,
                ha="center", va="center", arrowprops=dict(arrowstyle="-", color="0.4", lw=0.5, shrinkA=2, shrinkB=4))
    ax.set_yscale("log")
    ax.set_xlim(12, 48)
    ax.set_ylim(2e11, 3e13)
    ax.set_xlabel(r"Al$_x$Ga$_{1-x}$N barrier thickness (nm)")
    ax.set_ylabel(r"$p$, no Mg in the barrier (cm$^{-2}$)")
    hs, ls_ = ax.get_legend_handles_labels()
    hs += [Line2D([], [], marker="*", ls="", color="k", ms=6), Line2D([], [], marker="o", ls="", color="k", mfc="white", ms=4)]
    ls_ += ["model, reference stacks", "measured, Nakajima"]
    ax.legend(hs, ls_, loc="lower right", frameon=False, fontsize=5.8, ncol=2, columnspacing=0.8)
    F.save(fig, "figS3")


if __name__ == "__main__":
    fig1()
    fig2()
    fig3()
    figS1()
    figS2()
    figS3()
    print("figures written to", F.FIG)
