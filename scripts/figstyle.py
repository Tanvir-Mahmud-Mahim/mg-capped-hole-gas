"""Common figure style: Times-metric serif (Nimbus Roman, the URW clone of Times),
black ticks and labels, 1000 dpi, PDF and PNG output."""

import os
import shutil
import subprocess

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

SERIF = "Nimbus Roman"
plt.rcParams.update({
    "font.family": "serif", "font.serif": [SERIF, "Times New Roman", "DejaVu Serif"],
    "mathtext.fontset": "custom", "mathtext.rm": SERIF, "mathtext.it": f"{SERIF}:italic",
    "mathtext.bf": f"{SERIF}:bold", "mathtext.cal": SERIF,
    "font.size": 9, "axes.labelsize": 9, "xtick.labelsize": 8.5, "ytick.labelsize": 8.5,
    "legend.fontsize": 8, "axes.linewidth": 0.6, "xtick.major.width": 0.6,
    "ytick.major.width": 0.6, "xtick.direction": "in", "ytick.direction": "in",
    "xtick.top": True, "ytick.right": True, "lines.linewidth": 1.0,
    "savefig.dpi": 1000, "savefig.bbox": "tight", "savefig.pad_inches": 0.02,
    "pdf.fonttype": 42,
})

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
FIG = os.path.join(ROOT, "figures")
os.makedirs(FIG, exist_ok=True)

# colour-blind-safe palette (Okabe and Ito)
C = {"bulk": "#D55E00", "ecr": "#0072B2", "neutral": "#009E73", "data": "black",
     "grey": "#7f7f7f", "fit": "#CC79A7", "orange": "#E69F00"}


WIDE, COLUMN = 7.057, 3.404                          # text width and column width of the paper (inch)


CLASHES = {}


def clashes(fig):
    """texts that touch each other, a symbol, a line or a coloured area, and symbols cut by the frame (background areas have the gid 'back')"""
    fig.canvas.draw()
    ren, px, bad, texts = fig.canvas.get_renderer(), fig.dpi / 72, [], []
    for ax in fig.axes:
        leg = ax.get_legend()
        shown = [k.label1 for axis in (ax.xaxis, ax.yaxis) if ax.axison for k in axis.get_major_ticks() if min(axis.get_view_interval()) - 1e-9 <= k.get_loc() <= max(axis.get_view_interval()) + 1e-9]
        for t in ax.texts + (leg.get_texts() if leg else []) + shown + [ax.xaxis.label, ax.yaxis.label]:
            if t.get_visible() and t.get_text().strip():
                texts.append((t.get_text().replace("\n", " "), t.get_window_extent(ren), t in ax.texts or bool(leg) and t in leg.get_texts()))
    for i, (a, ba, _) in enumerate(texts):
        for b, bb, _ in texts[i + 1:]:
            if min(ba.x1, bb.x1) - max(ba.x0, bb.x0) > 0.3 * px and min(ba.y1, bb.y1) - max(ba.y0, bb.y0) > 0.3 * px and (a, tuple(ba.p0)) != (b, tuple(bb.p0)):
                bad.append("text '%s' on text '%s'" % (a, b))
    for ax in fig.axes:
        box = ax.get_window_extent(ren)
        if ax.axison:
            e = 1.0 * px
            bad += ["text '%s' on the frame" % t for t, b, own in texts if own and b.x0 < box.x1 + e and b.x1 > box.x0 - e and b.y0 < box.y1 + e and b.y1 > box.y0 - e
                    and not (b.x0 > box.x0 + e and b.x1 < box.x1 - e and b.y0 > box.y0 + e and b.y1 < box.y1 - e)]
        for ln in ax.lines:
            if ln.get_gid() == "back" or not ln.get_visible():
                continue
            xy = ln.get_transform().transform(np.column_stack([np.asarray(v, float) for v in ln.get_data()]))
            xy = xy[np.isfinite(xy).all(1)]
            has = ln.get_marker() not in ("None", None, "", " ")
            rad = (ln.get_markersize() / 2 + ln.get_markeredgewidth() / 2) * px if has else 0
            if has and ln.get_clip_on() and ax.axison:
                for x, y in xy:
                    inside = box.x0 <= x <= box.x1 and box.y0 <= y <= box.y1
                    if inside and min(x - box.x0, box.x1 - x, y - box.y0, box.y1 - y) < rad - 0.2 * px:
                        bad.append("symbol cut by the frame at %.0f %% of the width" % (100 * (x - box.x0) / box.width))
            if ln.get_linestyle() not in ("None", "", " ") and len(xy) > 1:
                xy = np.concatenate([np.linspace(a, b, 60) for a, b in zip(xy, xy[1:])])
            elif not has:
                continue
            for t, b, own in texts:
                if own and np.any((xy[:, 0] > b.x0 - rad - 0.4 * px) & (xy[:, 0] < b.x1 + rad + 0.4 * px) & (xy[:, 1] > b.y0 - rad) & (xy[:, 1] < b.y1 + rad)):
                    bad.append("text '%s' on a line or symbol" % t)
        for c in ax.collections:
            if c.get_gid() == "back":
                continue
            for q in c.get_paths():
                q = c.get_transform().transform_path(q)
                bad += ["text '%s' on a coloured area or bar" % t for t, b, own in texts if own and q.intersects_bbox(b, filled=hasattr(c, "get_hatch") and c.get_facecolor().size > 0)]
        for tick in ax.xaxis.get_major_ticks() + ax.yaxis.get_major_ticks():
            for ln in (tick.tick1line, tick.tick2line):
                if ln.get_visible() and ax.axison:
                    x, y = ln.get_transform().transform(np.column_stack(ln.get_data()))[0]
                    n = tick._size * px
                    for t, b, own in texts:
                        if own and b.y0 < ax.bbox.y1 and b.x0 - n < x < b.x1 + n and b.y0 - n < y < b.y1 + n and ((tick in ax.yaxis.get_major_ticks() and b.y0 < y < b.y1) or (tick in ax.xaxis.get_major_ticks() and b.x0 < x < b.x1)):
                            bad.append("text '%s' on a tick" % t)
    return sorted(set(bad))


def save(fig, name, width=None):
    """width: printed width in inches; the figure is redrawn until its trimmed width equals it, so that all sizes in points are the printed ones"""
    for _ in range(4 if width else 0):
        w = fig.get_tightbbox(fig.canvas.get_renderer()).width + 0.04
        fig.set_figwidth(fig.get_figwidth() + width - w)
        fig.canvas.draw()
    CLASHES[name] = clashes(fig)
    if CLASHES[name]:
        print(name, CLASHES[name])
    pdf = os.path.join(FIG, name + ".pdf")
    fig.savefig(pdf)
    if shutil.which("gs"):                              # store the fonts in the common form (Type 1C); the wrapped OpenType form gives warnings in some readers
        subprocess.run(["gs", "-q", "-dNOPAUSE", "-dBATCH", "-sDEVICE=pdfwrite", "-dEmbedAllFonts=true", "-dAutoRotatePages=/None", "-dCompatibilityLevel=1.5", "-o", pdf + ".tmp", pdf], check=True)
        os.replace(pdf + ".tmp", pdf)
    fig.savefig(os.path.join(FIG, name + ".png"))
    plt.close(fig)


def label(ax, s, x=-0.18, y=1.02):
    ax.text(x, y, s, transform=ax.transAxes, fontsize=10, fontweight="bold", va="bottom")
