"""Common figure style: Times-metric serif (Nimbus Roman, the URW clone of Times),
black ticks and labels, 1000 dpi, PDF and PNG output."""

import os
import shutil
import subprocess

import matplotlib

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


def save(fig, name, width=None):
    """width: printed width in inches; the figure is redrawn until its trimmed width equals it, so that all sizes in points are the printed ones"""
    for _ in range(4 if width else 0):
        w = fig.get_tightbbox(fig.canvas.get_renderer()).width + 0.04
        fig.set_figwidth(fig.get_figwidth() + width - w)
        fig.canvas.draw()
    pdf = os.path.join(FIG, name + ".pdf")
    fig.savefig(pdf)
    if shutil.which("gs"):                              # store the fonts in the common form (Type 1C); the wrapped OpenType form gives warnings in some readers
        subprocess.run(["gs", "-q", "-dNOPAUSE", "-dBATCH", "-sDEVICE=pdfwrite", "-dEmbedAllFonts=true", "-dAutoRotatePages=/None", "-dCompatibilityLevel=1.5", "-o", pdf + ".tmp", pdf], check=True)
        os.replace(pdf + ".tmp", pdf)
    fig.savefig(os.path.join(FIG, name + ".png"))
    plt.close(fig)


def label(ax, s, x=-0.18, y=1.02):
    ax.text(x, y, s, transform=ax.transAxes, fontsize=10, fontweight="bold", va="bottom")
