"""Common plotting style for the v5 sensitivity talk figures.

Every figure of the talk is redrawn with this module so samples keep one colour,
one legend label and one marker convention across slides:
- expected yields (MC scaled to N_Z = 6e12) are filled histograms or stacks;
- MC or toy data are black points with Poisson/weight errors;
- fitted or model curves are solid lines, components dashed.
"""

import os
from pathlib import Path
import tempfile

os.environ.setdefault("MPLCONFIGDIR", str(Path(tempfile.gettempdir()) / "lblgamma-mplconfig"))

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import mplhep as hep
import numpy as np

HERE = Path(__file__).resolve().parent
TALK = HERE.parent
REPO = TALK.parents[1]
FIGDIR = TALK / "figures"

COLORS = {
    "signal": "#c0392b",      # Lb -> Lambda gamma (HELAMP physics)
    "phsp": "#7f7f7f",        # Lb -> Lambda gamma phase space
    "zbb": "#1f5fa8",
    "zcc": "#3a9d5d",
    "zss": "#e6a23c",
    "background": "#1f5fa8",  # Zbb+Zcc+Zss mixture
    "lambda_pi0": "#8e44ad",
    "lambda_eta": "#d35d9c",
    "data": "black",
    "fit": "#c0392b",
    "comb": "#1f5fa8",
    "aux": "#555555",
}
LABELS = {
    "signal": r"$\Lambda_b\to\Lambda\gamma$",
    "phsp": r"$\Lambda_b\to\Lambda\gamma$ (PHSP)",
    "zbb": r"$Z\to b\bar b$",
    "zcc": r"$Z\to c\bar c$",
    "zss": r"$Z\to s\bar s$",
    "background": r"$Z\to b\bar b+c\bar c+s\bar s$",
    "lambda_pi0": r"$\Lambda_b\to\Lambda\pi^0$",
    "lambda_eta": r"$\Lambda_b\to\Lambda\eta$",
}
STACK_ORDER = ("zss", "zcc", "zbb", "lambda_eta", "lambda_pi0", "signal")
DETECTOR = "FCC-ee IDEA (Delphes)"
LUMI = r"$N_Z=6\times10^{12}$"

SINGLE = (6.4, 4.6)
WIDE = (12.0, 4.6)
SQUARE = (5.6, 5.0)


def setup():
    plt.style.use(hep.style.LHCb2)
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "mathtext.fontset": "dejavusans",
        "font.size": 13,
        "axes.labelsize": 14,
        "axes.titlesize": 13,
        "xtick.labelsize": 12,
        "ytick.labelsize": 12,
        "legend.fontsize": 11,
        "legend.frameon": False,
        "lines.linewidth": 1.8,
        "lines.marker": "",
        "axes.linewidth": 1.2,
        # LHCb2 draws 20/10-pt ticks, which cross bars at slide size.
        **{f"{a}tick.{w}.size": v for a in "xy" for w, v in (("major", 7), ("minor", 3.5))},
        **{f"{a}tick.{w}.width": v for a in "xy" for w, v in (("major", 1.1), ("minor", 0.8))},
        "figure.dpi": 100,
        "savefig.dpi": 200,
        "axes.prop_cycle": matplotlib.cycler(color=[COLORS[k] for k in
                                                    ("signal", "zbb", "zcc", "zss", "lambda_pi0", "lambda_eta", "aux")]),
    })


setup()


def label(ax, sub=None, loc="left", prelim=False):
    """Experiment label in the top-left corner inside the axes (sub: second line, e.g. selection)."""
    x, ha = (0.03, "left") if loc == "left" else (0.97, "right")
    txt = DETECTOR + ("  " + r"$\it{Preliminary}$" if prelim else "")
    ax.text(x, 0.96, txt, transform=ax.transAxes, ha=ha, va="top", fontsize=11, fontweight="bold")
    if sub:
        ax.text(x, 0.885, sub, transform=ax.transAxes, ha=ha, va="top", fontsize=10, color="0.25")


def headroom(ax, frac=1.35, log=False):
    lo, hi = ax.get_ylim()
    if log:
        ax.set_ylim(lo, lo * (hi / lo) ** frac)
    else:
        ax.set_ylim(lo, hi * frac)


def points(ax, edges, counts, errors=None, label="MC", color="black", **kw):
    c = 0.5 * (edges[1:] + edges[:-1])
    err = np.sqrt(np.maximum(counts, 0)) if errors is None else errors
    keep = counts > 0
    ax.errorbar(c[keep], counts[keep], yerr=err[keep], xerr=0.5 * np.diff(edges)[keep], fmt="o", ms=3.5,
                color=color, elinewidth=1.1, capsize=0, label=label, **kw)


def stack(ax, edges, comps, order=STACK_ORDER, labels=None, alpha=0.85):
    """comps: dict key -> counts per bin; draws filled stack bottom-up following `order`."""
    base = np.zeros(len(edges) - 1)
    for k in order:
        if k not in comps:
            continue
        top = base + comps[k]
        ax.stairs(top, edges, baseline=base, fill=True, color=COLORS.get(k), alpha=alpha,
                  label=(labels or LABELS).get(k, k))
        base = top
    ax.stairs(base, edges, color="black", lw=0.8)
    return base


def save(fig, name, outdir=None):
    out = Path(outdir or FIGDIR)
    out.mkdir(parents=True, exist_ok=True)
    fig.savefig(out / name, bbox_inches="tight", pad_inches=0.08)
    plt.close(fig)
    return out / name
