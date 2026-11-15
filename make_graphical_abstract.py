# -*- coding: utf-8 -*-
"""Graphical abstract.

A single panel: the modelled gap between carvedilol and bisoprolol is small in thyrotoxic
AF and large in HFrEF and POAF (not monotonic in inflammatory severity), and is
conditional on carvedilol's assigned pleiotropic efficacy at therapeutic exposure. The
uncertainty bars are the 5th-95th percentiles from the global sensitivity analysis, the
same intervals shown in Table 2 and Figure 3.

Values: consistent_outputs.txt (nominal) and gsa_uncertainty.py (intervals).

Output: figures/graphical_abstract.png (300 dpi)
"""
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

FIG_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), "figures"))

plt.rcParams.update({
    "font.family": "Arial",
    "font.size": 9,
    "mathtext.fontset": "dejavusans",
    "savefig.dpi": 300,
    "figure.dpi": 300,
})

STATES = ["Thyrotoxic AF\n(moderate inflammation)",
          "HFrEF + AF\n(high inflammation)",
          "Post-operative AF\n(extreme inflammation)"]

# nominal index, (5th, 95th) from the 2,000-sample primary GSA range
CARV = [(0.899, (0.895, 0.899)), (0.910, (0.746, 0.926)), (0.575, (0.332, 0.771))]
BISO = [(0.750, (0.700, 0.788)), (0.219, (0.148, 0.300)), (0.093, (0.093, 0.093))]
GAP = [0.149, 0.691, 0.482]

CARV_C, BISO_C = "#c0392b", "#2c6fad"


def yerr(rows):
    nom = np.array([r[0] for r in rows])
    lo = np.array([r[1][0] for r in rows])
    hi = np.array([r[1][1] for r in rows])
    return np.vstack([np.maximum(nom - lo, 0), np.maximum(hi - nom, 0)])


def draw():
    fig, ax = plt.subplots(figsize=(7.4, 4.0))
    x = np.arange(3)
    w = 0.30

    ax.bar(x - w / 2, [c[0] for c in CARV], w, yerr=yerr(CARV), capsize=3.5,
           color=CARV_C, edgecolor="black", linewidth=0.9, label="Carvedilol",
           error_kw={"linewidth": 1.1, "ecolor": "#3a3a3a"})
    ax.bar(x + w / 2, [b[0] for b in BISO], w, yerr=yerr(BISO), capsize=3.5,
           color=BISO_C, edgecolor="black", linewidth=0.9, label="Bisoprolol",
           error_kw={"linewidth": 1.1, "ecolor": "#3a3a3a"})

    # Label the gap above each pair. A connecting arrow between bar tops was tried and
    # discarded: on the two high-contrast states it cut diagonally across the panel.
    for i, gap in enumerate(GAP):
        top = max(CARV[i][1][1], BISO[i][1][1])
        ax.plot([i - w / 2, i - w / 2, i + w / 2, i + w / 2],
                [top + 0.030, top + 0.055, top + 0.055, top + 0.030],
                color="#5a6070", lw=0.9, solid_capstyle="butt")
        ax.text(i, top + 0.068, f"gap +{gap:.2f}", ha="center", va="bottom",
                fontsize=9.5, fontweight="bold", color="#1f2430")

    ax.set_xticks(x)
    ax.set_xticklabels(STATES, fontsize=8.6)
    ax.set_ylabel("AF Protection Index\n(arrhythmic-substrate protection)",
                  fontsize=9.5, fontweight="bold")
    ax.set_ylim(0, 1.12)
    ax.legend(loc="upper right", fontsize=9, frameon=False)
    ax.grid(axis="y", alpha=0.28, linestyle="--", linewidth=0.7)
    ax.set_axisbelow(True)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)

    ax.set_title("A QSP model predicts that beta-blockers differ in AF: a small gap in "
                 "thyrotoxic AF, a large one in HFrEF and POAF",
                 fontsize=10.5, fontweight="bold", pad=26, color="#1f2430")
    ax.text(0.5, 1.045,
            "Conditional on carvedilol's assigned antioxidant and anti-inflammatory efficacy being "
            "near-maximal at therapeutic exposure; a hypothesis for prospective testing",
            transform=ax.transAxes, ha="center", va="bottom",
            fontsize=8.8, color="#4a5060")
    ax.text(0.5, -0.30,
            "Bars: deterministic model output. Error bars: 5th–95th percentile across "
            "2,000 sampled parameterisations per state (conditional on the sampling distribution).",
            transform=ax.transAxes, ha="center", va="top",
            fontsize=7.6, color="#6a7080")

    out = os.path.join(FIG_DIR, "graphical_abstract.png")
    fig.savefig(out, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"wrote {out}")


if __name__ == "__main__":
    os.makedirs(FIG_DIR, exist_ok=True)
    draw()
