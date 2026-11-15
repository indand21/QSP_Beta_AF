# -*- coding: utf-8 -*-
"""Figure 1 — simplified workflow diagram of the QSP model architecture.

Summarises the interactions among the eleven modules. Every module and every
coupling is kept, arranged in five
left-to-right stages — inputs, exposure and target engagement, signalling and
stress, cellular and tissue substrate, endpoints — so the flow reads in one
direction. The two couplings that are not left-to-right are drawn in red and
labelled, because they are the couplings that carry the paper's argument: the
one-way ROS-to-inflammation coupling (no reverse arm is computed), and the direct inflammation penalty
on the AF Protection Index.

Greek letters and subscripts are set in mathtext rather than as Unicode, because
the Arial face used for the rest of the figure has no subscript glyphs.

Output: figures/figure1_architecture.png (300 dpi)
"""
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch

FIG_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), "figures"))

plt.rcParams.update({
    "font.family": "Arial",
    "font.size": 8.5,
    "mathtext.fontset": "dejavusans",
    "savefig.dpi": 300,
    "figure.dpi": 300,
})

FILL = {"input": "#eceef3", "drug": "#dce8f5", "stress": "#fbe2e2",
        "substrate": "#e4edf7", "endpoint": "#dcefe4"}
EDGE = {"input": "#8d93a5", "drug": "#4a7fb5", "stress": "#c0504d",
        "substrate": "#4a7fb5", "endpoint": "#3f8f63"}

BOX_W, BOX_H = 2.75, 1.02
COL = [1.55, 5.15, 9.05, 13.10, 17.00]

# name: (x, y, kind, title, subtitle)
NODES = {
    "dose":  (COL[0], 7.55, "input", "Beta-blocker",
              "carvedilol $\\cdot$ bisoprolol $\\cdot$ metoprolol\npropranolol $\\cdot$ esmolol"),
    "state": (COL[0], 3.55, "input", "Pathophysiological state",
              "thyrotoxic $\\cdot$ HFrEF\npost-operative"),

    "m1":    (COL[1], 7.55, "drug", "1  Pharmacokinetics", "multiple oral dosing / IV"),
    "m2":    (COL[1], 5.55, "drug", "2  Receptor binding",
              "$\\beta_1\\cdot\\beta_2\\cdot\\alpha_1$ occupancy"),

    "m3":    (COL[2], 8.85, "drug", "3  cAMP / PKA", "Gs $\\rightarrow$ adenylyl cyclase"),
    "m4":    (COL[2], 7.35, "drug", "4  HCN / $I_f$", "$\\rightarrow$ heart rate"),
    "m6":    (COL[2], 5.85, "drug", "6  $\\alpha_1\\rightarrow$ IP$_3$", "$\\rightarrow$ Ca$^{2+}$ release"),
    "m5":    (COL[2], 4.05, "stress", "5  Oxidative stress", "NOX2 $\\rightarrow$ ROS"),
    "m7":    (COL[2], 2.05, "stress", "7  Inflammation",
              "NF-$\\kappa$B $\\cdot$ NLRP3\ncytokines $\\cdot$ neutrophils"),

    "m8":    (COL[3], 7.35, "substrate", "8  RyR2 / SR Ca$^{2+}$ leak", "PKA $\\cdot$ CaMKII $\\cdot$ oxidation"),
    "m9":    (COL[3], 5.35, "substrate", "9  DAD risk", "triggered activity"),
    "m10":   (COL[3], 3.35, "substrate", "10  Electrophysiology", "APD $\\cdot$ ERP $\\cdot$ CV $\\cdot$ wavelength"),

    "m12":   (COL[4], 7.35, "endpoint", "12  Safety endpoints",
              "bradycardia $\\cdot$ hypotension\nbronchospasm $\\cdot$ CNS $\\cdot$ AV block"),
    "m11":   (COL[4], 4.35, "endpoint", "11  AF Protection Index",
              "wavelength $\\times$ DAD risk\n$\\times$ inflammation penalty"),
}

# (from, to, curvature) — curvature arcs long diagonals clear of intervening boxes
EDGES = [
    ("dose", "m1", 0.0), ("m1", "m2", 0.0),
    ("state", "m2", 0.0), ("state", "m5", 0.0), ("state", "m7", 0.0),
    ("m2", "m3", -0.12), ("m2", "m4", -0.06), ("m2", "m6", 0.0),
    ("m2", "m5", 0.06), ("m2", "m7", 0.14), ("m2", "m12", -0.20),
    ("m3", "m8", 0.10), ("m4", "m8", 0.0), ("m4", "m9", 0.08),
    ("m6", "m8", -0.08), ("m6", "m9", 0.06),
    ("m5", "m8", -0.14), ("m5", "m10", 0.10),
    ("m7", "m9", -0.16), ("m7", "m10", 0.06),
    ("m8", "m9", 0.0), ("m9", "m11", 0.0), ("m10", "m11", -0.06),
    ("m4", "m12", 0.14),
]

STAGES = [
    (COL[0], "Inputs"),
    (COL[1], "Exposure and\ntarget engagement"),
    (COL[2], "Signalling, oxidative stress\nand inflammation"),
    (COL[3], "Cellular and tissue\nsubstrate"),
    (COL[4], "Endpoints"),
]


def anchor(node, other):
    """Point on the box edge of `node` facing `other`."""
    x, y = NODES[node][0], NODES[node][1]
    ox, oy = NODES[other][0], NODES[other][1]
    dx, dy = ox - x, oy - y
    if abs(dx) * BOX_H >= abs(dy) * BOX_W:
        return (x + (BOX_W / 2) * (1 if dx > 0 else -1),
                y + dy * (BOX_W / 2) / max(abs(dx), 1e-6))
    return (x + dx * (BOX_H / 2) / max(abs(dy), 1e-6),
            y + (BOX_H / 2) * (1 if dy > 0 else -1))


def draw():
    fig, ax = plt.subplots(figsize=(14.6, 6.4))
    ax.set_xlim(-0.05, 18.6)
    ax.set_ylim(0.85, 10.65)
    ax.axis("off")

    for x, label in STAGES:
        ax.text(x, 10.05, label.upper(), ha="center", va="center",
                fontsize=7.8, fontweight="bold", color="#5a6070", linespacing=1.5)
        ax.plot([x - BOX_W / 2, x + BOX_W / 2], [9.62, 9.62],
                color="#c8ccd6", lw=1.0, solid_capstyle="butt")

    for a, b, rad in EDGES:
        ax.add_patch(FancyArrowPatch(
            anchor(a, b), anchor(b, a),
            connectionstyle=f"arc3,rad={rad}", arrowstyle="-|>",
            mutation_scale=8, lw=0.9, color="#9aa1b0",
            shrinkA=0, shrinkB=1.5, zorder=1))

    # ROS -> inflammation: ONE-WAY in the implementation. The reverse arm
    # (inflammation -> NOX2) is not computed; it is represented only by the fixed,
    # state-specific NOX2 / xanthine-oxidase / mitochondrial multipliers.
    x5, y5 = NODES["m5"][0], NODES["m5"][1]
    y7 = NODES["m7"][1]
    ax.add_patch(FancyArrowPatch(
        (x5, y5 - BOX_H / 2), (x5, y7 + BOX_H / 2),
        arrowstyle="-|>", mutation_scale=10, lw=1.7, color="#c0504d",
        shrinkA=1, shrinkB=1, zorder=2))
    ax.text(x5 - 1.62, (y5 + y7) / 2, "ROS → inflammation\n(one-way; no reverse\narm is computed)",
            ha="right", va="center", fontsize=7.2, style="italic", color="#a53f3c",
            linespacing=1.3, zorder=3)

    # the direct inflammation penalty on the index
    pa, pb = anchor("m7", "m11"), anchor("m11", "m7")
    ax.add_patch(FancyArrowPatch(
        pa, pb, connectionstyle="arc3,rad=-0.48", arrowstyle="-|>",
        mutation_scale=10, lw=1.5, color="#c0504d", linestyle=(0, (4.5, 2.2)),
        shrinkA=0, shrinkB=1.5, zorder=2))
    ax.text(13.35, 1.55, "direct inflammation penalty on the index",
            ha="center", va="center", fontsize=7.4, style="italic", color="#a53f3c",
            bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="none", alpha=0.95),
            zorder=3)

    for x, y, kind, title, sub in NODES.values():
        ax.add_patch(FancyBboxPatch(
            (x - BOX_W / 2, y - BOX_H / 2), BOX_W, BOX_H,
            boxstyle="round,pad=0.012,rounding_size=0.11",
            fc=FILL[kind], ec=EDGE[kind], lw=1.3, zorder=4))
        ax.text(x, y + 0.24, title, ha="center", va="center", fontsize=8.6,
                fontweight="bold", color="#1f2430", zorder=5)
        ax.text(x, y - 0.20, sub, ha="center", va="center", fontsize=7.0,
                color="#454b58", linespacing=1.32, zorder=5)

    out = os.path.join(FIG_DIR, "figure1_architecture.png")
    fig.savefig(out, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"wrote {out}")


if __name__ == "__main__":
    os.makedirs(FIG_DIR, exist_ok=True)
    draw()
