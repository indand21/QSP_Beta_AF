"""
make_robustness_figures.py - display items new or corrected in BJP revision 2.

  Figure 4   (replaced) decomposition of carvedilol's advantage over bisoprolol
  Figure S9  (new)      structural robustness scenarios
  Figure S10 (new)      exposure and target engagement

Run after decomposition.py, scenarios.py, exposure.py and gsa_broad.py.
Writes 300 dpi PNG files to figures/ (the manuscript files are the same artwork
saved as LZW-compressed TIFF).
"""
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
OUT = os.path.join(HERE, "outputs")
FIG_DIR = os.path.join(HERE, "figures")
os.makedirs(FIG_DIR, exist_ok=True)

plt.rcParams.update({"font.family": "Arial", "font.size": 9, "axes.edgecolor": "#52514e",
                     "axes.labelcolor": "#0b0b0b", "xtick.color": "#52514e", "ytick.color": "#52514e",
                     "savefig.dpi": 300, "figure.dpi": 150, "mathtext.fontset": "dejavusans"})
INK, INK2, GRID = "#0b0b0b", "#52514e", "#e4e3df"
S1, S2, S3 = "#2a78d6", "#eb6834", "#1baf7a"          # categorical slots 1-3 (validated all-pairs)
STATE_LBL = {"thyrotoxic": "Thyrotoxic AF\n(6 weeks)", "hfref": "HFrEF + AF\n(6 months)", "postop": "POAF\n(72 h)"}
STATES3 = ["thyrotoxic", "hfref", "postop"]


def save(fig, name):
    fig.savefig(os.path.join(FIG_DIR, name + ".png"), dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)


def tidy(ax, grid_axis="y"):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.grid(axis=grid_axis, color=GRID, linewidth=0.7)
    ax.set_axisbelow(True)


# ---------------------------------------------------------------------------
# Figure 4: advantage decomposition
# ---------------------------------------------------------------------------
adv = pd.read_csv(os.path.join(OUT, "decomposition_advantage.csv"))
groups = [("A1", "α$_1$-adrenoceptor blockade", S1), ("AO", "Antioxidant terms", S2),
          ("AI", "Anti-inflammatory terms", S3)]
fig, (axA, axB) = plt.subplots(1, 2, figsize=(9.2, 3.9), gridspec_kw={"width_ratios": [1, 1.25]})
x = np.arange(3)
for i, st in enumerate(STATES3):
    g = adv[adv.state == st].set_index("group")
    bottom = 0.0
    for key, lab, col in groups:
        h = g.loc[key, "shapley"]
        axA.bar(i, h, bottom=bottom, width=0.56, color=col, edgecolor="white", linewidth=2,
                label=lab if i == 0 else None)
        if h > 0.035:
            axA.text(i, bottom + h / 2, f"{h:.2f}", ha="center", va="center", fontsize=8, color="white",
                     fontweight="bold")
        bottom += h
    gap = g["gap"].iloc[0]
    axA.text(i, gap + 0.018, f"+{gap:.2f}", ha="center", va="bottom", fontsize=9, fontweight="bold", color=INK)
axA.set_xticks(x)
axA.set_xticklabels([STATE_LBL[s] for s in STATES3], fontsize=8.5)
axA.set_ylabel("Carvedilol minus bisoprolol\n(AF Protection Index units)", color=INK)
axA.set_ylim(0, 0.98)
axA.set_title("A  Shapley attribution of the difference", loc="left", fontsize=9.5, fontweight="bold", color=INK)
axA.legend(frameon=False, fontsize=8, loc="upper left")
tidy(axA)

off = {"A1": -0.22, "AO": 0.0, "AI": 0.22}
for key, lab, col in groups:
    for i, st in enumerate(STATES3):
        r = adv[(adv.state == st) & (adv.group == key)].iloc[0]
        axB.plot([i + off[key]] * 2, [r.min_pct, r.max_pct], color=col, lw=2, solid_capstyle="round")
        axB.plot(i + off[key], r.shapley_pct, "o", ms=8, color=col, mec="white", mew=1.5, zorder=3,
                 label=lab if i == 0 else None)
        axB.text(i + off[key] + 0.075, r.shapley_pct, f"{r.shapley_pct:.0f}%", va="center", fontsize=7.5, color=INK2)
axB.set_xticks(x)
axB.set_xticklabels([STATE_LBL[s] for s in STATES3], fontsize=8.5)
axB.set_ylabel("Share of the difference (%)", color=INK)
axB.set_ylim(-3, 103)
axB.set_title("B  Shapley share (dot) and range over all 24 activation orders (line)", loc="left",
              fontsize=9.5, fontweight="bold", color=INK)
tidy(axB)
fig.tight_layout()
save(fig, "figure4_advantage_decomposition")

# ---------------------------------------------------------------------------
# Figure S9: scenario robustness heat map (carvedilol minus best comparator)
# ---------------------------------------------------------------------------
sc = pd.read_csv(os.path.join(OUT, "scenarios.csv"))
ids = list(dict.fromkeys(sc.id))
labels = [f"{i}  {sc[sc.id == i].label.iloc[0]}" for i in ids]
M = np.array([[sc[(sc.id == i) & (sc.state == st)].gap_vs_best.iloc[0] for st in STATES3] for i in ids])
R = np.array([[sc[(sc.id == i) & (sc.state == st)].carvedilol_rank.iloc[0] for st in STATES3] for i in ids])
TOP = np.array([[sc[(sc.id == i) & (sc.state == st)].top_agent.iloc[0] for st in STATES3] for i in ids])
cmap = LinearSegmentedColormap.from_list("div", [S2, "#f0efec", S1])
lim = float(np.nanmax(np.abs(M)))
fig, ax = plt.subplots(figsize=(8.6, 15.5))
im = ax.imshow(M, cmap=cmap, norm=TwoSlopeNorm(vmin=-lim, vcenter=0.0, vmax=lim), aspect="auto")
for r in range(M.shape[0]):
    for c in range(3):
        txt = f"{M[r, c]:+.3f}"
        if R[r, c] != 1:
            txt += f"\n{TOP[r, c]} first"
        ax.text(c, r, txt, ha="center", va="center", fontsize=6.4, color=INK,
                fontweight="bold" if R[r, c] != 1 else "normal")
ax.set_xticks(range(3))
ax.set_xticklabels([STATE_LBL[s].replace("\n", " ") for s in STATES3], fontsize=8)
ax.xaxis.tick_top()
ax.set_yticks(range(len(ids)))
ax.set_yticklabels(labels, fontsize=6.6)
for r in range(1, len(ids)):
    if ids[r][0] != ids[r - 1][0]:
        ax.axhline(r - 0.5, color="white", lw=3)
cb = fig.colorbar(im, ax=ax, fraction=0.035, pad=0.02, shrink=0.4)
cb.set_label("Carvedilol minus best comparator\n(AF Protection Index units)", fontsize=8)
ax.tick_params(length=0)
for s in ax.spines.values():
    s.set_visible(False)
save(fig, "figureS9_scenario_robustness")

# ---------------------------------------------------------------------------
# Figure S10: exposure and target engagement
# ---------------------------------------------------------------------------
import qsp_spec as S  # noqa: E402
from qsp_model_v4 import DRUGS, STATES  # noqa: E402
from scenarios import FU  # noqa: E402

fig, axs = plt.subplots(1, 3, figsize=(11.5, 3.8), gridspec_kw={"width_ratios": [1.35, 1, 1]})
ax = axs[0]
ec = np.logspace(0, 5, 101)
scol = {"thyrotoxic": S1, "hfref": S2, "postop": S3}
for st in STATES3:
    sp = S.as_dict(STATES[st])
    comps = {dn: float(S.af_index(S.as_dict(DRUGS[dn], key=dn), sp, st)) for dn in S.STATE_DRUGS[st] if dn != "carvedilol"}
    best = max(comps.values())
    y = []
    for e in ec:
        o = S.Options(pleio_scaling="emax", pleio_ec50_nM=e, scavenging="occupancy")
        y.append(float(S.af_index(S.as_dict(DRUGS["carvedilol"], key="carvedilol"), sp, st, o)) - best)
    ax.plot(ec, y, color=scol[st], lw=2, label=STATE_LBL[st].replace("\n", " "))
ax.axhline(0, color=INK2, lw=0.9)
for xv, lab, yv in [(65.0, "trough 65 nM", 0.93), (155.0, "peak 155 nM", 0.82),
                    (280.0, "SB 211475 IC$_{50}$ 0.28 µM", 0.71),
                    (8100.0, "carvedilol IC$_{50}$ 8.1 µM", 0.93), (20000.0, "NLRP3 study 20 µM", 0.82)]:
    ax.axvline(xv, color="#9a9890", lw=0.8, ls=(0, (3, 2)))
    ax.text(xv * 1.08, yv, lab, fontsize=6.3, color=INK2, ha="left", va="center",
            bbox=dict(fc="white", ec="none", pad=0.4))
ax.set_xscale("log")
ax.set_ylim(-0.45, 1.0)
ax.set_xlabel("Assumed EC$_{50}$ of carvedilol's pleiotropic effects (nM, total plasma)")
ax.set_ylabel("Carvedilol minus best comparator\n(AF Protection Index units)")
ax.set_title("A  Exposure-response replaces occupancy scaling", loc="left", fontsize=9.5, fontweight="bold")
ax.legend(frameon=False, fontsize=7.5, loc="lower left")
tidy(ax)

ax = axs[1]
gs = pd.read_csv(os.path.join(OUT, "gsa_broad_summary.csv"))
data, pos, cols = [], [], []
for i, st in enumerate(STATES3):
    for j, basis in enumerate(["total", "unbound"]):
        z = np.load(os.path.join(OUT, f"gsa_broad_{st}_{basis}.npz"), allow_pickle=True)
        af, drugs = z["af"], list(z["drugs"])
        ic = drugs.index("carvedilol")
        other = [k for k in range(len(drugs)) if k != ic]
        data.append(af[:, ic] - af[:, other].max(1))
        pos.append(i + (-0.18 if j == 0 else 0.18))
        cols.append(S1 if j == 0 else S2)
bp = ax.boxplot(data, positions=pos, widths=0.3, whis=(5, 95), showfliers=False, patch_artist=True,
                medianprops=dict(color="white", lw=1.6))
for patch, c in zip(bp["boxes"], cols):
    patch.set_facecolor(c)
    patch.set_edgecolor(c)
for k, part in enumerate(["whiskers", "caps"]):
    for n, line in enumerate(bp[part]):
        line.set_color(cols[n // 2])
for i, st in enumerate(STATES3):
    for j, basis in enumerate(["total", "unbound"]):
        f = gs[(gs.state == st) & (gs.basis == basis)].carvedilol_top_freq.iloc[0]
        ax.text(i + (-0.18 if j == 0 else 0.18), 0.88, f"{f:.0%}", ha="center", fontsize=7, color=INK2)
ax.text(1, 0.97, "carvedilol ranked first in", ha="center", fontsize=7, color=INK2)
ax.axhline(0, color=INK2, lw=0.9)
ax.set_xticks(range(3))
ax.set_xticklabels([STATE_LBL[s] for s in STATES3], fontsize=8)
ax.set_ylim(-0.35, 1.02)
ax.plot([], [], "s", color=S1, label="total concentration")
ax.plot([], [], "s", color=S2, label="unbound concentration")
ax.legend(frameon=False, fontsize=7.5, loc="lower left")
ax.set_title("B  Broadened GSA, by exposure basis", loc="left", fontsize=9.5, fontweight="bold")
tidy(ax)

ax = axs[2]
me = pd.read_csv(os.path.join(OUT, "matched_engagement.csv"))
for i, st in enumerate(STATES3):
    for j, tg in enumerate([0.5, 0.8, 0.95]):
        g = me[(me.state == st) & (np.isclose(me.target_beta1_occ, tg))].set_index("drug")
        best = g.drop("carvedilol").af_index.max()
        val = g.loc["carvedilol", "af_index"] - best
        ax.bar(i + (j - 1) * 0.25, val, width=0.23, color=[S1, S2, S3][j], edgecolor="white", linewidth=1.5,
               label=f"β$_1$ occupancy {tg:.0%}" if i == 0 else None)
ax.axhline(0, color=INK2, lw=0.9)
ax.set_xticks(range(3))
ax.set_xticklabels([STATE_LBL[s] for s in STATES3], fontsize=8)
ax.set_title("C  Matched β$_1$-adrenoceptor engagement", loc="left", fontsize=9.5, fontweight="bold")
ax.legend(frameon=False, fontsize=7.5, loc="upper left")
ax.set_ylim(-0.05, 0.6)
tidy(ax)
fig.tight_layout()
save(fig, "figureS10_exposure_engagement")
print("figures written to:", FIG_DIR)
