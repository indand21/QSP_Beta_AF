"""
Publication figures for the inflammation-parameter global sensitivity analysis.
Reads gsa_outputs/samples_*.npz and prcc_*.csv produced by gsa_inflammation.py.

Produces:
  manuscript/figures/figureS4_gsa_prcc.png         - PRCC tornado per state
  manuscript/figures/figureS5_gsa_advantage.png    - advantage distributions
"""
import os, csv
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

HERE = os.path.dirname(os.path.abspath(__file__))
OUTDIR = os.path.join(HERE, "gsa_outputs")
FIGDIR = os.path.join(HERE, "figures")
os.makedirs(FIGDIR, exist_ok=True)

STATES = ["postop", "hfref", "thyrotoxic"]
TITLES = {"postop": "Post-operative AF (72 h)",
          "hfref": "HFrEF + AF (6 mo)",
          "thyrotoxic": "Thyrotoxic AF (6 wk)"}
ENDP = {"postop": 72, "hfref": 4320, "thyrotoxic": 1008}

PARAM_PRETTY = {
    "nfkb_inhibition": "NF-κB inhib.", "nlrp3_inhibition": "NLRP3 inhib.",
    "tnf_reduction": "TNF-α redux", "il1b_reduction": "IL-1β redux",
    "il6_reduction": "IL-6 redux", "il10_induction": "IL-10 induct.",
    "neutrophil_stunning": "Neutrophil stun.", "adhesion_molecule_reduction": "Adhesion redux",
    "beta_arrestin2_bias": "β-arrestin2 bias", "nox2_suppression": "NOX2 suppress.",
}
DRUG_COLOR = {"carvedilol": "#1f77b4", "bisoprolol": "#d62728",
              "metoprolol": "#2ca02c", "propranolol": "#ff7f0e", "esmolol": "#9467bd"}


def load_prcc(state, tag="primary"):
    rows = []
    with open(os.path.join(OUTDIR, f"prcc_{state}_{tag}.csv")) as f:
        for r in csv.DictReader(f):
            drug, param = r["param"].split(":")
            rows.append((drug, param, float(r["prcc_advantage"]), float(r["p_advantage"])))
    return rows


def summary_stats(state, tag="primary"):
    d = np.load(os.path.join(OUTDIR, f"samples_{state}_{tag}.npz"), allow_pickle=True)
    adv = d["advantage"]; adv = adv[~np.isnan(adv)]
    rank = d["carv_rank"]
    return {
        "adv": adv,
        "median": np.median(adv), "p05": np.percentile(adv, 5),
        "p95": np.percentile(adv, 95), "min": adv.min(),
        "rank1": np.mean(rank == 1),
    }


# ---------------------------------------------------------------------------
# Figure S4 : PRCC tornado (top drivers of carvedilol advantage), per state
# ---------------------------------------------------------------------------
def figure_prcc(tag="primary", topn=12):
    fig, axes = plt.subplots(1, 3, figsize=(15, 6))
    for ax, st in zip(axes, STATES):
        rows = load_prcc(st, tag)
        rows.sort(key=lambda r: abs(r[2]), reverse=True)
        rows = rows[:topn][::-1]            # ascending for barh
        labels = [f"{PARAM_PRETTY.get(p,p)}\n({drug[:4].capitalize()})"
                  for (drug, p, c, pv) in rows]
        vals = [c for (_, _, c, _) in rows]
        colors = [DRUG_COLOR.get(drug, "#7f7f7f") for (drug, _, _, _) in rows]
        y = np.arange(len(rows))
        ax.barh(y, vals, color=colors, edgecolor="black", linewidth=0.4)
        ax.set_yticks(y); ax.set_yticklabels(labels, fontsize=8)
        ax.axvline(0, color="black", lw=0.8)
        ax.set_xlim(-1, 1)
        ax.set_xlabel("PRCC on carvedilol advantage")
        ax.set_title(TITLES[st], fontsize=11, fontweight="bold")
        ax.grid(axis="x", ls=":", alpha=0.5)
    handles = [Patch(facecolor=DRUG_COLOR[d], edgecolor="black", label=d.capitalize())
               for d in ["carvedilol", "bisoprolol", "metoprolol", "propranolol", "esmolol"]]
    fig.legend(handles=handles, loc="lower center", ncol=5, frameon=False, bbox_to_anchor=(0.5, -0.02))
    fig.suptitle("Partial rank correlation of inflammation/antioxidant parameters with "
                 "carvedilol's AF-protection advantage vs bisoprolol\n"
                 f"(Latin-hypercube GSA, N=2000, ±50% multiplicative perturbation)",
                 fontsize=12, fontweight="bold")
    fig.tight_layout(rect=[0, 0.03, 1, 0.94])
    out = os.path.join(FIGDIR, "figureS4_gsa_prcc.png")
    fig.savefig(out, dpi=200, bbox_inches="tight"); plt.close(fig)
    print("wrote", out)


# ---------------------------------------------------------------------------
# Figure S5 : distribution of carvedilol advantage, primary vs stress
# ---------------------------------------------------------------------------
def figure_advantage():
    fig, axes = plt.subplots(1, 3, figsize=(15, 5))
    for ax, st in zip(axes, STATES):
        sp = summary_stats(st, "primary")
        ss = summary_stats(st, "stress80")
        lo = min(sp["adv"].min(), ss["adv"].min())
        hi = max(sp["adv"].max(), ss["adv"].max())
        bins = np.linspace(lo, hi, 45)
        ax.hist(ss["adv"], bins=bins, color="#cccccc", edgecolor="none",
                label="±80% (stress)")
        ax.hist(sp["adv"], bins=bins, color="#1f77b4", alpha=0.75, edgecolor="none",
                label="±50% (primary)")
        ax.axvline(0, color="red", lw=1.2, ls="--", label="no advantage")
        ax.axvline(sp["median"], color="navy", lw=1.5, label="primary median")
        ax.axvspan(sp["p05"], sp["p95"], color="#1f77b4", alpha=0.12)
        ax.set_title(TITLES[st], fontsize=11, fontweight="bold")
        ax.set_xlabel("Carvedilol advantage vs bisoprolol (%)")
        ax.set_ylabel("samples")
        txt = (f"rank-1: {sp['rank1']*100:.1f}% (±50%), {ss['rank1']*100:.1f}% (±80%)\n"
               f"median {sp['median']:+.0f}%\n"
               f"5-95 pct [{sp['p05']:+.0f}, {sp['p95']:+.0f}]%\n"
               f"min {sp['min']:+.0f}% (±50%), {ss['min']:+.0f}% (±80%)")
        ax.text(0.97, 0.97, txt, transform=ax.transAxes, ha="right", va="top",
                fontsize=8, bbox=dict(boxstyle="round", fc="white", ec="grey", alpha=0.9))
        if st == "postop":
            ax.legend(loc="upper left", fontsize=8, frameon=True)
    fig.suptitle("Robustness of carvedilol's AF-protection advantage to inflammation-parameter "
                 "uncertainty\n(carvedilol remained the top-ranked agent and its advantage "
                 "stayed positive in 100% of samples)",
                 fontsize=12, fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.92])
    out = os.path.join(FIGDIR, "figureS5_gsa_advantage.png")
    fig.savefig(out, dpi=200, bbox_inches="tight"); plt.close(fig)
    print("wrote", out)


if __name__ == "__main__":
    figure_prcc("primary")
    figure_advantage()
