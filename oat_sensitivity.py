# -*- coding: utf-8 -*-
"""
Local one-at-a-time (OAT) ±20% sensitivity analysis -> Supplementary Figures S1-S3.
One tornado figure per pathophysiological state showing the % change in carvedilol's
AF Protection Index when each key parameter is varied ±20%. Also verifies that the
drug rank-ordering (carvedilol top) is preserved under every perturbation.

Reuses the verified endpoint-evaluation machinery from gsa_inflammation.py.
"""
import os, dataclasses
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from qsp_model_v4 import DRUGS, STATES
from gsa_inflammation import EndpointModel, STATE_ENDPOINT, STATE_DRUGS

FIGDIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "figures")

# (attribute, owner 'drug'/'state', pretty label)
DRUG_PARAMS = [
    ("ki_beta1", "β1-receptor affinity (Ki)"), ("ki_beta2", "β2-receptor affinity (Ki)"),
    ("ki_alpha1", "α1-receptor affinity (Ki)"), ("nfkb_inhibition", "NF-κB inhibition"),
    ("nlrp3_inhibition", "NLRP3 inhibition"), ("tnf_reduction", "TNF-α reduction"),
    ("il1b_reduction", "IL-1β reduction"), ("il6_reduction", "IL-6 reduction"),
    ("il10_induction", "IL-10 induction"), ("nox2_suppression", "NOX2 suppression"),
    ("neutrophil_stunning", "Neutrophil stunning"),
]
STATE_PARAMS = [
    ("nox2_activity", "NOX2 activity (ROS)"), ("xanthine_oxidase", "Xanthine oxidase (ROS)"),
    ("mito_leak", "Mitochondrial leak (ROS)"),
]
STATE_TITLE = {"thyrotoxic": "Thyrotoxic AF (6 wk)", "hfref": "HFrEF + AF (6 mo)",
               "postop": "Post-operative AF (72 h)"}
SUPP_NUM = {"thyrotoxic": "S1", "hfref": "S2", "postop": "S3"}


def idx(drug, state, st_name):
    ep = STATE_ENDPOINT[st_name]
    m = EndpointModel(drug, state, ep); m.run_simulation()
    return m.get_summary_at_time(ep)["af_protection_index"]


def run_state(st_name):
    base_state = STATES[st_name]
    carv = DRUGS["carvedilol"]
    nominal = idx(carv, base_state, st_name)

    rows = []           # (label, low_pct, high_pct)
    rank_ok = 0; rank_tot = 0
    for attr, label in DRUG_PARAMS:
        v = getattr(carv, attr)
        lo_d = dataclasses.replace(carv, **{attr: v*0.8})
        hi_d = dataclasses.replace(carv, **{attr: v*1.2})
        lo = idx(lo_d, base_state, st_name); hi = idx(hi_d, base_state, st_name)
        rows.append((label, (lo-nominal)/nominal*100, (hi-nominal)/nominal*100))
        # rank check: carvedilol still top among all drugs in this state?
        for d, val in [(lo_d, lo), (hi_d, hi)]:
            others = [idx(DRUGS[x], base_state, st_name) for x in STATE_DRUGS[st_name] if x != "carvedilol"]
            rank_tot += 1; rank_ok += (val >= max(others))
    for attr, label in STATE_PARAMS:
        v = getattr(base_state, attr)
        lo_s = dataclasses.replace(base_state, **{attr: v*0.8})
        hi_s = dataclasses.replace(base_state, **{attr: v*1.2})
        lo = idx(carv, lo_s, st_name); hi = idx(carv, hi_s, st_name)
        rows.append((label, (lo-nominal)/nominal*100, (hi-nominal)/nominal*100))
        for s_pert, val in [(lo_s, lo), (hi_s, hi)]:
            others = [idx(DRUGS[x], s_pert, st_name) for x in STATE_DRUGS[st_name] if x != "carvedilol"]
            rank_tot += 1; rank_ok += (val >= max(others))
    return nominal, rows, rank_ok, rank_tot


def tornado(st_name, nominal, rows, ax):
    rows = sorted(rows, key=lambda r: max(abs(r[1]), abs(r[2])))
    y = np.arange(len(rows)); labels=[r[0] for r in rows]
    for i, (_, lo, hi) in enumerate(rows):
        left, right = min(lo, hi), max(lo, hi)
        ax.barh(i, right-left, left=left, color="#4c78a8", edgecolor="black", linewidth=0.4)
    ax.axvline(0, color="black", lw=0.9)
    ax.set_yticks(y); ax.set_yticklabels(labels, fontsize=8)
    ax.set_xlabel("Change in carvedilol AF Protection Index (%)")
    ax.set_title(f"{STATE_TITLE[st_name]}\n(nominal index = {nominal:.3f})", fontsize=10, fontweight="bold")
    ax.grid(axis="x", ls=":", alpha=0.5)


def main():
    summary = {}
    for st in ["thyrotoxic", "hfref", "postop"]:
        nominal, rows, rok, rtot = run_state(st)
        maxswing = max(max(abs(l), abs(h)) for _, l, h in rows)
        summary[st] = (maxswing, rok, rtot)
        fig, ax = plt.subplots(figsize=(7.5, 5))
        tornado(st, nominal, rows, ax)
        fig.suptitle(f"Supplementary Figure {SUPP_NUM[st]}. One-at-a-time ±20% sensitivity "
                     f"of carvedilol's AF Protection Index", fontsize=11, fontweight="bold")
        fig.tight_layout(rect=[0,0,1,0.95])
        out = os.path.join(FIGDIR, f"figure{SUPP_NUM[st]}_oat_{st}.png")
        fig.savefig(out, dpi=200, bbox_inches="tight"); plt.close(fig)
        print(f"{SUPP_NUM[st]} {st:11s}: max |swing| = {maxswing:5.1f}% | "
              f"rank preserved {rok}/{rtot} | wrote {os.path.basename(out)}")
    allmax = max(v[0] for v in summary.values())
    allrank = all(v[1]==v[2] for v in summary.values())
    print(f"\nOverall: max |AF index change| under ±20% OAT = {allmax:.1f}%  "
          f"(text claims <15%: {'HOLDS' if allmax<15 else 'DOES NOT HOLD'})")
    print(f"Rank-ordering (carvedilol top) preserved in ALL perturbations: {allrank}")


if __name__ == "__main__":
    main()
