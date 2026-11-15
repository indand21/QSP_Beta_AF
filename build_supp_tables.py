"""Write the Supporting-Information tables as Markdown, directly from the
result files, so no number in them is transcribed by hand.
Output: outputs/supp_tables.md"""
import os

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "outputs")
ST = ["thyrotoxic", "hfref", "postop"]
STN = {"thyrotoxic": "Thyrotoxic AF", "hfref": "HFrEF + AF", "postop": "POAF"}
DN = {"carvedilol": "Carvedilol", "bisoprolol": "Bisoprolol", "metoprolol": "Metoprolol",
      "propranolol": "Propranolol", "esmolol": "Esmolol"}
L = []

# ---------------- S4 (corrected) ----------------
ab = pd.read_csv(os.path.join(OUT, "decomposition_absolute.csv"))
GN = {"B": "β-blockade (β₁/β₂ affinity and direct HCN block only)", "A1": "α₁-blockade",
      "AO": "Antioxidant terms", "AI": "Anti-inflammatory terms"}
L += ["<!--S4-->", "| State (untreated index; carvedilol benefit) | Mechanism group | Sequential share, order β → α₁ → antioxidant → anti-inflammatory | Shapley share | Range across the 24 activation orders |",
      "|---|---|---:|---:|---:|"]
for st in ST:
    g = ab[ab.state == st]
    first = True
    for r in g.itertuples():
        lab = f"{STN[st]} ({r.no_drug:.3f}; +{r.total:.3f})" if first else ""
        first = False
        L.append(f"| {lab} | {GN[r.group]} | {r.sequential_pct:.0f}% | {r.shapley_pct:.0f}% | {r.min_pct:.0f}–{r.max_pct:.0f}% |")

# ---------------- S13 scenarios ----------------
sc = pd.read_csv(os.path.join(OUT, "scenarios.csv"))
L += ["", "<!--S13-->", "| ID | Assumption changed | Thyrotoxic AF | HFrEF + AF | POAF |", "|---|---|---|---|---|"]
for sid, g in sc.groupby("id", sort=False):
    g = g.set_index("state")
    cells = []
    for st in ST:
        r = g.loc[st]
        c = f"{r.gap_vs_bisoprolol:+.3f} / {r.gap_vs_best:+.3f}"
        if r.carvedilol_rank != 1:
            c += f" **(rank {int(r.carvedilol_rank)}; {DN[r.top_agent].lower()} first)**"
        cells.append(c)
    L.append(f"| {sid} | {g['label'].iloc[0]} | " + " | ".join(cells) + " |")

# ---------------- S14 exposure ----------------
ex = pd.read_csv(os.path.join(OUT, "exposure_table.csv"))
L += ["", "<!--S14A-->", "| Agent and regimen | Total trough (nM) | Total peak (nM) | Fraction unbound | Unbound trough (nM) | β₁ occupancy, total / unbound | α₁ occupancy, total / unbound |",
      "|---|---:|---:|---:|---:|---:|---:|"]
for r in ex[ex.state == "postop"].itertuples():
    L.append(f"| {DN[r.drug]}, {r.regimen} | {r.C_trough_total_nM:.1f} | {r.C_peak_total_nM:.1f} | {r.fu:.2f} | {r.C_trough_unbound_nM:.2f} | "
             f"{r.beta1_occ_total:.3f} / {r.beta1_occ_unbound:.3f} | {r.alpha1_occ_total:.3f} / {r.alpha1_occ_unbound:.3f} |")
me = pd.read_csv(os.path.join(OUT, "matched_engagement.csv"))
L += ["", "<!--S14B-->", "| β₁ occupancy (all agents) | State | Ranking | Carvedilol − bisoprolol | Carvedilol − best comparator |", "|---|---|---|---:|---:|"]
for (tg, st), g in me.groupby(["target_beta1_occ", "state"], sort=False):
    v = dict(zip(g.drug, g.af_index))
    order = sorted(v, key=lambda d: -v[d])
    best = max([d for d in v if d != "carvedilol"], key=lambda d: v[d])
    L.append(f"| {tg:.0%} | {STN[st]} | {' > '.join(DN[d] for d in order)} | {v['carvedilol'] - v['bisoprolol']:+.3f} | "
             f"{v['carvedilol'] - v[best]:+.3f} ({DN[best].lower()}) |")
em = pd.read_csv(os.path.join(OUT, "emax_threshold.csv"))
ML = {"carvedilol_only": "carvedilol only", "symmetric": "all agents, common EC₅₀"}
L += ["", "<!--S14C-->", "| Concentration basis | Exposure–response applied to | State | EC₅₀ at which carvedilol loses first rank (nM) | Carvedilol trough concentration (nM) | Ranking if EC₅₀ = 8.1 µM |",
      "|---|---|---|---:|---:|---|"]
for r in em.itertuples():
    thr = f"{r.ec50_threshold_nM:.3g}" if np.isfinite(r.ec50_threshold_nM) else "not reached (≤ 100 µM)"
    L.append(f"| {r.basis} | {ML[r.mode]} | {STN[r.state]} | {thr} | {r.carvedilol_conc_nM:.3g} | "
             f"{' > '.join(DN[d] for d in r.ranking_at_ec50_8100nM.split(' > '))} |")

# ---------------- S15 broad GSA ----------------
gs = pd.read_csv(os.path.join(OUT, "gsa_broad_summary.csv"))
L += ["", "<!--S15-->", "| Exposure basis | State | Carvedilol ranked first | Other agents ranked first | Carvedilol − bisoprolol, median (5th–95th percentile) | Carvedilol − best comparator, median (5th percentile) |",
      "|---|---|---:|---|---|---|"]
for r in gs.itertuples():
    others = []
    for d in ["bisoprolol", "metoprolol", "propranolol", "esmolol"]:
        f = getattr(r, f"top_freq_{d}", np.nan)
        if isinstance(f, float) and np.isfinite(f) and f > 0:
            others.append(f"{DN[d].lower()} {f:.1%}")
    L.append(f"| {r.basis} | {STN[r.state]} | {r.carvedilol_top_freq:.1%} | {', '.join(others) or 'none'} | "
             f"{r.gap_vs_biso_median:+.3f} ({r.gap_vs_biso_p5:+.3f} to {r.gap_vs_biso_p95:+.3f}) | {r.gap_vs_best_median:+.3f} ({r.gap_vs_best_p5:+.3f}) |")

with open(os.path.join(OUT, "supp_tables.md"), "w", encoding="utf-8") as f:
    f.write("\n".join(L) + "\n")
print("\n".join(L))
