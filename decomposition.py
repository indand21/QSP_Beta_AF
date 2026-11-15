"""
decomposition.py - corrected mechanistic decomposition (BJP revision 2)
=======================================================================
Correction. In the first revision (commit a4a4f52: regenerate_consistent_outputs.py and
generate_manuscript_figures.py, whose decomposition code has since been removed) the
first step of the sequential decomposition, labelled "beta-blockade only", was a
bisoprolol-like drug carrying bisoprolol's assigned anti-inflammatory efficacies
(NF-kB 0.25, TNF 0.30, IL-1b 0.35, IL-6 0.30, IL-10 0.15, NLRP3 0.10), and the second
step ("+ alpha1-blockade") switched to carvedilol's exposure and affinities while keeping
those efficacies. The R1 labels therefore did not describe what was computed.

This script replaces it with two explicitly defined decompositions:

1. ADVANTAGE decomposition (new main Table 3 / Figure 4). Carvedilol's difference from
   bisoprolol is attributed to four parameter groups by swapping each group from
   bisoprolol's values to carvedilol's:
     EXP  exposure and beta-receptor profile: dose, regimen, F, Vd, t1/2, MW, Ki(beta1),
          Ki(beta2), direct HCN block
     A1   alpha1-adrenoceptor affinity
     AO   antioxidant terms: NOX2 suppression, metabolite scavenging
     AI   anti-inflammatory terms: NF-kB, NLRP3, TNF-a, IL-1b, IL-6, IL-10, neutrophil
          stunning, beta-arrestin2 term, adhesion molecules, COX-2
   reported as the Shapley value (mean marginal contribution over all 4! = 24 orders),
   the range across orders, and the single-group swap from bisoprolol.

2. ABSOLUTE decomposition versus no drug (corrected Supplementary Table S4), with pure
   groups: B (beta1/beta2 affinity + HCN block only), A1, AO, AI; sequential in the R1
   order B -> A1 -> AO -> AI, and Shapley.

Outputs: outputs/decomposition_advantage.csv, outputs/decomposition_absolute.csv,
         outputs/decomposition_summary.md
"""
import itertools
import math
import os
import sys

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from qsp_model_v4 import DRUGS, STATES  # noqa: E402
import qsp_spec as S  # noqa: E402

OUT = os.path.join(HERE, "outputs")
EXP = ["dose_mg", "bioavailability", "vd_L", "half_life_h", "mw", "dosing_interval_h",
       "is_iv_infusion", "ki_beta1", "ki_beta2", "hcn_ic50_uM", "hcn_max_block"]
A1 = ["ki_alpha1"]
AO = ["nox2_suppression", "metabolite_fraction", "metabolite_ao_potency"]
AI = ["nfkb_inhibition", "tnf_reduction", "il1b_reduction", "il6_reduction", "il10_induction",
      "nlrp3_inhibition", "neutrophil_stunning", "beta_arrestin2_bias", "cox2_suppression",
      "adhesion_molecule_reduction"]
ADV_GROUPS = {"EXP": EXP, "A1": A1, "AO": AO, "AI": AI}
ADV_LABEL = {"EXP": "Exposure and beta-receptor profile", "A1": "Alpha1-adrenoceptor blockade",
             "AO": "Antioxidant terms", "AI": "Anti-inflammatory terms"}
STATES3 = ["thyrotoxic", "hfref", "postop"]


def shapley(groups, v):
    G = list(groups)
    n = len(G)
    phi = {}
    for g in G:
        others = [x for x in G if x != g]
        s = 0.0
        for k in range(n):
            for Sx in itertools.combinations(others, k):
                w = math.factorial(k) * math.factorial(n - k - 1) / math.factorial(n)
                s += w * (v(set(Sx) | {g}) - v(set(Sx)))
        phi[g] = s
    shares = {g: [] for g in G}
    for order in itertools.permutations(G):
        acc, prev = set(), v(set())
        for g in order:
            acc = acc | {g}
            cur = v(acc)
            shares[g].append(cur - prev)
            prev = cur
    return phi, shares


lines = ["# Corrected mechanistic decomposition (revision 2)", ""]
rows_adv, rows_abs = [], []
carv = None
for st in STATES3:
    sp = S.as_dict(STATES[st])
    carv = S.as_dict(DRUGS["carvedilol"], key="carvedilol")
    biso = S.as_dict(DRUGS["bisoprolol"], key="bisoprolol")
    cache = {}

    def v_adv(Sx, sp=sp, st=st, cache=cache):
        key = frozenset(Sx)
        if key not in cache:
            d = dict(biso)
            for g in Sx:
                for k in ADV_GROUPS[g]:
                    d[k] = carv[k]
            d["key"] = "carvedilol" if "EXP" in Sx else "bisoprolol"
            cache[key] = float(S.af_index(d, sp, st))
        return cache[key]

    phi, inc = shapley(ADV_GROUPS, v_adv)
    gap = v_adv(set(ADV_GROUPS)) - v_adv(set())
    for g in ADV_GROUPS:
        rows_adv.append(dict(state=st, group=g, label=ADV_LABEL[g], bisoprolol=v_adv(set()),
                             carvedilol=v_adv(set(ADV_GROUPS)), gap=gap, shapley=phi[g],
                             shapley_pct=phi[g] / gap * 100, min_pct=min(inc[g]) / gap * 100,
                             max_pct=max(inc[g]) / gap * 100,
                             single_swap=v_adv({g}) - v_adv(set()),
                             single_removal=v_adv(set(ADV_GROUPS)) - v_adv(set(ADV_GROUPS) - {g})))

    # absolute decomposition versus no drug (pure groups, carvedilol PK throughout)
    none = S.untreated_drug()
    cache2 = {}
    ABS = {"B": ["ki_beta1", "ki_beta2", "hcn_max_block"], "A1": A1, "AO": AO, "AI": AI}

    def v_abs(Sx, sp=sp, st=st, cache2=cache2):
        key = frozenset(Sx)
        if key not in cache2:
            d = dict(carv)
            if "B" not in Sx:
                d["ki_beta1"] = 1e6
                d["ki_beta2"] = 1e6
                d["hcn_max_block"] = 0.0
            if "A1" not in Sx:
                d["ki_alpha1"] = 1e6
            if "AO" not in Sx:
                d.update(nox2_suppression=0.0, metabolite_fraction=0.0, metabolite_ao_potency=1.0)
            if "AI" not in Sx:
                d.update({k: 0.0 for k in AI})
            cache2[key] = float(S.af_index(d, sp, st))
        return cache2[key]

    phi2, inc2 = shapley(ABS, v_abs)
    base = float(S.af_index(none, sp, st))
    tot = v_abs(set(ABS)) - v_abs(set())
    seq, acc, prev = {}, set(), v_abs(set())
    for g in ["B", "A1", "AO", "AI"]:
        acc = acc | {g}
        cur = v_abs(acc)
        seq[g] = cur - prev
        prev = cur
    for g in ABS:
        rows_abs.append(dict(state=st, group=g, no_drug=base, all_off=v_abs(set()), full=v_abs(set(ABS)),
                             total=tot, sequential=seq[g], sequential_pct=seq[g] / tot * 100,
                             shapley=phi2[g], shapley_pct=phi2[g] / tot * 100,
                             min_pct=min(inc2[g]) / tot * 100, max_pct=max(inc2[g]) / tot * 100))

adv = pd.DataFrame(rows_adv)
ab = pd.DataFrame(rows_abs)
adv.to_csv(os.path.join(OUT, "decomposition_advantage.csv"), index=False, float_format="%.4f")
ab.to_csv(os.path.join(OUT, "decomposition_absolute.csv"), index=False, float_format="%.4f")

lines += ["## Advantage decomposition (carvedilol minus bisoprolol)", "",
          "| State | Gap | Group | Shapley (index units) | Shapley % | Range across 24 orders % | Single swap from bisoprolol |",
          "|---|---|---|---|---|---|---|"]
for r in adv.itertuples():
    lines.append(f"| {r.state} | {r.gap:+.3f} | {r.label} | {r.shapley:+.3f} | {r.shapley_pct:.0f}% | "
                 f"{r.min_pct:.0f} to {r.max_pct:.0f}% | {r.single_swap:+.3f} |")
lines += ["", "## Absolute decomposition versus no drug (pure groups)", "",
          "| State | Total benefit | Group | Sequential (B->A1->AO->AI) % | Shapley % | Range across 24 orders % |",
          "|---|---|---|---|---|---|"]
for r in ab.itertuples():
    lines.append(f"| {r.state} | {r.total:+.3f} (no drug {r.no_drug:.3f}) | {r.group} | {r.sequential_pct:.1f}% | "
                 f"{r.shapley_pct:.0f}% | {r.min_pct:.0f} to {r.max_pct:.0f}% |")
with open(os.path.join(OUT, "decomposition_summary.md"), "w", encoding="utf-8") as f:
    f.write("\n".join(lines) + "\n")
print("\n".join(lines))
