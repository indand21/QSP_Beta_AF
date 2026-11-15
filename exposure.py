"""
exposure.py - exposure and target engagement (BJP revision 2; Reviewer 1, point 3)
==================================================================================
1. Exposure table: modelled steady-state trough concentration (total, as used by the
   model), fraction unbound (prescribing information), the corresponding unbound
   concentration, and beta1/beta2/alpha1 occupancy on each basis.
2. Matched target engagement: every agent's binding concentration is set so that
   steady-state beta1-adrenoceptor occupancy is identical across agents (50%, 80%, 95%),
   so that differences in the AF Protection Index reflect assigned intrinsic efficacy
   rather than dose selection.
3. Exposure-response of the pleiotropic effects: instead of scaling carvedilol's
   antioxidant and anti-inflammatory efficacies by beta-occupancy, drive them by an
   Emax function of concentration, E = C / (EC50 + C) (metabolite scavenging included),
   and find the EC50 above which
   carvedilol loses first rank. Done (a) for carvedilol only, comparators nominal, and
   (b) symmetrically for every agent with a common EC50; on total and unbound bases.
   The thresholds are set against the concentrations at which the effects were shown
   in vitro (carvedilol: lipid-peroxidation IC50 8.1 uM, Yue et al., 1992; NLRP3
   inhibition at 20 uM, Wong et al., 2018).

Outputs: outputs/exposure_table.csv, outputs/matched_engagement.csv,
         outputs/emax_threshold.csv, outputs/exposure_summary.md
"""
import copy
import dataclasses
import os
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from qsp_model_v4 import DRUGS, STATES  # noqa: E402
import qsp_spec as S  # noqa: E402
from scenarios import FU, ALL  # noqa: E402

OUT = os.path.join(HERE, "outputs")
STATES3 = ["thyrotoxic", "hfref", "postop"]
REGIMEN = {"carvedilol": "25 mg twice daily (oral, immediate release)",
           "bisoprolol": "5 mg once daily (oral)",
           "metoprolol": "100 mg twice daily (oral, tartrate, immediate release)",
           "propranolol": "80 mg three times daily (oral, immediate release)",
           "esmolol": "100 µg·kg⁻¹·min⁻¹ (continuous intravenous infusion)"}
lines = []


def log(s=""):
    print(s)
    lines.append(s)


def occ(c, ki, ne, ki_ne):
    return (c / ki) / (1 + ne / ki_ne + c / ki)


# ---------------------------------------------------------------------------
# 1. Exposure table (POAF endpoint; trough at 72 h)
# ---------------------------------------------------------------------------
rows = []
for st in STATES3:
    sp = S.as_dict(STATES[st])
    ne = S.NE_BASAL_nM * sp["catecholamine_fold"]
    for dn in S.STATE_DRUGS[st]:
        dp = S.as_dict(DRUGS[dn], key=dn)
        t = S.ENDPOINT_H[st]
        c = float(S.plasma_conc_nM(dp, t))
        # peak in the last dosing interval
        if dp["is_iv_infusion"]:
            cpk = c
        else:
            ts = np.linspace(t - dp["dosing_interval_h"], t, 721)
            cpk = float(max(S.plasma_conc_nM(dp, float(x)) for x in ts))
        cu = c * FU[dn]
        rows.append(dict(state=st, drug=dn, regimen=REGIMEN[dn], C_trough_total_nM=c, C_peak_total_nM=cpk,
                         fu=FU[dn], C_trough_unbound_nM=cu,
                         beta1_occ_total=occ(c, dp["ki_beta1"], ne, 300), beta1_occ_unbound=occ(cu, dp["ki_beta1"], ne, 300),
                         beta2_occ_total=occ(c, dp["ki_beta2"], ne, 500), beta2_occ_unbound=occ(cu, dp["ki_beta2"], ne, 500),
                         alpha1_occ_total=occ(c, dp["ki_alpha1"], ne, 50), alpha1_occ_unbound=occ(cu, dp["ki_alpha1"], ne, 50)))
ex = pd.DataFrame(rows)
ex.to_csv(os.path.join(OUT, "exposure_table.csv"), index=False, float_format="%.4g")
log("## 1. Exposure and occupancy at the POAF endpoint (72 h, trough)")
log("| Agent | Regimen | C trough, total (nM) | C peak, total (nM) | fu | C trough, unbound (nM) | beta1 occ total / unbound | alpha1 occ total / unbound |")
log("|---|---|---|---|---|---|---|---|")
for r in ex[ex.state == "postop"].itertuples():
    log(f"| {r.drug} | {r.regimen} | {r.C_trough_total_nM:.1f} | {r.C_peak_total_nM:.1f} | {r.fu:.2f} | {r.C_trough_unbound_nM:.2f} | "
        f"{r.beta1_occ_total:.3f} / {r.beta1_occ_unbound:.3f} | {r.alpha1_occ_total:.3f} / {r.alpha1_occ_unbound:.3f} |")


# ---------------------------------------------------------------------------
# 2. Matched beta1 engagement
# ---------------------------------------------------------------------------
def conc_for_beta1_occ(target, ki_b1, ne):
    # invert occ = x/(1 + n + x), x = C/Ki
    n = ne / 300.0
    x = target * (1 + n) / (1 - target)
    return x * ki_b1


rows = []
for target in [0.50, 0.80, 0.95]:
    for st in STATES3:
        sp = S.as_dict(STATES[st])
        ne = S.NE_BASAL_nM * sp["catecholamine_fold"]
        v = {}
        for dn in S.STATE_DRUGS[st]:
            dp = S.as_dict(DRUGS[dn], key=dn)
            c = conc_for_beta1_occ(target, dp["ki_beta1"], ne)
            r = S.evaluate(dp, sp, S.ENDPOINT_H[st], conc_override=np.float64(c))
            v[dn] = float(r["af_protection_index"])
            rows.append(dict(target_beta1_occ=target, state=st, drug=dn, binding_conc_nM=c,
                             beta1_occ=float(r["beta1_drug_occ"]), beta2_occ=float(r["beta2_drug_occ"]),
                             alpha1_occ=float(r["alpha1_drug_occ"]), pleiotropic_scaler=float(r["pleiotropic_scaler"]),
                             af_index=v[dn]))
me = pd.DataFrame(rows)
me.to_csv(os.path.join(OUT, "matched_engagement.csv"), index=False, float_format="%.4g")
log("\n## 2. Matched beta1-adrenoceptor engagement (binding concentration set per agent)")
log("| beta1 occupancy | State | Ranking | Carvedilol - bisoprolol | Carvedilol - best comparator |")
log("|---|---|---|---|---|")
for (tg, st), g in me.groupby(["target_beta1_occ", "state"], sort=False):
    v = dict(zip(g.drug, g.af_index))
    order = sorted(v, key=lambda d: -v[d])
    best = max([d for d in v if d != "carvedilol"], key=lambda d: v[d])
    log(f"| {tg:.0%} | {st} | {' > '.join(order)} | {v['carvedilol'] - v['bisoprolol']:+.3f} | {v['carvedilol'] - v[best]:+.3f} ({best}) |")


# ---------------------------------------------------------------------------
# 3. Emax exposure-response for pleiotropic effects: threshold EC50
# ---------------------------------------------------------------------------
EC50_GRID = np.logspace(-1, 5, 241)   # 0.1 nM .. 100 uM


def af_all(st, mode, ec50, basis):
    """mode 'carvedilol_only' or 'symmetric'; basis 'total' or 'unbound'."""
    sp = S.as_dict(STATES[st])
    v = {}
    for dn in S.STATE_DRUGS[st]:
        dp = S.as_dict(DRUGS[dn], key=dn)
        if mode == "symmetric" or dn == "carvedilol":
            o = S.Options(pleio_scaling="emax", pleio_ec50_nM=ec50, scavenging="occupancy",
                          exposure=basis, fu=FU if basis == "unbound" else None)
            # receptor binding itself stays on the nominal total basis unless basis == 'unbound'
        else:
            o = S.Options()
        v[dn] = float(S.af_index(dp, sp, st, o))
    return v


rows = []
for basis in ["total", "unbound"]:
    for mode in ["carvedilol_only", "symmetric"]:
        for st in STATES3:
            thr = np.nan
            prev_first = None
            for ec in EC50_GRID:
                v = af_all(st, mode, ec, basis)
                first = max(v, key=lambda d: v[d]) == "carvedilol"
                if prev_first is True and not first:
                    thr = ec
                    break
                prev_first = first
            c_carv = float(S.plasma_conc_nM(S.as_dict(DRUGS["carvedilol"], key="carvedilol"), S.ENDPOINT_H[st]))
            if basis == "unbound":
                c_carv *= FU["carvedilol"]
            v_lit = af_all(st, mode, 8100.0, basis)
            order_lit = sorted(v_lit, key=lambda d: -v_lit[d])
            rows.append(dict(basis=basis, mode=mode, state=st, ec50_threshold_nM=thr,
                             carvedilol_conc_nM=c_carv,
                             threshold_over_conc=thr / c_carv if np.isfinite(thr) else np.nan,
                             ranking_at_ec50_8100nM=" > ".join(order_lit),
                             carv_index_at_8100nM=v_lit["carvedilol"]))
em = pd.DataFrame(rows)
em.to_csv(os.path.join(OUT, "emax_threshold.csv"), index=False, float_format="%.4g")
log("\n## 3. Emax exposure-response: EC50 above which carvedilol loses first rank")
log("| Concentration basis | Applied to | State | Threshold EC50 (nM) | Carvedilol trough conc (nM) | Ranking if EC50 = 8.1 uM (Yue 1992 IC50) |")
log("|---|---|---|---|---|---|")
for r in em.itertuples():
    thr = f"{r.ec50_threshold_nM:.3g}" if np.isfinite(r.ec50_threshold_nM) else "not reached (<= 100 uM)"
    log(f"| {r.basis} | {r.mode} | {r.state} | {thr} | {r.carvedilol_conc_nM:.3g} | {r.ranking_at_ec50_8100nM} |")

with open(os.path.join(OUT, "exposure_summary.md"), "w", encoding="utf-8") as f:
    f.write("# Exposure and target engagement (revision 2)\n\n" + "\n".join(lines) + "\n")
