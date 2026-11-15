"""
scenarios.py - structural robustness analysis (BJP revision 2; Reviewer 1, points 2, 3, 7)
==========================================================================================
The R1 global sensitivity analysis multiplied nominally NON-ZERO efficacy parameters by
factors in [0.5, 1.5]; zero-valued parameters stayed zero and the model structure was
fixed. This script asks instead which ASSUMPTIONS the ranking needs, by re-running the
nominal model under explicit alternatives, one at a time:

  A  equalised efficacy between agents
  B  removal of individual carvedilol-specific effects
  C  plausible non-zero values for parameters that are fixed at zero
  D  alternative endpoint weights and functional forms of the AF Protection Index
  E  removal of clipping thresholds and caps
  F  alternative pathway couplings, including an explicit inflammation -> ROS arm
  G  pharmacokinetic and exposure assumptions
  H  implementation choices disclosed in the specification (Supplementary Methods S1)

For every scenario and state it records each agent's index at the condition-specific
endpoint, the ranking, carvedilol's rank, and carvedilol's difference from bisoprolol
and from the best comparator. Output: outputs/scenarios.csv, outputs/scenarios_summary.md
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

OUT = os.path.join(HERE, "outputs")
os.makedirs(OUT, exist_ok=True)

# Fraction unbound in plasma (prescribing information; see exposure.py for sources).
FU = {"carvedilol": 0.02, "bisoprolol": 0.70, "metoprolol": 0.88, "propranolol": 0.10, "esmolol": 0.45}

AI = ["nfkb_inhibition", "nlrp3_inhibition", "tnf_reduction", "il1b_reduction", "il6_reduction",
      "il10_induction", "neutrophil_stunning", "beta_arrestin2_bias", "cox2_suppression",
      "adhesion_molecule_reduction"]
AO = ["nox2_suppression", "metabolite_fraction", "metabolite_ao_potency"]
COMPARATORS = ["bisoprolol", "metoprolol", "propranolol", "esmolol"]
ALL = ["carvedilol"] + COMPARATORS


def base_params():
    return {dn: S.as_dict(DRUGS[dn], key=dn) for dn in ALL}


def class_mean(param):
    return float(np.mean([getattr(DRUGS[d], param) for d in ALL]))


def peak_time(dp, t_end):
    """Time of the concentration maximum in the last dosing interval before t_end."""
    if dp.get("is_iv_infusion"):
        return t_end
    ke = np.log(2) / dp["half_life_h"]
    ka = S.KA_ORAL
    tmax = np.log(ka / ke) / (ka - ke)
    last_dose = np.arange(0.0, t_end, dp["dosing_interval_h"])[-1]
    return last_dose + tmax


# ---------------------------------------------------------------------------
# Scenario definitions: (id, family, label, drug_modifier(params)->None, Options, time_rule)
# ---------------------------------------------------------------------------
def set_all(params, keys, source):
    for d in params:
        for k in keys:
            params[d][k] = source[k] if isinstance(source, dict) else source(k)


def scen():
    L = []
    nom = S.Options()

    def add(sid, fam, label, mod=None, opts=nom, time_rule="endpoint"):
        L.append(dict(id=sid, family=fam, label=label, mod=mod, opts=opts, time_rule=time_rule))

    add("N0", "Nominal", "Nominal model (as reported)")

    # A. equalised efficacy -------------------------------------------------------
    add("A1", "A Equalised efficacy", "Anti-inflammatory efficacy equalised at the five-agent mean",
        lambda P: set_all(P, AI, class_mean))
    add("A2", "A Equalised efficacy", "Anti-inflammatory efficacy equalised at carvedilol's values",
        lambda P: set_all(P, AI, dict(P["carvedilol"])))
    add("A3", "A Equalised efficacy", "Anti-inflammatory efficacy equalised at bisoprolol's values",
        lambda P: set_all(P, AI, dict(P["bisoprolol"])))
    add("A4", "A Equalised efficacy", "Antioxidant efficacy equalised at carvedilol's values",
        lambda P: set_all(P, AO, dict(P["carvedilol"])))
    add("A5", "A Equalised efficacy", "All pleiotropic efficacy (anti-inflammatory + antioxidant) equalised at carvedilol's values",
        lambda P: set_all(P, AI + AO, dict(P["carvedilol"])))
    add("A6", "A Equalised efficacy", "All pleiotropic efficacy removed from every agent",
        lambda P: [P[d].update({k: (1.0 if k == "metabolite_ao_potency" else 0.0) for k in AI + AO}) for d in P])

    # B. removal of individual carvedilol-specific effects --------------------------
    B = P_b = DRUGS["bisoprolol"]

    def carv_to(keys, values):
        def f(P):
            for k, v in zip(keys, values):
                P["carvedilol"][k] = v
        return f
    add("B1", "B Carvedilol-specific effect removed", "NOX2 suppression removed (0.45 -> 0)", carv_to(["nox2_suppression"], [0.0]))
    add("B2", "B Carvedilol-specific effect removed", "Metabolite scavenging removed (0.205 -> 0)", carv_to(["metabolite_fraction"], [0.0]))
    add("B3", "B Carvedilol-specific effect removed", "Alpha1-adrenoceptor blockade removed (Ki -> infinity)", carv_to(["ki_alpha1"], [np.inf]))
    add("B4", "B Carvedilol-specific effect removed", "NLRP3 inhibition reduced to bisoprolol's (0.55 -> 0.10)", carv_to(["nlrp3_inhibition"], [B.nlrp3_inhibition]))
    add("B5", "B Carvedilol-specific effect removed", "NF-kB inhibition reduced to bisoprolol's (0.50 -> 0.25)", carv_to(["nfkb_inhibition"], [B.nfkb_inhibition]))
    add("B6", "B Carvedilol-specific effect removed", "IL-10 induction reduced to bisoprolol's (0.40 -> 0.15)", carv_to(["il10_induction"], [B.il10_induction]))
    add("B7", "B Carvedilol-specific effect removed", "TNF-a/IL-1b/IL-6 reductions set to bisoprolol's",
        carv_to(["tnf_reduction", "il1b_reduction", "il6_reduction"], [B.tnf_reduction, B.il1b_reduction, B.il6_reduction]))
    add("B8", "B Carvedilol-specific effect removed", "Neutrophil, adhesion, beta-arrestin2, COX-2 terms set to bisoprolol's",
        carv_to(["neutrophil_stunning", "adhesion_molecule_reduction", "beta_arrestin2_bias", "cox2_suppression"],
                [B.neutrophil_stunning, B.adhesion_molecule_reduction, B.beta_arrestin2_bias, B.cox2_suppression]))
    add("B9", "B Carvedilol-specific effect removed", "Direct HCN block removed", carv_to(["hcn_max_block"], [0.0]))
    add("B10", "B Carvedilol-specific effect removed", "Both antioxidant effects removed (B1 + B2)", carv_to(["nox2_suppression", "metabolite_fraction"], [0.0, 0.0]))
    add("B11", "B Carvedilol-specific effect removed", "Antioxidant and alpha1 effects removed (anti-inflammatory profile only)",
        carv_to(["nox2_suppression", "metabolite_fraction", "ki_alpha1"], [0.0, 0.0, np.inf]))
    add("B12", "B Carvedilol-specific effect removed", "All anti-inflammatory terms set to bisoprolol's (= A3)",
        carv_to(AI, [getattr(B, k) for k in AI]))

    # C. non-zero values for parameters fixed at zero --------------------------------
    def comps_set(key, val, only_zero=True):
        def f(P):
            for d in COMPARATORS:
                if (not only_zero) or P[d][key] == 0:
                    P[d][key] = val
        return f

    def chain(*fs):
        def f(P):
            for g in fs:
                g(P)
        return f
    add("C1", "C Zero-valued parameters made non-zero", "Comparator NOX2 suppression 0 -> 0.10", comps_set("nox2_suppression", 0.10))
    add("C2", "C Zero-valued parameters made non-zero", "Comparator NOX2 suppression 0 -> 0.20", comps_set("nox2_suppression", 0.20))
    add("C3", "C Zero-valued parameters made non-zero", "Comparator metabolite scavenging 0 -> 0.10 (f x potency = 1.6)",
        chain(comps_set("metabolite_fraction", 0.10), comps_set("metabolite_ao_potency", 16.0, only_zero=False)))
    add("C4", "C Zero-valued parameters made non-zero", "Every zero-valued anti-inflammatory term -> 0.10 (all comparators)",
        lambda P: [P[d].update({k: 0.10}) for d in COMPARATORS for k in AI if P[d][k] == 0])
    add("C5", "C Zero-valued parameters made non-zero", "C2 + C3 + C4 combined",
        lambda P: [f(P) for f in (comps_set("nox2_suppression", 0.20),
                                  comps_set("metabolite_fraction", 0.10), comps_set("metabolite_ao_potency", 16.0, only_zero=False),
                                  lambda Q: [Q[d].update({k: 0.10}) for d in COMPARATORS for k in AI if Q[d][k] == 0])])

    # D. endpoint weights and functional forms ---------------------------------------
    R = dataclasses.replace
    add("D1", "D Endpoint weights / form", "DAD weight 0.5 -> 0.25", opts=R(nom, w_dad=0.25))
    add("D2", "D Endpoint weights / form", "DAD weight 0.5 -> 1.0", opts=R(nom, w_dad=1.0))
    add("D3", "D Endpoint weights / form", "Inflammation-penalty weight 0.1 -> 0 (no direct penalty)", opts=R(nom, w_inflam_penalty=0.0))
    add("D4", "D Endpoint weights / form", "Inflammation-penalty weight 0.1 -> 0.2", opts=R(nom, w_inflam_penalty=0.2))
    add("D5", "D Endpoint weights / form", "Additive form: mean of the three factors", opts=R(nom, index_form="additive"))
    add("D6", "D Endpoint weights / form", "Geometric mean of the three factors", opts=R(nom, index_form="geometric"))
    add("D7", "D Endpoint weights / form", "Wavelength ratio only (re-entry component)", opts=R(nom, index_form="wavelength_only"))
    add("D8", "D Endpoint weights / form", "Triggered-activity component only (1 - 0.5 DAD)", opts=R(nom, index_form="dad_only"))
    add("D9", "D Endpoint weights / form", "Minimum of the three factors", opts=R(nom, index_form="minimum"))

    # E. clipping thresholds and caps ------------------------------------------------
    add("E1", "E Clipping thresholds", "Conduction-velocity floor (0.30 m/s) removed", opts=R(nom, cv_floor=None))
    add("E2", "E Clipping thresholds", "Inflammation-penalty floor (0.5) removed", opts=R(nom, penalty_floor=None))
    add("E3", "E Clipping thresholds", "Cytokine/NF-kB/NLRP3/neutrophil clip ranges removed", opts=R(nom, cytokine_clips=False))
    add("E4", "E Clipping thresholds", "Inflammation-score clip [0.5, 10] removed", opts=R(nom, inflammation_clip=False))
    add("E5", "E Clipping thresholds", "Caps on basal NF-kB and NLRP3 activation (3.0) removed", opts=R(nom, cap_nfkb_basal=None, cap_nlrp3_activation=None))
    add("E6", "E Clipping thresholds", "Cap on NF-kB inhibition (0.70) removed", opts=R(nom, cap_nfkb_inhibition=None))
    add("E7", "E Clipping thresholds", "All of E1-E6 together (index still bounded at 0)",
        opts=R(nom, cv_floor=None, penalty_floor=None, cytokine_clips=False, inflammation_clip=False,
               cap_nfkb_basal=None, cap_nlrp3_activation=None, cap_nfkb_inhibition=None))

    # F. pathway couplings ------------------------------------------------------------
    add("F1", "F Pathway couplings", "ROS -> NF-kB/NLRP3 coupling removed", opts=R(nom, k_ros_to_inflam=0.0))
    add("F2", "F Pathway couplings", "ROS -> NF-kB/NLRP3 coupling doubled", opts=R(nom, k_ros_to_inflam=2.0))
    add("F3", "F Pathway couplings", "Inflammation -> conduction-velocity coupling removed", opts=R(nom, k_inflam_to_cv=0.0))
    add("F4", "F Pathway couplings", "Inflammation amplification of DAD risk removed", opts=R(nom, k_dad_amplifier=0.0))
    add("F5", "F Pathway couplings", "IP3R -> RyR2 coupling removed", opts=R(nom, k_ip3r_ryr2=0.0))
    add("F6", "F Pathway couplings", "Alpha1-occupancy term in NF-kB inhibition removed", opts=R(nom, k_alpha1_nfkb=0.0))
    add("F7", "F Pathway couplings", "Inflammation -> NOX2 reverse arm added (gamma = 0.5; fixed point)", opts=R(nom, gamma_inflam_to_ros=0.5))
    add("F8", "F Pathway couplings", "Inflammation -> NOX2 reverse arm added (gamma = 1.0; fixed point)", opts=R(nom, gamma_inflam_to_ros=1.0))

    # G. pharmacokinetics and exposure -------------------------------------------------
    add("G1", "G Pharmacokinetics / exposure", "Absorption rate constant 1.0 -> 0.5 per h", opts=R(nom, ka=0.5))
    add("G2", "G Pharmacokinetics / exposure", "Absorption rate constant 1.0 -> 2.0 per h", opts=R(nom, ka=2.0))
    add("G3", "G Pharmacokinetics / exposure", "Evaluated at steady-state peak instead of trough", time_rule="peak")
    add("G4", "G Pharmacokinetics / exposure", "Carvedilol exposure halved (12.5 mg twice daily)", lambda P: P["carvedilol"].update(dose_mg=12.5))
    add("G5", "G Pharmacokinetics / exposure", "Unbound plasma concentration drives binding; effects scaled by beta-occupancy",
        opts=R(nom, exposure="unbound", fu=FU))
    add("G6", "G Pharmacokinetics / exposure", "Unbound concentration drives binding; pleiotropic effects not occupancy-scaled",
        opts=R(nom, exposure="unbound", fu=FU, pleio_scaling="constant"))
    add("G7", "G Pharmacokinetics / exposure", "Total concentration; pleiotropic effects not occupancy-scaled",
        opts=R(nom, pleio_scaling="constant"))

    # H. implementation choices disclosed in S1 ------------------------------------------
    add("H1", "H Implementation choices", "cAMP normalised to the healthy reference (cAMP_rel = 1 untreated, normal state)",
        opts=R(nom, camp_normalisation="healthy_reference"))
    add("H2", "H Implementation choices", "Alpha1 Ki placeholder (1500 nM) of non-carvedilol agents set to infinity",
        opts=R(nom, alpha1_placeholder_inf=True))
    add("H3", "H Implementation choices", "Metabolite scavenging made exposure-dependent (scaled by beta-occupancy)",
        opts=R(nom, scavenging="occupancy"))
    add("H4", "H Implementation choices", "H1 + H2 + H3 together",
        opts=R(nom, camp_normalisation="healthy_reference", alpha1_placeholder_inf=True, scavenging="occupancy"))
    return L


def run(sc):
    rows = []
    P0 = base_params()
    P = copy.deepcopy(P0)
    if sc["mod"] is not None:
        sc["mod"](P)
    for st in ["thyrotoxic", "hfref", "postop"]:
        sp = S.as_dict(STATES[st])
        v = {}
        for dn in S.STATE_DRUGS[st]:
            t = S.ENDPOINT_H[st] if sc["time_rule"] == "endpoint" else peak_time(P[dn], S.ENDPOINT_H[st])
            o = copy.copy(sc["opts"])
            v[dn] = float(S.af_index(P[dn], sp, st, o, t=t))
        order = sorted(v, key=lambda d: -v[d])
        comps = [d for d in v if d != "carvedilol"]
        best = max(comps, key=lambda d: v[d])
        rows.append(dict(id=sc["id"], family=sc["family"], label=sc["label"], state=st,
                         **{f"AF_{d}": v.get(d, np.nan) for d in ALL},
                         carvedilol_rank=order.index("carvedilol") + 1,
                         top_agent=order[0], ranking=" > ".join(order),
                         gap_vs_bisoprolol=v["carvedilol"] - v["bisoprolol"],
                         best_comparator=best, gap_vs_best=v["carvedilol"] - v[best]))
    return rows


def main():
    rows = []
    for sc in scen():
        rows.extend(run(sc))
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(OUT, "scenarios.csv"), index=False, float_format="%.4f")

    # compact summary
    nom = df[df.id == "N0"].set_index("state")
    lines = ["# Structural robustness scenarios (revision 2)", "",
             "Carvedilol minus bisoprolol (absolute AF Protection Index units) and carvedilol's rank, "
             "per state, at the condition-specific endpoint. Rank 1 = top-ranked of the agents simulated "
             "in that state (four in thyrotoxic AF and HFrEF, five in POAF).", "",
             "| ID | Scenario | Thyrotoxic gap (rank) | HFrEF gap (rank) | POAF gap (rank) | Top agent where carvedilol is not first |",
             "|---|---|---|---|---|---|"]
    for sid, g in df.groupby("id", sort=False):
        g = g.set_index("state")
        cells = []
        rev = []
        for st in ["thyrotoxic", "hfref", "postop"]:
            cells.append(f"{g.loc[st, 'gap_vs_bisoprolol']:+.3f} ({int(g.loc[st, 'carvedilol_rank'])})")
            if g.loc[st, "carvedilol_rank"] != 1:
                rev.append(f"{st}: {g.loc[st, 'top_agent']} ({g.loc[st, 'gap_vs_best']:+.3f} vs it)")
        lines.append(f"| {sid} | {g['label'].iloc[0]} | " + " | ".join(cells) + f" | {'; '.join(rev) or '-'} |")
    n_sc = df.id.nunique() - 1
    n_rev = df[(df.id != "N0") & (df.carvedilol_rank != 1)]
    lines += ["", f"Scenarios: {n_sc}; scenario-state combinations in which carvedilol is not top-ranked: "
              f"{len(n_rev)} of {3 * n_sc}."]
    with open(os.path.join(OUT, "scenarios_summary.md"), "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
