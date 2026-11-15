"""
qsp_spec.py - reference implementation of the authoritative model specification
===============================================================================
QSP beta-blocker AF model, version 4.3 (BJP revision 2).

This file re-implements, equation by equation, the specification given in
Supplementary Methods S1 of the manuscript. It was written from that
specification, NOT by importing or calling qsp_model_v4.py, so that
verify_spec.py can confirm independently that

    specification  ==  implementation (qsp_model_v4.py)  ==  reported numbers.

Every equation carries its S1 equation number. With `Options()` left at its
defaults the functions reproduce qsp_model_v4.py exactly (verify_spec.py checks
all 13 drug-state combinations, every reported variable, every time point).

Non-default `Options` switch on the alternative assumptions examined in the
revision-2 robustness, exposure and coupling analyses (scenarios.py,
exposure.py). They are off by default and none of them was used to generate
any number in the main results.

All functions are vectorised: any drug parameter may be a numpy array of shape
(N,), in which case every output has shape (N,) (used for Latin-hypercube runs).

Units: time h; concentration nM (plasma, total unless Options.exposure='unbound');
receptor affinities nM; all biochemical state variables are dimensionless
fold-changes relative to the healthy reference (= 1) unless stated; heart rate
bpm; APD/ERP ms; conduction velocity m/s; wavelength mm (ms x m/s).
"""
from __future__ import annotations

import dataclasses
from dataclasses import dataclass, field
from typing import Dict, Optional

import numpy as np

# ---------------------------------------------------------------------------
# Fixed structural constants (S1, Table S1-A). Names follow the specification.
# ---------------------------------------------------------------------------
KA_ORAL = 1.0                 # h^-1, first-order absorption, all oral agents   [Eq. 1]
BODY_WEIGHT_KG = 70.0         # kg, esmolol infusion-rate conversion           [Eq. 2]
NE_BASAL_nM = 1.0             # nM, healthy-reference noradrenaline              [Eq. 5]
KI_NE = {"b1": 300.0, "b2": 500.0, "a1": 50.0}   # nM, noradrenaline affinities  [Eq. 6]
CAMP_WEIGHTS = (0.7, 0.3)     # beta1, beta2 contributions to adenylyl cyclase  [Eq. 8]
CAMP_NORMALISER = 1.0         # = 0.7*1 + 0.3*1, i.e. full agonist occupancy    [Eq. 8]
HCN_V_M, HCN_VHALF0, HCN_K, HCN_SHIFT_MAX = -70.0, -90.0, 10.0, 15.0   # mV    [Eq. 10-11]
HCN_IC50_NOBLOCK = 500.0      # uM; IC50 >= this means "no direct block"        [Eq. 12]
HR_FLOOR, HR_GAIN_REF = 60.0, 0.5                                            # [Eq. 14]
ROS_SOURCE_W = (0.45, 0.25, 0.30)   # NOX2, xanthine oxidase, mitochondria    [Eq. 15]
SCAV_MAX, SCAV_K = 0.41, 5.0                                                 # [Eq. 17]
IP3_KPROD, IP3_KDEG, IP3R_KD, IP3R_CA_GAIN = 2.0, 1.5, 0.5, 1.5             # [Eq. 20-23]
WL_REF_MM = 250.0 * 0.85 * 0.8   # 170 mm, healthy-reference wavelength       [Eq. 53]


# ---------------------------------------------------------------------------
# Options: nominal model = all defaults
# ---------------------------------------------------------------------------
@dataclass
class Options:
    # Exposure / target engagement (exposure.py)
    exposure: str = "total"            # 'total' | 'unbound'
    fu: Optional[Dict[str, float]] = None   # fraction unbound by drug name (if 'unbound')
    ka: float = KA_ORAL
    # How pleiotropic (antioxidant / anti-inflammatory) efficacies are scaled
    pleio_scaling: str = "beta_occupancy"   # 'beta_occupancy' | 'constant' | 'emax'
    pleio_ec50_nM: Optional[np.ndarray] = None   # for 'emax' (unbound or total, per exposure)
    scavenging: str = "constant"       # 'constant' (nominal, time-invariant) | 'occupancy' | 'off'
    camp_normalisation: str = "full_occupancy"   # nominal | 'healthy_reference'
    alpha1_placeholder_inf: bool = False   # True: Ki,a1 = 1500 nM placeholders -> infinity
    # Structural caps and clips (scenarios.py, family E)
    cap_nfkb_basal: Optional[float] = 3.0
    cap_nlrp3_activation: Optional[float] = 3.0
    cap_nfkb_inhibition: Optional[float] = 0.7
    cytokine_clips: bool = True
    inflammation_clip: bool = True
    cv_floor: Optional[float] = 0.3
    dad_clip: bool = True
    penalty_floor: Optional[float] = 0.5
    index_clip: bool = True
    # Endpoint weights and functional form (family D)
    w_dad: float = 0.5
    w_inflam_penalty: float = 0.1
    index_form: str = "multiplicative"   # | 'additive' | 'geometric' | 'wavelength_only' | 'dad_only' | 'minimum'
    # Pathway couplings (family F); 1.0 = nominal strength
    k_ros_to_inflam: float = 1.0       # scales 0.2 (ROS->NF-kB) and 0.15 (ROS->NLRP3)
    k_inflam_to_cv: float = 1.0        # scales 0.10 and 0.05 CV terms
    k_dad_amplifier: float = 1.0       # scales 0.15 inflammation amplifier
    k_ip3r_ryr2: float = 1.0           # scales 0.25 IP3R-RyR2 coupling
    k_alpha1_nfkb: float = 1.0         # scales 0.1 alpha1-occupancy term in NF-kB inhibition
    gamma_inflam_to_ros: float = 0.0   # reverse arm (inflammation -> NOX2); 0 = nominal (absent)
    reverse_reference: str = "untreated"   # inflammation reference for the reverse arm
    fixed_point_tol: float = 1e-12
    fixed_point_maxit: int = 500


NOMINAL = Options()


# ---------------------------------------------------------------------------
# Module 1: pharmacokinetics
# ---------------------------------------------------------------------------
def plasma_conc_nM(dp: dict, t: float, ka: float = KA_ORAL) -> np.ndarray:
    """Total plasma concentration (nM) at time t (h). [Eq. 1-4]

    Oral: superposition of one-compartment first-order absorption/elimination
    for doses given at t_i = 0, tau, 2 tau, ... (all t_i < t contribute).
    IV (esmolol): zero-order infusion from t = 0, rate R = dose x 70 kg x 60/1000
    mg/h where `dose` is in ug/kg/min.
    """
    ke = np.log(2.0) / np.asarray(dp["half_life_h"], float)
    vd = np.asarray(dp["vd_L"], float)
    mw = np.asarray(dp["mw"], float)
    if dp.get("is_iv_infusion", False):
        rate_mg_h = np.asarray(dp["dose_mg"], float) * BODY_WEIGHT_KG * 60.0 / 1000.0   # [Eq. 2]
        css_ng_ml = rate_mg_h * 1e6 / (ke * vd * 1000.0)                               # [Eq. 3]
        c_ng_ml = css_ng_ml * (1.0 - np.exp(-ke * t))
    else:
        tau = float(dp["dosing_interval_h"])
        doses = np.arange(0.0, t, tau)                  # t_i < t                       [Eq. 1]
        coef = (np.asarray(dp["bioavailability"], float) * np.asarray(dp["dose_mg"], float) * 1e6
                * ka / (vd * 1000.0 * (ka - ke)))
        c_ng_ml = 0.0
        for ti in doses:
            dt = t - ti
            if dt > 0:
                c_ng_ml = c_ng_ml + np.maximum(coef * (np.exp(-ke * dt) - np.exp(-ka * dt)), 0.0)
    return np.asarray(c_ng_ml) * 1000.0 / mw                                             # [Eq. 4]


# ---------------------------------------------------------------------------
# Full evaluation at one time point
# ---------------------------------------------------------------------------
def _clip(x, lo, hi, on=True):
    return np.clip(x, lo, hi) if on else x


def evaluate(dp: dict, sp: dict, t: float, opts: Options = NOMINAL,
             conc_override: Optional[np.ndarray] = None) -> Dict[str, np.ndarray]:
    """Evaluate every model variable at time t for drug dp in state sp."""
    o = opts
    r: Dict[str, np.ndarray] = {}

    # ---- Module 1 -------------------------------------------------------
    c_tot = plasma_conc_nM(dp, t, ka=o.ka) if conc_override is None else conc_override
    r["plasma_conc_nM"] = c_tot
    if o.exposure == "unbound":
        c = c_tot * np.asarray(o.fu.get(dp["key"], 1.0), float)
    else:
        c = c_tot
    r["conc_for_binding_nM"] = c

    # ---- Module 2: competitive binding (drug D vs noradrenaline NE) -----
    ne = NE_BASAL_nM * sp["catecholamine_fold"]                                         # [Eq. 5]
    ki_a1 = dp["ki_alpha1"]
    if o.alpha1_placeholder_inf and dp["key"] != "carvedilol":
        ki_a1 = np.inf
    out = {}
    for rec, ki_d in (("b1", dp["ki_beta1"]), ("b2", dp["ki_beta2"]), ("a1", ki_a1)):
        xd = c / ki_d
        xn = ne / KI_NE[rec]
        den = 1.0 + xn + xd                                                              # [Eq. 6]
        out[rec] = (xd / den, xn / den, 1.0 / den)   # drug, agonist, free; sum = 1     [Eq. 7]
    reg = {"b1": sp["beta1_regulation"], "b2": sp["beta2_regulation"], "a1": sp["alpha1_sensitivity"]}
    occ_b1, occ_b2, occ_a1 = out["b1"][0], out["b2"][0], out["a1"][0]
    act_b1 = out["b1"][1] * reg["b1"]          # effective agonist occupancy (state-scaled)
    act_b2 = out["b2"][1] * reg["b2"]
    act_a1 = out["a1"][1] * reg["a1"]
    r.update(beta1_drug_occ=occ_b1, beta2_drug_occ=occ_b2, alpha1_drug_occ=occ_a1,
             beta1_ne_occ=act_b1, beta2_ne_occ=act_b2, alpha1_ne_occ=act_a1)

    # ---- Module 3: cAMP / PKA (agonist-driven) -------------------------
    if o.camp_normalisation == "healthy_reference":
        xb1, xb2 = NE_BASAL_nM / KI_NE["b1"], NE_BASAL_nM / KI_NE["b2"]
        norm = CAMP_WEIGHTS[0] * xb1 / (1 + xb1) + CAMP_WEIGHTS[1] * xb2 / (1 + xb2)
    else:
        norm = CAMP_NORMALISER
    camp = (CAMP_WEIGHTS[0] * act_b1 + CAMP_WEIGHTS[1] * act_b2) / norm                  # [Eq. 8]
    pka = camp ** 2 / (1.0 + camp ** 2)                                                   # [Eq. 9]
    r.update(camp_relative=camp, pka_activity=pka)

    # ---- Module 4: HCN / If / heart rate --------------------------------
    c_uM = c / 1000.0
    ic50 = dp["hcn_ic50_uM"]
    if np.all(np.asarray(ic50) < HCN_IC50_NOBLOCK):
        block = dp["hcn_max_block"] * c_uM / (ic50 + c_uM)                                # [Eq. 12]
    else:
        block = np.zeros_like(np.asarray(c, float))
    vhalf = HCN_VHALF0 + HCN_SHIFT_MAX * camp / (1.0 + camp)                              # [Eq. 10]
    hcn_act = 1.0 / (1.0 + np.exp((HCN_V_M - vhalf) / HCN_K))                             # [Eq. 11]
    i_f = hcn_act * (1.0 - block)                                                         # [Eq. 13]
    hr = np.clip(HR_FLOOR + (sp["baseline_hr"] - HR_FLOOR) * i_f / HR_GAIN_REF, 50, 180)  # [Eq. 14]
    r.update(direct_hcn_block=block, hcn_activation=hcn_act, if_current=i_f, heart_rate=hr)

    # ---- occupancy scaler for pleiotropic effects ----------------------
    occ_beta = np.maximum(occ_b1, occ_b2)                                                # [Eq. 19]
    if o.pleio_scaling == "beta_occupancy":
        s_pl = occ_beta
    elif o.pleio_scaling == "constant":
        s_pl = np.ones_like(np.asarray(occ_beta, float))
    elif o.pleio_scaling == "emax":
        s_pl = c / (o.pleio_ec50_nM + c)
    else:
        raise ValueError(o.pleio_scaling)
    r["pleiotropic_scaler"] = s_pl

    # ---- Module 6: alpha1 -> IP3 -> Ca (independent of ROS/inflammation) -
    plc = act_a1 * sp["plc_activity"]                                                     # [Eq. 20]
    ip3 = plc * IP3_KPROD / IP3_KDEG                                                      # [Eq. 21]
    ip3r_po = ip3 ** 2 / (IP3R_KD ** 2 + ip3 ** 2) * sp["ip3r_expression"]                # [Eq. 22]
    ca_ip3r = ip3r_po * IP3R_CA_GAIN                                                      # [Eq. 23]
    r.update(plc_activity=plc, ip3_conc=ip3, ip3r_po=ip3r_po, ip3r_ca_release=ca_ip3r)

    # ---- Module 5: ROS (one pass; optional reverse arm solved by fixed point)
    nox2_supp = dp["nox2_suppression"] * s_pl                                             # [Eq. 16]
    eff = dp["metabolite_fraction"] * dp["metabolite_ao_potency"]
    scav_const = SCAV_MAX * eff / (SCAV_K + eff)                                          # [Eq. 17]
    if o.scavenging == "constant":
        scav = scav_const * np.ones_like(np.asarray(c, float))
    elif o.scavenging == "occupancy":
        scav = scav_const * s_pl
    else:
        scav = 0.0 * np.asarray(c, float)

    def ros_from(nox2_multiplier):
        gen = (ROS_SOURCE_W[0] * sp["nox2_activity"] * nox2_multiplier
               + ROS_SOURCE_W[1] * sp["xanthine_oxidase"] + ROS_SOURCE_W[2] * sp["mito_leak"])   # [Eq. 15]
        return gen, gen * (1.0 - nox2_supp) * (1.0 - scav)                                # [Eq. 18]

    def inflammation(net_ros):
        return _inflammation(dp, sp, o, net_ros, s_pl, occ_a1)

    if np.all(np.asarray(o.gamma_inflam_to_ros) == 0.0):
        gen, net_ros = ros_from(1.0)
        infl = inflammation(net_ros)
        r["fixed_point_iterations"] = 0
    else:
        # Reverse arm (sensitivity analysis only): NOX2 activity is scaled by the
        # drug-induced change in the composite inflammation score relative to the
        # untreated state, so that the untreated calibration is preserved:
        #   NOX2_eff = NOX2_state * (Inflam / Inflam_untreated) ** gamma
        infl_ref = o._infl_ref  # set by caller (untreated score in this state)
        mult = 1.0
        for it in range(o.fixed_point_maxit):
            gen, net_ros = ros_from(mult)
            infl = inflammation(net_ros)
            new_mult = (infl["inflammation_score"] / infl_ref) ** o.gamma_inflam_to_ros
            if np.max(np.abs(new_mult - mult)) < o.fixed_point_tol:
                mult = new_mult
                break
            mult = new_mult
        else:
            raise RuntimeError("inflammation -> ROS fixed point did not converge")
        gen, net_ros = ros_from(mult)
        infl = inflammation(net_ros)
        r["fixed_point_iterations"] = it + 1
        r["nox2_feedback_multiplier"] = mult
    r.update(total_ros_generation=gen, nox2_suppression=nox2_supp,
             metabolite_scavenging=scav, net_ros=net_ros)
    r.update(infl)

    # ---- Module 8: RyR2 / SR Ca leak ------------------------------------
    tnf, il1b, il6 = infl["tnf_alpha"], infl["il1b"], infl["il6"]
    pka_phos = 0.2 + 0.7 * pka                                                            # [Eq. 38]
    camk = (0.3 + 0.4 * ca_ip3r / (0.5 + ca_ip3r)
            + np.maximum(0.3 * (net_ros - 1.0), 0.0)
            + np.maximum(0.15 * (il1b - 1.0), 0.0))                                       # [Eq. 39]
    camk_phos = 0.15 + 0.6 * camk / (1.0 + camk)                                          # [Eq. 40]
    ryr_ox = np.clip(0.1 + 0.5 * (net_ros - 1.0), 0.0, 0.8)                               # [Eq. 41]
    tnf_ryr = np.maximum(0.1 * (tnf - 1.0), 0.0)                                          # [Eq. 42]
    fkbp = np.clip(0.8 - 0.3 * pka_phos - 0.2 * camk_phos - 0.2 * ryr_ox, 0.1, 0.9)       # [Eq. 43]
    leak = (0.3 * pka_phos + 0.4 * camk_phos + 0.2 * ryr_ox + 0.1 * (1.0 - fkbp) + tnf_ryr
            + 0.25 * o.k_ip3r_ryr2 * ca_ip3r)                                             # [Eq. 44]
    r.update(pka_phos=pka_phos, camkii_phos=camk_phos, ryr2_oxidation=ryr_ox,
             fkbp_binding=fkbp, sr_ca_leak=leak)

    # ---- Module 9: DAD risk ----------------------------------------------
    score, neut = infl["inflammation_score"], infl["neutrophil_infiltration"]
    ryr2_dad = leak / (0.5 + leak)                                                        # [Eq. 45]
    ip3r_dad = ca_ip3r / (0.8 + ca_ip3r)                                                  # [Eq. 46]
    ectopic = i_f * 0.3                                                                   # [Eq. 47]
    amp = np.maximum(1.0 + 0.15 * o.k_dad_amplifier * (score - 1.0), 1.0)                 # [Eq. 48]
    neut_dad = np.maximum(0.05 * (neut - 1.0), 0.0)                                       # [Eq. 49]
    synergy = 0.30 * ryr2_dad * ip3r_dad
    dad = (0.50 * ryr2_dad + 0.35 * ip3r_dad + 0.15 * ectopic + synergy + neut_dad) * amp  # [Eq. 50]
    dad = _clip(dad, 0.0, 1.0, o.dad_clip)
    r.update(ryr2_dad=ryr2_dad, ip3r_dad=ip3r_dad, ectopic_dad=ectopic,
             inflammation_dad_amplifier=amp, total_dad_risk=dad)

    # ---- Module 10: electrophysiology -----------------------------------
    apd = 250.0 * (70.0 / hr) ** 0.3                                                      # [Eq. 51]
    erp = 0.85 * apd
    ros_cv = np.maximum(0.15 * (net_ros - 1.0), 0.0)
    inf_cv = np.maximum(o.k_inflam_to_cv * (0.10 * (score - 1.0) + 0.05 * (il6 - 1.0)), 0.0)
    cv = 0.8 * (1.0 - ros_cv - inf_cv)                                                    # [Eq. 52]
    # with the 0.30 m/s floor removed, non-negativity is retained (a physical bound)
    cv = np.maximum(cv, o.cv_floor if o.cv_floor is not None else 0.0)
    wl = erp * cv
    r.update(apd=apd, erp=erp, cv=cv, wavelength=wl)

    # ---- Module 11: AF Protection Index ----------------------------------
    reentry = wl / WL_REF_MM                                                              # [Eq. 53]
    trig = 1.0 - o.w_dad * dad
    pen = 1.0 - o.w_inflam_penalty * np.maximum(score - 1.0, 0.0)
    pen = np.maximum(pen, o.penalty_floor if o.penalty_floor is not None else 0.0)
    if o.index_form == "multiplicative":
        af = reentry * trig * pen                                                         # [Eq. 54]
    elif o.index_form == "additive":
        af = (reentry + trig + pen) / 3.0
    elif o.index_form == "geometric":
        af = np.cbrt(np.maximum(reentry, 0) * np.maximum(trig, 0) * np.maximum(pen, 0))
    elif o.index_form == "wavelength_only":
        af = reentry
    elif o.index_form == "dad_only":
        af = trig
    elif o.index_form == "minimum":
        af = np.minimum(np.minimum(reentry, trig), pen)
    else:
        raise ValueError(o.index_form)
    af = _clip(af, 0.0, 1.5, o.index_clip)
    r.update(reentry_protection=reentry, triggered_protection=trig,
             inflammation_penalty=pen, af_protection_index=af)

    # ---- Module 12: safety endpoints (unchanged; reported for completeness)
    r.update(_safety(dp, sp, r))
    return r


def _inflammation(dp, sp, o: Options, net_ros, s_pl, occ_a1):
    """Module 7. [Eq. 24-37]"""
    k = o.k_ros_to_inflam
    ros_nfkb = np.maximum(0.2 * k * np.log1p(net_ros - 1.0), 0.0)                        # [Eq. 24]
    basal = sp["nfkb_basal_activity"]
    if o.cap_nfkb_basal is not None:
        basal = np.minimum(basal, o.cap_nfkb_basal)
    inh = dp["nfkb_inhibition"] * s_pl + 0.1 * o.k_alpha1_nfkb * occ_a1                   # [Eq. 25]
    if o.cap_nfkb_inhibition is not None:
        inh = np.minimum(inh, o.cap_nfkb_inhibition)
    barr = dp["beta_arrestin2_bias"] * s_pl * 0.4                                         # [Eq. 26]
    nfkb = _clip((basal + ros_nfkb) * (1.0 - inh) * (1.0 - barr), 0.1, 4.0, o.cytokine_clips)   # [Eq. 27]

    act = sp["nlrp3_activation"]
    if o.cap_nlrp3_activation is not None:
        act = np.minimum(act, o.cap_nlrp3_activation)
    act_sig = act * (1.0 + 0.15 * k * np.log1p(net_ros - 1.0))     # NOTE: no floor      [Eq. 28]
    nlrp3 = _clip(nfkb * 0.6 * act_sig * (1.0 - dp["nlrp3_inhibition"] * s_pl),
                  0.1, 5.0, o.cytokine_clips)                                             # [Eq. 29]

    tnf = _clip(np.sqrt(sp["baseline_tnf"]) * nfkb * np.sqrt(sp["macrophage_activation"])
                * (1.0 - dp["tnf_reduction"] * s_pl), 0.1, 8.0, o.cytokine_clips)          # [Eq. 30]
    il1b = _clip(np.sqrt(sp["baseline_il1b"]) * nlrp3 * (1.0 - dp["il1b_reduction"] * s_pl),
                 0.1, 6.0, o.cytokine_clips)                                               # [Eq. 31]
    il6 = _clip(np.sqrt(sp["baseline_il6"]) * (0.5 * nfkb + 0.5 * np.sqrt(il1b))
                * (1.0 - dp["il6_reduction"] * s_pl), 0.1, 8.0, o.cytokine_clips)          # [Eq. 32]
    il10 = _clip(sp["baseline_il10"] * (1.0 + dp["il10_induction"] * s_pl), 0.3, 2.0,
                 o.cytokine_clips)                                                         # [Eq. 33]
    chemo = 1.0 + 0.2 * np.log1p(il6 - 1.0) + 0.15 * np.log1p(il1b - 1.0)   # no floor   [Eq. 34]
    neut = _clip(np.sqrt(sp["neutrophil_count"]) * chemo * (1.0 - dp["neutrophil_stunning"] * s_pl),
                 0.1, 5.0, o.cytokine_clips)                                               # [Eq. 35]
    adh = (0.5 * np.sqrt(tnf) + 0.5 * np.sqrt(nfkb)) * (1.0 - dp["adhesion_molecule_reduction"] * s_pl)   # [Eq. 36]
    cox2 = nfkb * 0.6 * (1.0 - dp["cox2_suppression"] * s_pl)       # computed, not used downstream
    score = (0.25 * tnf + 0.25 * il1b + 0.25 * il6 + 0.15 * neut + 0.10 * adh) / np.maximum(il10, 0.5)
    score = _clip(score, 0.5, 10.0, o.inflammation_clip)                                  # [Eq. 37]
    return dict(nfkb_activity=nfkb, nlrp3_activity=nlrp3, tnf_alpha=tnf, il1b=il1b, il6=il6,
                il10=il10, neutrophil_infiltration=neut, adhesion_molecules=adh,
                cox2_activity=cox2, inflammation_score=score,
                neutrophil_stunning_effect=dp["neutrophil_stunning"] * s_pl)


def _safety(dp, sp, r):
    """Module 12. [Eq. 55-61]"""
    hr, c = r["heart_rate"], r["plasma_conc_nM"]
    cn = np.clip(c / 500.0, 0.0, 1.0)
    brady = np.clip(np.where(hr < 50, 1.0, np.where(hr < 60, 0.6, np.where(hr < 70, 0.3, 0.1)))
                    + 0.5 * r["direct_hcn_block"], 0.0, 1.0)
    hypo = np.clip(0.8 * r["alpha1_drug_occ"] + dp["negative_inotropy"] * cn * 0.4, 0.0, 1.0)
    broncho = np.clip(r["beta2_drug_occ"] * (1.0 / (1.0 + dp["beta1_selectivity"] / 10.0)), 0.0, 1.0)
    logp = np.clip((dp["logP"] - 1.5) / 3.0, 0.0, 1.0)
    cns = np.clip(logp * cn * 0.8, 0.0, 1.0)
    av = np.clip(dp["av_conduction_delay"] * r["beta1_drug_occ"] * 0.6, 0.0, 1.0)
    comp = 0.30 * brady + 0.25 * hypo + 0.20 * broncho + 0.15 * cns + 0.10 * av
    return dict(bradycardia_risk=brady, hypotension_risk=hypo, bronchospasm_risk=broncho,
                fatigue_cns_risk=cns, av_block_risk=av, composite_safety_risk=comp,
                safety_index=1.0 - comp)


# ---------------------------------------------------------------------------
# Convenience wrappers
# ---------------------------------------------------------------------------
ENDPOINT_H = {"thyrotoxic": 1008.0, "hfref": 4320.0, "postop": 72.0}
STATE_DRUGS = {"thyrotoxic": ["carvedilol", "bisoprolol", "metoprolol", "propranolol"],
               "hfref": ["carvedilol", "bisoprolol", "metoprolol", "propranolol"],
               "postop": ["carvedilol", "bisoprolol", "metoprolol", "propranolol", "esmolol"]}


def time_grid(duration_h: float) -> np.ndarray:
    """Simulation grid: 5-min steps up to 1008 h, else 30-min steps. [S1, 'Time grid']"""
    n = int(duration_h * 12) + 1 if duration_h <= 1008 else int(duration_h * 2) + 1
    return np.linspace(0.0, duration_h, n)


def as_dict(dataclass_obj, key: Optional[str] = None) -> dict:
    d = dataclasses.asdict(dataclass_obj)
    if key is not None:
        d["key"] = key
    return d


def untreated_drug() -> dict:
    """Parameter set representing no drug (zero exposure, no affinity)."""
    return dict(key="none", name="No drug", dose_mg=0.0, bioavailability=0.0, vd_L=1.0,
                half_life_h=1.0, mw=1.0, ki_beta1=1e6, ki_beta2=1e6, ki_alpha1=1e6,
                hcn_ic50_uM=1000.0, hcn_max_block=0.0, nox2_suppression=0.0,
                metabolite_fraction=0.0, metabolite_ao_potency=1.0, nfkb_inhibition=0.0,
                tnf_reduction=0.0, il1b_reduction=0.0, il6_reduction=0.0, il10_induction=0.0,
                nlrp3_inhibition=0.0, neutrophil_stunning=0.0, beta_arrestin2_bias=0.0,
                cox2_suppression=0.0, adhesion_molecule_reduction=0.0, dosing_interval_h=24.0,
                is_iv_infusion=False, beta1_selectivity=1.0, logP=2.0, negative_inotropy=0.3,
                av_conduction_delay=0.2)


def af_index(dp: dict, sp: dict, state_key: str, opts: Options = NOMINAL, t: Optional[float] = None):
    t = ENDPOINT_H[state_key] if t is None else t
    if not np.all(np.asarray(opts.gamma_inflam_to_ros) == 0.0):
        ref = evaluate(untreated_drug(), sp, t, dataclasses.replace(opts, gamma_inflam_to_ros=0.0))
        object.__setattr__(opts, "_infl_ref", ref["inflammation_score"])
    return evaluate(dp, sp, t, opts)["af_protection_index"]
