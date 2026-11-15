"""
QSP Model V4.3: Mechanistically Complete with Inflammation + Safety Modules
====================================================================================
Beta-Blocker Comparison in Atrial Fibrillation Under High Adrenergic Conditions

Version 4.3 Updates:
- NEW: Safety Endpoints Module (Module 12)
  - Bradycardia risk (HR-based and HCN blockade)
  - Hypotension risk (α₁-blockade and negative inotropy)
  - Bronchospasm risk (β₂-receptor occupancy, β₁-selectivity)
  - Fatigue/CNS risk (lipophilicity/logP-based BBB penetration)
  - AV block risk (AV conduction delay)
  - Composite Safety Score and Safety Index
- NEW: Drug safety parameters (beta1_selectivity, logP, negative_inotropy, av_conduction_delay)
- NEW: Efficacy-Safety trade-off analysis

Version 4.2 Updates:
- Extended condition-specific simulation durations:
  - Thyrotoxic AF: 6 weeks (1008h) - time to achieve euthyroidism
  - HFrEF + AF: 6 months (4320h) - clinical trial follow-up duration
  - Post-operative AF: 72 hours - POAF peaks at 24-72h
- Dynamic time resolution (5-min for ≤6 weeks, 30-min for 6 months)

Version 4.1 Updates:
- Multiple dosing with clinically appropriate regimens
  - Carvedilol 25 mg BID
  - Bisoprolol 5 mg QD
  - Metoprolol 100 mg BID
  - Propranolol 80 mg TID
  - Esmolol continuous IV infusion (100 mcg/kg/min)
- Superposition PK model for repeated oral doses
- Continuous IV infusion PK model for esmolol

Version 4.0 Updates:
- Comprehensive Inflammation Module (NF-κB pathway, cytokine network)
- Drug-specific anti-inflammatory parameters for all 5 beta-blockers
- Metoprolol's neutrophil stunning (assigned efficacy; ADRB1-dependent in the cited mouse
  studies). The separate 'beta_arrestin2_bias' parameter is a modelling label for an assumed
  additional NF-κB suppression, not a demonstrated mechanism
- NLRP3 inflammasome pathway (carvedilol-specific inhibition)
- Inflammation → Electrophysiology coupling (Cx43, ion channels)
- ROS → inflammation coupling (one-way: ROS raise NF-κB/NLRP3 activity; the reverse arm,
  inflammation → NOX2, is not computed; see Supplementary Methods S1)
- State-specific inflammatory parameters

Author: Clinical Pharmacology Research
Date: December 2024 (V4.0), January 2025 (V4.1)
"""

import numpy as np
import matplotlib.pyplot as plt
from dataclasses import dataclass, field
from typing import Dict, List, Tuple
import warnings
warnings.filterwarnings('ignore')

# =============================================================================
# DRUG PARAMETERS - V4.0 WITH INFLAMMATION DATA
# =============================================================================

@dataclass
class DrugParameters:
    """Complete drug parameters including V4.0 inflammation data"""
    name: str
    
    # Pharmacokinetics
    dose_mg: float
    bioavailability: float
    vd_L: float
    half_life_h: float
    mw: float
    
    # Receptor Binding (Ki in nM)
    ki_beta1: float
    ki_beta2: float
    ki_alpha1: float
    
    # HCN Channel Direct Blocking
    hcn_ic50_uM: float = 1000.0  # No block if very high
    hcn_max_block: float = 0.0
    
    # V3.0: Antioxidant Mechanisms
    nox2_suppression: float = 0.0  # Receptor-mediated NOX2 suppression
    metabolite_fraction: float = 0.0  # Fraction of parent as active metabolite
    metabolite_ao_potency: float = 1.0  # Relative antioxidant potency
    
    # V4.0: Anti-Inflammatory Parameters
    nfkb_inhibition: float = 0.0  # NF-κB pathway inhibition efficacy
    tnf_reduction: float = 0.0  # TNF-α reduction efficacy
    il1b_reduction: float = 0.0  # IL-1β reduction efficacy
    il6_reduction: float = 0.0  # IL-6 reduction efficacy
    il10_induction: float = 0.0  # IL-10 (anti-inflammatory) induction
    nlrp3_inhibition: float = 0.0  # NLRP3 inflammasome inhibition
    neutrophil_stunning: float = 0.0  # Metoprolol-specific neutrophil effect
    beta_arrestin2_bias: float = 0.0  # modelling label: assumed additional NF-κB suppression
    cox2_suppression: float = 0.0  # COX-2 suppression
    adhesion_molecule_reduction: float = 0.0  # VCAM-1, ICAM-1, E-selectin

    # V4.1: Multiple Dosing Parameters
    dosing_interval_h: float = 24.0  # Dosing interval in hours (24=QD, 12=BID, 8=TID)
    is_iv_infusion: bool = False  # True for continuous IV infusion (esmolol)

    # V4.3: Safety Parameters
    beta1_selectivity: float = 1.0  # β₁/β₂ Ki ratio (higher = more β₁-selective)
    logP: float = 2.0  # Lipophilicity (higher = more CNS penetration)
    negative_inotropy: float = 0.3  # Relative negative inotropic effect (0-1)
    av_conduction_delay: float = 0.2  # AV node conduction slowing effect (0-1)


# Define all drugs with V4.0 parameters
DRUGS = {
    'carvedilol': DrugParameters(
        name='Carvedilol',
        dose_mg=25, bioavailability=0.25, vd_L=115, half_life_h=7, mw=406.5,
        ki_beta1=0.9, ki_beta2=1.8, ki_alpha1=2.5,
        hcn_ic50_uM=50, hcn_max_block=0.15,
        # V3.0 Antioxidant
        nox2_suppression=0.45, metabolite_fraction=0.10, metabolite_ao_potency=50,
        # V4.0 Anti-Inflammatory - MOST COMPREHENSIVE
        nfkb_inhibition=0.50,  # Strong NF-κB inhibition
        tnf_reduction=0.45,
        il1b_reduction=0.50,
        il6_reduction=0.45,
        il10_induction=0.40,  # Increases anti-inflammatory IL-10
        nlrp3_inhibition=0.55,  # Unique NLRP3 inflammasome inhibition
        neutrophil_stunning=0.20,  # Moderate
        beta_arrestin2_bias=0.15,
        cox2_suppression=0.45,
        adhesion_molecule_reduction=0.50,  # VCAM-1, E-selectin reduction
        # V4.1 Dosing: 25 mg BID
        dosing_interval_h=12.0,
        # V4.3 Safety: Non-selective, lipophilic, α₁-blockade causes hypotension
        beta1_selectivity=2.0,  # Ki_β2/Ki_β1 = 1.8/0.9 = 2.0 (non-selective)
        logP=4.19,  # Highly lipophilic - CNS penetration
        negative_inotropy=0.35,  # Moderate negative inotropy
        av_conduction_delay=0.25  # Moderate AV slowing
    ),

    'bisoprolol': DrugParameters(
        name='Bisoprolol',
        dose_mg=5, bioavailability=0.90, vd_L=200, half_life_h=11, mw=325.4,
        ki_beta1=0.13, ki_beta2=9.75, ki_alpha1=1500,
        # V3.0 - No direct antioxidant
        nox2_suppression=0.0, metabolite_fraction=0.0, metabolite_ao_potency=1.0,
        # V4.0 Anti-Inflammatory - MODERATE (stronger than carvedilol for hsCRP)
        nfkb_inhibition=0.25,
        tnf_reduction=0.30,
        il1b_reduction=0.35,  # Stronger IL-1β reduction (BRIGHT-D study)
        il6_reduction=0.30,
        il10_induction=0.15,
        nlrp3_inhibition=0.10,
        neutrophil_stunning=0.10,
        beta_arrestin2_bias=0.05,
        cox2_suppression=0.15,
        adhesion_molecule_reduction=0.20,
        # V4.1 Dosing: 5 mg QD
        dosing_interval_h=24.0,
        # V4.3 Safety: Highly β₁-selective, hydrophilic - excellent safety
        beta1_selectivity=75.0,  # Ki_β2/Ki_β1 = 9.75/0.13 = 75 (highly selective)
        logP=1.87,  # Moderately hydrophilic - less CNS effects
        negative_inotropy=0.25,  # Lower negative inotropy
        av_conduction_delay=0.20  # Moderate AV slowing
    ),

    'metoprolol': DrugParameters(
        name='Metoprolol',
        dose_mg=100, bioavailability=0.50, vd_L=290, half_life_h=4, mw=267.4,
        ki_beta1=0.31, ki_beta2=6.2, ki_alpha1=1500,
        # V3.0 - No direct antioxidant
        nox2_suppression=0.0, metabolite_fraction=0.0, metabolite_ao_potency=1.0,
        # V4.0 Anti-Inflammatory - UNIQUE NEUTROPHIL STUNNING
        nfkb_inhibition=0.35,  # assumed
        tnf_reduction=0.30,
        il1b_reduction=0.35,
        il6_reduction=0.30,
        il10_induction=0.20,
        nlrp3_inhibition=0.15,
        neutrophil_stunning=0.60,  # UNIQUE - 60% neutrophil stunning (Nature Comms 2017)
        beta_arrestin2_bias=0.55,  # assumed additional NF-κB suppression (modelling label)
        cox2_suppression=0.20,
        adhesion_molecule_reduction=0.35,
        # V4.1 Dosing: 100 mg BID
        dosing_interval_h=12.0,
        # V4.3 Safety: β₁-selective, lipophilic - moderate CNS effects
        beta1_selectivity=20.0,  # Ki_β2/Ki_β1 = 6.2/0.31 = 20 (moderately selective)
        logP=1.88,  # Lipophilic - CNS penetration, fatigue
        negative_inotropy=0.30,  # Moderate negative inotropy
        av_conduction_delay=0.22  # Moderate AV slowing
    ),

    'propranolol': DrugParameters(
        name='Propranolol',
        dose_mg=80, bioavailability=0.35, vd_L=270, half_life_h=4, mw=259.3,
        ki_beta1=0.8, ki_beta2=0.6, ki_alpha1=1500,
        hcn_ic50_uM=5, hcn_max_block=0.35,  # Strong direct HCN block
        # V3.0 - Minimal antioxidant
        nox2_suppression=0.05, metabolite_fraction=0.02, metabolite_ao_potency=2.0,
        # V4.0 Anti-Inflammatory - WEAK (did NOT reduce infarct size like metoprolol)
        nfkb_inhibition=0.15,
        tnf_reduction=0.20,
        il1b_reduction=0.20,
        il6_reduction=0.25,  # Some IL-6 reduction in stress studies
        il10_induction=0.10,
        nlrp3_inhibition=0.05,
        neutrophil_stunning=0.05,  # Minimal - explicitly shown NOT to work
        beta_arrestin2_bias=0.05,
        cox2_suppression=0.10,
        adhesion_molecule_reduction=0.15,
        # V4.1 Dosing: 80 mg TID
        dosing_interval_h=8.0,
        # V4.3 Safety: Non-selective, highly lipophilic - highest CNS effects, bronchospasm risk
        beta1_selectivity=0.75,  # Ki_β2/Ki_β1 = 0.6/0.8 = 0.75 (non-selective, slight β₂ preference)
        logP=3.48,  # Highly lipophilic - significant CNS effects
        negative_inotropy=0.35,  # Higher negative inotropy
        av_conduction_delay=0.30  # Strong AV slowing (HCN block)
    ),

    'esmolol': DrugParameters(
        name='Esmolol',
        dose_mg=100,  # Infusion rate: 100 mcg/kg/min for 70kg = 420 mg/h, simplified
        bioavailability=1.0, vd_L=200, half_life_h=0.15, mw=331.4,
        ki_beta1=0.85, ki_beta2=17.0, ki_alpha1=1500,
        # V3.0 - No antioxidant
        nox2_suppression=0.0, metabolite_fraction=0.0, metabolite_ao_potency=1.0,
        # V4.0 Anti-Inflammatory - MINIMAL (explicitly shown no effect vs metoprolol)
        nfkb_inhibition=0.05,
        tnf_reduction=0.05,
        il1b_reduction=0.05,
        il6_reduction=0.05,
        il10_induction=0.0,
        nlrp3_inhibition=0.0,
        neutrophil_stunning=0.0,  # Explicitly NO effect in β-ARR2 studies
        beta_arrestin2_bias=0.0,  # none assigned
        cox2_suppression=0.05,
        adhesion_molecule_reduction=0.05,
        # V4.1 Dosing: Continuous IV infusion (100 mcg/kg/min)
        is_iv_infusion=True,
        # V4.3 Safety: β₁-selective, hydrophilic, ultra-short acting - safest for acute use
        beta1_selectivity=20.0,  # Ki_β2/Ki_β1 = 17.0/0.85 = 20 (moderately selective)
        logP=1.0,  # Hydrophilic - minimal CNS effects
        negative_inotropy=0.20,  # Lower negative inotropy (titratable)
        av_conduction_delay=0.15  # Mild AV slowing (titratable)
    )
}


# =============================================================================
# PATHOPHYSIOLOGICAL STATE PARAMETERS - V4.0 WITH INFLAMMATION
# =============================================================================

@dataclass
class StateParameters:
    """Pathophysiological state parameters including V4.0 inflammation"""
    name: str
    
    # Catecholamine and receptor regulation
    catecholamine_fold: float
    beta1_regulation: float
    beta2_regulation: float
    alpha1_sensitivity: float
    
    # Oxidative stress (V3.0)
    nox2_activity: float
    xanthine_oxidase: float
    mito_leak: float
    angiotensin_fold: float
    
    # V4.0: Inflammatory parameters
    baseline_tnf: float = 1.0  # Fold vs normal
    baseline_il1b: float = 1.0
    baseline_il6: float = 1.0
    baseline_il10: float = 1.0
    baseline_crp: float = 1.0
    nlrp3_activation: float = 1.0
    neutrophil_count: float = 1.0
    macrophage_activation: float = 1.0
    nfkb_basal_activity: float = 1.0
    
    # Electrophysiology
    baseline_hr: float = 70
    ip3r_expression: float = 1.0
    plc_activity: float = 1.0

    # V4.1: Condition-specific simulation duration
    simulation_duration_h: float = 72.0  # Default 72 hours


STATES = {
    'normal': StateParameters(
        name='Normal',
        catecholamine_fold=1.0, beta1_regulation=1.0, beta2_regulation=1.0,
        alpha1_sensitivity=1.0, nox2_activity=1.0, xanthine_oxidase=1.0,
        mito_leak=1.0, angiotensin_fold=1.0,
        # V4.0 Inflammation - baseline
        baseline_tnf=1.0, baseline_il1b=1.0, baseline_il6=1.0, baseline_il10=1.0,
        baseline_crp=1.0, nlrp3_activation=1.0, neutrophil_count=1.0,
        macrophage_activation=1.0, nfkb_basal_activity=1.0,
        baseline_hr=70, ip3r_expression=1.0, plc_activity=1.0
    ),
    
    'thyrotoxic': StateParameters(
        name='Thyrotoxic AF',
        catecholamine_fold=2.5, beta1_regulation=2.0, beta2_regulation=2.0,
        alpha1_sensitivity=0.8, nox2_activity=1.8, xanthine_oxidase=1.3,
        mito_leak=1.5, angiotensin_fold=1.3,
        # V4.0 Inflammation - MODERATE elevation
        baseline_tnf=1.8, baseline_il1b=1.5, baseline_il6=2.0, baseline_il10=0.8,
        baseline_crp=2.5, nlrp3_activation=1.5, neutrophil_count=1.3,
        macrophage_activation=1.4, nfkb_basal_activity=1.6,
        baseline_hr=130, ip3r_expression=1.2, plc_activity=1.3,
        # V4.2: 6 weeks - time to achieve euthyroidism
        simulation_duration_h=1008.0
    ),
    
    'hfref': StateParameters(
        name='HFrEF + AF',
        catecholamine_fold=4.0, beta1_regulation=0.5, beta2_regulation=0.8,
        alpha1_sensitivity=1.5, nox2_activity=2.5, xanthine_oxidase=1.8,
        mito_leak=2.0, angiotensin_fold=3.0,
        # V4.0 Inflammation - HIGH (chronic inflammation in HF)
        baseline_tnf=3.0, baseline_il1b=2.5, baseline_il6=3.5, baseline_il10=0.6,
        baseline_crp=4.0, nlrp3_activation=2.5, neutrophil_count=1.5,
        macrophage_activation=2.0, nfkb_basal_activity=2.5,
        baseline_hr=100, ip3r_expression=1.5, plc_activity=1.8,
        # V4.2: 6 months - capture chronic steady-state effects (clinical trial follow-up)
        simulation_duration_h=4320.0
    ),
    
    'postop': StateParameters(
        name='Post-Operative AF',
        catecholamine_fold=5.0, beta1_regulation=1.0, beta2_regulation=1.0,
        alpha1_sensitivity=1.3, nox2_activity=3.5, xanthine_oxidase=2.5,
        mito_leak=2.5, angiotensin_fold=2.5,
        # V4.0 Inflammation - EXTREME (surgical trauma + CPB)
        baseline_tnf=5.0, baseline_il1b=4.0, baseline_il6=6.0, baseline_il10=0.5,
        baseline_crp=8.0, nlrp3_activation=4.0, neutrophil_count=3.0,
        macrophage_activation=3.5, nfkb_basal_activity=4.0,
        baseline_hr=115, ip3r_expression=1.3, plc_activity=1.5,
        # V4.1: 72 hours - POAF peaks at 24-72h post-surgery
        simulation_duration_h=72.0
    ),
    
    'pheochromocytoma': StateParameters(
        name='Pheochromocytoma AF',
        catecholamine_fold=8.0, beta1_regulation=0.7, beta2_regulation=0.9,
        alpha1_sensitivity=1.2, nox2_activity=2.8, xanthine_oxidase=2.0,
        mito_leak=2.2, angiotensin_fold=2.0,
        # V4.0 Inflammation - MODERATE-HIGH
        baseline_tnf=2.5, baseline_il1b=2.0, baseline_il6=2.8, baseline_il10=0.7,
        baseline_crp=3.5, nlrp3_activation=2.0, neutrophil_count=1.8,
        macrophage_activation=1.8, nfkb_basal_activity=2.2,
        baseline_hr=140, ip3r_expression=1.4, plc_activity=1.6
    )
}


# =============================================================================
# QSP MODEL V4.0 - COMPLETE IMPLEMENTATION
# =============================================================================

class QSPModelV4:
    """
    Quantitative Systems Pharmacology Model V4.0
    Mechanistically Complete with Inflammation Module
    """
    
    def __init__(self, drug: DrugParameters, state: StateParameters):
        self.drug = drug
        self.state = state
        # V4.2: Use state-specific simulation duration with dynamic resolution
        duration_h = state.simulation_duration_h
        if duration_h <= 1008:  # Up to 6 weeks: 5-min intervals
            n_points = int(duration_h * 12) + 1  # 12 points per hour
        else:  # 6 months (HFrEF): 30-min intervals for performance
            n_points = int(duration_h * 2) + 1   # 2 points per hour
        self.time_points = np.linspace(0, duration_h, n_points)

        # Results storage
        self.results = {}
        
    def run_simulation(self) -> Dict:
        """Run complete V4.0 simulation"""
        
        # Module 1: Pharmacokinetics
        self._calculate_pk()
        
        # Module 2: Receptor Binding
        self._calculate_receptor_binding()
        
        # Module 3: cAMP/PKA Signaling
        self._calculate_camp_pka()
        
        # Module 4: HCN/If Channel
        self._calculate_hcn_channel()
        
        # Module 5: NOX2/ROS Generation (V3.0)
        self._calculate_ros()
        
        # Module 6: α₁-IP₃ Pathway (V3.0)
        self._calculate_ip3_pathway()
        
        # NEW Module 7: Inflammation (V4.0)
        self._calculate_inflammation()
        
        # Module 8: RyR2 Regulation (enhanced with inflammation)
        self._calculate_ryr2()
        
        # Module 9: Integrated DAD Risk (enhanced with inflammation)
        self._calculate_dad_risk()
        
        # Module 10: Atrial Electrophysiology (enhanced with inflammation)
        self._calculate_electrophysiology()

        # Module 11: AF Protection Index
        self._calculate_af_protection()

        # Module 12: Safety Endpoints (V4.3)
        self._calculate_safety()

        return self.results
    
    def _calculate_pk(self):
        """
        Module 1: One-compartment PK model with multiple dosing (V4.1)

        Supports:
        - Multiple oral doses using superposition principle
        - Continuous IV infusion (for esmolol)
        """
        d = self.drug
        ke = np.log(2) / d.half_life_h

        conc_ng_ml = np.zeros_like(self.time_points)

        if d.is_iv_infusion:
            # Continuous IV infusion model for esmolol
            # Infusion rate: dose_mg represents mcg/kg/min, assume 70 kg patient
            infusion_rate_mg_h = d.dose_mg * 70 * 60 / 1000  # Convert to mg/h

            # Clearance (L/h)
            cl = ke * d.vd_L

            # Steady-state concentration (ng/mL)
            css_ng_ml = (infusion_rate_mg_h * 1e6) / (cl * 1000)

            # Time to reach concentration: C(t) = Css * (1 - e^(-ke*t))
            for i, t in enumerate(self.time_points):
                conc_ng_ml[i] = css_ng_ml * (1 - np.exp(-ke * t))
        else:
            # Multiple oral dosing using superposition
            ka = 1.0  # Absorption rate constant (h⁻¹)
            dose_ng = d.dose_mg * 1e6

            # Calculate dose times over the simulation period
            max_time = self.time_points[-1]
            dose_times = np.arange(0, max_time, d.dosing_interval_h)

            # Superposition: sum contributions from each dose
            for i, t in enumerate(self.time_points):
                total_conc = 0.0
                for dose_time in dose_times:
                    t_since_dose = t - dose_time
                    if t_since_dose > 0:
                        # One-compartment oral absorption model
                        conc_from_dose = (d.bioavailability * dose_ng * ka /
                                        (d.vd_L * 1000 * (ka - ke)) *
                                        (np.exp(-ke * t_since_dose) - np.exp(-ka * t_since_dose)))
                        total_conc += max(0, conc_from_dose)
                conc_ng_ml[i] = total_conc

        # Convert to nM
        conc_nM = conc_ng_ml / d.mw * 1000

        self.results['plasma_conc_nM'] = conc_nM
        self.results['time'] = self.time_points
    
    def _calculate_receptor_binding(self):
        """Module 2: Competitive receptor binding"""
        conc = self.results['plasma_conc_nM']
        s = self.state
        d = self.drug
        
        # Norepinephrine effective concentration (baseline ~1 nM, scaled by state)
        ne_conc = 1.0 * s.catecholamine_fold
        ne_ki_beta1 = 300  # nM
        ne_ki_beta2 = 500
        ne_ki_alpha1 = 50
        
        # β₁ receptor occupancy
        beta1_drug_occ = (conc / d.ki_beta1) / (1 + ne_conc/ne_ki_beta1 + conc/d.ki_beta1)
        beta1_ne_occ = (ne_conc / ne_ki_beta1) / (1 + ne_conc/ne_ki_beta1 + conc/d.ki_beta1)
        
        # β₂ receptor occupancy
        beta2_drug_occ = (conc / d.ki_beta2) / (1 + ne_conc/ne_ki_beta2 + conc/d.ki_beta2)
        beta2_ne_occ = (ne_conc / ne_ki_beta2) / (1 + ne_conc/ne_ki_beta2 + conc/d.ki_beta2)
        
        # α₁ receptor occupancy
        alpha1_drug_occ = (conc / d.ki_alpha1) / (1 + ne_conc/ne_ki_alpha1 + conc/d.ki_alpha1)
        alpha1_ne_occ = (ne_conc / ne_ki_alpha1) / (1 + ne_conc/ne_ki_alpha1 + conc/d.ki_alpha1)
        
        # Scale by receptor regulation
        self.results['beta1_drug_occ'] = beta1_drug_occ
        self.results['beta1_ne_occ'] = beta1_ne_occ * s.beta1_regulation
        self.results['beta2_drug_occ'] = beta2_drug_occ
        self.results['beta2_ne_occ'] = beta2_ne_occ * s.beta2_regulation
        self.results['alpha1_drug_occ'] = alpha1_drug_occ
        self.results['alpha1_ne_occ'] = alpha1_ne_occ * s.alpha1_sensitivity
    
    def _calculate_camp_pka(self):
        """Module 3: cAMP/PKA signaling"""
        s = self.state
        
        # Weighted β-receptor activation (70% β₁, 30% β₂)
        beta1_activation = self.results['beta1_ne_occ']
        beta2_activation = self.results['beta2_ne_occ']
        
        # Relative cAMP (normalized to baseline)
        baseline_camp = 0.7 * 1.0 + 0.3 * 1.0  # Normal state
        camp_relative = (0.7 * beta1_activation + 0.3 * beta2_activation) / baseline_camp
        
        # PKA activation (Hill kinetics, n=2)
        pka_activity = camp_relative**2 / (1 + camp_relative**2)
        
        self.results['camp_relative'] = camp_relative
        self.results['pka_activity'] = pka_activity
    
    def _calculate_hcn_channel(self):
        """Module 4: HCN/If channel with direct blocking"""
        d = self.drug
        conc = self.results['plasma_conc_nM']
        camp = self.results['camp_relative']
        
        # Convert conc to μM for HCN IC50
        conc_uM = conc / 1000
        
        # Direct HCN block (if applicable)
        if d.hcn_ic50_uM < 500:
            direct_block = d.hcn_max_block * conc_uM / (d.hcn_ic50_uM + conc_uM)
        else:
            direct_block = np.zeros_like(conc)
        
        # cAMP-mediated V½ shift (max 15 mV)
        v_half_shift = 15 * camp / (1 + camp)
        
        # Effective HCN activation (baseline V = -70 mV, V½ = -90 mV)
        v_half_effective = -90 + v_half_shift
        hcn_activation = 1 / (1 + np.exp((-70 - v_half_effective) / 10))
        
        # Net If current (accounting for direct block)
        if_current = hcn_activation * (1 - direct_block)
        
        # Heart rate from diastolic depolarization rate
        baseline_hr = self.state.baseline_hr
        hr = 60 + (baseline_hr - 60) * if_current / 0.5  # Scaled to baseline
        hr = np.clip(hr, 50, 180)
        
        self.results['direct_hcn_block'] = direct_block
        self.results['hcn_activation'] = hcn_activation
        self.results['if_current'] = if_current
        self.results['heart_rate'] = hr
    
    def _calculate_ros(self):
        """Module 5: NOX2-based ROS generation (V3.0)"""
        d = self.drug
        s = self.state
        
        # Total ROS generation from three sources
        nox2_ros = s.nox2_activity * 0.45  # 45% weight
        xo_ros = s.xanthine_oxidase * 0.25  # 25% weight
        mito_ros = s.mito_leak * 0.30  # 30% weight
        
        total_ros_generation = nox2_ros + xo_ros + mito_ros
        
        # Drug-mediated NOX2 suppression (receptor-mediated signaling)
        beta_occ = np.maximum(self.results['beta1_drug_occ'], self.results['beta2_drug_occ'])
        nox2_suppression = d.nox2_suppression * beta_occ
        
        # Metabolite-mediated scavenging
        # Effective antioxidant = parent_conc × metabolite_fraction × metabolite_potency
        effective_ao_conc = d.metabolite_fraction * d.metabolite_ao_potency
        metabolite_scavenging = 0.41 * effective_ao_conc / (5 + effective_ao_conc)  # Saturating
        
        # Net ROS
        net_ros = total_ros_generation * (1 - nox2_suppression) * (1 - metabolite_scavenging)
        
        self.results['total_ros_generation'] = np.full_like(self.time_points, total_ros_generation)
        self.results['nox2_suppression'] = nox2_suppression
        self.results['metabolite_scavenging'] = np.full_like(self.time_points, metabolite_scavenging)
        self.results['net_ros'] = net_ros
    
    def _calculate_ip3_pathway(self):
        """Module 6: α₁ → Gq → PLC → IP₃ → Ca²⁺ pathway (V3.0)"""
        s = self.state
        
        # α₁ activation drives Gq → PLC
        alpha1_activation = self.results['alpha1_ne_occ']
        
        # PLC activity (scaled by state)
        plc_activity = alpha1_activation * s.plc_activity
        
        # IP₃ production (steady-state balance with phosphatases)
        ip3_production = plc_activity * 2.0
        ip3_degradation = 1.5
        ip3_conc = ip3_production / ip3_degradation
        
        # IP₃R open probability (Hill kinetics)
        ip3r_po = ip3_conc**2 / (0.5**2 + ip3_conc**2) * s.ip3r_expression
        
        # IP₃R-mediated Ca²⁺ release
        ip3r_ca_release = ip3r_po * 1.5
        
        self.results['plc_activity'] = plc_activity
        self.results['ip3_conc'] = ip3_conc
        self.results['ip3r_po'] = ip3r_po
        self.results['ip3r_ca_release'] = ip3r_ca_release
    
    def _calculate_inflammation(self):
        """
        Module 7: V4.0 Inflammation Module
        
        Components:
        1. NF-κB pathway (IKK → IκB → NF-κB nuclear translocation)
        2. Cytokine network (TNF-α, IL-1β, IL-6, IL-10)
        3. NLRP3 inflammasome
        4. Neutrophil activation and stunning
        5. Drug-specific anti-inflammatory effects
        """
        d = self.drug
        s = self.state
        
        # Get receptor occupancy for drug effects
        beta_occ = np.maximum(self.results['beta1_drug_occ'], self.results['beta2_drug_occ'])
        alpha_occ = self.results['alpha1_drug_occ']
        net_ros = self.results['net_ros']
        
        # --- NF-κB Pathway ---
        # ROS activates NF-κB through IKK phosphorylation (with saturation)
        ros_nfkb_activation = 0.2 * np.log1p(net_ros - 1)  # Logarithmic to prevent explosion
        ros_nfkb_activation = np.maximum(ros_nfkb_activation, 0)
        
        # Basal NF-κB activity (state-dependent, with ceiling)
        basal_nfkb = np.minimum(s.nfkb_basal_activity, 3.0)
        
        # Drug-mediated NF-κB inhibition (enhanced by α₁ block for carvedilol)
        nfkb_inhibition = d.nfkb_inhibition * beta_occ + 0.1 * alpha_occ
        nfkb_inhibition = np.minimum(nfkb_inhibition, 0.7)  # Max 70% inhibition
        
        # 'beta_arrestin2_bias': assumed additional NF-κB suppression, largest for metoprolol
        # (a modelling label; the cited studies do not show beta-arrestin2-biased agonism)
        beta_arr2_inhibition = d.beta_arrestin2_bias * beta_occ * 0.4
        
        # Net NF-κB activity
        nfkb_activity = (basal_nfkb + ros_nfkb_activation) * (1 - nfkb_inhibition) * (1 - beta_arr2_inhibition)
        nfkb_activity = np.clip(nfkb_activity, 0.1, 4.0)
        
        # --- NLRP3 Inflammasome ---
        # Priming signal from NF-κB
        nlrp3_priming = nfkb_activity * 0.6
        
        # Activation signal from ROS and K+ efflux (with saturation)
        nlrp3_activation_signal = np.minimum(s.nlrp3_activation, 3.0) * (1 + 0.15 * np.log1p(net_ros - 1))
        
        # Drug-mediated NLRP3 inhibition (carvedilol-specific)
        nlrp3_inhibition = d.nlrp3_inhibition * beta_occ
        
        # Net NLRP3 activity
        nlrp3_activity = nlrp3_priming * nlrp3_activation_signal * (1 - nlrp3_inhibition)
        nlrp3_activity = np.clip(nlrp3_activity, 0.1, 5.0)
        
        # --- Cytokine Network (with saturation kinetics) ---
        # TNF-α (driven by NF-κB and macrophages)
        tnf_production = np.sqrt(s.baseline_tnf) * nfkb_activity * np.sqrt(s.macrophage_activation)
        tnf_reduction = d.tnf_reduction * beta_occ
        tnf_alpha = tnf_production * (1 - tnf_reduction)
        tnf_alpha = np.clip(tnf_alpha, 0.1, 8.0)
        
        # IL-1β (driven by NLRP3 inflammasome)
        il1b_production = np.sqrt(s.baseline_il1b) * nlrp3_activity
        il1b_reduction = d.il1b_reduction * beta_occ
        il1b = il1b_production * (1 - il1b_reduction)
        il1b = np.clip(il1b, 0.1, 6.0)
        
        # IL-6 (driven by both NF-κB and IL-1β)
        il6_production = np.sqrt(s.baseline_il6) * (0.5 * nfkb_activity + 0.5 * np.sqrt(il1b))
        il6_reduction = d.il6_reduction * beta_occ
        il6 = il6_production * (1 - il6_reduction)
        il6 = np.clip(il6, 0.1, 8.0)
        
        # IL-10 (anti-inflammatory, induced by some drugs)
        il10_baseline = s.baseline_il10
        il10_induction = d.il10_induction * beta_occ
        il10 = il10_baseline * (1 + il10_induction)
        il10 = np.clip(il10, 0.3, 2.0)
        
        # --- Neutrophil Dynamics ---
        # Baseline neutrophil activation
        neutrophil_baseline = np.sqrt(s.neutrophil_count)
        
        # Chemotaxis driven by IL-6 and IL-1β (with saturation)
        neutrophil_chemotaxis = 1 + 0.2 * np.log1p(il6 - 1) + 0.15 * np.log1p(il1b - 1)
        
        # Drug-mediated neutrophil stunning (metoprolol-specific)
        neutrophil_stunning = d.neutrophil_stunning * beta_occ
        
        # Net neutrophil infiltration
        neutrophil_infiltration = neutrophil_baseline * neutrophil_chemotaxis * (1 - neutrophil_stunning)
        neutrophil_infiltration = np.clip(neutrophil_infiltration, 0.1, 5.0)
        
        # --- Adhesion Molecules ---
        # VCAM-1, ICAM-1, E-selectin (driven by TNF-α and NF-κB)
        adhesion_production = 0.5 * np.sqrt(tnf_alpha) + 0.5 * np.sqrt(nfkb_activity)
        adhesion_reduction = d.adhesion_molecule_reduction * beta_occ
        adhesion_molecules = adhesion_production * (1 - adhesion_reduction)
        
        # --- COX-2 / Prostaglandins ---
        cox2_production = nfkb_activity * 0.6
        cox2_suppression = d.cox2_suppression * beta_occ
        cox2_activity = cox2_production * (1 - cox2_suppression)
        
        # --- Composite Inflammation Score ---
        # Weighted sum of pro-inflammatory markers, adjusted by IL-10
        inflammation_score = (0.25 * tnf_alpha + 0.25 * il1b + 0.25 * il6 + 
                            0.15 * neutrophil_infiltration + 0.10 * adhesion_molecules)
        inflammation_score = inflammation_score / np.maximum(il10, 0.5)  # IL-10 is protective
        inflammation_score = np.clip(inflammation_score, 0.5, 10.0)
        
        # Store results
        self.results['nfkb_activity'] = nfkb_activity
        self.results['nlrp3_activity'] = nlrp3_activity
        self.results['tnf_alpha'] = tnf_alpha
        self.results['il1b'] = il1b
        self.results['il6'] = il6
        self.results['il10'] = il10
        self.results['neutrophil_infiltration'] = neutrophil_infiltration
        self.results['adhesion_molecules'] = adhesion_molecules
        self.results['cox2_activity'] = cox2_activity
        self.results['inflammation_score'] = inflammation_score
        self.results['neutrophil_stunning_effect'] = neutrophil_stunning
    
    def _calculate_ryr2(self):
        """Module 8: RyR2 regulation (enhanced with inflammation V4.0)"""
        pka = self.results['pka_activity']
        net_ros = self.results['net_ros']
        ip3r_ca = self.results['ip3r_ca_release']
        il1b = self.results['il1b']
        tnf = self.results['tnf_alpha']
        
        # PKA phosphorylation at Ser2808
        pka_phos = 0.2 + 0.7 * pka  # 20% baseline, max 90%
        
        # CaMKII phosphorylation at Ser2814
        # CaMKII activated by Ca²⁺ AND oxidation (Met281/282)
        camkii_ca_activation = 0.3 + 0.4 * ip3r_ca / (0.5 + ip3r_ca)
        camkii_ox_activation = 0.3 * (net_ros - 1)
        camkii_ox_activation = np.maximum(camkii_ox_activation, 0)
        
        # V4.0: IL-1β enhances CaMKII activity
        camkii_il1b_activation = 0.15 * (il1b - 1)
        camkii_il1b_activation = np.maximum(camkii_il1b_activation, 0)
        
        camkii_activity = camkii_ca_activation + camkii_ox_activation + camkii_il1b_activation
        camkii_phos = 0.15 + 0.6 * camkii_activity / (1 + camkii_activity)
        
        # RyR2 oxidation
        ryr2_oxidation = 0.1 + 0.5 * (net_ros - 1)
        ryr2_oxidation = np.clip(ryr2_oxidation, 0, 0.8)
        
        # V4.0: TNF-α impairs RyR2 function
        tnf_ryr2_effect = 0.1 * (tnf - 1)
        tnf_ryr2_effect = np.maximum(tnf_ryr2_effect, 0)
        
        # FKBP12.6 binding (decreases with phosphorylation and oxidation)
        fkbp_binding = 0.8 - 0.3 * pka_phos - 0.2 * camkii_phos - 0.2 * ryr2_oxidation
        fkbp_binding = np.clip(fkbp_binding, 0.1, 0.9)
        
        # SR Ca²⁺ leak
        sr_ca_leak = (0.3 * pka_phos + 0.4 * camkii_phos + 0.2 * ryr2_oxidation + 
                     0.1 * (1 - fkbp_binding) + tnf_ryr2_effect)
        
        # IP₃R-RyR2 coupling (CICR)
        cicr_coupling = 0.25 * ip3r_ca
        sr_ca_leak = sr_ca_leak + cicr_coupling
        
        self.results['pka_phos'] = pka_phos
        self.results['camkii_phos'] = camkii_phos
        self.results['ryr2_oxidation'] = ryr2_oxidation
        self.results['fkbp_binding'] = fkbp_binding
        self.results['sr_ca_leak'] = sr_ca_leak
    
    def _calculate_dad_risk(self):
        """Module 9: Integrated DAD risk (enhanced with inflammation V4.0)"""
        sr_leak = self.results['sr_ca_leak']
        ip3r_ca = self.results['ip3r_ca_release']
        if_current = self.results['if_current']
        inflammation = self.results['inflammation_score']
        neutrophil = self.results['neutrophil_infiltration']
        
        # RyR2-mediated DAD (50% weight)
        ryr2_dad = sr_leak / (0.5 + sr_leak)
        
        # IP₃R-mediated DAD (35% weight)
        ip3r_dad = ip3r_ca / (0.8 + ip3r_ca)
        
        # Ectopic automaticity from atrial HCN (15% weight)
        ectopic = if_current * 0.3
        
        # V4.0: Inflammation-enhanced DAD risk
        # IL-1β and TNF-α increase NCX activity, amplifying DAD
        inflammation_dad_amplifier = 1 + 0.15 * (inflammation - 1)
        inflammation_dad_amplifier = np.maximum(inflammation_dad_amplifier, 1.0)
        
        # Neutrophil-mediated myocardial injury increases DAD substrate
        neutrophil_dad_contribution = 0.05 * (neutrophil - 1)
        neutrophil_dad_contribution = np.maximum(neutrophil_dad_contribution, 0)
        
        # Synergy term for simultaneous RyR2 + IP₃R release
        synergy = 0.30 * ryr2_dad * ip3r_dad
        
        # Total DAD risk with inflammation amplification
        total_dad_raw = (0.50 * ryr2_dad + 0.35 * ip3r_dad + 0.15 * ectopic + 
                        synergy + neutrophil_dad_contribution)
        total_dad = total_dad_raw * inflammation_dad_amplifier
        total_dad = np.clip(total_dad, 0, 1)
        
        self.results['ryr2_dad'] = ryr2_dad
        self.results['ip3r_dad'] = ip3r_dad
        self.results['ectopic_dad'] = ectopic
        self.results['inflammation_dad_amplifier'] = inflammation_dad_amplifier
        self.results['total_dad_risk'] = total_dad
    
    def _calculate_electrophysiology(self):
        """Module 10: Atrial electrophysiology (enhanced with inflammation V4.0)"""
        hr = self.results['heart_rate']
        net_ros = self.results['net_ros']
        inflammation = self.results['inflammation_score']
        il6 = self.results['il6']
        
        # APD rate adaptation (shortens with increasing HR)
        apd_baseline = 250  # ms at 70 bpm
        apd = apd_baseline * (70 / hr) ** 0.3
        
        # ERP (slightly shorter than APD)
        erp = apd * 0.85
        
        # Conduction velocity
        cv_baseline = 0.8  # m/s
        
        # ROS reduces CV through Cx43 lateralization
        ros_cv_reduction = 0.15 * (net_ros - 1)
        ros_cv_reduction = np.maximum(ros_cv_reduction, 0)
        
        # V4.0: Inflammation reduces CV
        # IL-6 and general inflammation impair gap junction function
        inflammation_cv_reduction = 0.10 * (inflammation - 1) + 0.05 * (il6 - 1)
        inflammation_cv_reduction = np.maximum(inflammation_cv_reduction, 0)
        
        cv = cv_baseline * (1 - ros_cv_reduction - inflammation_cv_reduction)
        cv = np.maximum(cv, 0.3)
        
        # Atrial wavelength
        wavelength = erp * cv
        
        self.results['apd'] = apd
        self.results['erp'] = erp
        self.results['cv'] = cv
        self.results['wavelength'] = wavelength
    
    def _calculate_af_protection(self):
        """Module 11: Integrated AF Protection Index"""
        wavelength = self.results['wavelength']
        total_dad = self.results['total_dad_risk']
        inflammation = self.results['inflammation_score']
        
        # Reentry protection (wavelength-based)
        wavelength_baseline = 250 * 0.85 * 0.8  # Normal state reference
        reentry_protection = wavelength / wavelength_baseline
        
        # Triggered activity protection (DAD-based)
        triggered_protection = 1 - 0.5 * total_dad
        
        # V4.0: Inflammation penalty
        # High inflammation directly increases AF risk
        inflammation_penalty = 1 - 0.1 * np.maximum(inflammation - 1, 0)
        inflammation_penalty = np.maximum(inflammation_penalty, 0.5)
        
        # Total AF Protection Index
        af_protection = reentry_protection * triggered_protection * inflammation_penalty
        af_protection = np.clip(af_protection, 0, 1.5)
        
        self.results['reentry_protection'] = reentry_protection
        self.results['triggered_protection'] = triggered_protection
        self.results['inflammation_penalty'] = inflammation_penalty
        self.results['af_protection_index'] = af_protection

    def _calculate_safety(self):
        """
        Module 12: Safety Endpoints (V4.3)

        Quantifies safety risks:
        1. Bradycardia Risk - Based on HR reduction and HCN blockade
        2. Hypotension Risk - Based on α₁-blockade and negative inotropy
        3. Bronchospasm Risk - Based on β₂-receptor occupancy (non-selective agents)
        4. Fatigue/CNS Risk - Based on lipophilicity (blood-brain barrier penetration)
        5. AV Block Risk - Based on AV conduction slowing
        6. Composite Safety Score - Weighted integration
        """
        d = self.drug
        s = self.state
        hr = self.results['heart_rate']
        beta2_occ = self.results['beta2_drug_occ']
        alpha1_occ = self.results['alpha1_drug_occ']
        conc = self.results['plasma_conc_nM']

        # Normalize concentration for safety calculations (0-1 scale based on typical therapeutic range)
        conc_normalized = np.clip(conc / 500, 0, 1)  # 500 nM as reference therapeutic concentration

        # --- 1. Bradycardia Risk ---
        # Based on absolute HR and HR reduction from baseline
        baseline_hr = s.baseline_hr
        hr_reduction = (baseline_hr - hr) / baseline_hr

        # Severe bradycardia: HR < 50 bpm = high risk
        # Moderate bradycardia: HR 50-60 bpm = moderate risk
        bradycardia_hr_component = np.where(hr < 50, 1.0,
                                   np.where(hr < 60, 0.6,
                                   np.where(hr < 70, 0.3, 0.1)))

        # HCN blockade component (propranolol has strongest effect)
        hcn_block = self.results.get('direct_hcn_block', np.zeros_like(hr))
        bradycardia_hcn_component = hcn_block * 0.5

        # Combined bradycardia risk
        bradycardia_risk = np.clip(bradycardia_hr_component + bradycardia_hcn_component, 0, 1)

        # --- 2. Hypotension Risk ---
        # Based on α₁-receptor blockade (carvedilol-specific) and negative inotropy
        # α₁-blockade causes vasodilation → hypotension
        alpha1_hypotension = alpha1_occ * 0.8  # Strong contribution from α₁-block

        # Negative inotropy reduces cardiac output → hypotension
        inotropy_hypotension = d.negative_inotropy * conc_normalized * 0.4

        # Combined hypotension risk
        hypotension_risk = np.clip(alpha1_hypotension + inotropy_hypotension, 0, 1)

        # --- 3. Bronchospasm Risk ---
        # Based on β₂-receptor occupancy (non-selective agents block β₂ in bronchi)
        # β₁-selective agents have lower risk
        # Risk is relevant mainly for patients with asthma/COPD (not explicitly modeled)

        # Selectivity factor: lower selectivity = higher bronchospasm risk
        selectivity_factor = 1 / (1 + d.beta1_selectivity / 10)  # Sigmoid scaling

        # Bronchospasm risk = β₂ occupancy × selectivity factor
        bronchospasm_risk = beta2_occ * selectivity_factor
        bronchospasm_risk = np.clip(bronchospasm_risk, 0, 1)

        # --- 4. Fatigue/CNS Risk ---
        # Based on lipophilicity (logP) - higher logP = more BBB penetration
        # Symptoms: fatigue, depression, vivid dreams, sleep disturbance

        # LogP > 2.5 = significant CNS penetration
        # LogP < 1.5 = hydrophilic, minimal CNS effects
        logp_normalized = (d.logP - 1.5) / 3.0  # Scale 1.5-4.5 to 0-1
        logp_normalized = np.clip(logp_normalized, 0, 1)

        # CNS risk scales with concentration and lipophilicity
        fatigue_cns_risk = logp_normalized * conc_normalized * 0.8
        fatigue_cns_risk = np.clip(fatigue_cns_risk, 0, 1)

        # --- 5. AV Block Risk ---
        # Based on AV conduction delay parameter and β₁ occupancy
        beta1_occ = self.results['beta1_drug_occ']

        av_block_risk = d.av_conduction_delay * beta1_occ * 0.6
        av_block_risk = np.clip(av_block_risk, 0, 1)

        # --- 6. Composite Safety Score ---
        # Lower score = safer drug (0 = safest, 1 = highest risk)
        # Weighted by clinical importance
        composite_safety_risk = (
            0.30 * bradycardia_risk +      # Bradycardia - most common
            0.25 * hypotension_risk +      # Hypotension - clinically significant
            0.20 * bronchospasm_risk +     # Bronchospasm - severe in susceptible patients
            0.15 * fatigue_cns_risk +      # Fatigue - affects QoL
            0.10 * av_block_risk           # AV block - rare but serious
        )

        # Safety Index = 1 - risk (higher = safer)
        safety_index = 1 - composite_safety_risk

        # Store results
        self.results['bradycardia_risk'] = bradycardia_risk
        self.results['hypotension_risk'] = hypotension_risk
        self.results['bronchospasm_risk'] = bronchospasm_risk
        self.results['fatigue_cns_risk'] = fatigue_cns_risk
        self.results['av_block_risk'] = av_block_risk
        self.results['composite_safety_risk'] = composite_safety_risk
        self.results['safety_index'] = safety_index

    def get_summary_at_time(self, t_hours: float = 4.0) -> Dict:
        """Get summary statistics at specified time point"""
        idx = np.argmin(np.abs(self.time_points - t_hours))
        
        summary = {
            'drug': self.drug.name,
            'state': self.state.name,
            'time_h': t_hours,
            
            # Receptor occupancy
            'beta1_drug_occ': self.results['beta1_drug_occ'][idx],
            'beta2_drug_occ': self.results['beta2_drug_occ'][idx],
            'alpha1_drug_occ': self.results['alpha1_drug_occ'][idx],
            
            # Heart rate
            'heart_rate': self.results['heart_rate'][idx],
            
            # V3.0 Mechanisms
            'nox2_suppression': self.results['nox2_suppression'][idx],
            'metabolite_scavenging': self.results['metabolite_scavenging'][idx],
            'net_ros': self.results['net_ros'][idx],
            'ip3_conc': self.results['ip3_conc'][idx],
            'ip3r_dad': self.results['ip3r_dad'][idx],
            
            # V4.0 Inflammation
            'nfkb_activity': self.results['nfkb_activity'][idx],
            'nlrp3_activity': self.results['nlrp3_activity'][idx],
            'tnf_alpha': self.results['tnf_alpha'][idx],
            'il1b': self.results['il1b'][idx],
            'il6': self.results['il6'][idx],
            'il10': self.results['il10'][idx],
            'neutrophil_infiltration': self.results['neutrophil_infiltration'][idx],
            'inflammation_score': self.results['inflammation_score'][idx],
            'neutrophil_stunning': self.results['neutrophil_stunning_effect'][idx],
            
            # DAD components
            'ryr2_dad': self.results['ryr2_dad'][idx],
            'total_dad_risk': self.results['total_dad_risk'][idx],
            'inflammation_dad_amplifier': self.results['inflammation_dad_amplifier'][idx],
            
            # Electrophysiology
            'cv': self.results['cv'][idx],
            'wavelength': self.results['wavelength'][idx],
            
            # Protection indices
            'reentry_protection': self.results['reentry_protection'][idx],
            'triggered_protection': self.results['triggered_protection'][idx],
            'inflammation_penalty': self.results['inflammation_penalty'][idx],
            'af_protection_index': self.results['af_protection_index'][idx],

            # V4.3 Safety endpoints
            'bradycardia_risk': self.results['bradycardia_risk'][idx],
            'hypotension_risk': self.results['hypotension_risk'][idx],
            'bronchospasm_risk': self.results['bronchospasm_risk'][idx],
            'fatigue_cns_risk': self.results['fatigue_cns_risk'][idx],
            'av_block_risk': self.results['av_block_risk'][idx],
            'composite_safety_risk': self.results['composite_safety_risk'][idx],
            'safety_index': self.results['safety_index'][idx],
        }

        return summary


# =============================================================================
# SIMULATION RUNNER
# =============================================================================

def run_all_simulations():
    """Run simulations for all drug-state combinations (V4.1: condition-specific durations)"""
    results = {}

    drug_names = ['carvedilol', 'bisoprolol', 'metoprolol', 'propranolol', 'esmolol']
    state_names = ['thyrotoxic', 'hfref', 'postop']

    # Condition-specific evaluation time points
    eval_times_by_state = {
        'thyrotoxic': [4.0, 24.0, 168.0, 504.0, 1008.0],        # 6 weeks: 4h, 1d, 1w, 3w, 6w
        'hfref': [4.0, 24.0, 168.0, 720.0, 2160.0, 4320.0],     # 6 months: 4h, 1d, 1w, 1m, 3m, 6m
        'postop': [4.0, 24.0, 48.0, 72.0]                        # 72 hours
    }

    for state_name in state_names:
        state = STATES[state_name]
        results[state_name] = {}
        evaluation_times = eval_times_by_state[state_name]

        for drug_name in drug_names:
            drug = DRUGS[drug_name]

            model = QSPModelV4(drug, state)
            model.run_simulation()

            # Store summaries at state-specific time points
            summaries = {t: model.get_summary_at_time(t) for t in evaluation_times}

            results[state_name][drug_name] = {
                'model': model,
                'summary': summaries[4.0],  # Default for backward compatibility
                'summaries': summaries,  # All time points
                'eval_times': evaluation_times  # Store which times were evaluated
            }

    return results


def print_results_table(results: Dict):
    """Print formatted results table"""
    
    print("\n" + "="*100)
    print("QSP MODEL V4.0 RESULTS - AF PROTECTION INDEX AND INFLAMMATION METRICS")
    print("="*100)
    
    for state_name, state_results in results.items():
        state = STATES[state_name]
        print(f"\n{'='*100}")
        print(f"STATE: {state.name}")
        print(f"Baseline Inflammation: TNF-a={state.baseline_tnf}x, IL-1b={state.baseline_il1b}x, "
              f"IL-6={state.baseline_il6}x, Neutrophils={state.neutrophil_count}x")
        print("-"*100)
        
        # Header
        print(f"{'Drug':<12} {'AF Prot':>8} {'Inflam':>8} {'TNF-a':>8} {'IL-1b':>8} "
              f"{'IL-6':>8} {'IL-10':>8} {'Neutr':>8} {'NF-kB':>8} {'DAD%':>8}")
        print("-"*100)
        
        # Sort by AF protection
        sorted_drugs = sorted(state_results.items(), 
                             key=lambda x: x[1]['summary']['af_protection_index'],
                             reverse=True)
        
        for drug_name, data in sorted_drugs:
            s = data['summary']
            print(f"{s['drug']:<12} {s['af_protection_index']:>8.3f} "
                  f"{s['inflammation_score']:>8.2f} {s['tnf_alpha']:>8.2f} "
                  f"{s['il1b']:>8.2f} {s['il6']:>8.2f} {s['il10']:>8.2f} "
                  f"{s['neutrophil_infiltration']:>8.2f} {s['nfkb_activity']:>8.2f} "
                  f"{s['total_dad_risk']*100:>7.1f}%")
        
        # Calculate improvements vs bisoprolol
        biso_af = state_results['bisoprolol']['summary']['af_protection_index']
        print("\n" + "-"*50)
        print("Relative Improvement vs Bisoprolol:")
        for drug_name, data in sorted_drugs:
            if drug_name != 'bisoprolol':
                af = data['summary']['af_protection_index']
                improvement = (af - biso_af) / biso_af * 100
                print(f"  {data['summary']['drug']}: {improvement:+.1f}%")


def print_inflammation_comparison(results: Dict):
    """Print inflammation-specific comparison table"""
    
    print("\n" + "="*100)
    print("V4.0 ANTI-INFLAMMATORY MECHANISM COMPARISON")
    print("="*100)
    
    print(f"\n{'Drug':<12} {'NF-kB Inh':>10} {'NLRP3 Inh':>10} {'Neut Stun':>10} "
          f"{'b-ARR2':>10} {'COX-2 Sup':>10} {'IL-10 Ind':>10}")
    print("-"*100)
    
    for drug_name, drug in DRUGS.items():
        print(f"{drug.name:<12} {drug.nfkb_inhibition*100:>9.0f}% "
              f"{drug.nlrp3_inhibition*100:>9.0f}% {drug.neutrophil_stunning*100:>9.0f}% "
              f"{drug.beta_arrestin2_bias*100:>9.0f}% {drug.cox2_suppression*100:>9.0f}% "
              f"{drug.il10_induction*100:>9.0f}%")
    
    print("\n" + "-"*100)
    print("Key Mechanistic Distinctions:")
    print("  * Carvedilol: Strongest NF-kB + NLRP3 inhibition, highest IL-10 induction")
    print("  * Metoprolol: 60% neutrophil stunning (assigned; ADRB1-dependent in the cited mouse studies)")
    print("  * Bisoprolol: Moderate anti-inflammatory, strongest hsCRP reduction (clinical)")
    print("  * Propranolol: Weak anti-inflammatory (did NOT reduce infarct size like metoprolol)")
    print("  * Esmolol: minimal anti-inflammatory efficacy assigned")


# =============================================================================
# MAIN EXECUTION
# =============================================================================

if __name__ == "__main__":
    print("\n" + "="*100)
    print("QSP MODEL V4.1: CONDITION-SPECIFIC SIMULATION DURATIONS")
    print("Beta-Blocker Comparison in Atrial Fibrillation Under High Adrenergic Conditions")
    print("="*100)

    # Print dosing regimens
    print("\nDosing Regimens:")
    for drug_name, drug in DRUGS.items():
        if drug.is_iv_infusion:
            print(f"  {drug.name}: {drug.dose_mg} mcg/kg/min continuous IV infusion")
        else:
            interval_name = {8.0: 'TID', 12.0: 'BID', 24.0: 'QD'}[drug.dosing_interval_h]
            print(f"  {drug.name}: {drug.dose_mg} mg {interval_name}")

    # Print condition-specific durations
    print("\nCondition-Specific Simulation Durations:")
    for state_name in ['thyrotoxic', 'hfref', 'postop']:
        state = STATES[state_name]
        days = state.simulation_duration_h / 24
        print(f"  {state.name}: {int(state.simulation_duration_h)} hours ({days:.0f} days)")

    # Run all simulations
    print("\nRunning simulations with condition-specific durations...")
    results = run_all_simulations()

    # Print main results
    print_results_table(results)

    # Print inflammation comparison
    print_inflammation_comparison(results)

    # Summary for each condition with its specific duration
    print("\n" + "="*100)
    print("V4.2 KEY FINDINGS: AF PROTECTION AT CONDITION-SPECIFIC ENDPOINTS")
    print("Extended durations: Thyrotoxic (6 weeks), HFrEF (6 months), Post-op (72h)")
    print("="*100)

    # Post-operative AF (72h)
    print("\n=== POST-OPERATIVE AF (72 hours - POAF peaks at 24-72h) ===")
    print(f"\n{'Drug':<12} {'t=4h':>10} {'t=24h':>10} {'t=48h':>10} {'t=72h':>10}")
    print("-"*55)
    postop = results['postop']
    for drug_name in ['carvedilol', 'metoprolol', 'bisoprolol', 'propranolol', 'esmolol']:
        summaries = postop[drug_name]['summaries']
        print(f"{DRUGS[drug_name].name:<12} "
              f"{summaries[4.0]['af_protection_index']:>10.3f} "
              f"{summaries[24.0]['af_protection_index']:>10.3f} "
              f"{summaries[48.0]['af_protection_index']:>10.3f} "
              f"{summaries[72.0]['af_protection_index']:>10.3f}")

    # Thyrotoxic AF (6 weeks)
    print("\n=== THYROTOXIC AF (6 weeks - time to achieve euthyroidism) ===")
    print(f"\n{'Drug':<12} {'t=4h':>8} {'t=1d':>8} {'t=1w':>8} {'t=3w':>8} {'t=6w':>8}")
    print("-"*65)
    thyro = results['thyrotoxic']
    for drug_name in ['carvedilol', 'metoprolol', 'bisoprolol', 'propranolol']:  # esmolol excluded
        summaries = thyro[drug_name]['summaries']
        print(f"{DRUGS[drug_name].name:<12} "
              f"{summaries[4.0]['af_protection_index']:>8.3f} "
              f"{summaries[24.0]['af_protection_index']:>8.3f} "
              f"{summaries[168.0]['af_protection_index']:>8.3f} "
              f"{summaries[504.0]['af_protection_index']:>8.3f} "
              f"{summaries[1008.0]['af_protection_index']:>8.3f}")

    # HFrEF + AF (6 months)
    print("\n=== HFrEF + AF (6 months - chronic steady-state, clinical trial duration) ===")
    print(f"\n{'Drug':<12} {'t=4h':>8} {'t=1d':>8} {'t=1w':>8} {'t=1m':>8} {'t=3m':>8} {'t=6m':>8}")
    print("-"*75)
    hfref = results['hfref']
    for drug_name in ['carvedilol', 'metoprolol', 'bisoprolol', 'propranolol']:  # esmolol excluded
        summaries = hfref[drug_name]['summaries']
        print(f"{DRUGS[drug_name].name:<12} "
              f"{summaries[4.0]['af_protection_index']:>8.3f} "
              f"{summaries[24.0]['af_protection_index']:>8.3f} "
              f"{summaries[168.0]['af_protection_index']:>8.3f} "
              f"{summaries[720.0]['af_protection_index']:>8.3f} "
              f"{summaries[2160.0]['af_protection_index']:>8.3f} "
              f"{summaries[4320.0]['af_protection_index']:>8.3f}")

    # Summary of carvedilol advantage at endpoint for each condition
    print("\n" + "="*100)
    print("CARVEDILOL ADVANTAGE VS BISOPROLOL AT CONDITION-SPECIFIC ENDPOINTS")
    print("="*100)
    endpoints = {'postop': 72.0, 'thyrotoxic': 1008.0, 'hfref': 4320.0}
    for state_name, endpoint in endpoints.items():
        state = STATES[state_name]
        carv_af = results[state_name]['carvedilol']['summaries'][endpoint]['af_protection_index']
        biso_af = results[state_name]['bisoprolol']['summaries'][endpoint]['af_protection_index']
        improvement = (carv_af - biso_af) / biso_af * 100 if biso_af > 0 else 0
        print(f"  {state.name} (t={int(endpoint)}h): Carvedilol {improvement:+.1f}% vs Bisoprolol")

    # V4.3: Safety Endpoints Analysis
    print("\n" + "="*100)
    print("V4.3 SAFETY ENDPOINTS ANALYSIS")
    print("Risk Scale: 0% = No Risk, 100% = Maximum Risk | Safety Index: Higher = Safer")
    print("="*100)

    # Safety comparison for Post-Operative AF (all 5 drugs at 4h)
    print("\n=== POST-OPERATIVE AF SAFETY PROFILE (t=4h) ===")
    print(f"\n{'Drug':<12} {'Bradycard':>10} {'Hypotens':>10} {'Broncho':>10} {'Fatigue':>10} {'AV Block':>10} {'Safety':>10}")
    print(f"{'':12} {'Risk%':>10} {'Risk%':>10} {'Risk%':>10} {'Risk%':>10} {'Risk%':>10} {'Index':>10}")
    print("-"*82)
    postop = results['postop']
    for drug_name in ['carvedilol', 'bisoprolol', 'metoprolol', 'propranolol', 'esmolol']:
        s = postop[drug_name]['summaries'][4.0]
        print(f"{DRUGS[drug_name].name:<12} "
              f"{s['bradycardia_risk']*100:>10.1f} "
              f"{s['hypotension_risk']*100:>10.1f} "
              f"{s['bronchospasm_risk']*100:>10.1f} "
              f"{s['fatigue_cns_risk']*100:>10.1f} "
              f"{s['av_block_risk']*100:>10.1f} "
              f"{s['safety_index']:>10.3f}")

    # Safety comparison across states for carvedilol vs bisoprolol
    print("\n=== SAFETY COMPARISON: CARVEDILOL vs BISOPROLOL ACROSS CONDITIONS (t=4h) ===")
    print(f"\n{'Condition':<20} {'Drug':<12} {'Brady%':>8} {'Hypo%':>8} {'Bronch%':>8} {'CNS%':>8} {'Safety':>8}")
    print("-"*80)
    for state_name in ['postop', 'thyrotoxic', 'hfref']:
        state = STATES[state_name]
        for drug_name in ['carvedilol', 'bisoprolol']:
            s = results[state_name][drug_name]['summaries'][4.0]
            print(f"{state.name:<20} {DRUGS[drug_name].name:<12} "
                  f"{s['bradycardia_risk']*100:>8.1f} "
                  f"{s['hypotension_risk']*100:>8.1f} "
                  f"{s['bronchospasm_risk']*100:>8.1f} "
                  f"{s['fatigue_cns_risk']*100:>8.1f} "
                  f"{s['safety_index']:>8.3f}")

    # Drug safety parameters summary
    print("\n=== DRUG SAFETY PARAMETERS (Intrinsic Properties) ===")
    print(f"\n{'Drug':<12} {'B1-Select':>10} {'logP':>8} {'Neg Inot':>10} {'AV Delay':>10} {'Profile':>15}")
    print("-"*75)
    safety_profiles = {
        'carvedilol': 'Hypotension risk',
        'bisoprolol': 'Excellent safety',
        'metoprolol': 'Good safety',
        'propranolol': 'CNS/Brady risk',
        'esmolol': 'Titratable/Safe'
    }
    for drug_name in ['carvedilol', 'bisoprolol', 'metoprolol', 'propranolol', 'esmolol']:
        d = DRUGS[drug_name]
        print(f"{d.name:<12} "
              f"{d.beta1_selectivity:>10.1f} "
              f"{d.logP:>8.2f} "
              f"{d.negative_inotropy:>10.2f} "
              f"{d.av_conduction_delay:>10.2f} "
              f"{safety_profiles[drug_name]:>15}")

    # Efficacy-Safety Trade-off Summary
    print("\n=== EFFICACY-SAFETY TRADE-OFF SUMMARY (Post-Op AF, t=4h) ===")
    print(f"\n{'Drug':<12} {'AF Protect':>12} {'Safety':>10} {'Efficacy/':>12} {'Rank':>6}")
    print(f"{'':12} {'Index':>12} {'Index':>10} {'Safety':>12} {'':>6}")
    print("-"*60)
    postop = results['postop']
    trade_offs = []
    for drug_name in ['carvedilol', 'bisoprolol', 'metoprolol', 'propranolol', 'esmolol']:
        s = postop[drug_name]['summaries'][4.0]
        af_prot = s['af_protection_index']
        safety = s['safety_index']
        ratio = af_prot / (1.01 - safety) if safety < 1 else af_prot * 100  # Efficacy/Risk ratio
        trade_offs.append((drug_name, af_prot, safety, ratio))

    # Sort by efficacy/safety ratio
    trade_offs.sort(key=lambda x: x[3], reverse=True)
    for rank, (drug_name, af_prot, safety, ratio) in enumerate(trade_offs, 1):
        print(f"{DRUGS[drug_name].name:<12} "
              f"{af_prot:>12.3f} "
              f"{safety:>10.3f} "
              f"{ratio:>12.2f} "
              f"{rank:>6}")

    print("\n" + "-"*60)
    print("Key: Higher Efficacy/Safety ratio = Better overall profile")
    print("Carvedilol: Best efficacy but hypotension risk from alpha1-blockade")
    print("Bisoprolol: Best safety profile but lower anti-inflammatory efficacy")
    print("Propranolol: Highest bradycardia risk (HCN block) and CNS effects")

    print("\n" + "="*100)
    print("Simulation complete. V4.3 with safety endpoints executed successfully.")
    print("="*100)
