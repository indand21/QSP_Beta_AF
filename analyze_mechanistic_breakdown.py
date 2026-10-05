"""
Mechanistic Breakdown Analysis for QSP Model V4.3
Analyzes carvedilol's multi-pathway advantage in detail (post-operative AF).

The sequential decomposition (beta -> alpha1 -> antioxidant -> anti-inflammatory) is
evaluated at the condition-specific endpoint (72 h for post-operative AF), and each
step is expressed as a share of the total drug-attributable benefit (full index minus
untreated baseline). This is the basis of manuscript Table 3 and Figure 4; the
canonical values for all three states are in consistent_outputs.txt
(regenerate_consistent_outputs.py), and the order-independent version is in
shapley_decomposition.py.
"""

import numpy as np
import matplotlib.pyplot as plt
from qsp_model_v4 import *

def analyze_carvedilol_mechanisms():
    """
    Decompose carvedilol's advantage into individual mechanistic contributions
    """
    
    print("\n" + "="*100)
    print("MECHANISTIC BREAKDOWN: CARVEDILOL'S MULTI-PATHWAY ADVANTAGE")
    print("="*100)
    
    # Focus on Post-Operative AF (most extreme inflammation)
    state = STATES['postop']
    t_end = state.simulation_duration_h  # condition-specific endpoint (72 h)
    
    # 1. Baseline (no drug)
    print("\n1. BASELINE (No Drug) - Post-Operative AF State:")
    print("-" * 100)
    
    # Create a "no drug" version of carvedilol
    no_drug = DrugParameters(
        name='No Drug', dose_mg=0, bioavailability=0, vd_L=1, half_life_h=1, mw=1,
        ki_beta1=1e6, ki_beta2=1e6, ki_alpha1=1e6
    )
    
    model_baseline = QSPModelV4(no_drug, state)
    model_baseline.run_simulation()
    baseline_summary = model_baseline.get_summary_at_time(t_end)
    
    print(f"  AF Protection Index: {baseline_summary['af_protection_index']:.3f}")
    print(f"  Inflammation Score: {baseline_summary['inflammation_score']:.2f}")
    print(f"  DAD Risk: {baseline_summary['total_dad_risk']*100:.1f}%")
    print(f"  ROS Level: {baseline_summary['net_ros']:.2f}")
    
    # 2. β-receptor blockade only (bisoprolol-like)
    print("\n2. β-RECEPTOR BLOCKADE ONLY (Bisoprolol-like):")
    print("-" * 100)
    
    beta_only = DrugParameters(
        name='Beta-Only', dose_mg=5, bioavailability=0.90, vd_L=200, half_life_h=11, mw=325.4,
        ki_beta1=0.13, ki_beta2=9.75, ki_alpha1=1500,
        nfkb_inhibition=0.25, il1b_reduction=0.35, il6_reduction=0.30, tnf_reduction=0.30,
        il10_induction=0.15, nlrp3_inhibition=0.10
    )
    
    model_beta = QSPModelV4(beta_only, state)
    model_beta.run_simulation()
    beta_summary = model_beta.get_summary_at_time(t_end)
    
    print(f"  AF Protection Index: {beta_summary['af_protection_index']:.3f}")
    print(f"  Improvement vs Baseline: {(beta_summary['af_protection_index']/baseline_summary['af_protection_index']-1)*100:+.1f}%")
    
    # 3. Add α₁-blockade (carvedilol without antioxidant/anti-inflammatory)
    print("\n3. ADD α₁-BLOCKADE (β + α₁):")
    print("-" * 100)
    
    beta_alpha = DrugParameters(
        name='Beta+Alpha', dose_mg=25, bioavailability=0.25, vd_L=115, half_life_h=7, mw=406.5,
        ki_beta1=0.9, ki_beta2=1.8, ki_alpha1=2.5,
        nfkb_inhibition=0.25, il1b_reduction=0.35, il6_reduction=0.30, tnf_reduction=0.30,
        il10_induction=0.15, nlrp3_inhibition=0.10
    )
    
    model_beta_alpha = QSPModelV4(beta_alpha, state)
    model_beta_alpha.run_simulation()
    ba_summary = model_beta_alpha.get_summary_at_time(t_end)
    
    print(f"  AF Protection Index: {ba_summary['af_protection_index']:.3f}")
    print(f"  Incremental Contribution: {(ba_summary['af_protection_index']-beta_summary['af_protection_index'])/beta_summary['af_protection_index']*100:+.1f}%")
    
    # 4. Add antioxidant effects
    print("\n4. ADD ANTIOXIDANT EFFECTS (β + α₁ + Antioxidant):")
    print("-" * 100)
    
    beta_alpha_ao = DrugParameters(
        name='Beta+Alpha+AO', dose_mg=25, bioavailability=0.25, vd_L=115, half_life_h=7, mw=406.5,
        ki_beta1=0.9, ki_beta2=1.8, ki_alpha1=2.5,
        nox2_suppression=0.45, metabolite_fraction=0.10, metabolite_ao_potency=50,
        nfkb_inhibition=0.25, il1b_reduction=0.35, il6_reduction=0.30, tnf_reduction=0.30,
        il10_induction=0.15, nlrp3_inhibition=0.10
    )
    
    model_baa = QSPModelV4(beta_alpha_ao, state)
    model_baa.run_simulation()
    baa_summary = model_baa.get_summary_at_time(t_end)
    
    print(f"  AF Protection Index: {baa_summary['af_protection_index']:.3f}")
    print(f"  Incremental Contribution: {(baa_summary['af_protection_index']-ba_summary['af_protection_index'])/ba_summary['af_protection_index']*100:+.1f}%")
    
    # 5. Full carvedilol (add enhanced anti-inflammatory)
    print("\n5. FULL CARVEDILOL (β + α₁ + Antioxidant + Enhanced Anti-Inflammatory):")
    print("-" * 100)
    
    model_carv = QSPModelV4(DRUGS['carvedilol'], state)
    model_carv.run_simulation()
    carv_summary = model_carv.get_summary_at_time(t_end)
    
    print(f"  AF Protection Index: {carv_summary['af_protection_index']:.3f}")
    print(f"  Incremental Contribution: {(carv_summary['af_protection_index']-baa_summary['af_protection_index'])/baa_summary['af_protection_index']*100:+.1f}%")
    
    # Summary table
    print("\n" + "="*100)
    print(f"MECHANISTIC CONTRIBUTION SUMMARY (Post-Operative AF, t = {t_end:.0f} h)")
    print("="*100)
    
    contributions = [
        ("Baseline (No Drug)", baseline_summary['af_protection_index'], 0),
        ("β-Receptor Blockade", beta_summary['af_protection_index'], 
         (beta_summary['af_protection_index']-baseline_summary['af_protection_index'])),
        ("+ α₁-Blockade", ba_summary['af_protection_index'],
         (ba_summary['af_protection_index']-beta_summary['af_protection_index'])),
        ("+ Antioxidant", baa_summary['af_protection_index'],
         (baa_summary['af_protection_index']-ba_summary['af_protection_index'])),
        ("+ Enhanced Anti-Inflammatory", carv_summary['af_protection_index'],
         (carv_summary['af_protection_index']-baa_summary['af_protection_index']))
    ]
    
    print(f"\n{'Mechanism':<35} {'AF Protection':>15} {'Incremental':>15} {'% of Total':>15}")
    print("-" * 100)
    
    total_improvement = carv_summary['af_protection_index'] - baseline_summary['af_protection_index']
    
    for name, af_prot, increment in contributions:
        pct_of_total = (increment / total_improvement * 100) if total_improvement > 0 else 0
        print(f"{name:<35} {af_prot:>15.3f} {increment:>15.3f} {pct_of_total:>14.1f}%")
    
    print("\n" + "="*100)
    
    return {
        'baseline': baseline_summary,
        'beta_only': beta_summary,
        'beta_alpha': ba_summary,
        'beta_alpha_ao': baa_summary,
        'full_carvedilol': carv_summary
    }


if __name__ == "__main__":
    results = analyze_carvedilol_mechanisms()

