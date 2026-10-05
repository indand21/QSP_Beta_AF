"""
Generate detailed comparison tables for all parameters across drugs and states.

These tables are an ACUTE snapshot at t = 4 h after the first dose (exploratory; the
source of the manuscript's acute heart-rate comparison). The manuscript's primary
outcomes are reported at the condition-specific endpoints (thyrotoxic 6 wk, HFrEF
6 mo, post-operative 72 h); for those see regenerate_consistent_outputs.py ->
consistent_outputs.txt. The numbered blocks below are local to this script and do
not correspond to manuscript table numbers.
"""

import numpy as np
import pandas as pd
from qsp_model_v4 import *

def generate_comprehensive_comparison():
    """Generate detailed comparison tables"""
    
    print("\n" + "="*120)
    print("COMPREHENSIVE QSP MODEL V4.3 COMPARISON (ACUTE, t=4h)")
    print("="*120)
    
    drug_names = ['carvedilol', 'bisoprolol', 'metoprolol', 'propranolol', 'esmolol']
    state_names = ['thyrotoxic', 'hfref', 'postop']
    
    # Run all simulations
    all_results = {}
    all_models = {}
    for state_name in state_names:
        state = STATES[state_name]
        all_results[state_name] = {}
        all_models[state_name] = {}
        for drug_name in drug_names:
            drug = DRUGS[drug_name]
            model = QSPModelV4(drug, state)
            model.run_simulation()
            all_results[state_name][drug_name] = model.get_summary_at_time(4.0)
            all_models[state_name][drug_name] = model
    
    # Block 1: AF Protection and Overall Metrics
    print("\n" + "="*120)
    print("BLOCK 1: AF PROTECTION INDEX AND KEY OUTCOMES (t=4h)")
    print("="*120)
    
    for state_name in state_names:
        state = STATES[state_name]
        print(f"\n{state.name}")
        print("-" * 120)
        print(f"{'Drug':<15} {'AF Prot':>10} {'DAD Risk':>10} {'ROS':>10} {'Inflam':>10} "
              f"{'CV (m/s)':>10} {'WL (cm)':>10} {'HR (bpm)':>10}")
        print("-" * 120)

        for drug_name in drug_names:
            s = all_results[state_name][drug_name]
            print(f"{s['drug']:<15} {s['af_protection_index']:>10.3f} "
                  f"{s['total_dad_risk']*100:>9.1f}% {s['net_ros']:>10.2f} "
                  f"{s['inflammation_score']:>10.2f} {s['cv']:>10.3f} "
                  f"{s['wavelength']:>10.1f} {s['heart_rate']:>10.1f}")
    
    # Block 2: Inflammation Markers
    print("\n" + "="*120)
    print("BLOCK 2: INFLAMMATION MARKERS (t=4h)")
    print("="*120)

    for state_name in state_names:
        state = STATES[state_name]
        print(f"\n{state.name}")
        print("-" * 120)
        print(f"{'Drug':<15} {'NF-κB':>10} {'NLRP3':>10} {'TNF-α':>10} {'IL-1β':>10} "
              f"{'IL-6':>10} {'IL-10':>10} {'Neutrophil':>12} {'Neut Stun':>12}")
        print("-" * 120)

        for drug_name in drug_names:
            s = all_results[state_name][drug_name]
            print(f"{s['drug']:<15} {s['nfkb_activity']:>10.2f} "
                  f"{s['nlrp3_activity']:>10.2f} {s['tnf_alpha']:>10.2f} "
                  f"{s['il1b']:>10.2f} {s['il6']:>10.2f} {s['il10']:>10.2f} "
                  f"{s['neutrophil_infiltration']:>12.2f} {s['neutrophil_stunning']*100:>11.1f}%")
    
    # Block 3: Mechanistic Pathways
    print("\n" + "="*120)
    print("BLOCK 3: MECHANISTIC PATHWAY ACTIVITY (t=4h, Post-Operative AF)")
    print("="*120)

    state_name = 'postop'
    print(f"\n{'Drug':<15} {'β₁ Occ':>10} {'β₂ Occ':>10} {'α₁ Occ':>10} "
          f"{'RyR2 DAD':>12} {'IP₃R DAD':>12} {'Total DAD':>12} {'Reentry':>12}")
    print("-" * 120)

    for drug_name in drug_names:
        s = all_results[state_name][drug_name]
        print(f"{s['drug']:<15} {s['beta1_drug_occ']*100:>9.1f}% "
              f"{s['beta2_drug_occ']*100:>9.1f}% {s['alpha1_drug_occ']*100:>9.1f}% "
              f"{s['ryr2_dad']:>12.2f} {s['ip3r_dad']:>12.2f} "
              f"{s['total_dad_risk']:>12.2f} {s['reentry_protection']:>12.3f}")
    
    # Block 4: Relative Improvements
    print("\n" + "="*120)
    print("BLOCK 4: RELATIVE IMPROVEMENT VS BISOPROLOL (%, t=4h)")
    print("="*120)
    
    print(f"\n{'Drug':<15} {'Thyrotoxic':>15} {'HFrEF':>15} {'Post-Op':>15} {'Average':>15}")
    print("-" * 120)
    
    improvements = {}
    for drug_name in drug_names:
        improvements[drug_name] = []
        for state_name in state_names:
            drug_af = all_results[state_name][drug_name]['af_protection_index']
            biso_af = all_results[state_name]['bisoprolol']['af_protection_index']
            improvement = (drug_af - biso_af) / biso_af * 100
            improvements[drug_name].append(improvement)
        
        avg_improvement = np.mean(improvements[drug_name])
        print(f"{DRUGS[drug_name].name:<15} {improvements[drug_name][0]:>14.1f}% "
              f"{improvements[drug_name][1]:>14.1f}% {improvements[drug_name][2]:>14.1f}% "
              f"{avg_improvement:>14.1f}%")
    
    # Block 5: Drug Parameter Summary
    print("\n" + "="*120)
    print("BLOCK 5: DRUG PARAMETER SUMMARY")
    print("="*120)
    
    print(f"\n{'Drug':<15} {'Dose':>10} {'t½ (h)':>10} {'β₁ Ki':>10} {'β₂ Ki':>10} "
          f"{'α₁ Ki':>10} {'NOX2 Sup':>12} {'NF-κB Inh':>12} {'NLRP3 Inh':>12}")
    print("-" * 120)
    
    for drug_name in drug_names:
        d = DRUGS[drug_name]
        print(f"{d.name:<15} {d.dose_mg:>9.0f}mg {d.half_life_h:>10.1f} "
              f"{d.ki_beta1:>10.2f} {d.ki_beta2:>10.2f} {d.ki_alpha1:>10.1f} "
              f"{d.nox2_suppression*100:>11.0f}% {d.nfkb_inhibition*100:>11.0f}% "
              f"{d.nlrp3_inhibition*100:>11.0f}%")
    
    # Summary Statistics
    print("\n" + "="*120)
    print("SUMMARY STATISTICS")
    print("="*120)
    
    print("\n1. CARVEDILOL'S ADVANTAGE BY STATE:")
    for state_name in state_names:
        carv_af = all_results[state_name]['carvedilol']['af_protection_index']
        biso_af = all_results[state_name]['bisoprolol']['af_protection_index']
        improvement = (carv_af - biso_af) / biso_af * 100
        print(f"   {STATES[state_name].name}: {improvement:+.1f}%")
    
    print("\n2. INFLAMMATION REDUCTION (Post-Op AF, vs Baseline):")
    baseline_inflam = STATES['postop'].baseline_tnf  # Proxy for baseline
    for drug_name in ['carvedilol', 'metoprolol', 'bisoprolol']:
        inflam = all_results['postop'][drug_name]['inflammation_score']
        reduction = (10.0 - inflam) / 10.0 * 100  # 10.0 is max in model
        print(f"   {DRUGS[drug_name].name}: {reduction:.1f}% reduction (score: {inflam:.2f})")
    
    print("\n3. NEUTROPHIL STUNNING EFFICACY (Post-Op AF):")
    for drug_name in ['metoprolol', 'carvedilol', 'bisoprolol', 'propranolol']:
        stunning = all_results['postop'][drug_name]['neutrophil_stunning']
        print(f"   {DRUGS[drug_name].name}: {stunning*100:.1f}%")
    
    print("\n4. ROS REDUCTION (Post-Op AF, Baseline ROS = 2.95):")
    for drug_name in ['carvedilol', 'bisoprolol', 'metoprolol']:
        ros = all_results['postop'][drug_name]['net_ros']
        reduction = (2.95 - ros) / 2.95 * 100
        print(f"   {DRUGS[drug_name].name}: {reduction:.1f}% reduction (ROS: {ros:.2f})")
    
    print("\n" + "="*120)
    print("Analysis complete.")
    print("="*120)


if __name__ == "__main__":
    generate_comprehensive_comparison()

