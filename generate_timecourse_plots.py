"""
Generate time-course plots for key parameters across all beta-blockers
V4.3: Extended condition-specific simulation durations with multiple dosing
  - Thyrotoxic AF: 6 weeks (1008 hours) - Time to achieve euthyroidism
  - HFrEF + AF: 6 months (4320 hours) - Clinical trial follow-up duration
  - Post-Operative AF: 72 hours - POAF peaks at 24-72h
Esmolol excluded from extended simulations (not clinically feasible for prolonged IV)

Output (figures/): timecourse_postop_72h.png (manuscript Figure 2),
timecourse_thyrotoxic_1008h.png (Supplementary Figure S6),
timecourse_hfref_4320h.png (Supplementary Figure S7)
"""

import os

import numpy as np
import matplotlib.pyplot as plt
from qsp_model_v4 import *

def plot_timecourse_comparison(state_name='postop'):
    """Generate comprehensive time-course plots with condition-specific duration"""

    state = STATES[state_name]
    duration_h = state.simulation_duration_h

    # Esmolol excluded from 7-day simulations (not clinically feasible for prolonged IV infusion)
    if state_name in ['thyrotoxic', 'hfref']:
        drug_names = ['carvedilol', 'bisoprolol', 'metoprolol', 'propranolol']
        dosing_note = 'Carvedilol BID, Bisoprolol QD, Metoprolol BID, Propranolol TID'
    else:
        drug_names = ['carvedilol', 'bisoprolol', 'metoprolol', 'propranolol', 'esmolol']
        dosing_note = 'Carvedilol BID, Bisoprolol QD, Metoprolol BID, Propranolol TID, Esmolol IV'

    colors = {'carvedilol': '#d62728', 'bisoprolol': '#1f77b4', 'metoprolol': '#2ca02c',
              'propranolol': '#ff7f0e', 'esmolol': '#9467bd'}

    # Run simulations
    models = {}
    for drug_name in drug_names:
        drug = DRUGS[drug_name]
        model = QSPModelV4(drug, state)
        model.run_simulation()
        models[drug_name] = model

    # Create figure with subplots
    fig, axes = plt.subplots(3, 3, figsize=(18, 14))

    # Format duration for title
    if duration_h > 1008:  # > 6 weeks = use months
        months = duration_h / 720
        duration_str = f'{int(months)}-Month' if months == int(months) else f'{months:.1f}-Month'
    elif duration_h >= 168:  # >= 1 week = use weeks
        weeks = duration_h / 168
        duration_str = f'{int(weeks)}-Week' if weeks == int(weeks) else f'{weeks:.1f}-Week'
    else:
        duration_str = f'{int(duration_h)}-Hour'

    fig.suptitle(f'{duration_str} Time-Course Analysis - {state.name}\n'
                 f'(Multiple Dosing: {dosing_note})',
                 fontsize=14, fontweight='bold')

    # Dynamic x-axis settings based on duration
    if duration_h <= 72:
        x_ticks = [0, 12, 24, 36, 48, 60, 72]
        x_labels = None  # Use default numeric labels
    elif duration_h <= 168:
        x_ticks = [0, 24, 48, 72, 96, 120, 144, 168]
        x_labels = None
    elif duration_h <= 1008:  # 6 weeks
        x_ticks = [0, 168, 336, 504, 672, 840, 1008]
        x_labels = ['0', '1w', '2w', '3w', '4w', '5w', '6w']
    else:  # 6 months
        x_ticks = [0, 720, 1440, 2160, 2880, 3600, 4320]
        x_labels = ['0', '1m', '2m', '3m', '4m', '5m', '6m']

    # Helper function to format axes
    def format_ax(ax, ylabel, title, show_clinical_windows=True):
        ax.set_xlabel('Time' if x_labels else 'Time (hours)')
        ax.set_ylabel(ylabel)
        ax.set_title(title)
        ax.set_xticks(x_ticks)
        if x_labels:
            ax.set_xticklabels(x_labels)
        ax.set_xlim(0, duration_h)
        ax.legend(fontsize=7, loc='best')
        ax.grid(True, alpha=0.3)
        if show_clinical_windows:
            # Condition-specific clinical windows
            if state_name == 'postop':
                # POAF peaks at 24-72h
                ax.axvspan(24, 72, alpha=0.1, color='red', label='_nolegend_')
                ax.axvline(x=24, color='gray', linestyle=':', alpha=0.5)
                ax.axvline(x=48, color='gray', linestyle=':', alpha=0.5)
            elif state_name == 'thyrotoxic':
                # Week markers for 6-week simulation
                for w in [168, 336, 504, 672, 840, 1008]:  # Weekly
                    if w <= duration_h:
                        ax.axvline(x=w, color='gray', linestyle=':', alpha=0.3)
            elif state_name == 'hfref':
                # Month markers for 6-month simulation
                for m in [720, 1440, 2160, 2880, 3600, 4320]:  # Monthly
                    if m <= duration_h:
                        ax.axvline(x=m, color='gray', linestyle=':', alpha=0.3)

    # Plot 1: Plasma Concentration (with dosing markers)
    ax = axes[0, 0]
    for drug_name in drug_names:
        model = models[drug_name]
        ax.plot(model.results['time'], model.results['plasma_conc_nM'],
                label=DRUGS[drug_name].name, color=colors[drug_name], linewidth=2)
    format_ax(ax, 'Plasma Concentration (nM)', 'Pharmacokinetics (Multiple Dosing)', show_clinical_windows=False)
    # Add dosing time markers for BID drugs (every 12h)
    for t in range(0, int(duration_h), 12):
        ax.axvline(x=t, color='green', linestyle='--', alpha=0.15)

    # Plot 2: ROS Levels
    ax = axes[0, 1]
    for drug_name in drug_names:
        model = models[drug_name]
        ax.plot(model.results['time'], model.results['net_ros'],
                label=DRUGS[drug_name].name, color=colors[drug_name], linewidth=2)
    ax.axhline(y=1.0, color='gray', linestyle='--', alpha=0.5, label='Normal')
    format_ax(ax, 'ROS Level (fold vs normal)', 'Oxidative Stress')

    # Plot 3: Inflammation Score
    ax = axes[0, 2]
    for drug_name in drug_names:
        model = models[drug_name]
        ax.plot(model.results['time'], model.results['inflammation_score'],
                label=DRUGS[drug_name].name, color=colors[drug_name], linewidth=2)
    format_ax(ax, 'Inflammation Score', 'Composite Inflammation Index')

    # Plot 4: TNF-a
    ax = axes[1, 0]
    for drug_name in drug_names:
        model = models[drug_name]
        ax.plot(model.results['time'], model.results['tnf_alpha'],
                label=DRUGS[drug_name].name, color=colors[drug_name], linewidth=2)
    format_ax(ax, 'TNF-a (fold vs normal)', 'TNF-alpha Levels')

    # Plot 5: IL-1b
    ax = axes[1, 1]
    for drug_name in drug_names:
        model = models[drug_name]
        ax.plot(model.results['time'], model.results['il1b'],
                label=DRUGS[drug_name].name, color=colors[drug_name], linewidth=2)
    format_ax(ax, 'IL-1b (fold vs normal)', 'IL-1beta (NLRP3 Inflammasome)')

    # Plot 6: Neutrophil Infiltration
    ax = axes[1, 2]
    for drug_name in drug_names:
        model = models[drug_name]
        ax.plot(model.results['time'], model.results['neutrophil_infiltration'],
                label=DRUGS[drug_name].name, color=colors[drug_name], linewidth=2)
    format_ax(ax, 'Neutrophil Infiltration', 'Neutrophil Dynamics (Metoprolol Stunning)')

    # Plot 7: DAD Risk
    ax = axes[2, 0]
    for drug_name in drug_names:
        model = models[drug_name]
        ax.plot(model.results['time'], model.results['total_dad_risk'] * 100,
                label=DRUGS[drug_name].name, color=colors[drug_name], linewidth=2)
    format_ax(ax, 'DAD Risk (%)', 'Triggered Activity Risk')

    # Plot 8: Conduction Velocity
    ax = axes[2, 1]
    for drug_name in drug_names:
        model = models[drug_name]
        ax.plot(model.results['time'], model.results['cv'],
                label=DRUGS[drug_name].name, color=colors[drug_name], linewidth=2)
    ax.axhline(y=0.8, color='gray', linestyle='--', alpha=0.5, label='Normal')
    format_ax(ax, 'Conduction Velocity (m/s)', 'Atrial Conduction')

    # Plot 9: AF Protection Index
    ax = axes[2, 2]
    for drug_name in drug_names:
        model = models[drug_name]
        ax.plot(model.results['time'], model.results['af_protection_index'],
                label=DRUGS[drug_name].name, color=colors[drug_name], linewidth=2.5)
    format_ax(ax, 'AF Protection Index', 'Overall AF Protection (Primary Endpoint)')
    ax.set_title('Overall AF Protection (Primary Endpoint)', fontweight='bold')

    plt.tight_layout()
    os.makedirs('figures', exist_ok=True)
    filename = os.path.join('figures', f'timecourse_{state_name}_{int(duration_h)}h.png')
    plt.savefig(filename, dpi=300, bbox_inches='tight')
    print(f"  Time-course plot saved: {filename}")

    return models


if __name__ == "__main__":
    print("\n" + "="*80)
    print("QSP Model V4.3: Generating Time-Course Plots")
    print("Extended Condition-Specific Durations with Multiple Dosing")
    print("="*80)

    # Print durations
    print("\nSimulation Durations:")
    for state_name in ['thyrotoxic', 'hfref', 'postop']:
        state = STATES[state_name]
        duration_h = state.simulation_duration_h
        if duration_h >= 720 and duration_h > 1008:  # > 6 weeks = use months
            duration_str = f"{int(duration_h/720)} months ({int(duration_h)} hours)"
        elif duration_h >= 168:  # >= 1 week = use weeks
            duration_str = f"{int(duration_h/168)} weeks ({int(duration_h)} hours)"
        else:
            duration_str = f"{int(duration_h)} hours"
        esmolol_note = "" if state_name == 'postop' else " (esmolol excluded)"
        print(f"  {state.name}: {duration_str}{esmolol_note}")

    print("\nGenerating plots...")
    for state_name in ['thyrotoxic', 'hfref', 'postop']:
        state = STATES[state_name]
        duration_h = state.simulation_duration_h
        if duration_h >= 720:
            duration_str = f"{int(duration_h/720)} months"
        elif duration_h >= 168:
            duration_str = f"{int(duration_h/168)} weeks"
        else:
            duration_str = f"{int(duration_h)}h"
        print(f"\nProcessing {state.name} ({duration_str})...")
        plot_timecourse_comparison(state_name)

    print("\n" + "="*80)
    print("All time-course plots generated successfully!")
    print("Output files:")
    print("  - timecourse_thyrotoxic_1008h.png (6 weeks, 4 oral drugs)")
    print("  - timecourse_hfref_4320h.png (6 months, 4 oral drugs)")
    print("  - timecourse_postop_72h.png (72 hours, 5 drugs including esmolol)")
    print("="*80)
