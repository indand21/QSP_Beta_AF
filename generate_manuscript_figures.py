"""
Generate Figures 4-9 for Scientific Manuscript
Publication-quality figures for QSP Beta-AF manuscript
QSP Model V4.3: Extended condition-specific simulation durations with multiple dosing
  - Thyrotoxic AF: 6 weeks (1008 hours) - Time to achieve euthyroidism
  - HFrEF + AF: 6 months (4320 hours) - Clinical trial follow-up duration
  - Post-Operative AF: 72 hours - POAF peaks at 24-72h
Esmolol excluded from extended simulations (not clinically feasible for prolonged IV)
"""

import os
import numpy as np
import matplotlib.pyplot as plt
from qsp_model_v4 import DRUGS, STATES, QSPModelV4, run_all_simulations
import matplotlib.patches as mpatches

# Set publication-quality defaults
plt.rcParams['figure.dpi'] = 300
plt.rcParams['savefig.dpi'] = 300
plt.rcParams['font.size'] = 10
plt.rcParams['font.family'] = 'Arial'
plt.rcParams['axes.linewidth'] = 1.5
plt.rcParams['xtick.major.width'] = 1.5
plt.rcParams['ytick.major.width'] = 1.5

# Color scheme for drugs
DRUG_COLORS = {
    'carvedilol': '#d62728',    # Red
    'bisoprolol': '#1f77b4',    # Blue
    'metoprolol': '#2ca02c',    # Green
    'propranolol': '#ff7f0e',   # Orange
    'esmolol': '#9467bd'        # Purple
}

# 5th-95th percentile of the AF Protection Index across the 2,000 Latin-hypercube
# parameterisations per state (primary +-50% range), from gsa_outputs/samples_*.npz
# via gsa_uncertainty.py. Reported in main-text Table 2.
GSA_INTERVAL = {
    'thyrotoxic': {'carvedilol': (0.895, 0.899), 'bisoprolol': (0.700, 0.788),
                   'metoprolol': (0.785, 0.791), 'propranolol': (0.641, 0.717)},
    'hfref':      {'carvedilol': (0.746, 0.926), 'bisoprolol': (0.148, 0.300),
                   'metoprolol': (0.299, 0.511), 'propranolol': (0.108, 0.160)},
    'postop':     {'carvedilol': (0.332, 0.771), 'bisoprolol': (0.093, 0.093),
                   'metoprolol': (0.094, 0.179), 'propranolol': (0.093, 0.093),
                   'esmolol':    (0.093, 0.093)},
}

# Evaluation time points for condition-specific simulations
EVAL_TIMES_72H = [4.0, 24.0, 48.0, 72.0]           # Post-operative AF (72h)
EVAL_TIMES_1008H = [4.0, 168.0, 504.0, 1008.0]     # Thyrotoxic AF (6 weeks): 4h, 1w, 3w, 6w
EVAL_TIMES_4320H = [4.0, 720.0, 2160.0, 4320.0]    # HFrEF (6 months): 4h, 1m, 3m, 6m

def generate_figure4_af_protection_comparison():
    """
    Figure 4: AF Protection Index with Extended Condition-Specific Durations
    Time-course comparison showing sustained protection with multiple dosing
      - Thyrotoxic AF: 6 weeks (1008 hours) - Esmolol excluded
      - HFrEF + AF: 6 months (4320 hours) - Esmolol excluded
      - Post-Operative AF: 72 hours - All 5 drugs
    """
    print("Generating Figure 4: AF Protection Index (Extended Durations)...")

    # Run simulations
    results = run_all_simulations()

    # Drug lists: esmolol excluded from extended simulations (not clinically feasible)
    drugs_extended = ['carvedilol', 'bisoprolol', 'metoprolol', 'propranolol']
    drugs_postop = ['carvedilol', 'bisoprolol', 'metoprolol', 'propranolol', 'esmolol']

    # Create figure with 2 rows: time course (top), bar comparison at key times (bottom)
    fig = plt.figure(figsize=(16, 10))

    # Top row: Time-course plots for each state with condition-specific durations
    states = ['thyrotoxic', 'hfref', 'postop']
    state_labels = ['Thyrotoxic AF (6 weeks)', 'HFrEF + AF (6 months)', 'Post-Operative AF (72h)']
    state_durations = [1008, 4320, 72]

    for idx, (state_name, state_label, duration) in enumerate(zip(states, state_labels, state_durations)):
        ax = fig.add_subplot(2, 3, idx + 1)

        # Use appropriate drug list based on condition
        drugs = drugs_postop if state_name == 'postop' else drugs_extended

        for drug_name in drugs:
            model = results[state_name][drug_name]['model']
            ax.plot(model.time_points, model.results['af_protection_index'],
                   label=DRUGS[drug_name].name, color=DRUG_COLORS[drug_name],
                   linewidth=2.5, alpha=0.9)

        ax.set_ylabel('AF Protection Index', fontsize=10, fontweight='bold')
        ax.set_title(state_label, fontsize=11, fontweight='bold')

        # Dynamic x-axis ticks and labels based on duration
        if duration <= 72:
            ax.set_xticks([0, 12, 24, 36, 48, 60, 72])
            ax.set_xlabel('Time (hours)', fontsize=10, fontweight='bold')
        elif duration <= 1008:  # 6 weeks
            ax.set_xticks([0, 168, 336, 504, 672, 840, 1008])
            ax.set_xticklabels(['0', '1w', '2w', '3w', '4w', '5w', '6w'])
            ax.set_xlabel('Time', fontsize=10, fontweight='bold')
        else:  # 6 months
            ax.set_xticks([0, 720, 1440, 2160, 2880, 3600, 4320])
            ax.set_xticklabels(['0', '1m', '2m', '3m', '4m', '5m', '6m'])
            ax.set_xlabel('Time', fontsize=10, fontweight='bold')

        # 5th-95th percentile of the AF Protection Index across
        # the 2,000 Latin-hypercube parameterisations for this state, drawn at the
        # condition-specific endpoint. Values from gsa_uncertainty.py.
        for drug_name in drugs:
            lo, hi = GSA_INTERVAL[state_name][drug_name]
            nominal = 0.5 * (lo + hi) if lo == hi else \
                results[state_name][drug_name]['model'].results['af_protection_index'][-1]
            ax.errorbar(duration * 1.035, nominal,
                        yerr=[[max(nominal - lo, 0)], [max(hi - nominal, 0)]],
                        fmt='o', markersize=3.5, color=DRUG_COLORS[drug_name],
                        ecolor=DRUG_COLORS[drug_name], elinewidth=1.6, capsize=3,
                        clip_on=False, zorder=5)
        ax.set_xlim(0, duration * 1.08)

        ax.legend(fontsize=8, loc='best')
        ax.grid(True, alpha=0.3, linestyle='--')

        # Condition-specific clinical windows
        if state_name == 'postop':
            ax.axvspan(24, 72, alpha=0.1, color='red')
            ax.axvline(x=24, color='gray', linestyle=':', alpha=0.5)
            ax.axvline(x=48, color='gray', linestyle=':', alpha=0.5)
        elif state_name == 'thyrotoxic':
            # Week markers for 6-week simulation
            for w in [168, 336, 504, 672, 840, 1008]:
                ax.axvline(x=w, color='gray', linestyle=':', alpha=0.3)
        else:  # hfref
            # Month markers for 6-month simulation
            for m in [720, 1440, 2160, 2880, 3600, 4320]:
                ax.axvline(x=m, color='gray', linestyle=':', alpha=0.3)

    # Bottom row: Bar comparison at key time points for Post-Op AF (primary endpoint)
    ax_bottom = fig.add_subplot(2, 1, 2)

    # Extract data at multiple time points for post-op AF
    time_labels = ['4h', '24h', '48h', '72h']
    x = np.arange(len(time_labels))
    width = 0.15
    offsets = [-2*width, -width, 0, width, 2*width]

    for i, drug_name in enumerate(drugs):
        summaries = results['postop'][drug_name]['summaries']
        values = [summaries[t]['af_protection_index'] for t in EVAL_TIMES_72H]
        lo, hi = GSA_INTERVAL['postop'][drug_name]
        yerr = np.zeros((2, len(values)))
        yerr[0, -1] = max(values[-1] - lo, 0)
        yerr[1, -1] = max(hi - values[-1], 0)
        bars = ax_bottom.bar(x + offsets[i], values, width, label=DRUGS[drug_name].name,
                            color=DRUG_COLORS[drug_name], edgecolor='black', linewidth=1,
                            yerr=yerr, ecolor='black', capsize=2.5, error_kw={'linewidth': 1.1})

    ax_bottom.set_xlabel('Time Point', fontsize=12, fontweight='bold')
    ax_bottom.set_ylabel('AF Protection Index', fontsize=12, fontweight='bold')
    ax_bottom.set_title('Post-Operative AF: AF Protection at Key Time Points (Multiple Dosing)',
                       fontsize=12, fontweight='bold')
    ax_bottom.set_xticks(x)
    ax_bottom.set_xticklabels(time_labels)
    ax_bottom.legend(loc='upper right', fontsize=9)
    ax_bottom.grid(axis='y', alpha=0.3, linestyle='--')

    # Add improvement annotation
    carv_72h = results['postop']['carvedilol']['summaries'][72.0]['af_protection_index']
    biso_72h = results['postop']['bisoprolol']['summaries'][72.0]['af_protection_index']
    improvement = (carv_72h - biso_72h) / biso_72h * 100
    ax_bottom.text(0.02, 0.95,
                  f'Carvedilol vs bisoprolol at 72 h: +{carv_72h - biso_72h:.3f} index units '
                  f'(+{improvement:.0f}%)\nError bars: 5th-95th percentile across 2,000 '
                  f'sampled parameterisations',
                  transform=ax_bottom.transAxes, ha='left', va='top',
                  bbox=dict(boxstyle='round', facecolor='wheat', alpha=0.7),
                  fontsize=9)

    plt.suptitle('AF Protection Index - Extended Durations\n(Thyrotoxic: 6 weeks, HFrEF: 6 months, Post-Op: 72h)',
                fontsize=14, fontweight='bold', y=1.02)
    plt.tight_layout()
    plt.savefig('figures/figure3_af_protection.png', dpi=300, bbox_inches='tight')
    print("[OK] Figure 3 saved: figures/figure3_af_protection.png")
    plt.close()


def generate_figure5_mechanistic_decomposition():
    """
    Figure 5: Mechanistic Decomposition of Carvedilol's Benefit
    Stacked bar charts showing incremental contributions
    """
    print("Generating Figure 5: Mechanistic Decomposition...")

    from qsp_model_v4 import DrugParameters

    states = ['thyrotoxic', 'hfref', 'postop']
    state_labels = ['Thyrotoxic AF (6 wk)', 'HFrEF + AF (6 mo)', 'Post-Operative AF (72 h)']
    # Evaluate decomposition at the SAME condition-specific endpoint as the primary outcomes
    endpoint = {'thyrotoxic': 1008.0, 'hfref': 4320.0, 'postop': 72.0}

    fig, axes = plt.subplots(1, 3, figsize=(15, 5))

    for idx, (state_name, state_label) in enumerate(zip(states, state_labels)):
        ax = axes[idx]
        state = STATES[state_name]
        t_eval = endpoint[state_name]

        # 1. Baseline (no drug)
        no_drug = DrugParameters(
            name='No Drug', dose_mg=0, bioavailability=0, vd_L=1, half_life_h=1, mw=1,
            ki_beta1=1e6, ki_beta2=1e6, ki_alpha1=1e6
        )
        model_baseline = QSPModelV4(no_drug, state)
        model_baseline.run_simulation()
        baseline = model_baseline.get_summary_at_time(t_eval)['af_protection_index']

        # 2. β-blockade only (bisoprolol-like)
        beta_only = DrugParameters(
            name='Beta-Only', dose_mg=5, bioavailability=0.90, vd_L=200, half_life_h=11, mw=325.4,
            ki_beta1=0.13, ki_beta2=9.75, ki_alpha1=1500,
            nfkb_inhibition=0.25, il1b_reduction=0.35, il6_reduction=0.30, tnf_reduction=0.30,
            il10_induction=0.15, nlrp3_inhibition=0.10
        )
        model_beta = QSPModelV4(beta_only, state)
        model_beta.run_simulation()
        beta_val = model_beta.get_summary_at_time(t_eval)['af_protection_index']

        # 3. β + α₁-blockade
        beta_alpha = DrugParameters(
            name='Beta+Alpha', dose_mg=25, bioavailability=0.25, vd_L=115, half_life_h=7, mw=406.5,
            ki_beta1=0.9, ki_beta2=1.8, ki_alpha1=2.5,
            nfkb_inhibition=0.25, il1b_reduction=0.35, il6_reduction=0.30, tnf_reduction=0.30,
            il10_induction=0.15, nlrp3_inhibition=0.10
        )
        model_ba = QSPModelV4(beta_alpha, state)
        model_ba.run_simulation()
        ba_val = model_ba.get_summary_at_time(t_eval)['af_protection_index']

        # 4. β + α₁ + Antioxidant
        beta_alpha_ao = DrugParameters(
            name='Beta+Alpha+AO', dose_mg=25, bioavailability=0.25, vd_L=115, half_life_h=7, mw=406.5,
            ki_beta1=0.9, ki_beta2=1.8, ki_alpha1=2.5,
            nox2_suppression=0.45, metabolite_fraction=0.10, metabolite_ao_potency=50,
            nfkb_inhibition=0.25, il1b_reduction=0.35, il6_reduction=0.30, tnf_reduction=0.30,
            il10_induction=0.15, nlrp3_inhibition=0.10
        )
        model_baa = QSPModelV4(beta_alpha_ao, state)
        model_baa.run_simulation()
        baa_val = model_baa.get_summary_at_time(t_eval)['af_protection_index']

        # 5. Full carvedilol
        model_carv = QSPModelV4(DRUGS['carvedilol'], state)
        model_carv.run_simulation()
        full_carv = model_carv.get_summary_at_time(t_eval)['af_protection_index']

        # Calculate incremental contributions
        beta_contrib = beta_val - baseline
        alpha_contrib = ba_val - beta_val
        ao_contrib = baa_val - ba_val
        inflam_contrib = full_carv - baa_val

        # Create stacked bar
        contributions = [beta_contrib, alpha_contrib, ao_contrib, inflam_contrib]
        labels = ['β-Blockade', 'α₁-Blockade', 'Antioxidant', 'Anti-Inflammatory']
        colors = ['#1f77b4', '#ff7f0e', '#2ca02c', '#d62728']

        bottom = baseline
        for contrib, label, color in zip(contributions, labels, colors):
            ax.bar(0, contrib, bottom=bottom, color=color, edgecolor='black',
                  linewidth=1.5, label=label, width=0.6)
            # Add percentage label
            pct = (contrib / (full_carv - baseline)) * 100
            if pct > 3:  # Only show if >3%
                ax.text(0, bottom + contrib/2, f'{pct:.0f}%',
                       ha='center', va='center', fontsize=9, fontweight='bold')
            bottom += contrib

        # Customize
        ax.set_ylabel('AF Protection Index', fontsize=11, fontweight='bold')
        ax.set_title(state_label, fontsize=12, fontweight='bold')
        ax.set_xlim(-0.5, 0.5)
        ax.set_ylim(0, full_carv * 1.1)
        ax.set_xticks([0])
        ax.set_xticklabels(['Carvedilol'], fontsize=11, fontweight='bold')
        ax.grid(axis='y', alpha=0.3, linestyle='--')

        # Add legend only to first subplot
        if idx == 0:
            ax.legend(loc='upper left', fontsize=9, framealpha=0.9)

        # Add total value
        ax.text(0, full_carv + 0.02, f'Total: {full_carv:.3f}',
               ha='center', va='bottom', fontsize=9, fontweight='bold',
               bbox=dict(boxstyle='round', facecolor='yellow', alpha=0.5))

    plt.suptitle('Mechanistic Decomposition of Carvedilol\'s Benefit (at condition-specific endpoints)\n'
                 'Percentages = each mechanism\'s incremental contribution as % of total drug-attributable benefit (full index − baseline)',
                 fontsize=11, fontweight='bold', y=1.04)
    plt.tight_layout()
    plt.savefig('figures/figure4_mechanistic_decomposition.png', dpi=300, bbox_inches='tight')
    print("[OK] Figure 4 saved: figures/figure4_mechanistic_decomposition.png")
    plt.close()


def generate_figure6_inflammatory_markers():
    """
    Figure 6: Inflammatory Marker Suppression Heat Map
    Shows drug-specific suppression of inflammatory markers in post-op AF
    """
    print("Generating Figure 6: Inflammatory Marker Suppression...")

    # Run simulations
    results = run_all_simulations()
    postop_results = results['postop']

    # Markers to display
    markers = ['tnf_alpha', 'il1b', 'il6', 'neutrophil_infiltration', 'nfkb_activity', 'nlrp3_activity']
    marker_labels = ['TNF-α', 'IL-1β', 'IL-6', 'Neutrophils', 'NF-κB', 'NLRP3']
    drugs = ['carvedilol', 'metoprolol', 'bisoprolol', 'propranolol', 'esmolol']

    # Get baseline (no drug)
    from qsp_model_v4 import DrugParameters
    no_drug = DrugParameters(
        name='No Drug', dose_mg=0, bioavailability=0, vd_L=1, half_life_h=1, mw=1,
        ki_beta1=1e6, ki_beta2=1e6, ki_alpha1=1e6
    )
    baseline_model = QSPModelV4(no_drug, STATES['postop'])
    baseline_model.run_simulation()
    baseline_summary = baseline_model.get_summary_at_time(72.0)  # endpoint, consistent with primary outcomes

    # Calculate suppression matrix
    suppression_matrix = np.zeros((len(drugs), len(markers)))

    for i, drug in enumerate(drugs):
        summary = postop_results[drug]['summaries'][72.0]
        for j, marker in enumerate(markers):
            baseline_val = baseline_summary[marker]
            drug_val = summary[marker]
            suppression = (1 - drug_val / baseline_val) * 100  # % reduction
            suppression_matrix[i, j] = suppression

    # Create heat map
    fig, ax = plt.subplots(figsize=(10, 6))

    im = ax.imshow(suppression_matrix, cmap='RdYlGn', aspect='auto', vmin=-20, vmax=80)

    # Set ticks
    ax.set_xticks(np.arange(len(markers)))
    ax.set_yticks(np.arange(len(drugs)))
    ax.set_xticklabels(marker_labels, fontsize=11, fontweight='bold')
    ax.set_yticklabels([d.capitalize() for d in drugs], fontsize=11, fontweight='bold')

    # Rotate x labels
    plt.setp(ax.get_xticklabels(), rotation=45, ha="right", rotation_mode="anchor")

    # Add text annotations
    for i in range(len(drugs)):
        for j in range(len(markers)):
            text = ax.text(j, i, f'{suppression_matrix[i, j]:.0f}%',
                          ha="center", va="center", color="black", fontsize=9, fontweight='bold')

    # Add colorbar
    cbar = plt.colorbar(im, ax=ax)
    cbar.set_label('Suppression (%)', rotation=270, labelpad=20, fontsize=11, fontweight='bold')

    ax.set_title('Inflammatory Marker Suppression in Post-Operative AF (72-h endpoint)',
                fontsize=12, fontweight='bold', pad=20)

    plt.tight_layout()
    plt.savefig('figures/figure5_inflammatory_markers.png', dpi=300, bbox_inches='tight')
    print("[OK] Figure 5 saved: figures/figure5_inflammatory_markers.png")
    plt.close()


def generate_figure7_neutrophil_stunning():
    """
    Figure 7: Neutrophil Stunning - Metoprolol's Unique Mechanism
    V4.1: Extended to 72 hours showing sustained effect with multiple dosing
    """
    print("Generating Figure 7: Neutrophil Stunning (72h)...")

    # Run simulations for post-op AF
    drugs_to_plot = ['carvedilol', 'metoprolol', 'bisoprolol', 'propranolol', 'esmolol']

    fig, axes = plt.subplots(1, 2, figsize=(14, 6))

    # Left panel: Full 72h time course
    ax = axes[0]
    for drug_name in drugs_to_plot:
        drug = DRUGS[drug_name]
        state = STATES['postop']

        model = QSPModelV4(drug, state)
        model.run_simulation()

        time = model.time_points
        neutrophils = model.results['neutrophil_infiltration']

        ax.plot(time, neutrophils, linewidth=2.5, label=drug.name.capitalize(),
               color=DRUG_COLORS[drug_name], alpha=0.9)

    # Add baseline (no drug)
    from qsp_model_v4 import DrugParameters
    no_drug = DrugParameters(
        name='No Drug', dose_mg=0, bioavailability=0, vd_L=1, half_life_h=1, mw=1,
        ki_beta1=1e6, ki_beta2=1e6, ki_alpha1=1e6
    )
    baseline_model = QSPModelV4(no_drug, STATES['postop'])
    baseline_model.run_simulation()
    ax.plot(baseline_model.time_points, baseline_model.results['neutrophil_infiltration'],
           linewidth=2.5, label='No Drug', color='black', linestyle='--', alpha=0.7)

    ax.set_xlabel('Time (hours)', fontsize=12, fontweight='bold')
    ax.set_ylabel('Neutrophil Infiltration (fold vs normal)', fontsize=12, fontweight='bold')
    ax.set_title('A. 72-Hour Neutrophil Dynamics', fontsize=12, fontweight='bold')
    ax.legend(loc='upper right', fontsize=9, framealpha=0.9)
    ax.grid(True, alpha=0.3, linestyle='--')
    ax.set_xlim(0, 72)
    ax.set_xticks([0, 12, 24, 36, 48, 60, 72])
    # Highlight clinical window
    ax.axvspan(24, 72, alpha=0.1, color='red')
    ax.axvline(x=24, color='gray', linestyle=':', alpha=0.5)
    ax.axvline(x=48, color='gray', linestyle=':', alpha=0.5)

    # Right panel: Bar chart of neutrophil levels at key time points
    ax2 = axes[1]
    time_labels = ['4h', '24h', '48h', '72h']
    x = np.arange(len(time_labels))
    width = 0.15
    offsets = [-2*width, -width, 0, width, 2*width]

    for i, drug_name in enumerate(drugs_to_plot):
        drug = DRUGS[drug_name]
        model = QSPModelV4(drug, STATES['postop'])
        model.run_simulation()

        values = [model.get_summary_at_time(t)['neutrophil_infiltration'] for t in EVAL_TIMES_72H]
        ax2.bar(x + offsets[i], values, width, label=DRUGS[drug_name].name,
               color=DRUG_COLORS[drug_name], edgecolor='black', linewidth=1)

    ax2.set_xlabel('Time Point', fontsize=12, fontweight='bold')
    ax2.set_ylabel('Neutrophil Infiltration', fontsize=12, fontweight='bold')
    ax2.set_title('B. Neutrophil Levels at Key Time Points', fontsize=12, fontweight='bold')
    ax2.set_xticks(x)
    ax2.set_xticklabels(time_labels)
    ax2.legend(loc='upper right', fontsize=9)
    ax2.grid(axis='y', alpha=0.3, linestyle='--')

    # Add annotation
    ax2.text(0.5, 0.95, 'Metoprolol: Sustained neutrophil stunning\nvia beta-arrestin2 biased agonism',
            transform=ax2.transAxes, ha='center', va='top',
            bbox=dict(boxstyle='round', facecolor='lightgreen', alpha=0.7),
            fontsize=10, fontweight='bold')

    plt.suptitle('Neutrophil Stunning - 72-Hour Analysis (Post-Operative AF)',
                fontsize=13, fontweight='bold')
    plt.tight_layout()
    plt.savefig('figures/figure6_neutrophil_stunning.png', dpi=300, bbox_inches='tight')
    print("[OK] Figure 6 saved: figures/figure6_neutrophil_stunning.png")
    plt.close()


def generate_figure8_ros_reduction():
    """
    Figure 8: ROS Reduction Across States
    Bar graph comparing net ROS levels at 4h across three states
    Esmolol excluded from 7-day simulations (thyrotoxic, HFrEF)
    """
    print("Generating Figure 8: ROS Reduction Across States...")

    # Run simulations
    results = run_all_simulations()

    states = ['thyrotoxic', 'hfref', 'postop']
    state_labels = ['Thyrotoxic AF (6 weeks)', 'HFrEF + AF (6 months)', 'Post-Operative AF (72h)']
    endpoint = {'thyrotoxic': 1008.0, 'hfref': 4320.0, 'postop': 72.0}

    # Drug lists: esmolol excluded from extended simulations
    drugs_extended = ['carvedilol', 'bisoprolol', 'metoprolol', 'propranolol']
    drugs_postop = ['carvedilol', 'bisoprolol', 'metoprolol', 'propranolol', 'esmolol']

    # Create figure
    fig, axes = plt.subplots(1, 3, figsize=(15, 5))

    for idx, (state, state_label) in enumerate(zip(states, state_labels)):
        ax = axes[idx]

        # Use appropriate drug list based on condition
        drugs = drugs_postop if state == 'postop' else drugs_extended

        # Get ROS values at the condition-specific endpoint
        ros_values = []
        for drug in drugs:
            ros = results[state][drug]['summaries'][endpoint[state]]['net_ros']
            ros_values.append(ros)

        # Create bar plot
        x_pos = np.arange(len(drugs))
        bars = ax.bar(x_pos, ros_values, color=[DRUG_COLORS[d] for d in drugs],
                     edgecolor='black', linewidth=1.5, alpha=0.8)

        # Customize
        ax.set_xlabel('Beta-Blocker', fontsize=11, fontweight='bold')
        ax.set_ylabel('Net ROS Level (fold vs normal)', fontsize=11, fontweight='bold')
        ax.set_title(state_label, fontsize=12, fontweight='bold')
        ax.set_xticks(x_pos)
        ax.set_xticklabels([d.capitalize() for d in drugs], rotation=45, ha='right')
        ax.set_ylim(0, max(ros_values) * 1.2)
        ax.grid(axis='y', alpha=0.3, linestyle='--')

        # Add value labels on bars
        for bar, val in zip(bars, ros_values):
            height = bar.get_height()
            ax.text(bar.get_x() + bar.get_width()/2., height,
                   f'{val:.2f}', ha='center', va='bottom', fontsize=9)

        # Add ROS reduction for carvedilol
        carv_ros = ros_values[drugs.index('carvedilol')]
        biso_ros = ros_values[drugs.index('bisoprolol')]
        reduction = (1 - carv_ros / biso_ros) * 100
        ax.text(0.5, 0.95, f'Carvedilol ROS reduction: {reduction:.0f}% vs Bisoprolol',
               transform=ax.transAxes, ha='center', va='top',
               bbox=dict(boxstyle='round', facecolor='lightcoral', alpha=0.5),
               fontsize=9, fontweight='bold')

    plt.tight_layout()
    plt.savefig('figures/figure7_ros_reduction.png', dpi=300, bbox_inches='tight')
    print("[OK] Figure 7 saved: figures/figure7_ros_reduction.png")
    plt.close()


def generate_figure9_dad_components():
    """
    Figure 9: DAD Risk Components
    V4.1: Extended to 72 hours showing sustained DAD suppression with multiple dosing
    """
    print("Generating Figure 9: DAD Risk Components (72h)...")

    # Run simulations for carvedilol vs bisoprolol in post-op AF
    drugs_to_compare = ['carvedilol', 'bisoprolol']
    state = STATES['postop']

    fig, axes = plt.subplots(1, 2, figsize=(14, 6))

    for idx, drug_name in enumerate(drugs_to_compare):
        ax = axes[idx]
        drug = DRUGS[drug_name]

        model = QSPModelV4(drug, state)
        model.run_simulation()

        time = model.time_points

        # Extract DAD components
        ryr2_dad = model.results['ryr2_dad']
        ip3r_dad = model.results['ip3r_dad']

        # Calculate HCN ectopy contribution (15% weight)
        if_current = model.results['if_current']
        hcn_ectopy = if_current * 0.3 * 0.15  # 15% weight

        # Calculate inflammation amplification effect
        inflammation = model.results['inflammation_score']
        inflammation_amplifier = 1 + 0.15 * (inflammation - 1)
        inflammation_amplifier = np.maximum(inflammation_amplifier, 1.0)

        # Base DAD components (weighted)
        ryr2_component = 0.50 * ryr2_dad
        ip3r_component = 0.35 * ip3r_dad
        hcn_component = hcn_ectopy

        # Inflammation amplification (multiplicative effect shown as additive for visualization)
        base_dad = ryr2_component + ip3r_component + hcn_component
        inflam_contribution = base_dad * (inflammation_amplifier - 1)

        # Create stacked area plot
        ax.fill_between(time, 0, ryr2_component,
                        label='RyR2 Leak (50%)', color='#d62728', alpha=0.7)
        ax.fill_between(time, ryr2_component, ryr2_component + ip3r_component,
                        label='IP3R Ca2+ Release (35%)', color='#ff7f0e', alpha=0.7)
        ax.fill_between(time, ryr2_component + ip3r_component,
                        ryr2_component + ip3r_component + hcn_component,
                        label='HCN Ectopy (15%)', color='#2ca02c', alpha=0.7)
        ax.fill_between(time, base_dad, base_dad + inflam_contribution,
                        label='Inflammation Amplification', color='#9467bd', alpha=0.7)

        # Plot total DAD risk as line
        total_dad = model.results['total_dad_risk']
        ax.plot(time, total_dad, 'k-', linewidth=2.5, label='Total DAD Risk', alpha=0.9)

        # Customize
        ax.set_xlabel('Time (hours)', fontsize=12, fontweight='bold')
        ax.set_ylabel('DAD Risk Components', fontsize=12, fontweight='bold')
        ax.set_title(f'{drug.name.capitalize()} in Post-Operative AF',
                    fontsize=13, fontweight='bold')
        ax.legend(loc='upper right', fontsize=8, framealpha=0.9)
        ax.grid(True, alpha=0.3, linestyle='--')
        ax.set_xlim(0, 72)
        ax.set_xticks([0, 12, 24, 36, 48, 60, 72])
        ax.set_ylim(0, 1.0)

        # Highlight clinical window
        ax.axvspan(24, 72, alpha=0.08, color='red')
        ax.axvline(x=24, color='gray', linestyle=':', alpha=0.5)
        ax.axvline(x=48, color='gray', linestyle=':', alpha=0.5)

        # Add DAD risk at key time points
        dad_4h = model.get_summary_at_time(4.0)['total_dad_risk']
        dad_48h = model.get_summary_at_time(48.0)['total_dad_risk']
        dad_72h = model.get_summary_at_time(72.0)['total_dad_risk']
        ax.text(0.02, 0.98, f'DAD Risk:\n4h: {dad_4h:.1%}\n48h: {dad_48h:.1%}\n72h: {dad_72h:.1%}',
               transform=ax.transAxes, ha='left', va='top',
               fontsize=9, fontweight='bold',
               bbox=dict(boxstyle='round', facecolor='yellow', alpha=0.7))

    plt.suptitle('DAD Risk Components - 72-Hour Analysis (Post-Operative AF)',
                fontsize=13, fontweight='bold')
    plt.tight_layout()
    plt.savefig('figures/figureS8_dad_components.png', dpi=300, bbox_inches='tight')
    print("[OK] Supplementary Figure S8 saved: figures/figureS8_dad_components.png")
    plt.close()


def main():
    """Generate manuscript Figures 3-7 and Supplementary Figure S8 (condition-specific endpoints)"""
    print("="*80)
    print("GENERATING MANUSCRIPT FIGURES 3-7 AND S8 (condition-specific endpoints)")
    print("Simulation Durations:")
    print("  - Thyrotoxic AF: 6 weeks (1008 hours) - 4 oral drugs")
    print("  - HFrEF + AF: 6 months (4320 hours) - 4 oral drugs")
    print("  - Post-Operative AF: 72 hours - 5 drugs (esmolol included)")
    print("Multiple Dosing: Carvedilol BID, Bisoprolol QD, Metoprolol BID, Propranolol TID")
    print("Note: Esmolol (continuous IV) only included in post-op AF (clinically feasible)")
    print("="*80)
    print()

    # Generate each figure
    generate_figure4_af_protection_comparison()
    generate_figure5_mechanistic_decomposition()
    generate_figure6_inflammatory_markers()
    generate_figure7_neutrophil_stunning()
    generate_figure8_ros_reduction()
    generate_figure9_dad_components()

    print()
    print("="*80)
    print("ALL FIGURES GENERATED SUCCESSFULLY!")
    print("="*80)
    print()
    print("Generated files:")
    print("  - figures/figure3_af_protection.png")
    print("  - figures/figure4_mechanistic_decomposition.png")
    print("  - figures/figure5_inflammatory_markers.png")
    print("  - figures/figure6_neutrophil_stunning.png (Post-Op AF)")
    print("  - figures/figure7_ros_reduction.png")
    print("  - figures/figureS8_dad_components.png (Post-Op AF)")
    print()
    print("All figures are publication-quality (300 DPI) and ready for manuscript submission.")


if __name__ == '__main__':
    main()



