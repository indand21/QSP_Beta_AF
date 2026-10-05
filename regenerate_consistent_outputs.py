"""
Regenerate a single, internally consistent set of manuscript numbers.

All primary outcomes are reported at CONDITION-SPECIFIC ENDPOINTS to match the
manuscript body:
  - Thyrotoxic AF : 1008 h (6 weeks)
  - HFrEF + AF    : 4320 h (6 months)
  - Post-Op AF    :   72 h

The mechanistic decomposition is evaluated at the SAME endpoint per state and
percentages are reported with an explicit denominator:
  - %incremental  = contribution / total drug-attributable benefit (full - baseline);
                    the basis used in manuscript Table 3 and Figure 4
  - %of_index     = contribution / full carvedilol index (shown for reference only)

Output is a plain-text data sheet (source of truth) -> consistent_outputs.txt
"""

import numpy as np
from qsp_model_v4 import DRUGS, STATES, QSPModelV4, DrugParameters, run_all_simulations

ENDPOINT = {'thyrotoxic': 1008.0, 'hfref': 4320.0, 'postop': 72.0}
STATE_LABEL = {'thyrotoxic': 'Thyrotoxic AF (6 wk)',
               'hfref': 'HFrEF + AF (6 mo)',
               'postop': 'Post-Operative AF (72 h)'}
DRUGS_BY_STATE = {
    'thyrotoxic': ['carvedilol', 'bisoprolol', 'metoprolol', 'propranolol'],
    'hfref':      ['carvedilol', 'bisoprolol', 'metoprolol', 'propranolol'],
    'postop':     ['carvedilol', 'bisoprolol', 'metoprolol', 'propranolol', 'esmolol'],
}

out = []
def w(line=""):
    out.append(line)
    print(line)

results = run_all_simulations()

# ---------------------------------------------------------------------------
# Manuscript Table 2: primary + secondary outcomes at condition endpoints
# ---------------------------------------------------------------------------
w("=" * 100)
w("TABLE 2 - AF PROTECTION & KEY OUTCOMES AT CONDITION-SPECIFIC ENDPOINTS")
w("=" * 100)

for state in ['thyrotoxic', 'hfref', 'postop']:
    t = ENDPOINT[state]
    w("")
    w(f"{STATE_LABEL[state]}  (endpoint t={int(t)} h)")
    w("-" * 100)
    w(f"{'Drug':<13}{'AF Prot':>9}{'DAD %':>8}{'ROS':>7}{'Inflam':>8}"
      f"{'HR':>6}{'CV':>8}{'WL(mm)':>8}{'vs Biso':>10}")
    biso = results[state]['bisoprolol']['summaries'][t]['af_protection_index']
    for d in DRUGS_BY_STATE[state]:
        s = results[state][d]['summaries'][t]
        af = s['af_protection_index']
        imp = (af - biso) / biso * 100
        w(f"{DRUGS[d].name:<13}{af:>9.3f}{s['total_dad_risk']*100:>7.1f}%"
          f"{s['net_ros']:>7.2f}{s['inflammation_score']:>8.2f}"
          f"{s['heart_rate']:>6.0f}{s['cv']:>8.3f}{s['wavelength']:>8.1f}"
          f"{imp:>+9.1f}%")

# ---------------------------------------------------------------------------
# Inflammation marker table (post-op) at endpoint
# ---------------------------------------------------------------------------
w("")
w("=" * 100)
w("REGENERATED INFLAMMATION MARKERS - POST-OP AF (endpoint t=72 h)")
w("=" * 100)
w(f"{'Drug':<13}{'Inflam':>8}{'TNF-a':>8}{'IL-1b':>8}{'IL-6':>8}"
  f"{'Neutr':>8}{'NeutStun%':>10}{'NF-kB':>8}{'NLRP3':>8}")
for d in DRUGS_BY_STATE['postop']:
    s = results['postop'][d]['summaries'][72.0]
    w(f"{DRUGS[d].name:<13}{s['inflammation_score']:>8.2f}{s['tnf_alpha']:>8.2f}"
      f"{s['il1b']:>8.2f}{s['il6']:>8.2f}{s['neutrophil_infiltration']:>8.2f}"
      f"{s['neutrophil_stunning']*100:>9.1f}%{s['nfkb_activity']:>8.2f}"
      f"{s['nlrp3_activity']:>8.2f}")

# ---------------------------------------------------------------------------
# Manuscript Table 3: mechanistic decomposition at condition endpoints
# ---------------------------------------------------------------------------
def decomposition(state_name, t):
    state = STATES[state_name]

    def af_at(drug):
        m = QSPModelV4(drug, state)
        m.run_simulation()
        return m.get_summary_at_time(t)['af_protection_index']

    no_drug = DrugParameters(name='No Drug', dose_mg=0, bioavailability=0, vd_L=1,
                             half_life_h=1, mw=1, ki_beta1=1e6, ki_beta2=1e6, ki_alpha1=1e6)
    beta_only = DrugParameters(name='Beta-Only', dose_mg=5, bioavailability=0.90, vd_L=200,
                               half_life_h=11, mw=325.4, ki_beta1=0.13, ki_beta2=9.75, ki_alpha1=1500,
                               nfkb_inhibition=0.25, il1b_reduction=0.35, il6_reduction=0.30,
                               tnf_reduction=0.30, il10_induction=0.15, nlrp3_inhibition=0.10)
    beta_alpha = DrugParameters(name='Beta+Alpha', dose_mg=25, bioavailability=0.25, vd_L=115,
                                half_life_h=7, mw=406.5, ki_beta1=0.9, ki_beta2=1.8, ki_alpha1=2.5,
                                nfkb_inhibition=0.25, il1b_reduction=0.35, il6_reduction=0.30,
                                tnf_reduction=0.30, il10_induction=0.15, nlrp3_inhibition=0.10)
    beta_alpha_ao = DrugParameters(name='Beta+Alpha+AO', dose_mg=25, bioavailability=0.25, vd_L=115,
                                   half_life_h=7, mw=406.5, ki_beta1=0.9, ki_beta2=1.8, ki_alpha1=2.5,
                                   nox2_suppression=0.45, metabolite_fraction=0.10, metabolite_ao_potency=50,
                                   nfkb_inhibition=0.25, il1b_reduction=0.35, il6_reduction=0.30,
                                   tnf_reduction=0.30, il10_induction=0.15, nlrp3_inhibition=0.10)

    base = af_at(no_drug)
    b = af_at(beta_only)
    ba = af_at(beta_alpha)
    baa = af_at(beta_alpha_ao)
    full = af_at(DRUGS['carvedilol'])

    contribs = {'b-Blockade': b - base, 'a1-Blockade': ba - b,
                'Antioxidant': baa - ba, 'Anti-Inflammatory': full - baa}
    total_incr = full - base
    return base, full, contribs, total_incr

w("")
w("=" * 100)
w("TABLE 3 - MECHANISTIC DECOMPOSITION (carvedilol, at condition endpoints)")
w("%incremental = share of drug-attributable benefit (Table 3, Figure 4); %of_index for reference")
w("=" * 100)
for state in ['thyrotoxic', 'hfref', 'postop']:
    t = ENDPOINT[state]
    base, full, contribs, total_incr = decomposition(state, t)
    w("")
    w(f"{STATE_LABEL[state]}  (endpoint t={int(t)} h)")
    w(f"  Baseline (no drug) index = {base:.3f}   Full carvedilol index = {full:.3f}"
      f"   Total incremental benefit = {total_incr:.3f}")
    w(f"  {'Mechanism':<20}{'Increment':>11}{'%incremental':>14}{'%of_index':>12}")
    for name, c in contribs.items():
        w(f"  {name:<20}{c:>+11.3f}{c/total_incr*100:>13.1f}%{c/full*100:>11.1f}%")
    w(f"  carvedilol vs baseline = {(full-base)/base*100:+.1f}%")

with open('consistent_outputs.txt', 'w', encoding='utf-8') as f:
    f.write("\n".join(out))
print("\n[saved] consistent_outputs.txt")
