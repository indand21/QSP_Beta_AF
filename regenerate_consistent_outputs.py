"""
Regenerate a single, internally consistent set of manuscript numbers.

All primary outcomes are reported at CONDITION-SPECIFIC ENDPOINTS to match the
manuscript body:
  - Thyrotoxic AF : 1008 h (6 weeks)
  - HFrEF + AF    : 4320 h (6 months)
  - Post-Op AF    :   72 h

The mechanistic decomposition (manuscript Table 3, Figure 4 and Supplementary
Table S4) is produced by decomposition.py, not here. The sequential decomposition this
script printed in the first revision was mislabelled (see decomposition.py) and has been
removed.

Output is a plain-text data sheet (source of truth) -> consistent_outputs.txt
"""

from qsp_model_v4 import DRUGS, run_all_simulations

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

w("")
w("=" * 100)
w("TABLE 3 / FIGURE 4 / SUPPLEMENTARY TABLE S4 (mechanistic decomposition): see decomposition.py")
w("=" * 100)

with open('consistent_outputs.txt', 'w', encoding='utf-8') as f:
    f.write("\n".join(out))
print("\n[saved] consistent_outputs.txt")
