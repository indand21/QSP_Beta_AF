"""
Order-independent (Shapley) mechanistic decomposition of carvedilol's AF-protection benefit.

The sequential decomposition (manuscript Table 3) adds mechanisms in a fixed order (beta -> alpha1 -> antioxidant
-> anti-inflammatory). In a nonlinear, multiplicative model the LAST-added mechanism
absorbs all interaction/synergy terms, so adding anti-inflammatory last yields an UPPER
bound on its share. This script computes the Shapley value of each of carvedilol's four
mechanism groups -- the average marginal contribution across all 4! = 24 activation
orders -- which is the order-independent attribution.

Mechanism groups (carvedilol ON value -> OFF value), PK held at carvedilol throughout:
  B   beta/beta-adrenergic blockade + direct HCN block
  A1  alpha1-blockade
  AO  antioxidant (NOX2 suppression + metabolite scavenging)
  AI  anti-inflammatory (NF-kB, NLRP3, cytokines, IL-10, neutrophil/adhesion/COX2)

All-ON reproduces full carvedilol; all-OFF reproduces the no-drug baseline.
"""
import copy
from itertools import combinations, permutations
from math import factorial
from qsp_model_v4 import DRUGS, STATES, QSPModelV4

ENDPOINT = {'thyrotoxic': 1008.0, 'hfref': 4320.0, 'postop': 72.0}
STATE_LABEL = {'thyrotoxic': 'Thyrotoxic AF (6 wk)',
               'hfref': 'HFrEF + AF (6 mo)',
               'postop': 'Post-Operative AF (72 h)'}
MECHS = ['B', 'A1', 'AO', 'AI']

def make_params(active):
    """Carvedilol parameters with only the mechanism groups in `active` enabled."""
    p = copy.deepcopy(DRUGS['carvedilol'])
    if 'B' not in active:
        p.ki_beta1 = 1e6; p.ki_beta2 = 1e6; p.hcn_max_block = 0.0
    if 'A1' not in active:
        p.ki_alpha1 = 1e6
    if 'AO' not in active:
        p.nox2_suppression = 0.0; p.metabolite_fraction = 0.0; p.metabolite_ao_potency = 1.0
    if 'AI' not in active:
        for attr in ('nfkb_inhibition', 'tnf_reduction', 'il1b_reduction', 'il6_reduction',
                     'il10_induction', 'nlrp3_inhibition', 'neutrophil_stunning',
                     'beta_arrestin2_bias', 'cox2_suppression', 'adhesion_molecule_reduction'):
            setattr(p, attr, 0.0)
    return p

def af_value(active, state, t, cache):
    key = frozenset(active)
    if key not in cache:
        m = QSPModelV4(make_params(active), state)
        m.run_simulation()
        cache[key] = m.get_summary_at_time(t)['af_protection_index']
    return cache[key]

def shapley(state_name):
    state = STATES[state_name]; t = ENDPOINT[state_name]; cache = {}
    n = len(MECHS)
    phi = {m: 0.0 for m in MECHS}
    for m in MECHS:
        others = [x for x in MECHS if x != m]
        for k in range(len(others) + 1):
            w = factorial(k) * factorial(n - k - 1) / factorial(n)
            for S in combinations(others, k):
                marg = af_value(set(S) | {m}, state, t, cache) - af_value(set(S), state, t, cache)
                phi[m] += w * marg
    base = af_value(set(), state, t, cache)
    full = af_value(set(MECHS), state, t, cache)
    total = full - base
    # sequential (Table 3 order) and AI-first order for contrast
    def seq_share(order):
        acc = set(); shares = {}
        prev = af_value(acc, state, t, cache)
        for m in order:
            acc = acc | {m}
            cur = af_value(acc, state, t, cache)
            shares[m] = (cur - prev) / total * 100
            prev = cur
        return shares
    # AI share across ALL 24 orderings (min/max)
    ai_shares = []
    for order in permutations(MECHS):
        acc = set(); prev = af_value(acc, state, t, cache)
        for m in order:
            acc = acc | {m}; cur = af_value(acc, state, t, cache)
            if m == 'AI':
                ai_shares.append((cur - prev) / total * 100)
            prev = cur
    return base, full, total, phi, seq_share(['B', 'A1', 'AO', 'AI']), \
        seq_share(['AI', 'AO', 'A1', 'B']), min(ai_shares), max(ai_shares)

print("ORDER-INDEPENDENT (SHAPLEY) MECHANISTIC DECOMPOSITION OF CARVEDILOL")
print("=" * 84)
NAME = {'B': 'beta-blockade', 'A1': 'alpha1-blockade', 'AO': 'antioxidant', 'AI': 'anti-inflammatory'}
for st in ['thyrotoxic', 'hfref', 'postop']:
    base, full, total, phi, seq_baaai, seq_aifirst, ai_min, ai_max = shapley(st)
    print(f"\n{STATE_LABEL[st]}   baseline={base:.3f}  full={full:.3f}  total benefit={total:.3f}")
    print(f"  {'Mechanism':<20}{'Shapley%':>10}{'Table 3 order%':>16}{'AI-first order%':>17}")
    for m in MECHS:
        print(f"  {NAME[m]:<20}{phi[m]/total*100:>9.1f}%{seq_baaai[m]:>15.1f}%{seq_aifirst[m]:>16.1f}%")
    print(f"  --> anti-inflammatory share ranges {ai_min:.1f}%-{ai_max:.1f}% across the 24 orders; "
          f"Shapley = {phi['AI']/total*100:.1f}%")
