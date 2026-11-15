# Global Sensitivity Analysis of Inflammation-Module Parameters

**Purpose.** Address the concern that carvedilol's predicted AF-protection superiority is
*encoded in* the assumed drug-specific anti-inflammatory parameters rather than *emergent*
from the model, by quantifying (i) how sensitive the qualitative conclusion is to wide
uncertainty in those parameters and (ii) which parameters drive the result and therefore
most need experimental validation.

**Model.** `qsp_model_v4.py` (V4.3), unchanged. The GSA evaluates the AF Protection
Index at each condition-specific endpoint (post-op 72 h, HFrEF 6 mo, thyrotoxic 6 wk).
Because every module is pointwise-algebraic on the plasma concentration (no ODE
integration / temporal coupling), endpoint values from a 2-point time grid are **bit-identical**
to the full-duration simulation (verified, max |Δ| = 0.0), enabling a 12,000-run GSA.

**Design.** Latin-hypercube sampling (`scipy.stats.qmc`, seed 20260613) of every
nominally-nonzero drug anti-inflammatory parameter (NF-κB, NLRP3, TNF-α, IL-1β, IL-6,
IL-10, neutrophil-stunning, adhesion, β-arrestin2) plus the antioxidant NOX2 suppression,
for **all** agents simultaneously (38 dims for the 4-oral-drug states; 43 with esmolol in
post-op). Each parameter was perturbed by a multiplicative factor and clipped to [0, 0.95]:
**primary ±50% (factor 0.5–1.5)**; **stress test ±80% (0.2–1.8)**. N = 2000 per state per range.
Partial rank correlation coefficients (PRCC) were computed against (a) carvedilol's advantage
vs bisoprolol and (b) carvedilol's absolute index.

---

## Results

### 1. Robustness (rank retention + advantage distribution)

| State | Range | Carvedilol rank-1 | Advantage vs bisoprolol — median [5th–95th pct] | Min advantage | Frac > 0 |
|---|---|---|---|---|---|
| Post-op (72 h) | ±50% | **100.0%** | +526% [+259, +734] | +96% | 100% |
| Post-op (72 h) | ±80% | 97.9% | +505% [+124, +797] | +18% | 100% |
| HFrEF (6 mo) | ±50% | **100.0%** | +293% [+180, +499] | +93% | 100% |
| HFrEF (6 mo) | ±80% | 99.7% | +274% [+121, +585] | +7% | 100% |
| Thyrotoxic (6 wk) | ±50% | **100.0%** | +20% [+14, +28] | +13% | 100% |
| Thyrotoxic (6 wk) | ±80% | 100.0% | +19% [+13, +34] | +5% | 100% |

**Carvedilol remained the top-ranked agent in 97.9–100% of all 12,000 perturbed
parameterizations, and its advantage over bisoprolol was positive in 100% of samples** —
i.e., across the entire sampled uncertainty space the *direction* of the conclusion never
reversed. The few non-rank-1 cases (≤2.1%, only at ±80%) are extreme tails where
carvedilol's parameters are simultaneously near their floor and metoprolol's neutrophil-
stunning near its ceiling.

These frequencies and percentiles describe the sampling distributions stated under
*Design* (multiplicative perturbation of nominally non-zero efficacy parameters, with the
model structure and total-concentration exposure held fixed). They are not probabilities
of clinical superiority.

### 2. Attribution (PRCC)

- **Post-operative AF:** carvedilol's *own* parameters dominate the advantage —
  NF-κB inhibition (PRCC +0.96), TNF-α reduction (+0.80), NOX2 suppression (+0.80),
  NLRP3 inhibition (+0.74). The result is therefore genuinely tied to carvedilol's
  anti-inflammatory pharmacology, but is robust to its magnitude.
- **HFrEF & thyrotoxic AF:** the *size* of the gap is governed mainly by the **comparator's**
  assumed potency — bisoprolol NF-κB inhibition (PRCC −0.94 HFrEF, −0.96 thyrotoxic),
  bisoprolol IL-1β/IL-6/TNF reduction (−0.7 to −0.9) — with carvedilol NF-κB still a positive
  driver (+0.63 HFrEF). The more anti-inflammatory bisoprolol is assumed to be, the smaller
  (but never negative) the advantage.

**Interpretation.** Within these sampling distributions the drug **ranking** is stable; the
**magnitude** is genuinely parameter-dependent, dominated by NF-κB-inhibition assumptions for
carvedilol (post-op) and for the comparator (HFrEF/thyrotoxic). This pinpoints NF-κB
inhibition efficacy as the single parameter most deserving of experimental validation.

**Scope.** This analysis leaves zero-valued parameters at zero and holds model structure and
exposure fixed, so it cannot show which assumptions the ranking needs. The broadened analysis
(`gsa_broad.py`, Supplementary Table S15) also samples zero-valued efficacies, endpoint
weights, couplings and the exposure basis: with binding driven by unbound concentration,
carvedilol ranks first in 84.2% (thyrotoxic), 46.3% (HFrEF) and 31.8% (post-op) of samples.
The structural scenarios (`scenarios.py`, Table S13) and the exposure analysis
(`exposure.py`, Table S14) show that the ranking depends on carvedilol's antioxidant and
anti-inflammatory effects being near-maximal at therapeutic exposure.

Figures: `figureS4_gsa_prcc.png` (PRCC tornado),
`figureS5_gsa_advantage.png` (advantage distributions). Data: `gsa_outputs/`.
Per-agent 5th–95th percentile intervals of the AF Protection Index from the same
primary-range samples (manuscript Table 2 and the error bars in Figure 3):
`gsa_uncertainty.py` → `gsa_outputs/gsa_uncertainty_primary.csv`.

*Reproduce:* `python gsa_inflammation.py --n 2000 --lo 0.5 --hi 1.5 --tag primary`
then `--lo 0.2 --hi 1.8 --tag stress80`, then `python make_gsa_figures.py`.
