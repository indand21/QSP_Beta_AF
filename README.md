# QSP_Beta_AF

Quantitative Systems Pharmacology (QSP) model of beta-blocker efficacy in atrial
fibrillation (AF) under high-adrenergic, inflammatory conditions. The model
quantifies why beta-blockers are **not** pharmacologically interchangeable in AF —
in particular, carvedilol's multi-pathway (anti-inflammatory / antioxidant)
mechanism versus selective β₁-blockade — across three pathophysiological states
(thyrotoxic AF, HFrEF + AF, post-operative AF).

This repository contains the model code, sensitivity-analysis code, and the
simulation data needed to reproduce the results reported in the associated
manuscript. (The manuscript text, tables, and figures are not included here.)

## Model overview

`qsp_model_v4.py` (V4.3) implements a deterministic, pointwise-algebraic model with
**11 efficacy modules** plus a **safety-endpoint module (Module 12)**:

1. Pharmacokinetics (multiple oral dosing + IV infusion)
2. Receptor binding (β₁, β₂, α₁)
3. cAMP / PKA signaling
4. HCN channel / pacemaker current (Iƒ) → heart rate
5. Oxidative stress (NOX2 / ROS)
6. α₁–IP₃ → Ca²⁺ pathway
7. Inflammation (NF-κB, NLRP3 inflammasome, cytokine network, neutrophils)
8. RyR2 regulation / SR Ca²⁺ leak
9. Integrated delayed-afterdepolarisation (DAD) risk
10. Atrial electrophysiology (APD, ERP, conduction velocity, wavelength)
11. AF Protection Index (primary endpoint)
12. Mechanism-based safety endpoints (bradycardia, hypotension, bronchospasm, CNS, AV block)

A schematic of the module interactions is provided in `architecture.mmd`
(Mermaid source).

## Repository structure

```
qsp_model_v4.py                  Core QSP model (V4.3) + simulation runner
regenerate_consistent_outputs.py Canonical results sheet -> consistent_outputs.txt
generate_manuscript_figures.py   Result figures (AF protection, decomposition, etc.)
generate_timecourse_plots.py     Condition time-course figures
generate_detailed_comparison.py  Detailed drug/state comparison tables
analyze_mechanistic_breakdown.py Mechanistic decomposition analysis
shapley_decomposition.py         Order-independent (Shapley) mechanistic decomposition
gsa_uncertainty.py               Per-drug 5th-95th percentile intervals of the AF Protection Index
index_calibration.py             Illustrative logit calibration of the index onto POAF incidence
make_figure1_architecture.py     Staged workflow diagram of the model architecture
geo_validation/                  External transcriptomic validation (GEO reanalysis)
gsa_inflammation.py              Global sensitivity analysis (Latin-hypercube + PRCC)
oat_sensitivity.py               Local one-at-a-time (±20%) sensitivity (tornado)
make_gsa_figures.py              GSA figures (PRCC tornado, advantage distributions)
architecture.mmd                 Mermaid source for the model-architecture diagram
consistent_outputs.txt           Canonical, internally consistent results (source of truth)
gsa_outputs/                     Sensitivity-analysis results (see below)
figures/                         Output directory for generated figures (created on run)
```

### `gsa_outputs/`
- `GSA_REPORT.md` — methods + results summary of the global sensitivity analysis.
- `gsa_summary_{primary,stress80}.csv` — rank-retention and advantage statistics
  (±50% primary range; ±80% stress range).
- `prcc_{postop,hfref,thyrotoxic}_{primary,stress80}.csv` — partial rank correlation
  coefficients per parameter.
- `gsa_uncertainty_primary.csv` — per-agent median and 5th–95th percentile of the AF
  Protection Index (and advantage over bisoprolol) across the ±50% GSA samples.
- `index_calibration_postop.csv` — illustrative two-anchor logit calibration of the
  post-operative AF index onto POAF incidence, with an anchor-sensitivity grid
  (a worked example of interpretation, not a validated prediction).

The raw Latin-hypercube sample arrays (`samples_*.npz`: `factors`, `af`, `advantage`,
`carv_rank`) are not committed to keep the repository lean; they are regenerated
deterministically (fixed seed) by re-running `gsa_inflammation.py` (see below).

## Requirements

Python 3.11+ and:

```
pip install -r requirements.txt
```

(`numpy`, `scipy`, `matplotlib`, `pandas`)

## Reproducing the results

```bash
# 1. Core model — prints AF Protection Index and safety endpoints for all
#    drug-state combinations at condition-specific endpoints
python qsp_model_v4.py

# 2. Canonical, internally consistent results sheet
python regenerate_consistent_outputs.py        # -> consistent_outputs.txt

# 3. Global sensitivity analysis (Latin-hypercube + PRCC), writes to gsa_outputs/
python gsa_inflammation.py --n 2000 --lo 0.5 --hi 1.5 --tag primary
python gsa_inflammation.py --n 2000 --lo 0.2 --hi 1.8 --tag stress80

# 4. Local one-at-a-time (+/-20%) sensitivity tornado plots -> figures/
python oat_sensitivity.py

# 4b. Order-independent (Shapley) mechanistic decomposition (prints per-state shares;
#     quantifies the order-dependence of the sequential Table-4 decomposition)
python shapley_decomposition.py

# 4c. External transcriptomic validation: reanalyse public human-atrial GEO datasets
#     for the inflammatory gene set (downloads from GEO on first run; needs internet)
python geo_validation/geo_de.py        # chronic AF: GSE41177/GSE79768/GSE115574
python geo_validation/geo_de_poaf.py   # post-operative AF: GSE62871

# 4d. Per-drug uncertainty intervals from the stored GSA samples (needs step 3)
python gsa_uncertainty.py --range primary --csv gsa_outputs/gsa_uncertainty_primary.csv

# 4e. Illustrative calibration of the post-operative AF index onto POAF incidence
python index_calibration.py --csv gsa_outputs/index_calibration_postop.csv

# 5. Figures (written to figures/); the AF Protection Index figure carries the
#    step-4d intervals as error bars
python make_figure1_architecture.py
python make_gsa_figures.py
python generate_manuscript_figures.py
python generate_timecourse_plots.py
```

The model has no temporal coupling (every module is pointwise-algebraic on the
plasma concentration), so endpoint values are reproducible exactly and the GSA
evaluates each parameter set at the endpoint only.

## Key result

Across 12,000 globally sampled inflammation parameterizations, carvedilol remained
the top-ranked agent in 97.9–100 % of cases and its AF-protection advantage over
bisoprolol was positive in 100 % of samples; the *magnitude* of the advantage is
governed chiefly by NF-κB-inhibition efficacy (see `gsa_outputs/GSA_REPORT.md`).

## Notes

- The model is **deterministic**; reported values are point estimates without
  sampling variance.
- Several drug-specific inflammation parameters are extrapolated from limited
  in vitro / clinical data; the global and local sensitivity analyses characterise
  the resulting dependence (see `gsa_outputs/` and `oat_sensitivity.py`).

## License

Released under the [MIT License](LICENSE) — Copyright (c) 2026 indand21.

## Citation

If you use this model, please cite the associated manuscript (citation to be added
upon publication).
