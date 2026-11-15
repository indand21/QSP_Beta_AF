# QSP_Beta_AF

Quantitative Systems Pharmacology (QSP) model of beta-blocker efficacy in atrial
fibrillation (AF) under high-adrenergic, inflammatory conditions. The model compares
carvedilol, bisoprolol, metoprolol, propranolol and esmolol across three
pathophysiological states (thyrotoxic AF, HFrEF + AF, post-operative AF) and asks how
much of carvedilol's modelled advantage rests on its assigned antioxidant and
anti-inflammatory effects rather than on β-blockade.

This repository contains the model code, every analysis reported in the associated
manuscript and its Supporting Information, and the simulation outputs needed to check
them. (The manuscript text is not included.)

**Version.** The current `main` branch is the version used for the second revision of the
manuscript (release tag `v4.3-bjp-r2`). It replaces the first-revision code: the
mislabelled sequential decomposition, the illustrative index calibration and the
array-level transcriptomic analysis have been removed (they remain in the git history,
commit `a4a4f52`). The model itself, `qsp_model_v4.py` (version 4.3), is numerically
unchanged; only its comments were corrected.

## Model overview

`qsp_model_v4.py` implements a deterministic, pointwise-algebraic model: there are no
integrated state variables, and every quantity is an algebraic function of plasma
concentration at time *t*, evaluated once per time point in a single forward pass through
**11 efficacy modules** and a **safety module (Module 12)**:

1. Pharmacokinetics (multiple oral dosing; intravenous infusion for esmolol)
2. Receptor binding (β₁, β₂, α₁)
3. cAMP / PKA signalling
4. HCN channel / pacemaker current (I_f) → heart rate
5. Oxidative stress (NOX2 / ROS)
6. α₁–IP₃ → Ca²⁺ pathway
7. Inflammation (NF-κB, NLRP3 inflammasome, cytokine network, neutrophils)
8. RyR2 regulation / SR Ca²⁺ leak
9. Integrated delayed-afterdepolarisation (DAD) risk
10. Atrial electrophysiology (APD, ERP, conduction velocity, wavelength)
11. AF Protection Index (primary endpoint)
12. Mechanism-based safety endpoints (bradycardia, hypotension, bronchospasm, CNS, AV block)

ROS raise NF-κB and NLRP3 activity, but inflammation does not feed back on ROS: the
coupling is **one-way** (the reverse arm is represented only by fixed, state-specific
oxidative-stress multipliers). `make_figure1_architecture.py` draws the module
interactions (manuscript Figure 1); `architecture.mmd` is an equivalent Mermaid source.

**Authoritative specification.** Supplementary Methods S1 of the manuscript gives every
equation, unit and bound (Eq. S1–S61). `qsp_spec.py` re-implements that specification
from the text, without importing the model, and `verify_spec.py` compares the two for all
13 drug–state combinations, all 57 reported variables and every time point (4,974,789
values; largest absolute difference 2.3 × 10⁻¹³; see `outputs/spec_verification.txt`).
`qsp_spec.py` also carries the switches (`Options`) used by the robustness and exposure
analyses; with nominal options it reproduces the model exactly.

## Repository structure

```
qsp_model_v4.py                  Core QSP model (V4.3) + simulation runner
qsp_spec.py                      Reference implementation of the specification (Supplementary Methods S1)
verify_spec.py                   Specification vs model vs reported numbers -> outputs/spec_verification.txt
regenerate_consistent_outputs.py Canonical results sheet -> consistent_outputs.txt (Table 2, Table S7)
decomposition.py                 Shapley attribution: carvedilol vs bisoprolol (Table 3) and vs no drug (Table S4)
scenarios.py                     58 structural robustness scenarios (Table S13)
exposure.py                      Exposure, unbound concentration, matched engagement, Emax thresholds (Table S14)
gsa_inflammation.py              Global sensitivity analysis (Latin hypercube + PRCC; Figures S4-S5)
gsa_broad.py                     Broadened global sensitivity analysis (Table S15)
gsa_uncertainty.py               Per-agent 5th-95th percentile intervals (Table 2, Figure 3)
oat_sensitivity.py               Local one-at-a-time (+/-20%) sensitivity (Figures S1-S3)
build_supp_tables.py             Writes Tables S4 and S13-S15 as Markdown -> outputs/supp_tables.md
make_figure1_architecture.py     Figure 1 (model architecture)
generate_timecourse_plots.py     Figure 2, Figures S6-S7 (time courses)
generate_manuscript_figures.py   Figures 3, 5, 6, 7 and Figure S8
make_robustness_figures.py       Figure 4 and Figures S9-S10
make_gsa_figures.py              Figures S4-S5
make_graphical_abstract.py       Graphical abstract
generate_detailed_comparison.py  Acute (t = 4 h) comparison tables (exploratory, not a manuscript endpoint)
architecture.mmd                 Mermaid source for the architecture diagram
consistent_outputs.txt           Canonical, internally consistent results (source of truth)
outputs/                         Results of the specification check and the robustness, exposure and decomposition analyses
gsa_outputs/                     Results of the first global sensitivity analysis (see GSA_REPORT.md)
geo_validation/                  Patient-level reanalysis of human atrial transcriptomes (Python + R)
figures/                         Generated figures (created on run; not version-controlled)
```

## Manuscript display items

Primary outcomes are reported at condition-specific endpoints (thyrotoxic AF 6 weeks,
HFrEF + AF 6 months, post-operative AF 72 h). Figures are written to `figures/` as 300 dpi
PNG; the submitted files are the same artwork saved as TIFF.

| Manuscript item | Produced by |
|---|---|
| Figure 1 (model architecture) | `make_figure1_architecture.py` |
| Figure 2 (post-operative AF time course) | `generate_timecourse_plots.py` → `timecourse_postop_72h.png` |
| Figure 3 (AF Protection Index with GSA intervals) | `generate_manuscript_figures.py`; intervals from `gsa_uncertainty.py` |
| Figure 4 (attribution of carvedilol's advantage over bisoprolol) | `decomposition.py` → `make_robustness_figures.py` |
| Figures 5–7 (inflammatory markers, neutrophil stunning, ROS) | `generate_manuscript_figures.py` |
| Graphical abstract | `make_graphical_abstract.py` |
| Table 1 (drug parameters) | `DRUGS` in `qsp_model_v4.py` |
| Table 2 (AF Protection Index and key outcomes) | `regenerate_consistent_outputs.py`; intervals from `gsa_uncertainty.py` |
| Table 3 (attribution of carvedilol's advantage over bisoprolol) | `decomposition.py` → `outputs/decomposition_advantage.csv` |
| Supplementary Methods S1 (specification) | `qsp_spec.py`, checked by `verify_spec.py` |
| Supplementary Methods S2 (robustness, exposure, couplings) | `scenarios.py`, `exposure.py`, `gsa_broad.py` |
| Supplementary Methods S3, Tables S5A–S5B (transcriptomics) | `geo_validation/` (scripts 00–04; see `geo_validation/REPORT.md`) |
| Supplementary Figures S1–S3 (one-at-a-time sensitivity) | `oat_sensitivity.py` |
| Supplementary Figures S4–S5 (GSA attribution and advantage) | `gsa_inflammation.py` → `make_gsa_figures.py` |
| Supplementary Figures S6–S7 (thyrotoxic, HFrEF time courses) | `generate_timecourse_plots.py` |
| Supplementary Figure S8 (DAD-risk components) | `generate_manuscript_figures.py` |
| Supplementary Figures S9–S10 (robustness, exposure) | `make_robustness_figures.py` |
| Supplementary Table S4 (benefit versus no drug) | `decomposition.py` → `outputs/decomposition_absolute.csv` |
| Supplementary Table S6 (post-operative AF index at 4/24/48/72 h) | `qsp_model_v4.py` (condition-specific time-point printout) |
| Supplementary Table S7 (post-operative cytokine profile) | `regenerate_consistent_outputs.py` |
| Supplementary Table S13 (structural scenarios) | `scenarios.py` → `outputs/scenarios.csv` |
| Supplementary Table S14 (exposure and target engagement) | `exposure.py` → `outputs/exposure_table.csv`, `matched_engagement.csv`, `emax_threshold.csv` |
| Supplementary Table S15 (broadened GSA) | `gsa_broad.py` → `outputs/gsa_broad_summary.csv`, `gsa_broad_prcc.csv` |

## Requirements

Python 3.11+ (tested with 3.12):

```
pip install -r requirements.txt
```

(`numpy`, `scipy`, `matplotlib`, `pandas`). The transcriptomic reanalysis also needs R
(tested with 4.x) with the Bioconductor package `limma` and the CRAN package `metafor`.

## Reproducing the results

```bash
# 1. Core model: AF Protection Index and safety endpoints for every drug-state
#    combination at the condition-specific endpoints
python qsp_model_v4.py

# 2. Specification check (about one minute; exits non-zero on any mismatch)
python verify_spec.py                          # -> outputs/spec_verification.txt

# 3. Canonical results sheet
python regenerate_consistent_outputs.py        # -> consistent_outputs.txt

# 4. Mechanistic attribution, robustness and exposure analyses (fixed seeds)
python decomposition.py                        # Table 3, Table S4
python scenarios.py                            # Table S13
python exposure.py                             # Table S14
python gsa_broad.py                            # Table S15 (writes outputs/gsa_broad_*.npz)
python build_supp_tables.py                    # -> outputs/supp_tables.md

# 5. First global sensitivity analysis and per-agent intervals -> gsa_outputs/
python gsa_inflammation.py --n 2000 --lo 0.5 --hi 1.5 --tag primary
python gsa_inflammation.py --n 2000 --lo 0.2 --hi 1.8 --tag stress80
python gsa_uncertainty.py --range primary --csv gsa_outputs/gsa_uncertainty_primary.csv

# 6. Local one-at-a-time sensitivity (Figures S1-S3)
python oat_sensitivity.py

# 7. Figures (written to figures/)
python make_figure1_architecture.py
python generate_timecourse_plots.py
python generate_manuscript_figures.py
python make_robustness_figures.py              # needs step 4
python make_gsa_figures.py                     # needs step 5
python make_graphical_abstract.py

# 8. Patient-level transcriptomic reanalysis (downloads about 140 MB from GEO)
cd geo_validation
python 00_download.py
python 01_audit.py
Rscript 02_de_limma.R
Rscript 03_meta.R
python 04_build_report.py                      # -> REPORT.md
```

On Windows, if console output is redirected to a file, set `PYTHONIOENCODING=utf-8`
first; several scripts print Greek letters (β, κ) that the default cp1252 code page
cannot encode.

Raw sample arrays (`gsa_outputs/samples_*.npz`, `outputs/gsa_broad_*.npz`), the downloaded
GEO files (`geo_validation/raw/`) and generated figures are not committed; all are
regenerated deterministically by the steps above.

## What the analyses show

- **Ranking.** At nominal parameters carvedilol has the highest AF Protection Index in
  all three states. The ranking holds in 54 of 58 one-at-a-time structural alternatives
  (170 of 174 scenario-state combinations; Table S13). Three of the four exceptions remove or reduce carvedilol-specific efficacy;
  the fourth computes receptor engagement from unbound concentration (post-operative AF).
- **Attribution.** Carvedilol's advantage over bisoprolol is attributed to its
  antioxidant effects in thyrotoxic AF and mainly to its anti-inflammatory effects in
  HFrEF and post-operative AF (Table 3). β-blockade itself contributes nothing to the
  gap, because both agents saturate β-adrenoceptors at the modelled concentrations.
- **Exposure is the principal limitation.** The ranking depends on carvedilol's
  antioxidant and anti-inflammatory effects being near-maximal at therapeutic exposure
  (modelled trough about 65 nM total), whereas they have been shown in vitro at
  micromolar concentrations. With binding driven by unbound concentration (carvedilol
  is more than 98% protein-bound), metoprolol ranks first in post-operative AF. If the
  in vivo potency of carvedilol's pleiotropic effects equals the in vitro potency, its
  modelled advantage disappears (Emax exposure–response, Table S14).
- **Sensitivity analyses.** Ranking frequencies and percentile intervals describe the
  stated sampling distributions; they are not probabilities of clinical superiority.
- **Transcriptomics.** At patient level (59 individuals, not 123 independent samples),
  no inflammatory target gene differs between AF and sinus rhythm after
  false-discovery-rate control (`geo_validation/REPORT.md`). The data offer at most
  partial, directional disease-pathway corroboration.

The model is **deterministic**; reported values are point estimates without sampling
variance. Several drug-specific parameters are extrapolated from limited in vitro or
clinical data, and the analyses above characterise how the conclusions depend on them.

## License

Released under the [MIT License](LICENSE). Copyright (c) 2026 indand21.

## Citation

If you use this model, please cite the associated manuscript (citation to be added
upon publication).
