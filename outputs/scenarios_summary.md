# Structural robustness scenarios (revision 2)

Carvedilol minus bisoprolol (absolute AF Protection Index units) and carvedilol's rank, per state, at the condition-specific endpoint. Rank 1 = top-ranked of the agents simulated in that state (four in thyrotoxic AF and HFrEF, five in POAF).

| ID | Scenario | Thyrotoxic gap (rank) | HFrEF gap (rank) | POAF gap (rank) | Top agent where carvedilol is not first |
|---|---|---|---|---|---|
| N0 | Nominal model (as reported) | +0.149 (1) | +0.692 (1) | +0.482 (1) | - |
| A1 | Anti-inflammatory efficacy equalised at the five-agent mean | +0.135 (1) | +0.281 (1) | +0.031 (1) | - |
| A2 | Anti-inflammatory efficacy equalised at carvedilol's values | +0.109 (1) | +0.334 (1) | +0.318 (1) | - |
| A3 | Anti-inflammatory efficacy equalised at bisoprolol's values | +0.146 (1) | +0.275 (1) | +0.027 (1) | - |
| A4 | Antioxidant efficacy equalised at carvedilol's values | +0.033 (1) | +0.557 (1) | +0.482 (1) | - |
| A5 | All pleiotropic efficacy (anti-inflammatory + antioxidant) equalised at carvedilol's values | +0.010 (1) | +0.159 (1) | +0.141 (1) | - |
| A6 | All pleiotropic efficacy removed from every agent | +0.044 (1) | +0.023 (1) | +0.000 (3) | postop: propranolol (-0.000 vs it) |
| B1 | NOX2 suppression removed (0.45 -> 0) | +0.101 (1) | +0.562 (1) | +0.338 (1) | - |
| B2 | Metabolite scavenging removed (0.205 -> 0) | +0.147 (1) | +0.653 (1) | +0.432 (1) | - |
| B3 | Alpha1-adrenoceptor blockade removed (Ki -> infinity) | +0.139 (1) | +0.525 (1) | +0.331 (1) | - |
| B4 | NLRP3 inhibition reduced to bisoprolol's (0.55 -> 0.10) | +0.149 (1) | +0.644 (1) | +0.395 (1) | - |
| B5 | NF-kB inhibition reduced to bisoprolol's (0.50 -> 0.25) | +0.149 (1) | +0.568 (1) | +0.289 (1) | - |
| B6 | IL-10 induction reduced to bisoprolol's (0.40 -> 0.15) | +0.149 (1) | +0.651 (1) | +0.410 (1) | - |
| B7 | TNF-a/IL-1b/IL-6 reductions set to bisoprolol's | +0.149 (1) | +0.623 (1) | +0.369 (1) | - |
| B8 | Neutrophil, adhesion, beta-arrestin2, COX-2 terms set to bisoprolol's | +0.149 (1) | +0.674 (1) | +0.448 (1) | - |
| B9 | Direct HCN block removed | +0.149 (1) | +0.692 (1) | +0.482 (1) | - |
| B10 | Both antioxidant effects removed (B1 + B2) | +0.049 (1) | +0.490 (1) | +0.267 (1) | - |
| B11 | Antioxidant and alpha1 effects removed (anti-inflammatory profile only) | +0.040 (2) | +0.351 (1) | +0.156 (1) | thyrotoxic: metoprolol (-0.001 vs it) |
| B12 | All anti-inflammatory terms set to bisoprolol's (= A3) | +0.146 (1) | +0.275 (1) | +0.027 (2) | postop: metoprolol (-0.009 vs it) |
| C1 | Comparator NOX2 suppression 0 -> 0.10 | +0.122 (1) | +0.671 (1) | +0.482 (1) | - |
| C2 | Comparator NOX2 suppression 0 -> 0.20 | +0.093 (1) | +0.649 (1) | +0.482 (1) | - |
| C3 | Comparator metabolite scavenging 0 -> 0.10 (f x potency = 1.6) | +0.122 (1) | +0.671 (1) | +0.482 (1) | - |
| C4 | Every zero-valued anti-inflammatory term -> 0.10 (all comparators) | +0.149 (1) | +0.692 (1) | +0.482 (1) | - |
| C5 | C2 + C3 + C4 combined | +0.070 (1) | +0.630 (1) | +0.482 (1) | - |
| D1 | DAD weight 0.5 -> 0.25 | +0.135 (1) | +0.669 (1) | +0.491 (1) | - |
| D2 | DAD weight 0.5 -> 1.0 | +0.178 (1) | +0.737 (1) | +0.465 (1) | - |
| D3 | Inflammation-penalty weight 0.1 -> 0 (no direct penalty) | +0.136 (1) | +0.614 (1) | +0.476 (1) | - |
| D4 | Inflammation-penalty weight 0.1 -> 0.2 | +0.162 (1) | +0.757 (1) | +0.395 (1) | - |
| D5 | Additive form: mean of the three factors | +0.056 (1) | +0.359 (1) | +0.375 (1) | - |
| D6 | Geometric mean of the three factors | +0.057 (1) | +0.367 (1) | +0.379 (1) | - |
| D7 | Wavelength ratio only (re-entry component) | +0.106 (1) | +0.520 (1) | +0.418 (1) | - |
| D8 | Triggered-activity component only (1 - 0.5 DAD) | +0.044 (1) | +0.290 (1) | +0.339 (1) | - |
| D9 | Minimum of the three factors | +0.057 (1) | +0.429 (1) | +0.418 (1) | - |
| E1 | Conduction-velocity floor (0.30 m/s) removed | +0.149 (1) | +0.692 (1) | +0.575 (1) | - |
| E2 | Inflammation-penalty floor (0.5) removed | +0.149 (1) | +0.692 (1) | +0.524 (1) | - |
| E3 | Cytokine/NF-kB/NLRP3/neutrophil clip ranges removed | +0.149 (1) | +0.692 (1) | +0.482 (1) | - |
| E4 | Inflammation-score clip [0.5, 10] removed | +0.149 (1) | +0.692 (1) | +0.482 (1) | - |
| E5 | Caps on basal NF-kB and NLRP3 activation (3.0) removed | +0.149 (1) | +0.692 (1) | +0.334 (1) | - |
| E6 | Cap on NF-kB inhibition (0.70) removed | +0.149 (1) | +0.692 (1) | +0.482 (1) | - |
| E7 | All of E1-E6 together (index still bounded at 0) | +0.149 (1) | +0.692 (1) | +0.427 (1) | - |
| F1 | ROS -> NF-kB/NLRP3 coupling removed | +0.133 (1) | +0.656 (1) | +0.493 (1) | - |
| F2 | ROS -> NF-kB/NLRP3 coupling doubled | +0.166 (1) | +0.726 (1) | +0.472 (1) | - |
| F3 | Inflammation -> conduction-velocity coupling removed | +0.132 (1) | +0.537 (1) | +0.512 (1) | - |
| F4 | Inflammation amplification of DAD risk removed | +0.147 (1) | +0.654 (1) | +0.463 (1) | - |
| F5 | IP3R -> RyR2 coupling removed | +0.148 (1) | +0.686 (1) | +0.482 (1) | - |
| F6 | Alpha1-occupancy term in NF-kB inhibition removed | +0.150 (1) | +0.644 (1) | +0.400 (1) | - |
| F7 | Inflammation -> NOX2 reverse arm added (gamma = 0.5; fixed point) | +0.101 (1) | +0.661 (1) | +0.534 (1) | - |
| F8 | Inflammation -> NOX2 reverse arm added (gamma = 1.0; fixed point) | +0.066 (1) | +0.634 (1) | +0.539 (1) | - |
| G1 | Absorption rate constant 1.0 -> 0.5 per h | +0.149 (1) | +0.692 (1) | +0.484 (1) | - |
| G2 | Absorption rate constant 1.0 -> 2.0 per h | +0.149 (1) | +0.692 (1) | +0.481 (1) | - |
| G3 | Evaluated at steady-state peak instead of trough | +0.147 (1) | +0.691 (1) | +0.495 (1) | - |
| G4 | Carvedilol exposure halved (12.5 mg twice daily) | +0.149 (1) | +0.682 (1) | +0.461 (1) | - |
| G5 | Unbound plasma concentration drives binding; effects scaled by beta-occupancy | +0.137 (1) | +0.224 (1) | +0.011 (2) | postop: metoprolol (-0.025 vs it) |
| G6 | Unbound concentration drives binding; pleiotropic effects not occupancy-scaled | +0.143 (1) | +0.595 (1) | +0.401 (1) | - |
| G7 | Total concentration; pleiotropic effects not occupancy-scaled | +0.148 (1) | +0.694 (1) | +0.500 (1) | - |
| H1 | cAMP normalised to the healthy reference (cAMP_rel = 1 untreated, normal state) | +0.166 (1) | +0.693 (1) | +0.480 (1) | - |
| H2 | Alpha1 Ki placeholder (1500 nM) of non-carvedilol agents set to infinity | +0.150 (1) | +0.693 (1) | +0.482 (1) | - |
| H3 | Metabolite scavenging made exposure-dependent (scaled by beta-occupancy) | +0.149 (1) | +0.692 (1) | +0.481 (1) | - |
| H4 | H1 + H2 + H3 together | +0.166 (1) | +0.694 (1) | +0.480 (1) | - |

Scenarios: 58; scenario-state combinations in which carvedilol is not top-ranked: 4 of 174.
