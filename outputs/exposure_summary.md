# Exposure and target engagement (revision 2)

## 1. Exposure and occupancy at the POAF endpoint (72 h, trough)
| Agent | Regimen | C trough, total (nM) | C peak, total (nM) | fu | C trough, unbound (nM) | beta1 occ total / unbound | alpha1 occ total / unbound |
|---|---|---|---|---|---|---|---|
| carvedilol | 25 mg twice daily (oral, immediate release) | 65.0 | 155.1 | 0.02 | 1.30 | 0.986 / 0.587 | 0.959 / 0.321 |
| bisoprolol | 5 mg once daily (oral) | 20.6 | 74.0 | 0.70 | 14.45 | 0.994 / 0.991 | 0.012 / 0.009 |
| metoprolol | 100 mg twice daily (oral, tartrate, immediate release) | 111.4 | 524.8 | 0.88 | 98.04 | 0.997 / 0.997 | 0.063 / 0.056 |
| propranolol | 80 mg three times daily (oral, immediate release) | 161.1 | 392.2 | 0.10 | 16.11 | 0.995 / 0.952 | 0.089 / 0.010 |
| esmolol | 100 µg·kg⁻¹·min⁻¹ (continuous intravenous infusion) | 1371.3 | 1371.3 | 0.45 | 617.09 | 0.999 / 0.999 | 0.454 / 0.272 |

## 2. Matched beta1-adrenoceptor engagement (binding concentration set per agent)
| beta1 occupancy | State | Ranking | Carvedilol - bisoprolol | Carvedilol - best comparator |
|---|---|---|---|---|
| 50% | thyrotoxic | carvedilol > metoprolol > bisoprolol > propranolol | +0.252 | +0.181 (metoprolol) |
| 50% | hfref | carvedilol > metoprolol > bisoprolol > propranolol | +0.244 | +0.207 (metoprolol) |
| 50% | postop | propranolol > carvedilol > metoprolol > esmolol > bisoprolol | +0.000 | -0.000 (propranolol) |
| 80% | thyrotoxic | carvedilol > metoprolol > bisoprolol > propranolol | +0.198 | +0.111 (metoprolol) |
| 80% | hfref | carvedilol > metoprolol > bisoprolol > propranolol | +0.550 | +0.413 (metoprolol) |
| 80% | postop | carvedilol > propranolol > metoprolol > esmolol > bisoprolol | +0.200 | +0.200 (propranolol) |
| 95% | thyrotoxic | carvedilol > metoprolol > bisoprolol > propranolol | +0.161 | +0.109 (metoprolol) |
| 95% | hfref | carvedilol > metoprolol > bisoprolol > propranolol | +0.677 | +0.511 (metoprolol) |
| 95% | postop | carvedilol > metoprolol > propranolol > esmolol > bisoprolol | +0.425 | +0.406 (metoprolol) |

## 3. Emax exposure-response: EC50 above which carvedilol loses first rank
| Concentration basis | Applied to | State | Threshold EC50 (nM) | Carvedilol trough conc (nM) | Ranking if EC50 = 8.1 uM (Yue 1992 IC50) |
|---|---|---|---|---|---|
| total | carvedilol_only | thyrotoxic | 112 | 65 | metoprolol > bisoprolol > propranolol > carvedilol |
| total | carvedilol_only | hfref | 70.8 | 65 | metoprolol > bisoprolol > propranolol > carvedilol |
| total | carvedilol_only | postop | 47.3 | 65 | metoprolol > propranolol > esmolol > carvedilol > bisoprolol |
| total | symmetric | thyrotoxic | not reached (<= 100 uM) | 65 | carvedilol > metoprolol > propranolol > bisoprolol |
| total | symmetric | hfref | not reached (<= 100 uM) | 65 | carvedilol > propranolol > metoprolol > bisoprolol |
| total | symmetric | postop | 158 | 65 | propranolol > esmolol > carvedilol > metoprolol > bisoprolol |
| unbound | carvedilol_only | thyrotoxic | 1.88 | 1.3 | metoprolol > bisoprolol > propranolol > carvedilol |
| unbound | carvedilol_only | hfref | 1 | 1.3 | metoprolol > bisoprolol > propranolol > carvedilol |
| unbound | carvedilol_only | postop | 0.631 | 1.3 | metoprolol > propranolol > esmolol > bisoprolol > carvedilol |
| unbound | symmetric | thyrotoxic | 1.88 | 1.3 | carvedilol > metoprolol > bisoprolol > propranolol |
| unbound | symmetric | hfref | 1.06 | 1.3 | propranolol > metoprolol > bisoprolol > carvedilol |
| unbound | symmetric | postop | 0.668 | 1.3 | propranolol > esmolol > metoprolol > bisoprolol > carvedilol |
