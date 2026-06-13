"""
Global Sensitivity Analysis (GSA) of the inflammation-module parameters
=======================================================================
QSP-AF model V4.3 (qsp_model_v4.py)

Addresses the reviewer concern that the headline conclusion ("carvedilol's
AF-protection superiority is dominated by anti-inflammatory effects") may be
encoded in the assumed drug-specific inflammation parameters rather than
emergent from the model.

Two complementary analyses, per pathophysiological state, at the
condition-specific endpoint (post-op 72 h, thyrotoxic 6 wk, HFrEF 6 mo):

  1. ROBUSTNESS  - Latin-hypercube sampling of every nonzero drug
     anti-inflammatory / antioxidant parameter (multiplicative factor around
     its nominal value, clipped to [0, 0.95]). We report:
        - frequency carvedilol remains the top-ranked agent
        - distribution (median, 5-95th pct, min) of carvedilol's advantage
          vs bisoprolol
        - frequency the advantage exceeds 0 / 100% / 400%

  2. ATTRIBUTION (PRCC) - partial rank correlation of each sampled parameter
     against (a) the carvedilol-vs-bisoprolol advantage and (b) carvedilol's
     absolute AF Protection Index. Identifies which assumptions drive the
     result and therefore where experimental validation matters most.

Outputs: gsa_outputs/  (CSV + figures + text summary)

Author: review-response analysis, 2026-06-13
"""

import os
import dataclasses
import numpy as np
from scipy.stats import qmc, rankdata, t as student_t

from qsp_model_v4 import QSPModelV4, DRUGS, STATES

RNG_SEED = 20260613            # fixed seed (Date.now/random unavailable; reproducible)
OUTDIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "gsa_outputs")
os.makedirs(OUTDIR, exist_ok=True)

# Drug-specific parameters perturbed in the GSA (those that feed Modules 5-11
# and hence the AF Protection Index). COX-2 is excluded (computed but not used
# downstream of the index in the model).
INFLAM_PARAMS = [
    "nfkb_inhibition", "nlrp3_inhibition", "tnf_reduction", "il1b_reduction",
    "il6_reduction", "il10_induction", "neutrophil_stunning",
    "adhesion_molecule_reduction", "beta_arrestin2_bias",
    "nox2_suppression",            # antioxidant; feeds ROS -> inflammation loop
]

STATE_ENDPOINT = {"postop": 72.0, "thyrotoxic": 1008.0, "hfref": 4320.0}
STATE_DRUGS = {
    "postop": ["carvedilol", "bisoprolol", "metoprolol", "propranolol", "esmolol"],
    "thyrotoxic": ["carvedilol", "bisoprolol", "metoprolol", "propranolol"],
    "hfref": ["carvedilol", "bisoprolol", "metoprolol", "propranolol"],
}
COMPARATOR = "bisoprolol"   # carvedilol advantage is reported vs bisoprolol (as in manuscript)


# ---------------------------------------------------------------------------
# Fast model: vectorized PK (identical math to QSPModelV4._calculate_pk)
# ---------------------------------------------------------------------------
class FastQSPModel(QSPModelV4):
    """Identical to QSPModelV4 but with a vectorized multiple-dose PK loop.

    The sampled inflammation/antioxidant parameters do NOT affect PK, receptor
    binding, cAMP, or HCN, so this override changes nothing about the science -
    it only removes the O(n_times * n_doses) Python double loop that dominates
    runtime, replacing it with the algebraically identical numpy broadcast.
    """

    def _calculate_pk(self):
        d = self.drug
        ke = np.log(2) / d.half_life_h
        t = self.time_points

        if d.is_iv_infusion:
            infusion_rate_mg_h = d.dose_mg * 70 * 60 / 1000
            cl = ke * d.vd_L
            css_ng_ml = (infusion_rate_mg_h * 1e6) / (cl * 1000)
            conc_ng_ml = css_ng_ml * (1 - np.exp(-ke * t))
        else:
            ka = 1.0
            dose_ng = d.dose_mg * 1e6
            dose_times = np.arange(0, t[-1], d.dosing_interval_h)
            coef = d.bioavailability * dose_ng * ka / (d.vd_L * 1000 * (ka - ke))
            tsd = t[:, None] - dose_times[None, :]                 # (n_times, n_doses)
            contrib = coef * (np.exp(-ke * tsd) - np.exp(-ka * tsd))
            contrib = np.where(tsd > 0, np.maximum(contrib, 0.0), 0.0)
            conc_ng_ml = contrib.sum(axis=1)

        conc_nM = conc_ng_ml / d.mw * 1000
        self.results["plasma_conc_nM"] = conc_nM
        self.results["time"] = t


class EndpointModel(FastQSPModel):
    """Evaluate the model only at the endpoint time.

    Verified (max diff 0.0 across all drug-states) to give AF Protection Index
    values identical to the full-duration simulation, because every module in
    qsp_model_v4 is pointwise-algebraic on the plasma concentration - there is
    no ODE integration or temporal coupling. Using a 2-point grid [0, endpoint]
    therefore reproduces the published endpoint values exactly while removing
    the full-array cost (essential for a many-thousand-run GSA).
    """

    def __init__(self, drug, state, endpoint):
        self.drug = drug
        self.state = state
        self.time_points = np.array([0.0, float(endpoint)])
        self.results = {}


def af_index_at_endpoint(drug_params, state_name):
    """Run one drug-state simulation and return AF Protection Index at endpoint."""
    ep = STATE_ENDPOINT[state_name]
    model = EndpointModel(drug_params, STATES[state_name], ep)
    model.run_simulation()
    return model.get_summary_at_time(ep)["af_protection_index"]


# ---------------------------------------------------------------------------
# Verify the vectorized PK reproduces the original model exactly
# ---------------------------------------------------------------------------
def verify_fast_model():
    """Confirm the endpoint-only model used in the GSA reproduces the full
    original QSPModelV4 endpoint AF Protection Index exactly."""
    maxdiff = 0.0
    for st in STATE_ENDPOINT:
        for dn in STATE_DRUGS[st]:
            slow = QSPModelV4(DRUGS[dn], STATES[st]); slow.run_simulation()
            a = slow.get_summary_at_time(STATE_ENDPOINT[st])["af_protection_index"]
            b = af_index_at_endpoint(DRUGS[dn], st)   # EndpointModel path
            maxdiff = max(maxdiff, abs(a - b))
    return maxdiff


# ---------------------------------------------------------------------------
# Build the list of sampled dimensions (only nominally-nonzero params)
# ---------------------------------------------------------------------------
def build_sample_dims(state_name):
    """Return list of (drug_name, param_name, nominal_value) for nonzero params."""
    dims = []
    for dn in STATE_DRUGS[state_name]:
        d = DRUGS[dn]
        for p in INFLAM_PARAMS:
            nominal = getattr(d, p)
            if nominal > 0:
                dims.append((dn, p, nominal))
    return dims


def make_perturbed_drugs(state_name, dims, factors):
    """Apply multiplicative factors to the sampled dims; return {drug: DrugParameters}."""
    overrides = {dn: {} for dn in STATE_DRUGS[state_name]}
    for (dn, p, nominal), f in zip(dims, factors):
        overrides[dn][p] = float(np.clip(nominal * f, 0.0, 0.95))
    drugs = {}
    for dn in STATE_DRUGS[state_name]:
        drugs[dn] = dataclasses.replace(DRUGS[dn], **overrides[dn])
    return drugs


# ---------------------------------------------------------------------------
# PRCC (partial rank correlation coefficient)
# ---------------------------------------------------------------------------
def prcc(X, y):
    """Partial rank correlation of each column of X with y.

    X: (N, k) inputs; y: (N,) output. Returns (coef[k], pval[k]).
    Standard method: rank-transform, then for each input i correlate the
    residuals of rank(x_i) ~ other ranks against residuals of rank(y) ~ other ranks.
    """
    N, k = X.shape
    Xr = np.column_stack([rankdata(X[:, j]) for j in range(k)]).astype(float)
    yr = rankdata(y).astype(float)
    # standardize for numerical stability
    Xr = (Xr - Xr.mean(0)) / Xr.std(0)
    yr = (yr - yr.mean()) / yr.std()

    coef = np.zeros(k)
    pval = np.zeros(k)
    for i in range(k):
        others = np.delete(np.arange(k), i)
        Z = np.column_stack([np.ones(N), Xr[:, others]])
        # residuals of x_i and y after regressing out the other inputs
        bx, *_ = np.linalg.lstsq(Z, Xr[:, i], rcond=None)
        by, *_ = np.linalg.lstsq(Z, yr, rcond=None)
        rx = Xr[:, i] - Z @ bx
        ry = yr - Z @ by
        denom = np.sqrt((rx @ rx) * (ry @ ry))
        r = (rx @ ry) / denom if denom > 0 else 0.0
        coef[i] = r
        # two-sided p-value
        dfree = N - (k - 1) - 2
        if dfree > 0 and abs(r) < 1.0:
            tstat = r * np.sqrt(dfree / (1 - r * r))
            pval[i] = 2 * student_t.sf(abs(tstat), dfree)
        else:
            pval[i] = 0.0
    return coef, pval


# ---------------------------------------------------------------------------
# Main GSA driver
# ---------------------------------------------------------------------------
def run_gsa(state_name, n_samples, factor_lo, factor_hi, seed):
    dims = build_sample_dims(state_name)
    k = len(dims)
    sampler = qmc.LatinHypercube(d=k, seed=seed)
    unit = sampler.random(n=n_samples)                 # (N, k) in [0,1)
    factors = factor_lo + unit * (factor_hi - factor_lo)

    drug_names = STATE_DRUGS[state_name]
    idx = {dn: i for i, dn in enumerate(drug_names)}
    af = np.zeros((n_samples, len(drug_names)))

    for s in range(n_samples):
        drugs = make_perturbed_drugs(state_name, dims, factors[s])
        for dn in drug_names:
            af[s, idx[dn]] = af_index_at_endpoint(drugs[dn], state_name)

    carv = af[:, idx["carvedilol"]]
    comp = af[:, idx[COMPARATOR]]
    advantage = np.where(comp > 0, (carv - comp) / comp * 100.0, np.nan)

    # carvedilol rank (1 = best)
    ranks = (af[:, None, :] > af[:, idx["carvedilol"]][:, None, None]).sum(axis=2).squeeze()
    # number of drugs strictly better than carvedilol, +1 = its rank
    n_better = (af > carv[:, None]).sum(axis=1)
    carv_rank = n_better + 1

    return {
        "state": state_name, "dims": dims, "factors": factors, "af": af,
        "drug_names": drug_names, "carv": carv, "comp": comp,
        "advantage": advantage, "carv_rank": carv_rank,
    }


def summarize(res):
    adv = res["advantage"]
    rank = res["carv_rank"]
    N = len(adv)
    out = {
        "state": res["state"],
        "n": N,
        "rank1_freq": float(np.mean(rank == 1)),
        "adv_median": float(np.nanmedian(adv)),
        "adv_p05": float(np.nanpercentile(adv, 5)),
        "adv_p95": float(np.nanpercentile(adv, 95)),
        "adv_min": float(np.nanmin(adv)),
        "adv_max": float(np.nanmax(adv)),
        "frac_adv_gt0": float(np.mean(adv > 0)),
        "frac_adv_gt100": float(np.mean(adv > 100)),
        "frac_adv_gt400": float(np.mean(adv > 400)),
    }
    return out


if __name__ == "__main__":
    import argparse, time, csv
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=2000)
    ap.add_argument("--lo", type=float, default=0.5)   # primary: +/-50% multiplicative
    ap.add_argument("--hi", type=float, default=1.5)
    ap.add_argument("--tag", type=str, default="primary")
    args = ap.parse_args()

    print("Verifying vectorized PK against original model ...")
    d = verify_fast_model()
    print(f"  max |AF index difference| across all drug-states = {d:.2e}  "
          f"({'OK - identical' if d < 1e-9 else 'WARNING: mismatch'})")

    print(f"\nGSA tag='{args.tag}'  N={args.n}  factor in [{args.lo}, {args.hi}]  seed={RNG_SEED}")
    summary_rows = []
    for st in ["postop", "hfref", "thyrotoxic"]:
        t0 = time.time()
        res = run_gsa(st, args.n, args.lo, args.hi, RNG_SEED)
        s = summarize(res)
        summary_rows.append(s)
        print(f"\n=== {st} (endpoint {STATE_ENDPOINT[st]:.0f} h)  [{time.time()-t0:.1f}s] ===")
        print(f"  carvedilol rank-1 frequency : {s['rank1_freq']*100:6.2f}%")
        print(f"  advantage vs bisoprolol     : median {s['adv_median']:+.1f}%  "
              f"[5-95 pct {s['adv_p05']:+.1f}% .. {s['adv_p95']:+.1f}%]  min {s['adv_min']:+.1f}%")
        print(f"  frac advantage >0 / >100% / >400% : "
              f"{s['frac_adv_gt0']*100:.1f}% / {s['frac_adv_gt100']*100:.1f}% / {s['frac_adv_gt400']*100:.1f}%")

        # PRCC on advantage and on carvedilol absolute index
        X = res["factors"]
        labels = [f"{dn}:{p}" for (dn, p, _) in res["dims"]]
        adv = res["advantage"]
        good = ~np.isnan(adv)
        coef_adv, p_adv = prcc(X[good], adv[good])
        coef_abs, p_abs = prcc(X, res["carv"])

        # write PRCC csv
        with open(os.path.join(OUTDIR, f"prcc_{st}_{args.tag}.csv"), "w", newline="") as f:
            w = csv.writer(f)
            w.writerow(["param", "nominal", "prcc_advantage", "p_advantage",
                        "prcc_carv_abs", "p_carv_abs"])
            for j, (dn, p, nom) in enumerate(res["dims"]):
                w.writerow([f"{dn}:{p}", nom, f"{coef_adv[j]:.4f}", f"{p_adv[j]:.3g}",
                            f"{coef_abs[j]:.4f}", f"{p_abs[j]:.3g}"])

        # save raw samples
        np.savez_compressed(os.path.join(OUTDIR, f"samples_{st}_{args.tag}.npz"),
                            factors=res["factors"], af=res["af"],
                            advantage=res["advantage"], carv_rank=res["carv_rank"],
                            drug_names=np.array(res["drug_names"]),
                            labels=np.array(labels))

        # top PRCC drivers of the advantage
        order = np.argsort(-np.abs(coef_adv))
        print("  top PRCC drivers of carvedilol advantage:")
        for j in order[:6]:
            dn, p, nom = res["dims"][j]
            print(f"     {dn:12s} {p:26s} PRCC={coef_adv[j]:+.3f}  (p={p_adv[j]:.1e})")

    # write summary csv
    with open(os.path.join(OUTDIR, f"gsa_summary_{args.tag}.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(summary_rows[0].keys()))
        w.writeheader()
        for r in summary_rows:
            w.writerow(r)

    print(f"\nOutputs written to {OUTDIR}")
