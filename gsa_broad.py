"""
gsa_broad.py - broadened global sensitivity analysis (BJP revision 2; Reviewer 1, point 2)
==========================================================================================
The R1 analysis sampled only nominally non-zero efficacy parameters, multiplicatively, so
zero effects stayed zero and the model structure was fixed. Here, per state, a single
Latin-hypercube design (N = 2000, fixed seed) samples simultaneously:

  * every pleiotropic efficacy parameter of every agent:
      nominal > 0 : nominal x U(0.5, 1.5), clipped to [0, 0.95]   (as in R1)
      nominal = 0 : U(0, 0.20)                                      (NEW: zero-inclusive)
  * endpoint weights:     DAD weight U(0.25, 1.0); inflammation-penalty weight U(0, 0.2)
  * coupling strengths:   ROS -> NF-kB/NLRP3 multiplier U(0, 2);
                          inflammation -> conduction velocity multiplier U(0.5, 1.5);
                          inflammation amplification of DAD multiplier U(0, 2);
                          inflammation -> NOX2 reverse arm gamma U(0, 1) (fixed point)

and is evaluated under two exposure assumptions: total plasma concentration (as in the
reported model) and unbound concentration (fu from prescribing information), with
pleiotropic effects scaled by beta-occupancy in both.

Ranking frequencies and percentile intervals are properties of THESE sampling
distributions. They are not probabilities that any agent is clinically superior.
Outputs: outputs/gsa_broad_summary.csv, outputs/gsa_broad_prcc.csv, outputs/gsa_broad_<state>_<basis>.npz
"""
import dataclasses
import os
import sys

import numpy as np
import pandas as pd
from scipy.stats import qmc

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from qsp_model_v4 import DRUGS, STATES  # noqa: E402
import qsp_spec as S  # noqa: E402
from scenarios import FU, AI  # noqa: E402

from gsa_inflammation import prcc  # noqa: E402  (same PRCC routine as R1)

OUT = os.path.join(HERE, "outputs")
SEED = 20261109
N = 2000
EFFICACY = AI + ["nox2_suppression", "metabolite_fraction"]
STRUCT = [("w_dad", 0.25, 1.0), ("w_inflam_penalty", 0.0, 0.2), ("k_ros_to_inflam", 0.0, 2.0),
          ("k_inflam_to_cv", 0.5, 1.5), ("k_dad_amplifier", 0.0, 2.0), ("gamma_inflam_to_ros", 0.0, 1.0)]


def design(st):
    dims = []
    for dn in S.STATE_DRUGS[st]:
        for p in EFFICACY:
            dims.append(("drug", dn, p, getattr(DRUGS[dn], p)))
    for name, lo, hi in STRUCT:
        dims.append(("struct", None, name, (lo, hi)))
    u = qmc.LatinHypercube(d=len(dims), seed=SEED).random(N)
    X = np.empty_like(u)
    for j, (kind, dn, p, nom) in enumerate(dims):
        if kind == "struct":
            lo, hi = nom
            X[:, j] = lo + u[:, j] * (hi - lo)
        elif nom > 0:
            X[:, j] = np.clip(nom * (0.5 + u[:, j]), 0.0, 0.95)
        else:
            X[:, j] = 0.20 * u[:, j]
    return dims, X


def run(st, basis):
    dims, X = design(st)
    sp = S.as_dict(STATES[st])
    opts = {}
    params = {dn: S.as_dict(DRUGS[dn], key=dn) for dn in S.STATE_DRUGS[st]}
    for j, (kind, dn, p, _) in enumerate(dims):
        if kind == "struct":
            opts[p] = X[:, j]
        else:
            params[dn][p] = X[:, j]
    o = S.Options(exposure=basis, fu=FU if basis == "unbound" else None, **opts)
    af = np.column_stack([S.af_index(params[dn], sp, st, dataclasses.replace(o))
                          for dn in S.STATE_DRUGS[st]])
    names = S.STATE_DRUGS[st]
    np.savez_compressed(os.path.join(OUT, f"gsa_broad_{st}_{basis}.npz"), X=X, af=af,
                        drugs=np.array(names), dims=np.array([f"{d[1] or 'model'}:{d[2]}" for d in dims]))
    return dims, X, af, names


def main():
    summ, pr = [], []
    for basis in ["total", "unbound"]:
        for st in ["thyrotoxic", "hfref", "postop"]:
            dims, X, af, names = run(st, basis)
            ic, ib = names.index("carvedilol"), names.index("bisoprolol")
            comps = [i for i in range(len(names)) if i != ic]
            gap_b = af[:, ic] - af[:, ib]
            gap_best = af[:, ic] - af[:, comps].max(1)
            top = np.array(names)[af.argmax(1)]
            row = dict(basis=basis, state=st, n=N,
                       carvedilol_top_freq=float(np.mean(top == "carvedilol")),
                       gap_vs_biso_median=float(np.median(gap_b)), gap_vs_biso_p5=float(np.percentile(gap_b, 5)),
                       gap_vs_biso_p95=float(np.percentile(gap_b, 95)), gap_vs_biso_positive_freq=float(np.mean(gap_b > 0)),
                       gap_vs_best_median=float(np.median(gap_best)), gap_vs_best_p5=float(np.percentile(gap_best, 5)))
            for dn in names:
                row[f"top_freq_{dn}"] = float(np.mean(top == dn))
                row[f"AF_{dn}_median"] = float(np.median(af[:, names.index(dn)]))
                row[f"AF_{dn}_p5"] = float(np.percentile(af[:, names.index(dn)], 5))
                row[f"AF_{dn}_p95"] = float(np.percentile(af[:, names.index(dn)], 95))
            summ.append(row)
            coef, p = prcc(X, gap_best)
            for (kind, dn, pn, _), c, pv in zip(dims, coef, p):
                pr.append(dict(basis=basis, state=st, parameter=f"{dn or 'model'}:{pn}", prcc_gap_vs_best=c, p=pv))
            print(f"{basis:8s} {st:10s} carvedilol top {row['carvedilol_top_freq']:.3f}; "
                  f"gap vs biso median {row['gap_vs_biso_median']:+.3f} ({row['gap_vs_biso_p5']:+.3f} to {row['gap_vs_biso_p95']:+.3f}); "
                  f"gap vs best median {row['gap_vs_best_median']:+.3f} (p5 {row['gap_vs_best_p5']:+.3f}); "
                  + ", ".join(f"{d[:4]} {row['top_freq_' + d]:.3f}" for d in names))
    pd.DataFrame(summ).to_csv(os.path.join(OUT, "gsa_broad_summary.csv"), index=False, float_format="%.4f")
    prd = pd.DataFrame(pr)
    prd.to_csv(os.path.join(OUT, "gsa_broad_prcc.csv"), index=False, float_format="%.4f")
    for (b, st), g in prd.groupby(["basis", "state"], sort=False):
        g = g.reindex(g.prcc_gap_vs_best.abs().sort_values(ascending=False).index).head(5)
        print(f"  top PRCC {b}/{st}: " + "; ".join(f"{r.parameter} {r.prcc_gap_vs_best:+.2f}" for r in g.itertuples()))


if __name__ == "__main__":
    main()
