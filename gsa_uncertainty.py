"""Per-drug uncertainty intervals for the AF Protection Index.

Reads the stored Latin-hypercube global-sensitivity samples written by
`gsa_inflammation.py` (gsa_outputs/samples_<state>_primary.npz, N=2000 per state,
plus the +-80% stress range) and reports, for every agent in every state, the
median and 5th-95th percentile of the AF Protection Index, together with the
distribution of the advantage over bisoprolol in both absolute and relative terms.

No new simulation is run: these are the same 12,000 parameterisations already
reported in the manuscript, summarised per agent rather than only for carvedilol.

Usage:  python gsa_uncertainty.py [--range primary|stress80] [--csv OUT.csv]
"""
import argparse
import os

import numpy as np

ROOT = os.path.dirname(os.path.abspath(__file__))
GSA_DIR = os.path.join(ROOT, "gsa_outputs")

STATES = [
    ("thyrotoxic", "Thyrotoxic AF (6 wk)"),
    ("hfref", "HFrEF + AF (6 mo)"),
    ("postop", "Post-Operative AF (72 h)"),
]
LO, HI = 5, 95


def summarise(state_key, rng):
    path = os.path.join(GSA_DIR, f"samples_{state_key}_{rng}.npz")
    d = np.load(path, allow_pickle=True)
    names = [str(n) for n in d["drug_names"]]
    af = d["af"]
    ref = names.index("bisoprolol")
    rows = []
    for i, name in enumerate(names):
        col = af[:, i]
        delta = col - af[:, ref]
        with np.errstate(divide="ignore", invalid="ignore"):
            rel = 100.0 * delta / af[:, ref]
        rows.append(
            dict(
                drug=name,
                median=np.nanmedian(col),
                lo=np.nanpercentile(col, LO),
                hi=np.nanpercentile(col, HI),
                d_median=np.nanmedian(delta),
                d_lo=np.nanpercentile(delta, LO),
                d_hi=np.nanpercentile(delta, HI),
                r_median=np.nanmedian(rel),
                r_lo=np.nanpercentile(rel, LO),
                r_hi=np.nanpercentile(rel, HI),
            )
        )
    return names, af, rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--range", default="primary", choices=["primary", "stress80"])
    ap.add_argument("--csv", default=None)
    args = ap.parse_args()

    out_rows = []
    print("=" * 96)
    print(f"AF PROTECTION INDEX - GLOBAL SENSITIVITY UNCERTAINTY ({args.range} range, "
          f"{LO}th-{HI}th percentile)")
    print("=" * 96)
    for key, label in STATES:
        names, af, rows = summarise(key, args.range)
        n = af.shape[0]
        carv = af[:, names.index("carvedilol")]
        rank = (af > carv[:, None]).sum(axis=1) + 1
        top = 100.0 * (rank == 1).mean()
        print(f"\n{label}   (N = {n} parameter sets; carvedilol top-ranked in {top:.1f}%)")
        print("-" * 96)
        print(f"{'Drug':<13}{'Median':>8}{'  5th-95th':>16}"
              f"{'  Abs D vs biso':>18}{'  Rel D vs biso':>22}")
        for r in rows:
            print(f"{r['drug']:<13}{r['median']:>8.3f}"
                  f"   [{r['lo']:.3f}, {r['hi']:.3f}]"
                  f"   {r['d_median']:+.3f} [{r['d_lo']:+.3f}, {r['d_hi']:+.3f}]"
                  f"   {r['r_median']:+.0f}% [{r['r_lo']:+.0f}%, {r['r_hi']:+.0f}%]")
            out_rows.append(dict(state=label, **r))

    if args.csv:
        import csv
        with open(args.csv, "w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(out_rows[0].keys()))
            w.writeheader()
            w.writerows(out_rows)
        print(f"\nWrote {args.csv}")


if __name__ == "__main__":
    main()
