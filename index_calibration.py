"""Illustrative calibration of the AF Protection Index onto POAF incidence.

A natural question is what a difference such as 0.575 versus
0.093 in the AF Protection Index would mean clinically. The index is a mechanistic
substrate score and has never been calibrated against event rates, so no validated
mapping exists. What follows is therefore an ILLUSTRATIVE two-anchor calibration
whose purpose is to make the size of the modelled differences interpretable and to
define what a calibration study would have to measure. It is not a prediction of
trial results.

Scope: post-operative AF only. POAF is the one setting in which a clean, widely
reported incidence anchor exists for the untreated substrate (30-50% after cardiac
surgery). The HFrEF and thyrotoxic states have no comparable incidence anchor on
the same time base, so they are deliberately not calibrated.

Model:  logit(p) = a + b * I,  fitted through two anchors
  Anchor 1 (unprotected substrate): I = 0.092 (untreated post-operative baseline
      index) -> POAF incidence 40% (range 30-50%; Zakkar 2015, Maesen 2012).
  Anchor 2 (fully protected substrate): I = 1.00 (healthy reference wavelength, no
      excess DAD risk, no inflammation penalty) -> residual POAF incidence 5%
      (range 2-10%). This second anchor is an ASSUMPTION: POAF is not abolished
      even when the atrial substrate is normal, and 5% approximates the lowest
      rates reported in effective prophylaxis arms.

Assumptions that the calibration rests on, and that a real study would have to test:
  (i)  the index is monotonically related to POAF risk;
  (ii) the relation is logit-linear;
  (iii) both anchors are correct.
The sensitivity grid below shows how much the answer moves when the anchors move.

Usage:  python index_calibration.py [--csv OUT.csv]
"""
import argparse
import math

# AF Protection Index at the 72-h post-operative endpoint (consistent_outputs.txt)
POSTOP_INDEX = {
    "Untreated baseline": 0.092,
    "Carvedilol": 0.575,
    "Metoprolol": 0.128,
    "Bisoprolol": 0.093,
    "Propranolol": 0.093,
    "Esmolol": 0.093,
}
REFERENCE = "Bisoprolol"

I_LOW, I_HIGH = 0.092, 1.00
P_LOW_NOMINAL, P_HIGH_NOMINAL = 0.40, 0.05
P_LOW_RANGE = (0.30, 0.50)
P_HIGH_RANGE = (0.02, 0.10)


def logit(p):
    return math.log(p / (1.0 - p))


def fit(p_low, p_high):
    b = (logit(p_high) - logit(p_low)) / (I_HIGH - I_LOW)
    a = logit(p_low) - b * I_LOW
    return a, b


def incidence(index, a, b):
    return 1.0 / (1.0 + math.exp(-(a + b * index)))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--csv", default=None)
    args = ap.parse_args()

    a, b = fit(P_LOW_NOMINAL, P_HIGH_NOMINAL)
    ref_p = incidence(POSTOP_INDEX[REFERENCE], a, b)

    print("=" * 88)
    print("ILLUSTRATIVE CALIBRATION OF THE AF PROTECTION INDEX -> POAF INCIDENCE")
    print(f"logit(p) = {a:+.4f} {b:+.4f} * Index   "
          f"(anchors: I={I_LOW} -> {P_LOW_NOMINAL:.0%};  I={I_HIGH:.2f} -> {P_HIGH_NOMINAL:.0%})")
    print("=" * 88)
    print(f"{'Agent':<22}{'Index':>7}{'Illustrative':>15}{'Abs diff vs':>14}{'Risk ratio':>13}{'NNT':>7}")
    print(f"{'':<22}{'':>7}{'POAF incidence':>15}{' bisoprolol':>14}{'':>13}{'':>7}")
    print("-" * 88)
    rows = []
    for name, idx in POSTOP_INDEX.items():
        p = incidence(idx, a, b)
        ard = ref_p - p
        rr = p / ref_p
        # NNT is only meaningful for a positive risk difference versus the comparator
        nnt = (1.0 / ard) if ard > 0.005 else float("inf")
        nnt_s = f"{nnt:.0f}" if math.isfinite(nnt) else "-"
        print(f"{name:<22}{idx:>7.3f}{p:>14.1%}{ard:>+14.1%}{rr:>13.2f}{nnt_s:>7}")
        rows.append(dict(agent=name, index=idx, incidence=p, abs_diff=ard,
                         risk_ratio=rr, nnt=nnt_s))

    print("\nSensitivity of carvedilol's illustrative absolute risk difference vs bisoprolol")
    print("to the two anchors (percentage points):")
    print(f"{'':<18}" + "".join(f"{f'I=1 -> {ph:.0%}':>14}"
                                for ph in (P_HIGH_RANGE[0], P_HIGH_NOMINAL, P_HIGH_RANGE[1])))
    for pl in (P_LOW_RANGE[0], P_LOW_NOMINAL, P_LOW_RANGE[1]):
        cells = []
        for ph in (P_HIGH_RANGE[0], P_HIGH_NOMINAL, P_HIGH_RANGE[1]):
            aa, bb = fit(pl, ph)
            d = incidence(POSTOP_INDEX[REFERENCE], aa, bb) - incidence(POSTOP_INDEX["Carvedilol"], aa, bb)
            cells.append(f"{d * 100:>13.1f} ")
        print(f"{f'I=0.092 -> {pl:.0%}':<18}" + "".join(cells))

    print("\nThe modelled carvedilol-bisoprolol gap corresponds to an illustrative risk ratio")
    print("of roughly 0.3-0.5, which is the range reported in beta-blocker POAF prophylaxis")
    print("meta-analyses (OR 0.3-0.8) - a consistency check, not an independent validation.")

    if args.csv:
        import csv
        with open(args.csv, "w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
            w.writeheader()
            w.writerows(rows)
        print(f"\nWrote {args.csv}")


if __name__ == "__main__":
    main()
