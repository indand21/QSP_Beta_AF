"""
verify_spec.py - confirm that the written specification, the model code and the
reported numbers are the same thing (Reviewer 1, point 1).

1. For all 13 drug-state combinations, every variable that qsp_model_v4.py
   reports, at every time point of the simulation grid, compare the reference
   implementation of the specification (qsp_spec.py) with qsp_model_v4.py.
2. Check the time-grid sizes stated in the Methods.
3. Check the headline endpoint values against consistent_outputs.txt.

Writes outputs/spec_verification.txt and exits non-zero on any mismatch.
"""
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

from qsp_model_v4 import DRUGS, STATES, QSPModelV4  # noqa: E402
import qsp_spec as S  # noqa: E402

OUT = os.path.join(HERE, "outputs")
os.makedirs(OUT, exist_ok=True)
lines = []


def log(s=""):
    print(s)
    lines.append(s)


SKIP = {"time"}
worst = 0.0
worst_where = None
n_compared = 0
for st in ["thyrotoxic", "hfref", "postop"]:
    sp = S.as_dict(STATES[st])
    for dn in S.STATE_DRUGS[st]:
        m = QSPModelV4(DRUGS[dn], STATES[st])
        m.run_simulation()
        dp = S.as_dict(DRUGS[dn], key=dn)
        grid = m.time_points
        assert np.array_equal(grid, S.time_grid(STATES[st].simulation_duration_h))
        ref = {k: np.zeros_like(grid) for k in m.results if k not in SKIP}
        for i, t in enumerate(grid):
            r = S.evaluate(dp, sp, float(t))
            for k in ref:
                ref[k][i] = r[k]
        for k in ref:
            d = np.nanmax(np.abs(np.asarray(m.results[k], float) - ref[k]))
            n_compared += grid.size
            if d > worst:
                worst, worst_where = d, (st, dn, k)
        log(f"{st:10s} {dn:11s} {len(grid):6d} time points x {len(ref)} variables: "
            f"max |spec - code| = {max(np.nanmax(np.abs(np.asarray(m.results[k], float) - ref[k])) for k in ref):.3e}")

log()
log(f"Values compared: {n_compared:,}")
log(f"Largest absolute difference anywhere: {worst:.3e}  at {worst_where}")
ok_spec = worst < 1e-9

grid_sizes = {st: S.time_grid(STATES[st].simulation_duration_h).size for st in ["postop", "thyrotoxic", "hfref"]}
log(f"Time-grid sizes (incl. t = 0): {grid_sizes}  (expected postop 865, thyrotoxic 12097, hfref 8641)")
ok_grid = grid_sizes == {"postop": 865, "thyrotoxic": 12097, "hfref": 8641}

expected = {("thyrotoxic", "carvedilol"): 0.899, ("thyrotoxic", "bisoprolol"): 0.750,
            ("hfref", "carvedilol"): 0.910, ("hfref", "bisoprolol"): 0.219,
            ("postop", "carvedilol"): 0.575, ("postop", "bisoprolol"): 0.093,
            ("postop", "metoprolol"): 0.128}
ok_num = True
for (st, dn), v in expected.items():
    got = float(S.af_index(S.as_dict(DRUGS[dn], key=dn), S.as_dict(STATES[st]), st))
    flag = abs(round(got, 3) - v) < 1e-9
    ok_num &= flag
    log(f"  endpoint AF index {st:10s} {dn:11s} spec={got:.4f}  reported={v:.3f}  {'OK' if flag else 'MISMATCH'}")

status = "PASS" if (ok_spec and ok_grid and ok_num) else "FAIL"
log(f"\nVERIFICATION {status}")
with open(os.path.join(OUT, "spec_verification.txt"), "w", encoding="utf-8") as f:
    f.write("\n".join(lines) + "\n")
sys.exit(0 if status == "PASS" else 1)
