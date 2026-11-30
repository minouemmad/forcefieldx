#!/usr/bin/env python3
"""Convergence / initial-condition check for every set in status.SETS.
 - drift   = pKa(all data) - pKa(first 75% of each run)   (criterion: |drift| < 0.1)
 - rep SD  = SD of pKa fitted from each replica index separately (initial-condition dependence)
 - boot SE = bootstrap error over replicas (criterion: <= 0.1)
 - reps/pH = number of replicas in each pH window
Prints a table and a verdict per set; writes drift.json.
Usage: python3 -I drift_check.py runs.json drift.json"""
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figs_paper as FP
import make_figures as MF
import numpy as np
from status import SETS


def fr_at(rs, frac):
    out = {}
    for r in rs:
        out.setdefault(r["pH"], []).append(MF.counts(r, frac * r["lambda_ps"]))
    return out


def main():
    runs = [r for r in json.load(open(sys.argv[1])) if r["lambda_ps"] >= FP.MIN_PS]
    res = {}
    print(f"{'set':36s} {'pKa':>5s} {'drift':>6s} {'bootSE':>6s} {'repSD':>6s} {'reps/pH':>9s}  verdict")
    for m, label in SETS:
        rs = [r for r in runs if r["method"] == m and (m.startswith("GLU") or r["pH"] in FP.CORE_PH)]
        if not rs:
            continue
        full = fr_at(rs, 1.0)
        pka, n, *_ = MF.fit(full)
        p75, *_ = MF.fit(fr_at(rs, 0.75))
        se, _ = MF.bootstrap(full, nboot=300)
        per = []
        for rep in sorted({r["rep"] for r in rs}):
            f = MF.fit(fr_at([r for r in rs if r["rep"] == rep], 1.0))[0]
            if np.isfinite(f):
                per.append(f)
        nrep = {p: len(v) for p, v in full.items()}
        drift = pka - p75
        rsd = float(np.std(per, ddof=1)) if len(per) > 1 else float("nan")
        bad = []
        if not abs(drift) < 0.1:
            bad.append("drift")
        if not se <= 0.1:
            bad.append("error")
        if min(nrep.values()) < 3:
            bad.append("reps<3")
        verdict = "converged" if not bad else "EXTEND: " + ",".join(bad)
        print(f"{label:36s} {pka:5.2f} {drift:+6.2f} {se:6.2f} {rsd:6.2f} {min(nrep.values())}-{max(nrep.values())}"
              f"  {verdict}")
        res[m] = dict(label=label, pKa=float(pka), drift=float(drift), se=float(se), rep_sd=rsd,
                      per_rep=[float(x) for x in per], reps_per_pH={str(k): v for k, v in nrep.items()},
                      verdict=verdict)
    json.dump(res, open(sys.argv[2], "w"), indent=1)


if __name__ == "__main__":
    main()
