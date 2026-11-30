#!/usr/bin/env python3
"""Titration curves of pH-AFED sets with the deprotonated fraction estimated three ways (see reweight.py):
raw hot-lambda edge counts (what the deck fits), ratio^n and density^n with n = T_lambda/T, the last two
being the 298 K populations if lambda samples exp(-A/kT_lambda). Edges: lambda < 0.2 / > 0.8.
If the end basins have the same shape, all three give the same pKa and only the Hill slope changes
(raw ~ T/T_lambda, reweighted ~ 1); a pKa shift between them means the hot counts are biased by basin shape.
Usage: python3 -I reweight_fit.py <equil_ps> <T_phys>"""
import glob
import os
import re
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import analyze_phafed_test as A
import make_figures as MF
import reweight as RW

P = "prod/afed_nhc_m150000_T1500_t0.5_b2.4"
SETS = [("pH-AFED 1500 K (CPU)", [P + "_r[1-4]", P + "_pH[1-5].44_r[1-4]"], 1500),
        ("T_lambda scan 2500 K", ["prod/scan_T2500_m250000_pH*_r*"], 2500),
        ("Asp 1500 K barrier 5.26", ["prod/bar_T1500_m150000_b5.26_pH*_r*"], 1500),
        ("Asp 750 K barrier 2.39", ["prod/bar_T750_m75000_b2.39_pH*_r*"], 750),
        ("GLU 1500 K GLH 2.0", ["prod/glu_bar_T1500_m150000_g2.0_pH*_r*"], 1500),
        ("GLU 1500 K GLH 2.39", ["prod/glu_afed_m150000_T1500_pH*_r*"], 1500)]
NAMES = ("raw", "ratio^n", "density^n")


def hill(f_by_ph):
    """Hill fit of {pH: fraction}; fractions are clipped away from 0/1 so saturated windows stay finite."""
    fr = {p: [(1e6 * min(max(f, 1e-4), 1 - 1e-4), 1e6 * (1 - min(max(f, 1e-4), 1 - 1e-4)))] for p, f in f_by_ph.items()}
    pka, n, *_ = MF.fit(fr)
    return float(pka), float(n)


def main():
    equil, T = float(sys.argv[1]), float(sys.argv[2])
    os.chdir(A.HERE)
    for label, pats, Tl in SETS:
        n = Tl / T
        lam = {}
        for d in sorted(x for p in pats for x in glob.glob(p)):
            m = re.search(r"_pH([\d.]+)_r(\d+)$", d) or re.search(r"()_r(\d+)$", d)
            ph, rep = float(m.group(1) or 3.44), int(m.group(2))
            parsed = A.parse_run(d, "afed")
            if parsed is None:
                continue
            ke, l, _ = parsed
            dt = ke[-1][0] / max(1, len(l) - 1)
            lam.setdefault(ph, {})[rep] = np.asarray(l[int(round(equil * 1000 / dt)):], float)
        print(f"== {label}: n = T_lambda/T = {n:.2f}")
        print(f"{'pH':>5s}  " + "  ".join(f"{k:>30s}" for k in NAMES) + "   (pooled; replicas)")
        pooled, reps = {}, {}
        for ph in sorted(lam):
            pooled[ph] = RW.estimates(np.concatenate(list(lam[ph].values())), n)
            reps[ph] = {r: RW.estimates(v, n) for r, v in lam[ph].items()}
            print(f"{ph:5.2f}  " + "  ".join(f"{pooled[ph][k]:5.2f} ({' '.join(f'{reps[ph][r][k]:.2f}' for r in sorted(reps[ph]))})".rjust(30)
                                           for k in range(3)))
        for k, name in enumerate(NAMES):
            pka, hn = hill({ph: pooled[ph][k] for ph in pooled})
            per = [hill({ph: reps[ph][r][k] for ph in reps if r in reps[ph]})[0]
                   for r in sorted({r for ph in reps for r in reps[ph]})]
            print(f"{name:10s} pooled pKa {pka:.2f}  Hill n {hn:.2f}   replica pKa {', '.join(f'{x:.2f}' for x in per)}  "
                  f"(mean {np.mean(per):.2f}, SE {np.std(per, ddof=1) / np.sqrt(len(per)):.2f})")
        print()


if __name__ == "__main__":
    main()
