#!/usr/bin/env python3
"""Lambda statistics for GPU-alternation pH-AFED runs (afed_gpu.out from gpu_test.job).

Titration lambda is printed every 10 steps during the CPU segments only ("Titration Lambdas:"),
so one sample = 0.01 ps of lambda time; the GPU segments (lambda frozen) add no samples.
Per run: cycles done, lambda temperature (from KE_esv, 2 ESVs), raw deprotonated fraction
(lambda < 0.2 vs > 0.8; FFX lambda = 1 protonated), transitions (0.2/0.8 hysteresis) per ns of
lambda time. With <T_lambda> it also fits pKa across pH (fixed Hill slope T/T_lambda) from the
per-run raw fractions, as titration.py does for the CPU runs.
Usage: python3 -I gpu_stats.py <run dirs...>"""
import os
import re
import sys

import numpy as np

KB = 0.0019872041


def stats(path):
    lam, ke, cycles = [], [], 0
    with open(path) as f:
        for line in f:
            if line.startswith("  Titration Lambdas:"):
                lam.append(float(line.split(":")[1].split(",")[0]))
            elif line.startswith("STEP "):
                v = line.split()
                if v[1] == "5":
                    cycles += 1
                if "KE_esv=" in v:
                    ke.append(float(v[v.index("KE_esv=") + 1]))
    lam = np.array(lam)
    st, c = None, 0
    for x in lam:
        s = 0 if x < 0.2 else (1 if x > 0.8 else None)
        if s is not None:
            if st is not None and s != st:
                c += 1
            st = s
    d, p = np.count_nonzero(lam < 0.2), np.count_nonzero(lam > 0.8)
    ps = len(lam) * 0.01
    return cycles, np.mean(ke) / KB if ke else float("nan"), d / max(d + p, 1), c, ps


def main():
    rows = []
    print(f"{'run':50s} {'cycles':>6s} {'lam ps':>7s} {'T_lam':>6s} {'raw dep':>7s} {'trans':>5s} {'/ns':>6s}")
    for d in sys.argv[1:]:
        p = os.path.join(d, "afed_gpu.out")
        if not os.path.exists(p):
            continue
        cyc, T, f, c, ps = stats(p)
        m = re.search(r"_pH([0-9.]+)_r", d)
        ph = float(m.group(1)) if m else 3.44
        rows.append((ph, f))
        print(f"{os.path.basename(d.rstrip('/')):50s} {cyc:6d} {ps:7.0f} {T:6.0f} {f:7.2f} {c:5d} "
              f"{c / max(ps, 1e-9) * 1000:6.1f}")
    if len({r[0] for r in rows}) >= 2:
        ph = np.array([r[0] for r in rows])
        f = np.array([r[1] for r in rows])
        h = 298.0 / 1500.0
        pkas = np.linspace(0, 8, 801)
        res = [((1 / (1 + 10 ** (h * (k - ph))) - f) ** 2).sum() for k in pkas]
        print(f"pKa (fixed slope {h:.2f}): {pkas[int(np.argmin(res))]:.2f}   (reference 4.03)")


if __name__ == "__main__":
    main()
