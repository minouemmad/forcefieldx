#!/usr/bin/env python3
"""Deprotonated fraction at the physical temperature from a pH-AFED lambda trajectory, two ways.

In the adiabatic limit the hot theta samples P(theta) ~ exp(-A(theta)/kT_lambda), with A the free
energy at the physical T (theta is the dynamical coordinate, flat measure). The physical
distribution is therefore P(theta)^n, n = T_lambda/T, and populations follow by integrating it.

  ratio^n   : current estimate, (edge-bin population ratio)^n. Exact only if both end basins have
              the same shape; otherwise the basin widths enter raised to the n-th power too.
  density^n : raise the theta histogram density to the n-th power, then integrate lambda<0.2 (deprotonated) vs
              lambda>0.8 (the same edge definition as CpHMD's raw fraction).
Error bars are from 4 contiguous blocks per run (spread of block estimates / sqrt(4)).
Usage: python3 -I reweight.py <equil_ps> <T_phys> <run dirs...>   (T_lambda read from _T<n> in name)"""
import math
import os
import re
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import analyze_phafed_test as A


def estimates(lam, n, nbins=60):
    th = np.arcsin(np.sqrt(np.clip(lam, 0, 1)))
    # FFX: lambda = 1 is protonated, so deprotonated = lambda < 0.2
    hi, lo = np.count_nonzero(lam < 0.2), np.count_nonzero(lam > 0.8)
    raw = hi / max(lo + hi, 1)
    r = hi / max(lo, 1)
    ratio = r ** n / (1 + r ** n)
    h, e = np.histogram(th, bins=nbins, range=(0, math.pi / 2))
    c = 0.5 * (e[1:] + e[:-1])
    lc = np.sin(c) ** 2
    p = (h / h.max()) ** n
    dens = p[lc < 0.2].sum() / max(p[lc > 0.8].sum() + p[lc < 0.2].sum(), 1e-300)
    return raw, ratio, dens


def main():
    equil, T = float(sys.argv[1]), float(sys.argv[2])
    print(f"{'run':40s} {'ps':>6s}  {'raw':>12s}  {'ratio^n':>12s}  {'density^n':>12s}")
    for d in sys.argv[3:]:
        base = os.path.basename(d.rstrip("/"))
        m = re.search(r"_T(\d+)", base)
        Tl = float(m.group(1)) if m else 750.0
        n = Tl / T
        parsed = A.parse_run(os.path.relpath(d, A.HERE), "afed")
        if parsed is None:
            continue
        ke, lam, _ = parsed
        total = ke[-1][0]
        dt = total / max(1, len(lam) - 1)
        lam = np.asarray(lam[int(round(equil * 1000 / dt)):], float)   # dt in fs
        full = estimates(lam, n)
        blocks = np.array([estimates(b, n) for b in np.array_split(lam, 4)])
        err = blocks.std(axis=0, ddof=1) / 2
        cols = "  ".join(f"{v:5.2f}+/-{s:4.2f}" for v, s in zip(full, err))
        print(f"{base:40s} {len(lam) * dt / 1000:6.0f}  {cols}")


if __name__ == "__main__":
    main()
