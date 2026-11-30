#!/usr/bin/env python3
"""Deprotonated fraction at the physical temperature from the mean force on lambda (TI-style).

The hot-lambda histogram estimate needs P(theta)^(T_lambda/T), which magnifies its noise ~n-fold.
Here instead: in the adiabatic limit the environment (at the physical T) relaxes around each lambda,
so the conditional mean of dU/dtheta at fixed (theta_titr, theta_taut) is the gradient of the
physical free energy surface A(theta_titr, theta_taut), whatever T_lambda is. We
  1. bin the logged forces on a 2-D theta grid (theta is the dynamical coordinate: flat measure;
     dU/dtheta = dU/dlambda * sin(2 theta)), both ESVs because the tautomer lambda is hot too,
  2. integrate the binned gradient to A by least squares,
  3. Boltzmann-weight A at T and sum lambda_titr < 0.2 vs > 0.8 (FFX: lambda = 1 protonated),
     the same edge definition as the CpHMD raw fraction.
A includes the full bias (discretizer, pH, model pKa), as CpHMD samples it, so no term is removed.
The solvent drag measured earlier is odd in the direction of motion; at equilibrium a bin holds
equal up and down samples, so it cancels in the bin mean to first order.
Error bars: spread over 4 contiguous blocks / sqrt(4).
Usage: python3 -I mean_force.py <equil_ps> <T_phys> <run dirs...>"""
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from force_stats import read, DT_PS

KB = 0.0019872041
NB = 12          # theta bins per ESV
MIN_N = 20       # samples needed for a bin's mean force to be used


def fraction(data, T):
    l1, g1, l2, g2 = data[:, 0], data[:, 1], data[:, 3], data[:, 4]
    t1 = np.arcsin(np.sqrt(np.clip(l1, 0, 1)))
    t2 = np.arcsin(np.sqrt(np.clip(l2, 0, 1)))
    f1 = g1 * np.sin(2 * t1)
    f2 = g2 * np.sin(2 * t2)
    h = (math.pi / 2) / NB
    i = np.minimum((t1 / h).astype(int), NB - 1)
    j = np.minimum((t2 / h).astype(int), NB - 1)
    n = np.zeros((NB, NB))
    s1 = np.zeros((NB, NB))
    s2 = np.zeros((NB, NB))
    np.add.at(n, (i, j), 1)
    np.add.at(s1, (i, j), f1)
    np.add.at(s2, (i, j), f2)
    ok = n >= MIN_N
    m1 = np.where(ok, s1 / np.maximum(n, 1), 0)
    m2 = np.where(ok, s2 / np.maximum(n, 1), 0)
    # least squares: A[a+1,b]-A[a,b] = h*(m1[a,b]+m1[a+1,b])/2, same along b; anchor one cell
    idx = -np.ones((NB, NB), int)
    idx[ok] = np.arange(ok.sum())
    rows, rhs = [], []
    for a in range(NB):
        for b in range(NB):
            if not ok[a, b]:
                continue
            if a + 1 < NB and ok[a + 1, b]:
                rows.append((idx[a + 1, b], idx[a, b]))
                rhs.append(h * 0.5 * (m1[a, b] + m1[a + 1, b]))
            if b + 1 < NB and ok[a, b + 1]:
                rows.append((idx[a, b + 1], idx[a, b]))
                rhs.append(h * 0.5 * (m2[a, b] + m2[a, b + 1]))
    M = np.zeros((len(rows) + 1, ok.sum()))
    for r, (p, q) in enumerate(rows):
        M[r, p], M[r, q] = 1, -1
    M[-1, 0] = 1
    A = np.linalg.lstsq(M, np.array(rhs + [0.0]), rcond=None)[0]
    Agrid = np.full((NB, NB), np.nan)
    Agrid[ok] = A
    lam1 = np.sin((np.arange(NB) + 0.5) * h) ** 2
    w = np.where(ok, np.exp(-(np.nan_to_num(Agrid) - np.nanmin(Agrid)) / (KB * T)), 0)
    dep = w[lam1 < 0.2].sum()
    pro = w[lam1 > 0.8].sum()
    covered = ok.sum() / ok.size
    return dep / max(dep + pro, 1e-300), covered


def main():
    equil, T = float(sys.argv[1]), float(sys.argv[2])
    print(f"{'run':40s} {'ps':>6s}  {'mean-force fraction':>20s}  grid covered")
    allf = []
    for d in sys.argv[2 + 1:]:
        data = read(d)
        if len(data) == 0 or data.shape[1] < 6:
            print(f"{os.path.basename(d.rstrip('/')):40s} no DUDL lines")
            continue
        data = data[int(equil / DT_PS):]
        f, cov = fraction(data, T)
        blocks = [fraction(b, T)[0] for b in np.array_split(data, 4)]
        err = np.std(blocks, ddof=1) / 2
        allf.append(f)
        print(f"{os.path.basename(d.rstrip('/')):40s} {len(data) * DT_PS:6.0f}  "
              f"{f:12.2f} +/- {err:4.2f}  {cov:8.2f}")
    if len(allf) > 1:
        print(f"replica mean {np.mean(allf):.2f}, spread (SD) {np.std(allf, ddof=1):.2f}")


if __name__ == "__main__":
    main()
