#!/usr/bin/env python3
"""Effective (configurational) temperature of the titration lambda, from the DUDL force logs.

If theta samples P(theta) ~ exp(-A(theta)/kT_eff) and the logged force is the mean force at each
theta (adiabatic limit), then <dU/dtheta>|theta = -kT_eff * d ln P(theta)/dtheta. Regressing the
binned mean force on -d ln P/dtheta (through the origin, weighted by counts) gives kT_eff: the
temperature the lambda *distribution* reflects, which can differ from the kinetic temperature
(T_lambda from the Nose-Hoover chain) when lambda is not decoupled from the solvent.
Theta = asin(sqrt(lambda)); dU/dtheta = dU/dlambda * sin(2 theta), total including the biases.
Reported for all theta and separately for the deprotonated (lambda < 0.5) and protonated
(lambda > 0.5) halves. Error: spread over 4 contiguous blocks / 2.
Validated on the 1-D toy (equilibrated: 1439 K for 1500 K, 295 K for 298 K). Needs an
equilibrated lambda histogram: a single replica stuck in one state gives meaningless low values.
Usage: python3 -I config_temp.py <equil_ps> <run dirs...>"""
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from force_stats import read, DT_PS

KB = 0.0019872041
NB = 30
MIN_N = 200


def t_eff(lam, dudl, half=None):
    th = np.arcsin(np.sqrt(np.clip(lam, 0, 1)))
    f = dudl * np.sin(2 * th)
    edges = np.linspace(0, math.pi / 2, NB + 1)
    h = edges[1] - edges[0]
    idx = np.minimum((th / h).astype(int), NB - 1)
    n = np.bincount(idx, minlength=NB).astype(float)
    fs = np.bincount(idx, weights=f, minlength=NB)
    num = den = 0.0
    for b in range(NB - 1):
        if n[b] < MIN_N or n[b + 1] < MIN_N:
            continue
        lam_mid = math.sin(edges[b + 1]) ** 2
        if half == "dep" and lam_mid >= 0.5 or half == "pro" and lam_mid < 0.5:
            continue
        g = -(math.log(n[b + 1]) - math.log(n[b])) / h          # -d lnP/dtheta at the shared edge
        fm = 0.5 * (fs[b] / n[b] + fs[b + 1] / n[b + 1])        # mean force at the shared edge
        w = min(n[b], n[b + 1])
        num += w * fm * g
        den += w * g * g
    return num / den / KB if den > 0 else float("nan")


def main():
    equil = float(sys.argv[1])
    print(f"{'run':44s} {'ps':>5s} {'T_eff all':>12s} {'lambda<0.5':>12s} {'lambda>0.5':>12s}")
    pooled = {k: [] for k in ("all", "dep", "pro")}
    alldata = []
    for d in sys.argv[2:]:
        data = read(d)
        if len(data) == 0:
            continue
        data = data[int(equil / DT_PS):]
        alldata.append(data)
        lam, dudl = data[:, 0], data[:, 1]
        cols = []
        for half in (None, "dep", "pro"):
            full = t_eff(lam, dudl, half)
            blocks = [t_eff(b[:, 0], b[:, 1], half) for b in np.array_split(data, 4)]
            err = np.nanstd(blocks, ddof=1) / 2
            cols.append(f"{full:6.0f} ± {err:4.0f}")
            pooled["all" if half is None else half].append(full)
        print(f"{os.path.basename(d.rstrip('/')):44s} {len(data) * DT_PS:5.0f} " + " ".join(f"{c:>12s}" for c in cols))
    if len(alldata) > 1:
        cat = np.concatenate(alldata)
        print("pooled histogram over runs: " + "  ".join(
            f"{k} {t_eff(cat[:, 0], cat[:, 1], h):.0f} K" for k, h in (("all", None), ("lambda<0.5", "dep"), ("lambda>0.5", "pro"))))
    for k, v in pooled.items():
        v = [x for x in v if np.isfinite(x)]
        if v:
            print(f"mean over runs ({k}): {np.mean(v):.0f} K  (SD {np.std(v):.0f})")


if __name__ == "__main__":
    main()
