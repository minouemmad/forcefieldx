#!/usr/bin/env python3
"""Effective lambda temperature from fixed-lambda free energies vs hot-lambda populations.

The fixed-lambda runs (diag_fix0.15/0.5/0.85, pH 3.44, lambda frozen, 298 K) give the equilibrium
mean force <dU/dlambda> (total, all biases included) at three lambdas; the trapezoid rule gives
A(0.5) - A(0.15) and A(0.5) - A(0.85). In the adiabatic limit the hot lambda samples
P(theta) ~ exp(-A / k T_eff) (flat measure in theta), so for each side
    T_eff = -dA / (k ln(P(theta_0.5) / P(theta_end)))
with P the pooled theta density of the pH-AFED runs near each lambda. T_eff = T_lambda means
decoupled; lower means lambda's populations are cooler than its thermostat.
Usage: python3 -I teff_tiv.py <equil_ps> <pH-AFED run dirs at pH 3.44...>"""
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from force_stats import read, DT_PS, acf_time

KB = 0.0019872041
FIX = {0.15: "prod/diag_fix0.15", 0.5: "prod/diag_fix0.5", 0.85: "prod/diag_fix0.85"}
HALF_WIDTH = 0.04   # theta window (rad) around each lambda for the density


def mean_force(d, equil):
    x = read(d)[int(equil / DT_PS):, 1]
    tau, _ = acf_time(x)
    n_eff = len(x) * DT_PS / max(2 * tau, DT_PS)
    return x.mean(), x.std() / math.sqrt(n_eff)


def density(theta, th0):
    return np.count_nonzero(np.abs(theta - th0) < HALF_WIDTH) / (len(theta) * 2 * HALF_WIDTH)


def main():
    equil = float(sys.argv[1])
    mf = {l: mean_force(d, equil) for l, d in FIX.items()}
    for l, (m, e) in mf.items():
        print(f"fixed lambda {l:.2f}: <dU/dlambda> = {m:7.2f} ± {e:.2f} kcal/mol")
    dA = {0.15: (0.5 - 0.15) * 0.5 * (mf[0.15][0] + mf[0.5][0]),
          0.85: (0.5 - 0.85) * 0.5 * (mf[0.85][0] + mf[0.5][0])}
    dA_err = {0.15: 0.35 * 0.5 * math.hypot(mf[0.15][1], mf[0.5][1]),
              0.85: 0.35 * 0.5 * math.hypot(mf[0.85][1], mf[0.5][1])}
    lam = np.concatenate([read(d)[int(equil / DT_PS):, 0] for d in sys.argv[2:]])
    theta = np.arcsin(np.sqrt(np.clip(lam, 0, 1)))
    p_mid = density(theta, math.asin(math.sqrt(0.5)))
    print(f"pooled hot-lambda samples: {len(lam)} ({len(lam) * DT_PS:.0f} ps)")
    for end, side in ((0.15, "deprotonated side (0.15 vs 0.5)"), (0.85, "protonated side (0.85 vs 0.5)")):
        p_end = density(theta, math.asin(math.sqrt(end)))
        r = math.log(p_mid / p_end)
        t = -dA[end] / (KB * r) if r != 0 else float("nan")
        lo = -(dA[end] - dA_err[end]) / (KB * r)
        hi = -(dA[end] + dA_err[end]) / (KB * r)
        print(f"{side}: A(0.5)-A(end) = {dA[end]:5.2f} ± {dA_err[end]:.2f} kcal/mol, "
              f"ln P(0.5)/P(end) = {r:6.3f}  ->  T_eff = {t:6.0f} K  (range {min(lo, hi):.0f}–{max(lo, hi):.0f} K); "
              f"298 K would give ln ratio {-dA[end] / (KB * 298):.2f}, 1500 K {-dA[end] / (KB * 1500):.2f}")


if __name__ == "__main__":
    main()
