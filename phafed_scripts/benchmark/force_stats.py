#!/usr/bin/env python3
"""Environment force on the Asp titration lambda, from "DUDL" lines (esv.force.log.frequency).

Each DUDL line: count, then per ESV: lambda, total dU/dlambda, bias dU/dlambda (kcal/mol). The
environment part (protein + solvent: vdW + permanent + induced electrostatics) is total - bias.

Fixed-lambda runs (diag_fix*): mean and spread of the environment dU/dlambda, its autocorrelation
time tau, and the friction it implies on theta by fluctuation-dissipation,
    gamma_env = <dF_theta^2> * tau / (m * kT_bath)      with F_theta = -dU/dlambda * sin(2 theta),
for masses 5 (CpHMD), 750 and 7500 (pH-AFED). Compare with the Langevin friction we add (0.5-5/ps):
if gamma_env is large, the environment itself makes lambda diffusive whatever thermostat we use.
(The Kubo estimate assumes the environment stays near equilibrium; it is an order-of-magnitude
number, not a precise friction.)

Moving-lambda runs (diag_nhc_*, diag_m*): mean environment dU/dlambda in lambda bins, separately
for lambda moving up and down. If the solvent lags behind lambda, the force at the same lambda
depends on the direction of motion (a drag), and the up/down difference is that drag.
Usage: python3 -I force_stats.py <equil_ps> <run dirs...>"""
import math
import os
import sys

import numpy as np

KB = 0.0019872041   # kcal/mol/K
C = 418.4           # kcal/mol -> g/mol*A^2/ps^2
DT_PS = 0.010       # one DUDL line per 10 steps of 1 fs


def read(rundir):
    """Concatenate DUDL lines over resume attempts, keeping each attempt up to its last restart."""
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import analyze_phafed_test as A
    rows = []
    parts = sorted(p for p in os.listdir(rundir) if ".part" in p and p.endswith(".out"))
    for p in parts:
        path = os.path.join(rundir, p)
        done = A.last_restart_step(path)
        cur = []
        with open(path) as f:
            for line in f:
                if line.startswith("DUDL "):
                    v = line.split()
                    cur.append([float(x) for x in v[2:]])
        keep = len(cur) if done <= 0 else min(len(cur), done // 10)
        rows += cur[:keep]
    return np.array(rows)


def acf_time(x, max_lag_ps=20.0):
    """Integrated autocorrelation time (ps), integrating C(t)/C(0) up to its first zero."""
    x = x - x.mean()
    n = len(x)
    f = np.fft.rfft(x, 2 * n)
    c = np.fft.irfft(f * np.conj(f))[:n] / np.arange(n, 0, -1)
    c /= c[0]
    m = min(n - 1, int(max_lag_ps / DT_PS))
    tau = 0.0
    for k in range(1, m):
        if c[k] <= 0:
            break
        tau += c[k] * DT_PS
    return tau + 0.5 * DT_PS, c


def fixed(d, data):
    lam, tot, bias = data[:, 0], data[:, 1], data[:, 2]
    env = tot - bias
    l0 = float(np.median(lam))
    theta = math.asin(math.sqrt(l0))
    s2 = math.sin(2 * theta)
    tau, c = acf_time(env)
    var = env.var()
    print(f"\n{os.path.basename(d)}: lambda = {l0:.3f}, {len(env) * DT_PS:.0f} ps")
    print(f"  environment dU/dlambda: mean {env.mean():8.2f}  std {env.std():6.2f} kcal/mol;"
          f"  bias dU/dlambda {bias.mean():7.2f}")
    print(f"  autocorrelation: C(0.05 ps) {c[5]:.2f}  C(0.5 ps) {c[50]:.2f}  C(2 ps) {c[200]:.2f};"
          f"  integrated tau {tau:.3f} ps")
    for m in (5, 750, 7500):
        g = C * var * s2 * s2 * tau / (m * KB * 298.0)
        print(f"  implied environment friction on theta, mass {m:5d}: {g:9.2f} /ps")


def moving(d, data):
    lam, tot, bias = data[:, 0], data[:, 1], data[:, 2]
    env = tot - bias
    v = np.gradient(lam)
    bins = np.linspace(0, 1, 11)
    print(f"\n{os.path.basename(d)}: moving lambda, {len(env) * DT_PS:.0f} ps")
    print("  lambda bin    n_up   env dU/dl up   n_down  env dU/dl down   up - down")
    for a, b in zip(bins[:-1], bins[1:]):
        sel = (lam >= a) & (lam < b)
        up, dn = sel & (v > 0), sel & (v < 0)
        if up.sum() < 20 or dn.sum() < 20:
            continue
        mu, md = env[up].mean(), env[dn].mean()
        print(f"  {a:.1f}-{b:.1f}   {up.sum():7d}   {mu:11.2f}   {dn.sum():7d}   {md:13.2f}   {mu - md:9.2f}")
    tau, _ = acf_time(env)
    print(f"  environment dU/dlambda std {env.std():.2f} kcal/mol, integrated tau {tau:.3f} ps")


if __name__ == "__main__":
    equil = float(sys.argv[1])
    for d in sys.argv[2:]:
        data = read(d)
        if len(data) == 0:
            print(f"\n{d}: no DUDL lines")
            continue
        data = data[int(equil / DT_PS):]
        (fixed if "fix" in os.path.basename(d.rstrip("/")) else moving)(d, data)
