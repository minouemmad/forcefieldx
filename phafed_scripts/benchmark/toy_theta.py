#!/usr/bin/env python3
"""1-D toy: titration coordinate alone, only the FFX discretizer bias U = -4*mag*(lam-0.5)^2
(barrier = mag at lam = 0.5; pH = pKa, so no pH tilt). No protein, no water.
  theta model : lam = sin^2(theta), dynamics in theta (FFX AMOEBA CpHMD)
  linear model: dynamics in lam itself with reflecting walls at 0 and 1 (GROMACS-style)
FFX units: theta/lam treated as Angstrom, mass in amu, accel = -418.4 * dU/dx / m (A/ps^2).
Langevin BAOAB, dt = 1 fs. Crossings counted with the same 0.2/0.8 hysteresis as the analysis."""
import numpy as np
C = 418.4; KB = 0.0019872041
def run(model, mass, fric, T, mag=2.39, nw=400, ps=200, dt=0.001, seed=1):
    rng = np.random.default_rng(seed)
    kt = KB * T
    x = np.where(rng.random(nw) < 0.5, 0.2, np.pi / 2 - 0.2) if model == "theta" else rng.random(nw) * 0.2
    v = rng.normal(0, np.sqrt(C * kt / mass), nw)
    def force(x):
        if model == "theta":
            lam = np.sin(x) ** 2
            return 8 * mag * (lam - 0.5) * np.sin(2 * x)   # -dU/dtheta
        return 8 * mag * (x - 0.5)                           # -dU/dlam
    c1 = np.exp(-fric * dt); c2 = np.sqrt((1 - c1 ** 2) * C * kt / mass)
    lamf = (lambda x: np.sin(x) ** 2) if model == "theta" else (lambda x: x)
    state = np.where(lamf(x) > 0.5, 1, 0); cross = np.zeros(nw, int); mid = 0; n = 0
    f = force(x)
    for _ in range(int(ps / dt)):
        v += 0.5 * dt * C * f / mass
        x += 0.5 * dt * v
        v = c1 * v + c2 * rng.normal(size=nw)
        x += 0.5 * dt * v
        if model == "linear":  # reflecting walls
            lo = x < 0; x[lo] = -x[lo]; v[lo] = -v[lo]
            hi = x > 1; x[hi] = 2 - x[hi]; v[hi] = -v[hi]
        f = force(x)
        v += 0.5 * dt * C * f / mass
        lam = lamf(x)
        new = np.where(lam > 0.8, 1, np.where(lam < 0.2, 0, state))
        cross += new != state; state = new
        mid += np.count_nonzero((lam >= 0.2) & (lam <= 0.8)); n += nw
    return cross.mean() / ps * 1000, mid / n
print(f"{'model':7s} {'mass':>6s} {'fric':>5s} {'T':>5s}   crossings/ns   mid-lambda fraction")
for model in ("theta", "linear"):
    for mass, fric, T in ((5, 0.5, 298), (750, 5, 750), (750, 5, 298), (7500, 5, 750)):
        r, m = run(model, mass, fric, T)
        print(f"{model:7s} {mass:6d} {fric:5.1f} {T:5d}   {r:12.0f}   {m:8.3f}")
