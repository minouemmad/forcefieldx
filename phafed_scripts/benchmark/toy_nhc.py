#!/usr/bin/env python3
"""1-D toy check of the lambda Nose-Hoover chain added to FFX (MolecularDynamics.lambdaNHCHalfStep).

theta coordinate, lam = sin^2(theta), only the discretizer bias U = -4*mag*(lam-0.5)^2 (no protein,
so this tests the thermostat itself, not the environment coupling). Compares Langevin (BAOAB) and
NHC (chain 4, Q = kT*tau^2, 4 MTS x 3 Suzuki-Yoshida, dt/2 before and after velocity Verlet):
  - kinetic temperature should equal T,
  - fraction of time at mid lambda (0.2-0.8) should match the exact Boltzmann value,
  - crossings/ns with the same 0.2/0.8 hysteresis as the analysis.
Units as FFX: theta in "Angstrom", mass amu, accel = -418.4*dU/dtheta/m."""
import numpy as np

C = 418.4
KB = 0.0019872041          # kcal/mol/K
KBG = KB * C               # g/mol*A^2/ps^2/K (FFX Constants.kB)
W = (1.351207191959657, -1.702414383919315, 1.351207191959657)


def force(x, mag):
    lam = np.sin(x) ** 2
    return 8 * mag * (lam - 0.5) * np.sin(2 * x)


def exact_mid(mag, T):
    th = np.linspace(0, np.pi, 200001)
    lam = np.sin(th) ** 2
    p = np.exp(4 * mag * (lam - 0.5) ** 2 / (KB * T))
    return p[(lam >= 0.2) & (lam <= 0.8)].sum() / p.sum()


def nhc_half(v, xi, m, kT, Q, dt):
    for _ in range(4):
        for wk in W:
            h = 0.5 * wk * dt / 4
            h2, h4 = 0.5 * h, 0.25 * h
            xi[3] += h2 * (Q * xi[2] ** 2 - kT) / Q
            for k in (2, 1, 0):
                s = np.exp(-h4 * xi[k + 1])
                g = (m * v * v - kT) / Q if k == 0 else (Q * xi[k - 1] ** 2 - kT) / Q
                xi[k] = (xi[k] * s + h2 * g) * s
            v = v * np.exp(-h * xi[0])
            for k in (0, 1, 2):
                s = np.exp(-h4 * xi[k + 1])
                g = (m * v * v - kT) / Q if k == 0 else (Q * xi[k - 1] ** 2 - kT) / Q
                xi[k] = (xi[k] * s + h2 * g) * s
            xi[3] += h2 * (Q * xi[2] ** 2 - kT) / Q
    return v


def run(kind, mass, param, T, mag=2.39, nw=200, ps=200, dt=0.001, seed=1):
    rng = np.random.default_rng(seed)
    kT = KBG * T
    x = np.where(rng.random(nw) < 0.5, 0.2, np.pi / 2 - 0.2)
    v = rng.normal(0, np.sqrt(kT / mass), nw)
    xi = np.zeros((4, nw))
    Q = kT * param ** 2
    c1 = np.exp(-param * dt)
    c2 = np.sqrt((1 - c1 ** 2) * kT / mass)
    state = (np.sin(x) ** 2 > 0.5).astype(int)
    cross = np.zeros(nw, int)
    mid = n = 0
    ke = 0.0
    f = force(x, mag)
    for _ in range(int(ps / dt)):
        if kind == "nhc":
            v = nhc_half(v, xi, mass, kT, Q, dt)
            v += 0.5 * dt * C * f / mass
            x += dt * v
            f = force(x, mag)
            v += 0.5 * dt * C * f / mass
            v = nhc_half(v, xi, mass, kT, Q, dt)
        else:
            v += 0.5 * dt * C * f / mass
            x += 0.5 * dt * v
            v = c1 * v + c2 * rng.normal(size=nw)
            x += 0.5 * dt * v
            f = force(x, mag)
            v += 0.5 * dt * C * f / mass
        lam = np.sin(x) ** 2
        new = np.where(lam > 0.8, 1, np.where(lam < 0.2, 0, state))
        cross += new != state
        state = new
        mid += np.count_nonzero((lam >= 0.2) & (lam <= 0.8))
        n += nw
        ke += np.mean(mass * v * v)
    steps = int(ps / dt)
    return cross.mean() / ps * 1000, mid / n, ke / steps / KBG


if __name__ == "__main__":
    print(f"exact mid-lambda fraction at 750 K: {exact_mid(2.39, 750):.3f}")
    print(f"{'thermostat':10s} {'mass':>6s} {'fric/tau':>8s}   T_kin (K)   crossings/ns   mid fraction")
    for kind, mass, p in (("langevin", 750, 5.0), ("nhc", 750, 0.5),
                          ("langevin", 7500, 5.0), ("nhc", 7500, 0.5), ("nhc", 7500, 0.1)):
        r, m, t = run(kind, mass, p, 750)
        print(f"{kind:10s} {mass:6d} {p:8.2f}   {t:9.0f}   {r:12.1f}   {m:8.3f}")
