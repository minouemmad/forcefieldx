#!/usr/bin/env python3
"""pKa from raw deprotonated fractions across pH (Henderson-Hasselbalch with a Hill slope).

For each run: raw deprotonated fraction f = n(lambda<0.2) / (n(lambda<0.2) + n(lambda>0.8))
(FFX: lambda = 1 is protonated), after discarding <equil_ps> and keeping at most <max_ps>.
Per method, fit  f(pH) = 1 / (1 + 10^(h (pKa - pH)))  to the per-run fractions (least squares in f):
  - free fit: pKa and Hill slope h. For pH-AFED in the adiabatic limit the hot titration curve has
    the physical midpoint and a slope h = T/T_lambda (~0.2 at 1500 K), so the pKa needs no
    reweighting; the fitted h tests that. CpHMD should give h ~ 1.
  - fixed-slope fit: h = T/T_lambda for pH-AFED, 1 for CpHMD (one parameter, more stable).
Errors: bootstrap over replicas within each pH (1000 resamples).
Usage: python3 -I titration.py <equil_ps> <max_ps> [T_lambda=1500]"""
import glob
import os
import re
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import analyze_phafed_test as A

HERE = os.path.dirname(os.path.abspath(__file__))
T_PHYS = 298.0
GROUPS = {
    "pH-AFED 1500K": ("afed", "prod/afed_nhc_m150000_T1500_t0.5_b2.4_pH*_r*",
                      "prod/afed_nhc_m150000_T1500_t0.5_b2.4_r[0-9]"),
    "CpHMD": ("cphmd", "prod/cphmd_b2.4_pH*_r*", "prod/cphmd_b2.4_r[0-9]"),
}


def run_fraction(d, mode, equil, max_ps):
    parsed = A.parse_run(os.path.relpath(d, A.HERE), mode)
    if parsed is None:
        return None
    ke, lam, _ = parsed
    dt = ke[-1][0] / max(1, len(lam) - 1) / 1000.0   # ps per frame
    lam = np.asarray(lam, float)[int(round(equil / dt)):]
    lam = lam[:int(round(max_ps / dt))]
    dep, pro = np.count_nonzero(lam < 0.2), np.count_nonzero(lam > 0.8)
    if dep + pro == 0:
        return None
    return dep / (dep + pro), len(lam) * dt


def hh(ph, pka, h):
    return 1.0 / (1.0 + 10.0 ** (h * (pka - ph)))


def fit(ph, f, h_fixed=None):
    pkas = np.linspace(0.0, 8.0, 801)
    hs = np.array([h_fixed]) if h_fixed else np.linspace(0.05, 2.0, 196)
    P, H = np.meshgrid(pkas, hs, indexing="ij")
    res = ((hh(ph[None, None, :], P[..., None], H[..., None]) - f[None, None, :]) ** 2).sum(-1)
    i, j = np.unravel_index(np.argmin(res), res.shape)
    return pkas[i], hs[j]


def main():
    equil, max_ps = float(sys.argv[1]), float(sys.argv[2])
    t_lam = float(sys.argv[3]) if len(sys.argv) > 3 else 1500.0
    rng = np.random.default_rng(7)
    for name, (mode, pat, mid) in GROUPS.items():
        dirs = sorted(glob.glob(os.path.join(HERE, pat))) + sorted(glob.glob(os.path.join(HERE, mid)))
        data = {}
        for d in dirs:
            m = re.search(r"_pH([0-9.]+)_r", d)
            ph = float(m.group(1)) if m else 3.44
            r = run_fraction(d, mode, equil, max_ps)
            if r is not None:
                data.setdefault(ph, []).append(r)
        print(f"\n{name}  (equil {equil:.0f} ps, at most {max_ps:.0f} ps per run)")
        for ph in sorted(data):
            fr = ", ".join(f"{f:.2f}" for f, _ in data[ph])
            ps = sum(t for _, t in data[ph])
            print(f"  pH {ph:4.2f}: {len(data[ph])} runs, {ps:6.0f} ps   raw fractions {fr}")
        phs = np.array([ph for ph in sorted(data) for _ in data[ph]])
        fs = np.array([f for ph in sorted(data) for f, _ in data[ph]])
        if len(set(phs)) < 2:
            print("  (need at least 2 pH values to fit)")
            continue
        h0 = T_PHYS / t_lam if mode == "afed" else 1.0
        pka_free, h_free = fit(phs, fs)
        pka_fix, _ = fit(phs, fs, h0)
        boot_free, boot_fix = [], []
        for _ in range(1000):
            bp, bf = [], []
            for ph in sorted(data):
                vals = [f for f, _ in data[ph]]
                pick = rng.integers(0, len(vals), len(vals))
                bp += [ph] * len(vals)
                bf += [vals[k] for k in pick]
            bp, bf = np.array(bp), np.array(bf)
            boot_free.append(fit(bp, bf))
            boot_fix.append(fit(bp, bf, h0)[0])
        bfree = np.array(boot_free)
        print(f"  free fit:   pKa {pka_free:5.2f} +/- {bfree[:, 0].std():4.2f}   "
              f"Hill slope {h_free:4.2f} +/- {bfree[:, 1].std():4.2f}   (expected {h0:.2f})")
        print(f"  fixed h={h0:.2f}: pKa {pka_fix:5.2f} +/- {np.std(boot_fix):4.2f}")
    print("\nReference: CpHMD replica exchange pKa 4.03 (pHAFED/ASP/repex), experiment 3.9")


if __name__ == "__main__":
    main()
