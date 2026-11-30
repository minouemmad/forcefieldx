#!/usr/bin/env python3
"""Per-window pKa: a self-consistency test of the "no reweighting needed" assumption for pH-AFED.

Each pH window gives its own pKa estimate from its pooled raw fraction f:
    pKa_w = pH + log10((1 - f) / f) / n0
with n0 = T / T_lambda for pH-AFED (adiabatic prediction; T_lambda = measured median lambda
temperature of the method) and n0 = 1 for CpHMD. If lambda is adiabatically decoupled, all windows
of a method agree. A trend with pH means the hot-lambda curve is not a uniformly flattened HH curve.
Windows with f within 0.02 of 0 or 1 only bound the pKa (open markers). Errors: bootstrap over
replicas. Uses runs.json (extract.py).
Usage: python3 -I per_window.py runs.json <outdir> [max_ps=1000]"""
import json
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

T_PHYS, REF_PKA, EXP_PKA = 298.0, 3.99, 3.9   # reference: pooled CpHMD repex (repex_ref.py)
COLORS = {"CpHMD CPU": "#3D5A80", "pH-AFED CPU": "#C8553D", "pH-AFED GPU": "#2A9D8F", "CpHMD GPU": "#7B5E7B",
          "pH-AFED CPU m300k": "#E9A23B", "pH-AFED CPU taut298": "#8A6FB0",
          "pH-AFED scan 750 K": "#F2C14E", "pH-AFED scan 1000 K": "#E07A3F", "pH-AFED scan 1500 K": "#B83A3A",
          "pH-AFED scan 2500 K": "#5C1F3F"}
METHODS = ["CpHMD CPU", "pH-AFED CPU", "pH-AFED GPU", "pH-AFED CPU m300k", "pH-AFED CPU taut298"]
CUTS = {"c01": (2, 3, "λ ≤ 0.1 / ≥ 0.9"), "c02": (0, 1, "λ < 0.2 / > 0.8")}
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 12, "axes.spines.top": False,
                     "axes.spines.right": False, "savefig.dpi": 200})


def window_counts(runs, max_ps, cd, cp):
    out = {}
    for r in runs:
        b = np.array(r["blocks"][:int(max_ps / 10)])
        out.setdefault(r["pH"], []).append((b[:, cd].sum(), b[:, cp].sum()))
    return out


def pka_w(ph, d, p, n0):
    f = d / max(1, d + p)
    fc = min(max(f, 1e-3), 1 - 1e-3)
    return ph + np.log10((1 - fc) / fc) / n0, f


def main():
    runs = json.load(open(sys.argv[1]))
    outdir = sys.argv[2]
    max_ps = float(sys.argv[3]) if len(sys.argv) > 3 else 1000.0
    rng = np.random.default_rng(3)
    groups = {}
    for r in runs:
        if r["lambda_ps"] >= 200:   # same minimum as make_figures.py
            groups.setdefault(r["method"], []).append(r)
    result = {}
    for key, (cd, cp, label) in CUTS.items():
        fig, ax = plt.subplots(figsize=(8.0, 4.6))
        result[key] = {}
        for k, m in enumerate(m for m in METHODS if m in groups):
            tl = float(np.median([r["T_lambda"] for r in groups[m] if r["lambda_ps"] > 50]))
            n0 = T_PHYS / tl if m.startswith("pH-AFED") else 1.0
            wc = window_counts(groups[m], max_ps, cd, cp)
            rows = []
            for ph in sorted(wc):
                v = wc[ph]
                est, f = pka_w(ph, sum(d for d, _ in v), sum(p for _, p in v), n0)
                boot = []
                for _ in range(1000):
                    pick = [v[i] for i in rng.integers(0, len(v), len(v))]
                    boot.append(pka_w(ph, sum(d for d, _ in pick), sum(p for _, p in pick), n0)[0])
                bound = f < 0.02 or f > 0.98
                rows.append(dict(pH=ph, f=f, pKa=est, se=float(np.std(boot)), bound=bound, n_rep=len(v)))
            result[key][m] = dict(n0=n0, T_lambda=tl, windows=rows)
            x = np.array([w["pH"] for w in rows]) + (k - 2) * 0.06
            for xi, w in zip(x, rows):
                ax.errorbar(xi, w["pKa"], yerr=0 if w["bound"] else w["se"], fmt="o", ms=7, capsize=3,
                            color=COLORS[m], mfc="white" if w["bound"] else COLORS[m], lw=1.2)
            ax.plot([], [], "o", color=COLORS[m], label=f"{m}  (n₀ = {n0:.2f})")
        ax.axhspan(REF_PKA - 0.1, REF_PKA + 0.1, color="0.88", lw=0)
        ax.axhline(REF_PKA, color="0.3", lw=1, label="CpHMD repex (3.99)")
        ax.axhline(EXP_PKA, color="0.3", lw=1, ls="--", label="Experiment")
        ax.set_ylim(0.5, 6.5)
        ax.set_xlabel("Window pH")
        ax.set_ylabel("pKa implied by this window")
        ax.set_title(f"Per-window pKa ({label}); open markers: bound only", fontsize=12)
        ax.legend(frameon=False, fontsize=9.5, loc="lower left", ncol=2)
        fig.tight_layout()
        fig.savefig(os.path.join(outdir, f"per_window_{key}.png"))
        plt.close(fig)
    json.dump(result, open(os.path.join(outdir, "per_window.json"), "w"), indent=1, default=float)
    for key in result:
        print(f"== {CUTS[key][2]}")
        for m, v in result[key].items():
            s = "  ".join(f"pH {w['pH']:.2f}: {w['pKa']:5.2f}±{w['se']:.2f}{'*' if w['bound'] else ''} (f {w['f']:.2f})"
                          for w in v["windows"])
            print(f"{m:12s} n0 {v['n0']:.3f}  {s}")


if __name__ == "__main__":
    main()
