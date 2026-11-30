#!/usr/bin/env python3
"""T_lambda scan (constant lambda speed, mass = 100 * T_lambda; starts from the repex rung structures).

Per temperature, from runs.json (extract.py), runs with >= MIN_PS of lambda time:
  - pKa and Hill n from the pooled edge-bin fractions (lambda <= 0.1 / >= 0.9), bootstrap error over replicas;
  - per-window pKa_w = pH + log10((1 - f)/f) / n0 with n0 = 298 / T_lambda(measured); their SD measures
    how far the curve is from a uniformly flattened copy (0 = no-reweighting assumption holds);
  - replica disagreement: mean |f_r1 - f_r2| over windows;
  - transitions per ns of lambda time and lambda ps run so far.
Writes scan_summary.json and scan.png (panels vs T_lambda) to <outdir>.
Usage: python3 -I scan_summary.py runs.json <outdir> [min_ps=200]"""
import json
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import curve_fit

T_PHYS, REF, REF_SE, EXP = 298.0, 3.99, 0.10, 3.9
TEMPS = (750, 1000, 1500, 2500)
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 12, "axes.spines.top": False,
                     "axes.spines.right": False, "savefig.dpi": 200})


def hh(x, n, pka):
    return 1.0 / (1.0 + 10.0 ** (n * (pka - x)))


def fit(windows):
    ph = np.array(sorted(windows))
    f = np.array([sum(d for d, _ in windows[p]) / max(1, sum(d + q for d, q in windows[p])) for p in ph])
    try:
        (n, pka), _ = curve_fit(hh, ph, f, p0=[0.5, 3.5], bounds=([0, -1], [2, 20]))
        return pka, n
    except (RuntimeError, ValueError):
        return np.nan, np.nan


def main():
    runs = json.load(open(sys.argv[1]))
    outdir = sys.argv[2]
    min_ps = float(sys.argv[3]) if len(sys.argv) > 3 else 200.0
    rng = np.random.default_rng(5)
    out = {}
    for T in TEMPS:
        rs = [r for r in runs if r["method"] == f"pH-AFED scan {T} K"]
        ps = [r["lambda_ps"] for r in rs]
        rec = dict(n_runs=len(rs), lambda_ps_min=min(ps) if ps else 0, lambda_ps_mean=float(np.mean(ps)) if ps else 0)
        use = [r for r in rs if r["lambda_ps"] >= min_ps]
        if len(use) >= 6:
            win = {}
            for r in use:
                b = np.array(r["blocks"])
                win.setdefault(r["pH"], []).append((int(b[:, 2].sum()), int(b[:, 3].sum())))
            f_by = {p: [d / max(1, d + q) for d, q in v] for p, v in win.items()}
            if min(np.mean(v) for v in f_by.values()) < 0.5 < max(np.mean(v) for v in f_by.values()):
                pka, n = fit(win)
                boot = [fit({p: [v[i] for i in rng.integers(0, len(v), len(v))] for p, v in win.items()})[0]
                        for _ in range(300)]
                tl = float(np.median([r["T_lambda"] for r in use]))
                n0 = T_PHYS / tl
                pkw = []
                for p, v in sorted(win.items()):
                    f = sum(d for d, _ in v) / max(1, sum(d + q for d, q in v))
                    if 0.02 < f < 0.98:
                        pkw.append(p + np.log10((1 - f) / f) / n0)
                rep = [abs(a - b) for v in f_by.values() for i, a in enumerate(v) for b in v[i + 1:]]   # all replica pairs
                trans = sum(r["transitions"] for r in use) / sum(r["lambda_ps"] for r in use) * 1000
                rec.update(pKa=float(pka), hill=float(n), se=float(np.nanstd(boot)), n0=n0, T_lambda=tl,
                           pkw=[float(x) for x in pkw], pkw_sd=float(np.std(pkw)) if len(pkw) > 1 else None,
                           rep_diff=float(np.mean(rep)) if rep else None, trans_per_ns=trans)
        out[T] = rec
        print(T, {k: (round(v, 3) if isinstance(v, float) else v) for k, v in rec.items() if k != "pkw"})
    json.dump(out, open(os.path.join(outdir, "scan_summary.json"), "w"), indent=1)

    done = [T for T in TEMPS if "pKa" in out[T]]
    if len(done) < 2:
        print("scan figure skipped: fewer than 2 temperatures with fits")
        return
    fig, ax = plt.subplots(1, 3, figsize=(13.5, 4.0))
    x = np.array(done)
    ax[0].axhspan(REF - REF_SE, REF + REF_SE, color="0.88", lw=0)
    ax[0].axhline(REF, color="0.3", lw=1, label="CpHMD repex")
    ax[0].axhline(EXP, color="0.3", lw=1, ls="--", label="Experiment")
    ax[0].errorbar(x, [out[T]["pKa"] for T in done], yerr=[out[T]["se"] for T in done], fmt="o-", color="#B83A3A",
                   capsize=3, ms=7)
    ax[0].set_ylabel("pKa (free Hill fit)")
    ax[0].legend(frameon=False, fontsize=10)
    for T in done:
        ax[1].scatter([T] * len(out[T]["pkw"]), out[T]["pkw"], color="#B83A3A", alpha=0.6, s=25)
    ax[1].axhline(REF, color="0.3", lw=1)
    ax[1].set_ylabel("Per-window pKa")
    ax[2].plot(x, [out[T]["rep_diff"] for T in done], "o-", color="#3D5A80", label="Replica |Δf|")
    ax2 = ax[2].twinx()
    ax2.plot(x, [out[T]["trans_per_ns"] for T in done], "s--", color="#2A9D8F", label="Transitions / ns")
    ax[2].set_ylabel("Replica disagreement |f₁ − f₂|", color="#3D5A80")
    ax2.set_ylabel("Transitions / ns λ", color="#2A9D8F")
    for a in ax:
        a.set_xlabel("T_λ (K)")
        a.set_xticks(list(TEMPS))
    for a, l in zip(ax, "abc"):
        a.text(0.02, 0.97, l, transform=a.transAxes, fontweight="bold", va="top")
    fig.tight_layout()
    fig.savefig(os.path.join(outdir, "scan.png"))
    print("scan figure written")


if __name__ == "__main__":
    main()
