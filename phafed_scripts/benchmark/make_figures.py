#!/usr/bin/env python3
"""Figures and summary numbers for the pH-AFED vs CpHMD deck, from runs.json (extract.py).

Follows the AMOEBA CpHMD analysis (andthiel/cphmd/.../readESV_New.py): deprotonated fraction from
the lambda edge bins, dep / (dep + pro) with lambda < 0.1 vs > 0.9, counts summed over replicas,
then a Henderson-Hasselbalch fit with free Hill coefficient (curve_fit, bounds n in [0, 2],
pKa in [-1, 20]). Errors: bootstrap over replicas within each pH. Convergence: running pKa vs
lambda time per window (as the CpHMD pKa.log traces) and per-replica cumulative fractions.
Usage: python3 -I make_figures.py runs.json <outdir> [max_ps=1000] [cut=0.1|0.2]
cut 0.1: lambda <= 0.1 / >= 0.9 (AMOEBA CpHMD paper); cut 0.2: lambda < 0.2 / > 0.8 (pH-AFED paper).
Output files carry the suffix _c01 or _c02."""
import json
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import curve_fit

EXP_PKA = 3.9
# CpHMD pH replica exchange (Thiel et al.; repex_ref.py): pooled pKa of the three runs and their traces.
_REPEX = os.path.join(os.path.dirname(os.path.abspath(__file__)), "deck", "repex_ref.json")
REPEX = json.load(open(_REPEX)) if os.path.exists(_REPEX) else None
REF_PKA = REPEX["pooled"]["pKa"] if REPEX else 4.03
COLORS = {"CpHMD CPU": "#3D5A80", "pH-AFED CPU": "#C8553D", "pH-AFED GPU": "#2A9D8F",
          "CpHMD GPU": "#7B5E7B"}
METHODS = ["CpHMD CPU", "pH-AFED CPU", "CpHMD GPU", "pH-AFED GPU"]
BLOCK_PS = 10.0
MIN_PS = 200.0   # lambda time a run needs before it enters the fits
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 12, "axes.spines.top": False,
                     "axes.spines.right": False, "axes.linewidth": 1.0, "savefig.dpi": 200})


def hh(x, n, pka):
    return 1.0 / (1.0 + 10.0 ** (n * (pka - x)))


CUT = (2, 3)   # block columns: (0, 1) = lambda<0.2/>0.8 (pH-AFED paper); (2, 3) = <=0.1/>=0.9 (AMOEBA CpHMD)


def counts(run, t_ps, cut=None):
    cut = cut or CUT
    b = np.array(run["blocks"][:max(1, int(t_ps / BLOCK_PS))])
    return b[:, cut[0]].sum(), b[:, cut[1]].sum()


def fractions(runs, t_ps, cut=None):
    """{pH: [(dep, pro) per replica]} using at most t_ps of lambda time per run."""
    out = {}
    for r in runs:
        out.setdefault(r["pH"], []).append(counts(r, t_ps, cut))
    return out


def fit(fr):
    ph = np.array(sorted(fr))
    f = np.array([sum(d for d, _ in fr[p]) / max(1, sum(d + q for d, q in fr[p])) for p in ph])
    try:
        (n, pka), cov = curve_fit(hh, ph, f, p0=[0.5, 3.5], bounds=([0, -1], [2, 20]))
        return pka, n, np.sqrt(np.diag(cov)), ph, f
    except (RuntimeError, ValueError):
        return np.nan, np.nan, [np.nan, np.nan], ph, f


def bootstrap(fr, nboot=300, seed=1):
    rng = np.random.default_rng(seed)
    pk, hn = [], []
    for _ in range(nboot):
        b = {p: [v[i] for i in rng.integers(0, len(v), len(v))] for p, v in fr.items()}
        pka, n, *_ = fit(b)
        if np.isfinite(pka):
            pk.append(pka)
            hn.append(n)
    return np.std(pk), np.std(hn)


def by_method(runs):
    out = {}
    for r in runs:
        out.setdefault(r["method"], []).append(r)
    return out


def titration_figure(groups, max_ps, path):
    present = [m for m in METHODS if m in groups]
    npanel = len(present) + (1 if REPEX else 0)
    fig, axes = plt.subplots(1, npanel, figsize=(4.0 * npanel, 4.0), sharey=True)
    summary = {}
    if REPEX:
        ax = np.atleast_1d(axes)[-1]
        ph = np.array(REPEX["pooled"]["pH"])
        for r in REPEX["runs"].values():
            ax.scatter(ph, r["frac"], s=18, color="0.45", alpha=0.45, lw=0)
        xs = np.linspace(0, 8, 300)
        ax.plot(xs, hh(xs, REPEX["pooled"]["hill"], REPEX["pooled"]["pKa"]), "--", color="0.25", lw=1.6)
        ax.scatter(ph, REPEX["pooled"]["frac"], s=42, color="black", zorder=3)
        ax.axvline(REF_PKA, color="0.55", lw=0.8, ls=":")
        ax.set_title("CpHMD repex (Thiel et al.)", fontsize=13)
        ax.set_xlabel("pH")
        ax.set_xlim(0.5, 6.5)
        ax.text(0.04, 0.95, f"pKa = {REPEX['pooled']['pKa']:4.2f} ± {REPEX['pooled']['se_runs']:4.2f}\n"
                f"Exp. pKa = {EXP_PKA:4.2f}\nHill n = {REPEX['pooled']['hill']:4.2f}", transform=ax.transAxes, va="top", fontsize=11)
    for ax, m in zip(np.atleast_1d(axes), present):
        fr = fractions(groups[m], max_ps)
        pka, n, err, ph, f = fit(fr)
        se_pka, se_n = bootstrap(fr)
        summary[m] = dict(pKa=pka, hill=n, se_pKa=se_pka, se_hill=se_n, fit_err=float(err[1]))
        for p, vals in fr.items():
            per = [d / max(1, d + q) for d, q in vals]
            ax.scatter([p] * len(per), per, s=18, color=COLORS[m], alpha=0.35, lw=0)
        xs = np.linspace(0, 8, 300)
        ax.plot(xs, hh(xs, n, pka), "--", color=COLORS[m], lw=1.6, label="Fit")
        ax.scatter(ph, f, s=42, color="black", zorder=3, label="Pooled replicas")
        ax.axvline(REF_PKA, color="0.55", lw=0.8, ls=":")
        ax.set_title(m, fontsize=13)
        ax.set_xlabel("pH")
        ax.set_xlim(0.5, 6.5)
        ax.set_ylim(-0.03, 1.03)
        ax.text(0.04, 0.95, f"pKa = {pka:4.2f} ± {se_pka:4.2f}\nExp. pKa = {EXP_PKA:4.2f}\nHill n = {n:4.2f}",
                transform=ax.transAxes, va="top", fontsize=11)
    np.atleast_1d(axes)[0].set_ylabel("Fraction Deprotonated")
    np.atleast_1d(axes)[0].legend(loc="lower right", frameon=False, fontsize=10)
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)
    return summary


def running_pka(groups, path, max_ps, rates):
    """Running pKa vs lambda time per window (a) and vs wall-clock hours per window (b)."""
    fig, axes = plt.subplots(1, 2, figsize=(12.0, 4.4), sharey=True)
    traces = {}
    for m in METHODS:
        if m not in groups:
            continue
        longest = min(max_ps, max(r["lambda_ps"] for r in groups[m]))
        ts = np.arange(50, longest + 1, 25.0)
        pk, se = [], []
        for t in ts:
            fr = fractions(groups[m], t)
            pka, *_ = fit(fr)
            pk.append(pka)
            se.append(bootstrap(fr, nboot=100)[0])
        pk, se = np.array(pk), np.array(se)
        for ax, x in zip(axes, (ts, ts / rates[m])):
            ax.plot(x, pk, color=COLORS[m], lw=2, label=m)
            ax.fill_between(x, pk - se, pk + se, color=COLORS[m], alpha=0.15, lw=0)
        traces[m] = dict(t=ts.tolist(), pKa=pk.tolist(), se=se.tolist())
    if REPEX:
        for i, r in enumerate(REPEX["runs"].values()):
            for ax, x in zip(axes, (r["trace_t"], r["trace_wall"])):
                ax.plot(x, r["trace_pKa"], color="0.35", lw=1.0, alpha=0.8,
                        label="CpHMD repex runs (8 rungs)" if i == 0 else None)
    for ax in axes:
        ax.axhspan(REF_PKA - 0.1, REF_PKA + 0.1, color="0.88", lw=0)
        ax.axhline(REF_PKA, color="0.3", lw=1, label="Repex pooled pKa")
        ax.axhline(EXP_PKA, color="0.3", lw=1, ls="--", label="Experiment")
        ax.set_ylim(2.0, 5.0)
    axes[0].set_xlabel("Lambda time per pH window / rung (ps)")
    axes[1].set_xlabel("Wall-clock hours")
    axes[0].set_ylabel("Running pKa")
    axes[0].text(0.02, 0.97, "a", transform=axes[0].transAxes, fontweight="bold", va="top")
    axes[1].text(0.02, 0.97, "b", transform=axes[1].transAxes, fontweight="bold", va="top")
    axes[1].legend(frameon=False, fontsize=10, ncol=2, loc="lower right")
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)
    return traces


def replica_grid(groups, path):
    present = [m for m in METHODS if m in groups]
    phs = sorted({r["pH"] for m in present for r in groups[m]})
    fig, axes = plt.subplots(len(present), len(phs), figsize=(2.6 * len(phs), 2.2 * len(present)),
                             sharex="row", sharey=True, squeeze=False)
    for i, m in enumerate(present):
        for j, p in enumerate(phs):
            ax = axes[i, j]
            for r in sorted((r for r in groups[m] if r["pH"] == p), key=lambda r: r["rep"]):
                b = np.array(r["blocks"], float)
                d, q = np.cumsum(b[:, CUT[0]]), np.cumsum(b[:, CUT[1]])
                t = (np.arange(len(b)) + 1) * BLOCK_PS
                ax.plot(t, d / np.maximum(d + q, 1), color=COLORS[m], lw=1.3, alpha=0.85)
            ax.set_ylim(-0.03, 1.03)
            if i == 0:
                ax.set_title(f"pH {p:.2f}", fontsize=12)
            if j == 0:
                ax.set_ylabel(f"{m}\nFraction Dep.", fontsize=10)
            if i == len(present) - 1:
                ax.set_xlabel("Lambda time (ps)", fontsize=10)
            ax.tick_params(labelsize=9)
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)


def resources(groups):
    out = {}
    for m, runs in groups.items():
        rate = [r["lambda_ps"] / r["wall_h"] for r in runs if r["wall_h"] > 0.5]
        sim = [r["sim_ps"] / r["wall_h"] for r in runs if r["wall_h"] > 0.5]
        trans = sum(r["transitions"] for r in runs) / max(1e-9, sum(r["lambda_ps"] for r in runs)) * 1000
        out[m] = dict(runs=len(runs), lambda_ns=sum(r["lambda_ps"] for r in runs) / 1000,
                      wall_h=sum(r["wall_h"] for r in runs), cores=runs[0]["cores"], gpus=runs[0]["gpus"],
                      lambda_ps_per_h=float(np.median(rate)) if rate else np.nan,
                      sim_ps_per_h=float(np.median(sim)) if sim else np.nan,
                      transitions_per_ns=trans,
                      T_lambda=float(np.median([r["T_lambda"] for r in runs if r["lambda_ps"] > 50] or [np.nan])))
    return out


def main():
    runs = json.load(open(sys.argv[1]))
    outdir = sys.argv[2]
    max_ps = float(sys.argv[3]) if len(sys.argv) > 3 else 1000.0
    cut = sys.argv[4] if len(sys.argv) > 4 else "0.1"
    global CUT
    CUT = (0, 1) if cut == "0.2" else (2, 3)
    sfx = "_c02" if cut == "0.2" else "_c01"
    os.makedirs(outdir, exist_ok=True)
    # Runs need MIN_PS of lambda time to enter a fit, and a method needs windows on both sides of
    # the midpoint (pooled fraction < 0.5 and > 0.5) for its titration fit to be meaningful.
    groups = by_method([r for r in runs if r["lambda_ps"] >= MIN_PS])
    res_all = resources(dict(groups))
    for m in list(groups):
        f = [sum(d for d, _ in v) / max(1, sum(d + q for d, q in v)) for v in fractions(groups[m], max_ps).values()]
        if not (min(f) < 0.5 < max(f)) or len(f) < 3:
            print(f"{m}: skipped (pH windows do not straddle the midpoint yet)")
            del groups[m]
    res = {m: v for m, v in res_all.items() if m in ("CpHMD CPU", "pH-AFED CPU", "CpHMD GPU", "pH-AFED GPU")}
    rates = {m: s["lambda_ps_per_h"] for m, s in res.items()}
    summary = dict(titration=titration_figure(groups, max_ps, os.path.join(outdir, "titration" + sfx + ".png")),
                   running=running_pka(groups, os.path.join(outdir, "running_pka" + sfx + ".png"), max_ps, rates),
                   resources=res)
    replica_grid(groups, os.path.join(outdir, "replicas" + sfx + ".png"))
    json.dump(summary, open(os.path.join(outdir, "summary" + sfx + ".json"), "w"), indent=1, default=float)
    for m, s in summary["titration"].items():
        print(f"{m:12s} pKa {s['pKa']:.2f} +/- {s['se_pKa']:.2f}  Hill {s['hill']:.2f} +/- {s['se_hill']:.2f}")
    for m, s in summary["resources"].items():
        print(f"{m:12s} {s}")


if __name__ == "__main__":
    main()
