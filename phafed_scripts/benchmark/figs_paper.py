#!/usr/bin/env python3
"""Figures in the style of Thiel et al., JCTC 2024 (Fig. 1): matplotlib defaults, boxed axes, blue
per-replica points, red Hill fit, "Pred. pKa / Exp. pKa / n" box. Analysis as make_figures.py
(lambda <= 0.1 / >= 0.9 edge counts pooled over replicas, free Hill fit, bootstrap over replicas).
The new outer windows (pH 0.44, 6.44, 7.44) exist only for some methods and are still short, so they
are left out of the fits; the per-replica grid shows them.
Outputs in <outdir>: fig_titration.png, fig_convergence.png, fig_replicas.png, figs_summary.json.
Usage: python3 -I figs_paper.py runs.json <outdir> [max_ps=2000]"""
import json
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import make_figures as MF

CORE_PH = {1.44, 2.44, 3.44, 4.44, 5.44}
SHOW = ["CpHMD CPU", "pH-AFED CPU"]   # GPU-cycle sets are left out of the figures until they have enough sampling
EXP = 3.9
MIN_PS = 200.0
TITLES = {"CpHMD CPU": "CpHMD (CPU)", "pH-AFED CPU": "pH-AFED (CPU)", "CpHMD GPU": "CpHMD (CPU/GPU cycle)",
          "pH-AFED GPU": "pH-AFED (CPU/GPU cycle)"}
plt.rcParams.update(matplotlib.rcParamsDefault)   # undo make_figures.py styling: paper uses plain defaults
plt.rcParams.update({"savefig.dpi": 200, "font.size": 11, "axes.spines.top": True, "axes.spines.right": True,
                     "font.family": "DejaVu Sans"})


def hh(x, n, pka):
    return 1.0 / (1.0 + 10.0 ** (n * (pka - x)))


def titration(groups, rx, max_ps, path):
    panels = [m for m in SHOW if m in groups] + ["repex"]
    ncol = len(panels)
    nrow = int(np.ceil(len(panels) / ncol))
    fig, axes = plt.subplots(nrow, ncol, figsize=(4.4 * ncol, 3.6 * nrow))
    axes = np.atleast_1d(axes).ravel()
    out = {}
    for ax, m in zip(axes, panels):
        if m == "repex":
            ph = np.array(rx["pooled"]["pH"])
            for r in rx["runs"].values():
                ax.plot(ph, r["frac"], "o", color="C0", ms=4)
            pka, n, se_p, se_n, title = (rx["pooled"]["pKa"], rx["pooled"]["hill"], rx["pooled"]["se_runs"],
                                         None, "CpHMD pH-REX")
        else:
            fr = MF.fractions(groups[m], max_ps)
            pka, n, *_ = MF.fit(fr)
            se_p, se_n = MF.bootstrap(fr, nboot=300)
            for p, vals in fr.items():
                ax.plot([p] * len(vals), [d / max(1, d + q) for d, q in vals], "o", color="C0", ms=4)
            ph = np.array(sorted(fr))
            title = TITLES[m]
            out[m] = dict(pKa=pka, hill=n, se_pKa=se_p, se_hill=se_n)
        xs = np.linspace(ph.min() - 1.4, ph.max() + 0.5, 300)
        ax.set_xlim(ph.min() - 1.4, ph.max() + 0.5)   # empty space on the left for the text box
        ax.plot(xs, hh(xs, n, pka), "-", color="red", lw=1.5)
        ax.set_title(title, fontsize=13)
        ax.set_xlabel("pH")
        ax.set_ylabel("Deprotonated Fraction")
        ax.set_xticks(ph)
        if len(ph) > 6:
            ax.tick_params(axis="x", labelsize=8, labelrotation=45)
        ax.set_ylim(-0.02, 1.02)
        nline = f"n = {n:.2f}" + (f" ± {se_n:.2f}" if se_n else "")
        ax.text(0.03, 0.97, f"Pred. pKa = {pka:.2f} ± {se_p:.2f}\nExp. pKa = {EXP:.2f}\n{nline}",
                transform=ax.transAxes, va="top", fontsize=9.5)
    for ax in axes[len(panels):]:
        ax.axis("off")
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)
    return out


def repex_mean(rx, key):
    """Mean and SD of the repex running-pKa traces over the runs available at each point (x = key:
    "trace_t" for lambda time per rung, "trace_wall" for wall time). Returns x, mean, sd, n_runs."""
    runs = list(rx["runs"].values())
    xmax = sorted(r[key][-1] for r in runs)[-2]          # stop where fewer than 2 runs remain
    x = np.linspace(max(r[key][1] for r in runs), xmax, 300)
    vals = np.array([[np.interp(v, r[key], r["trace_pKa"]) if v <= r[key][-1] else np.nan for v in x] for r in runs])
    n = np.sum(~np.isnan(vals), axis=0)
    return x, np.nanmean(vals, 0), np.nanstd(vals, 0), n


def convergence(groups, rx, max_ps, rates, path):
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.4), sharey=True)
    out = {}
    for i, m in enumerate(m for m in SHOW if m in groups):
        longest = min(max_ps, max(r["lambda_ps"] for r in groups[m]))
        ts = np.arange(50, longest + 1, 25.0)
        pk, se = [], []
        for t in ts:
            fr = MF.fractions(groups[m], t)
            pk.append(MF.fit(fr)[0])
            se.append(MF.bootstrap(fr, nboot=100)[0])
        pk, se = np.array(pk), np.array(se)
        k = int(np.searchsorted(ts, 0.75 * ts[-1]))
        out[m] = dict(drift=float(pk[k:].max() - pk[k:].min()), t_max=float(ts[-1]))
        for ax, x in zip(axes, (ts, ts / rates[m])):
            ax.plot(x, pk, color=f"C{i}", lw=1.8, label=TITLES[m])
            ax.fill_between(x, pk - se, pk + se, color=f"C{i}", alpha=0.15, lw=0)
    nrx = len(rx["runs"])
    for j, r in enumerate(rx["runs"].values()):
        for ax, key in ((axes[0], "trace_t"), (axes[1], "trace_wall")):
            ax.plot(r[key], r["trace_pKa"], color="black", lw=1.2,
                    label=f"CpHMD pH-REX ({nrx} runs)" if j == 0 else None)
    for ax in axes:
        ax.axhline(EXP, color="gray", ls="--", lw=1, label="Experiment")
        ax.set_ylim(2.5, 4.8)
    axes[0].set_xlabel("λ time per pH window (ps)")
    axes[1].set_xlabel("Wall-clock time (h)")
    axes[0].set_ylabel("Running pKa")
    axes[0].set_title("a", loc="left", fontweight="bold")
    axes[1].set_title("b", loc="left", fontweight="bold")
    axes[1].legend(fontsize=9, loc="lower right")
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)
    return out


def replicas(groups_all, path):
    methods = [m for m in SHOW if m in groups_all]
    phs = sorted({r["pH"] for m in methods for r in groups_all[m]})
    fig, axes = plt.subplots(len(methods), len(phs), figsize=(2.2 * len(phs), 2.0 * len(methods)),
                             sharey=True, squeeze=False)
    for i, m in enumerate(methods):
        for j, p in enumerate(phs):
            ax = axes[i, j]
            for k, r in enumerate(sorted((r for r in groups_all[m] if r["pH"] == p), key=lambda r: r["rep"])):
                b = np.array(r["blocks"], float)
                d, q = np.cumsum(b[:, 2]), np.cumsum(b[:, 3])
                ax.plot((np.arange(len(b)) + 1) * 10, d / np.maximum(d + q, 1), color=f"C{k}", lw=1.1)
            ax.set_ylim(-0.03, 1.03)
            ax.tick_params(labelsize=8)
            if i == 0:
                ax.set_title(f"pH {p:.2f}", fontsize=10)
            if j == 0:
                ax.set_ylabel(TITLES[m].replace(" (", "\n("), fontsize=9)
            if i == len(methods) - 1:
                ax.set_xlabel("λ time (ps)", fontsize=9)
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)


def main():
    runs = json.load(open(sys.argv[1]))
    outdir = sys.argv[2]
    max_ps = float(sys.argv[3]) if len(sys.argv) > 3 else 2000.0
    rx = json.load(open(os.path.join(outdir, "repex_ref.json")))
    MF.CUT = (2, 3)
    groups_all = MF.by_method([r for r in runs if r["lambda_ps"] >= MIN_PS])
    groups = MF.by_method([r for r in runs if r["lambda_ps"] >= MIN_PS and r["pH"] in CORE_PH])
    for m in list(groups):
        f = [sum(d for d, _ in v) / max(1, sum(d + q for d, q in v)) for v in MF.fractions(groups[m], max_ps).values()]
        if len(f) < 3 or not (min(f) < 0.5 < max(f)):
            del groups[m]
    groups = {m: v for m, v in groups.items() if m in TITLES}
    res = MF.resources({m: v for m, v in MF.by_method(runs).items() if m in TITLES})
    rates = {m: res[m]["lambda_ps_per_h"] for m in groups}
    summary = dict(titration=titration(groups, rx, max_ps, os.path.join(outdir, "fig_titration.png")),
                   convergence=convergence(groups, rx, max_ps, rates, os.path.join(outdir, "fig_convergence.png")),
                   resources=res)
    replicas({m: [r for r in v if r["pH"] in CORE_PH] for m, v in groups_all.items() if m in SHOW},
             os.path.join(outdir, "fig_replicas.png"))
    json.dump(summary, open(os.path.join(outdir, "figs_summary.json"), "w"), indent=1, default=float)
    for m, s in summary["titration"].items():
        c = summary["convergence"][m]
        print(f"{m:12s} pKa {s['pKa']:.2f} ± {s['se_pKa']:.2f}  n {s['hill']:.2f}  drift {c['drift']:.2f} (to {c['t_max']:.0f} ps)")


if __name__ == "__main__":
    main()
