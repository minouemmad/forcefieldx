#!/usr/bin/env python3
"""Figures for the runs not covered by figs_paper.py, in the same style: CPU/GPU-cycle sets, CPU sets
over the full pH range (outer windows), T_lambda scan titration curves, GLU pentapeptide, and the matched
tautomer-temperature and lambda-mass tests.
Writes fig_gpu.png, fig_wide.png, fig_scan_curves.png, fig_glu.png, fig_taut.png, fig_mass.png and
extras_summary.json in <outdir>.
Usage: python3 -I figs_extra.py runs.json <outdir>"""
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figs_paper as FP          # sets the plain matplotlib style
import make_figures as MF
import matplotlib.pyplot as plt
import numpy as np

MF.CUT = (2, 3)
ALL = 1e9
GPU = [("pH-AFED GPU", "pH-AFED (CPU/GPU cycle)"), ("CpHMD GPU", "CpHMD (CPU/GPU cycle)")]
CPU = [("CpHMD CPU", "CpHMD (CPU)"), ("pH-AFED CPU", "pH-AFED (CPU)")]
SCAN = [750, 1000, 1500, 2500]
GLU = [("GLU pH-AFED CPU", "pH-AFED 1500 K"), ("GLU pH-AFED CPU taut298 matched", "pH-AFED 1500 K, tautomer 298 K"),
       ("GLU pH-AFED 2500 K", "pH-AFED 2500 K")]


def stats(rs):
    ps = [r["lambda_ps"] for r in rs]
    reps = sorted({r["rep"] for r in rs})
    per_rep = {k: MF.fit(MF.fractions([r for r in rs if r["rep"] == k], ALL))[0] for k in reps}
    return dict(n_runs=len(rs), n_rep=len(reps), ps_min=min(ps), ps_max=max(ps), ps_mean=float(np.mean(ps)),
                trans_per_ns=sum(r["transitions"] for r in rs) / sum(ps) * 1000,
                rep_pKa={str(k): float(v) for k, v in per_rep.items()})


def panel(ax, fr, title, ref=None, exp=None, core=None):
    pka, n, *_ = MF.fit(fr)
    se_p, se_n = MF.bootstrap(fr, nboot=300)
    for p, vals in fr.items():
        outer = core is not None and p not in core
        ax.plot([p] * len(vals), [d / max(1, d + q) for d, q in vals], "o", ms=4,
                color="C1" if outer else "C0")
    ph = np.array(sorted(fr))
    xs = np.linspace(ph.min() - 1.4, ph.max() + 0.5, 300)
    ax.set_xlim(ph.min() - 1.4, ph.max() + 0.5)
    ax.plot(xs, FP.hh(xs, n, pka), "-", color="red", lw=1.5)
    ax.set_title(title, fontsize=12)
    ax.set_xlabel("pH")
    ax.set_ylabel("Deprotonated Fraction")
    ax.set_xticks(ph)
    if len(ph) > 6:
        ax.tick_params(axis="x", labelsize=8, labelrotation=45)
    ax.set_ylim(-0.02, 1.02)
    lines = [f"Pred. pKa = {pka:.2f} ± {se_p:.2f}"]
    if ref is not None:
        lines.append(f"pH-REX = {ref:.2f}")
    if exp is not None:
        lines.append(f"Exp. pKa = {exp:.2f}")
    lines.append(f"n = {n:.2f} ± {se_n:.2f}")
    ax.text(0.03, 0.97, "\n".join(lines), transform=ax.transAxes, va="top", fontsize=9)
    return dict(pKa=float(pka), hill=float(n), se_pKa=float(se_p), se_hill=float(se_n))


def running(rs, step=25.0):
    ts = np.arange(50, max(r["lambda_ps"] for r in rs) + 1, step)
    pk, se = [], []
    for t in ts:
        fr = MF.fractions(rs, t)
        pk.append(MF.fit(fr)[0])
        se.append(MF.bootstrap(fr, nboot=100)[0])
    return ts, np.array(pk), np.array(se)


def fig_gpu(runs, ref, path):
    fig, axes = plt.subplots(1, 3, figsize=(14, 3.9))
    out = {}
    for ax, (m, label) in zip(axes, GPU):
        rs = [r for r in runs if r["method"] == m and r["pH"] in FP.CORE_PH]
        out[m] = dict(**panel(ax, MF.fractions(rs, ALL), label, ref=ref, exp=FP.EXP), **stats(rs))
    ax = axes[2]
    for i, (m, label) in enumerate(GPU):
        rs = [r for r in runs if r["method"] == m and r["pH"] in FP.CORE_PH]
        ts, pk, se = running(rs)
        ax.plot(ts, pk, color=f"C{i}", lw=1.8, label=label)
        ax.fill_between(ts, pk - se, pk + se, color=f"C{i}", alpha=0.15, lw=0)
        k = int(np.searchsorted(ts, 0.75 * ts[-1]))
        out[m]["drift_last25"] = float(np.nanmax(pk[k:]) - np.nanmin(pk[k:]))
        tmax = ts[-1]
    rs = [r for r in runs if r["method"] == "pH-AFED CPU" and r["pH"] in FP.CORE_PH]
    ts, pk, _ = running(rs)
    sel = ts <= tmax
    ax.plot(ts[sel], pk[sel], color="C2", lw=1.4, ls=":", label="pH-AFED (CPU), same λ time")
    ax.axhline(ref, color="black", lw=1, label="CpHMD pH-REX")
    ax.axhline(FP.EXP, color="gray", ls="--", lw=1, label="Experiment")
    ax.set_ylim(2.0, 5.0)
    ax.set_xlabel("λ time per pH window (ps)")
    ax.set_ylabel("Running pKa")
    ax.legend(fontsize=7.5, loc="lower right")
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)
    return out


def fig_wide(runs, ref, path):
    fig, axes = plt.subplots(1, 2, figsize=(11, 3.9))
    out = {}
    for ax, (m, label) in zip(axes, CPU):
        rs = [r for r in runs if r["method"] == m and r["lambda_ps"] >= FP.MIN_PS]
        res = panel(ax, MF.fractions(rs, ALL), label + ", all windows", ref=ref, exp=FP.EXP, core=FP.CORE_PH)
        core = MF.fit(MF.fractions([r for r in rs if r["pH"] in FP.CORE_PH], ALL))
        outer = [r for r in rs if r["pH"] not in FP.CORE_PH]
        out[m] = dict(all=res, core_pKa=float(core[0]), core_hill=float(core[1]),
                      outer_pH=sorted({r["pH"] for r in outer}),
                      outer_ps=[float(min(r["lambda_ps"] for r in outer)), float(max(r["lambda_ps"] for r in outer))]
                      if outer else None, outer_n=len(outer))
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)
    return out


def fig_scan(runs, ref, path):
    fig, axes = plt.subplots(1, 4, figsize=(16, 3.7))
    out = {}
    for ax, T in zip(axes, SCAN):
        rs = [r for r in runs if r["method"] == f"pH-AFED scan {T} K"]
        if not rs:
            ax.axis("off")
            continue
        res = panel(ax, MF.fractions(rs, ALL), f"T_λ {T} K (m {T * 100:,})", ref=ref)
        ax.text(0.97, 0.03, f"298/T_λ = {298 / T:.2f}", transform=ax.transAxes, ha="right", fontsize=8.5,
                color="gray")
        out[str(T)] = dict(**res, **stats(rs))
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)
    return out


def fig_glu(runs, rxg, path):
    ref = rxg["pooled"]["pKa"]
    fig, axes = plt.subplots(1, 4, figsize=(16, 3.7))
    out = {}
    for ax, (m, label) in zip(axes, GLU):
        rs = [r for r in runs if r["method"] == m]
        if not rs:
            ax.axis("off")
            continue
        out[m] = dict(**panel(ax, MF.fractions(rs, ALL), label, ref=ref), **stats(rs))
    ax = axes[3]
    ph = np.array(rxg["pooled"]["pH"])
    for r in rxg["runs"].values():
        ax.plot(ph, r["frac"], "o", color="C0", ms=4)
    xs = np.linspace(ph.min() - 1.4, ph.max() + 0.5, 300)
    ax.set_xlim(ph.min() - 1.4, ph.max() + 0.5)
    ax.plot(xs, FP.hh(xs, rxg["pooled"]["hill"], ref), "-", color="red", lw=1.5)
    ax.set_title("CpHMD pH-REX", fontsize=12)
    ax.set_xlabel("pH")
    ax.set_ylabel("Deprotonated Fraction")
    ax.set_xticks(ph)
    ax.tick_params(axis="x", labelsize=8, labelrotation=45)
    ax.set_ylim(-0.02, 1.02)
    ax.text(0.03, 0.97, f"Pred. pKa = {ref:.2f} ± {rxg['pooled']['se_runs']:.2f}\n"
            f"n = {rxg['pooled']['hill']:.2f}\n{len(rxg['runs'])} runs", transform=ax.transAxes, va="top", fontsize=9)
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)
    return out


def matched(runs, a, b):
    """Runs of sets a and b with the same pH window and replica (same start), cut to the shorter λ time of each pair."""
    A = {(r["pH"], r["rep"]): r for r in runs if r["method"] == a}
    B = {(r["pH"], r["rep"]): r for r in runs if r["method"] == b}
    return [(A[k], B[k], min(A[k]["lambda_ps"], B[k]["lambda_ps"])) for k in sorted(A) if k in B]


def overlay(ax, prs, labels, title, ref):
    """Titration curves of two matched variants in one panel (C0 first variant, C3 second)."""
    out, lines, phs = {}, [], set()
    for i, (lab, col) in enumerate(zip(labels, ("C0", "C3"))):
        fr = {}
        for p in prs:
            fr.setdefault(p[i]["pH"], []).append(MF.counts(p[i], p[2]))
        pka, n, *_ = MF.fit(fr)
        se_p, se_n = MF.bootstrap(fr, nboot=300)
        for ph, vals in fr.items():
            ax.plot([ph + (i - 0.5) * 0.08] * len(vals), [d / max(1, d + q) for d, q in vals], "o", ms=4, color=col)
        phs |= set(fr)
        ph = np.array(sorted(phs))
        xs = np.linspace(ph.min() - 1.4, ph.max() + 0.5, 300)
        ax.plot(xs, FP.hh(xs, n, pka), "-", color=col, lw=1.5, label=lab)
        lines.append(f"{lab}: {pka:.2f} ± {se_p:.2f}, n {n:.2f}")
        rs = [p[i] for p in prs]
        out[lab] = dict(pKa=float(pka), hill=float(n), se_pKa=float(se_p), se_hill=float(se_n),
                        trans_per_ns=sum(r["transitions"] for r in rs) / sum(r["lambda_ps"] for r in rs) * 1000)
    ph = np.array(sorted(phs))
    ax.set_xlim(ph.min() - 1.4, ph.max() + 0.5)
    ax.axvline(ref, color="black", lw=0.8, ls=":")
    ax.set_title(title, fontsize=12)
    ax.set_xlabel("pH")
    ax.set_ylabel("Deprotonated Fraction")
    ax.set_xticks(ph)
    ax.set_ylim(-0.02, 1.02)
    ax.text(0.03, 0.97, "\n".join(lines + [f"pH-REX = {ref:.2f} (dotted)"]), transform=ax.transAxes, va="top", fontsize=8.5)
    ps = [p[2] for p in prs]
    return dict(variants=out, n_pairs=len(prs), pH=[float(x) for x in ph], ps_min=min(ps), ps_max=max(ps),
                ps_mean=float(np.mean(ps)))


TAUT = [("pH-AFED CPU", "pH-AFED CPU taut298", "Asp, production starts", "asp"),
        ("pH-AFED scan 1500 K", "pH-AFED scan 1500 K taut298 matched", "Asp, scan starts", "asp"),
        ("GLU pH-AFED CPU", "GLU pH-AFED CPU taut298 matched", "GLU", "glu")]


def fig_taut(runs, refs, path):
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.0))
    out = {}
    for ax, (a, b, title, sys_) in zip(axes, TAUT):
        prs = matched(runs, a, b)
        out[title] = overlay(ax, prs, ("all 1500 K", "taut. 298 K"), title, refs[sys_])
    axes[0].legend(fontsize=8, loc="lower right")
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)
    return out


def fig_mass(runs, ref, path):
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.0))
    prs = matched(runs, "pH-AFED CPU", "pH-AFED CPU m300k")
    out = overlay(axes[0], prs, ("m 150k", "m 300k"), "Asp, λ mass (T_λ 1500 K)", ref)
    axes[0].legend(fontsize=8, loc="lower right")
    ax = axes[1]
    tmax = min(p[2] for p in prs)
    for i, (lab, col) in enumerate(zip(("m 150k", "m 300k"), ("C0", "C3"))):
        ts, pk, se = running([p[i] for p in prs])
        sel = ts <= tmax
        ax.plot(ts[sel], pk[sel], color=col, lw=1.8, label=lab)
        ax.fill_between(ts[sel], (pk - se)[sel], (pk + se)[sel], color=col, alpha=0.15, lw=0)
    ax.axhline(ref, color="black", lw=1, label="CpHMD pH-REX")
    ax.set_ylim(2.0, 5.5)
    ax.set_xlabel("λ time per pH window (ps)")
    ax.set_ylabel("Running pKa")
    ax.set_title("Running pKa, same windows", fontsize=12)
    ax.legend(fontsize=8, loc="lower right")
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)
    return out


def main():
    runs = json.load(open(sys.argv[1]))
    outdir = sys.argv[2]
    rx = json.load(open(os.path.join(outdir, "repex_ref.json")))
    rxg = json.load(open(os.path.join(outdir, "repex_ref_glu.json")))
    ref = rx["pooled"]["pKa"]
    runs = [r for r in runs if r["lambda_ps"] >= 50]
    out = dict(gpu=fig_gpu(runs, ref, os.path.join(outdir, "fig_gpu.png")),
               wide=fig_wide(runs, ref, os.path.join(outdir, "fig_wide.png")),
               scan=fig_scan(runs, ref, os.path.join(outdir, "fig_scan_curves.png")),
               glu=fig_glu(runs, rxg, os.path.join(outdir, "fig_glu.png")),
               glu_ref=dict(pKa=rxg["pooled"]["pKa"], se=rxg["pooled"]["se_runs"], n_runs=len(rxg["runs"])),
               taut=fig_taut(runs, dict(asp=ref, glu=rxg["pooled"]["pKa"]), os.path.join(outdir, "fig_taut.png")),
               mass=fig_mass(runs, ref, os.path.join(outdir, "fig_mass.png")))
    json.dump(out, open(os.path.join(outdir, "extras_summary.json"), "w"), indent=1, default=float)
    for k, v in out.items():
        if k in ("glu_ref", "taut", "mass"):
            print(k, json.dumps(v, default=float))
            continue
        for m, s in v.items():
            if k == "wide":
                print(f"{k:5s} {m:32s} all {s['all']['pKa']:.2f} ± {s['all']['se_pKa']:.2f} (n {s['all']['hill']:.2f})"
                      f"  core {s['core_pKa']:.2f}  outer {s['outer_pH']} {s['outer_ps']}")
            else:
                print(f"{k:5s} {m:32s} pKa {s['pKa']:.2f} ± {s['se_pKa']:.2f}  n {s['hill']:.2f}  "
                      f"λ {s['ps_min']:.0f}-{s['ps_max']:.0f} ps  reps {s['n_rep']}  trans/ns {s['trans_per_ns']:.1f}  "
                      f"rep pKa {', '.join(f'{x:.2f}' for x in s['rep_pKa'].values())}")


if __name__ == "__main__":
    main()
