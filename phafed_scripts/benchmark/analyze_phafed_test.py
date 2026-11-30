#!/usr/bin/env python3
"""Compare lambda temperature and protonation transition rates between FFX test runs.

Reads <mode>/<mode>.out logs written by run.job. For each run it reports
  * the kinetic temperature of the lambda particles, T = 2<KE_esv> / (N_esv kB),
    from the "STEP ... KE_esv=" lines (every 5 steps),
  * titration-lambda statistics from the "Titration Lambdas:" lines (every report interval):
    hysteresis transition count (protonated: lambda > 0.8, deprotonated: lambda < 0.2),
    time spent at intermediate lambda, and the deprotonated fraction (raw and, for pH-AFED,
    reweighted by (N_deprot/N_prot)^(T_lambda/T) as in readESV_New_fitted.py).
Usage: python3 analyze_phafed_test.py [equil_ps]   (default: discard first 2 ps)
"""
import math
import os
import re
import sys

KB = 0.0019872041  # kcal/mol/K
T_PHYS = 298.15
REPORT_STEPS = 10  # -r 0.01 ps with dt = 1 fs
HERE = os.path.dirname(os.path.abspath(__file__))


def parse(path):
    ke, lam, n_esv = [], [], None
    with open(path) as f:
        pending_titr = None
        for line in f:
            if line.startswith("STEP "):
                m = re.search(r"^STEP\s+(\d+).*KE_esv=\s*([-\d.eE+]+)", line)
                if m:
                    ke.append((int(m.group(1)), float(m.group(2))))
            elif "Titration Lambdas:" in line:
                pending_titr = [float(x) for x in line.split(":", 1)[1].replace(",", " ").split()]
                lam.append(pending_titr[0])
            elif "Tautomer Lambdas:" in line and pending_titr is not None and n_esv is None:
                n_taut = len(line.split(":", 1)[1].replace(",", " ").split())
                n_esv = len(pending_titr) + n_taut
    return ke, lam, n_esv


def transitions(series, lo=0.2, hi=0.8):
    state, count = None, 0
    for x in series:
        new = 1 if x > hi else (0 if x < lo else state)
        if state is not None and new != state:
            count += 1
        state = new
    return count


def parse_run(rundir, mode):
    """Parse <mode>.out, or join restart segments <mode>.seg1.out, seg2, ... into one series."""
    single = os.path.join(HERE, rundir, mode + ".out")
    if os.path.exists(single):
        return parse(single)
    parts = sorted(f for f in os.listdir(os.path.join(HERE, rundir))
                   if f.startswith(mode + ".part") and f.endswith(".out"))
    if parts:
        return join_parts([os.path.join(HERE, rundir, f) for f in parts])
    ke, lam, n_esv, k = [], [], None, 1
    while os.path.exists(os.path.join(HERE, rundir, f"{mode}.seg{k}.out")):
        ke_k, lam_k, n_k = parse(os.path.join(HERE, rundir, f"{mode}.seg{k}.out"))
        offset = ke[-1][0] if ke else 0
        ke += [(s + offset, v) for s, v in ke_k]
        # Each segment logs lambdas at its own step 0; keep that line only for the first segment.
        lam += lam_k if k == 1 else lam_k[1:]
        n_esv = n_esv or n_k
        k += 1
    if k == 1:
        return None
    return ke, lam, n_esv


RESTART_STEPS = 1000  # FFX restart interval (1 ps at dt = 1 fs)


def last_restart_step(path):
    """Step of the last complete restart write (STEP line at "Wrote PhDynamics restart", rounded)."""
    s = d = None
    with open(path) as f:
        for line in f:
            if line.startswith("STEP "):
                s = int(line.split()[1])
            elif "Wrote PhDynamics restart file" in line and s is not None:
                d = s
    return 0 if d is None else int((d + RESTART_STEPS / 2) // RESTART_STEPS) * RESTART_STEPS


def join_parts(paths):
    """Join resume.job attempts. A pre-empted attempt is cut at its last restart write, since the
    next attempt continued from that restart; data logged after it was never continued."""
    ke, lam, n_esv = [], [], None
    for k, path in enumerate(paths):
        done = last_restart_step(path)
        ke_k, lam_k, n_k = parse(path)
        if done == 0:
            continue
        report = max(1, round(ke_k[-1][0] / max(1, len(lam_k) - 1))) if ke_k else 10
        offset = ke[-1][0] if ke else 0
        ke += [(st + offset, v) for st, v in ke_k if st <= done]
        lam_k = lam_k[:done // report + 1]
        lam += lam_k if not lam else lam_k[1:]
        n_esv = n_esv or n_k
    return (ke, lam, n_esv) if ke else None


def analyze(rundir, mode, equil_ps, t_lambda_nominal):
    parsed = parse_run(rundir, mode)
    if parsed is None:
        print(f"{rundir}: no log found")
        return None
    ke, lam, n_esv = parsed
    n_esv = n_esv or 2
    total_steps = ke[-1][0] if ke else 0
    # Block-averaged lambda temperature (10 blocks) to show relaxation of the start-up transient.
    bsize = max(1000, total_steps // 10)
    blocks = {}
    for s, k in ke:
        blocks.setdefault((s - 1) // bsize, []).append(k)
    block_t = [2.0 * (sum(v) / len(v)) / (n_esv * KB) for _, v in sorted(blocks.items())]
    equil_steps = int(equil_ps * 1000)
    # Lambda lines: one at step 0, then one per ESV report interval (detected, not assumed).
    report_steps = max(1, round(total_steps / max(1, len(lam) - 1)))
    ke = [k for s, k in ke if s > equil_steps]
    lam = lam[1 + equil_steps // report_steps:]
    if not ke or not lam:
        print(f"{rundir}: not enough data yet (KE samples={len(ke)}, lambda samples={len(lam)})")
        return None
    t_lam = 2.0 * (sum(ke) / len(ke)) / (n_esv * KB)
    sim_ps = len(lam) * report_steps / 1000.0
    ntr = transitions(lam)
    n_dep = sum(1 for x in lam if x < 0.1)
    n_pro = sum(1 for x in lam if x > 0.9)
    mid = sum(1 for x in lam if 0.2 <= x <= 0.8) / len(lam)
    raw = n_dep / (n_dep + n_pro) if (n_dep + n_pro) else float("nan")
    print(f"=== {rundir} ===")
    print(f"  lambda logged every {report_steps} steps; analyzed {sim_ps:.1f} ps after discarding {equil_ps} ps")
    print(f"  Lambda kinetic temperature: {t_lam:8.1f} K   (target {t_lambda_nominal:.0f} K)")
    print(f"  Block T_lambda ({bsize / 1000:.0f} ps blocks, K): " + " ".join(f"{t:.0f}" for t in block_t))
    print(f"  Titration transitions (0.2/0.8 hysteresis): {ntr}  -> {1000.0 * ntr / sim_ps:.1f} per ns")
    print(f"  Fraction of time at intermediate lambda (0.2-0.8): {mid:.3f}")
    print(f"  Deprotonated fraction from edge bins (raw): {raw:.3f}")
    rw = float("nan")
    if t_lambda_nominal > T_PHYS + 1 and n_dep > 0 and n_pro > 0:
        r = (n_dep / n_pro) ** (t_lambda_nominal / T_PHYS)
        rw = r / (1 + r)
        print(f"  Deprotonated fraction reweighted (ratio^(T_lambda/T)): {rw:.3f}")
    return dict(T=t_lam, ntr=ntr, ps=sim_ps, mid=mid, raw=raw, rw=rw)


def summarize(label, results, target):
    results = [r for r in results if r]
    if not results:
        return
    n = len(results)
    ts = [r["T"] for r in results]
    mean_t = sum(ts) / n
    sd_t = math.sqrt(sum((t - mean_t) ** 2 for t in ts) / (n - 1)) if n > 1 else float("nan")
    ntr = sum(r["ntr"] for r in results)
    ps = sum(r["ps"] for r in results)
    rates = [1000.0 * r["ntr"] / r["ps"] for r in results]
    print(f"##### {label}: {n} replicas, {ps:.0f} ps total #####")
    print(f"  T_lambda: {mean_t:.0f} +/- {sd_t / math.sqrt(n) if n > 1 else float('nan'):.0f} K (SEM; target {target:.0f} K)")
    print(f"  Transitions: {ntr} total -> {1000.0 * ntr / ps:.1f} per ns "
          f"(per replica: {', '.join(f'{x:.1f}' for x in rates)})")
    print(f"  Mean intermediate-lambda fraction: {sum(r['mid'] for r in results) / n:.3f}")
    print(f"  Raw deprotonated fractions: {', '.join(f'{r['raw']:.3f}' for r in results)}")
    if target > T_PHYS + 1:
        print(f"  Reweighted deprotonated fractions: {', '.join(f'{r['rw']:.3f}' for r in results)}")


def table(groups):
    print()
    print(f"{'setting':32s} {'reps':>4s} {'ps':>6s} {'T_lambda (K)':>14s} {'trans/ns':>9s} {'mid frac':>9s}  raw deprot fractions")
    for label, res in groups.items():
        res = [r for r in res if r]
        if not res:
            continue
        n = len(res)
        ts = [r["T"] for r in res]
        mt = sum(ts) / n
        sem = math.sqrt(sum((t - mt) ** 2 for t in ts) / (n - 1)) / math.sqrt(n) if n > 1 else float("nan")
        ps = sum(r["ps"] for r in res)
        ntr = sum(r["ntr"] for r in res)
        mid = sum(r["mid"] for r in res) / n
        raws = ", ".join(f"{r['raw']:.2f}" for r in res)
        print(f"{label:32s} {n:4d} {ps:6.0f} {mt:8.0f} +/-{sem:3.0f} {1000.0 * ntr / ps:9.1f} {mid:9.3f}  {raws}")


if __name__ == "__main__":
    equil = float(sys.argv[1]) if len(sys.argv) > 1 else 6.0
    dirs = sys.argv[2:] or ["afed", "cphmd"]
    groups = {}
    for d in dirs:
        base = os.path.basename(d.rstrip("/"))
        mode = "afed" if base.startswith("afed") else "cphmd"  # cphmd* dirs use cphmd.out
        label = re.sub(r"_r\d+$", "", base)
        target = 750.0 if mode == "afed" else T_PHYS
        m = re.search(r"_T(\d+)", base)
        if m:
            target = float(m.group(1))
        groups.setdefault(label, []).append(analyze(d, mode, equil, target))
    print()
    for label, res in groups.items():
        target = 750.0 if label.startswith("afed") else T_PHYS
        summarize(label, res, target)
    table(groups)
