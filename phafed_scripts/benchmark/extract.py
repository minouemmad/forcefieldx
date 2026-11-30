#!/usr/bin/env python3
"""Reduce every titration run to a small JSON record for plotting and convergence analysis.

Per run: method, pH, replica, lambda time (ps; lambda is logged every 0.01 ps), total simulated
time (GPU runs also advance atoms with lambda frozen), and per 10 ps block of lambda time the
counts lambda<0.2, lambda>0.8 (our cutoffs) and lambda<0.1, lambda>0.9 (AMOEBA CpHMD edge bins);
FFX: lambda = 1 is protonated. Also transitions (0.2/0.8 hysteresis), lambda temperature, and wall
time spent in dynamics (sum of the per-report timings in the logs) with the resources used.
Usage: python3 -I extract.py <out.json>"""
import glob
import json
import os
import re
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import analyze_phafed_test as A

HERE = os.path.dirname(os.path.abspath(__file__))
KB = 0.0019872041
BLOCK = 1000          # lambda samples per block (10 ps)
REPORT = re.compile(r"^\s*(?:\[\d+\]\s*)?\d\.\d+e[+-]\d+\s.*\s([\d.]+)\s*$")

# method label, glob, mode, output file pattern, cores, gpus, CPU:GPU step ratio
SETS = [
    ("CpHMD CPU", "prod/cphmd_b2.4_r[0-9]", "cphmd", "cphmd.part*.out", 40, 0, 1),
    ("CpHMD CPU", "prod/cphmd_b2.4_pH*_r*", "cphmd", "cphmd.part*.out", 40, 0, 1),
    ("pH-AFED CPU", "prod/afed_nhc_m150000_T1500_t0.5_b2.4_r[0-9]", "afed", "afed.part*.out", 40, 0, 1),
    ("pH-AFED CPU", "prod/afed_nhc_m150000_T1500_t0.5_b2.4_pH*_r*", "afed", "afed.part*.out", 40, 0, 1),
    ("pH-AFED GPU", "prod/gpu_afed_nhc_m150000_T1500_t0.5_b2.4_r1", None, "afed_gpu*.out", 20, 1, 10),
    ("pH-AFED GPU", "prod/gpu_afed_nhc_m150000_T1500_t0.5_b2.4_pH*_r*", None, "afed_gpu*.out", 20, 1, 10),
    ("CpHMD GPU", "prod/gpu_cphmd_b2.4_pH*_r*", None, "afed_gpu*.out", 20, 1, 10),
    ("pH-AFED CPU taut298", "prod/afed_nhc_m150000_T1500_taut298m5_t0.5_b2.4_pH*_r*", "afed", "afed.part*.out", 40, 0, 1),
    ("pH-AFED scan 750 K", "prod/scan_T750_m75000_pH*_r*", "afed", "afed.part*.out", 40, 0, 1),
    ("pH-AFED scan 1000 K", "prod/scan_T1000_m100000_pH*_r*", "afed", "afed.part*.out", 40, 0, 1),
    ("pH-AFED scan 1500 K", "prod/scan_T1500_m150000_pH*_r*", "afed", "afed.part*.out", 40, 0, 1),
    ("pH-AFED scan 2500 K", "prod/scan_T2500_m250000_pH*_r*", "afed", "afed.part*.out", 40, 0, 1),
    ("GLU pH-AFED CPU", "prod/glu_afed_m150000_T1500_pH*_r*", "afed", "afed.part*.out", 40, 0, 1),
    ("pH-AFED scan 1500 K taut298 matched", "prod/scan_taut298_T1500_m150000_pH*_r*", "afed", "afed.part*.out", 40, 0, 1),
    ("GLU pH-AFED 2500 K", "prod/glu_afed_m250000_T2500_pH*_r*", "afed", "afed.part*.out", 40, 0, 1),
    ("GLU pH-AFED CPU taut298 matched", "prod/glu_afed_taut298_m150000_T1500_pH*_r*", "afed", "afed.part*.out", 40, 0, 1),
    ("pH-AFED CPU m300k", "prod/afed_nhc_m300000_T1500_t0.5_b2.4_pH*_r*", "afed", "afed.part*.out", 40, 0, 1),
    ("CpHMD CPU pH-REX starts", "prod/cphmd_rx_pH*_r*", "cphmd", "cphmd.part*.out", 40, 0, 1),
    ("GLU CpHMD CPU", "prod/glu_cphmd_pH*_r*", "cphmd", "cphmd.part*.out", 40, 0, 1),
    ("pH-AFED barrier 1500 K b5.26", "prod/bar_T1500_m150000_b5.26_pH*_r*", "afed", "afed.part*.out", 40, 0, 1),
    ("pH-AFED barrier 750 K b2.39", "prod/bar_T750_m75000_b2.39_pH*_r*", "afed", "afed.part*.out", 40, 0, 1),
    ("GLU pH-AFED 1500 K GLH 2.0", "prod/glu_bar_T1500_m150000_g2.0_pH*_r*", "afed", "afed.part*.out", 40, 0, 1),
]


def wall_seconds(files):
    total = 0.0
    for f in files:
        with open(f) as fh:
            for line in fh:
                m = REPORT.match(line)
                if m:
                    total += float(m.group(1))
    return total


def record(label, d, mode, pattern, cores, gpus, ratio):
    files = sorted(glob.glob(os.path.join(d, pattern)))
    if not files:
        return None
    if mode:
        parsed = A.parse_run(os.path.relpath(d, A.HERE), mode)
    else:
        # GPU-cycle runs: afed_gpu.out, then continuations afed_gpu.partNN.out (sorted in that order).
        ke, lam, n_esv = [], [], None
        for f in files:
            k, l, n = A.parse(f)
            ke += k
            lam += l
            n_esv = n_esv or n
        parsed = (ke, lam, n_esv)
    if parsed is None or not parsed[1]:
        return None
    ke, lam, n_esv = parsed
    lam = np.asarray(lam, float)
    blocks = []
    for b in range(0, len(lam), BLOCK):
        x = lam[b:b + BLOCK]
        blocks.append([int((x < 0.2).sum()), int((x > 0.8).sum()),
                       int((x < 0.1).sum()), int((x > 0.9).sum())])
    m = re.search(r"_pH([0-9.]+)_r(\d+)", d) or re.search(r"()_r(\d+)$", d)
    ph = float(m.group(1)) if m.group(1) else 3.44
    kev = np.array([v for _, v in ke]) if ke else np.array([np.nan])
    lam_ps = len(lam) * 0.01
    return dict(method=label, pH=ph, rep=int(m.group(2)), dir=os.path.basename(d),
                lambda_ps=lam_ps, sim_ps=lam_ps * ratio, blocks=blocks,
                transitions=A.transitions(lam), T_lambda=float(np.nanmean(kev) * 2 / ((n_esv or 2) * KB)),
                wall_h=wall_seconds(files) / 3600.0, cores=cores, gpus=gpus)


def main():
    runs = []
    for label, pat, mode, pattern, cores, gpus, ratio in SETS:
        for d in sorted(glob.glob(os.path.join(HERE, pat))):
            r = record(label, d, mode, pattern, cores, gpus, ratio)
            if r:
                runs.append(r)
                print(f"{label:12s} pH {r['pH']:4.2f} r{r['rep']}  {r['lambda_ps']:7.0f} ps lambda  "
                      f"{r['wall_h']:6.1f} h  T_lam {r['T_lambda']:6.0f}  trans {r['transitions']}", flush=True)
    with open(sys.argv[1], "w") as f:
        json.dump(runs, f)


if __name__ == "__main__":
    main()
