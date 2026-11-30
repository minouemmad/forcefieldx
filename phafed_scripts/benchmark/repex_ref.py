#!/usr/bin/env python3
"""CpHMD pH replica-exchange reference (Thiel et al.): the three Asp pentapeptide runs in
andthiel/cphmd/ASP/repEx-penta/run{1,2,3}_GPU (8 rungs pH 1.94-5.44, cycles of 1000 CPU titration
steps + 9000 GPU coordinate steps, 8 ranks x 14 threads on 2 nodes, older FFX build, bias 2.5).

FFX prints, every exchange cycle on rank 0, the cumulative fraction deprotonated of each rung and
the Hill fit (n, pKa). Per run this collects the per-cycle pKa trace, the wall time (sum of rank-0
report timings), the final fractions and the neighbour exchange acceptance. Logs of a run are read
in time order and cycles concatenated (restarts continue the histograms). The pooled pKa uses the
paper's fit on the mean final fractions; the spread is the SD over the three runs.
Usage: python3 -I repex_ref.py <out.json> [base dir] [run numbers, e.g. 1,2,3]"""
import glob
import json
import os
import re
import sys

import numpy as np
from scipy.optimize import curve_fit

BASE = "/Dedicated/schnieders/andthiel/cphmd/ASP/repEx-penta"
PH = [1.94, 2.44, 2.94, 3.44, 3.94, 4.44, 4.94, 5.44]
REPORT = re.compile(r"^ \[0\] +\d\.\d+e[+-]\d+\s.*\s([\d.]+)\s*$")


def hh(x, n, pka):
    return 1.0 / (1.0 + 10.0 ** (n * (pka - x)))


def parse_run(d):
    logs = sorted(glob.glob(os.path.join(d, "repEx.*.log")), key=os.path.getmtime)
    cycles, wall, acc = [], 0.0, {}
    frac, ph = None, None
    lam = {}   # rank -> titration lambda samples (every report interval of the CPU segments)
    for f in logs:
        with open(f, errors="replace") as fh:
            for line in fh:
                m = REPORT.match(line)
                if m:
                    wall += float(m.group(1))
                elif "Titration Lambdas:" in line and line.startswith(" ["):
                    k = line[2:line.index("]")]
                    lam.setdefault(k, []).append(float(line.split(":")[1].split(",")[0]))
                elif line.startswith(" [0] Fractions"):
                    frac = [float(x) for x in line.split("[", 2)[2].rstrip("]\n ").split(",")]
                elif line.startswith(" [0] pH window:"):
                    ph = [float(x) for x in line.split("[", 2)[2].rstrip("]\n ").split(",")]
                elif line.startswith(" [0] n:"):
                    n = float(line.split()[-1])
                elif line.startswith(" [0] pKa:"):
                    cycles.append(dict(pKa=float(line.split()[-1]), n=n, frac=frac, wall_h=wall / 3600, pH=ph))
                elif "Acceptance for pH" in line:
                    v = re.findall(r"pH ([\d.]+) to be exchanged with pH ([\d.]+): ([\d.]+)", line)
                    if v:
                        a, b, p = v[0]
                        acc[(a, b)] = float(p)
    return cycles, acc, lam


def transitions(series, lo=0.2, hi=0.8):
    state, n = None, 0
    for x in series:
        s = 1 if x > hi else (0 if x < lo else state)
        if state is not None and s != state:
            n += 1
        state = s
    return n


def main():
    out = {"runs": {}}
    finals = []
    base = sys.argv[2] if len(sys.argv) > 2 else BASE
    nums = [int(x) for x in sys.argv[3].split(",")] if len(sys.argv) > 3 else [1, 2, 3]
    global PH
    for r in nums:
        cyc, acc, lam = parse_run(os.path.join(base, f"run{r}_GPU"))
        if not cyc:
            print(f"run{r}: no cycles")
            continue
        if cyc[-1].get("pH"):
            PH = cyc[-1]["pH"]
        t = np.arange(1, len(cyc) + 1)   # 1 ps of lambda time per cycle per rung
        k = int(0.75 * len(cyc))
        tail = [c["pKa"] for c in cyc[k:]]
        out["runs"][r] = dict(cycles=len(cyc), lambda_ps=float(len(cyc)), wall_h=cyc[-1]["wall_h"],
                              pKa=cyc[-1]["pKa"], hill=cyc[-1]["n"], frac=cyc[-1]["frac"],
                              drift=max(tail) - min(tail), acceptance=float(np.mean(list(acc.values()))) if acc else None,
                              trace_t=t[::5].tolist(), trace_pKa=[c["pKa"] for c in cyc][::5],
                              trace_wall=[c["wall_h"] for c in cyc][::5])
        # Each rank is one walker (its pH changes on exchange); lambda moves only in the CPU segments,
        # 1 ps per cycle, so a rank's lambda time is the number of cycles (ps).
        ntr = sum(transitions(v) for v in lam.values())
        out["runs"][r]["transitions_per_ns"] = ntr / (len(lam) * len(cyc) / 1000.0) if lam else None
        out["runs"][r]["lambda_samples_per_ps"] = (np.mean([len(v) for v in lam.values()]) / len(cyc)) if lam else None
        finals.append(cyc[-1]["frac"])
        print(f"run{r}: {len(cyc)} cycles ({len(cyc) / 1000:.2f} ns lambda per rung, {len(cyc) * 0.01 * 8:.0f} ns total), "
              f"wall {cyc[-1]['wall_h']:.0f} h, pKa {cyc[-1]['pKa']:.2f} (n {cyc[-1]['n']:.2f}), drift last 25% "
              f"{max(tail) - min(tail):.2f}, acceptance {out['runs'][r]['acceptance']}, "
              f"transitions/ns {out['runs'][r]['transitions_per_ns']} (lambda samples/ps "
              f"{out['runs'][r]['lambda_samples_per_ps']})")
    f = np.mean(finals, axis=0)
    (n, pka), cov = curve_fit(hh, PH, f, p0=[1, 4], bounds=([0, -1], [2, 20]))
    sd = float(np.std([v["pKa"] for v in out["runs"].values()], ddof=1))
    out["pooled"] = dict(pKa=float(pka), hill=float(n), fit_err=float(np.sqrt(cov[1, 1])), sd_runs=sd,
                         se_runs=sd / np.sqrt(len(out["runs"])), frac=f.tolist(), pH=PH)
    print(f"pooled: pKa {pka:.2f} (fit ± {np.sqrt(cov[1, 1]):.2f}), Hill {n:.2f}; run SD {sd:.2f}, "
          f"SE {sd / np.sqrt(len(out['runs'])):.2f}")
    json.dump(out, open(sys.argv[1], "w"), indent=1)


if __name__ == "__main__":
    main()
