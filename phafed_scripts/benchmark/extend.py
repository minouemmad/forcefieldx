#!/usr/bin/env python3
"""Extend the titration runs that have not converged.

CPU runs (resume.job): delete the held 1 ns standbys of each chain and submit a TOTAL=2 ns chain
(main + 4 standbys) held on the chain's active job, or right away if the run has finished; the
new chain resumes from the restart files. GPU-cycle runs (gpu_test.job): submit one continuation
of CYCLES more cycles held on the run's current job, if any (continues into afed_gpu.partNN.out).
Usage: python3 -I extend.py [--dry-run]"""
import re
import subprocess
import sys

DRY = "--dry-run" in sys.argv
AFED = "MODE=afed,MASS=150000,FRIC=0,TTEMP=1500,FFXDIR=ffx-nhc"
CPHMD = "MODE=cphmd,MASS=5,FRIC=0.5"


def jobs():
    out = subprocess.run(["qstat", "-u", subprocess.getoutput("whoami")], capture_output=True, text=True).stdout
    rows = []
    for line in out.splitlines()[2:]:
        v = line.split()
        if len(v) >= 5:
            rows.append((v[0], v[2], v[4]))
    return rows


def qsub(args):
    if DRY:
        print("qsub", " ".join(args))
        return "DRY"
    return subprocess.run(["qsub", "-terse"] + args, capture_output=True, text=True).stdout.strip()


def chain(name, rows):
    mine = [(j, n, s) for j, n, s in rows if n == name or re.fullmatch(re.escape(name) + r"c\d", n)]
    active = [j for j, n, s in mine if not s.startswith("h")]
    held = [j for j, n, s in mine if s.startswith("h")]
    return (active[0] if active else None), held


def extend_cpu(name, rundir, v, rows):
    active, held = chain(name, rows)
    if held and not DRY:
        subprocess.run(["qdel"] + held, capture_output=True)
    v = f"{v},RUNDIR={rundir},TOTAL=2000000"
    prev = qsub((["-hold_jid", active] if active else []) + ["-N", name + "L", "-v", v, "resume.job"])
    first = prev
    for c in range(1, 5):
        prev = qsub(["-hold_jid", prev, "-N", f"{name}Lc{c}", "-v", v, "resume.job"])
    print(f"{name}: {'after ' + active if active else 'now'} -> {first} (deleted {len(held)} held)")


def extend_gpu(name, rundir, mode, ph, rows, cycles=400):
    active, _ = chain(name, rows)
    j = qsub((["-hold_jid", active] if active else []) +
             ["-N", name + "x", "-v", f"MODE={mode},RUNDIR={rundir},PH={ph},CYCLES={cycles}", "gpu_test.job"])
    print(f"{name}: GPU +{cycles} cycles {'after ' + active if active else 'now'} -> {j}")


def main():
    rows = jobs()
    for ph in ("1.44", "2.44", "4.44", "5.44"):
        for r in (1, 2, 3, 4):
            extend_cpu(f"A{ph}r{r}", f"prod/afed_nhc_m150000_T1500_t0.5_b2.4_pH{ph}_r{r}", f"{AFED},PH={ph}", rows)
            extend_cpu(f"C{ph}r{r}", f"prod/cphmd_b2.4_pH{ph}_r{r}", f"{CPHMD},PH={ph}", rows)
    for r in (1, 2, 3, 4):   # CpHMD pH 3.44 (pH-AFED pH 3.44 r1-r4 already run to 2 ns)
        extend_cpu(f"C3.44r{r}", f"prod/cphmd_b2.4_r{r}", f"{CPHMD},PH=3.44", rows)
    for ph in ("1.44", "2.44", "3.44", "4.44", "5.44"):
        for r in (1, 2):
            if ph == "3.44" and r == 1:
                extend_gpu("gpuAFED", "prod/gpu_afed_nhc_m150000_T1500_t0.5_b2.4_r1", "afed", ph, rows)
            else:
                extend_gpu(f"G{ph}r{r}", f"prod/gpu_afed_nhc_m150000_T1500_t0.5_b2.4_pH{ph}_r{r}", "afed", ph, rows)
            extend_gpu(f"GC{ph}r{r}", f"prod/gpu_cphmd_b2.4_pH{ph}_r{r}", "cphmd", ph, rows)


if __name__ == "__main__":
    main()
