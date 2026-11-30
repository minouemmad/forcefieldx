#!/usr/bin/env python3
"""Extend the pH-AFED CPU titration (pH 1.44-5.44 x 4 replicas) to 3 ns: delete each chain's held
standbys and submit a TOTAL=3 ns resume.job chain held on the chain's active job (or now if done).
Usage: python3 -I extend3.py [--dry-run]"""
import re
import subprocess
import sys

DRY = "--dry-run" in sys.argv
BASE = "MODE=afed,MASS=150000,FRIC=0,TTEMP=1500,TOTAL=3000000"


def jobs():
    out = subprocess.run(["qstat", "-u", subprocess.getoutput("whoami")], capture_output=True, text=True).stdout
    return [(v[0], v[2], v[4]) for v in (l.split() for l in out.splitlines()[2:]) if len(v) >= 5]


def qsub(args):
    if DRY:
        return "DRY"
    return subprocess.run(["qsub", "-terse"] + args, capture_output=True, text=True).stdout.strip()


def extend(name, pattern, v, rows):
    mine = [(j, s) for j, n, s in rows if re.fullmatch(pattern, n)]
    active = [j for j, s in mine if not s.startswith("h")]
    held = [j for j, s in mine if s.startswith("h")]
    if held and not DRY:
        subprocess.run(["qdel"] + held, capture_output=True)
    prev = qsub((["-hold_jid", active[0]] if active else []) + ["-N", name, "-v", v, "resume.job"])
    first = prev
    for c in range(1, 5):
        prev = qsub(["-hold_jid", prev, "-N", f"{name}c{c}", "-v", v, "resume.job"])
    print(f"{name}: {'after ' + active[0] if active else 'now'} -> {first} (deleted {len(held)} held)", flush=True)


def main():
    rows = jobs()
    for ph in ("1.44", "2.44", "4.44", "5.44"):
        for r in (1, 2, 3, 4):
            extend(f"A{ph}r{r}M", rf"A{ph}r{r}(c\d|L|Lc\d)?",
                   f"{BASE},PH={ph},RUNDIR=prod/afed_nhc_m150000_T1500_t0.5_b2.4_pH{ph}_r{r},FFXDIR=ffx-nhc", rows)
    for r in (1, 2, 3, 4):   # pH 3.44 replicas (force-logging build, as for their first 2 ns)
        extend(f"N150k{r}M", rf"N150k{r}(c\d|x\d)?",
               f"{BASE},PH=3.44,RUNDIR=prod/afed_nhc_m150000_T1500_t0.5_b2.4_r{r},FFXDIR=ffx-diag", rows)


if __name__ == "__main__":
    main()
