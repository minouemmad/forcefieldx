#!/usr/bin/env python3
"""Kinetic temperature of the peptide and of the titrating side chain, from the velocities in each run's
restart file (one snapshot per run, averaged over the runs of a set). If a hot lambda heats the atoms it
is coupled to, the side chain reads above the 298 K thermostat; water is the control.
Usage: python3 -I heat_check.py"""
import glob
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
KB, CONV = 0.0019872041, 418.4          # kcal/mol/K; amu A^2/ps^2 per kcal/mol
MASS = {"H": 1.008, "C": 12.011, "N": 14.007, "O": 15.999}
P = "prod/afed_nhc_m150000_T1500_t0.5_b2.4"
SETS = [("CpHMD (CPU)", ["prod/cphmd_b2.4_r[1-4]", "prod/cphmd_b2.4_pH*_r*"], "ASP_penta", "ASD"),
        ("pH-AFED 1500 K (CPU)", [P + "_r[1-4]", P + "_pH*_r*"], "ASP_penta", "ASD"),
        ("pH-AFED scan 750 K", ["prod/scan_T750_*"], "ASP_penta", "ASD"),
        ("pH-AFED scan 2500 K", ["prod/scan_T2500_*"], "ASP_penta", "ASD"),
        ("GLU pH-AFED 1500 K", ["prod/glu_afed_m150000_T1500_*"], "GLU_penta", "GLD"),
        ("GLU pH-AFED 2500 K", ["prod/glu_afed_m250000_T2500_*"], "GLU_penta", "GLD")]
BACKBONE = {"N", "H", "CA", "HA", "C", "O"}


def atoms(pdb):
    out = []
    for line in open(pdb):
        if line.startswith(("ATOM", "HETATM")):
            out.append((line[12:16].strip(), line[17:20].strip(), MASS[line[76:78].strip()[:1]]))
    return out


def velocities(dyn, n):
    lines = open(dyn).read().splitlines()
    k = next(i for i, s in enumerate(lines) if "Current Atomic Velocities" in s)
    return np.array([[float(x.replace("D", "E")) for x in s.split()] for s in lines[k + 1:k + 1 + n]])


def temp(v, m, sel):
    return float((m[sel, None] * v[sel] ** 2).sum() / CONV / (3 * sel.sum() * KB))


def main():
    os.chdir(HERE)
    print(f"{'set':24s} {'runs':>4s}  {'titrating side chain':>22s}  {'rest of peptide':>18s}  {'water':>12s}")
    for label, pats, sysn, res in SETS:
        rows = []
        for d in sorted(x for p in pats for x in glob.glob(p)):
            if not os.path.exists(f"{d}/{sysn}.dyn"):
                continue
            at = atoms(f"{d}/{sysn}.pdb")
            m = np.array([a[2] for a in at])
            v = velocities(f"{d}/{sysn}.dyn", len(at))
            pep = np.array([a[1] not in ("HOH", "WAT") for a in at])
            side = np.array([a[1] == res and a[0] not in BACKBONE for a in at])
            rows.append((temp(v, m, side), temp(v, m, pep & ~side), temp(v, m, ~pep), int(side.sum())))
        if not rows:
            continue
        r = np.array(rows)
        se = r[:, :3].std(axis=0, ddof=1) / np.sqrt(len(r))
        print(f"{label:24s} {len(r):4d}  " + "  ".join(f"{r[:, k].mean():7.0f} ± {se[k]:3.0f} K".rjust(w) for k, w in ((0, 22), (1, 18), (2, 12)))
              + f"   ({int(r[0, 3])} side-chain atoms)")


if __name__ == "__main__":
    main()
