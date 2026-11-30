#!/usr/bin/env python3
"""Theta free-energy profile conditioned on the current hysteresis state (P: last edge visited
lambda>0.8, D: last edge visited lambda<0.2). Also the tautomer lambda in each state.
Usage: python3 -I state_profile.py <equil_ps> <run dirs...>  (pooled per method)"""
import math, os, re, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import analyze_phafed_test as A
def taut(path):
    out = []
    with open(path) as f:
        for line in f:
            if "Tautomer Lambdas:" in line:
                out.append(float(line.split(":", 1)[1].replace(",", " ").split()[0]))
    return out
NB = 10
groups = {}
for d in sys.argv[2:]:
    base = os.path.basename(d.rstrip("/")); mode = "afed" if base.startswith("afed") else "cphmd"
    ke, lam, n = A.parse_run(d, mode)
    rep = max(1, round(ke[-1][0] / max(1, len(lam) - 1)))
    lam = lam[1 + int(float(sys.argv[1]) * 1000) // rep:]
    T = 2 * sum(k for s, k in ke) / len(ke) / ((n or 2) * A.KB)
    st, states = None, []
    for x in lam:
        st = "P" if x > 0.8 else ("D" if x < 0.2 else st); states.append(st)
    g = groups.setdefault(re.sub(r"_r\d+$", "", base), dict(rows=[], T=[]))
    g["rows"] += list(zip(lam, states)); g["T"].append(T)
for label, g in groups.items():
    kt = A.KB * sum(g["T"]) / len(g["T"])
    print(f"\n### {label}  (kT_dyn = {kt:.2f} kcal/mol)   A_theta in units of kT, per conditioning state")
    print("  theta(deg)  lambda        P-state   D-state")
    prof = {}
    for s in ("P", "D"):
        th = [math.asin(math.sqrt(min(1, max(0, x)))) for x, z in g["rows"] if z == s]
        h = [0] * NB
        for a in th: h[min(NB - 1, int(a / (math.pi / 2) * NB))] += 1
        m = max(h); prof[s] = [(-math.log(c / m)) if c else float("inf") for c in h]
        prof[s + "n"] = len(th)
    for i in range(NB):
        l0, l1 = math.sin(math.radians(9 * i)) ** 2, math.sin(math.radians(9 * (i + 1))) ** 2
        print(f"  {9*i:3d}-{9*(i+1):<3d}    {l0:.2f}-{l1:.2f}   {prof['P'][i]:7.2f}   {prof['D'][i]:7.2f}")
    print(f"  samples: P {prof['Pn']}, D {prof['Dn']}")
