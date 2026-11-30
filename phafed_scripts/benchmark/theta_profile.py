#!/usr/bin/env python3
"""Free-energy profile of the titration coordinate, in theta (the dynamical variable) and in lambda.
lambda = sin^2(theta); theta folded to [0, pi/2] via theta = asin(sqrt(lambda)).
A_theta = -k T_dyn ln P(theta) (T_dyn = measured lambda temperature), the landscape the
integrator actually crosses. A_lambda = -k T_dyn ln P(lambda) includes the Jacobian
d(theta)/d(lambda) = 1/(2 sqrt(lambda(1-lambda))), i.e. A_lambda = A_theta + (kT/2) ln(4 lambda(1-lambda)).
Usage: python3 -I theta_profile.py <equil_ps> <run dirs...> (runs of one method are pooled)"""
import math, os, re, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import analyze_phafed_test as A
KB = A.KB
NB = 10
groups = {}
for d in sys.argv[2:]:
    base = os.path.basename(d.rstrip("/"))
    mode = "afed" if base.startswith("afed") else "cphmd"
    ke, lam, n = A.parse_run(d, mode)
    rep = max(1, round(ke[-1][0] / max(1, len(lam) - 1)))
    lam = lam[1 + int(float(sys.argv[1]) * 1000) // rep:]
    t = 2 * sum(k for s, k in ke) / len(ke) / ((n or 2) * KB)
    g = groups.setdefault(re.sub(r"_r\d+$", "", base), dict(lam=[], T=[]))
    g["lam"] += lam; g["T"].append(t)
for label, g in groups.items():
    T = sum(g["T"]) / len(g["T"]); kt = KB * T
    th = [math.asin(math.sqrt(min(1.0, max(0.0, x)))) for x in g["lam"]]
    hth = [0] * NB; hl = [0] * NB
    for a, x in zip(th, g["lam"]):
        hth[min(NB - 1, int(a / (math.pi / 2) * NB))] += 1
        hl[min(NB - 1, int(x * NB))] += 1
    def prof(h):
        m = max(h); return [(-kt * math.log(c / m)) if c else float("inf") for c in h]
    pth, pl = prof(hth), prof(hl)
    print(f"\n### {label}: {len(th)} samples, T_dyn = {T:.0f} K (kT = {kt:.2f} kcal/mol)")
    print("  theta bin (deg)  lambda range      P(theta)  A_theta(kcal) A_theta/kT | lambda bin  A_lambda(kcal)")
    for i in range(NB):
        a0, a1 = 90 * i / NB, 90 * (i + 1) / NB
        l0, l1 = math.sin(math.radians(a0)) ** 2, math.sin(math.radians(a1)) ** 2
        print(f"  {a0:4.0f}-{a1:<4.0f}        {l0:.3f}-{l1:.3f}   {hth[i]/len(th):8.4f}   {pth[i]:8.2f}    {pth[i]/kt:6.2f}   | {i/NB:.1f}-{(i+1)/NB:.1f}    {pl[i]:8.2f}")
    mid = min(pth[3:7]); edge = min(pth[0], pth[-1])
    print(f"  barrier in theta (max of middle bins - min edge): {max(pth[3:7]) - edge:.2f} kcal/mol = {(max(pth[3:7]) - edge)/kt:.2f} kT")
