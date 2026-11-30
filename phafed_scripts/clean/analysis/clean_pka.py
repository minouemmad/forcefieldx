#!/usr/bin/env python3
"""Preliminary pKa + convergence for the clean set (ASP/GLU x cphmd/afed x pH x r1-4).
Lambda: '  Titration Lambdas: x,' every 10 steps of each 1000-step CPU segment (100 samples / 10 ps cycle).
FFX: lambda 1 = protonated. Deprot fraction = N(lam<=lo)/(N(lam<=lo)+N(lam>=hi)), cutoffs 0.1/0.9 and 0.2/0.8.
pH-AFED also reweighted to 298 K (n = 1500/298): ratio^n and density^n, as in ../../reweight.py.
Convergence per estimator (user criterion): |pKa(all data) - pKa(first 75% of each run)| < 0.1 and
replica SE <= 0.1; a set is converged when every estimator is, with every run >= MIN_NS.
Parsed lambdas of finished part files are cached next to them (prod.partNN.lam.npz).
Usage: python3 -I clean_pka.py <clean_dir> <discard_ns> <out.json> [min_ns]"""
import glob, json, math, os, re, sys
import numpy as np

C, DISCARD, OUT = sys.argv[1], float(sys.argv[2]), sys.argv[3]
MIN_NS = float(sys.argv[4]) if len(sys.argv) > 4 else 5.0
SPC = 100
NS_PER_CYC = 0.010
N_RW = 1500.0 / 298.0
LAMRE = re.compile(r"Titration Lambdas:\s*([-\d.]+)")
TOL_DRIFT, TOL_SE = 0.1, 0.1


def parse(f):
    part, pc = [], 0
    with open(f, errors="replace") as fh:
        for line in fh:
            if "Titration Lambdas" in line:
                m = LAMRE.search(line)
                if m: part.append(float(m.group(1)))
            elif "Completed     9000 time steps" in line:
                pc += 1
    return np.asarray(part[:pc * SPC]), pc


def read(d):
    parts = sorted(glob.glob(os.path.join(d, "prod.part*.out")))
    lam, cyc = [], 0
    for i, f in enumerate(parts):
        cache = f[:-4] + ".lam.npz"
        if os.path.exists(cache) and os.path.getmtime(cache) >= os.path.getmtime(f):
            z = np.load(cache); a, pc = z["lam"], int(z["cyc"])
        else:
            a, pc = parse(f)
            if i < len(parts) - 1:          # only finished parts are cached
                np.savez(cache, lam=a, cyc=pc)
        lam.append(a); cyc += pc
    return (np.concatenate(lam) if lam else np.zeros(0)), cyc


def rw(lam, n, nbins=60):
    th = np.arcsin(np.sqrt(np.clip(lam, 0, 1)))
    hi, lo = np.count_nonzero(lam < 0.2), np.count_nonzero(lam > 0.8)
    r = hi / max(lo, 1)
    ratio = r ** n / (1 + r ** n) if r > 0 else 0.0
    h, e = np.histogram(th, bins=nbins, range=(0, math.pi / 2))
    c = 0.5 * (e[1:] + e[:-1]); lc = np.sin(c) ** 2
    p = (h / max(h.max(), 1)) ** n
    return float(ratio), float(p[lc < 0.2].sum() / max(p[lc > 0.8].sum() + p[lc < 0.2].sum(), 1e-300))


def est(lam, M):
    out = {}
    for tag, lo, hi in (("c10", 0.1, 0.9), ("c20", 0.2, 0.8)):
        dn, pn = np.count_nonzero(lam <= lo), np.count_nonzero(lam >= hi)
        out[tag] = dn / (dn + pn) if dn + pn else float("nan")
    if M == "afed":
        out["rw_ratio"], out["rw_dens"] = rw(lam, N_RW)
    return out


def transitions(lam, lo=0.1, hi=0.9):
    s, t = 0, 0
    for x in lam:
        if x <= lo:
            if s == 1: t += 1
            s = -1
        elif x >= hi:
            if s == -1: t += 1
            s = 1
    return t


def hill(fd):
    fd = {p: f for p, f in fd.items() if not math.isnan(f)}
    ph = np.array(sorted(fd)); f = np.array([min(max(fd[p], 1e-4), 1 - 1e-4) for p in ph])
    if len(ph) < 3: return float("nan"), float("nan")
    pk = np.arange(1.0, 8.0, 0.01)[:, None, None]; n = np.arange(0.1, 3.01, 0.02)[None, :, None]
    r = np.sum((f - 1 / (1 + 10 ** (n * (pk - ph)))) ** 2, axis=2)
    i, j = np.unravel_index(np.argmin(r), r.shape)
    return float(pk[i, 0, 0]), float(n[0, j, 0])


res = {}
for R in ("ASP", "GLU"):
    for M in ("cphmd", "afed"):
        for d in sorted(glob.glob(f"{C}/{R}/{M}/pH*_r*")):
            m = re.search(r"pH([\d.]+)_r(\d+)$", d)
            lam, cyc = read(d)
            prod = lam[int(round(DISCARD / NS_PER_CYC)) * SPC:]
            ent = {"pH": float(m.group(1)), "r": int(m.group(2)), "cycles": cyc, "ns": cyc * NS_PER_CYC,
                   "nprod": int(len(prod))}
            if len(prod) >= 10 * SPC:
                h = np.array_split(prod, 2)
                ent.update(full=est(prod, M), h1=est(h[0], M), h2=est(h[1], M),
                           q75=est(prod[:int(0.75 * len(prod))], M),
                           mixed20=float(np.mean((prod > 0.2) & (prod < 0.8))),
                           trans_per_ns=transitions(prod) / (len(prod) / SPC * NS_PER_CYC))
            res.setdefault(f"{R}/{M}", []).append(ent)

summary = {}
for key, runs in res.items():
    good = [e for e in runs if "full" in e]
    names = list(good[0]["full"]) if good else []
    phs = sorted({e["pH"] for e in good})
    S = {"runs": len(runs), "with_data": len(good), "ns_min": min(e["ns"] for e in runs),
         "ns_max": max(e["ns"] for e in runs), "ns_mean": float(np.mean([e["ns"] for e in runs])),
         "done_5ns": sum(e["ns"] >= 4.999 for e in runs),
         "trans_per_ns": float(np.mean([e["trans_per_ns"] for e in good])) if good else None,
         "mixed20": float(np.mean([e["mixed20"] for e in good])) if good else None}
    pooled_fit = lambda nm, part: hill({p: float(np.nanmean([e[part][nm] for e in good if e["pH"] == p])) for p in phs})
    allconv = bool(good) and S["ns_min"] >= MIN_NS
    for nm in names:
        pk, n = pooled_fit(nm, "full")
        per = []
        for r in sorted({e["r"] for e in good}):
            fd = {e["pH"]: e["full"][nm] for e in good if e["r"] == r}
            if len(fd) >= 4: per.append(hill(fd)[0])
        se = float(np.std(per, ddof=1) / math.sqrt(len(per))) if len(per) > 1 else float("inf")
        q75 = pooled_fit(nm, "q75")[0]
        drift = abs(pk - q75)
        conv = drift < TOL_DRIFT and se <= TOL_SE
        allconv = allconv and conv
        S[nm] = {"pKa": pk, "n": n, "rep_pKa": per, "SE": se, "q75": q75, "drift": drift, "converged": conv,
                 "half1": pooled_fit(nm, "h1")[0], "half2": pooled_fit(nm, "h2")[0],
                 "frac": {p: float(np.nanmean([e["full"][nm] for e in good if e["pH"] == p])) for p in phs}}
    S["converged"] = allconv
    summary[key] = S

json.dump({"discard_ns": DISCARD, "min_ns": MIN_NS, "runs": res, "summary": summary}, open(OUT, "w"), indent=1)
for key, S in summary.items():
    print(f"== {key}: {S['with_data']}/{S['runs']} with data, {S['done_5ns']} at >=5 ns, ns {S['ns_min']:.2f}-"
          f"{S['ns_max']:.2f} (mean {S['ns_mean']:.2f}); transitions/ns {S['trans_per_ns']:.2f}; "
          f"mixed {S['mixed20']:.2f}; SET CONVERGED: {S['converged']}")
    for nm in ("c10", "c20", "rw_ratio", "rw_dens"):
        if nm in S:
            s = S[nm]
            print(f"  {nm:9s} pKa {s['pKa']:.2f} n {s['n']:.2f} reps {['%.2f' % x for x in s['rep_pKa']]} SE {s['SE']:.2f}"
                  f"  75%->100% {s['q75']:.2f}->{s['pKa']:.2f} (drift {s['drift']:.2f})  half1 {s['half1']:.2f}"
                  f" half2 {s['half2']:.2f}  conv {s['converged']}")
            print("            frac " + " ".join(f"{p}:{f:.2f}" for p, f in s["frac"].items()))
for key, runs in res.items():
    print("--", key, " ".join(f"{e['pH']}r{e['r']}:{e['ns']:.2f}" for e in runs))
