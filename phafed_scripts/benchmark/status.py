#!/usr/bin/env python3
"""Current pKa, Hill n, replicas and lambda time of every set, for the deck's data-update slide.
Asp sets use the core windows (pH 1.44-5.44); fits and errors as in figs_paper.py.
Usage: python3 -I status.py runs.json <out.json> "<label>" """
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figs_paper as FP
import make_figures as MF
import numpy as np

SETS = [("CpHMD CPU", "Asp CpHMD (CPU)"), ("pH-AFED CPU", "Asp pH-AFED 1500 K (CPU)"),
        ("CpHMD GPU", "Asp CpHMD (CPU/GPU cycle)"), ("pH-AFED GPU", "Asp pH-AFED 1500 K (CPU/GPU cycle)"),
        ("CpHMD CPU pH-REX starts", "Asp CpHMD, pH-REX starts"),
        ("pH-AFED CPU taut298", "Asp pH-AFED 1500 K, taut. 298 K"), ("pH-AFED CPU m300k", "Asp pH-AFED 1500 K, m 300k"),
        ("pH-AFED scan 750 K", "Asp T_λ scan 750 K"), ("pH-AFED scan 1000 K", "Asp T_λ scan 1000 K"),
        ("pH-AFED scan 1500 K", "Asp T_λ scan 1500 K"),
        ("pH-AFED scan 1500 K taut298 matched", "Asp T_λ scan 1500 K, taut. 298 K"),
        ("pH-AFED scan 2500 K", "Asp T_λ scan 2500 K"), ("GLU CpHMD CPU", "GLU CpHMD (CPU)"),
        ("GLU pH-AFED CPU", "GLU pH-AFED 1500 K"),
        ("GLU pH-AFED CPU taut298 matched", "GLU pH-AFED 1500 K, taut. 298 K"), ("GLU pH-AFED 2500 K", "GLU pH-AFED 2500 K"),
        ("pH-AFED barrier 1500 K b5.26", "Asp pH-AFED 1500 K, barrier 5.26"),
        ("pH-AFED barrier 750 K b2.39", "Asp pH-AFED 750 K, barrier 2.39"),
        ("GLU pH-AFED 1500 K GLH 2.0", "GLU pH-AFED 1500 K, GLH bias 2.0")]


def main():
    runs = [r for r in json.load(open(sys.argv[1])) if r["lambda_ps"] >= FP.MIN_PS]
    out = dict(label=sys.argv[3], sets={})
    for m, label in SETS:
        rs = [r for r in runs if r["method"] == m and (m.startswith("GLU") or r["pH"] in FP.CORE_PH)]
        if not rs:
            continue
        fr = MF.fractions(rs, 1e9)
        pka, n, *_ = MF.fit(fr)
        se, _ = MF.bootstrap(fr, nboot=300)
        ps = [r["lambda_ps"] for r in rs]
        out["sets"][m] = dict(label=label, pKa=float(pka), se=float(se), hill=float(n), n_rep=len({r["rep"] for r in rs}),
                              n_pH=len(fr), ps_min=min(ps), ps_max=max(ps), ps_mean=float(np.mean(ps)),
                              trans_per_ns=sum(r["transitions"] for r in rs) / sum(ps) * 1000)
    json.dump(out, open(sys.argv[2], "w"), indent=1)
    for m, v in out["sets"].items():
        print(f"{v['label']:36s} {v['pKa']:.2f} ± {v['se']:.2f}  n {v['hill']:.2f}  {v['n_pH']}x{v['n_rep']}  "
              f"{v['ps_min']:.0f}-{v['ps_max']:.0f} ps")


if __name__ == "__main__":
    main()
