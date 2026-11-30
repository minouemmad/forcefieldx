#!/usr/bin/env python3
"""Correlate Asp4 protonation state with its side-chain dihedrals and intramolecular H-bonds.

For each run dir (prod/<mode>_...), joins the .arc frames of all resume.job attempts (dropping
frames an interrupted attempt wrote after its last restart, as analyze_phafed_test.py does for
lambda), and pairs each frame with the titration state at that step:
  P = protonated (last visited lambda > 0.8), D = deprotonated (last visited lambda < 0.2).
Reports chi1 = N-CA-CB-CG and chi2 = CA-CB-CG-OD1 rotamer populations per state, the shortest
OD...backbone HN distance, and a one-character-per-frame timeline of state vs chi1 rotamer.
Usage: python3 -I dihedral_corr.py <equil_ps> <run dirs...>
"""
import math
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import analyze_phafed_test as A  # noqa: E402

# 1-based atom indices in ASP_penta (Tinker xyz order, checked against the .arc connectivity).
N, CA, CB, CG, OD1, OD2 = 37, 28, 29, 30, 39, 40
BACKBONE_HN = [10, 20, 31, 44, 54, 62]
WANT = {N, CA, CB, CG, OD1, OD2, *BACKBONE_HN}
NATOMS = 6345
FRAME_STEPS = 10000  # -w 10.0 ps at dt = 1 fs


def dihedral(p0, p1, p2, p3):
    b0 = [p0[i] - p1[i] for i in range(3)]
    b1 = [p2[i] - p1[i] for i in range(3)]
    b2 = [p3[i] - p2[i] for i in range(3)]
    n1 = math.sqrt(sum(x * x for x in b1))
    b1 = [x / n1 for x in b1]
    v = [b0[i] - sum(b0[j] * b1[j] for j in range(3)) * b1[i] for i in range(3)]
    w = [b2[i] - sum(b2[j] * b1[j] for j in range(3)) * b1[i] for i in range(3)]
    x = sum(v[i] * w[i] for i in range(3))
    c = [b1[1] * v[2] - b1[2] * v[1], b1[2] * v[0] - b1[0] * v[2], b1[0] * v[1] - b1[1] * v[0]]
    y = sum(c[i] * w[i] for i in range(3))
    return math.degrees(math.atan2(y, x))


def dist(a, b):
    return math.sqrt(sum((a[i] - b[i]) ** 2 for i in range(3)))


def read_frames(arc):
    """Yield {atom index: xyz} for the atoms in WANT, frame by frame.

    XPH frames are: header, box line, NATOMS atom lines, then a variable "ESV" block, so frames are
    split on the header line rather than by a fixed line count."""
    header = re.compile(rf"^\s*{NATOMS}\s+\S+\s+Lambda:")
    xyz, idx = None, 0
    with open(arc) as f:
        for line in f:
            if header.match(line):
                if xyz is not None:
                    yield xyz
                xyz, idx = {}, -1  # next line is the box
                continue
            if xyz is None:
                continue
            idx += 1
            if 1 <= idx <= NATOMS and idx in WANT:
                p = line.split()
                xyz[idx] = (float(p[2]), float(p[3]), float(p[4]))
    if xyz is not None:
        yield xyz


def frame_steps(rundir, mode):
    """Per attempt: (archive it appended to, [(global step, keep), ...]).

    FFX starts a new archive (.arc, .arc_2, ...) for each attempt, named in that attempt's log."""
    parts = sorted(p for p in os.listdir(rundir) if p.startswith(mode + ".part") and p.endswith(".out"))
    out, offset = [], 0
    for p in parts:
        path = os.path.join(rundir, p)
        done = A.last_restart_step(path)
        step, arc, frames = 0, None, []
        with open(path) as f:
            for line in f:
                if line.startswith("STEP "):
                    step = int(line.split()[1])
                elif "Archive file:" in line:
                    arc = line.split(":", 1)[1].strip()
                elif "Appended to XPH archive" in line:
                    s = int(round(step / FRAME_STEPS)) * FRAME_STEPS
                    frames.append((offset + s, s <= done and done > 0))
        if frames:
            out.append((arc, frames))
        offset += done
    return out


def rotamer(chi):
    # Standard chi1 labels: g+ ~ +60, t ~ 180, g- ~ -60.
    if 0 <= chi < 120:
        return "g+"
    if -120 <= chi < 0:
        return "g-"
    return "t"


def run(rundir, equil_ps):
    base = os.path.basename(rundir.rstrip("/"))
    mode = "afed" if base.startswith("afed") else "cphmd"
    parsed = A.parse_run(os.path.relpath(rundir, A.HERE), mode)
    if parsed is None:
        print(f"{base}: no data")
        return []
    ke, lam, _ = parsed
    total = ke[-1][0]
    report = max(1, round(total / max(1, len(lam) - 1)))
    # Hysteresis state at every lambda sample.
    state, states = None, []
    for x in lam:
        state = "P" if x > 0.8 else ("D" if x < 0.2 else state)
        states.append(state)
    steps = frame_steps(rundir, mode)
    rows = []
    pairs = []
    for arc, frames in steps:
        got = list(read_frames(arc))
        if len(got) != len(frames):
            print(f"  WARNING {arc}: {len(got)} frames in file, {len(frames)} appends in log")
        pairs += list(zip(frames, got))
    for (gstep, keep), xyz in pairs:
        if not keep or gstep <= equil_ps * 1000 or gstep // report >= len(states):
            continue
        s = states[gstep // report]
        if s is None:
            continue
        chi1 = dihedral(xyz[N], xyz[CA], xyz[CB], xyz[CG])
        chi2 = dihedral(xyz[CA], xyz[CB], xyz[CG], xyz[OD1])
        hb = min(dist(xyz[o], xyz[h]) for o in (OD1, OD2) for h in BACKBONE_HN)
        rows.append(dict(step=gstep, state=s, chi1=chi1, chi2=chi2, hb=hb))
    return rows


def table(label, rows):
    print(f"\n### {label}: {len(rows)} frames")
    for st in ("P", "D"):
        sub = [r for r in rows if r["state"] == st]
        if not sub:
            print(f"  {st}: 0 frames")
            continue
        rot = {k: sum(1 for r in sub if rotamer(r["chi1"]) == k) / len(sub) for k in ("g+", "t", "g-")}
        c2 = sum(1 for r in sub if abs(r["chi2"]) < 90) / len(sub)
        hb = sum(1 for r in sub if r["hb"] < 2.5) / len(sub)
        print(f"  {st}: {len(sub):4d} frames  chi1 g+ {rot['g+']:.2f}  t {rot['t']:.2f}  g- {rot['g-']:.2f}"
              f"   |chi2|<90 {c2:.2f}   OD..HN<2.5A {hb:.2f}")
    # Fraction deprotonated within each chi1 rotamer.
    parts = []
    for k in ("g+", "t", "g-"):
        sub = [r for r in rows if rotamer(r["chi1"]) == k]
        if sub:
            parts.append(f"{k}: {sum(1 for r in sub if r['state'] == 'D') / len(sub):.2f} (n={len(sub)})")
    print("  deprotonated fraction by chi1 rotamer -> " + ", ".join(parts))
    hb_yes = [r for r in rows if r["hb"] < 2.5]
    hb_no = [r for r in rows if r["hb"] >= 2.5]
    if hb_yes and hb_no:
        print(f"  deprotonated fraction with OD..HN H-bond {sum(r['state'] == 'D' for r in hb_yes) / len(hb_yes):.2f}"
              f" (n={len(hb_yes)}), without {sum(r['state'] == 'D' for r in hb_no) / len(hb_no):.2f} (n={len(hb_no)})")


if __name__ == "__main__":
    equil = float(sys.argv[1])
    groups = {}
    for d in sys.argv[2:]:
        rows = run(d, equil)
        name = os.path.basename(d.rstrip("/"))
        code = {"g+": "+", "t": "t", "g-": "-"}
        print(f"\n{name}  ({len(rows)} frames, 10 ps each)")
        print("  state: " + "".join(r["state"] for r in rows))
        print("  chi1 : " + "".join(code[rotamer(r["chi1"])] for r in rows))
        print("  Hbond: " + "".join("h" if r["hb"] < 2.5 else "." for r in rows))
        if rows:
            c1 = sorted(r["chi1"] for r in rows)
            print(f"  chi1 range {c1[0]:.0f} .. {c1[-1]:.0f} deg, median {c1[len(c1) // 2]:.0f}")
        table(name, rows)
        groups.setdefault(re.sub(r"_r\d+$", "", name), []).extend(rows)
    for label, rows in groups.items():
        table(label + " (pooled)", rows)
