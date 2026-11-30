#!/usr/bin/env python3
"""Barrier recrossing statistics for the Asp titration lambda: real runs vs the 1-D toy.

An "excursion" starts when lambda leaves its committed end state (0.2/0.8 hysteresis, as in
analyze_phafed_test.py) and ends when it either returns to that end (failed) or reaches the other
end (transition). For each excursion we note whether it reached the barrier top (lambda = 0.5).
Reported per setting:
  exc/ns       excursions per ns
  P(top)       fraction of excursions that reach lambda = 0.5
  P(cross|top) fraction of barrier-top excursions that complete the transition
               (~0.5 for a diffusive or ballistic crossing of a flat-topped bias; much less means
               lambda is pushed back from the top, i.e. recrossing)
  mid ps/exc   mean time per excursion spent between 0.2 and 0.8
Usage: python3 -I recross.py real <equil_ps> <run dirs...>
       python3 -I recross.py toy"""
import os
import re
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))


class Excursions:
    """Streaming excursion counter over nw independent lambda trajectories."""

    def __init__(self, lam0, dt_ps):
        lam0 = np.atleast_1d(np.asarray(lam0, float))
        self.dt = dt_ps
        self.state = np.where(lam0 > 0.5, 1, 0)
        self.inexc = (lam0 >= 0.2) & (lam0 <= 0.8)
        self.top = np.zeros(lam0.shape, bool)
        self.n_exc = self.n_top = self.n_cross = self.n_top_cross = 0
        self.mid_steps = 0
        self.steps = 0
        self.nw = lam0.size

    def update(self, lam):
        lam = np.atleast_1d(np.asarray(lam, float))
        self.steps += 1
        mid = (lam >= 0.2) & (lam <= 0.8)
        self.mid_steps += np.count_nonzero(mid)
        start = mid & ~self.inexc
        self.n_exc += np.count_nonzero(start)
        self.top[start] = False
        self.inexc |= start
        past = np.where(self.state == 0, lam >= 0.5, lam <= 0.5)
        newtop = self.inexc & past & ~self.top
        self.n_top += np.count_nonzero(newtop)
        self.top |= newtop
        back = self.inexc & np.where(self.state == 0, lam < 0.2, lam > 0.8)
        over = self.inexc & np.where(self.state == 0, lam > 0.8, lam < 0.2)
        self.n_cross += np.count_nonzero(over)
        self.n_top_cross += np.count_nonzero(over & self.top)
        self.state = np.where(over, 1 - self.state, self.state)
        done = back | over
        self.inexc &= ~done
        self.top &= ~done

    def summary(self):
        ns = self.steps * self.dt * self.nw / 1000.0
        e = max(self.n_exc, 1)
        return dict(ns=ns, exc_per_ns=self.n_exc / ns, cross_per_ns=self.n_cross / ns,
                    p_top=self.n_top / e, p_cross_top=self.n_top_cross / max(self.n_top, 1),
                    mid_ps=self.mid_steps * self.dt / e, n_exc=self.n_exc, n_top=self.n_top,
                    n_cross=self.n_cross)


def line(label, s):
    return (f"{label:32s} {s['ns']:6.2f} {s['n_exc']:5d} {s['exc_per_ns']:8.0f} {s['n_top']:5d} "
            f"{s['p_top']:7.2f} {s['n_cross']:5d} {s['p_cross_top']:9.2f} {s['cross_per_ns']:9.1f} "
            f"{s['mid_ps']:8.2f}")


HEAD = (f"{'setting':32s} {'ns':>6s} {'exc':>5s} {'exc/ns':>8s} {'top':>5s} {'P(top)':>7s} "
        f"{'cross':>5s} {'P(x|top)':>9s} {'cross/ns':>9s} {'midps/ex':>8s}")


def real(equil_ps, dirs):
    import analyze_phafed_test as A
    groups = {}
    print(HEAD)
    for d in dirs:
        base = os.path.basename(d.rstrip("/"))
        mode = "cphmd" if base.startswith("cphmd") else "afed"
        parsed = A.parse_run(os.path.relpath(d, A.HERE), mode)
        if parsed is None:
            continue
        ke, lam, _ = parsed
        total = ke[-1][0]
        dt_ps = total / max(1, len(lam) - 1) / 1000.0
        skip = int(round(equil_ps / dt_ps))
        lam = np.asarray(lam[skip:], float)
        if lam.size < 2:
            continue
        ex = Excursions(lam[0], dt_ps)
        for x in lam[1:]:
            ex.update(x)
        s = ex.summary()
        print(line(base, s))
        groups.setdefault(re.sub(r"_r\d+$", "", base), []).append(ex)
    print("\npooled")
    print(HEAD)
    for g, exs in groups.items():
        tot = Excursions([0.0], exs[0].dt)
        tot.nw = 1
        for e in exs:
            for k in ("n_exc", "n_top", "n_cross", "n_top_cross", "mid_steps", "steps"):
                setattr(tot, k, getattr(tot, k) + getattr(e, k))
        print(line(g, tot.summary()))


def toy():
    import toy_nhc as T
    C, KBG = T.C, T.KBG
    print(HEAD)
    for kind, mass, p, T_l in (("langevin", 5, 0.5, 298), ("langevin", 750, 5.0, 750),
                               ("langevin", 7500, 5.0, 750), ("langevin", 7500, 0.5, 750),
                               ("nhc", 750, 0.5, 750), ("nhc", 7500, 0.5, 750)):
        rng = np.random.default_rng(3)
        nw, dt, ps, mag = 200, 0.001, 100, 2.39
        kT = KBG * T_l
        x = np.where(rng.random(nw) < 0.5, 0.2, np.pi / 2 - 0.2)
        v = rng.normal(0, np.sqrt(kT / mass), nw)
        xi = np.zeros((4, nw))
        Q = kT * p ** 2
        c1 = np.exp(-p * dt)
        c2 = np.sqrt((1 - c1 ** 2) * kT / mass)
        f = T.force(x, mag)
        ex = Excursions(np.sin(x) ** 2, dt * 10)
        for step in range(int(ps / dt)):
            if kind == "nhc":
                v = T.nhc_half(v, xi, mass, kT, Q, dt)
                v += 0.5 * dt * C * f / mass
                x += dt * v
                f = T.force(x, mag)
                v += 0.5 * dt * C * f / mass
                v = T.nhc_half(v, xi, mass, kT, Q, dt)
            else:
                v += 0.5 * dt * C * f / mass
                x += 0.5 * dt * v
                v = c1 * v + c2 * rng.normal(size=nw)
                x += 0.5 * dt * v
                f = T.force(x, mag)
                v += 0.5 * dt * C * f / mass
            if step % 10 == 9:   # sample every 10 fs, as the real runs log lambda
                ex.update(np.sin(x) ** 2)
        print(line(f"toy {kind} m{mass} {p} {T_l}K", ex.summary()), flush=True)


if __name__ == "__main__":
    if sys.argv[1] == "toy":
        toy()
    else:
        real(float(sys.argv[2]), sys.argv[3:])
