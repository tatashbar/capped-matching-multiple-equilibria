"""Computed illustration for "Capped matching probabilities and multiple equilibria in the
search and matching model": the set of job values that bounded equilibria can reach.

For a finite Markov chain and the capped Cobb-Douglas technology, the operator
    Phi(X)_i = { y : y in g(v), v in k_i + sum_j P_ij X_j }
maps vectors of intervals to vectors of intervals (the graph g is connected). Starting
from a large box, the iterates decrease and contain every bounded equilibrium; their
limit is the set of attainable job values (the kernel). The program reports the width of
the computed kernel. These are computed values in 40-digit arithmetic (mpmath), not proofs.
Run: python3 -I kernel_iteration.py   (writes ../results/kernel_iteration.out)
"""
import os
import random

import mpmath as mp

mp.mp.dps = 40
OUT = []


def say(*args):
    line = " ".join(str(x) for x in args)
    OUT.append(line)
    print(line)


class Econ:
    def __init__(self, b, tau, alpha, V):
        self.b, self.tau, self.alpha, self.V = mp.mpf(b), mp.mpf(tau), mp.mpf(alpha), mp.mpf(V)
        self.c = (1 - self.alpha) / self.alpha
        self.m = self.b - self.tau
        self.L = self.m * self.V
        self.g1 = self.smooth(mp.mpf(1))

    def p(self, v):
        return (v / self.V) ** self.c

    def smooth(self, v):
        return v * (self.b - self.tau * self.p(v))

    def image(self, lo, hi):
        """min and max of the capped graph over v in [lo, hi]."""
        b, V = self.b, self.V
        cand = []
        for v in (lo, hi):
            if v < 1:
                cand.append(b * v)
            elif v == 1:
                cand += [self.g1, b]
            elif v < V:
                cand.append(self.smooth(v))
            else:
                cand.append(self.m * v)
        if lo <= 1 <= hi:
            cand += [self.g1, b]
        if lo <= V <= hi:
            cand.append(self.L)
        pstar = self.alpha * b / self.tau          # smooth arm maximum where p = alpha b / tau
        if pstar < 1:
            vstar = self.V * pstar ** (1 / self.c)
            if 1 < vstar < V and lo <= vstar <= hi:
                cand.append(self.smooth(vstar))
        return min(cand), max(cand)


def kernel(e, P, k, iters=4000, start=10):
    n = len(k)
    X = [(mp.mpf(-start), mp.mpf(start)) for _ in range(n)]
    for _ in range(iters):
        newX = []
        for i in range(n):
            lo = k[i] + sum(P[i][j] * X[j][0] for j in range(n))
            hi = k[i] + sum(P[i][j] * X[j][1] for j in range(n))
            ylo, yhi = e.image(lo, hi)
            newX.append((max(ylo, X[i][0]), min(yhi, X[i][1])))
        X = newX
    return X


# ---------------------------------------------------------------------------
# 1. The example family of Proposition 1: k1 = 5/8, k0 varies around 1 - L
# ---------------------------------------------------------------------------
e = Econ(mp.mpf(18) / 25, mp.mpf(54) / 125, mp.mpf(1) / 2, mp.mpf(162) / 125)
P = [[mp.mpf(3) / 5, mp.mpf(2) / 5], [mp.mpf(2) / 5, mp.mpf(3) / 5]]
k1 = mp.mpf(5) / 8
say("Example: L =", mp.nstr(e.L, 12), " b =", mp.nstr(e.b, 12), " contact k0 = 1 - L =", mp.nstr(1 - e.L, 12))
say("delta = k0 - (1 - L) | kernel state 0 | kernel state 1 | max width")
for delta in ("-0.05", "-0.01", "-0.001", "0", "0.0001", "0.001", "0.01", "0.05"):
    k0 = 1 - e.L + mp.mpf(delta)
    X = kernel(e, P, [k0, k1])
    w = max(X[0][1] - X[0][0], X[1][1] - X[1][0])
    say(f"{delta:>8} | [{mp.nstr(X[0][0], 8)}, {mp.nstr(X[0][1], 8)}] | "
        f"[{mp.nstr(X[1][0], 8)}, {mp.nstr(X[1][1], 8)}] | {mp.nstr(w, 3)}")

# ---------------------------------------------------------------------------
# 2. Random economies that meet the conditions of Theorem 1: kernel contains [ell, b]
# ---------------------------------------------------------------------------
random.seed(17)
found, tested = 0, 0
while found < 60 and tested < 20000:
    tested += 1
    b = mp.mpf(random.uniform(0.5, 0.95))
    tau = mp.mpf(random.uniform(0.05, float(b) - 0.01))
    alpha = mp.mpf(random.uniform(0.2, 0.8))
    V = mp.mpf(random.uniform(1.01, 1.6))
    ee = Econ(b, tau, alpha, V)
    n = random.choice((1, 2, 3))
    rows = []
    for _ in range(n):
        r = [mp.mpf(random.uniform(0.1, 1)) for _ in range(n)]
        s = sum(r)
        rows.append([x / s for x in r])
    ell = min(ee.g1, ee.L)
    lo_k, hi_k = V - b, 1 - ell
    if lo_k >= hi_k:
        continue
    k = [lo_k + (hi_k - lo_k) * mp.mpf(random.random()) for _ in range(n)]
    X = kernel(ee, rows, k, iters=600)
    ok = all(X[i][0] <= ell + mp.mpf(10) ** -25 and X[i][1] >= b - mp.mpf(10) ** -25 for i in range(n))
    assert ok, ("Theorem 1 kernel check failed", b, tau, alpha, V, k)
    found += 1
say(f"Theorem 1: {found} random economies (1 to 3 states) meeting its conditions; "
    f"in every one the computed kernel contains [ell, b] in every state, ell = min(g(1+), L)")

# ---------------------------------------------------------------------------
# 3. Random economies that meet the conditions of Theorem 2: kernel is a point
# ---------------------------------------------------------------------------
found, tested, worst = 0, 0, mp.mpf(0)
while found < 60 and tested < 200000:
    tested += 1
    b = mp.mpf(random.uniform(0.5, 0.95))
    tau = mp.mpf(random.uniform(0.05, float(b) - 0.01))
    alpha = mp.mpf(random.uniform(0.2, 0.8))
    if not tau < alpha * (1 + b):
        continue
    V = mp.mpf(random.uniform(1.01, 1.6))
    ee = Econ(b, tau, alpha, V)
    ell = min(ee.g1, ee.L)
    n = random.choice((1, 2, 3))
    rows = []
    for _ in range(n):
        r = [mp.mpf(random.uniform(0.1, 1)) for _ in range(n)]
        s = sum(r)
        rows.append([x / s for x in r])
    k = [1 - ell + mp.mpf(random.uniform(0.0005, 0.2)) for _ in range(n)]
    if not (b * min(k) / (1 - b) >= ell):
        continue
    X = kernel(ee, rows, k, iters=3000)
    w = max(X[i][1] - X[i][0] for i in range(n))
    assert w < mp.mpf(10) ** -15, ("Theorem 2 kernel check failed", w)
    worst = max(worst, w)
    found += 1
say(f"Theorem 2: {found} random economies (1 to 3 states) meeting its conditions; "
    f"largest computed kernel width {mp.nstr(worst, 3)}")

here = os.path.dirname(os.path.abspath(__file__))
res = os.path.join(here, "..", "results")
os.makedirs(res, exist_ok=True)
with open(os.path.join(res, "kernel_iteration.out"), "w", encoding="utf-8", newline="\n") as fh:
    fh.write("\n".join(OUT) + "\n")
print("DONE")
