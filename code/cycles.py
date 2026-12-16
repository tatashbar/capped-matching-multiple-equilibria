"""Proposition 2 of the paper. Deterministic version of the example (one state, D = k = 31/50): the stationary
equilibrium and two period-2 equilibria, checked in exact arithmetic (sympy), and the
employment paths of Figure 2.
Run: python3 -I cycles.py   (writes ../results/cycles.out)
"""
import os

import sympy as sp

R = sp.Rational
b, tau, V = R(18, 25), R(54, 125), R(162, 125)
m = b - tau
L = m * V
g1 = b - tau / V                 # g(1+) with alpha = 1/2
k = R(31, 50)
a = R(4, 5)
OUT = []


def say(*args):
    line = " ".join(str(x) for x in args)
    OUT.append(line)
    print(line)


def check(cond, label):
    assert bool(cond), "FAILED: " + label
    say("  ok:", label)


def g(v):
    return v * (b - tau * v / V)


say("one state, k = D =", k, "; b =", b, "tau =", tau, "V =", V, "L =", L, "g(1+) =", g1)
check(k + L <= 1 and k + b >= V and k + L > 0, "Theorem 1 conditions: k + L <= 1, k + b >= V, D + L > 0")

v = sp.symbols("v", positive=True)
# stationary equilibrium on the smooth arm: v = k + g(v)
sols = [s for s in sp.solve(sp.Eq(v, k + g(v)), v) if 1 < s < V]
check(len(sols) == 1, "one stationary solution on (1, V)")
vs = sols[0]
ps = vs / V
say("stationary: v* =", sp.nsimplify(vs), "=", sp.N(vs, 8), " p* =", sp.N(ps, 6), " q* =", sp.N(1 / vs, 6))
check(1 - k < g1 or 1 - k > b, "no stationary equilibrium at the kink (1 - k outside [g(1+), b])")
check(sp.N(abs(b - 2 * tau * vs / V)) < 1, "stationary point: slope of g has absolute value below one")

# cycle A: kink date (v = 1) and worker-cap date (p = 1)
vb_A = (1 - k) / m
ya_A = vb_A - k
pa_A = (b - ya_A) / tau
check(vb_A >= V, f"cycle A: cap date v = (1-k)/(b-tau) = {vb_A} >= V")
check(g1 <= ya_A <= b, f"cycle A: kink date y = {ya_A} in [g(1+), b]")
check(0 < pa_A < V**-1, f"cycle A: kink date p = {pa_A} = {float(pa_A):.6f} in (0, M^2)")
check(k + ya_A > 0 and k + (1 - k) > 0, "cycle A: filled jobs have positive value")
# equilibrium equations: v_t = k + y_{t+1}
check(1 == k + m * vb_A and vb_A == k + ya_A, "cycle A: v_t = k + y_{t+1} at both dates")

# cycle B: kink date and an interior date with g(v) = 1 - k
rootsB = [s for s in sp.solve(sp.Eq(g(v), 1 - k), v) if 1 < s < V]
check(len(rootsB) == 1, "cycle B: one root of g(v) = 1 - k in (1, V)")
vb_B = rootsB[0]
ya_B = vb_B - k
pa_B = (b - ya_B) / tau
pb_B = vb_B / V
check(g1 <= ya_B <= b, f"cycle B: kink date y = {sp.N(ya_B, 8)} in [g(1+), b]")
check(0 < pa_B < 1 / V, f"cycle B: kink date p = {sp.N(pa_B, 6)}; interior date p = {sp.N(pb_B, 6)}, q = {sp.N(1 / vb_B, 6)}")
say("  cycle B interior hiring value v =", sp.nsimplify(vb_B), "=", sp.N(vb_B, 8))


def path(plist, e0=0.4, T=12):
    plist = [float(sp.N(x, 30)) for x in plist]
    es = [e0]
    for t in range(T):
        es.append(0.8 * es[-1] + plist[t % len(plist)] * (1 - es[-1]))
    return es


say("\nEmployment paths from e0 = 2/5 (Figure 2):")
paths = {
    "stationary": path([ps]),
    "cycle A (cap date first)": path([R(1), pa_A]),
    "cycle B (interior date first)": path([pb_B, pa_B]),
}
for name, es in paths.items():
    say(f"  {name}: " + " ".join(f"({t},{e:.4f})" for t, e in enumerate(es)))

here = os.path.dirname(os.path.abspath(__file__))
res = os.path.join(here, "..", "results")
os.makedirs(res, exist_ok=True)
with open(os.path.join(res, "cycles.out"), "w", encoding="utf-8", newline="\n") as fh:
    fh.write("\n".join(OUT) + "\n")
print("ALL CHECKS PASSED")
