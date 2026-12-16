"""Exact checks for "Capped matching probabilities and multiple equilibria in the
search and matching model".

Rational arithmetic (fractions.Fraction) for the example economy; sympy for the
square roots of the example and for the CES calculus. No data are read.
Run: python3 -I exact_checks.py   (writes ../results/exact_checks.out)
"""
from fractions import Fraction as F
import os
import sys

import sympy as sp

OUT = []


def say(*args):
    line = " ".join(str(a) for a in args)
    OUT.append(line)
    print(line)


def check(cond, label):
    assert cond, "FAILED: " + label
    say("  ok:", label)


# ---------------------------------------------------------------------------
# Example economy (Section 4.1 of the paper)
# ---------------------------------------------------------------------------
beta, a, phi, alpha = F(9, 10), F(4, 5), F(12, 25), F(1, 2)
b = beta * a                  # 18/25
tau = beta * phi              # 54/125
V = F(162, 125)               # V = M^(-1/(1-alpha)); with alpha = 1/2, p = v/V on (1, V)
m = b - tau                   # slope of the worker-cap arm
L = m * V                     # value of the graph at the start of the worker cap
P = [[F(3, 5), F(2, 5)], [F(2, 5), F(3, 5)]]   # P[i][j] = prob(next state j | state i)
k1 = F(5, 8)
k0_center = 1 - L             # = 9793/15625, the contact value


def p_smooth(v):
    return v / V              # alpha = 1/2


def g_smooth(v):              # positive posting, both probabilities below one
    return v * (b - tau * p_smooth(v))


def D_from_k(k):              # realized flow surplus D with k = P D
    det = P[0][0] * P[1][1] - P[0][1] * P[1][0]
    inv = [[P[1][1] / det, -P[0][1] / det], [-P[1][0] / det, P[0][0] / det]]
    return [inv[0][0] * k[0] + inv[0][1] * k[1], inv[1][0] * k[0] + inv[1][1] * k[1]]


say("== Example economy ==")
say("b =", b, " tau =", tau, " m = b - tau =", m, " V =", V, " L = mV =", L)
say("M = V^(-1/2) =", sp.nsimplify(sp.sqrt(sp.Rational(125, 162))), "=", sp.N(sp.sqrt(sp.Rational(125, 162)), 12))
g1 = g_smooth(F(1))
say("g(1+) =", g1, "=", float(g1), "; p(1+) =", p_smooth(F(1)))
check(k0_center == F(9793, 15625), "contact value 1 - L = 9793/15625")
vmax = b * V / (2 * tau)
say("smooth arm maximum at v =", vmax, "value", g_smooth(vmax), "=", float(g_smooth(vmax)))
check(m > 0 and g1 > L and L > 0, "m > 0 and g(1+) > L > 0, so ell = min(g(1+), L) = L")
check(b - 2 * tau == F(-18, 125) and b - 2 * tau / V == F(4, 75),
      "slope of the smooth arm b - 2 tau v/V lies in [-18/125, 4/75] on [1, V]")
check(tau < alpha * (1 + b), "tau < alpha (1 + b): Theorem 2 slope condition holds in the example")

# ---------------------------------------------------------------------------
# Theorem 1 conditions at the contact point and the four same-value plans
# ---------------------------------------------------------------------------
say("\n== Theorem 1 at k = (9793/15625, 5/8) ==")
k = [k0_center, k1]
D = D_from_k(k)
say("D = P^{-1} k =", D, [float(x) for x in D])
for i in (0, 1):
    check(k[i] + L <= 1, f"k_{i} + L <= 1  ({k[i] + L})")
    check(k[i] + b >= V, f"k_{i} + b >= V  ({k[i] + b} >= {V})")
    check(D[i] + L > 0, f"D_{i} + L > 0")
    check(abs(sum(P[i][j] * D[j] for j in (0, 1)) - k[i]) == 0, f"row {i}: P D = k")

y = F(387, 1000)
v_s = sp.symbols("v")
roots = sp.solve(sp.Eq(v_s * (sp.Rational(18, 25) - sp.Rational(54, 125) * v_s / sp.Rational(162, 125)), sp.Rational(387, 1000)), v_s)
roots = sorted(roots, key=lambda r: float(r))
say("smooth-arm roots of g(v) = 387/1000:", roots)
check(sp.simplify(roots[0] - (sp.Rational(27, 25) - 3 * sp.sqrt(6) / 100)) == 0, "smooth roots are 27/25 -/+ 3 sqrt(6)/100")
v_cap = y / m
check(v_cap == F(43, 32) and v_cap >= V, "worker-cap root v = 43/32 >= V")
p_kink = (b - y) / tau
check(p_kink == F(37, 48) and 0 < p_kink <= p_smooth(F(1)), "kink plan: v = 1, q = 1, p = 37/48 <= p(1+)")
plans = [("kink", sp.Integer(1), sp.Rational(37, 48), sp.Integer(1)),
         ("smooth low", roots[0], roots[0] / sp.Rational(162, 125), 1 / roots[0]),
         ("smooth high", roots[1], roots[1] / sp.Rational(162, 125), 1 / roots[1]),
         ("worker cap", sp.Rational(43, 32), sp.Integer(1), sp.Rational(32, 43))]
e0 = F(2, 5)
e1s = []
for name, vv, pp, qq in plans:
    yy = sp.nsimplify(vv * (sp.Rational(18, 25) - sp.Rational(54, 125) * pp))
    check(sp.simplify(yy - sp.Rational(387, 1000)) == 0, f"{name}: same y = 387/1000")
    for i in (0, 1):
        lo, hi = k[i] + L, k[i] + b
        check(sp.Rational(lo) <= vv <= sp.Rational(hi), f"{name}: v in k_{i} + [L, b]")
    e1 = sp.nsimplify(sp.Rational(4, 5) * sp.Rational(2, 5) + pp * sp.Rational(3, 5))
    e1s.append(e1)
    theta = pp / qq
    say(f"  {name}: v = {vv} ({float(vv):.6f}), p = {sp.nsimplify(pp)} ({float(pp):.6f}), "
        f"q = {sp.nsimplify(qq)} ({float(qq):.6f}), theta = {float(theta):.6f}, e1 = {float(e1):.6f}")
check(min(e1s) == sp.Rational(313, 400) and max(e1s) == sp.Rational(23, 25), "next employment 313/400 ... 23/25")
check(max(e1s) - min(e1s) == sp.Rational(11, 80), "width 11/80")
check(len(set(e1s)) == 4, "four distinct next employment levels")
for i in (0, 1):
    check(D[i] + y > 0, f"filled job value positive in state {i} at y = 387/1000")

# date-0 job-finding range: v in k_i + [L,b] contains [1, V]
for i in (0, 1):
    check(k[i] + L <= 1 and V <= k[i] + b, f"state {i}: every p in [0,1] is available at date 0")

# ---------------------------------------------------------------------------
# Proposition 3: the bound on the spread, attained at s = 0
# ---------------------------------------------------------------------------
say("\n== Proposition 3 (bound on the spread) ==")
s = sp.symbols("s")
bound = (1 - sp.Rational(2, 5)) * ((1 - s) - (sp.Rational(18, 25) - sp.Rational(387, 1000) * (1 - s)) / sp.Rational(54, 125))
say("bound(s) =", sp.factor(bound))
check(sp.simplify(bound - (11 - 91 * s) / 80) == 0, "bound = (11 - 91 s)/80 at the example")
check(bound.subs(s, 0) == sp.Rational(11, 80), "bound at s = 0 equals the four-plan width (attained)")
check(bound.subs(s, sp.Rational(1, 10)) == sp.Rational(19, 800), "bound at s = 1/10 is 19/800")

# ---------------------------------------------------------------------------
# Proposition 1(2): uniqueness above the contact, k0 in (1-L, 1-L+1/20]
# ---------------------------------------------------------------------------
say("\n== Proposition 1(2) (uniqueness above the contact) ==")
G, T = F(39, 100), F(5, 4)
w0, w1 = P[0][0], P[1][0]
check(T < V, "T = 5/4 < V, so [1, T] lies on the smooth arm")
check(g_smooth(vmax) < G and g1 < G, "max of the graph on (1, V] is below G = 39/100")
S = min(g1, g_smooth(T))
say("S = min(g(1+), g(T)) =", S, float(S))
for k0 in (k0_center, k0_center + F(1, 20)):   # every inequality below is affine in k0
    kk = [k0, k1]
    kminus = min(kk)
    check(b * kminus / (1 - b) > L, f"k0={float(k0):.6f}: b k_-/(1-b) > L")
    check(m * max(kk) / (1 - b) < b and g_smooth(vmax) < b, f"k0={float(k0):.6f}: m k_+/(1-b) < b, so y <= b")
    check(k0 + L > 1 or k0 == k0_center, f"k0={float(k0):.6f}: k0 + L >= 1")
    check(m * (k0 + w0 * G + (1 - w0) * b) < G, f"k0={float(k0):.6f}: m(k0 + w0 G + (1-w0) b) < G")
    for i, wi in ((0, w0), (1, w1)):
        check(kk[i] + wi * G + (1 - wi) * b < T, f"k0={float(k0):.6f}: k_{i} + w_{i} G + (1-w_{i}) b < T")
    check(b * (kminus + L) > S, f"k0={float(k0):.6f}: b(k_- + L) > S")
    check(k1 + S > 1, f"k0={float(k0):.6f}: k1 + S > 1")
    DD = D_from_k(kk)
    check(min(DD) + L > 0, f"k0={float(k0):.6f}: D_i + L > 0")
    # Lipschitz constant of g on [1, T]: g'(v) = b - 2 tau v / V
    lip = max(abs(b - 2 * tau * F(1) / V), abs(b - 2 * tau * T / V))
    check(lip < 1, f"k0={float(k0):.6f}: |g'| <= {lip} < 1 on [1, T]")
# the multiplicity side of the same family: k0 in [V - b, 1 - L]
check(V - b < k0_center, "multiplicity side nonempty: V - b < 1 - L")
for k0 in (V - b, k0_center):
    DD = D_from_k([k0, k1])
    check(min(DD) + L > 0 and k1 + L <= 1 and k0 + L <= 1 and k1 + b >= V and k0 + b >= V,
          f"k0={float(k0):.6f}: Theorem 1 conditions hold")

# Proposition 1(4): the same family without the caps (q = M theta^-alpha, p = M theta^(1-alpha)).
# Conservative bounds over the whole family V - b <= k0 <= 1 - L + 1/20, k1 = 5/8.
kminus_c, kplus_c = V - b, k0_center + F(1, 20)
B = kplus_c / (1 - b)
g_unc = lambda v: v * (b - tau * v / V)
v_lo = kminus_c + min(F(0), g_unc(B))
say("uncapped: B =", float(B), " g(B) =", float(g_unc(B)), " v_lo =", float(v_lo))
check(v_lo > 0 and g_unc(v_lo) >= 0, "uncapped: every bounded solution has v in [v_lo, B] with v_lo > 0")
lam_unc = max(abs(b - 2 * tau * v_lo / V), abs(b - 2 * tau * B / V))
check(lam_unc < 1, f"uncapped: |g'| <= {float(lam_unc):.4f} < 1 on [v_lo, B]: at most one bounded solution")
say("uncapped: slope b - 2 tau v/V ranges over [", float(b - 2 * tau * B / V), ",", float(b - 2 * tau * v_lo / V), "]")
# computed: uncapped stationary solution at the contact value k0 = 1 - L
vv = [1.0, 1.0]
for _ in range(500):
    gs = [float(g_unc(F(x).limit_denominator(10**12))) for x in vv]
    vv = [float(k0_center) * (i == 0) + float(k1) * (i == 1) + float(P[i][0]) * gs[0] + float(P[i][1]) * gs[1] for i in (0, 1)]
vv2 = [1.0, 1.0]
for _ in range(500):
    gs = [float(g_unc(F(x).limit_denominator(10**12))) for x in vv2]
    vv2 = [float(V - b) * (i == 0) + float(k1) * (i == 1) + float(P[i][0]) * gs[0] + float(P[i][1]) * gs[1] for i in (0, 1)]
say(f"  uncapped stationary at k0 = V - b = 0.576: v = ({vv2[0]:.6f}, {vv2[1]:.6f}), formal q = 1/v = ({1 / vv2[0]:.4f}, {1 / vv2[1]:.4f}) (computed; above one in state 0)")
say(f"  uncapped stationary at k0 = 1 - L: v = ({vv[0]:.6f}, {vv[1]:.6f}), q = 1/v = ({1 / vv[0]:.4f}, {1 / vv[1]:.4f}) (computed)")

# stationary equilibrium above the contact (computed, exact iteration in Fractions is slow; use floats)
for delta in (F(1, 1000), F(1, 100), F(1, 20)):
    kk = [float(k0_center + delta), float(k1)]
    vv = [1.1, 1.1]
    for _ in range(400):
        gs = [float(g_smooth(F(x).limit_denominator(10**12))) for x in vv]
        vv = [kk[i] + float(P[i][0]) * gs[0] + float(P[i][1]) * gs[1] for i in (0, 1)]
    say(f"  delta={float(delta)}: stationary v = ({vv[0]:.9f}, {vv[1]:.9f}), "
        f"p = ({vv[0] / float(V):.6f}, {vv[1] / float(V):.6f})")
    check(1 < min(vv) and max(vv) < float(T), f"delta={float(delta)}: stationary hiring values in (1, T)")

# ---------------------------------------------------------------------------
# Section 6: CES calculus and interior conditions
# ---------------------------------------------------------------------------
say("\n== Section 6: CES calculus (Propositions 5 and 6) ==")
th, M_, om, rho = sp.symbols("theta M omega rho", positive=True)
rho_r = sp.symbols("rho_r", real=True)
h = M_**-1 * ((1 - om) * th**(-rho_r) + om) ** (-1 / rho_r)
eps = (1 - om) * th**(-rho_r) / ((1 - om) * th**(-rho_r) + om)
p_ces = th / h
lhs = sp.simplify(th * sp.diff(h, th, 2) / sp.diff(h, th))
check(sp.simplify(lhs + (1 - eps) * (1 + rho_r)) == 0, "theta h''/h' = -(1 - eps)(1 + rho)")
check(sp.simplify(sp.diff(h, th) - eps / p_ces) == 0, "h' = eps / p (eps = elasticity of matches w.r.t. searchers)")
# Cobb-Douglas: h = theta^alpha / M, p = M theta^(1-alpha)
al = sp.symbols("alpha", positive=True)
hcd = th**al / M_
check(sp.simplify(sp.diff(hcd, th) - al / (th / hcd)) == 0, "Cobb-Douglas: h' = alpha / p")
# den Haan-Ramey-Watson: q = (1 + theta^iota)^(-1/iota)
io = sp.symbols("iota", positive=True)
hd = (1 + th**io) ** (1 / io)
pd = th / hd
check(sp.simplify(sp.diff(hd, th) - pd**(io - 1)) == 0, "DRW: h' = p^(iota - 1)")
check(sp.simplify(sp.diff(hd, th, 2) * th / sp.diff(hd, th) - (io - 1) / (1 + th**io)) == 0,
      "DRW: theta h''/h' = (iota - 1)/(1 + theta^iota), convex for iota > 1")
# slope of the job-creation graph: y = b h(theta) - tau theta, v = h(theta)
bb, tt = sp.symbols("b tau", positive=True)
yv = bb * h - tt * th
check(sp.simplify(sp.diff(yv, th) / sp.diff(h, th) - (bb - tt / sp.diff(h, th))) == 0, "dy/dv = b - tau / h'(theta)")
# numeric root count: at most two roots for random CES parameters (rho != -1)
import random
random.seed(20261217)
maxroots = 0
for _ in range(400):
    r = random.choice([-3.0, -2.0, -1.5, -1.2, -0.8, -0.5, 0.3, 0.6, 0.9]) + random.uniform(-0.05, 0.05)
    o = random.uniform(0.1, 0.9)
    Mv = random.uniform(0.3, 1.5)
    bv = random.uniform(0.5, 0.98)
    tv = random.uniform(0.05, 0.9)
    f = lambda x: bv * (1 / Mv) * ((1 - o) * x**(-r) + o) ** (-1 / r) - tv * x
    xs = [0.01 * 1.01**j for j in range(800)]
    vals = [f(x) for x in xs]
    ymid = random.uniform(min(vals), max(vals))
    cnt = sum(1 for j in range(len(xs) - 1) if (vals[j] - ymid) * (vals[j + 1] - ymid) < 0)
    maxroots = max(maxroots, cnt)
check(maxroots <= 2, f"grid root count for 400 random CES technologies and levels: max {maxroots} <= 2")

# ---------------------------------------------------------------------------
# Remark 1: harmonic example with multiple interior equilibria
# ---------------------------------------------------------------------------
say("\n== Remark 1: harmonic example ==")
c0, c1 = F(1), F(54, 215)
lam = b - tau / c1
d = tau * c0 / c1
check(lam == -1 and d == F(43, 25), "lambda = b - tau/c1 = -1, d = tau c0/c1 = 43/25")
kh = F(19, 25)
vm, vp = F(49, 40), F(251, 200)
check(vm + vp == kh + d, "v- + v+ = k + d = 62/25: both alternations solve v_t = k + y_{t+1}")
for vv in (vm, vp, (vm + vp) / 2):
    th_ = (vv - c0) / c1
    q_ = 1 / vv
    p_ = th_ * q_
    check(F(18, 100) < p_ < F(82, 100) and F(18, 100) < q_ < F(82, 100), f"v = {vv}: p = {float(p_):.4f}, q = {float(q_):.4f} inside (0.18, 0.82)")
    check(kh + lam * vv + d > 0, f"v = {vv}: job value D + y > 0")
check(c1 == tau / (1 + b), "c1 equals tau/(1+b): the boundary case of Proposition 6(1)")

# ---------------------------------------------------------------------------
# Theorem 1, constructive histories: random selections stay feasible
# ---------------------------------------------------------------------------
say("\n== Theorem 1: random constructed histories at the example ==")
random.seed(7)


def preimages(yv_, i, kk):
    """All v in k_i + [L, b] with y on the capped graph; returns list of (v, p, q)."""
    lo, hi = kk[i] + L, kk[i] + b
    out = []
    if lo <= 1 <= hi and g1 <= yv_ <= b:
        out.append((F(1), (b - yv_) / tau, F(1)))
    if yv_ < b and lo <= yv_ / b < 1:
        out.append((yv_ / b, F(0), None))
    disc = (b * b - 4 * (tau / V) * yv_)
    if disc >= 0:
        for sgn in (-1, 1):
            vv = (b + sgn * sp.sqrt(sp.Rational(disc.numerator, disc.denominator))) / (2 * tau / V)
            vv = F(str(sp.N(vv, 30)))
            if 1 < vv < V and lo <= vv <= hi:
                out.append((vv, vv / V, 1 / vv))
    if V <= yv_ / m <= hi and yv_ / m >= lo:
        out.append((yv_ / m, F(1), m / yv_))
    return out


npaths, T_len, worst = 200, 40, None
counts = {}
for _ in range(npaths):
    st, yv_, e = random.choice((0, 1)), L + (b - L) * F(random.randint(0, 1000), 1000), F(2, 5)
    for t in range(T_len):
        pre = preimages(yv_, st, k)
        counts[len(pre)] = counts.get(len(pre), 0) + 1
        assert pre, "no preimage"
        vv, pp, qq = random.choice(pre)
        assert D[st] + yv_ > 0
        ynext = vv - k[st]
        assert L - F(1, 10**20) <= ynext <= b + F(1, 10**20)
        e = a * e + pp * (1 - e)
        assert 0 < e < 1
        st = 0 if random.random() < float(P[st][0]) else 1
        yv_ = min(max(ynext, L), b)
check(True, f"{npaths} random histories of length {T_len}: every node has a preimage in k_i + [L, b]; "
      f"number of preimages seen: {dict(sorted(counts.items()))}")

here = os.path.dirname(os.path.abspath(__file__))
res = os.path.join(here, "..", "results")
os.makedirs(res, exist_ok=True)
with open(os.path.join(res, "exact_checks.out"), "w", encoding="utf-8", newline="\n") as fh:
    fh.write("\n".join(OUT) + "\n")
print("ALL CHECKS PASSED")
