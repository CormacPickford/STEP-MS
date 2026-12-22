"""Independent checks of every answer in the 2014 STEP II mark scheme.

Run:  python3 2014/verify/verify_2014_S2.py
Each check prints PASS/FAIL; the script exits non-zero if any check fails.
"""
import itertools
import math
import sys
from fractions import Fraction as Fr

import mpmath as mp
import numpy as np
import sympy as sp

FAILS = []
rng = np.random.default_rng(2014)
mp.mp.dps = 30


def check(name, cond):
    print(("PASS  " if cond else "FAIL  ") + name)
    if not cond:
        FAILS.append(name)


def zero(expr):
    return sp.simplify(sp.trigsimp(sp.expand_trig(expr))) == 0


x, y, a, b, t, u, m, c = sp.symbols("x y a b t u m c", real=True)
pos = sp.symbols("p", positive=True)

# ---------------------------------------------------------------- Q1
al, be = sp.symbols("alpha beta", real=True)
P = sp.Matrix([x * sp.cos(al), x * sp.sin(al)])
Q = sp.Matrix([1 - x * sp.cos(be), x * sp.sin(be)])
star = (1 + 2 * sp.cos(al + be)) * x**2 - 2 * (sp.cos(al) + sp.cos(be)) * x + 1
check("Q1 |PQ|^2 = x^2 is (*)", zero((Q - P).dot(Q - P) - x**2 - star))
quarter = (sp.cos(al) + sp.cos(be))**2 - (1 + 2 * sp.cos(al + be))
check("Q1 discriminant / 4 = 1-(sin a - sin b)^2", zero(quarter - (1 - (sp.sin(al) - sp.sin(be))**2)))
check("Q1 official 8 sin a sin b is wrong at 30, 90",
      abs(float((4 * quarter - 8 * sp.sin(al) * sp.sin(be)).subs({al: sp.pi / 6, be: sp.pi / 2}))) > 0.5)
ok = True
for i in range(1, 90):
    for j in range(i, 180 - i):
        A_, B_ = math.radians(i), math.radians(j)
        ok &= 1 - (math.sin(A_) - math.sin(B_))**2 > 0
check("Q1 discriminant positive on a grid of angles", ok)
r45 = sp.solve(star.subs({al: sp.pi / 4, be: sp.pi / 4}), x)
got45 = sorted(float(r) for r in r45)
check("Q1 45,45 roots sqrt2 +- 1",
      len(got45) == 2 and np.allclose(got45, [math.sqrt(2) - 1, math.sqrt(2) + 1], atol=1e-12))
AC45 = 1 / math.sqrt(2)
check("Q1 one root on the side, one produced", math.sqrt(2) - 1 < AC45 < math.sqrt(2) + 1)
r39 = sp.solve(sp.simplify(star.subs({al: sp.pi / 6, be: sp.pi / 2})), x)
check("Q1 30,90 root 1/sqrt3", len(r39) == 1 and abs(float(r39[0]) - 1 / math.sqrt(3)) < 1e-12)
AC, BC = math.cos(math.pi / 6)**-1, math.tan(math.pi / 6)
check("Q1 P mid AC and Q = C", abs(1 / math.sqrt(3) - AC / 2) < 1e-12 and abs(1 / math.sqrt(3) - BC) < 1e-12)

# ---------------------------------------------------------------- Q2
n = sp.symbols("n", integer=True, positive=True)
check("Q2 int sin^2 nx", sp.integrate(sp.sin(n * x)**2, (x, 0, sp.pi)).simplify() == sp.pi / 2)
check("Q2 int n^2 cos^2 nx", sp.simplify(sp.integrate((n * sp.cos(n * x))**2, (x, 0, sp.pi)) - n**2 * sp.pi / 2) == 0)


def sides(f):
    df = sp.diff(f, x)
    return (sp.integrate(sp.expand(f**2), (x, 0, sp.pi)), sp.integrate(sp.expand(df**2), (x, 0, sp.pi)))


for name, f in (("x", x), ("pi - x", sp.pi - x), ("sin x/2", sp.sin(x / 2)), ("cos x/2", sp.cos(x / 2))):
    L, R = sides(f)
    check(f"Q2 counterexample {name}: LHS > RHS", float(L) > float(R))
L, R = sides(x**2 - sp.pi * x)
check("Q2 quadratic integrals", sp.simplify(L - sp.pi**5 / 30) == 0 and sp.simplify(R - sp.pi**3 / 3) == 0)
L, R = sides(sp.sin(x / 2) + sp.cos(x / 2) - 1)
check("Q2 trig integrals", abs(float(L - (2 * sp.pi - 6))) < 1e-12 and abs(float(R - (sp.pi - 2) / 4)) < 1e-12)
check("Q2 bounds hold and 22/7 is better", math.pi**2 <= 10 and math.pi <= 22 / 7 and (22 / 7)**2 < 10)

# ---------------------------------------------------------------- Q3
ms, cs = sp.symbols("m c", positive=True)
foot_x = sp.solve(ms * x + cs + x / ms, x)[0]
check("Q3 distance to line", sp.simplify(foot_x**2 + (ms * foot_x + cs)**2 - cs**2 / (ms**2 + 1)) == 0)
Y = sp.Function("y")(x)
A = sp.symbols("a", positive=True)
eq = (Y - x * Y.diff(x))**2 - A**2 * (1 + Y.diff(x)**2)
lhs = sp.expand(eq.diff(x))
rhs = sp.expand(-2 * Y.diff(x, 2) * (A**2 * Y.diff(x) + x * (Y - x * Y.diff(x))))
check("Q3 derivative factorises", sp.simplify(lhs - rhs) == 0)
for sgn in (1, -1):
    line = ms * x + sgn * A * sp.sqrt(1 + ms**2)
    check(f"Q3 line ({sgn:+d}) satisfies (*)",
          sp.simplify((line - x * ms)**2 - A**2 * (1 + ms**2)) == 0)
circ = sp.sqrt(A**2 - x**2)
check("Q3 circle satisfies (*)",
      sp.simplify((circ - x * circ.diff(x))**2 - A**2 * (1 + circ.diff(x)**2)) == 0)


def curve(v):
    s = math.sqrt(0.5)
    if v < -s:
        return v + math.sqrt(2), 1.0
    if v > s:
        return -v + math.sqrt(2), -1.0
    return math.sqrt(1 - v * v), -v / math.sqrt(1 - v * v)


ok = all(abs(abs(yv - v * d) / math.sqrt(1 + d * d) - 1) < 1e-12
         for v in np.linspace(-3, 3, 601) for yv, d in [curve(v)])
check("Q3 sketched curve: every tangent at distance 1", ok)

# ---------------------------------------------------------------- Q4
for aa, bb in ((0.7, 2.0), (1.3, 5.0), (3.0, 1.7)):
    v1 = mp.quad(lambda s: s * mp.log(s) / ((aa**2 + s**2) * (aa**2 * s**2 + 1)), [1 / mp.mpf(bb), 1, bb])
    v2 = mp.quad(lambda s: mp.atan(s) / s, [1 / mp.mpf(bb), 1, bb])
    v3 = mp.quad(lambda s: 1 / (aa**2 + s**2)**2, [0, aa, mp.inf])
    check(f"Q4 integrals a={aa}, b={bb}",
          abs(v1) < 1e-15 and abs(v2 - mp.pi * mp.log(bb) / 2) < 1e-15 and abs(v3 - mp.pi / (4 * mp.mpf(aa)**3)) < 1e-15)

# ---------------------------------------------------------------- Q5


def implicit_slope(F):
    return -F.diff(x) / F.diff(y)


F1 = x**2 + 4 * x * y - y**2 - 4
check("Q5(i) ODE", sp.simplify(implicit_slope(F1) - (2 * y + x) / (y - 2 * x)) == 0)
check("Q5(i) passes (1,1)", F1.subs({x: 1, y: 1}) == 0)
F2 = x**2 - 4 * x * y - y**2 - 8 * x + 6 * y + 6
check("Q5(ii) ODE", sp.simplify(implicit_slope(F2) - (x - 2 * y - 4) / (2 * x + y - 3)) == 0)
check("Q5(ii) passes (1,1)", F2.subs({x: 1, y: 1}) == 0)
F2b = (y + 1)**2 + 4 * (x - 2) * (y + 1) - (x - 2)**2 + 5
check("Q5(ii) the two forms agree", sp.expand(F2b + F2) == 0)
bad = (y - 1)**2 + 4 * (y - 1) * (x + 2) - (x + 2)**2 - 9
check("Q5(ii) printed official curve misses (1,1)", bad.subs({x: 1, y: 1}) == -18)

# ---------------------------------------------------------------- Q6
ok = True
for nn in range(1, 12):
    for v in (0.3, 1.1, 2.5, 3.0):
        lhsv = sum(math.cos(r * v) for r in range(1, nn + 1))
        rhsv = (math.sin((nn + .5) * v) - math.sin(v / 2)) / (2 * math.sin(v / 2))
        ok &= abs(lhsv - rhsv) < 1e-10
check("Q6 cosine sum", ok)
S2 = sp.sin(x) + sp.sin(2 * x) / 2
check("Q6(i) stationary points",
      sp.simplify(S2.diff(x).subs(x, sp.pi / 3)) == 0 and sp.simplify(S2.diff(x).subs(x, sp.pi)) == 0
      and sp.simplify(S2.subs(x, sp.pi / 3) - 3 * sp.sqrt(3) / 4) == 0 and S2.subs(x, sp.pi) == 0)
ok, found = True, 0
for nn in range(2, 11):
    d = lambda v: sum(math.cos(r * v) for r in range(1, nn + 1))
    g = np.linspace(1e-3, math.pi - 1e-3, 4000)
    vals = [d(v) for v in g]
    for i in range(len(g) - 1):
        if vals[i] * vals[i + 1] < 0:
            r0 = float(mp.findroot(lambda v: sum(mp.cos(k * v) for k in range(1, nn + 1)), (g[i], g[i + 1]),
                                   solver="anderson"))
            found += 1
            ok &= abs(math.sin(nn * r0) - (1 - math.cos(nn * r0)) * math.tan(r0 / 2)) < 1e-8
            ok &= math.sin(nn * r0) >= -1e-8
check("Q6(ii) identity at stationary points", ok and found > 20)
g = np.linspace(0, math.pi, 20001)
S, ok = np.zeros_like(g), True
for nn in range(1, 61):
    S = S + np.sin(nn * g) / nn
    ok &= S.min() > -1e-12
check("Q6(iii) S_n >= 0 for n <= 60", ok)

# ---------------------------------------------------------------- Q7


def solve_pl(aa, bb, cc, dd=None):
    """All solutions of |x-a|+|x-b| = |x-c| (+|x-d|), piece by piece, exactly.

    Returns (isolated roots, True if a whole interval or ray solves it)."""
    def h(v):
        rhs_ = abs(v - cc) + (abs(v - dd) if dd is not None else 0)
        return abs(v - aa) + abs(v - bb) - rhs_

    knots = sorted({aa, bb, cc} | ({dd} if dd is not None else set()))
    pts = [knots[0] - 1000] + knots + [knots[-1] + 1000]
    roots, infinite = set(), False
    for lo, hi in zip(pts, pts[1:]):
        h0, h1 = h(lo), h(hi)
        if h0 == 0 and h1 == 0:
            infinite = True
        elif h0 == 0:
            roots.add(lo)
        elif h1 == 0:
            roots.add(hi)
        elif h0 * h1 < 0:
            roots.add(lo - h0 * (hi - lo) / (h1 - h0))
    return roots, infinite


ok = True
for aa, bb in itertools.combinations(range(-4, 5), 2):
    for cc in (Fr(k, 2) for k in range(-30, 31)):
        roots, inf = solve_pl(Fr(aa), Fr(bb), cc)
        expect = 2 if (cc < aa or cc > bb) else (1 if cc in (aa, bb) else 0)
        ok &= not inf and len(roots) == expect
        if cc < aa:
            x1 = bb - aa + cc if cc >= 2 * aa - bb else (aa + bb + cc) / 3
            ok &= roots == {x1, aa + bb - cc}
check("Q7(ii) numbers of solutions, all cases", ok)
ok = True
for _ in range(20000):
    aa, bb, cc, dd = (Fr(int(v), 2) for v in rng.integers(-12, 13, 4))
    if not (aa < bb and cc < dd and dd - cc < bb - aa):
        continue
    roots, inf = solve_pl(aa, bb, cc, dd)
    if aa + bb == cc + dd:
        ok &= inf
        continue
    ok &= not inf and len(roots) == 1
    if cc + dd > aa + bb:
        gap = (cc + dd) - (aa + bb)
        want = (cc + dd - bb + aa) / 2 if gap <= 2 * (bb - aa) else (aa + bb + cc + dd) / 4
        ok &= roots == {want}
check("Q7(iii) one solution or infinitely many, with location", ok)

# ---------------------------------------------------------------- Q8


def G(nn, aa, bb):
    cf = [math.comb(nn, r) * aa**(nn - r) * bb**r for r in range(nn + 1)]
    top = max(cf)
    return [r for r in range(nn + 1) if cf[r] == top]


ok = True
for nn in range(1, 15):
    for aa in range(1, 17):
        for bb in range(1, 17):
            ms_ = G(nn, aa, bb)
            hiv = Fr(bb * (nn + 1), aa + bb)
            ok &= all(hiv - 1 <= v <= hiv for v in ms_) and ms_[-1] - ms_[0] <= 1
            ok &= ms_[-1] <= G(nn, 1, bb)[-1]
        ok &= max(G(nn, 1, v)[-1] for v in range(1, 40)) == nn
        ok &= all((G(nn, 1, v)[-1] == nn) == (v >= nn) for v in range(1, 40))
check("Q8 bounds, (iii) and (iv)", ok)
check("Q8(i)", G(9, 1, 3)[-1] == 7 and G(9, 2, 3) == [5, 6])
check("Q8(ii)", all(G(2 * k, 3, 3)[-1] == k and G(2 * k - 1, 3, 3)[-1] == k for k in range(1, 8)))

# ---------------------------------------------------------------- Q9
ok = True
for _ in range(3000):
    A_, B_, th, ph, d, mu = (rng.uniform(.2, 3), rng.uniform(.2, 3), rng.uniform(.05, 1.5),
                             rng.uniform(.05, 1.5), 0, rng.uniform(.05, 2))
    d = rng.uniform(0.01, 2 * B_)
    e_ab = np.array([math.sin(ph), math.cos(ph)])
    e_ad = np.array([math.cos(ph), -math.sin(ph)])
    centre = B_ * e_ab + A_ * e_ad
    S = d * e_ab
    tdir = np.array([-math.sin(th), math.cos(th)])
    ok &= abs(centre[0] - (A_ * math.cos(ph) + B_ * math.sin(ph))) < 1e-10
    mom_T = S[0] * tdir[1] - S[1] * tdir[0]          # per unit tension, about A
    ok &= abs(mom_T - d * math.sin(th + ph)) < 1e-10
    W = mom_T / centre[0]                              # mg per unit tension
    F = W - math.cos(th)                               # vertical equation
    thr = (A_ + B_ * math.tan(ph)) / (math.tan(th) + math.tan(ph))
    ok &= (F > 0) == (d > thr)
    if B_ * (2 * math.tan(th) + math.tan(ph)) < A_:
        ok &= F < 0
    for sign in (1, -1):
        d_lim = (math.cos(th) + sign * mu * math.sin(th)) * centre[0] / math.sin(th + ph)
        W_l = d_lim * math.sin(th + ph) / centre[0]
        ok &= abs(W_l - math.cos(th) - sign * mu * math.sin(th)) < 1e-9
check("Q9 moment arms, limiting equations, friction condition", ok)

# ---------------------------------------------------------------- Q10
g_, U, th = sp.symbols("g u theta", positive=True)
lam, X = sp.symbols("lambda x", positive=True)
tt = X / (U * sp.cos(th))
traj = U * sp.sin(th) * tt - g_ * tt**2 / 2
check("Q10 trajectory", zero(traj - (X * sp.tan(th) - g_ * X**2 / (2 * U**2) * (1 + sp.tan(th)**2))))
yl = lam * X - g_ * X**2 / (2 * U**2) * (1 + lam**2)
Ymax = U**2 / (2 * g_) - g_ * X**2 / (2 * U**2)
check("Q10 completed square", sp.simplify(Ymax - yl - g_ * X**2 / (2 * U**2) * (lam - U**2 / (g_ * X))**2) == 0)
check("Q10 d^2", sp.simplify(X**2 + Ymax**2 - (U**2 / (2 * g_) + g_ * X**2 / (2 * U**2))**2) == 0)
best = 0.0
for ang in np.linspace(0.001, math.pi / 2, 2000):
    T = 2 * math.sin(ang)
    s = np.linspace(0, T, 500)
    best = max(best, float(np.max(np.hypot(s * math.cos(ang), s * math.sin(ang) - s**2 / 2))))
check("Q10 greatest distance u^2/g", abs(best - 1) < 1e-4)

# ---------------------------------------------------------------- Q11
xt = sp.Function("x")(t)
L_, mm, k, T_, acc = sp.symbols("L m k T acc")
Px = xt + (L_ - xt) * sp.sin(al)
Py = -(L_ - xt) * sp.cos(al)
check("Q11 accelerations of P",
      sp.simplify(Px.diff(t, 2) - (1 - sp.sin(al)) * xt.diff(t, 2)) == 0
      and sp.simplify(Py.diff(t, 2) - sp.cos(al) * xt.diff(t, 2)) == 0)
s_, C_ = sp.symbols("s C", positive=True)
eqs = [T_ * C_ - k * mm * g_ - k * mm * acc * C_,
       T_ * s_ + k * mm * (1 - s_) * acc,
       mm * acc - T_ * s_ + T_]
sol = sp.solve([eqs[0], eqs[1]], [T_, acc], dict=True)[0]
third = sp.factor(sp.together(eqs[2].subs(sol)))
ksol = sp.solve(sp.numer(third), k)
check("Q11 k = s/(1-s)^2", any(sp.simplify(v - s_ / (1 - s_)**2) == 0 for v in ksol))
acc_val = sp.simplify(sol[acc].subs(k, s_ / (1 - s_)**2).subs(C_, sp.sqrt(1 - s_**2)))
ok = all(abs(float(acc_val.subs({s_: v, g_: 1})) + v / math.sqrt(1 - v * v)) < 1e-12 for v in (0.1, 0.4, 0.7, 0.95))
check("Q11 acceleration = -g tan(alpha)", ok)

# ---------------------------------------------------------------- Q12
a_, k_, lamv, thv = 2.5, 1.7, 2.3, 1.4


def hazard_ok(f, lo, hi, h, pts):
    total = mp.quad(f, [lo, hi])
    good = abs(total - 1) < 1e-12
    for p in pts:
        F = mp.quad(f, [lo, p])
        good &= abs(f(p) / (1 - F) - h(p)) < 1e-10
    return good


check("Q12(ii) uniform", hazard_ok(lambda s: 1 / mp.mpf(a_), 0, a_, lambda s: 1 / (a_ - s), [0.3, 1.5, 2.3]))
check("Q12(iii) a/t^2", hazard_ok(lambda s: a_ / s**2, a_, mp.inf, lambda s: 1 / s, [3, 5, 20]))
check("Q12(iv) shifted exponential", hazard_ok(lambda s: k_ * mp.exp(-k_ * (s - 1)), 1, mp.inf, lambda s: k_, [1.2, 3, 6]))
check("Q12(v) Weibull", hazard_ok(lambda s: lamv * s**(lamv - 1) / thv**lamv * mp.exp(-(s / thv)**lamv), 0, mp.inf,
                                  lambda s: lamv * s**(lamv - 1) / thv**lamv, [0.2, 1, 2.5]))


# ---------------------------------------------------------------- Q13
def pr(nn, r):
    v = Fr(r - 1, nn)
    for j in range(1, r - 1):
        v *= 1 - Fr(j, nn)
    return v


ok = True
for nn in range(1, 7):
    count = {}
    for seq in itertools.product(range(nn), repeat=nn + 1):
        seen = set()
        for i, val in enumerate(seq, 1):
            if val in seen:
                count[i] = count.get(i, 0) + 1
                break
            seen.add(val)
    ok &= all(Fr(count.get(r, 0), nn**(nn + 1)) == pr(nn, r) for r in range(2, nn + 2))
check("Q13 distribution by enumeration", ok)
ok = True
for nn in range(1, 41):
    ok &= sum(pr(nn, r) for r in range(2, nn + 2)) == 1
    prod, series, tail = Fr(1), Fr(0), Fr(0)
    for j in range(1, nn + 1):
        series += prod * (1 - Fr(j * j, nn))
        prod *= 1 - Fr(j, nn)
    ok &= series == 0
    EX = sum(r * pr(nn, r) for r in range(2, nn + 2))
    for kk in range(1, nn + 2):
        p = Fr(1)
        for j in range(1, kk - 1):
            p *= 1 - Fr(j, nn)
        tail += p
    ok &= EX == tail
check("Q13 both identities and E(X) = sum of tails", ok)

print(f"\n{len(FAILS)} failures")
sys.exit(1 if FAILS else 0)
