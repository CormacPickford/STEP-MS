"""Independent checks of every numerical/algebraic answer in the 1994 STEP II mark scheme.

Run:  python3 1994/verify/verify_1994_S2.py
Each check prints PASS/FAIL; the script exits non-zero if any check fails.
"""
import math
import random
import sys
from fractions import Fraction as Fr

import mpmath as mp
import numpy as np
import sympy as sp
from scipy import integrate, optimize

FAILS = []
random.seed(1994)
rng = np.random.default_rng(1994)
mp.mp.dps = 30


def check(name, cond):
    print(("PASS  " if cond else "FAIL  ") + name)
    if not cond:
        FAILS.append(name)


def close(a, b, tol=1e-8):
    return abs(a - b) <= tol * max(1.0, abs(a), abs(b))


x, t = sp.symbols("x t", real=True)

# ---------------------------------------------------------------- Q1 digits of multiples
INV = {1: 1, 3: 7, 7: 3, 9: 9}
check("Q1(a) the four last-digit cases give 1", all((d * m) % 10 == 1 for d, m in INV.items()))


def construct_b(n):
    k, al, be = n, 0, 0
    while k % 2 == 0:
        k //= 2; al += 1
    while k % 5 == 0:
        k //= 5; be += 1
    c = max(al, be)
    return 2 ** (c - al) * 5 ** (c - be) * INV[k % 10], c


ok = True
for n in range(1, 2001):
    m, c = construct_b(n)
    s = str(n * m)
    core = s[: len(s) - c]
    ok &= s.endswith("0" * c) and core.endswith("1")
check("Q1(b) construction gives 1 followed by c zeros for n <= 2000", ok)

ok = True
for N in range(1, 5001, 10):
    L = len(str(N)) + 1
    M = sum(j * 10 ** (j * L) for j in range(1, 10))
    for c in (0, 2):
        ok &= set(str(N * 10 ** c * M)) == set("0123456789")
check("Q1(c) block construction contains all ten digits", ok)
check("Q1(c) a block length of d can be too short (9N has d+1 digits)", len(str(9 * 21)) == 3)

# ---------------------------------------------------------------- Q2 derivatives of (x^2-1)^n
ok_deg = ok_zero = ok_top = ok_hint = True
for n in range(1, 10):
    P = sp.Poly(sp.diff((x**2 - 1) ** n, x, n), x)
    ok_deg &= P.degree() == n and P.LC() == sp.factorial(2 * n) / sp.factorial(n)
    for m in range(n):
        ok_zero &= sp.integrate(x**m * P.as_expr(), (x, -1, 1)) == 0
    val = sp.integrate(x**n * P.as_expr(), (x, -1, 1))
    ok_top &= val == sp.Rational(2 ** (2 * n + 1) * math.factorial(n) ** 3, math.factorial(2 * n + 1))
    hint = mp.quad(lambda u: mp.cos(u) ** (2 * n + 1), [0, mp.pi / 2])
    ok_hint &= mp.almosteq(hint, mp.mpf(2 ** (2 * n) * math.factorial(n) ** 2) / math.factorial(2 * n + 1), 1e-25)
check("Q2 P_n has degree n and leading coefficient (2n)!/n!", ok_deg)
check("Q2 integral of x^m P_n vanishes for m < n", ok_zero)
check("Q2 integral of x^n P_n = 2^(2n+1) (n!)^3 / (2n+1)!", ok_top)
check("Q2 the integral in the hint", ok_hint)

# ---------------------------------------------------------------- Q3 functional equation
f = sp.Function("f")
a = sp.symbols("a")
X, Y = sp.symbols("X Y")


def eq(xv, yv):
    return f(xv - yv), f(xv) * f(yv) - f(a - xv) * f(a + yv)


check("Q3 x=y=0 substitution", eq(0, 0) == (f(0), f(0) ** 2 - f(a) ** 2))
check("Q3 x=0,y=t substitution", eq(0, t) == (f(-t), f(0) * f(t) - f(a) * f(a + t)))
check("Q3 x=a,y=-a substitution", eq(a, -a)[1].subs(f(0), 1) == f(a) * f(-a) - 1)
check("Q3 x=2a,y=t substitution", eq(2 * a, t)[1] == f(2 * a) * f(t) - f(-a) * f(a + t))
for av, g in [(sp.pi / 2, sp.cos), (sp.Integer(-2), lambda u: sp.cos(sp.pi * u / 4))]:
    d = g(X - Y) - (g(X) * g(Y) - g(av - X) * g(av + Y))
    check(f"Q3 example for a = {av}", sp.simplify(sp.expand_trig(d)) == 0 and g(0) == 1)

# ---------------------------------------------------------------- Q4 areas
for c in (0.2, 0.7, 1.0):
    v = integrate.quad(lambda u: math.sqrt(1 - u * u), 0, c)[0]
    check(f"Q4 unit-circle area c={c}", close(v, 0.5 * (c * math.sqrt(1 - c * c) + math.asin(c))))
for A, B, c in [(2, 1, 1.3), (1.5, 3.0, 1.5), (4, 0.5, 2.2)]:
    v = integrate.quad(lambda u: B * math.sqrt(1 - (u / A) ** 2), 0, c)[0]
    check(f"Q4 ellipse strip area a={A} b={B} c={c}",
          close(v, A * B / 2 * (c / A * math.sqrt(1 - (c / A) ** 2) + math.asin(c / A))))
for A, B in [(2, 1), (5, 1), (1.3, 1.3), (3, 2.9)]:
    d = A * B / math.hypot(A, B)
    top = lambda u: min(B * math.sqrt(max(0, 1 - (u / A) ** 2)), A * math.sqrt(max(0, 1 - (u / B) ** 2)))
    v = 4 * integrate.quad(top, 0, B, points=[d], limit=200)[0]
    check(f"Q4 intersection area a={A} b={B}", close(v, 4 * A * B * math.asin(B / math.hypot(A, B)), 1e-7))


# ---------------------------------------------------------------- Q5 root counts
def nroots(poly):
    return len(set(sp.Poly(poly, x).real_roots()))


check("Q5(i) expansion", sp.expand((x - 1) ** 4 + (x + 1) ** 4 - (2 * x**4 + 12 * x**2 + 2)) == 0)
for c in [0, 1, sp.Rational(199, 100), 2, sp.Rational(201, 100), 5, 100]:
    expect = 0 if c < 2 else (1 if c == 2 else 2)
    check(f"Q5(i) root count c={c}", nroots((x - 1) ** 4 + (x + 1) ** 4 - c) == expect)
    check(f"Q5(ii) root count c={c}", nroots((x - 3) ** 4 + (x - 1) ** 4 - c) == expect)
g3 = lambda u: abs(u - 3) + abs(u - 1)
check("Q5(iii) no roots below 2 and constant 2 on [1,3]",
      min(g3(u) for u in np.linspace(-5, 9, 14001)) >= 2 - 1e-12 and all(close(g3(u), 2) for u in np.linspace(1, 3, 101)))
for c in [2.5, 4, 10]:
    r = [(4 - c) / 2, (4 + c) / 2]
    sc = np.sum(np.diff(np.sign([g3(u) - c for u in np.linspace(-20, 24, 4400) + 1e-4])) != 0)
    check(f"Q5(iii) two roots (4 -+ c)/2 for c={c}", sc == 2 and all(close(g3(u), c) for u in r))
check("Q5(iv) reduces to 2u^3+6u", sp.expand((x - 1) ** 3 + (x + 1) ** 3 - (2 * x**3 + 6 * x)) == 0)
for c in [-100, -1, 0, 3, 16, 1000]:
    check(f"Q5(iv) exactly one root c={c}", nroots((x - 3) ** 3 + (x - 1) ** 3 - c) == 1)

# ---------------------------------------------------------------- Q6 tangent series
th = sp.symbols("theta")
check("Q6 cot x - tan x = 2 cot 2x", sp.simplify((sp.cot(x) - sp.tan(x) - 2 * sp.cot(2 * x)).rewrite(sp.cos)) == 0)
for val in [mp.mpf("0.1"), mp.pi / 2, mp.mpf("2.9")]:
    ok = True
    for n in range(1, 13):
        lhs = mp.fsum(mp.tan(val / 2**r) / 2**r for r in range(1, n + 1))
        ok &= mp.almosteq(lhs, mp.cot(val / 2**n) / 2**n - mp.cot(val), 1e-22, 1e-22)
    check(f"Q6 finite sum, theta={mp.nstr(val, 4)}", ok)
    s = mp.fsum(mp.tan(val / 2**r) / 2**r for r in range(1, 90))
    check(f"Q6 infinite sum, theta={mp.nstr(val, 4)}", mp.almosteq(s, 1 / val - mp.cot(val), 1e-22, 1e-22))
h = sp.symbols("h", positive=True)
check("Q6 limit of h cot h is 1", sp.limit(h * sp.cot(h), h, 0) == 1)

# ---------------------------------------------------------------- Q7 flagpoles
h1, h2, h3, u1, u2, u3, v1, v2, v3, px, py = sp.symbols("h1 h2 h3 u1 u2 u3 v1 v2 v3 px py")


def centre(hi, hj, ui, uj):
    return (hj**2 * ui - hi**2 * uj) / (hj**2 - hi**2)


x12, x23, x31 = centre(h1, h2, u1, u2), centre(h2, h3, u2, u3), centre(h3, h1, u3, u1)
rel = h3**2 * (h1**2 - h2**2) * x12 + h1**2 * (h2**2 - h3**2) * x23 + h2**2 * (h3**2 - h1**2) * x31
check("Q7 the cyclic identity", sp.simplify(sp.together(rel)) == 0)
check("Q7 coefficients sum to zero",
      sp.expand(h3**2 * (h1**2 - h2**2) + h1**2 * (h2**2 - h3**2) + h2**2 * (h3**2 - h1**2)) == 0)
expr = h2**2 * ((px - u1) ** 2 + (py - v1) ** 2) - h1**2 * ((px - u2) ** 2 + (py - v2) ** 2)
cx, cy = centre(h1, h2, u1, u2), centre(h1, h2, v1, v2)
R2 = h1**2 * h2**2 * ((u1 - u2) ** 2 + (v1 - v2) ** 2) / (h1**2 - h2**2) ** 2
check("Q7 locus is the circle with the stated centre and radius",
      sp.simplify(expr - (h2**2 - h1**2) * ((px - cx) ** 2 + (py - cy) ** 2 - R2)) == 0)
ok_col = ok_el = True
for _ in range(20):
    feet = rng.uniform(-10, 10, (3, 2))
    hs = rng.uniform(1, 9, 3)
    cs = []
    for i, j in [(0, 1), (1, 2), (2, 0)]:
        c = (hs[j] ** 2 * feet[i] - hs[i] ** 2 * feet[j]) / (hs[j] ** 2 - hs[i] ** 2)
        rad = hs[i] * hs[j] * np.linalg.norm(feet[i] - feet[j]) / abs(hs[i] ** 2 - hs[j] ** 2)
        q = c + rad * np.array([math.cos(1.1), math.sin(1.1)])
        ok_el &= close(hs[i] / np.linalg.norm(q - feet[i]), hs[j] / np.linalg.norm(q - feet[j]), 1e-6)
        cs.append(c)
    e, g = cs[1] - cs[0], cs[2] - cs[0]
    ok_col &= abs(e[0] * g[1] - e[1] * g[0]) <= 1e-7 * np.linalg.norm(e) * np.linalg.norm(g)
check("Q7 points on the circles see equal elevations", ok_el)
check("Q7 the three centres are collinear (random examples)", ok_col)

# ---------------------------------------------------------------- Q8 stock control
X, r, b, p, T, a_, c_ = sp.symbols("X r b p T a c", positive=True)
q = sp.symbols("q", positive=True)
store = b * sp.integrate(X - r * t, (t, 0, X / r))
check("Q8 storage cost bX^2/(2r)", sp.simplify(store - b * X**2 / (2 * r)) == 0)
profit = (p + q) * X - (a_ + q * X) - store - c_ * T
square = p**2 * r / (2 * b) - a_ - c_ * T - b / (2 * r) * (X - p * r / b) ** 2
check("Q8 completed square for the profit", sp.simplify(profit - square) == 0)
ok = True
for _ in range(2000):
    rv, bv, pv, av, cv = rng.uniform(0.1, 5, 5)
    Tv = pv / bv + rng.uniform(0, 3)
    Xs = pv * rv / bv
    ok &= Xs <= rv * Tv + 1e-12
    best = pv * Xs - bv * Xs**2 / (2 * rv) - av - cv * Tv
    ok &= (best > 0) == (pv**2 > 2 * (av + cv * Tv) * bv / rv)
check("Q8 maximiser admissible when T >= p/b and profitable iff condition", ok)

# ---------------------------------------------------------------- Q9 rod on two strings
for A, B in [(1, 1.2), (1, 2), (2, 5), (0.5, 3)]:
    half = math.asin(A / B)

    def eqs(z, A=A, B=B, half=half):
        phi, TA, TB, F = z          # phi: tilt of the bisector of angle AOB from the downward vertical
        pa = B * np.array([math.sin(phi - half), -math.cos(phi - half)])
        pb = B * np.array([math.sin(phi + half), -math.cos(phi + half)])
        ab = (pb - pa) / np.linalg.norm(pb - pa)
        ea = TA * (-pa / B) + F * ab + np.array([0, -1.0])
        eb = TB * (-pb / B) - F * ab + np.array([0, -2.0])
        return [*ea, *eb]

    z = optimize.fsolve(eqs, [0.1, 1, 2, 0], xtol=1e-13)
    phi, TA = z[0], z[1]
    check(f"Q9 tan(theta) a={A} b={B}", close(math.tan(abs(phi)), A / (3 * math.sqrt(B * B - A * A))))
    check(f"Q9 tension in OA a={A} b={B}", close(TA, 3 * B / math.sqrt(9 * B * B - 8 * A * A)))

# ---------------------------------------------------------------- Q10 truck and trailer
for m, l, lam, u in [(1, 1, 1, 1), (3, 2, 7, 0.5), (0.4, 1.5, 0.3, 4)]:
    rhs = lambda s, y: [y[1], lam * max(u * s - y[0], 0) / (l * m)]
    slack = lambda s, y: u * s - y[0]
    slack.terminal, slack.direction = True, -1
    sol = integrate.solve_ivp(rhs, (1e-12, 100), [0, 0], events=slack, rtol=1e-11, atol=1e-13, max_step=0.05)
    t1, v_tr = sol.t_events[0][0], sol.y_events[0][0][1]
    total = t1 + l / (v_tr - u)
    check(f"Q10 trailer speed 2u and collision time (m={m}, l={l})",
          close(v_tr, 2 * u, 1e-6) and close(total, math.pi * math.sqrt(l * m / lam) + l / u, 1e-6))

# ---------------------------------------------------------------- Q11 firework
for u, v in [(1, 3), (2, 2), (3, 1), (10, 1), (1, 1.01), (5, 4.9)]:
    grav = 9.8
    H = v * v / (2 * grav)

    def dist(al, u=u, v=v):
        out = 0
        for s in (1, -1):
            roots = np.roots([-grav / 2, s * u * math.sin(al), H])
            out += u * math.cos(al) * max(roots.real)
        return out

    als = np.linspace(0, math.pi / 2, 4001)
    i = int(np.argmax([dist(z) for z in als]))
    res = optimize.minimize_scalar(lambda z: -dist(z), bounds=(als[max(i - 2, 0)], als[min(i + 2, 4000)]),
                                   method="bounded", options={"xatol": 1e-12})
    best = max(-res.fun, dist(als[i]))
    expect = 2 * u * v / grav if u <= v else (u * u + v * v) / grav
    check(f"Q11 greatest separation u={u} v={v}", close(best, expect, 1e-6))

# ---------------------------------------------------------------- Q12 craps
pt = {}
for i in range(1, 7):
    for j in range(1, 7):
        pt[i + j] = pt.get(i + j, Fr(0)) + Fr(1, 36)
check("Q12 win on first throw 2/9", pt[7] + pt[11] == Fr(2, 9))
POINTS = [4, 5, 6, 8, 9, 10]
alive = {s: pt[s] for s in POINTS}        # probability of each point still undecided after throw 1
win, more = {}, {1: sum(alive.values())}
for n in range(2, 26):
    win[n] = sum(alive[s] * pt[s] for s in POINTS)
    alive = {s: alive[s] * (1 - pt[s] - pt[7]) for s in POINTS}
    more[n] = sum(alive.values())
check("Q12 P(more than one throw) = 2/3", more[1] == Fr(2, 3))
formula = lambda n: Fr(1, 48) * Fr(3, 4) ** (n - 2) + Fr(1, 27) * Fr(13, 18) ** (n - 2) + Fr(25, 432) * Fr(25, 36) ** (n - 2)
check("Q12 given formula, n = 2..25", all(win[n] / Fr(2, 3) == formula(n) for n in range(2, 26)))
ok = True
for m in range(2, 13):
    den = Fr(1, 6) * Fr(3, 4) ** (m - 1) + Fr(2, 9) * Fr(13, 18) ** (m - 1) + Fr(5, 18) * Fr(25, 36) ** (m - 1)
    ok &= more[m] == den
    for n in range(m + 1, 25):
        num = Fr(1, 72) * Fr(3, 4) ** (n - 2) + Fr(2, 81) * Fr(13, 18) ** (n - 2) + Fr(25, 648) * Fr(25, 36) ** (n - 2)
        ok &= win[n] / more[m] == num / den
check("Q12 P(win on n | more than m throws), m = 2..12", ok)
N = 1_000_000
roll = lambda k: rng.integers(1, 7, k) + rng.integers(1, 7, k)
first = roll(N)
pts = first[np.isin(first, POINTS)]
length = np.zeros(pts.size, int)
won = np.zeros(pts.size, bool)
live = np.arange(pts.size)
k = 1
while live.size:
    k += 1
    d = roll(live.size)
    end = (d == 7) | (d == pts[live])
    length[live[end]] = k
    won[live[end]] = d[end] == pts[live[end]]
    live = live[~end]
m, n = 3, 5
sim = np.sum((length == n) & won) / (np.sum(length > m))
exact = float(win[n] / more[m])
check("Q12 Monte Carlo agrees (m=3, n=5)", abs(sim - exact) < 0.003)

# ---------------------------------------------------------------- Q13 cards
r_, n_ = 3, 10
pv = (n_ - r_) / n_
check("Q13 geometric mean n/(n-r)", close(sum(k * pv * (1 - pv) ** (k - 1) for k in range(1, 2000)), n_ / (n_ - r_)))
H, ok = 1.0, True
for n in range(2, 2001):
    Hprev, H = H, H + 1 / n
    ok &= H - 1 <= math.log(n) <= Hprev and math.log(n) + 1 / n <= H + 1e-12 and H <= math.log(n) + 1
check("Q13 harmonic bounds for n = 2..2000", ok)
n = 30
tot = 0
for _ in range(20000):
    seen, c = set(), 0
    while len(seen) < n:
        seen.add(random.randrange(n)); c += 1
    tot += c
check("Q13 expected packets n H_n (simulation)", abs(tot / 20000 / (n * sum(1 / k for k in range(1, n + 1))) - 1) < 0.015)

# ---------------------------------------------------------------- Q14 darts
a_s, rr = sp.symbols("a r", positive=True)
E1 = sp.integrate(rr * 2 * rr / a_s**2, (rr, 0, a_s))
E2 = sp.integrate(rr**2 * 2 * rr / a_s**2, (rr, 0, a_s))
check("Q14 variance a^2/18", sp.simplify(E2 - E1**2 - a_s**2 / 18) == 0)
L = lambda m: m + 12 * Fr(9, 10) ** m
check("Q14 best m = 2", min(range(1, 61), key=L) == 2 and L(0) > L(2))
check("Q14 L(1), L(2), L(3)", (L(1), L(2), L(3)) == (Fr(118, 10), Fr(1172, 100), Fr(11748, 1000)))
rs = np.sqrt(rng.random(2_000_000))
check("Q14 Var R by simulation", abs(rs.var() - 1 / 18) < 2e-4)
pts = rng.uniform(-1, 1, (6_000_000, 2))
pts = pts[(pts**2).sum(1) <= 1]
pts = pts[: (len(pts) // 2) * 2].reshape(-1, 2, 2)
hit = ((pts**2).sum(2) <= 0.1).any(1)
check("Q14 expected loss at m = 2 by simulation", abs(14 - 12 * hit.mean() - float(L(2))) < 0.02)

print(f"\n{len(FAILS)} failure(s)")
sys.exit(1 if FAILS else 0)
