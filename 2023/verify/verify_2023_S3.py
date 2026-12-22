#!/usr/bin/env python3
"""Independent checks of every answer and key intermediate result in 2023-S3-MS.tex."""
import itertools
import math
import random
from fractions import Fraction

import numpy as np
import sympy as sp
from scipy.integrate import quad, solve_ivp

results = []


def check(name, cond):
    ok = bool(cond)
    results.append(ok)
    print(("PASS " if ok else "FAIL ") + name)


def close(a, b, tol=1e-9):
    return abs(a - b) <= tol * max(1.0, abs(a), abs(b))


rnd = random.Random(2023)
x, y, a, p, q, s, t = sp.symbols("x y a p q s t")

# ---------------- Q1
P_, Q_ = (2 * a * p, a * p**2), (2 * a * q, a * q**2)
line = (p + q) * x - 2 * y - 2 * a * p * q
check("Q1(i) line through P and Q", all(sp.expand(line.subs({x: u, y: v})) == 0 for u, v in (P_, Q_)))
tang = sp.expand((6 + 2 * p * q) ** 2 - 4 * ((p + q) ** 2 + 4))
star = sp.expand((p + q) ** 2 - p**2 * q**2 - 6 * p * q - 5)
check("Q1(i) tangency condition equals (*)", sp.expand(tang + 4 * star) == 0)
check("Q1(ii) quadratic in q and discriminant",
      sp.expand(star + ((p**2 - 1) * q**2 + 4 * p * q + 5 - p**2)) == 0
      and sp.expand((4 * p) ** 2 - 4 * (p**2 - 1) * (5 - p**2) - 4 * (p**2 - 1) ** 2 - 16) == 0)


def dist(u, v):
    return abs(-6 - 2 * u * v) / math.sqrt((u + v) ** 2 + 4)  # a = 1


ok = True
for _ in range(300):
    pv = rnd.uniform(-6, 6)
    r = np.roots([pv * pv - 1, 4 * pv, 5 - pv * pv])
    q1, q2 = r.real
    ok &= np.all(abs(r.imag) < 1e-9) and close(q1 + q2, -4 * pv / (pv**2 - 1), 1e-7) and close(q1 * q2, (5 - pv**2) / (pv**2 - 1), 1e-7)
    ok &= all(close(dist(u, v), 2, 1e-6) for u, v in ((pv, q1), (pv, q2), (q1, q2)))
check("Q1(iii) all three sides touch the circle, 300 values of p", ok)

# ---------------- Q2
ok = True
for k in (1.3, 2, 7):
    al = math.atan(1 / k)
    ok &= close(k * (1 + math.sin(al)), k + math.cos(al))
    A = 0.5 * quad(lambda th: (k * (1 + math.sin(th))) ** 2, 0, al)[0]
    B = 0.5 * quad(lambda th: (k + math.cos(th)) ** 2, al, math.pi)[0]
    ok &= close(A, k * k / 4 * (3 * al - math.sin(al) * math.cos(al)) + k * k * (1 - math.cos(al)))
    ok &= close(B, ((2 * k * k + 1) * (math.pi - al) - 4 * k * math.sin(al) - math.sin(al) * math.cos(al)) / 4)
    ok &= close(0.5 * quad(lambda th: (k * (1 + math.sin(th))) ** 2, 0, math.pi)[0], k * k * (3 * math.pi / 4 + 2))
    ok &= close(0.5 * quad(lambda th: (k + math.cos(th)) ** 2, 0, math.pi)[0], math.pi * (2 * k * k + 1) / 4)
check("Q2 areas", ok)


def ratios(k):
    al = math.atan(1 / k)
    R = (k * k / 4 * (3 * al - math.sin(al) * math.cos(al)) + 2 * k * k * math.sin(al / 2) ** 2
         + ((2 * k * k + 1) * (math.pi - al) - 4 * k * math.sin(al) - math.sin(al) * math.cos(al)) / 4)
    return R / (math.pi * (2 * k * k + 1) / 4), R / (k * k * (3 * math.pi / 4 + 2))


r1, r2 = ratios(1e6)
check("Q2(iv) limits 1 and 2pi/(3pi+8)", close(r1, 1, 1e-5) and close(r2, 2 * math.pi / (3 * math.pi + 8), 1e-5))

# ---------------- Q3
ok = True
for _ in range(300):
    av = complex(rnd.uniform(-3, 3), rnd.uniform(-3, 3))
    sv = rnd.uniform(0.05, 5)
    bv = -3 * av
    z = [av + sv * bv * 1j, av - sv * bv * 1j, av + bv]
    e1, e2, e3 = sum(z), z[0] * z[1] + z[0] * z[2] + z[1] * z[2], z[0] * z[1] * z[2]
    pv, qv = e2, -e3
    w = pv**3 / qv**2
    ok &= abs(e1) < 1e-9 and abs(w.imag) < 1e-7 * max(1, abs(w)) and w.real > -27 / 4
    ok &= close(w.real, 27 * (3 * sv**2 - 1) ** 3 / (4 * (9 * sv**2 + 1) ** 2), 1e-7)
    ok &= close(abs(z[0] - z[2]), abs(z[1] - z[2]), 1e-9)
check("Q3(ii),(iv) roots, p^3/q^2 and bound", ok)
f = (3 * x - 1) ** 3 / (9 * x + 1) ** 2
check("Q3(iii) derivative", sp.simplify(sp.diff(f, x) - 27 * (3 * x - 1) ** 2 * (x + 1) / (9 * x + 1) ** 3) == 0)
check("Q3(iii) asymptote and points",
      sp.limit(f - (x / 3 - sp.Rational(11, 27)), x, sp.oo) == 0 and f.subs(x, -1) == -1 and f.subs(x, 0) == -1
      and sp.diff(f, x, 2).subs(x, -1) < 0)

# ---------------- Q4
ok1, ok2 = True, True
for n in range(1, 10):
    S = sum(sp.binomial(2 * n + 1, 2 * r) * x ** (2 * n + 1 - 2 * r) * (x**2 - 1) ** r for r in range(n + 1))
    ok1 &= sp.expand(S - sp.chebyshevt(2 * n + 1, x)) == 0
    pp = sp.Poly(sp.expand(S + 1), x)
    ok2 &= pp.coeff_monomial(x ** (2 * n + 1)) == 4**n
    ok2 &= pp.coeff_monomial(x ** (2 * n - 1)) == -(2 * n + 1) * sp.Integer(2) ** (2 * n - 2)
    quo, rem = sp.div(pp, sp.Poly(x + 1, x))
    c, facs = sp.factor_list(quo.as_expr())
    qq = sp.sqrt(c)
    for fac, m in facs:
        ok2 &= m % 2 == 0
        qq *= fac ** (m // 2)
    qp = sp.Poly(sp.expand(qq), x)
    if qp.LC() < 0:
        qp = -qp
    ok2 &= rem.is_zero and qp.LC() == 2**n
    if n >= 2:
        ok2 &= qp.coeff_monomial(x ** (n - 2)) == sp.Integer(2) ** (n - 2) * (1 - n)
check("Q4(i) identity, n = 1..9", ok1)
check("Q4(ii)-(iv) coefficients of p and q, n = 1..9", ok2)

# ---------------- Q5
sols = []
for xv in range(1, 5001):
    d = 2 * xv - 7
    if d > 0 and (14 * xv) % d == 0:
        sols.append((xv, 14 * xv // d))
check("Q5(i) solutions", sorted(sols) == [(4, 56), (7, 14), (28, 8)])
primes = [n for n in range(2, 2000) if all(n % d for d in range(2, math.isqrt(n) + 1))]
sq = [(u, v) for u in primes for v in primes if math.isqrt(u * u + u * v + v * v) ** 2 == u * u + u * v + v * v]
check("Q5(ii) only (3,5), (5,3)", sq == [(3, 5), (5, 3)])


def is_cube(m):
    r = round(m ** (1 / 3))
    return any((r + d) ** 3 == m for d in (-1, 0, 1))


check("Q5(iii) no cubes for primes below 2000", not any(is_cube(u**3 + v**3 + 3 * u * v * v) for u in primes for v in primes))
n = sp.symbols("n")
check("Q5(ii) discriminant (n-3)^2 - 12", sp.expand((n + 1) ** 2 - 4 * (2 * n + 1) - ((n - 3) ** 2 - 12)) == 0)

# ---------------- Q6
grid = [i / 100 for i in range(0, 1201)]
check("Q6(i) cosh^2 >= 1 + x^2", all(math.cosh(v) ** 2 >= 1 + v * v - 1e-12 for v in grid))
h = (1 + x**2) * sp.sinh(x) - x * sp.cosh(x)
check("Q6(ii)(b) derivative", sp.simplify(sp.diff(h, x) - x**2 * sp.cosh(x) - x * sp.sinh(x)) == 0)
check("Q6(ii)(c) derivative",
      sp.simplify((sp.diff(sp.cosh(x) ** 2 / (1 + x**2), x) - 2 * sp.cosh(x) * h / (1 + x**2) ** 2).rewrite(sp.exp)) == 0)
gp = lambda v: 1 / (1 + v * v) - math.pi / 2 / math.cosh(v) ** 2
signs = [gp(v) > 0 for v in grid]
check("Q6(ii)(d) one sign change of g' for x > 0", sum(a_ != b_ for a_, b_ in zip(signs, signs[1:])) == 1)
g = lambda v: math.atan(v) - math.pi / 2 * math.tanh(v)
check("Q6(ii)(e) g < 0 for x > 0 and g -> 0", all(g(v) < 0 for v in grid[1:]) and abs(g(1e8)) < 1e-6)
check("Q6 official claim 'g' increasing' is false", gp(12) < gp(3))
check("Q6(i) asymptote pi/2 - 1", close(math.atan(1e9) - 1, math.pi / 2 - 1, 1e-8))

# ---------------- Q7
fn = lambda v: math.exp(v) * math.cos(3 * v)
check("Q7(i)", close(quad(lambda v: fn(math.sqrt(v)), 0, 1)[0], 2 * quad(lambda v: v * fn(v), 0, 1)[0]))
check("Q7(ii) g = x", close(quad(lambda v: v * v, 0, 1)[0], quad(lambda v: math.sqrt(v), 0, 1)[0] - 1 / 3))
check("Q7(iii) h = x^2/2", close(quad(lambda v: v * v, 0, 1)[0], 2 * 0.5 - 2 * quad(lambda v: v * v / 2, 0, 1)[0] - 1 / 3))
av = 2
check("Q7(iv) a = 2, k = e^{-2x}",
      close(quad(lambda v: math.exp(av * v) * math.exp(-2 * v) ** 2, 0, 1)[0],
            2 * quad(lambda v: math.exp(-2 * v), 0, 1)[0] + math.exp(-av) / av - 1 / av**2 - 0.25))
A_ = sp.symbols("A", nonzero=True)
check("Q7(iv) completed square",
      sp.simplify(sp.exp(-A_) / A_ - 1 / A_**2 - sp.Rational(1, 4) + (1 - sp.exp(-A_)) / A_ + (A_ - 2) ** 2 / (4 * A_**2)) == 0)


# ---------------- Q8
def ode(expr, c1, c0):
    return sp.simplify(sp.diff(expr, x, 2) + c1 * sp.diff(expr, x) + c0 * expr) == 0


g1, g2 = x * sp.exp(-x), (2 - x) * sp.exp(x - 2)
check("Q8(i),(ii) g1, g2 solve their equations and join C1 at 1",
      ode(g1, 2, 1) and ode(g2, -2, 1) and g1.subs(x, 1) == g2.subs(x, 1)
      and sp.diff(g1, x).subs(x, 1) == 0 == sp.diff(g2, x).subs(x, 1))
check("Q8(iii) reflection in x = 1", sp.simplify(g2 - g1.subs(x, 2 - x)) == 0)
h0 = sp.exp(-x) * sp.sin(x)
ya = sp.exp(x - sp.pi / 2) * sp.cos(x)
yb = sp.exp(2 * sp.pi - x) * sp.sin(x)
check("Q8(v) pieces solve their equations", ode(h0, 2, 2) and ode(ya, -2, 2) and ode(yb, 2, 2))
join = lambda u, v, pt: all(sp.simplify((sp.diff(u, x, k) - sp.diff(v, x, k)).subs(x, pt)) == 0 for k in (0, 1))
check("Q8(v) C1 joins at pi/4 and 5pi/4", join(h0, ya, sp.pi / 4) and join(ya, yb, 5 * sp.pi / 4))
sol = solve_ivp(lambda t_, Y: [Y[1], -2 * abs(Y[1]) - 2 * Y[0]], (0, 9 * math.pi / 4), [0, 1], rtol=1e-11, atol=1e-13,
                dense_output=True, max_step=0.01)


def piecewise(v):
    if v <= math.pi / 4:
        return math.exp(-v) * math.sin(v)
    if v <= 5 * math.pi / 4:
        return math.exp(v - math.pi / 2) * math.cos(v)
    return math.exp(2 * math.pi - v) * math.sin(v)


check("Q8(v) numerical solution agrees", all(close(sol.sol(v)[0], piecewise(v), 1e-5) for v in np.linspace(0, 9 * math.pi / 4, 200)))

# ---------------- Q9
m, M, u, r = 1.3, 4.1, 2.2, 1.7


def rhs(t_, Y):
    xa, ya_, xb, yb_, vxa, vya, vxb, vyb = Y
    dx, dy = xb - xa, yb_ - ya_
    dvx, dvy = vxb - vxa, vyb - vya
    L = math.hypot(dx, dy)
    ex, ey = dx / L, dy / L
    T = (dvx**2 + dvy**2 - (ex * dvx + ey * dvy) ** 2) / L / (1 / m + 1 / M)
    return [vxa, vya, vxb, vyb, T * ex / m, T * ey / m, -T * ex / M, -T * ey / M]


sol = solve_ivp(rhs, (0, 8), [0, 0, r, 0, 0, u, 0, 0], rtol=1e-11, atol=1e-13, dense_output=True)
ok = True
for tv in np.linspace(0, 8, 100):
    Y = sol.sol(tv)
    th = u * tv / r
    ok &= close(Y[2], Y[0] + r * math.cos(th), 1e-6) and close(Y[3], Y[1] - r * math.sin(th), 1e-6)
    ok &= close(Y[1], (m * u * tv + M * r * math.sin(th)) / (m + M), 1e-6) and close(m * Y[1] + M * Y[3], m * u * tv, 1e-6)
check("Q9 theta = ut/r, y and momentum (numerical integration)", ok)
check("Q9(vi) negative velocity at t = pi r/u", u * (m + M * math.cos(math.pi)) / (m + M) < 0)


# ---------------- Q10
def forces(beta, xv, k):
    B = np.array([2 * math.sin(2 * beta), 2 * math.cos(2 * beta)])
    C = np.array([0.0, 2.0])
    T = k * (C - B) / np.linalg.norm(C - B)
    loads = [(B / 2, np.array([0.0, -3.0])), (B, T)]
    if xv is not None:
        loads.append((xv * B / 2, np.array([0.0, -1.0])))
    moment = sum(P[0] * F_[1] - P[1] * F_[0] for P, F_ in loads)
    react = -sum(F_ for _, F_ in loads)
    return moment, react[0], react[1]


ok = True
for _ in range(200):
    be = rnd.uniform(0.05, 1.4)
    k = 3 * math.sin(be)
    mo, F_, N_ = forces(be, None, k)
    ok &= abs(mo) < 1e-9 and close(F_, k * math.cos(be)) and close(N_, 3 * math.cos(be) ** 2)
    ok &= close(k**2 / (9 - k**2), (F_ / N_) ** 2)
    xv = rnd.uniform(0, 2)
    be = math.asin(2 / (3 + xv))
    mo, F_, N_ = forces(be, xv, 2)
    ok &= abs(mo) < 1e-9 and close((F_ / N_) ** 2, (xv**2 + 6 * xv + 5) / (4 * (xv + 2) ** 2))
check("Q10 equilibrium in coordinates", ok)
vals = [(xv**2 + 6 * xv + 5) / (4 * (xv + 2) ** 2) for xv in np.linspace(0, 2, 20001)]
check("Q10(ii) max F^2/N^2 = 1/3 at x = 1", close(max(vals), 1 / 3) and close(vals[10000], 1 / 3))

# ---------------- Q11
for nv in (1, 2, 5, 9):
    terms = [nv**k / math.factorial(k) * math.exp(-nv) for k in range(1, 120)]
    ED = sum(tm * (k + 1) / 2 for k, tm in enumerate(terms, start=1))
    ED2 = sum(d * sum(terms[k - 1] / k for k in range(d, 120)) for d in range(1, 120))
    ok = close(ED, (nv + 1 - math.exp(-nv)) / 2) and close(ED2, ED)
    ok &= close(sum((k + 1) * nv**k / math.factorial(k) for k in range(1, 120)), (nv + 1) * math.exp(nv) - 1)
    ok &= close(sum(math.exp(-k) for k in range(1, nv + 1)) / nv, (1 - math.exp(-nv)) / (nv * (math.e - 1)))
    check(f"Q11 n = {nv}", ok)
npr = np.random.default_rng(2023)
Y = npr.poisson(4, 1_000_000)
D = np.where(Y == 0, 0, npr.integers(1, np.maximum(Y, 1) + 1))
check("Q11 simulation of E(D)", abs(D.mean() - (5 - math.exp(-4)) / 2) < 0.01)


# ---------------- Q12
def prob(n_, k, r_):
    if r_ < 0 or r_ > k:
        return Fraction(0)
    return Fraction(math.comb(n_, r_) * math.comb(n_ - r_, 2 * (k - r_)) * 4 ** (k - r_), math.comb(2 * n_, 2 * k))


ok = True
for nv in range(2, 8):
    for k in range(1, nv // 2 + 1):
        count = [0] * (k + 1)
        for c in itertools.combinations(range(2 * nv), 2 * k):
            count[2 * k - len({i // 2 for i in c})] += 1
        ok &= all(Fraction(count[j], math.comb(2 * nv, 2 * k)) == prob(nv, k, j) for j in range(k + 1))
check("Q12(i),(ii) exhaustive n <= 7", ok)
ok = True
for nv in range(2, 31):
    for k in range(1, nv // 2 + 1):
        ok &= all(j * prob(nv, k, j) == Fraction(k * (2 * k - 1), 2 * nv - 1) * prob(nv - 1, k - 1, j - 1) for j in range(1, k + 1))
        ok &= sum(j * prob(nv, k, j) for j in range(k + 1)) == Fraction(k * (2 * k - 1), 2 * nv - 1)
check("Q12(iii) recurrence and expectation n <= 30", ok)

print(f"\n{sum(results)}/{len(results)} checks passed")
raise SystemExit(0 if all(results) else 1)
