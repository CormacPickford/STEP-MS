#!/usr/bin/env python3
"""Independent checks of every answer and key intermediate result in 2024-S2-MS.tex."""
import itertools
import math
import random
from fractions import Fraction

import mpmath as mp
import numpy as np
import sympy as sp
from scipy.integrate import quad

results = []


def check(name, cond):
    ok = bool(cond)
    results.append(ok)
    print(("PASS " if ok else "FAIL ") + name)


def close(a, b, tol=1e-9):
    return abs(a - b) <= tol * max(1.0, abs(a), abs(b))


rnd = random.Random(2024)

# ---------------- Q1
ok = True
for n in range(1, 40):
    for k in range(1, 12):
        for c in range(1, 40):
            lhs = sum(range(c, c + n + k))
            rhs = sum(range(c + n + k, c + 2 * n + k))
            ok &= (lhs == rhs) == (2 * n * n + k == 2 * c * k + k * k)
check("Q1(i) condition equals direct summation", ok)


def sols(k, nmax=200):
    out = []
    for n in range(1, nmax):
        num = 2 * n * n + k - k * k
        if num % (2 * k) == 0 and num // (2 * k) >= 1:
            out.append((n, num // (2 * k)))
    return out


check("Q1(ii)(a) every n, c = n^2", sols(1) == [(n, n * n) for n in range(1, 200)])
check("Q1(ii)(b) odd n >= 3 only (n = 1 gives c = 0)", sols(2) == [(n, (n * n - 1) // 2) for n in range(3, 200, 2)])
check("Q1(iii) no solutions for k = 4", sols(4, 100000) == [])
c1 = [(k, n) for n in range(1, 300) for k in range(1, 500) if 2 * n * n == k * k + k]
check("Q1(iv) pairs (1,1), (8,6), (49,35), (288,204)", c1 == [(1, 1), (8, 6), (49, 35), (288, 204)])
N, K = sp.symbols("N K")
Np, Kp = 3 * N + 2 * K + 1, 4 * N + 3 * K + 1
check("Q1(iv)(b) recurrence identity", sp.expand(2 * Np**2 - Kp * (Kp + 1) - (2 * N**2 - K**2 - K)) == 0)

# ---------------- Q2
for m in range(6):
    s = sum((-1) ** k / 2 ** (3 * (k + 1)) / (3 * k + m + 1) for k in range(60))
    check(f"Q2(i) series, m = {m}", close(s, quad(lambda x: x**m / (8 + x**3), 0, 1)[0]))
s2 = sum((-1) ** k / 2 ** (3 * k + 3) * (1 / (3 * k + 3) - 2 / (3 * k + 2) + 4 / (3 * k + 1)) for k in range(60))
check("Q2(ii) ln(3/2)", close(s2, math.log(1.5)))
s3 = sum((-1) ** k / 2 ** (3 * k + 3) * 72 * (2 * k + 1) / ((3 * k + 1) * (3 * k + 2)) for k in range(60))
check("Q2(iii) pi*sqrt3 - ln3", close(s3, math.pi * math.sqrt(3) - math.log(3)))
x = sp.symbols("x")
check("Q2(iii) partial fractions", sp.simplify((24 * x + 24) / (8 + x**3) - (2 * (x + 8) / (x * x - 2 * x + 4) - 2 / (x + 2))) == 0)


# ---------------- Q3
def point(q):
    """second intersection with the unit circle of the line from N(-1,0) through (0,q)"""
    return ((1 - q * q) / (1 + q * q), 2 * q / (1 + q * q))


def same(p, r):
    return close(p[0], r[0]) and close(p[1], r[1])


ok1 = ok2 = ok3 = ok4 = ok5 = True
r3 = math.sqrt(3)
for _ in range(400):
    th = rnd.uniform(-3.1, 3.1)
    q = math.tan(th / 2)
    ok1 &= same(point(q), (math.cos(th), math.sin(th)))
    if abs(q - 1) > 1e-3:
        ok2 &= same(point((1 + q) / (1 - q)), (math.cos(th + math.pi / 2), math.sin(th + math.pi / 2)))
    if abs(q - r3) > 1e-3:
        f2 = (1 + r3 * q) / (r3 - q)
        ok3 &= same(point(f2), (math.cos(th + math.pi / 3), math.sin(th + math.pi / 3)))
    if abs(q + 1) > 1e-3:
        ok4 &= same(point((1 - q) / (1 + q)), (math.sin(th), math.cos(th)))
    q = rnd.uniform(0.01, 0.99)
    th = 2 * math.atan(q)
    f2 = (1 + r3 * q) / (r3 - q)
    f3 = (1 - f2) / (1 + f2)
    f4 = (r3 * f3 - 1) / (r3 + f3)  # inverse of f2
    ok5 &= same(point(f4), (math.cos(-math.pi / 6 - th), math.sin(-math.pi / 6 - th)))
check("Q3(i) q = tan(theta/2)", ok1)
check("Q3(ii) P1 is P rotated through pi/2", ok2)
check("Q3(iii)(a) f2 rotates P through pi/3", ok3)
check("Q3(iii)(b) P3 is the reflection in y = x", ok4)
check("Q3(iii)(c) P4 is the reflection in y = -x tan(pi/12)", ok5)

# ---------------- Q4
ok1 = ok2 = ok3 = True
g = np.random.default_rng(4)
for _ in range(500):
    X, Y = g.normal(size=3), g.normal(size=3)
    nx, ny = np.linalg.norm(X), np.linalg.norm(Y)
    b = nx * Y + ny * X
    nb = np.linalg.norm(b)
    ok1 &= close(b @ X / nb / nx, b @ Y / nb / ny) and b @ X > 0
    B = b / (nx + ny)
    ok2 &= np.allclose(B, X + nx / (nx + ny) * (Y - X))
    ok3 &= close(b @ (Y - X), (ny - nx) * (nx * ny + X @ Y))
check("Q4(i)(a) equal acute angles", ok1)
check("Q4(i)(b) lambda and ratio |x|:|y|", ok2)
check("Q4(i)(c) factorisation", ok3)
ok = True
for _ in range(2000):
    p, q, r = g.normal(size=(3, 3))
    bis = lambda u, v: np.linalg.norm(u) * v + np.linalg.norm(v) * u
    a, b, c = bis(p, q), bis(q, r), bis(r, p)
    ok &= np.sign(a @ b) == np.sign(b @ c) == np.sign(c @ a)
check("Q4(ii) the three angles are of the same type", ok)

# ---------------- Q5
R = 2000
rng = lambda f: {f(n) for n in range(-R, R + 1)}
cut = lambda S, lim=10**6: {v for v in S if v <= lim}
check("Q5(i) same range", cut(rng(lambda n: n * n + 6 * n + 11)) == cut(rng(lambda n: n * n + 2)))
check("Q5(ii) disjoint", not rng(lambda n: n * n + 6 * n + 11) & rng(lambda n: n * n - 2 * n + 5))
check("Q5(iii) only 2", rng(lambda n: n * n - 2 * n - 6) & rng(lambda n: n * n - 4 * n + 2) == {2})
check("Q5(iv) only -11 and 10", rng(lambda n: n**3 - 3 * n * n + 7 * n) & rng(lambda n: n**3 + 4 * n - 6) == {-11, 10})

# ---------------- Q6
T, a, b = Fraction(1), Fraction(1), Fraction(1)
partial = Fraction(1)
ok1 = ok2 = ok3 = True
for n in range(1, 41):
    T *= Fraction(2 * n - 1, 2 * n)
    a *= (Fraction(-1, 2) - n + 1) * -1 / n
    b *= (Fraction(-3, 2) - n + 1) * -1 / n
    partial += a
    ok1 &= T == Fraction(math.comb(2 * n, n), 4**n) == a
    ok2 &= b == (2 * n + 1) * a
    ok3 &= Fraction((2 * n + 1) * math.comb(2 * n, n), 4**n) == sum(Fraction(math.comb(2 * r, r), 4**r) for r in range(n + 1))
check("Q6(i)-(ii) T_n = a_n = C(2n,n)/4^n", ok1)
check("Q6(iii) b_r = (2r+1) a_r", ok2)
check("Q6(iv) sum identity", ok3)

# ---------------- Q7
k = sp.symbols("k")
y2 = k * k
check("Q7(ii)(a) quartic", sp.expand((x * x - 2 * x + y2) * (x * x + 2 * x + y2) - sp.Rational(1, 16)
                                    - (x**4 + 2 * (k * k - 2) * x * x + k**4 - sp.Rational(1, 16))) == 0)


def count(kv):
    kv = mp.mpf(kv)
    disc = mp.mpf(65) / 16 - 4 * kv * kv
    if disc < -mp.mpf("1e-30"):
        return 0
    disc = max(disc, 0)
    vals = {mp.nstr(2 - kv * kv + s * mp.sqrt(disc), 25) for s in (1, -1)}
    n = 0
    for v in vals:
        v = mp.mpf(v)
        n += 1 if abs(v) < mp.mpf("1e-20") else (2 if v > 0 else 0)
    return n


mp.mp.dps = 50
kmax = mp.sqrt(65) / 8
check("Q7(ii)(a) counts 2,3,4,2,0", [count(v) for v in (0.2, 0.499, 0.5, 0.501, 1.0, kmax, 1.02)]
      == [2, 2, 3, 4, 4, 2, 0])
check("Q7(ii)(b) x^2 = 63/64 at the top", close(float(2 - kmax**2), 63 / 64))
xi = math.sqrt(8 + math.sqrt(65)) / 2
F = lambda u, v: ((v * v + (u - 1) ** 2 - 1) * (v * v + (u + 1) ** 2 - 1)) - 1 / 16
check("Q7(ii)(d) intercepts and turning points",
      close(F(xi, 0), 0) and close(F(0, 0.5), 0) and close(F(math.sqrt(63) / 8, math.sqrt(65) / 8), 0))
ok = True
for _ in range(20000):
    u, v = rnd.uniform(-2.5, 2.5), rnd.uniform(-1.5, 1.5)
    ok &= not (v * v + (u - 1) ** 2 < 1 and v * v + (u + 1) ** 2 < 1)
check("Q7(ii)(c) discs are disjoint", ok)

# ---------------- Q8
ok = True
for _ in range(100):
    xn, yn = sorted((rnd.uniform(0.01, 20), rnd.uniform(0.01, 20)), reverse=True)
    xn, yn = mp.mpf(xn), mp.mpf(yn)
    for _ in range(4):
        x1, y1 = (xn + yn) / 2, mp.sqrt(xn * yn)
        ok &= yn < y1 < x1 < xn and 0 < x1 - y1 < (xn - yn) / 2
        xn, yn = x1, y1
check("Q8(i) inequalities", ok)
I = lambda p, q: quad(lambda t: 1 / math.sqrt((p * p + t * t) * (q * q + t * t)), 0, math.inf)[0]
for p, q in ((3, 1), (10, 0.5), (2, 1.9)):
    M = float(mp.agm(p, q))
    check(f"Q8(ii) I(p,q) = I(a,g) = pi/2M for ({p},{q})",
          close(I(p, q), I((p + q) / 2, math.sqrt(p * q))) and close(I(p, q), math.pi / (2 * M)))


# ---------------- Q9
def lands(lam, al):
    """d = g = 1, v^2 = lam; trench walls at x = 1 and x = 2, base y = -2"""
    t = math.tan(al)
    yv = lambda u: u * t - u * u * (1 + t * t) / (2 * lam)
    return yv(1) > 0 and yv(2) < -2


ok = True
for _ in range(20000):
    lam, al = rnd.uniform(0.2, 8), rnd.uniform(0.01, 1.56)
    t = math.tan(al)
    cond = (t - lam) ** 2 < lam * lam - 1 and (2 * t - lam) ** 2 > lam * lam + 4 * (lam - 1) and t > lam / 2
    ok &= lands(lam, al) == cond
    if lands(lam, al):
        ok &= lam > 1 and al > math.pi / 4
check("Q9(i) clearance conditions, lambda > 1, alpha > 45 deg", ok)
ok = True
for lam in (1.0001, 1.01, 1.5, 3, 10, 100):
    lo = max(lam - math.sqrt(lam * lam - 1), (lam + math.sqrt(lam * lam + 4 * lam - 4)) / 2)
    hi = lam + math.sqrt(lam * lam - 1)
    ok &= lo < hi and lands(lam, math.atan((lo + hi) / 2))
check("Q9(ii) a suitable alpha exists for lambda > 1", ok)

# ---------------- Q10
m, M_, gg, al, P, Fr, Nn, acc = sp.symbols("m M g alpha P F N a")
sol = sp.solve([sp.Eq(P, (M_ + m) * acc), sp.Eq(Nn * sp.sin(al) - Fr * sp.cos(al), m * acc),
                sp.Eq(Nn * sp.cos(al) + Fr * sp.sin(al), m * gg)], [Fr, Nn, acc], dict=True)[0]
check("Q10(ii) friction", sp.simplify(sol[Fr] - m / (M_ + m) * ((M_ + m) * gg * sp.sin(al) - P * sp.cos(al))) == 0)
check("Q10(ii) normal reaction", sp.simplify(sol[Nn] - m / (M_ + m) * ((M_ + m) * gg * sp.cos(al) + P * sp.sin(al))) == 0)
ok = True
for _ in range(4000):
    a1 = rnd.uniform(0.02, math.pi / 4 - 0.01)
    lm = rnd.uniform(0.005, a1 - 0.001)
    Pv = rnd.uniform(0, 3)
    f = math.sin(a1) - Pv * math.cos(a1)
    nr = math.cos(a1) + Pv * math.sin(a1)
    ok &= (abs(f) <= math.tan(lm) * nr) == (math.tan(a1 - lm) <= Pv <= math.tan(a1 + lm))
check("Q10(iii) range of P", ok)

# ---------------- Q11
check("Q11(i) max of n^(1/n) at n = 3", max(range(1, 2000), key=lambda n: n ** (1 / n)) == 3)
check("Q11(i) stationary value at e", sp.solve(sp.diff(x ** (1 / x), x), x) == [sp.E])


def expected(N, k, p):
    total = 0
    for bits in itertools.product((0, 1), repeat=N):
        pr = 1
        for bit in bits:
            pr *= p if bit else 1 - p
        tests = 0
        for i in range(0, N, k):
            tests += 1 + (k if any(bits[i:i + k]) else 0)
        total += pr * tests
    return total


check("Q11(ii) expectation", all(close(expected(N_, k_, p), N_ * (1 + 1 / k_ - (1 - p) ** k_))
                                 for N_, k_, p in ((6, 2, 0.3), (6, 3, 0.1), (12, 4, 0.25), (12, 3, 0.7))))
pmax = 1 - 3 ** (-1 / 3)
check("Q11(iii) p_max = 1 - 3^(-1/3) > 1/4",
      pmax > 0.25 and close(max(1 - k_ ** (-1 / k_) for k_ in range(2, 200)), pmax))
check("Q11(iv) about 20 per cent", abs(1 + 0.1 - 0.99**10 - 0.196) < 5e-4)

# ---------------- Q12
ok1 = ok2 = ok3 = True
for n in range(3, 13):
    one = two = first = 0
    for t in itertools.product(range(n), repeat=4):
        lo, hi = t.count(min(t)) == 1, t.count(max(t)) == 1
        first += lo
        two += lo and hi
        one += lo != hi
    ok1 &= Fraction(first, n**4) == Fraction((n - 1) ** 2, n**2)
    ok2 &= Fraction(two, n**4) == Fraction((n - 2) * (n - 1) ** 2, n**3)
    ok3 &= Fraction(one, n**4) == Fraction(4 * (n - 1) ** 2, n**3) and (two > one) == (n >= 7)
check("Q12(i) probability of a winner", ok1)
check("Q12(ii) probability of two winners", ok2)
check("Q12(ii) exactly one winner; minimum n = 7", ok3)

print(f"\n{sum(results)}/{len(results)} checks passed")
raise SystemExit(0 if all(results) else 1)
