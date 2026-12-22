#!/usr/bin/env python3
"""Independent checks of every answer and key intermediate result in 2025-S2-MS.tex."""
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


rnd = random.Random(2025)


def sign_roots(f, lo, hi, n=20001):
    """Roots of f on [lo, hi], including exact zeros on the grid."""
    xs = np.linspace(lo, hi, n)
    roots = []
    for x0, x1 in zip(xs, xs[1:]):
        a, b = f(x0), f(x1)
        if a == 0:
            roots.append(x0)
        elif a * b < 0:
            for _ in range(60):
                m = (x0 + x1) / 2
                if f(x0) * f(m) <= 0:
                    x1 = m
                else:
                    x0 = m
            roots.append(x0)
    return roots


def same(found, expected, tol=1e-6):
    return len(found) == len(expected) and all(abs(a - b) < tol for a, b in zip(sorted(found), sorted(expected)))


# ---------------- Q1
m1 = lambda x: min(x * x, 2 * x)
check("Q1(ii) roots", same(sign_roots(lambda x: 2 * m1(x) - 5 * x + 3, -10.0001, 10), [1, 1.5, 3]))
g = lambda x, m: min(x * x, 2 * x) + min(x**3, 4 * x) - m * x
check("Q1(iii) m=2", all(abs(g(x, 2)) < 1e-12 for x in (0, 1)) and
      all(abs(g(k / 1000, 2)) > 1e-9 for k in range(-6000, 6001) if k not in (0, 1000)))
check("Q1(iii) m=6", all((abs(g(k / 1000, 6)) < 1e-9) == (-2 <= k / 1000 <= 0 or k / 1000 >= 2)
                         for k in range(-6000, 6001)))
h = lambda x: 2 * min(x**2, x**3) - 5 * x
s = math.sqrt(5 / 6)
for x, y, kind in [(-s, 10 / 3 * s, 1), (s, -10 / 3 * s, -1), (1, -3, 1), (1.25, -25 / 8, -1)]:
    check(f"Q1(iv) turning point at x={x:.3f}", close(h(x), y) and
          all(kind * (h(x) - h(x + d)) > 0 for d in (-1e-3, 1e-3)))
check("Q1(iv) minimum at 5/4 is lower", -25 / 8 < -10 / 3 * s)
check("Q1(iv) intercepts", close(h(-math.sqrt(2.5)), 0) and close(h(2.5), 0) and abs(h(math.sqrt(2.5))) > 1)

# ---------------- Q2
y = sp.symbols("y")
check("Q2(i)(b) quartic", sp.expand((sp.Rational(7, 2) + y**2) ** 2 - (sp.Rational(25, 4) + y**2))
      == y**4 + 6 * y**2 + 6)
check("Q2(i)(c) no real root", not sign_roots(lambda x: x * x + abs(x + 3.5) - 2.5, -30, 30))
for b in (0.51, 0.6, 0.74):
    yy = (b * b - 0.25) ** 0.25
    check(f"Q2(i)(d) b={b}", abs((1j * yy) ** 2 + abs(1j * yy + b) - 0.5) < 1e-12 and
          sign_roots(lambda x: x * x + abs(x + b) - 0.5, -5, 5))
w = complex(-0.5, math.sqrt(3) / 2)
roots = [0, w, w**2, -2 * w, -2 * w**2]
check("Q2(ii) five roots", all(abs(z**3 + abs(z + 2) ** 2 - 4) < 1e-12 for z in roots))
found = []
for _ in range(1500):
    z = complex(rnd.uniform(-4, 4), rnd.uniform(-4, 4))
    for _ in range(60):
        F = z**3 + abs(z + 2) ** 2 - 4
        J = np.array([[(3 * z * z).real + 2 * (z.real + 2), -(3 * z * z).imag + 2 * z.imag],
                      [(3 * z * z).imag, (3 * z * z).real]])
        try:
            d = np.linalg.solve(J, [F.real, F.imag])
        except np.linalg.LinAlgError:
            break
        z -= complex(*d)
    if abs(z**3 + abs(z + 2) ** 2 - 4) < 1e-9 and all(abs(z - u) > 1e-5 for u in found):
        found.append(z)
check("Q2(ii) no other roots found numerically", len(found) == 5)

# ---------------- Q3
mp.mp.dps = 40
check("Q3(ii)(a)", mp.mpf(3) ** mp.pi > mp.pi**3)
check("Q3(ii)(b)", mp.mpf(9 / 4) ** mp.sqrt(5) > mp.sqrt(5) ** (mp.mpf(9) / 4))
check("Q3(iii)", all((x + 2) ** x > x ** (x + 2) for x in [1 + k / 500 for k in range(1, 500)]))
check("Q3(iv)", mp.sqrt(2) ** 9 > mp.mpf(9) ** mp.sqrt(2) and mp.e**2 < 8)
check("Q3(v)", mp.mpf(8) ** mp.cbrt(3) > mp.cbrt(3) ** 8 and 3 * mp.cbrt(3) > 4)

# ---------------- Q4
fl = math.floor


def fn(x, n):
    return sum(fl(x + Fraction(k, n)) for k in range(n)) - fl(n * x)


xs = [Fraction(rnd.randint(-4000, 4000), rnd.randint(1, 97)) for _ in range(600)] + [Fraction(k, 6) for k in range(-30, 31)]
check("Q4(ii) f_n vanishes", all(fn(x, n) == 0 for x in xs for n in range(1, 13)))
check("Q4(iii)(a)", all(fl(x / 2) + fl((x + 1) / 2) == fl(x) for x in xs))
check("Q4(iii)(b) sum", all(sum(fl((x + 2**k) / 2 ** (k + 1)) for k in range(60)) == fl(x) + (1 if x < 0 else 0)
                            for x in xs))

# ---------------- Q5
I = lambda f: float(mp.quad(f, [0, 1, 10, mp.inf]))
mp.mp.dps = 30
check("Q5(i)", abs(I(lambda x: (mp.sqrt(x) - 1) / mp.sqrt(x * (x**3 + 1)))) < 1e-8)
check("Q5(ii)", close(I(lambda x: 1 / mp.sqrt(x**3 + 1)), 2 * I(lambda x: 1 / mp.sqrt(x**6 + 1)), 1e-8))
for p, s_ in [(5, 1), (6, 0.5), (4, 1.2)]:
    r = s_ + p / 2 - 2
    a = I(lambda x: x**r / mp.sqrt(x**s_ * (x**p + 1)))
    b = I(lambda x: 1 / mp.sqrt(x**s_ * (x**p + 1)))
    check(f"Q5(iii) p={p} s={s_}", close(a, b, 1e-6))
for k in (0.5, 1, 2, 3):
    p, q = mp.mpf(2) + 2 / mp.mpf(k), 2 * mp.mpf(k) + 2
    # integrate tails analytically after the substitution x -> 1/x to avoid slow decay
    J = lambda p: mp.quad(lambda x: 1 / mp.sqrt(x**p + 1), [0, 1]) + mp.quad(
        lambda u: u ** (p / 2 - 2) / mp.sqrt(1 + u**p), [0, 1])
    check(f"Q5(iv) k={k}", close(float(J(p)), k * float(J(q)), 1e-8))

# ---------------- Q6
a, c, k, x = sp.symbols("a c k x")
Ys = sp.Symbol("Y")
check("Q6(i) double root", sp.expand(2 * k * Ys + (Ys - a) ** 2 - k * (2 * a - k) - (Ys - a + k) ** 2) == 0)
for av, cv in [(3, 1), (1, 4)]:
    r2 = (av - cv) ** 2 / 2
    px, py = (av - cv) / 2, (av + cv) / 2
    check(f"Q6(ii) a={av} c={cv}", close(px**2 + (py - av) ** 2, r2) and
          (close(py, cv + abs(px)) or close(py, cv - abs(px))) and close(abs(av - cv) / math.sqrt(2), math.sqrt(r2)))
for kv, cv in [(1.0, 0.5), (0.7, 2.0), (2.0, -0.4)]:
    a1, a2 = np.roots([1, -(2 * cv + 4 * kv), cv**2 + 2 * kv**2]).real
    d, p2 = cv + 2 * kv, 2 * kv * cv + 3 * kv**2
    ok = close(a1 + a2, 2 * cv + 4 * kv) and close(a1**2 + a2**2, 2 * cv**2 + 16 * kv * cv + 12 * kv**2)
    ok &= all(close(((ai - cv) / 2) ** 2 + ((ai + cv) / 2 - d) ** 2, p2) for ai in (a1, a2))
    ok &= close(p2, kv * (2 * d - kv)) and d > kv and cv > -kv / 2
    check(f"Q6(iii) k={kv} c={cv}", ok)

# ---------------- Q7
t, av, p, q = sp.symbols("t a p q", positive=True)
E = sp.exp(2 * q * t)
for name, X, v0 in [("i", av / (1 - av * t), av**2),
                    ("ii", p * sp.tan(p * t + sp.atan(av / p)), av**2 + p**2),
                    ("iii", q * ((av + q) + (av - q) * E) / ((av + q) - (av - q) * E), av**2 - q**2)]:
    vals = {av: sp.Rational(13, 10), p: sp.Rational(7, 10), q: sp.Rational(4, 5), t: sp.Rational(1, 10)}
    ode = (sp.diff(X, t, 2) - 2 * X * sp.diff(X, t)).subs(vals).evalf(30)
    check(f"Q7({name}) ODE and initial data", abs(ode) < 1e-20 and sp.simplify(X.subs(t, 0) - av) == 0 and
          sp.simplify(sp.diff(X, t).subs(t, 0) - v0) == 0)


def x3(a_, q_, t_):
    e = math.exp(2 * q_ * t_)
    return q_ * ((a_ + q_) + (a_ - q_) * e) / ((a_ + q_) - (a_ - q_) * e)


check("Q7(iii) directions", x3(2, 1, 0.1) > 2 and x3(1, 2, 0.1) < 1 and close(x3(1.5, 1.5, 3), 1.5)
      and close(x3(1, 2, 40), -2))

# ---------------- Q8
S = set(range(1, 9))
halves = [set(A) for A in itertools.combinations(S, 4)
          if sum(A) == sum(S - set(A)) and sum(i * i for i in A) == sum(i * i for i in S - set(A))]
check("Q8(i) unique 4+4 split", sorted(map(sorted, halves)) == [[1, 4, 6, 7], [2, 3, 5, 8]])
A, B, cc = [1, 4, 6, 7], [2, 3, 5, 8], sp.Symbol("c")
check("Q8(ii) identity", sp.expand(sum(i**3 for i in A) + sum((cc + i) ** 3 for i in B)
                                   - sum(i**3 for i in B) - sum((cc + i) ** 3 for i in A)) == 0)
A, B = [1, 4, 6, 7, 10, 11, 13, 16], [2, 3, 5, 8, 9, 12, 14, 15]
check("Q8(iii)", sorted(A + B) == list(range(1, 17)) and all(sum(i**e for i in A) == sum(i**e for i in B) for e in (1, 2, 3)))
n = sp.Symbol("n")
C, D = [1, 3, 4, 5, 9, 11], [0, 2, 6, 7, 8, 10]
check("Q8(iv)", sorted(C + D) == list(range(12)) and sp.expand(sum((n + i) ** 2 for i in C) - sum((n + i) ** 2 for i in D)) == 0)

# ---------------- Q9
r, v, g_, e, T = sp.symbols("r v g e t")
X = r / sp.sqrt(2) - e * v * T / sp.sqrt(2)
Y = -r / sp.sqrt(2) + v * T / sp.sqrt(2) - g_ * T**2 / 2
check("Q9(ii) taut equation", sp.expand(2 * (X**2 + Y**2) - ((r - e * v * T) ** 2 + (-r + v * T - sp.sqrt(2) * g_ * T**2 / 2) ** 2)) == 0)
z, c = sp.symbols("z c")
lhs = sp.expand((1 - e * z) ** 2 + (-1 + z - z**2 / c) ** 2 - 2)
W = sp.Symbol("W")
cubic = W**3 - 2 * W**2 + (2 / c + 1 + e**2) * W - 2 * (1 + e) / c
check("Q9(iii) cubic", sp.simplify(lhs.subs(z, c * W) - c**2 * W * cubic) == 0)
check("Q9(iv) triple root", sp.expand(cubic.subs({e: sp.Rational(1, 3), c: 9}) - (W - sp.Rational(2, 3)) ** 3) == 0)
ev = sp.Symbol("e")
check("Q9(iv) e cubic", sp.expand((3 * ev - 1) * (9 * ev**2 + 12 * ev + 1)) == 27 * ev**3 + 27 * ev**2 - 9 * ev - 1
      and all(root < 0 for root in sp.Poly(9 * ev**2 + 12 * ev + 1).nroots()))
vv = math.sqrt(4.5 * math.sqrt(2))  # r = g = 1
inside = all((1 - vv * tt / 3) ** 2 + (-1 + vv * tt - math.sqrt(2) / 2 * tt**2) ** 2 < 2
             for tt in np.linspace(1e-4, 6 / vv - 1e-3, 2000))
tt = 6 / vv
xx, yy = (1 - vv * tt / 3) / math.sqrt(2), (-1 + vv * tt - math.sqrt(2) / 2 * tt**2) / math.sqrt(2)
vx, vy = -vv / (3 * math.sqrt(2)), vv / math.sqrt(2) - tt
check("Q9(iv) slack until t=6r/v, then tangential", inside and close(xx**2 + yy**2, 1) and abs(xx * vx + yy * vy) < 1e-9)
U2 = vx**2 + vy**2 + 2 * (yy + 1)
check("Q9(v)", close(U2, 2 + 3 * math.sqrt(2) / 2))

# ---------------- Q10
for _ in range(20):
    th, L, lam, aa = rnd.uniform(0.3, 0.75), 0.3, rnd.uniform(1, 5), 1.0
    P = np.array([aa * math.cos(2 * th), aa * math.sin(2 * th)])
    PA, PB = np.array([-aa, 0]) - P, np.array([aa, 0]) - P
    F = sum(lam * (np.linalg.norm(d) - L) / L * d / np.linalg.norm(d) for d in (PA, PB))
    F2 = -2 * lam / L * P - lam * (PA / np.linalg.norm(PA) + PB / np.linalg.norm(PB))
    ok = np.allclose(F, F2) and abs(PA @ PB) < 1e-9
    mg = 2 * lam / (math.cos(th) + math.sin(th))
    W_ = np.array([0, -mg])
    cross = lambda u_, w_: u_[0] * w_[1] - u_[1] * w_[0]
    ok &= abs(cross(P, F) + cross(P / 2, W_)) < 1e-9
    R = -(F + W_)  # ground reaction (friction, normal)
    ok &= close(R[1] - abs(R[0]) * math.tan(2 * th), mg / 2) and mg / 2 < lam < mg * math.sqrt(2) / 2
    check("Q10 random case", ok)

# ---------------- Q11
X, N = sp.symbols("x n")
check("Q11(i)", sp.series(1 / (1 - X) ** 2, X, 0, 8).removeO() == sum(i * X ** (i - 1) for i in range(1, 9)))
check("Q11(iii)", all(sp.expand(sum((i + 1) * sp.binomial(m, i) * X**i for i in range(m + 1))
                                - (1 + (m + 1) * X) * (1 + X) ** (m - 1)) == 0 for m in range(1, 9)))
for kk in (2, 3, 4):
    pa = sum(Fraction(kk - 1, 2 * kk) ** i * Fraction(1, 2 * kk) for i in range(200))
    ea = sum(i * Fraction(kk - 1, 2 * kk) ** (i - 1) * Fraction(1, 2 * kk) for i in range(1, 200))
    ez = Fraction(0)
    for m in range(2 * kk):
        ez += (m + 1) * Fraction(sum(1 for _ in itertools.combinations(range(1, 2 * kk), m)), (2 * kk) ** (m + 1))
    check(f"Q11 k={kk}", close(float(pa), 1 / (kk + 1)) and close(float(ea), 2 * kk / (kk + 1) ** 2) and
          ez == Fraction(1, kk) * (1 + Fraction(1, 2 * kk)) ** (2 * kk - 2))
sim, trials = 0, 200000
for _ in range(trials):
    seq = []
    while not seq or seq[-1] != 6:
        seq.append(rnd.randint(1, 6))
    if all(i < j for i, j in zip(seq, seq[1:])):
        sim += len(seq)
check("Q11(iv) simulation k=3", abs(sim / trials - (1 / 3) * (7 / 6) ** 4) < 0.01)
kk = 10**6
ratio = (1 / kk) * (1 + 1 / (2 * kk)) ** (2 * kk - 2) / (2 * kk / (kk + 1) ** 2)
check("Q11(v)", abs(ratio - math.e / 2) < 1e-4 and 0.35 < math.e / 2 - 1 < 0.37)


# ---------------- Q12
def pois(lam, rr):
    return math.exp(-lam + rr * math.log(lam) - math.lgamma(rr + 1))


ok_m = ok_k = ok_max = True
for _ in range(400):
    lam = rnd.uniform(0.05, 12)
    ps = [pois(lam, i) for i in range(80)]
    d = [None] + [ps[i] - ps[i - 1] for i in range(1, 80)]
    ok_m &= max(range(80), key=ps.__getitem__) == math.floor(lam)
    ok_k &= min(range(1, 80), key=d.__getitem__) == math.floor(lam + 0.5 + math.sqrt(lam + 0.25))
    at1 = d[1] >= 0 and max(range(1, 80), key=d.__getitem__) == 1
    ok_max &= at1 == (1 < lam < 2 + math.sqrt(2))
check("Q12(i)", ok_m)
check("Q12(ii)", ok_k)
check("Q12(iii)", ok_max)
table = [0.0347, 0.1167, 0.1961, 0.2196, 0.1845, 0.1240, 0.0694, 0.0333]
check("Q12(iv) values", all(abs(pois(3.36, i) - v_) < 6e-5 for i, v_ in enumerate(table)) and
      close(3.36 + 0.5 + math.sqrt(3.61), 5.76))

print(f"\n{sum(results)}/{len(results)} checks passed")
raise SystemExit(0 if all(results) else 1)
