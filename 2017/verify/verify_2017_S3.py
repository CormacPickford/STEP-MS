"""Independent checks of every answer in 2017-S3-MS.tex.  Exits non-zero on any failure."""
import cmath
import math
import random
import sys
from fractions import Fraction
from math import comb

import numpy as np
import sympy as sp
from mpmath import mp, mpf, quad, zeta, inf, sqrt as msqrt, log as mlog, exp as mexp
from scipy.integrate import solve_ivp

mp.dps = 30
RESULTS = []
random.seed(2017)
rng = np.random.default_rng(2017)


def check(name, ok):
    RESULTS.append(bool(ok))
    print(("PASS " if ok else "FAIL ") + name)


def close(a, b, tol=1e-9):
    return abs(complex(a) - complex(b)) <= tol * max(1.0, abs(complex(b)))


rand = lambda lo, hi: random.uniform(lo, hi)

# ---------------- Q1
C = lambda m, r: Fraction(1, comb(m, r))
check("Q1 (i) identity", all(C(n + r, r + 1) == Fraction(r + 1, r) * (C(n + r - 1, r) - C(n + r, r))
                             for n in range(1, 20) for r in range(1, 10)))
check("Q1 (i) sums (finite form)", all(sum(C(n + r, r + 1) for n in range(1, 61)) == Fraction(r + 1, r) * (1 - C(60 + r, r))
                                       for r in range(1, 8)))
check("Q1 (i) sum from n=2 with r=2", Fraction(3, 2) - C(3, 3) == Fraction(1, 2))
check("Q1 (ii) inequalities", all(Fraction(6, n**3) < C(n + 1, 3) and 20 * C(n + 1, 3) - C(n + 2, 5) < Fraction(120, n**3)
                                  for n in range(3, 500)))
check("Q1 (ii) bounds", mpf(115) / 96 < zeta(3) < mpf(116) / 96)
check("Q1 (ii) constants", Fraction(6, 1) + Fraction(6, 8) + Fraction(1, 2) == Fraction(29, 4)
      and Fraction(35, 480) + 1 + Fraction(1, 8) == Fraction(115, 96))

# ---------------- Q2
ok1 = ok2 = ok3 = True
rotn = lambda z, th, c: cmath.exp(1j * th) * (z - c) + c
for _ in range(100):
    a, b, z = (complex(rand(-3, 3), rand(-3, 3)) for _i in range(3))
    th, ph = rand(-6, 6), rand(-6, 6)
    if abs(math.sin((th + ph) / 2)) > 0.05:
        c = (a * cmath.exp(1j * ph / 2) * math.sin(th / 2) + b * cmath.exp(-1j * th / 2) * math.sin(ph / 2)) / math.sin((th + ph) / 2)
        ok1 &= close(rotn(rotn(z, th, a), ph, b), rotn(z, th + ph, c), 1e-8)
    ph2 = 2 * math.pi - th
    ok2 &= close(rotn(rotn(z, th, a), ph2, b), z + (b - a) * (1 - cmath.exp(1j * ph2)), 1e-8)
    comm = lambda t_, p_, a_, b_: abs(rotn(rotn(z, t_, a_), p_, b_) - rotn(rotn(z, p_, b_), t_, a_)) < 1e-9
    ok3 &= comm(th, ph, a, a) and comm(2 * math.pi, ph, a, b) and comm(th, 0, a, b)
    if abs(math.sin(th / 2) * math.sin(ph / 2)) > 0.05:
        ok3 &= not comm(th, ph, a, b) and not comm(th, ph2, a, b)
check("Q2 SR centre", ok1)
check("Q2 translation when theta+phi = 2 pi", ok2)
check("Q2 (iii) commuting conditions", ok3)

# ---------------- Q3
r1, r2, r3, r4, y = sp.symbols('r1 r2 r3 r4 y')
pp = -(r1 + r2 + r3 + r4)
qq = r1*r2 + r1*r3 + r1*r4 + r2*r3 + r2*r4 + r3*r4
rr = -(r1*r2*r3 + r1*r2*r4 + r1*r3*r4 + r2*r3*r4)
ss = r1*r2*r3*r4
res = (y - (r1*r2 + r3*r4)) * (y - (r1*r3 + r2*r4)) * (y - (r1*r4 + r2*r3))
check("Q3 resolvent cubic with A = -q",
      sp.expand(res - (y**3 - qq * y**2 + (pp * rr - 4 * ss) * y + (4 * qq * ss - pp**2 * ss - rr**2))) == 0)
check("Q3 (i) factorisation", sp.expand((y - 2) * (y - 7) * (y + 6) - (y**3 - 3 * y**2 - 40 * y + 84)) == 0)
al, be, ga, de = -1 + 2j, -1 - 2j, 1 + 1j, 1 - 1j
check("Q3 roots", all(abs(z**4 + 3 * z**2 - 6 * z + 10) < 1e-9 for z in (al, be, ga, de)))
check("Q3 pairing", close(al * be + ga * de, 7) and close((al + be) * (ga + de), -4) and close(al * be, 5))

# ---------------- Q4
fs = [lambda x: 1 + x * x, lambda x: mexp(mp.sin(x)) + mpf(1) / 2]
GM = lambda f, Y: mexp(quad(lambda x: mlog(f(x)), [0, Y]) / Y)
check("Q4 (i) base", all(close(GM(f, 2), mpf(a)**(quad(lambda x: mlog(f(x)) / mlog(a), [0, 2]) / 2)) for f in fs for a in (2, 0.3, 10)))
check("Q4 (ii) product", close(GM(lambda x: fs[0](x) * fs[1](x), 3), GM(fs[0], 3) * GM(fs[1], 3)))
check("Q4 (iii), (iv) b^x has mean sqrt(b^y), b<1 included",
      all(close(GM(lambda x: mpf(b)**x, Y), msqrt(mpf(b)**Y)) for b in (0.2, 1, 3.5) for Y in (0.5, 2, 4)))

# ---------------- Q5
f = lambda t: 2 * (1 - math.sin(t))
fd = lambda t: -2 * math.cos(t)
ok = True
h = 1e-6
for t in [0.3, 1.1, 2.0, 4.0, 5.5]:
    X = lambda u: f(u) * math.cos(u)
    Y_ = lambda u: f(u) * math.sin(u)
    num = (Y_(t + h) - Y_(t - h)) / (X(t + h) - X(t - h))
    ok &= close(num, (f(t) + fd(t) * math.tan(t)) / (fd(t) - f(t) * math.tan(t)), 1e-5)
check("Q5 dy/dx", ok)
ok = close(f(-math.pi / 2), 4)
for a in (0.5, 1, 4, 9):
    s = (2 - a) / (2 + a)       # 2(1 - sin) = a(1 + sin)
    for t in (math.asin(s), math.pi - math.asin(s)):
        g, gd = a * (1 + math.sin(t)), a * math.cos(t)
        ok &= close(f(t), g) and abs(fd(t) * gd + f(t) * g) < 1e-9
        t1 = np.array([fd(t) * math.cos(t) - f(t) * math.sin(t), fd(t) * math.sin(t) + f(t) * math.cos(t)])
        t2 = np.array([gd * math.cos(t) - g * math.sin(t), gd * math.sin(t) + g * math.cos(t)])
        ok &= abs(t1 @ t2) < 1e-9
check("Q5 f = 2(1 - sin): meets each cardioid at right angles", ok)

# ---------------- Q6
T = lambda x: quad(lambda u: 1 / (1 + u * u), [0, x])
Ti = quad(lambda u: 1 / (1 + u * u), [0, 1, inf])
check("Q6 (i)", all(close(T(x), Ti - T(1 / mpf(x))) for x in (0.2, 1, 3, 17)))
ok1 = ok2 = ok3 = True
for _ in range(20):
    a = mpf(rand(0.1, 4))
    x = mpf(rand(0.05, float(0.95 / a)))
    ok1 &= close(T(x), T((x + a) / (1 - a * x)) - T(a))
    ok2 &= close(T(1 / x), 2 * Ti - T((x + a) / (1 - a * x)) - T(1 / a))
    b, yy = 1 / a, 1 / x
    ok3 &= close(T(yy), 2 * Ti - T((yy + b) / (b * yy - 1)) - T(b))
check("Q6 (ii) first formula", ok1)
check("Q6 (ii) T(1/x) formula", ok2)
check("Q6 (ii) T(y) formula", ok3)
check("Q6 (iii) T(sqrt3), T(sqrt2 - 1)", close(T(msqrt(3)), 2 * Ti / 3) and close(T(msqrt(2) - 1), Ti / 4))

# ---------------- Q7
a_, b_, X_, Y__, t = sp.symbols('a b X Y t')
Tx, Ty = a_ * (1 - t**2) / (1 + t**2), 2 * b_ * t / (1 + t**2)
tang = X_ * Tx / a_**2 + Y__ * Ty / b_**2 - 1
check("Q7 tangent condition",
      sp.simplify(tang * a_ * b_ * (1 + t**2) + ((a_ + X_) * b_ * t**2 - 2 * a_ * Y__ * t + b_ * (a_ - X_))) == 0)
ok = True
for _ in range(100):
    a, b, p = rand(1, 4), rand(1, 4), rand(0.3, 3) * random.choice([-1, 1])
    # second tangent parameter q with y1 + y2 = 2b
    y1 = b * (p * p + 1) / (2 * p)
    y2 = 2 * b - y1
    disc = 4 * y2**2 - 4 * b * b
    if disc < 1e-6:
        continue
    q = (2 * y2 + math.sqrt(disc)) / (2 * b)
    pq = p * q
    if abs(1 + pq) < 0.05:
        continue
    X = a * (1 - pq) / (1 + pq)
    Y = b * (a + X) * (p + q) / (2 * a)
    ok &= close(X * X / a**2 + Y / b, 1, 1e-7)
    for s in (p, q):
        ok &= abs((a + X) * b * s * s - 2 * a * Y * s + b * (a - X)) < 1e-6 * (1 + abs(X) + abs(Y))**2
check("Q7 (ii) pq, p+q and locus", ok)
check("Q7 (i) discriminant sign = outside ellipse",
      all((a * a * Y * Y > (a * a - X * X) * b * b) == (X * X / a**2 + Y * Y / b**2 > 1)
          for a, b, X, Y in [(rand(1, 3), rand(1, 3), rand(-4, 4), rand(-4, 4)) for _i in range(500)]))
check("Q7 sketch tangent (a=3, b=2, from (3,4), t=2)",
      all(abs(6 * 2 * s * s - 2 * 3 * 4 * s) < 1e-9 for s in (0, 2)) and close((4 - 1.6) / (3 + 1.8), 0.5))

# ---------------- Q8
ok = True
for n in range(1, 8):
    a = [rand(-2, 2) for _i in range(n + 1)]
    b = [rand(-2, 2) for _i in range(n + 1)]
    lhs = sum(a[m] * (b[m + 1] - b[m]) for m in range(n))
    rhs = a[n] * b[n] - a[0] * b[0] - sum(b[m + 1] * (a[m + 1] - a[m]) for m in range(n))
    ok &= close(lhs, rhs)
check("Q8 stem", ok)
ok1 = ok2 = True
for n in range(1, 15):
    for x in (0.3, 1.7, 2.9, -4.0):
        ok1 &= close(sum(math.cos((m + .5) * x) for m in range(1, n + 1)),
                     0.5 * (math.sin((n + 1) * x) - math.sin(x)) / math.sin(x / 2), 1e-8)
        ok2 &= close(sum(m * math.sin(m * x) for m in range(1, n + 1)),
                     (-n / 4 * math.sin((n + 1) * x) + (n + 1) / 4 * math.sin(n * x)) / math.sin(x / 2)**2, 1e-8)
check("Q8 (i)", ok1)
check("Q8 (ii) p = -n/4, q = (n+1)/4", ok2)

# ---------------- Q9  (m = a = g = 1)
lam = 4 * math.pi**2 / 9
rhs = lambda t_, s: [s[1], lam * (s[2] - s[0]) / 2, s[3], 1 - lam * (s[2] - s[0])]
T9 = math.sqrt(6)
sol = solve_ivp(rhs, [0, T9], [0, 0, 0, 0], rtol=1e-11, atol=1e-12, dense_output=True)
x_, vx, y_, vy = sol.y[:, -1]
check("Q9 x = y = a at T, speed sqrt(2/3)", close(x_, 1, 1e-7) and close(y_, 1, 1e-7) and close(vx, math.sqrt(2 / 3), 1e-7))
ts = np.linspace(0, T9, 50)
S = sol.sol(ts)
check("Q9 y + 2x = gt^2/2 and x < a before T", np.allclose(S[2] + 2 * S[0], ts**2 / 2, atol=1e-8) and np.all(S[0][:-1] < 1))

# ---------------- Q10
th, a, l, mu, g, m = sp.symbols('theta a l mu g m', positive=True)
w2 = g * (3 * a + 2 * l) * sp.sin(th) / (3 * a**2 + l**2)
al_ = g * (3 * a + 2 * l) * sp.cos(th) / (2 * (3 * a**2 + l**2))
check("Q10 angular acceleration", sp.simplify(sp.diff(w2, th) / 2 - al_) == 0)
R = m * g * sp.cos(th) - m * l * al_
F = m * g * sp.sin(th) + m * l * w2
check("Q10 reaction", sp.simplify(R - m * g * sp.cos(th) * 3 * a * (2 * a - l) / (2 * (3 * a**2 + l**2))) == 0)
tanv = mu * a * (2 * a - l) / (2 * (l**2 + a * l + a**2))
check("Q10 slipping angle", sp.simplify((F - mu * R).subs(th, sp.atan(tanv))) == 0)
check("Q10 l > 2a: rod falls faster than g", all(u * 0.5 > 1 and 3 * (2 - u) < 0 for u in (2.1, 2.5, 3)))

# ---------------- Q11
ok = True
for _ in range(100):
    M, mm, v, n = rand(1, 20), rand(0.1, 3), rand(1, 10), random.randint(2, 12)
    u = n * mm * v / M
    K = 0.5 * M * u * u + n * 0.5 * mm * v * v
    V, shots, Ktot = 0.0, [], []
    for r in range(1, n + 1):
        mass_before = M + (n - r + 1) * mm
        proj = V - v                      # forward-positive: truck moves forward at V, shell has ground velocity -(v - V)
        newV = (mass_before * V - mm * proj) / (M + (n - r) * mm)
        ok &= close(newV - V, mm * v / (M + (n - r) * mm))
        shots.append(proj)
        V = newV
        KE = 0.5 * (M + (n - r) * mm) * V * V + sum(0.5 * mm * s * s for s in shots)
        ok &= close(KE, r * 0.5 * mm * v * v + 0.5 * mm * v * V)
    ok &= V < u and KE < K and close(K, 0.5 * n * mm * v * v * (1 + n * mm / M))
check("Q11 recursion, energies and inequalities", ok)

# ---------------- Q12
ok = True
indep = False
for n in range(2, 13):
    k = Fraction(1, n * n * (n + 1))
    P = {(x, yv): k * (x + yv) for x in range(1, n + 1) for yv in range(1, n + 1)}
    mx = {x: sum(P[x, yv] for yv in range(1, n + 1)) for x in range(1, n + 1)}
    ok &= sum(P.values()) == 1 and all(mx[x] == Fraction(n + 1 + 2 * x, 2 * n * (n + 1)) for x in mx)
    exy = sum(x * yv * P[x, yv] for x, yv in P)
    ex = sum(x * mx[x] for x in mx)
    ok &= exy == Fraction((n + 1) * (2 * n + 1), 6) and ex == Fraction(7 * n + 5, 12)
    ok &= exy - ex * ex == -Fraction((n - 1)**2, 144)
    indep |= P[n, 1] == mx[n] * mx[1]
check("Q12 k, marginals, moments, covariance", ok)
check("Q12 not independent", not indep)

# ---------------- Q13
xs = sp.symbols('x')
V = sp.integrate((sp.Symbol('u') - xs)**2, (sp.Symbol('u'), 0, 1))
check("Q13 V(x) uniform", sp.expand(V - (xs**2 - xs + sp.Rational(1, 3))) == 0)
check("Q13 E(Y) uniform = 1/6", sp.integrate(V, (xs, 0, 1)) == sp.Rational(1, 6))
dens = lambda yv: (yv - mpf(1) / 12)**(-0.5)
check("Q13 density integrates to 1 with mean 1/6",
      close(quad(dens, [mpf(1) / 12, mpf(1) / 3]), 1, 1e-8) and close(quad(lambda v: v * dens(v), [mpf(1) / 12, mpf(1) / 3]), mpf(1) / 6, 1e-8))
U = rng.random(10**6)
check("Q13 distribution function by simulation",
      all(abs(np.mean(U * U - U + 1 / 3 < v) - 2 * math.sqrt(v - 1 / 12)) < 0.003 for v in (0.1, 0.15, 0.25, 0.32)))
E = rng.exponential(2.0, 10**6)
check("Q13 E(Y) = 2 sigma^2 for another distribution", abs(np.mean(4.0 + (E - 2.0)**2) - 8.0) < 0.1)

print(f"\n{sum(RESULTS)}/{len(RESULTS)} checks passed")
sys.exit(0 if all(RESULTS) else 1)
