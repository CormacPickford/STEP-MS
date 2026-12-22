#!/usr/bin/env python3
"""Independent checks of every answer and key intermediate result in 2023-S2-MS.tex."""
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


rnd = random.Random(2023)
x, t = sp.symbols("x t")

# ---------------- Q1
f32 = lambda u: (1 + u * u) ** -1.5
a0, b0 = 0.3, 2.7
check("Q1(i) substitution", close(quad(f32, a0, b0)[0], quad(lambda s: -s * (1 + s * s) ** -1.5, 1 / a0, 1 / b0)[0]))
check("Q1(ii)(a) 1/sqrt5", close(quad(f32, 0.5, 2)[0], 1 / math.sqrt(5)))
check("Q1(ii)(b) 4/sqrt5", close(quad(f32, -2, 2)[0], 4 / math.sqrt(5)))
i1 = quad(lambda u: (1 + u * u) ** -2, 0.5, 2)[0]
i2 = quad(lambda u: u * u * (1 + u * u) ** -2, 0.5, 2)[0]
i3 = 0.5 * quad(lambda u: 1 / (1 + u * u), 0.5, 2)[0]
check("Q1(iii)(a) chain of equalities", close(i1, i2) and close(i1, i3))
check("Q1(iii)(a) value arctan(3/4)/2", close(i1, math.atan(0.75) / 2))
check("Q1(iii)(b) zero", abs(quad(lambda u: (1 - u) / (u * math.sqrt(1 + u * u)), 0.5, 2)[0]) < 1e-12)

# ---------------- Q2
mp.mp.dps = 50


def cyc(f, x0):
    y = f(x0)
    z = f(y)
    return y, z, f(z)


d2 = lambda u: 2 * u / (1 - u * u)
d3 = lambda u: (3 * u - u**3) / (1 - 3 * u * u)
sols = []
for n in range(-3, 4):
    x0 = mp.tan(n * mp.pi / 7)
    y, z, back = cyc(d2, x0)
    sols.append((x0, y, z))
    check(f"Q2(i) alpha = {n}pi/7", abs(back - x0) < mp.mpf("1e-40"))
tr = lambda *k: tuple(mp.tan(j * mp.pi / 7) for j in k)
listed = [(0, 0, 0)]
for base in (tr(1, 2, -3), tr(-1, -2, 3)):
    listed += [base[i:] + base[:i] for i in range(3)]
check("Q2(i) listed triples are the seven solutions",
      len(listed) == 7 and all(any(max(abs(p - q) for p, q in zip(s, l)) < 1e-30 for l in listed) for s in sols))
# (i) has degree count: x = tan(alpha) with tan 8alpha = tan alpha gives exactly 7 values
vals = []
for n in range(-12, 13):
    x0 = mp.tan(n * mp.pi / 26)
    y, z, back = cyc(d3, x0)
    vals.append(x0)
    assert abs(back - x0) < mp.mpf("1e-30")
check("Q2(ii) 25 distinct solutions", len(set(mp.nstr(v, 25) for v in vals)) == 25)
# independent count: compose the maps symbolically
num = lambda p, q: (sp.expand(3 * p * q**2 - p**3), sp.expand(q**3 - 3 * p**2 * q))
p, q = x, sp.Integer(1)
for _ in range(3):
    p, q = num(p, q)
eq = sp.Poly(sp.expand(p - x * q), x)
check("Q2(ii) composed equation has exactly 25 real roots", eq.count_roots() == 25 and sp.gcd(p, q) == 1)
P = sp.Poly(2 * (2 * (2 * x**2 - 1) ** 2 - 1) ** 2 - 1 - x, x)
cs = {mp.nstr(mp.cos(2 * mp.pi * m / 7), 30) for m in range(4)} | {mp.nstr(mp.cos(2 * mp.pi * m / 9), 30) for m in range(5)}
check("Q2(iii) 8 values from the cosine families", len(cs) == 8)
check("Q2(iii) degree 8 with 8 real roots in [-1,1]",
      P.degree() == 8 and P.count_roots(-1, 1) == 8 and all(abs(P.as_expr().subs(x, sp.Float(v, 30))) < 1e-20 for v in cs))

# ---------------- Q3
for trial in range(12):
    deg = 2 * rnd.randint(1, 4)
    half = sum(rnd.randint(-4, 4) * x**i for i in range(deg // 2)) + rnd.randint(1, 3) * x ** (deg // 2)
    other = sum(rnd.randint(-4, 4) * x**i for i in range(deg // 2))
    pp = sp.expand(half**2 + other**2 + sp.Rational(1, 100))
    qq, d = 0, pp
    while d != 0:
        qq += d
        d = sp.diff(d, x)
    ok = sp.expand(sp.diff(qq, x) - qq + pp) == 0 and sp.Poly(qq, x).count_roots() == 0 and qq.subs(x, 0) > 0
    x0 = rnd.uniform(-2, 2)
    fp = sp.lambdify(x, pp, "math")
    ok = ok and close(quad(lambda s: fp(x0 + s) * math.exp(-s), 0, np.inf)[0], float(qq.subs(x, x0)), 1e-7)
    check(f"Q3 random positive p, degree {deg}, trial {trial}", ok)

# ---------------- Q4
r2, r3, r5 = sp.sqrt(2), sp.sqrt(3), sp.sqrt(5)
g = x**8 - 40 * x**6 + 352 * x**4 - 960 * x**2 + 576
h = x**6 - 12 * x**4 + 2 * x**3 + 21 * x**2 + 6 * x - 1
k = x**9 - 15 * x**6 - 87 * x**3 - 125
check("Q4(i)", sp.expand((x**2 - 2 * r2 * x - 1) * (x**2 + 2 * r2 * x - 1) - (x**4 - 10 * x**2 + 1)) == 0
      and sp.minimal_polynomial(r2 + r3, x) == x**4 - 10 * x**2 + 1)
check("Q4(ii) minimal polynomial", sp.expand(sp.minimal_polynomial(r2 + r3 + r5, x) - g) == 0)
roots = mp.polyroots([1, 0, -3, 1], extraprec=80)
check("Q4(iii) vanishes at a+sqrt2", all(abs(mp.polyval([1, 0, -12, 2, 21, 6, -1], r + mp.sqrt(2))) < 1e-35 for r in roots))
check("Q4(iv) vanishes", abs(mp.polyval([1, 0, 0, -15, 0, 0, -87, 0, 0, -125], mp.cbrt(2) + mp.cbrt(3))) < 1e-40)
check("Q4(iv) minimal polynomial", sp.expand(sp.minimal_polynomial(sp.cbrt(2) + sp.cbrt(3), x) - k) == 0)
y4 = [(r2 + s * r3 + u * r5) ** 2 for s, u in ((1, 1), (-1, -1))] + [(-r2 + s * r3 + u * r5) ** 2 for s, u in ((1, -1), (-1, 1))]
esym = [sp.expand(sum(sp.prod(c) for c in itertools.combinations(y4, j))) for j in (1, 2, 3, 4)]
check("Q4 alternative: symmetric functions 40, 352, 960, 576", esym == [40, 352, 960, 576])

# ---------------- Q5
xn, yn = Fraction(1), Fraction(1)
ys = [yn]
for i in range(10):
    xn2 = (xn + 2) / (xn + 1)
    assert (xn2**2 - 2) * (xn**2 - 2) < 0 and abs(xn2**2 - 2) <= abs(xn**2 - 2) / 4
    xn = xn2
    yn = (yn * yn + 2) / (2 * yn)
    ys.append(yn)
check("Q5(i)(c) x10", 2 - Fraction(1, 10**6) <= xn**2 <= 2)
mp.mp.dps = 1200
s2 = mp.sqrt(2)
rr = (s2 - 1) / 2
check("Q5(ii)(b) bound n=1..9",
      all(0 <= mp.mpf(ys[n].numerator) / ys[n].denominator - s2 <= 2 * rr ** (2**n) * (1 + mp.mpf("1e-100"))
          for n in range(1, 10)))
e10 = mp.mpf(ys[10].numerator) / ys[10].denominator - s2
check("Q5(ii)(c) y10", 0 <= e10 <= mp.mpf(10) ** -600)
check("Q5(ii)(c) intermediate r^5 < 1e-3 and 2r^1024 < 2e-612", rr**5 < mp.mpf("1e-3") and 2 * rr**1024 < 2 * mp.mpf(10) ** -612)
mp.mp.dps = 50

# ---------------- Q6
F = [0, 1]
while len(F) < 130:
    F.append(F[-1] + F[-2])
C = math.comb
N = range(1, 31)
check("Q6 Cassini", all(F[n + 1] * F[n - 1] - F[n] ** 2 == (-1) ** n for n in N))
check("Q6(ii)", all(F[m + n] == F[m + 1] * F[n] + F[m] * F[n - 1] for m in N for n in N))
check("Q6(iii)(a)", all(F[2 * n] == sum(C(n, j) * F[j] for j in range(n + 1)) for n in N))
check("Q6(iii)(b)", all(F[3 * n] == sum(C(n, j) * 2**j * F[j] for j in range(n + 1))
                       == sum(C(n, j) * F[n + j] for j in range(n + 1)) for n in N))
check("Q6(iii)(c)", all(sum((-1) ** (n + j) * C(n, j) * F[n + j] for j in range(n + 1)) == 0 for n in N))


# ---------------- Q7
def reps(N):
    out = []
    for a in range(1, math.isqrt(N // 2) + 1):
        b2 = N - a * a
        b = math.isqrt(b2)
        if b * b == b2:
            out.append((a, b))
    return out


check("Q7(ii)", 9**2 + 32**2 == 5 * 221 and 12**2 + 31**2 == 5 * 221)
check("Q7(iii)", 77**2 + 46**2 == 8045 and 34**2 + 83**2 == 8045)
check("Q7(iv)", 102**2 + 201**2 == 50805 and 612**2 + 1206**2 == 36 * 50805)
R = reps(25 * 1002082)
check("Q7(v) three listed pairs", all(p in R for p in [(45, 5005), (2967, 4031), (3039, 3977)]))
check("Q7(vi)", 109 * 9193 == 1002037 == 1001**2 + 6**2 and reps(9193) == [(27, 92), (48, 83)])
check("Q7(vi) official extra pair is wrong", 38**2 + 211**2 == 5 * 9193 != 9193)

# ---------------- Q8
rng = np.random.default_rng(2023)
ok = True
made = 0
while made < 500:
    X, Y, Z = rng.uniform(0.2, 2, 3)  # isosceles tetrahedron = alternate corners of a box
    V = [np.zeros(3), np.array([X, Y, 0]), np.array([X, 0, Z]), np.array([0, Y, Z])]
    Qm, _ = np.linalg.qr(rng.normal(size=(3, 3)))
    O, a, b, c = [Qm @ v for v in V]
    made += 1
    ok &= close(a @ a, (b - c) @ (b - c)) and close(a @ (b + c), a @ a)
    G = (a + b + c) / 4
    ds = [np.linalg.norm(G - v) for v in (O, a, b, c)]
    ok &= max(ds) - min(ds) < 1e-9
    ok &= close((a - b - c) @ (a - b - c), 2 * (b @ b + c @ c - a @ a)) and b @ c > 0 and a @ b > 0 and a @ c > 0
check("Q8 identities, centroid and acute angles on 500 tetrahedra", ok)

# ---------------- Q9
T1, T2, T3, a1, a2, a3, D, M, K, mu, gg, al = sp.symbols("T1 T2 T3 a1 a2 a3 D M k mu g alpha")
S, Cc = sp.sin(al), sp.cos(al)
eqs = [D - T1 - M * gg * S - M * a1, T1 - mu * K * M * gg * Cc - K * M * gg * S - K * M * a1,
       D - T3 + M * gg * S - M * a3, T3 - mu * K * M * gg * Cc + K * M * gg * S - K * M * a3,
       D - T2 - M * a2, T2 - mu * K * M * gg - K * M * a2]
sol = sp.solve(eqs, [T1, T2, T3, a1, a2, a3], dict=True)[0]
check("Q9(i) T1 = T3", sp.simplify(sol[T1] - sol[T3]) == 0)
check("Q9(i) identity", sp.simplify(M * (sol[a1] + sol[a3] - 2 * sol[a2]) - 2 * (sol[T2] - sol[T1])) == 0)
fn = sp.lambdify((D, M, K, mu, gg, al), [sol[a1], sol[a2], sol[a3]], "math")
ok = True
for _ in range(2000):
    v1, v2, v3 = fn(rnd.uniform(0, 100), rnd.uniform(0.1, 10), rnd.uniform(0.01, 20), rnd.uniform(0.01, 0.999), 9.8,
                    rnd.uniform(0.01, 1.56))
    ok &= v1 < v2 < (v1 + v3) / 2 < v3
check("Q9(ii) ordering on 2000 random cases", ok)

# ---------------- Q10
u, G_, al_, A, B, tt = sp.symbols("u g alpha A B t", positive=True)
disc = sp.discriminant((B * u**2 * sp.cos(al_) ** 2 - G_ / 2) * tt**2 + u * sp.sin(al_) * tt - A, tt)
check("Q10(i) discriminant identity",
      sp.simplify(disc - (u**2 - 2 * G_ * A - u**2 * (1 - 4 * A * B) * sp.cos(al_) ** 2)) == 0)
check("Q10(i) A, B give tangency for every alpha", sp.simplify(disc.subs({A: u**2 / (2 * G_), B: G_ / (2 * u**2)})) == 0)
U, gr = 7.0, 9.8
ok = True
for _ in range(3000):
    r, z = rnd.uniform(0.01, 8), rnd.uniform(-10, 4)
    bound = U**2 / (2 * gr) - gr * r**2 / (2 * U**2)
    rts = np.roots([gr * r**2 / (2 * U**2), -r, z + gr * r**2 / (2 * U**2)])
    real = all(abs(v.imag) < 1e-9 for v in rts)
    ok &= real == (z <= bound)
    if real:
        m = rts[0].real
        th = math.atan(m)
        s = r / (U * math.cos(th))
        ok &= close(U * s * math.sin(th) - gr * s * s / 2, z, 1e-7)
check("Q10(ii) reachable iff on or below the paraboloid", ok)
ok = True
for _ in range(200):
    th, s = rnd.uniform(-math.pi / 2, math.pi / 2), rnd.uniform(0, 5)
    px, pz = U * s * math.cos(th), U * s * math.sin(th) - gr * s * s / 2
    ok &= close(px**2 + (pz + gr * s * s / 2) ** 2, (U * s) ** 2)
    al0 = rnd.uniform(0.05, 1.5)
    tm = U / (gr * math.sin(al0))
    T = U * (1 - math.cos(al0)) / (gr * math.sin(al0))
    P_ = (U * tm * math.cos(al0), U * tm * math.sin(al0) - gr * tm**2 / 2)
    Q_ = (U * (tm - T), U**2 / (2 * gr) - gr * (tm - T) ** 2 / 2)
    ok &= close(P_[0], Q_[0], 1e-7) and close(P_[1], Q_[1], 1e-7)
check("Q10(iii),(v) sphere and collision time", ok)

# ---------------- Q11
pr, m1, m2, v1, v2 = sp.symbols("p mu1 mu2 v1 v2")
var = pr * (v1 + m1**2) + (1 - pr) * (v2 + m2**2) - (pr * m1 + (1 - pr) * m2) ** 2
check("Q11(i) variance", sp.expand(var - (pr * v1 + (1 - pr) * v2 + pr * (1 - pr) * (m1 - m2) ** 2)) == 0)


def binom_pmf(n, p):
    return [math.exp(math.lgamma(n + 1) - math.lgamma(k + 1) - math.lgamma(n - k + 1)
                     + k * math.log(p) + (n - k) * math.log(1 - p)) for k in range(n + 1)]


def within(n, pm):
    return sum(w for j, w in enumerate(pm) if abs(j - n / 2) <= n / 20 + 1e-12)


n0 = 60
pm2 = [(a + b) / 2 for a, b in zip(binom_pmf(n0, 1 / 6), binom_pmf(n0, 5 / 6))]
mean = sum(j * w for j, w in enumerate(pm2))
vr = sum(j * j * w for j, w in enumerate(pm2)) - mean**2
check("Q11(iii) mean and variance of Z2", close(mean, n0 / 2) and close(vr, 5 * n0 / 36 + n0**2 / 9))
w1 = [within(n, binom_pmf(n, 0.5)) for n in (100, 1000, 4000)]
check("Q11(ii) probability tends to 1", w1[0] < w1[1] < w1[2] and w1[2] > 0.999999)
w2 = [within(n, [(a + b) / 2 for a, b in zip(binom_pmf(n, 1 / 6), binom_pmf(n, 5 / 6))]) for n in (20, 100, 400)]
check("Q11(iii) probability tends to 0", w2[0] > w2[1] > w2[2] and w2[2] < 1e-20)
check("Q11(iii) equals P(.45n <= B1 <= .55n)", close(w2[1], within(100, binom_pmf(100, 1 / 6))))
check("Q11(iii) z-value 17 sqrt(n)/(10 sqrt5)", close((100 / 2 - 100 / 20 - 100 / 6) / (math.sqrt(500) / 6), 17 * 10 / (10 * math.sqrt(5))))

# ---------------- Q12
mus = []
ok = True
for n in range(1, 13):
    pdf = lambda s: n * math.sin(s) / 2**n * (1 - math.cos(s)) ** (n - 1)
    med = math.acos(1 - 2 ** ((n - 1) / n))
    ok &= close(quad(pdf, 0, math.pi)[0], 1) and close(quad(pdf, 0, med)[0], 0.5)
    mu_n = quad(lambda s: s * pdf(s), 0, math.pi)[0]
    ok &= close(mu_n, math.pi - quad(lambda s: (1 - math.cos(s)) ** n, 0, math.pi)[0] / 2**n)
    mus.append(mu_n)
check("Q12 density, median and mean formula", ok)
check("Q12(iii)(a) mu increasing", all(p < q for p, q in zip(mus, mus[1:])))
check("Q12(iii)(b) mu(2) = 5pi/8 < m(2)", close(mus[1], 5 * math.pi / 8) and mus[1] < math.acos(1 - math.sqrt(2)))
s2 = sp.sqrt(2)
check("Q12(iii)(b) surd identity", sp.simplify(3 - 2 * s2 - (2 - s2) / 4 - 1 / (2 * (10 + 7 * s2))) == 0)

print(f"\n{sum(results)}/{len(results)} checks passed")
raise SystemExit(0 if all(results) else 1)
