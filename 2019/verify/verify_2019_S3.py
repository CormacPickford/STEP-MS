"""Independent checks of every answer in 2019-S3-MS.tex.  Exits non-zero on any failure."""
import itertools
import math
import random
import sys
from fractions import Fraction

import numpy as np
import sympy as sp
from mpmath import mp, mpf, quad, inf, sqrt as msqrt, pi as mpi, atan as matan
from scipy.integrate import solve_ivp

mp.dps = 30
RESULTS = []
random.seed(2019)


def check(name, ok):
    RESULTS.append(bool(ok))
    print(("PASS " if ok else "FAIL ") + name)


def close(a, b, tol=1e-9):
    return abs(complex(a) - complex(b)) <= tol * max(1.0, abs(complex(b)))


x, y, t, k, a, b, c, d, m, p, e = sp.symbols('x y t k a b c d m p e', real=True)

# ---------------- Q1
X, Y = sp.exp(-t) * sp.cos(t), sp.exp(-t) * sp.sin(t)
check("Q1(i) solution", sp.simplify(X.diff(t) + X + Y) == 0 and sp.simplify(Y.diff(t) - X + Y) == 0
      and X.subs(t, 0) == 1 and Y.subs(t, 0) == 0)
check("Q1(i) turning points", sp.simplify(Y.diff(t).subs(t, sp.pi / 4)) == 0 and sp.simplify(X.diff(t).subs(t, 3 * sp.pi / 4)) == 0
      and all(float(Y.subs(t, sp.pi / 4)) >= float(Y.subs(t, s / 50)) for s in range(400))
      and all(float(X.subs(t, 3 * sp.pi / 4)) <= float(X.subs(t, s / 50)) for s in range(400)))
X0, Y0 = sp.exp(-t), t * sp.exp(-t)
check("Q1(ii) solution and gradient", sp.simplify(X0.diff(t) + X0) == 0 and sp.simplify(Y0.diff(t) - X0 + Y0) == 0
      and sp.simplify(Y0.diff(t) / X0.diff(t) - (t - 1)) == 0)

# ---------------- Q2
f = sp.exp(k * x)
check("Q2(i) f=e^{kx}", sp.simplify(f.subs(x, x + y) - f * f.subs(x, y)) == 0 and f.diff(x).subs(x, 0) == k)
g = sp.tanh(k * x)
check("Q2(ii) g=tanh kx satisfies the equation and g'=k(1-g^2)",
      all(close(math.tanh(u + v), (math.tanh(u) + math.tanh(v)) / (1 + math.tanh(u) * math.tanh(v)))
          for u, v in ((random.uniform(-3, 3), random.uniform(-3, 3)) for _ in range(200)))
      and sp.simplify(g.diff(x) - k * (1 - g**2)) == 0 and g.diff(x).subs(x, 0) == k)

# ---------------- Q3
check("Q3(i) identity", sp.expand((a - 1) * x * (d - 1) * y - (-b * y) * (-c * x) - ((a - 1) * (d - 1) - b * c) * x * y) == 0)
ok = True
for _ in range(500):
    A_, B_ = random.randint(-6, 6), random.choice([i for i in range(-6, 7) if i])
    D_ = random.randint(-6, 6)
    C_ = Fraction((A_ - 1) * (D_ - 1), B_)
    xx = Fraction(random.randint(1, 9))
    yy = -(A_ - 1) * xx / B_
    ok = ok and A_ * xx + B_ * yy == xx and C_ * xx + D_ * yy == yy
check("Q3(ii) b != 0: line (a-1)x+by=0 is invariant", ok)
ok = True
for cc, dd in itertools.product(range(-5, 6), repeat=2):
    if (cc, dd) != (0, 1):
        pt = (dd - 1, -cc)
        ok = ok and (1 * pt[0], cc * pt[0] + dd * pt[1]) == pt
    ok = ok and (cc != 5 or (dd * 0, cc * 0 + 1 * 7) == (0, 7))
check("Q3(ii) b = 0 cases", ok)
ok = True
for _ in range(2000):
    mm, bb, aa = Fraction(random.randint(-5, 5)), random.randint(-5, 5), random.randint(-5, 5)
    kk = random.choice([-3, -1, 2, 5])
    dd = mm * bb + 1
    cc = mm * (aa - 1)
    xx = Fraction(random.randint(-9, 9))
    xn = aa * xx + bb * (mm * xx + kk)
    ok = ok and cc * xx + dd * (mm * xx + kk) == mm * xn + kk and (aa - 1) * (dd - 1) == bb * cc
check("Q3(iii) invariant lines off the origin satisfy the condition", ok)


# ---------------- Q4
def elem(vals):
    poly = [1]
    for r in vals:
        poly = [u - r * v for u, v in zip(poly + [0], [0] + poly)]
    return poly   # monic coefficients, descending


def reflexive(vals):
    return elem(vals) == [1] + [(-1)**(i + 1) * vals[i] for i in range(len(vals))]


rng = range(-6, 7)
found3 = {v for v in itertools.product(rng, repeat=3) if reflexive(v)}
check("Q4(i) degree 2", {v for v in itertools.product(rng, repeat=2) if reflexive(v)} == {(s, 0) for s in rng})
check("Q4(i) degree 3", found3 == {(s, 0, 0) for s in rng} | {(-1, -1, 1)})
sy = sp.symbols('s2:7')
e2 = sum(u * v for u, v in itertools.combinations((a,) + sy[:4], 2))
S = sum(sy[:4])
check("Q4(ii) identity", sp.expand(2 * e2 - (2 * a * S + S**2 - sum(u**2 for u in sy[:4]))) == 0)
ok = True
for n in (4, 5):
    hits = {v for v in itertools.product(range(-3, 4), repeat=n) if reflexive(v)}
    expect = {(s,) + (0,) * (n - 1) for s in range(-3, 4)} | {(-1, -1, 1) + (0,) * (n - 3)}
    ok = ok and hits == expect
check("Q4(iii) degrees 4 and 5: only x^r(x-a) and x^r(x+1)^2(x-1)", ok)

# ---------------- Q5
bs, cs, X_ = sp.symbols('b c x', positive=True)


def transformed(lead, pval):
    yy = lead * X_ / sp.sqrt(X_**2 + pval)
    return sp.diff(yy, X_) / ((bs**2 - yy**2) * sp.sqrt(cs**2 - yy**2))


good = transformed(cs, 1) - 1 / (bs**2 + (bs**2 - cs**2) * X_**2)
vals = {bs: sp.Rational(3), cs: sp.Rational(2)}
check("Q5(ii) corrected substitution y=cx/sqrt(x^2+1) gives the stated integrand",
      all(abs(sp.N(good.subs(vals).subs(X_, s), 30)) < 1e-20 for s in (sp.Rational(1, 3), 1, sp.Rational(7, 2))))
bad = lambda s: max(abs(sp.N(transformed(bs, pv).subs(vals).subs(X_, s) - 1 / (vals[bs]**2 + 5 * s**2), 30))
                    for pv in (1,))
check("Q5(ii) the printed substitution y=bx/sqrt(x^2+p) does not", bad(sp.Rational(1, 3)) > 1e-3)
i1 = quad(lambda s: 1 / ((3 - s**2) * msqrt(2 - s**2)), [1, msqrt(2)])
check("Q5(ii) first integral = pi/(3 sqrt3)", close(i1, mpi / (3 * msqrt(3)), 1e-10))
i2 = quad(lambda s: s / ((3 * s**2 - 1) * msqrt(2 * s**2 - 1)), [1 / msqrt(2), 1])
check("Q5(ii) second integral = same", close(i2, mpi / (3 * msqrt(3)), 1e-10))
i3 = quad(lambda s: 1 / ((3 * s**2 - 1) * msqrt(2 * s**2 - 1)), [1 / msqrt(2), 1])
check("Q5(iii) = pi/4", close(i3, mpi / 4, 1e-10))

# ---------------- Q6
ok = okc = True
for _ in range(300):
    ac = complex(random.uniform(-3, 3), random.uniform(-3, 3))
    r = random.uniform(0.2, 3)
    D = abs(ac)**2 - r**2
    if abs(D) < 0.05:
        continue
    z = ac + r * complex(math.cos(th := random.uniform(0, 6.3)), math.sin(th))
    ok = ok and close(abs(1 / z - ac.conjugate() / D), r / abs(D), 1e-7)
    okc = okc and close(abs(1 / z.conjugate() - ac / D), r / abs(D), 1e-7)
check("Q6(i) image centre and radius", ok)
check("Q6(ii) image centre and radius under 1/z*", okc)
ok = True
for ac, r in ((2, math.sqrt(3)), (1.5j, math.sqrt(3.25))):
    D = abs(ac)**2 - r**2
    ok = ok and close(complex(ac).conjugate() / D, ac) and close(r / abs(D), r)
check("Q6(i) examples with a real (D=1) and imaginary (D=-1)", ok)
ac, r = 1 + 1j, 1
check("Q6(ii) counterexample a=1+i, r=1", close(abs(ac)**2 - r**2, 1) and ac.real != 0 and ac.imag != 0)

# ---------------- Q7
check("Q7(i) factorisation", sp.expand((y**2 - x**2) * (y**2 + x**2 - a**2) - (y**2 * (y**2 - a**2) - x**2 * (x**2 - a**2))) == 0)
curve = y**2 * (y**2 - 5) - x**2 * (x**2 - 4)
check("Q7(ii)(a) discriminant", sp.expand(16 + 4 * y**2 * (y**2 - 5) - 4 * (y**2 - 1) * (y**2 - 4)) == 0)
check("Q7(ii)(c) horizontal tangent points", all(curve.subs({x: u, y: v}) == 0 and sp.diff(curve, x).subs({x: u, y: v}) == 0
      for u, v in ((0, sp.sqrt(5)), (sp.sqrt(2), 1), (sp.sqrt(2), 2))))
check("Q7(ii)(c) vertical tangent only at (2,0)", curve.subs({x: 2, y: 0}) == 0
      and all(not s.is_real for s in sp.solve(curve.subs(y, sp.sqrt(sp.Rational(5, 2))), x)))
ok = True
for u in (0.0, 0.5, 1.2, 1.9, 3.0, -2.5):
    hi = math.sqrt(2.5 + math.sqrt((u * u - 2)**2 + 2.25))
    ok = ok and abs(float(curve.subs({x: u, y: hi}))) < 1e-9
    if abs(u) <= 2:
        lo = math.sqrt(max(0, 2.5 - math.sqrt((u * u - 2)**2 + 2.25)))
        ok = ok and abs(float(curve.subs({x: u, y: lo}))) < 1e-9
check("Q7 branch formulae used in the figure", ok)

# ---------------- Q8
ok1 = ok2 = True
for _ in range(2000):
    w, l, h = (random.uniform(0.1, 5) for _ in range(3))
    A_ = np.array([-w, -l, 0.]); B_ = np.array([w, -l, 0.]); C_ = np.array([w, l, 0.]); V = np.array([0, 0, h])
    n1 = np.cross(B_ - A_, V - A_); n1 /= np.linalg.norm(n1)
    n2 = np.cross(C_ - B_, V - B_); n2 /= np.linalg.norm(n2)
    al, be = math.atan(h / l), math.atan(h / w)
    th = math.acos(np.dot(n1, n2))
    ph = math.atan(h / math.hypot(w, l))
    ok1 = ok1 and close(math.cos(th), math.cos(al) * math.cos(be)) and close(1 / math.tan(ph)**2, 1 / math.tan(al)**2 + 1 / math.tan(be)**2)
    ok2 = ok2 and close(math.cos(ph)**2, (math.cos(al)**2 + math.cos(be)**2 - 2 * math.cos(th)**2) / (1 - math.cos(th)**2), 1e-7) and ph < th
check("Q8 cos theta and cot^2 phi on random pyramids", ok1)
check("Q8 cos^2 phi formula and phi<theta", ok2)

# ---------------- Q9
th = sp.symbols('theta')
kk = sp.symbols('k', positive=True)
lhs = kk / (1 - kk) * (1 - kk)**2 * sp.cos(th)**2 + kk**2 * sp.cos(th)**2 + sp.sin(th)**2
check("Q9(ii) energy identity", sp.simplify(lhs - (kk * sp.cos(th)**2 + sp.sin(th)**2)) == 0)


def leave_angle(kv):
    # integrate (d theta/dt)^2 from energy, find where the particle's vertical acceleration equals -g (a = g = 1)
    w2 = lambda q: 2 * (1 - math.cos(q)) / (kv * math.cos(q)**2 + math.sin(q)**2)

    def accy(q):
        h = 1e-6
        dw2 = (w2(q + h) - w2(q - h)) / (2 * h)
        return -(dw2 / 2 * math.sin(q) + w2(q) * math.cos(q))

    lo, hi = 0.05, math.pi / 2 - 1e-3
    for _ in range(80):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if accy(mid) > -1 else (lo, mid)
    return lo, w2(lo)


ok = True
for kv in (0.05, 0.3, 0.5, 0.8, 0.99):
    al, w2 = leave_angle(kv)
    ok = ok and close(w2, math.cos(al), 1e-6) and abs((kv - 1) * math.cos(al)**3 + 3 * math.cos(al) - 2) < 1e-6 and math.cos(al) > 2 / 3
check("Q9(iii) leaving condition, cubic and cos alpha > 2/3", ok)

# ---------------- Q10
ok = ok_max = True
for _ in range(2000):
    ev, al, u = random.uniform(0, 0.99), random.uniform(0.02, 1.55), 1.0
    un, ut = u * math.cos(al), u * math.sin(al)
    vn, wn = un * (1 - ev) / 2, un * (1 + ev) / 2
    theta = math.atan2(ut, vn) - al
    v = math.hypot(vn, ut)
    t_ = math.tan(al)
    ok = ok and close(u * math.sin(al), v * math.sin(al + theta)) and close(wn, v * math.sin(theta) / math.sin(al)) \
        and close(math.tan(theta), (1 + ev) * t_ / (1 - ev + 2 * t_**2)) \
        and close(math.sin(theta), math.cos(theta + al) * math.sin(al) + ev * math.sin(theta + al) * math.cos(al))
    ok_max = ok_max and math.tan(theta) <= (1 + ev) / (2 * math.sqrt(2 * (1 - ev))) + 1e-12
for ev in (0, 0.3, 0.9):
    t_ = math.sqrt((1 - ev) / 2)
    ok_max = ok_max and close((1 + ev) * t_ / (1 - ev + 2 * t_**2), math.sqrt(2) * (1 + ev) / (4 * math.sqrt(1 - ev)))
check("Q10 impact relations", ok)
check("Q10 maximum of tan theta", ok_max)

# ---------------- Q11
lam, pr = 3.2, 0.7
pois = lambda mu, r: math.exp(-mu + r * math.log(mu) - math.lgamma(r + 1))
check("Q11(i) thinned Poisson", all(close(sum(pois(lam, i) * math.comb(i, r) * pr**r * (1 - pr)**(i - r) for i in range(r, 90)),
                                          pois(lam * pr, r)) for r in range(8)))
ok = okg = True
for kv in (0.0, 0.2, 0.6, 0.95):
    mass = sum(pois(lam * pr, r) * sum(kv * (1 - kv)**j for j in range(r)) for r in range(80))
    grain = sum(pois(lam * pr, r) * kv * (1 - kv)**r for r in range(80))
    ok = ok and close(mass, 1 - math.exp(-kv * pr * lam))
    okg = okg and close(grain, kv * math.exp(-kv * pr * lam))
check("Q11(ii) expected mass", ok)
check("Q11(iii) grain probability", okg)
h = lambda kv: kv * math.exp(-kv * pr * lam)
check("Q11(iii) maximum at k=1/(p lambda)", all(h(1 / (pr * lam)) >= h(i / 1000) for i in range(1001)))


# ---------------- Q12
def probs(n, mm, pred):
    subsets = range(2**n)
    hits = sum(1 for tup in itertools.product(subsets, repeat=mm) if pred(tup))
    return Fraction(hits, 2**(n * mm))


def empty(tup):
    acc = tup[0]
    for s in tup[1:]:
        acc &= s
    return acc == 0


chain = lambda tup: all(u & v == u for u, v in zip(tup, tup[1:]))
cases = [(n, mm) for n in range(1, 5) for mm in range(2, 6) if n * mm <= 16]
check("Q12(ii) empty intersection", all(probs(n, mm, empty) == (1 - Fraction(1, 2**mm))**n for n, mm in cases))
check("Q12(iii) nested chain", all(probs(n, mm, chain) == Fraction(mm + 1, 2**mm)**n for n, mm in cases))

print(f"\n{sum(RESULTS)}/{len(RESULTS)} checks passed")
sys.exit(0 if all(RESULTS) else 1)
