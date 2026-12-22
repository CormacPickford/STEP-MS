"""Independent checks of every answer in 2019-S2-MS.tex.  Exits non-zero on any failure."""
import itertools
import math
import random
import sys
from fractions import Fraction

import numpy as np
import sympy as sp
from mpmath import mp, mpf, quad, findroot

mp.dps = 30
RESULTS = []
random.seed(2019)


def check(name, ok):
    RESULTS.append(bool(ok))
    print(("PASS " if ok else "FAIL ") + name)


def close(a, b, tol=1e-9):
    return abs(float(a) - float(b)) <= tol * max(1.0, abs(float(b)))


x, a, b, c, d, p, q, r, k, t, u, v, g, A, m = sp.symbols('x a b c d p q r k t u v g A m', real=True)

# ---------------- Q1
G = sp.Function('g')
f = (x - p) * G(x)
tangent_at_p = f.subs(x, a) + sp.diff(f, x).subs(x, a).doit() * (p - a)
check("Q1 tangent value at p", sp.simplify(tangent_at_p + (a - p)**2 * sp.diff(G(x), x).subs(x, a).doit()) == 0)
cubic = A * (x - p) * (x - q) * (x - r)
grad = sp.diff(cubic, x).subs(x, (q + r) / 2)
check("Q1(i) gradient", sp.simplify(grad + A * (r - q)**2 / 4) == 0)
line = cubic.subs(x, (q + r) / 2) + grad * (x - (q + r) / 2)
check("Q1(i) tangent passes through (p,0)", sp.simplify(line.subs(x, p)) == 0)
tq = sp.diff(cubic, x).subs(x, q) * (x - q)
check("Q1(ii) tangent at q meets again at p+r-q", sp.simplify(cubic - tq - A * (x - q)**2 * (x - (p + r - q))) == 0)
ok = True
for _ in range(2000):
    P, Q, R = sorted(random.sample(range(-40, 40), 3))
    parallel = Fraction((R - Q)**2, 4) == Fraction((Q - P)**2, 4)
    ok = ok and parallel == (P + R - Q == Q)
check("Q1(ii) parallel iff no further intersection", ok)

# ---------------- Q2
gfun = lambda s: findroot(lambda y: y**3 + y - s, mpf('0.5'))
hfun = lambda s: findroot(lambda y: y**3 + y - (s + 2), mpf('1.2'))
check("Q2(i) g(2)=1 and factorisation", sp.factor(x**3 + x - 2) == (x - 1) * (x**2 + x + 2) and sp.discriminant(x**2 + x + 2, x) == -7)
check("Q2(i) integral = 5/4", close(quad(gfun, [0, 2]), 1.25, 1e-15))
check("Q2(ii) h(0)=1, h(8)=2", close(hfun(0), 1) and close(hfun(8), 2) and sp.expand((x - 2) * (x**2 + 2 * x + 5)) == x**3 + x - 10)
check("Q2(ii) integral = 51/4", close(quad(hfun, [0, 8]), 12.75, 1e-15))

# ---------------- Q3
poly = 135 * x**5 - 135 * x**4 - 100 * x**3 - 91 * x**2 - 126 * x + 135
check("Q3(ii) value at -1 is 0, at 1 is -182", poly.subs(x, -1) == 0 and poly.subs(x, 1) == -182)
check("Q3(ii) -1 is the only integer (and only rational) root among divisor candidates",
      [s for s in sp.roots(poly, x, filter='Z')] == [-1])
check("Q3(ii) values at +-2 are odd", poly.subs(x, 2) % 2 == 1 and poly.subs(x, -2) % 2 == 1)
check("Q3(ii) all scaled coefficients bounded by 1", all(abs(cf) <= 135 for cf in sp.Poly(poly, x).all_coeffs()))
ok_b, ok_a = True, True
for _ in range(3000):
    n = random.randint(2, 8)
    Am = random.uniform(1, 6)
    coeffs = [1.0] + [random.uniform(-Am, Am) for _ in range(n - 1)] + [1.0]   # ascending
    roots = np.roots(coeffs[::-1])
    for w in roots:
        if abs(w.imag) < 1e-9:
            ok_b = ok_b and 1 / (1 + Am) - 1e-7 <= abs(w.real) <= 1 + Am + 1e-7
    y = random.uniform(-0.99, 0.99)
    val = sum(cf * y**i for i, cf in enumerate(coeffs))
    ok_a = ok_a and abs(val - 1) <= Am * abs(y) / (1 - abs(y)) + 1e-9
check("Q3(i)(a) inequality on random polynomials", ok_a)
check("Q3(i)(b,c) root bounds on random polynomials", ok_b)

# ---------------- Q4
check("Q4(i) product = 1/8", close(math.cos(math.pi / 9) * math.cos(2 * math.pi / 9) * math.cos(4 * math.pi / 9), 0.125))
okp = oks = True
for n in range(0, 9):
    for _ in range(20):
        X = random.uniform(0.02, math.pi / 2 - 0.02)
        prod = math.prod(math.cos(X / 2**i) for i in range(n + 1))
        okp = okp and close(prod, math.sin(2 * X) / (2**(n + 1) * math.sin(X / 2**n)))
        s = sum(math.tan(X / 2**i) / 2**i for i in range(n + 1))
        oks = oks and close(s, 1 / math.tan(X / 2**n) / 2**n - 2 / math.tan(2 * X), 1e-8)
check("Q4(ii) product formula", okp)
check("Q4(ii) tangent sum formula", oks)
check("Q4(iii) infinite product = sin x / x", all(close(math.prod(math.cos(X / 2**i) for i in range(1, 60)), math.sin(X) / X) for X in (0.3, 1.0, 1.5, 2.9)))
check("Q4(iii) sum = 4/pi", close(sum(math.tan(math.pi / 2**j) / 2**(j - 2) for j in range(2, 60)), 4 / math.pi))

# ---------------- Q5
F = lambda z, pp, qq: qq + (z - pp) * z
two = sp.expand(F(F(a, p, p), p, p) - a)
check("Q5(i) f(f(a))-a factorises", sp.expand(two - (a - p) * (a - 1) * (a**2 + (1 - p) * a + 1)) == 0)
check("Q5(i) cubic cofactor (official prints 2ap)", sp.expand(two - (a - p) * (a**3 - p * a**2 + p * a - 1)) == 0
      and sp.expand(two - (a - p) * (a**3 - p * a**2 + 2 * a * p - 1)) != 0)
ok = True
for pp in [i / 4 for i in range(-40, 41)]:
    disc = (pp - 1)**2 - 4
    exists = False
    if disc > 0:
        for root in (((pp - 1) + s * math.sqrt(disc)) / 2 for s in (1, -1)):
            nxt = F(root, pp, pp)
            exists = exists or (abs(nxt - root) > 1e-6 and abs(F(nxt, pp, pp) - root) < 1e-6)
    ok = ok and exists == (pp > 3 or pp < -1)
check("Q5(i) period 2 iff p>3 or p<-1", ok)
ok = True
for _ in range(3000):
    pp, qq = random.uniform(-5, 5), random.uniform(-5, 10)
    if (pp + 1)**2 - 4 * qq < 0:   # f(x) > x everywhere
        two_cycle = sp.lambdify(x, F(F(x, pp, qq), pp, qq) - x)
        zs = np.linspace(-20, 20, 4001)
        ok = ok and np.all(two_cycle(zs) > 0)
check("Q5(ii) f(x)>x implies f(f(x))>x", ok)
check("Q5(ii) counterexample p=q=0: constants 0,1 but no 2-cycle",
      F(0, 0, 0) == 0 and F(1, 0, 0) == 1 and sp.discriminant(a**2 + a + 1, a) < 0)

# ---------------- Q6
ysol = -x - 2 + A * sp.exp(x)
check("Q6(i) general solution", sp.simplify(sp.diff(ysol, x) - (ysol + x + 1)) == 0)
y0 = ysol.subs(A, 2)
check("Q6(i) minimum of k=0 at x=-ln2 on y=-x-1", sp.simplify(sp.diff(y0, x).subs(x, -sp.log(2))) == 0
      and sp.simplify(y0.subs(x, -sp.log(2)) - (sp.log(2) - 1)) == 0)
rhs = lambda X, Y: X**2 + Y**2 - 2 * X * Y - 4 * X + 4 * Y + 3
cs = sp.solve(c**2 + 4 * c + 2, c)
check("Q6(ii) linear solutions", all(sp.expand(rhs(x, x + cc) - 1) == 0 for cc in cs) and set(cs) == {-2 + sp.sqrt(2), -2 - sp.sqrt(2)})
check("Q6(ii) factorisation", sp.expand(rhs(x, m) - (m - x + 1) * (m - x + 3)) == 0)
closed = x - 2 - sp.sqrt(2) * sp.tanh(sp.sqrt(2) * x)
res = sp.lambdify(x, sp.diff(closed, x) - rhs(x, closed), 'mpmath')
check("Q6(ii) closed form used for figure solves the ODE with y(0)=-2",
      closed.subs(x, 0) == -2 and all(abs(res(mpf(s))) < 1e-20 for s in (-3, -1, 0, 0.7, 2)))
xs = math.atanh(1 / math.sqrt(2)) / math.sqrt(2)
yv = sp.lambdify(x, closed, 'math')
check("Q6(ii) stationary points: max on y=x-1, min on y=x-3",
      close(yv(-xs), -xs - 1) and close(yv(xs), xs - 3) and yv(-xs) > yv(-xs - 0.1) and yv(xs) < yv(xs + 0.1))

# ---------------- Q7
X12, X13, X14, X23, X24, X34 = sp.symbols('X12 X13 X14 X23 X24 X34')
eqs = [1 + X12 + X13 + X14, 1 + X12 + X23 + X24, 1 + X13 + X23 + X34, 1 + X14 + X24 + X34]
check("Q7(ii) a1.a2 = a3.a4", sp.expand(eqs[0] + eqs[1] - eqs[2] - eqs[3] - 2 * (X12 - X34)) == 0)
ab, ac, bc = sp.symbols('ab ac bc')
sol = sp.solve([1 + ab + ac, ab + 1 + bc, ac + bc + 1], [ab, ac, bc])
check("Q7(i) each dot product -1/2", set(sol.values()) == {-sp.Rational(1, 2)})
ok = True
for _ in range(200):
    th, ph = random.uniform(0, 2 * math.pi), random.uniform(0.05, 3.09)
    pts = [complex(math.cos(th), math.sin(th)), complex(math.cos(th + ph), math.sin(th + ph))]
    pts += [-z for z in pts]
    ds = sorted(abs(s - t_) for s, t_ in itertools.combinations(pts, 2))
    ok = ok and abs(sum(pts)) < 1e-9 and close(ds[0], ds[1]) and close(ds[2], ds[3]) and close(ds[4], 2) and close(ds[5], 2)
check("Q7(ii)(a) zero-sum points on a circle form a rectangle", ok)
tet = [np.array(z) / math.sqrt(3) for z in ((1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1))]
check("Q7(ii)(b) tetrahedron edge", np.allclose(sum(tet), 0) and all(close(np.linalg.norm(s - t_), 2 * math.sqrt(2 / 3)) for s, t_ in itertools.combinations(tet, 2)))

# ---------------- Q8
M = sp.Matrix([[a, b], [c, d]])
J = sp.Matrix([[0, 1], [1, 0]])
K = sp.Matrix([[1, 0], [0, k]])
P = sp.Matrix([[1, 1], [0, 1]])
check("Q8 J identities", J * J == sp.eye(2) and J * M == sp.Matrix([[c, d], [a, b]]) and sp.Matrix([[c, d], [a, b]]) * J == sp.Matrix([[d, c], [b, a]]))
check("Q8(iii) K factorisation", K * sp.Matrix([[a, b], [a, b]]) == sp.Matrix([[a, b], [k * a, k * b]]))
check("Q8(iv) conjugation and square", sp.simplify(K.inv() * P * K - sp.Matrix([[1, k], [0, 1]])) == sp.zeros(2) and P**2 == sp.Matrix([[1, 2], [0, 1]]))
check("Q8 consistency with f=det", J.det() == -1 and P.det() == 1 and sp.Matrix([[a, b], [k * a, k * b]]).det() == 0)

# ---------------- Q9
r2 = (u * t * sp.cos(p))**2 + (u * t * sp.sin(p) - g * t**2 / 2)**2
der = t * (2 * u**2 - sp.Rational(9, 4) * u**2 * sp.sin(p)**2 + (g * t - sp.Rational(3, 2) * u * sp.sin(p))**2)
check("Q9(i) derivative and completed square", sp.simplify(sp.diff(r2, t) - der) == 0)
pq2 = (u * t * sp.cos(p) + v * t)**2 + (u * t * sp.sin(p) - g * t**2 / 2)**2
der2 = t * (2 * (u * sp.cos(p) + v)**2 - u**2 * sp.sin(p)**2 / 4 + (g * t - sp.Rational(3, 2) * u * sp.sin(p))**2)
check("Q9(ii) derivative and completed square", sp.simplify(sp.diff(pq2, t) - der2) == 0)
ok1 = ok2 = True
crit = math.asin(2 * math.sqrt(2) / 3)
for _ in range(3000):
    al = random.uniform(0.01, math.pi / 2 - 0.01)
    ts = np.linspace(0, 2 * math.sin(al), 4000)        # u = g = 1
    r = (ts * math.cos(al))**2 + (ts * math.sin(al) - ts**2 / 2)**2
    if abs(al - crit) > 0.01:
        ok1 = ok1 and (np.all(np.diff(r) > 0) == (al < crit))
    vv = random.uniform(0, 2)
    if 2 * math.sqrt(2) * vv > math.sin(al) - 2 * math.sqrt(2) * math.cos(al):
        s = (ts * math.cos(al) + vv * ts)**2 + (ts * math.sin(al) - ts**2 / 2)**2
        ok2 = ok2 and np.all(np.diff(s) > 0)
check("Q9(i) OP monotonic exactly when sin a < 2 sqrt2/3", ok1)
check("Q9(ii) PQ increasing under the stated condition", ok2)

# ---------------- Q10
ok_eq = ok_iff = True
for _ in range(3000):
    th = random.uniform(0.05, 1.5)
    kk = random.uniform(0, 5)
    mu = random.uniform(0, 3)
    A_ = np.array([0.0, 0.0])
    B = 2 * np.array([math.cos(th), -math.sin(th)])
    C = np.array([4 * math.cos(th), 0.0])
    e = (C - B) / np.linalg.norm(C - B)
    cross = lambda s, f_: s[0] * f_[1] - s[1] * f_[0]
    mom_loads = cross(B / 2, np.array([0, -1.0])) + cross(B, np.array([0, -kk]))
    T = -mom_loads / cross(B, e)
    R = 1 + kk - T * e[1]
    fr = T * e[0]
    ok_eq = ok_eq and close(np.linalg.norm(C - B), 2) and close(T, (2 * kk + 1) / (4 * math.sin(th))) and \
        ((T > 1) == (2 * kk + 1 > 4 * math.sin(th))) and ((fr > mu * R) == (2 * kk + 1 > (2 * kk + 3) * mu * math.tan(th)))
    if mu * math.tan(th) < 0.999:
        ks = (3 * mu * math.tan(th) - 1) / (2 * (1 - mu * math.tan(th)))
        kb = (4 * math.sin(th) - 1) / 2
        ok_iff = ok_iff and ((ks < kb) == (mu < 2 * math.cos(th) / (1 + 2 * math.sin(th))))
check("Q10 tension, breaking and slipping conditions from coordinates", ok_eq)
check("Q10(iii) k_s<k_b iff mu<2cos/(1+2sin)", ok_iff)


# ---------------- Q11
def pairs(n3):
    return sum(1 for n1 in range(1, n3) for n2 in range(n1 + 1, n3) if n1 + n2 > n3)


check("Q11(i) 12 and 16", pairs(9) == 12 and pairs(10) == 16)
check("Q11(i) general counts", all(pairs(2 * n + 1) == n * (n - 1) and pairs(2 * n) == (n - 1)**2 for n in range(1, 40)))
check("Q11(ii) probabilities", all(Fraction(pairs(N), math.comb(N - 1, 2)) == Fraction(N // 2 - 1, 2 * (N // 2) - 1) for N in range(4, 61)))
check("Q11(iii) probability", all(
    Fraction(sum(1 for s in itertools.combinations(range(1, 2 * M_ + 2), 3) if s[0] + s[1] > s[2]), math.comb(2 * M_ + 1, 3))
    == Fraction((4 * M_ + 1) * (M_ - 1), 2 * (2 * M_ + 1) * (2 * M_ - 1)) for M_ in range(1, 31)))

# ---------------- Q12
n = sp.symbols('n', integer=True, positive=True)
mu_ = sp.integrate(n * x**n, (x, 0, 1))
var = sp.integrate(n * x**(n + 1), (x, 0, 1)) - mu_**2
check("Q12(i) mean and variance", sp.simplify(mu_ - n / (n + 1)) == 0 and sp.simplify(var - n / ((n + 1)**2 * (n + 2))) == 0)
check("Q12(ii) IQR < 2 sigma", (sp.sqrt(3) - 1) / 2 < sp.sqrt(2) / 3 and close(2 * math.sqrt(2 / (9 * 4)), math.sqrt(2) / 3))
check("Q12(iii) LQ < mean < median", all(0.25**(1 / j) < j / (j + 1) < 0.5**(1 / j) for j in range(2, 2001)))

print(f"\n{sum(RESULTS)}/{len(RESULTS)} checks passed")
sys.exit(0 if all(RESULTS) else 1)
