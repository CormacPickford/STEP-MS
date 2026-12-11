"""Independent checks of every numerical/algebraic answer in the 1988 STEP II mark scheme.

Run:  python3 1988/verify/verify_1988_S2.py
Each check prints PASS/FAIL; the script exits non-zero if any check fails.
"""
import itertools
import math
import random
import sys
from fractions import Fraction

import mpmath as mp
import numpy as np
import sympy as sp
from scipy import integrate, stats

FAILS = []
random.seed(1988)


def check(name, cond):
    print(("PASS  " if cond else "FAIL  ") + name)
    if not cond:
        FAILS.append(name)


x = sp.symbols("x")

# ---------------------------------------------------------------- Q1 partial fractions and series
f = 1 / ((x - 1) * (x - 2))
check("Q1 partial fractions f = 1/(x-2) - 1/(x-1)", sp.simplify(f - (1 / (x - 2) - 1 / (x - 1))) == 0)


def series_small(xv, N=4000):          # |x| < 1
    return sum(xv**n for n in range(N)) - 0.5 * sum((xv / 2) ** n for n in range(N))


def series_mid(xv, N=4000):            # 1 < |x| < 2
    return -sum(xv ** (-n) for n in range(1, N)) - 0.5 * sum((xv / 2) ** n for n in range(N))


def series_big(xv, N=600):             # |x| > 2: sum_{n>=2} (2^(n-1)-1) x^(-n)
    return sum(0.5 * (2 / xv) ** n - xv ** (-n) for n in range(2, N))


fv = sp.lambdify(x, f)
check("Q1 |x|<1 expansion (x = 0.5, -0.9)", all(abs(series_small(v) - fv(v)) < 1e-9 for v in (0.5, -0.9)))
check("Q1 1<|x|<2 expansion (x = 1.5, -1.9)", all(abs(series_mid(v) - fv(v)) < 1e-9 for v in (1.5, -1.9)))
check("Q1 |x|>2 expansion sum (2^(n-1)-1)x^-n (x = 3, -2.5, 10)",
      all(abs(series_big(v) - fv(v)) < 1e-9 for v in (3.0, -2.5, 10.0)))
check("Q1 |x|>2 Laurent coefficients from sympy (x=1/u, u->0)",
      all(sp.series(f.subs(x, 1 / sp.Symbol("u")), sp.Symbol("u"), 0, 9).removeO().coeff(sp.Symbol("u"), n)
          == 2 ** (n - 1) - 1 for n in range(2, 9)))

# ---------------------------------------------------------------- Q2 algebra
X, Y, Z, a = sp.symbols("x y z a")
e1 = 2 * a * Y - 3 * Y**2 - (Z - X) ** 2
e2 = 2 * a * Z - 3 * Z**2 - (X - Y) ** 2
check("Q2 e1 - e2 = (y-z)[2a - 2(x+y+z)]", sp.expand(e1 - e2 - (Y - Z) * (2 * a - 2 * (X + Y + Z))) == 0)
S = 2 * (X * Y + Y * Z + Z * X) - (X**2 + Y**2 + Z**2)
check("Q2 with a=x+y+z, e1 = S (symmetric)", sp.expand(e1.subs(a, X + Y + Z) - S) == 0)
check("Q2 with a=x+y+z, x(2a-3x) - (y-z)^2 = S", sp.expand((X * (2 * a - 3 * X) - (Y - Z) ** 2).subs(a, X + Y + Z) - S) == 0)
# case y = z: hypotheses reduce to 2ay - 3y^2 = (y-x)^2; conclusion 2a = 3x holds iff x = y or x = 4y
yv = sp.symbols("yv", nonzero=True)
a_sol = sp.solve(sp.Eq(2 * a * yv - 3 * yv**2, (yv - X) ** 2), a)[0]
check("Q2 y=z: y(2a-3x) = (x-y)(x-4y), so 2a-3x = 0 iff x = y or x = 4y",
      sp.simplify((2 * a_sol - 3 * X) * yv - (X - yv) * (X - 4 * yv)) == 0)
ok = True
for (xv, yv_, av) in [(1, 1, Fraction(3, 2)), (4, 1, 6)]:
    zv = yv_
    ok &= (2 * av - 3 * yv_ == Fraction((zv - xv) ** 2, yv_)) and (2 * av - 3 * zv == Fraction((xv - yv_) ** 2, zv))
    ok &= (2 * av - 3 * xv == Fraction((yv_ - zv) ** 2, xv))
check("Q2 examples with y=z where the last equation holds: (1,1,1,a=3/2), (4,1,1,a=6)", ok)
xv, yv_, zv, av = 2, 1, 1, 2
check("Q2 counterexample y=z=1, x=2, a=2: hypotheses hold, 2a-3x = -2 != 0",
      2 * av - 3 * yv_ == (zv - xv) ** 2 / yv_ and 2 * av - 3 * zv == (xv - yv_) ** 2 / zv and 2 * av - 3 * xv == -2)
# random numeric test of the main result
ok = True
for _ in range(200):
    xv_, yv2, zv2 = [random.uniform(-3, 3) for _ in range(3)]
    if min(abs(xv_), abs(yv2), abs(zv2), abs(yv2 - zv2)) < 0.1:
        continue
    # choose a from the first equation; impose the second by solving for x numerically is awkward, so test S=0 points:
    # pick y,z then x from S=0 (a quadratic in x), a = x+y+z, check both hypotheses and conclusion
    roots = np.roots([-1, 2 * (yv2 + zv2), 2 * yv2 * zv2 - yv2**2 - zv2**2])
    for xr in roots:
        if abs(xr.imag) > 1e-12 or abs(xr.real) < 0.1:
            continue
        xr = xr.real
        av2 = xr + yv2 + zv2
        ok &= abs(2 * av2 - 3 * yv2 - (zv2 - xr) ** 2 / yv2) < 1e-9
        ok &= abs(2 * av2 - 3 * zv2 - (xr - yv2) ** 2 / zv2) < 1e-9
        ok &= abs(2 * av2 - 3 * xr - (yv2 - zv2) ** 2 / xr) < 1e-9
check("Q2 numeric: points with S=0, a=x+y+z satisfy all three equations", ok)

# ---------------------------------------------------------------- Q3 root symmetries
def closed(roots, maps, tol=1e-9):
    for k in roots:
        for g in maps:
            if abs(k) < tol:
                return False
            img = g(k)
            if not any(abs(img - r) < tol for r in roots):
                return False
    return True


inv = lambda k: 1 / k
flip = lambda k: 1 - k
# quadratic, property 1: c = 1 (any b) or (b, c) = (0, -1)
ok = True
for b in np.linspace(-5, 5, 41):
    for c in np.linspace(-3, 3, 25):
        r = np.roots([1, b, c])
        prop = (abs(c) > 1e-12) and closed(list(r), [inv])
        predicted = abs(c - 1) < 1e-12 or (abs(b) < 1e-12 and abs(c + 1) < 1e-12)
        ok &= prop == predicted
check("Q3 quadratic property 1 <=> c=1 or (b,c)=(0,-1) (grid incl. both cases)", ok)
r = np.roots([1, -1, 1])
check("Q3 x^2 - x + 1 has both properties", closed(list(r), [inv, flip]))
ok = True
for b in np.linspace(-5, 5, 401):
    r = np.roots([1, b, 1])
    if closed(list(r), [inv, flip]):
        ok &= abs(b + 1) < 1e-9
ok &= not closed([1, -1], [inv, flip])
check("Q3 both properties => b=-1, c=1 only", ok)
cubic = sp.expand((x + 1) * (x - 2) * (x - sp.Rational(1, 2)))
check("Q3 (x+1)(x-2)(x-1/2) = x^3 - 3/2 x^2 - 3/2 x + 1", cubic == x**3 - sp.Rational(3, 2) * x**2 - sp.Rational(3, 2) * x + 1)
check("Q3 roots {-1, 2, 1/2} closed under k->1/k and k->1-k", closed([-1, 2, 0.5], [inv, flip]))
# exhaustive: orbit of k under the anharmonic group has 6 elements unless k in {-1,2,1/2} or k = exp(+-i pi/3)
kk = sp.symbols("k")
orbit = [kk, 1 / kk, 1 - kk, 1 / (1 - kk), (kk - 1) / kk, kk / (kk - 1)]
special = []
for i, j in itertools.combinations(range(6), 2):
    for s_ in sp.solve(sp.Eq(orbit[i], orbit[j]), kk):
        if s_ not in (0, 1):            # 0 cannot be a root (no inverse); 1 -> 0 under k -> 1-k
            special.append(complex(sp.N(s_)))
targets = [-1, 2, 0.5, complex(0.5, math.sqrt(3) / 2), complex(0.5, -math.sqrt(3) / 2)]
check("Q3 orbit (k != 0, 1) has repeats only for k in {-1, 2, 1/2, e^(+-i pi/3)}",
      all(any(abs(s_ - t_) < 1e-12 for t_ in targets) for s_ in special)
      and all(any(abs(s_ - t_) < 1e-12 for s_ in special) for t_ in targets))

# ---------------------------------------------------------------- Q4 loci
u, v = sp.symbols("u v", real=True)
w = u + sp.I * v
check("Q4 Im(w^2 - 2w) = 2v(u-1)", sp.expand(sp.im(sp.expand(w**2 - 2 * w)) - 2 * v * (u - 1)) == 0)
wsq = sp.expand((1 + sp.I * v) ** 2)
xx, yy = sp.re(wsq), sp.im(wsq)
check("Q4 Re w = 1 maps to parabola y^2 = 4(1-x)", sp.expand(yy**2 - 4 * (1 - xx)) == 0)
p_, q_ = sp.symbols("p q", real=True)
tsq = sp.expand(w**2)
P_, Q_ = sp.re(tsq), sp.im(tsq)
# on Re(t^2 - 2t) = 0: u^2 - v^2 - 2u = 0, so v^2 = u^2 - 2u ; p = 2u, q = 2uv
check("Q4 Re(t^2 - 2t) = u^2 - v^2 - 2u", sp.expand(sp.re(sp.expand(w**2 - 2 * w)) - (u**2 - v**2 - 2 * u)) == 0)
expr = (4 * Q_**2 - P_**3 * (P_ - 4)).subs(v**2, u**2 - 2 * u)
expr = sp.expand(sp.expand(4 * Q_**2).subs(v**2, u**2 - 2 * u) - (P_**3 * (P_ - 4)).subs(v**2, u**2 - 2 * u))
ok = True
for _ in range(100):
    uu = random.choice([random.uniform(-5, 0), random.uniform(2, 7)])
    vv = math.sqrt(uu * uu - 2 * uu) * random.choice([-1, 1])
    t = complex(uu, vv)
    ok &= abs((t * t - 2 * t).real) < 1e-9
    pp, qq = (t * t).real, (t * t).imag
    ok &= abs(4 * qq * qq - pp**3 * (pp - 4)) < 1e-6 * (1 + abs(pp) ** 4)
    ok &= (pp <= 1e-12) or (pp >= 4 - 1e-12)
check("Q4 t^2-2t imaginary => 4q^2 = p^3(p-4) with p<=0 or p>=4 (100 random points)", ok)

# ---------------------------------------------------------------- Q5 tangent products
t = sp.symbols("t")
im7 = sp.expand(sp.im(sp.expand((1 + sp.I * t) ** 7)).subs(sp.im(t), 0).subs(sp.re(t), t))
im7 = sp.expand(sp.im(sp.expand((1 + sp.I * sp.Symbol("t", real=True)) ** 7)))
tr = sp.Symbol("t", real=True)
check("Q5 Im(1+it)^7 = -t(t^6 - 21t^4 + 35t^2 - 7)",
      sp.expand(im7 + tr * (tr**6 - 21 * tr**4 + 35 * tr**2 - 7)) == 0)
poly = np.poly1d([1, 0, -21, 0, 35, 0, -7])
roots = sorted(poly.r.real)
expected = sorted(math.tan(k * math.pi / 7) for k in range(1, 7))
check("Q5 roots are tan(k pi/7), k=1..6", np.allclose(roots, expected, atol=1e-9))
mp.mp.dps = 40


def tanprod(n):
    return mp.fprod(mp.tan(2 * k * mp.pi / n) for k in range(1, (n - 1) // 2 + 1))


check("Q5 tan(2pi/7)tan(4pi/7)tan(6pi/7) = sqrt7", abs(tanprod(7) - mp.sqrt(7)) < mp.mpf(10) ** -30)
check("Q5 n=9 product = 3", abs(tanprod(9) - 3) < mp.mpf(10) ** -30)
check("Q5 n=11 product = -sqrt11", abs(tanprod(11) + mp.sqrt(11)) < mp.mpf(10) ** -30)
check("Q5 tan(pi/7)tan(2pi/7)tan(3pi/7) = sqrt7",
      abs(mp.tan(mp.pi / 7) * mp.tan(2 * mp.pi / 7) * mp.tan(3 * mp.pi / 7) - mp.sqrt(7)) < mp.mpf(10) ** -30)
check("Q5 tan20 tan40 tan80 = sqrt3",
      abs(mp.tan(mp.pi / 9) * mp.tan(2 * mp.pi / 9) * mp.tan(4 * mp.pi / 9) - mp.sqrt(3)) < mp.mpf(10) ** -30)
check("Q5 general odd n: prod_{k=1}^{(n-1)/2} tan(k pi/n) = sqrt n (n = 3..25)",
      all(abs(mp.fprod(mp.tan(k * mp.pi / n) for k in range(1, (n - 1) // 2 + 1)) - mp.sqrt(n)) < mp.mpf(10) ** -25
          for n in range(3, 26, 2)))
# sign rule: number of k in 1..(n-1)/2 with 2k > n/2
check("Q5 sign rule (-1)^#{k: n/4 < k <= (n-1)/2} for n = 3..25",
      all(mp.sign(tanprod(n)) == (-1) ** sum(1 for k in range(1, (n - 1) // 2 + 1) if 4 * k > n) for n in range(3, 26, 2)))

# ---------------------------------------------------------------- Q6 hyperbolic inequalities
xp = sp.symbols("x", positive=True)
g1 = xp - sp.tanh(xp)
g2 = xp * sp.sinh(xp) - 2 * sp.cosh(xp) + 2
g3 = 2 * xp * sp.cosh(2 * xp) - 3 * sp.sinh(2 * xp) + 4 * xp
check("Q6 g1' = tanh^2 x", sp.simplify(sp.diff(g1, xp) - sp.tanh(xp) ** 2) == 0)
check("Q6 g2' = x cosh x - sinh x = cosh x * g1", sp.simplify(sp.diff(g2, xp) - sp.cosh(xp) * g1) == 0)
check("Q6 g3' = 2 g2(2x)", sp.simplify(sp.diff(g3, xp) - 2 * g2.subs(xp, 2 * xp)) == 0)
check("Q6 g1(0)=g2(0)=g3(0)=0", all(sp.limit(g, xp, 0) == 0 for g in (g1, g2, g3)))
fx = xp * sp.cosh(xp) ** sp.Rational(1, 3) / sp.sinh(xp)
lhs = sp.diff(sp.log(fx), xp)
check("Q6 f'/f = -g3 / (6x sinh x cosh x)",
      sp.simplify(sp.expand_trig(lhs + g3 / (6 * xp * sp.sinh(xp) * sp.cosh(xp))).rewrite(sp.exp)) == 0)
fl = sp.lambdify(xp, fx, "mpmath")
check("Q6 f -> 1 as x -> 0+, f -> 0 as x -> oo", abs(fl(mp.mpf("1e-8")) - 1) < 1e-12 and fl(200) < 1e-30)
ser = sp.series(fx, xp, 0, 7).removeO()
check("Q6 f = 1 - x^4/45 + O(x^6) near 0 (very flat start)", sp.simplify(ser.coeff(xp, 2)) == 0 and sp.simplify(ser.coeff(xp, 4)) == sp.Rational(-1, 45))
grid = np.linspace(0.01, 20, 4000)
vals = [float(fl(g)) for g in grid]
check("Q6 f strictly decreasing on (0, 20] numerically", all(b < a_ for a_, b in zip(vals, vals[1:])))

# ---------------------------------------------------------------- Q7 integrals
for k in (0, 1, 2, 3, 0.5, 5):
    I1 = integrate.quad(lambda s: (2 - 2 * s + s * s) ** k / s ** (k + 1), 1, 2)[0]
    I2 = integrate.quad(lambda s: (1 + s * s) ** k / (1 + s) ** (k + 1), 0, 1)[0]
    I3 = integrate.quad(lambda th: 1 / (math.sqrt(2) * math.cos(th) * math.cos(math.pi / 4 - th)) ** (k + 1), 0, math.pi / 4)[0]
    I4 = 2 * integrate.quad(lambda th: 1 / (math.sqrt(2) * math.cos(th) * math.cos(math.pi / 4 - th)) ** (k + 1), 0, math.pi / 8)[0]
    I5 = 2 * integrate.quad(lambda s: (1 + s * s) ** k / (1 + s) ** (k + 1), 0, math.sqrt(2) - 1)[0]
    L = integrate.quad(lambda s: ((2 - 2 * s * s + s**4) / s**2) ** k / s, 1, math.sqrt(2))[0]
    R = integrate.quad(lambda s: ((2 - 2 * s + s * s) / s) ** k / s, 1, math.sqrt(2))[0]
    check(f"Q7 k={k}: all forms of I agree and both final integrals = I/2",
          max(abs(I1 - I2), abs(I1 - I3), abs(I1 - I4), abs(I1 - I5), abs(L - I1 / 2), abs(R - I1 / 2)) < 1e-9)
th = sp.symbols("theta")
check("Q7 1 + tan(th) = sqrt2 cos(pi/4 - th)/cos(th)",
      sp.simplify(1 + sp.tan(th) - sp.sqrt(2) * sp.cos(sp.pi / 4 - th) / sp.cos(th)) == 0)
check("Q7 tan(pi/8) = sqrt2 - 1", sp.simplify(sp.tan(sp.pi / 8) - (sp.sqrt(2) - 1)) == 0)

# ---------------------------------------------------------------- Q8 population matrix
M = sp.Matrix([[sp.Rational(1, 4), sp.Rational(3, 4)], [-sp.Rational(1, 2), sp.Rational(3, 2)]])
ev = M.eigenvects()
evs = {e[0]: e[2][0] for e in ev}
check("Q8 eigenvalues 1 and 3/4", set(evs) == {1, sp.Rational(3, 4)})
check("Q8 eigenvector (1,1) for 1 and (3,2) for 3/4 (ratios x = 1, y = 3/2)",
      sp.simplify(evs[1][0] / evs[1][1]) == 1 and sp.simplify(evs[sp.Rational(3, 4)][0] / evs[sp.Rational(3, 4)][1]) == sp.Rational(3, 2))
A0, B0, n = sp.symbols("a b n")
alpha = 3 * B0 - 2 * A0
beta = 2 * (A0 - B0)
check("Q8 (a,b) = (3b-2a)(1,1) + 2(a-b)(3/2,1)",
      sp.simplify(alpha * sp.Matrix([1, 1]) + beta * sp.Matrix([sp.Rational(3, 2), 1]) - sp.Matrix([A0, B0])) == sp.zeros(2, 1))
ok = True
for nn in range(0, 12):
    vec = (M**nn) * sp.Matrix([A0, B0])
    pred = alpha * sp.Matrix([1, 1]) + beta * sp.Rational(3, 4) ** nn * sp.Matrix([sp.Rational(3, 2), 1])
    ok &= sp.simplify(vec - pred) == sp.zeros(2, 1)
check("Q8 M^n (a,b) = (3b-2a)(1,1) + 2(a-b)(3/4)^n(3/2,1) for n = 0..11", ok)
# region simulation
ok = True
for _ in range(2000):
    av, bv = random.uniform(0.01, 10), random.uniform(0.01, 10)
    Av, Bv = av, bv
    extinct_at = None
    for yr in range(1, 400):
        Av, Bv = 0.25 * Av + 0.75 * Bv, 1.5 * Bv - 0.5 * Av
        if Bv <= 0:
            extinct_at = yr
            break
    if 3 * bv > 2 * av:
        ok &= extinct_at is None and abs(Bv - (3 * bv - 2 * av)) < 1e-6 and abs(Av - (3 * bv - 2 * av)) < 1e-6
    elif 3 * bv < 2 * av - 1e-9:
        ok &= extinct_at is not None
check("Q8 simulation: 3b>2a -> equilibrium (3b-2a, 3b-2a); 3b<2a -> extinct in finite time", ok)
Av, Bv = 3.0, 2.0
traj = []
for yr in range(60):
    Av, Bv = 0.25 * Av + 0.75 * Bv, 1.5 * Bv - 0.5 * Av
    traj.append(Bv)
check("Q8 on 3b = 2a (a=3, b=2): B_t = (2/3)(3/4)^t... positive, -> 0",
      all(bb_ > 0 for bb_ in traj) and traj[-1] < 1e-6 and abs(traj[0] - 2 * (3 - 2) * 0.75) < 1e-12)

# ---------------------------------------------------------------- Q9 subgroup covers
# exhaustive check for small groups given by Cayley tables (cyclic groups C_n and C_2 x C_2, S_3)
def subgroups_cyclic(nn):
    return [set(range(0, nn, d)) for d in range(1, nn + 1) if nn % d == 0]


ok = True
for nn in range(1, 25):
    subs = subgroups_cyclic(nn)
    for H1, H2 in itertools.product(subs, repeat=2):
        if H1 | H2 == set(range(nn)):
            ok &= H1 == set(range(nn)) or H2 == set(range(nn))
check("Q9 cyclic groups of order <= 24: two subgroups cover only if one is the whole group", ok)
V4 = {(0, 0), (0, 1), (1, 0), (1, 1)}
H1, H2, H3 = {(0, 0), (1, 0)}, {(0, 0), (0, 1)}, {(0, 0), (1, 1)}
closed_sub = lambda H: all(((p[0] + q[0]) % 2, (p[1] + q[1]) % 2) in H for p in H for q in H)
check("Q9 Klein four-group is the union of its three proper subgroups",
      H1 | H2 | H3 == V4 and all(closed_sub(H) and H != V4 for H in (H1, H2, H3)))

# ---------------------------------------------------------------- Q10 paraboloid
ok = True
for _ in range(300):
    avec = np.random.default_rng(random.randrange(10**6)).normal(size=3)
    aa = np.linalg.norm(avec)
    # random point on S: choose a direction d, then r along d with a.r + a r = a^2: r = a^2/(a.d + a) (d unit)
    d = np.random.default_rng(random.randrange(10**6)).normal(size=3)
    d /= np.linalg.norm(d)
    if aa + avec @ d < 1e-3:
        continue
    pvec = aa**2 / (avec @ d + aa) * d
    pp = np.linalg.norm(pvec)
    ok &= abs(avec @ pvec + aa * pp - aa**2) < 1e-8 * (1 + aa**2)
    # equidistance from O and plane r.a = a^2
    ok &= abs(pp - abs(aa**2 - avec @ pvec) / aa) < 1e-8 * (1 + pp)
    if 2 * aa * pp - aa**2 < 1e-6:
        continue
    qvec = -aa**2 * pvec / (2 * aa * pp - aa**2)
    ok &= abs(avec @ qvec + aa * np.linalg.norm(qvec) - aa**2) < 1e-7 * (1 + aa**2 + np.linalg.norm(qvec) * aa)
    for sgn in (1, -1):
        tvec = sgn * np.cross(avec, pvec) / math.sqrt(2 * aa * pp - aa**2)
        ok &= abs(avec @ tvec + aa * np.linalg.norm(tvec) - aa**2) < 1e-7 * (1 + aa**2)
        ok &= abs(np.linalg.norm(tvec) - aa) < 1e-7 * (1 + aa)
    tvec = np.cross(avec, pvec) / math.sqrt(2 * aa * pp - aa**2)
    area = 0.5 * np.linalg.norm(np.cross(qvec - pvec, tvec - pvec))
    ok &= abs(area - aa * pp**2 / (2 * pp - aa)) < 1e-6 * (1 + area)
check("Q10 random points: S is the focus-directrix locus; Q = -a^2 p/(2ap - a^2); |OT| = a; area PQT = a p^2/(2p-a)", ok)
check("Q10 |a x p|^2 = a^3(2p - a) on S (symbolic)",
      sp.expand((lambda A_, P_, AP: A_**2 * P_**2 - AP**2)(sp.Symbol("A"), sp.Symbol("P"), sp.Symbol("A")**2 - sp.Symbol("A") * sp.Symbol("P"))
                - sp.Symbol("A")**3 * (2 * sp.Symbol("P") - sp.Symbol("A"))) == 0)

# ---------------------------------------------------------------- Q11 string winding round a post
aP, L, thf = sp.symbols("a L theta", positive=True)
tt = sp.symbols("t")
thv = sp.Function("th")(tt)
r = sp.Matrix([aP * sp.cos(thv) - (L - aP * thv) * sp.sin(thv), aP * sp.sin(thv) + (L - aP * thv) * sp.cos(thv)])
vel = sp.simplify(r.diff(tt))
check("Q11 velocity = -(L - a th) th' (cos th, sin th)",
      sp.simplify(vel - (-(L - aP * thv) * thv.diff(tt)) * sp.Matrix([sp.cos(thv), sp.sin(thv)])) == sp.zeros(2, 1))
check("Q11 velocity perpendicular to string direction (-sin, cos)",
      sp.simplify(vel.dot(sp.Matrix([-sp.sin(thv), sp.cos(thv)]))) == 0)
# numeric: speed is constant v (tension does no work), so time = (path length)/v; path length from the
# position formula by numerical differentiation, independent of the speed formula
av_, Lv, vv = 0.3, 2.0, 1.7
pos = lambda th_: np.array([av_ * math.cos(th_) - (Lv - av_ * th_) * math.sin(th_),
                            av_ * math.sin(th_) + (Lv - av_ * th_) * math.cos(th_)])
dpos = lambda th_, h=1e-6: np.linalg.norm((pos(th_ + h) - pos(th_ - h)) / (2 * h))
path = integrate.quad(dpos, 0, Lv / av_, limit=200)[0]
check("Q11 numeric hit time = (path length)/v = L^2/(2av)", abs(path / vv - Lv**2 / (2 * av_ * vv)) < 1e-6)

# ---------------------------------------------------------------- Q12 string through a hole
gv, lv, dv = 9.8, 2.0, 0.7
sol = integrate.solve_ivp(lambda s, y: [y[1], gv * y[0] / lv], [0, 10], [lv - dv, 0.0],
                          events=lambda s, y: y[0] - lv, rtol=1e-12, atol=1e-12)
T12 = math.sqrt(lv / gv) * math.acosh(lv / (lv - dv))
check("Q12 numeric time to reach hole = sqrt(l/g) arcosh(l/(l-d))", abs(sol.t_events[0][0] - T12) < 1e-7)
check("Q12 arcosh form = ln[(l + sqrt(2ld - d^2))/(l-d)]",
      abs(T12 - math.sqrt(lv / gv) * math.log((lv + math.sqrt(2 * lv * dv - dv * dv)) / (lv - dv))) < 1e-12)

# ---------------------------------------------------------------- Q13 books
def max_books(P, Q, W, mu):
    return math.floor(2 * min(P, mu * Q) / W + 1e-12)


def feasible(N, P, Q, W, mu):
    # hands: vertical force F = NW/2 each; need F <= P and F <= mu*H with H <= Q; interior interface k needs |kW - NW/2| <= mu*H
    H = Q
    F = N * W / 2
    if F > P + 1e-12 or F > mu * H + 1e-12:
        return False
    return all(abs(k * W - N * W / 2) <= mu * H + 1e-12 for k in range(1, N))


ok = True
for _ in range(500):
    P, Q, W, mu = random.uniform(1, 50), random.uniform(1, 50), random.uniform(0.5, 5), random.uniform(0.05, 1.5)
    Nmax = max(Nn for Nn in range(0, 400) if feasible(Nn, P, Q, W, mu)) if feasible(0, P, Q, W, mu) else 0
    ok &= Nmax == max_books(P, Q, W, mu)
check("Q13 brute force over interfaces: N_max = floor(2 min(P, mu Q)/W)", ok)

# ---------------------------------------------------------------- Q14 rod on rotating axle
Mv, mv, lv, alv, gv = 3.0, 1.2, 0.8, 0.6, 9.81
w2 = (Mv - mv) / (Mv + mv) * gv / (lv * math.cos(alv))
torque = (-Mv * gv * lv * math.sin(alv) + Mv * w2 * lv**2 * math.sin(alv) * math.cos(alv)
          + mv * gv * lv * math.sin(alv) + mv * w2 * lv**2 * math.sin(alv) * math.cos(alv))
check("Q14 torque about axle vanishes for omega^2 = (M-m)g/((M+m) l cos a)", abs(torque) < 1e-12)
Rx = (Mv - mv) * w2 * lv * math.sin(alv)
Ry = (Mv + mv) * gv
check("Q14 reaction angle with downward vertical: tan = ((M-m)/(M+m))^2 tan a",
      abs(Rx / Ry - ((Mv - mv) / (Mv + mv)) ** 2 * math.tan(alv)) < 1e-12)
# independent: full rigid-body momentum/angular momentum computation in the inertial frame
Om = np.array([0, 0, math.sqrt(w2)])        # vertical axis z
pos_M = np.array([lv * math.sin(alv), 0, -lv * math.cos(alv)])
pos_m = -pos_M
acc = lambda r_: np.cross(Om, np.cross(Om, r_))
Ftot = Mv * acc(pos_M) + mv * acc(pos_m) - np.array([0, 0, -(Mv + mv) * gv])  # axle force on rod
Ldot = np.cross(pos_M, Mv * acc(pos_M)) + np.cross(pos_m, mv * acc(pos_m))
tau_g = np.cross(pos_M, [0, 0, -Mv * gv]) + np.cross(pos_m, [0, 0, -mv * gv])
check("Q14 inertial frame: gravity torque about axle (y) equals dL/dt about axle",
      abs(Ldot[1] - tau_g[1]) < 1e-9)
check("Q14 inertial frame: force on axle direction matches", abs(abs(Ftot[0]) / abs(Ftot[2]) - Rx / Ry) < 1e-12)

# ---------------------------------------------------------------- Q15 marks distributions
def dist(mm, papers):
    counts = {}
    for combo in itertools.product(range(mm + 1), repeat=papers):
        s = sum(combo)
        counts[s] = counts.get(s, 0) + 1
    return {s: Fraction(c, (mm + 1) ** papers) for s, c in counts.items()}


ok2 = ok3 = okprint = True
for mm in range(1, 9):
    d2 = dist(mm, 2)
    for nn in range(0, 2 * mm + 1):
        pred = Fraction(nn + 1, (mm + 1) ** 2) if nn <= mm else Fraction(2 * mm - nn + 1, (mm + 1) ** 2)
        ok2 &= d2[nn] == pred
    d3 = dist(mm, 3)
    for nn in range(0, 3 * mm + 1):
        if nn <= mm:
            pred = Fraction((nn + 1) * (nn + 2), 2 * (mm + 1) ** 3)
        elif nn <= 2 * mm:
            pred = Fraction(6 * mm * nn - 3 * mm**2 - 2 * nn**2 + 3 * mm + 2, 2 * (mm + 1) ** 3)
        else:
            pred = Fraction((3 * mm - nn + 1) * (3 * mm - nn + 2), 2 * (mm + 1) ** 3)
        ok3 &= d3[nn] == pred
    # the formula as transcribed (-4m^2 over 2(m+1)^2) is wrong
    nn = mm + 1
    okprint &= d3[nn] != Fraction(6 * mm * nn - 4 * mm**2 - 2 * nn**2 + 3 * mm + 2, 2 * (mm + 1) ** 2)
check("Q15 two papers: (n+1)/(m+1)^2 and (2m-n+1)/(m+1)^2, exhaustive m=1..8", ok2)
check("Q15 three papers: all three ranges, exhaustive m=1..8 (coefficient -3m^2, denominator 2(m+1)^3)", ok3)
check("Q15 transcribed formula with -4m^2 and 2(m+1)^2 does NOT match (erratum confirmed)", okprint)

# ---------------------------------------------------------------- Q16 random quadratic (cross-check with Siklos P75)
p_real = 2 * stats.norm.sf(1)
p_both = (stats.norm.cdf(2.6) - stats.norm.cdf(1))     # -13/5 < B <= -1
p_i = p_both / p_real
E_ii = 4 * stats.norm.pdf(1) / p_real
check("Q16 P(real roots) = 2(1 - Phi(1)) = 0.317", round(p_real, 3) == 0.317)
check("Q16(i) P(both > 1/5 | real) = (Phi(2.6) - Phi(1))/(2(1-Phi(1))) = 0.485", round(p_i, 3) == 0.485)
check("Q16(ii) E(|X1+X2| | real) = 4 phi(1)/(2(1-Phi(1))) = 3.05", round(E_ii, 2) == 3.05)
rng = np.random.default_rng(88)
Bs = rng.standard_normal(4_000_000)
real = np.abs(Bs) >= 1
Br = Bs[real]
x1 = -Br + np.sqrt(Br**2 - 1)
x2 = -Br - np.sqrt(Br**2 - 1)
mc_i = np.mean((x1 > 0.2) & (x2 > 0.2))
mc_ii = np.mean(np.abs(x1 + x2))
check("Q16 Monte Carlo (4e6 draws) agrees: P(real), (i), (ii)",
      abs(real.mean() - p_real) < 2e-3 and abs(mc_i - p_i) < 4e-3 and abs(mc_ii - E_ii) < 1e-2)

print()
if FAILS:
    print(f"{len(FAILS)} check(s) FAILED")
    sys.exit(1)
print("all checks passed")
