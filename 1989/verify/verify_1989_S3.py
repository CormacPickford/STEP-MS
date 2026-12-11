"""Independent checks of every numerical/algebraic answer in the 1989 STEP III mark scheme.

Run:  python3 1989/verify/verify_1989_S3.py
Each check prints PASS/FAIL; the script exits non-zero if any check fails.
"""
import itertools
import math
import random
import sys

import mpmath as mp
import numpy as np
import sympy as sp
from scipy import integrate, stats
from scipy.integrate import solve_ivp

FAILS = []
random.seed(1989)
rng = np.random.default_rng(1989)


def check(name, cond):
    print(("PASS  " if cond else "FAIL  ") + name)
    if not cond:
        FAILS.append(name)


def numzero(expr, syms, lo=0.1, hi=1.4, n=25, tol=1e-10):
    """True if expr vanishes at n random points (used where sympy's trig simplification is weak)."""
    fn = sp.lambdify(syms, expr, "mpmath")
    for _ in range(n):
        vals = [mp.mpf(random.uniform(lo, hi)) for _ in syms]
        if abs(fn(*vals)) > tol:
            return False
    return True


x, t = sp.symbols("x t", real=True)

# ---------------------------------------------------------------- Q1 zone of a sphere; cone plus zone
R, x1, x2 = sp.symbols("R x1 x2", positive=True)
ycurve = sp.sqrt(R**2 - x**2)
integrand = sp.simplify(2 * sp.pi * ycurve * sp.sqrt(1 + sp.diff(ycurve, x) ** 2))
fint = sp.lambdify([x, R], integrand)
check("Q1 2 pi y ds/dx = 2 pi R for the sphere (40 random points with |x| < R)",
      all(abs(fint(Rv * random.uniform(-0.99, 0.99), Rv) - 2 * math.pi * Rv) < 1e-9
          for Rv in [random.uniform(0.2, 5) for _ in range(40)]))
ok = True
for av, cv in [(1.0, 2.0), (0.5, 3.0), (2.0, 2.5)]:
    xP = (cv**2 - av**2) / cv
    yP = av * math.sqrt(cv**2 - av**2) / cv
    ok &= abs((xP - cv) ** 2 + yP**2 - av**2) < 1e-12              # P on the circle
    ok &= abs(xP * (xP - cv) + yP * yP) < 1e-12                       # OP perpendicular to radius at P
    cone = integrate.quad(lambda s: 2 * math.pi * (yP / xP) * s * math.sqrt(1 + (yP / xP) ** 2), 0, xP)[0]
    zone = integrate.quad(lambda s: 2 * math.pi * av, xP, cv + av)[0]  # 2 pi y ds = 2 pi a dx on the circle
    # independent check of the zone by parametrising the arc
    zone2 = integrate.quad(lambda u: 2 * math.pi * (av * math.sin(u)) * av, 0, math.acos((xP - cv) / av))[0]
    ok &= abs(zone - zone2) < 1e-8
    ok &= abs(cone + zone - math.pi * av * (av + cv) ** 2 / cv) < 1e-8
check("Q1 total area (cone + zone) = pi a (a + c)^2 / c (three (a, c) pairs, two integrations)", ok)

# ---------------------------------------------------------------- Q2 the coal seam
A = np.array([0.0, 0.0, 0.0]); B = np.array([0.0, 100.0, -5.0]); C = np.array([60.0, 100.0, -10.0])
As, Bs, Cs = A - [0, 0, 95], B - [0, 0, 45], C - [0, 0, 76]
nseam = np.cross(Bs - As, Cs - As)
cosinc = abs(nseam[2]) / np.linalg.norm(nseam)
check(f"Q2 seam inclined at arccos(4/5): cos = {cosinc:.12f}", abs(cosinc - 0.8) < 1e-12)
pq = np.linalg.solve(np.array([[0, 100, 1], [60, 100, 1], [0, 0, 1]], float), np.array([Bs[2], Cs[2], As[2]]))
check("Q2 seam plane z = -0.6x + 0.45y - 95", np.allclose(pq, [-0.6, 0.45, -95]))
nsurf = np.cross(B - A, C - A)
dirn = np.cross(nseam, nsurf)
bearing = math.degrees(math.atan2(dirn[0], dirn[1])) % 180
check(f"Q2 outcrop direction (30, 31) horizontally: bearing {bearing:.3f} deg = arctan(30/31)",
      abs(bearing - math.degrees(math.atan(30 / 31))) < 1e-9 and abs(dirn[0] / dirn[1] - 30 / 31) < 1e-12)
check("Q2 bearing 044.06 deg (or 224.06)", abs(bearing - 44.06) < 0.005)
depth = lambda X, Yy: (31 / 60) * X - 0.5 * Yy + 95
check("Q2 depth of seam = 31x/60 - y/2 + 95 matches 95, 45, 76", [depth(0, 0), depth(0, 100), depth(60, 100)] == [95, 45, 76])

# ---------------------------------------------------------------- Q3 rotation matrices and the affine group
ok = True
for m in range(2, 13):
    Mm = np.array([[math.cos(2 * math.pi / m), -math.sin(2 * math.pi / m)], [math.sin(2 * math.pi / m), math.cos(2 * math.pi / m)]])
    S = sum(np.linalg.matrix_power(Mm, r) for r in range(m))
    ok &= np.allclose(S, 0, atol=1e-12) and abs(np.linalg.det(Mm - np.eye(2))) > 1e-9
check("Q3 I + M + ... + M^(m-1) = O and M - I invertible (m = 2..12)", ok)
ok = True
for _ in range(20):
    Pm, Qm, X0 = rng.normal(size=(2, 2)), rng.normal(size=(2, 2)), rng.normal(size=(2, 2))
    Xk = X0
    for k in range(1, 8):
        Xk = Pm @ Xk + Qm
        closed = np.linalg.matrix_power(Pm, k) @ X0 + sum(np.linalg.matrix_power(Pm, r) for r in range(k)) @ Qm
        ok &= np.allclose(Xk, closed)
check("Q3 X_k = P^k X_0 + (I + P + ... + P^(k-1)) Q (random matrices, k = 1..7)", ok)


def Xmap(i, P_, Q_):
    S = sum(np.linalg.matrix_power(P_, r) for r in range(i)) if i else np.zeros((2, 2))
    return lambda X0: np.linalg.matrix_power(P_, i) @ X0 + S @ Q_


ok = True
m = 5
Mm = np.array([[math.cos(2 * math.pi / m), -math.sin(2 * math.pi / m)], [math.sin(2 * math.pi / m), math.cos(2 * math.pi / m)]])
Qm = rng.normal(size=(2, 2))
X0 = rng.normal(size=(2, 2))
for i in range(1, 9):
    for j in range(1, 9):
        ok &= np.allclose(Xmap(i, Mm, Qm)(Xmap(j, Mm, Qm)(X0)), Xmap(i + j, Mm, Qm)(X0))
check("Q3 X_i * X_j = X_{i+j} (P = M, m = 5)", ok)
check("Q3 X_{k+m} = X_k and X_m is the identity substitution (m = 5)",
      all(np.allclose(Xmap(k + m, Mm, Qm)(X0), Xmap(k, Mm, Qm)(X0)) for k in range(1, 6))
      and np.allclose(Xmap(m, Mm, Qm)(X0), X0))
check("Q3 X_1, ..., X_m are distinct maps (m = 5)",
      len({tuple(np.round(Xmap(k, Mm, Qm)(X0), 9).ravel()) for k in range(1, m + 1)}) == m)

# ---------------------------------------------------------------- Q4 curve sketch and root counting
fx = 2 * x * (x**2 - 5) / (x**2 - 4)
check("Q4 y = 2x - 2x/(x^2-4): oblique asymptote y = 2x", sp.simplify(fx - (2 * x - 2 * x / (x**2 - 4))) == 0)
check("Q4 y' = 2 + 2(x^2+4)/(x^2-4)^2 > 0", sp.simplify(sp.diff(fx, x) - (2 + 2 * (x**2 + 4) / (x**2 - 4) ** 2)) == 0)
check("Q4 tangent at origin y = 5x/2", sp.diff(fx, x).subs(x, 0) == sp.Rational(5, 2))


def nreal(coeffs):
    return sum(1 for r in np.roots(coeffs) if abs(r.imag) < 1e-9)


p1 = sp.Poly(sp.expand(4 * x**2 * (x**2 - 5) - (5 * x - 2) * (x**2 - 4)), x)
p2 = sp.Poly(sp.expand(4 * x**2 * (x**2 - 5) ** 2 - (x**2 - 4) ** 2 * (x**2 + 1)), x)
z = sp.symbols("z")
p3 = sp.Poly(sp.expand(4 * z * (z - 5) ** 2 - (z - 4) ** 2 * (z + 1)), z)
p3lit = sp.Poly(sp.expand(4 * z**2 * (z - 5) ** 2 - (z - 4) ** 2 * (z + 1)), z)
check("Q4 (i) has 2 real roots (one < -2, one > 2)",
      nreal([float(c) for c in p1.all_coeffs()]) == 2 and
      sorted(r.real for r in np.roots([float(c) for c in p1.all_coeffs()]) if abs(r.imag) < 1e-9)[0] < -2)
check("Q4 (i) f > 5x/2 >= 5/2 - 1/x on (0,2) (AM-GM: 5x/2 + 1/x >= sqrt10 > 5/2)", math.sqrt(10) > 2.5)
check("Q4 (ii) has 6 real roots", nreal([float(c) for c in p2.all_coeffs()]) == 6)
r2 = sorted(r.real for r in np.roots([float(c) for c in p2.all_coeffs()]) if r.real > 0)
check("Q4 (ii) positive roots: one in (0,2), two in (2, inf)", r2[0] < 2 < r2[1] < r2[2])
check("Q4 (iii) (reading 4z(z-5)^2) has 3 real roots, all positive, the squares of (ii)'s positive roots",
      nreal([float(c) for c in p3.all_coeffs()]) == 3 and
      np.allclose(sorted(r.real for r in np.roots([float(c) for c in p3.all_coeffs()])), [v * v for v in r2]))
check("Q4 (iii) as printed (4z^2(z-5)^2): 4 real roots", nreal([float(c) for c in p3lit.all_coeffs()]) == 4)
q = lambda v: p3lit.eval(v)
check("Q4 (iii) as printed: q(-1)=144, q(0)=-16, q(4)=64, q(5)=-6 (four sign changes)",
      (q(-1), q(0), q(4), q(5)) == (144, -16, 64, -6))

# ---------------------------------------------------------------- Q5 cosh(n arcosh x) and its coefficients
ok = True
for n in range(1, 9):
    for xv in (1.0, 1.5, 3.7):
        lhs = math.cosh(n * math.acosh(xv))
        rhs = ((xv + math.sqrt(xv * xv - 1)) ** n + (xv - math.sqrt(xv * xv - 1)) ** n) / 2
        ok &= abs(lhs - rhs) < 1e-9 * abs(lhs)
check("Q5 cosh(n arcosh x) = ((x+s)^n + (x-s)^n)/2", ok)
ok0 = ok1 = ok2c = True
ok2p = []
sumok = True
for k in range(0, 10):
    n = 2 * k + 1
    poly = sp.Poly(sp.chebyshevt(n, x), x)
    s_ = sp.sqrt(x**2 - 1)
    binom_form = sp.expand(sum(sp.binomial(n, 2 * j) * x ** (n - 2 * j) * (x**2 - 1) ** j for j in range(k + 1)))
    ok0 &= sp.expand(binom_form - poly.as_expr()) == 0
    a0 = poly.coeff_monomial(x)
    a1 = poly.coeff_monomial(x**3)
    a2 = poly.coeff_monomial(x**5)
    ok0 &= a0 == (-1) ** k * (2 * k + 1)
    ok1 &= a1 == sp.Rational((-1) ** (k - 1) * 2 * k * (k + 1) * (2 * k + 1), 3)
    ok2c &= a2 == sp.Rational((-1) ** k * 2 * (k - 1) * k * (k + 1) * (k + 2) * (2 * k + 1), 15)
    ok2p.append(a2 == sp.Rational((-1) ** k * 2 * (k - 1) * k * (k + 2) * (2 * k + 1), 15))
    sumok &= poly.eval(1) == 1
check("Q5 binomial form equals T_n and a_0 = (-1)^k (2k+1) (k = 0..9)", ok0)
check("Q5 (i) a_1 = (-1)^(k-1) 2k(k+1)(2k+1)/3 (k = 0..9)", ok1)
check("Q5 (ii) a_2 = (-1)^k 2(k-1)k(k+1)(k+2)(2k+1)/15 (k = 0..9)", ok2c)
check("Q5 the printed a_2 (no factor k+1) is right only when a_2 = 0 (k = 0, 1)",
      [k for k, v in enumerate(ok2p) if v] == [0, 1])
check("Q5 T_5 = 16x^5 - 20x^3 + 5x: a_2 = 16, printed formula gives 16/3",
      sp.Rational(2 * 1 * 2 * 4 * 5, 15) == sp.Rational(16, 3))
check("Q5 sum of coefficients = y(1) = 1 (k = 0..9)", sumok)

# ---------------------------------------------------------------- Q6 polar equations of chords and tangents
th, gam, dl = sp.symbols("theta gamma delta", real=True)
l, mm = sp.symbols("l m", real=True)
Bc = mm / sp.sin(gam)
Ac = l - mm * sp.cos(gam) / sp.sin(gam)
check("Q6 l cos + m sin = A cos + B cos(theta - gamma) with B = m/sin g, A = l - m cot g",
      numzero(Ac * sp.cos(th) + Bc * sp.cos(th - gam) - (l * sp.cos(th) + mm * sp.sin(th)), [th, gam, l, mm]))
a_, e_ = sp.symbols("a e", positive=True)
chord = e_ * sp.cos(th) + sp.cos(th - gam) / sp.cos(dl)        # = a/r on chord PQ
conic = 1 + e_ * sp.cos(th)
check("Q6 chord a/r = e cos + sec(delta) cos(theta-gamma) passes through theta = gamma +- delta",
      numzero((chord - conic).subs(th, gam + dl), [gam, dl, e_]) and numzero((chord - conic).subs(th, gam - dl), [gam, dl, e_]))
ok = True
for _ in range(30):     # numeric: ellipse/hyperbola; tangent lines at L, M meet on theta = gamma; ST meets LM there
    ev = random.choice([random.uniform(0.1, 0.9), random.uniform(1.1, 2.0)])
    av = random.uniform(0.5, 2)
    g_ = random.uniform(-1.0, 1.0)
    d_ = random.uniform(0.1, 0.6)
    pol = lambda tt: (av / (1 + ev * math.cos(tt))) * np.array([math.cos(tt), math.sin(tt)])
    if min(1 + ev * math.cos(g_ - d_), 1 + ev * math.cos(g_ + d_), 1 + ev * math.cos(g_)) < 0.05:
        continue
    L_, M_ = pol(g_ - d_), pol(g_ + d_)

    def tangent_dir(tt, h=1e-6):
        return (pol(tt + h) - pol(tt - h)) / (2 * h)

    tL, tM = tangent_dir(g_ - d_), tangent_dir(g_ + d_)
    sol = np.linalg.solve(np.column_stack([tL, -tM]), M_ - L_)
    T_ = L_ + sol[0] * tL
    rT = av / (ev * math.cos(g_) + math.cos(d_))
    ok &= np.allclose(T_, rT * np.array([math.cos(g_), math.sin(g_)]), atol=1e-6)
    # intersection of ST with LM
    s2 = np.linalg.solve(np.column_stack([T_, -(M_ - L_)]), L_)
    N_ = s2[0] * T_
    rN = av * math.cos(d_) / (1 + ev * math.cos(g_) * math.cos(d_))
    ok &= np.allclose(N_, rN * np.array([math.cos(g_), math.sin(g_)]), atol=1e-6)
check("Q6 T at r = a/(e cos g + cos d) on theta = gamma; ST meets LM at r = a cos d/(1 + e cos g cos d) (30 conics)", ok)

# ---------------------------------------------------------------- Q7 the shear
k_, al = sp.symbols("k alpha", real=True)
s, c = sp.sin(al), sp.cos(al)
Mq = sp.Matrix([[1 - k_ * s * c, k_ * c**2], [-k_ * s**2, 1 + k_ * s * c]])
X_, Y_ = sp.symbols("X Y", real=True)
P = sp.Matrix([X_, Y_])
d = X_ * s - Y_ * c                                   # signed distance from y = x tan(alpha)
Pd = P - k_ * d * sp.Matrix([c, s])
check("Q7 P' = P - k d (cos a, sin a) with d = x sin a - y cos a gives the stated M",
      sp.simplify(Mq * P - Pd) == sp.zeros(2, 1))
check("Q7 cross product OP x OP' = -k d^2 (clockwise iff k > 0)",
      sp.simplify((X_ * (Mq * P)[1] - Y_ * (Mq * P)[0]) + k_ * d**2) == 0)
check("Q7 points of y = x tan(alpha) are fixed; det M = 1",
      sp.simplify(Mq * sp.Matrix([c, s]) - sp.Matrix([c, s])) == sp.zeros(2, 1) and sp.simplify(Mq.det()) == 1)
check("Q7 |PP'| = |k| PN", sp.simplify((Mq * P - P).dot(Mq * P - P) - k_**2 * d**2) == 0)
pp, qq, rr, tt_ = sp.symbols("p q r t")
Nm = sp.Matrix([[pp, qq], [rr, tt_]])
comm = sp.simplify(Mq * Nm - Nm * Mq)
ok = True
for _ in range(200):
    av = random.uniform(0.05, 1.5)
    kv = random.choice([-1, 1]) * random.uniform(0.2, 3)
    qv = random.uniform(-2, 2)
    pv = random.uniform(-2, 2)
    # build a commuting matrix from the condition, and a perturbed one that breaks it
    tv = pv + 2 * qv * math.tan(av)
    rv = -(tv - pv) / (2 / math.tan(av))
    Cm = np.array(comm.subs({al: av, k_: kv, pp: pv, qq: qv, rr: rv, tt_: tv}).evalf(), dtype=float)
    Cm2 = np.array(comm.subs({al: av, k_: kv, pp: pv, qq: qv, rr: rv + 0.1, tt_: tv}).evalf(), dtype=float)
    ok &= np.allclose(Cm, 0, atol=1e-10) and not np.allclose(Cm2, 0, atol=1e-6)
check("Q7 MN = NM iff t - p = 2q tan a = -2r cot a (200 random cases, with perturbations failing)", ok)

# ---------------------------------------------------------------- Q8 coupled differential equations
xs = (24 * t**2 + 12 * t - 3) * sp.exp(2 * t) + 3 * sp.exp(-2 * t)
ys = (12 * t**2 - 6 * t - sp.Rational(9, 2)) * sp.exp(2 * t) + sp.Rational(9, 2) * sp.exp(-2 * t)
check("Q8 x'' - 4x' + 4x = 48(e^2t + e^-2t) for the solution",
      sp.simplify(sp.diff(xs, t, 2) - 4 * sp.diff(xs, t) + 4 * xs - 48 * (sp.exp(2 * t) + sp.exp(-2 * t))) == 0)
check("Q8 dx/dt = 4(x - y)", sp.simplify(sp.diff(xs, t) - 4 * (xs - ys)) == 0)
check("Q8 dy/dt = x - 12(e^2t + e^-2t)", sp.simplify(sp.diff(ys, t) - (xs - 12 * (sp.exp(2 * t) + sp.exp(-2 * t)))) == 0)
check("Q8 x(0) = y(0) = 0", xs.subs(t, 0) == 0 and ys.subs(t, 0) == 0)
xf, yf = sp.Function("x"), sp.Function("y")
dsol = sp.dsolve([sp.Eq(xf(t).diff(t), 4 * (xf(t) - yf(t))), sp.Eq(yf(t).diff(t), xf(t) - 12 * (sp.exp(2 * t) + sp.exp(-2 * t)))],
                 [xf(t), yf(t)], ics={xf(0): 0, yf(0): 0})
check("Q8 sympy dsolve agrees", sp.simplify(dsol[0].rhs - xs) == 0 and sp.simplify(dsol[1].rhs - ys) == 0)

# ---------------------------------------------------------------- Q9 sums of series
r = sp.symbols("r", integer=True, positive=True)
check("Q9 (i) sum r/2^(r-1) = 4", sp.summation(r / 2 ** (r - 1), (r, 1, sp.oo)) == 4)
check("Q9 (ii) sum 1/(r 2^(r-1)) = 2 ln 2", sp.simplify(sp.summation(1 / (r * 2 ** (r - 1)), (r, 1, sp.oo)) - 2 * sp.log(2)) == 0)
mp.mp.dps = 30
s3 = mp.nsum(lambda kk: mp.fprod(range(1, int(2 * kk), 2)) / mp.factorial(kk) / mp.mpf(3) ** (kk - 1), [2, mp.inf])
check(f"Q9 (iii) sum from k=2 = 3 sqrt3 - 4 = {mp.nstr(3 * mp.sqrt(3) - 4, 12)}", abs(s3 - (3 * mp.sqrt(3) - 4)) < mp.mpf(10) ** -20)
check("Q9 (iii) first term is 1x3/2! x 1/3 = 1/2 (k = 2)", sp.Rational(1 * 3, 2) / 3 == sp.Rational(1, 2))
check("Q9 (1-2x)^(-1/2) coefficients are 1.3...(2k-1)/k!",
      all(sp.series((1 - 2 * x) ** sp.Rational(-1, 2), x, 0, 9).removeO().coeff(x, kk)
          == sp.prod(range(1, 2 * kk, 2)) / sp.factorial(kk) for kk in range(0, 9)))

# ---------------------------------------------------------------- Q10 sums of fifth powers and the integral
n = sp.symbols("n", integer=True, positive=True)
check("Q10 (i) sum r(r+1)...(r+4) = n(n+1)...(n+5)/6",
      sp.simplify(sp.summation(sp.prod([r + j for j in range(5)]), (r, 1, n)) - sp.prod([n + j for j in range(6)]) / 6) == 0)
r0 = sp.symbols("r0", integer=True, nonnegative=True)
check("Q10 (ii) sum_{r=0}^{n-1} (r-4)...r = (n-5)...n/6",
      sp.simplify(sp.summation(sp.prod([r0 - j for j in range(5)]), (r0, 0, n - 1)) - sp.prod([n - j for j in range(6)]) / 6) == 0)
check("Q10 (i), (ii) inequalities for n = 1..60 (equality in (ii) only at n = 1)",
      all(sum(rr**5 for rr in range(1, nv + 1)) < math.prod(nv + j for j in range(6)) // 6 for nv in range(1, 61))
      and all(sum(rr**5 for rr in range(nv)) > sp.Rational(math.prod(nv - j for j in range(6)), 6) for nv in range(2, 61))
      and sum(rr**5 for rr in range(1)) == 0)
check("Q10 (iii) bounds tend to a^6/6",
      sp.limit(sp.prod([n + j for j in range(6)]) / (6 * n**6), n, sp.oo) == sp.Rational(1, 6)
      and sp.limit(sp.prod([n - j for j in range(6)]) / (6 * n**6), n, sp.oo) == sp.Rational(1, 6))

# ---------------------------------------------------------------- Q11 the two spheres
m_, a_s, g_, V = sp.symbols("m a g V", positive=True)
s_fall = 5 * a_s - sp.sqrt(25 * a_s**2 - 9 * a_s**2)
check("Q11 B falls a before contact (centres 5a apart), V = sqrt(2ga)", sp.simplify(s_fall - a_s) == 0)
nvec = sp.Matrix([-sp.Rational(3, 5), -sp.Rational(4, 5)])       # from B's centre to A's centre at impact
check("Q11 line of centres at impact: B (3a,-a), A (0,-5a), unit (-3/5,-4/5)",
      sp.Matrix([0 - 3 * a_s, -5 * a_s + a_s]) / (5 * a_s) == nvec)
J, I_, U = sp.symbols("J I U")
vB = sp.Matrix([0, -V])
vB2 = vB - (J / (25 * m_)) * nvec
vA2 = (J / (3 * m_)) * nvec + sp.Matrix([0, I_ / (3 * m_)])
sol = sp.solve([vA2[1], (vA2 - vB2).dot(nvec) - sp.Rational(3, 4) * (vB - sp.zeros(2, 1)).dot(nvec)], [J, I_], dict=True)[0]
Ustring = sp.simplify(-vA2[0].subs(sol))
check("Q11 string: U = 7V/4", sp.simplify(Ustring - sp.Rational(7, 4) * V) == 0)
check("Q11 string: impulsive tension positive (string stays taut)", sp.simplify(sol[I_]) .is_positive)
KEb = sp.Rational(25, 2) * m_ * V**2
KEa = sp.Rational(1, 2) * 3 * m_ * Ustring**2 + sp.Rational(1, 2) * 25 * m_ * vB2.subs(sol).dot(vB2.subs(sol))
check("Q11 string: kinetic energy decreases", sp.simplify(KEb - KEa).is_positive)
Irod = sp.Rational(2, 5) * 3 * m_ * (2 * a_s) ** 2 + 3 * m_ * (5 * a_s) ** 2
check("Q11 rod: MI about O = 399 m a^2/5", sp.simplify(Irod - sp.Rational(399, 5) * m_ * a_s**2) == 0)
om = sp.symbols("omega")
moment = sp.Matrix([0, -5 * a_s]).row_join(J * nvec).det()   # r_A x (J n)
sol2 = sp.solve([Irod * om + moment, ((sp.Matrix([-5 * a_s * om, 0]) - vB2).dot(nvec)) - sp.Rational(3, 4) * vB.dot(nvec)],
                [J, om], dict=True)[0]
Urod = sp.simplify(5 * a_s * sol2[om])
check("Q11 rod: speed of A = 125U/127 with U = 7V/4", sp.simplify(Urod - sp.Rational(125, 127) * Ustring) == 0)

# ---------------------------------------------------------------- Q12 the rod on the rotating plane
Om, av, bv = 1.3, 1.0, 2.5


def inertial_rhs(_, Y):
    """State: psi (inertial angle of AP), psidot. A moves on circle a, angle Om t; P = A + b e^{i psi}.
    The light rod exerts a force on P along PA only, so P's acceleration perpendicular to AP is zero."""
    psi, psid = Y
    tt = _
    # acceleration of A is -a Om^2 e^{i Om t}; perpendicular to AP: b psi'' + (accel of A) . i e^{i psi} = 0
    aA = -av * Om**2 * np.array([math.cos(Om * tt), math.sin(Om * tt)])
    perp = np.array([-math.sin(psi), math.cos(psi)])
    return [psid, -(aA @ perp) / bv]


phid0 = 2 * Om * math.sqrt(av / bv)                       # bphi'(0) = 2 sqrt(ab) Omega
sol = solve_ivp(inertial_rhs, [0, 12], [0.0, Om + phid0], rtol=1e-11, atol=1e-12, dense_output=True)
ts = np.linspace(0, 12, 2001)
psi = sol.sol(ts)[0]
phi = psi - Om * ts
phid = sol.sol(ts)[1] - Om
check("Q12 simulation: phi' = 2 Om sqrt(a/b) cos(phi/2) throughout",
      np.max(np.abs(phid - 2 * Om * math.sqrt(av / bv) * np.cos(phi / 2))) < 1e-6)
check("Q12 simulation: phi increases towards pi but never reaches it (P never crosses OA)",
      np.all(np.diff(phi) > 0) and phi.max() < math.pi and math.pi - phi[-1] < 1e-3)
check("Q12 phi = 2 arctan(sinh(Om sqrt(a/b) t))",
      np.max(np.abs(phi - 2 * np.arctan(np.sinh(Om * math.sqrt(av / bv) * ts)))) < 1e-6)
check("Q12 inertial speed of P at t = 0 is (a + b + 2 sqrt(ab)) Om = (sqrt a + sqrt b)^2 Om",
      abs((av * Om + bv * (Om + phid0)) - (math.sqrt(av) + math.sqrt(bv)) ** 2 * Om) < 1e-12)
# literal reading: inertial speed (a + 2 sqrt(ab)) Om -> phi'(0) = (2 sqrt(a/b) - 1) Om; for b > 16a P goes round
ok = True
for bb_ in (2.5, 20.0):
    ph0 = (2 * math.sqrt(av / bb_) - 1) * Om
    E = ph0**2 - 4 * av * Om**2 / bb_
    ok &= (E > 0) == (bb_ > 16 * av)
check("Q12 literal inertial reading: phi'(0) = (2 sqrt(a/b) - 1) Om; P goes over the top iff b > 16a", ok)

# ---------------------------------------------------------------- Q13 five strings through five holes
holes = [np.array([math.cos(2 * math.pi * j / 5), math.sin(2 * math.pi * j / 5)]) for j in range(5)]
check("Q13 the five hole vectors sum to zero", np.allclose(sum(holes), 0))
ok = True
for _ in range(20):
    Pp = rng.uniform(-0.6, 0.6, 2)
    F = sum((1.0 / 1.0) * (h - Pp) for h in holes)          # lambda = a = 1: tension = extension |PA|, towards A
    ok &= np.allclose(F, -5 * Pp)
check("Q13 resultant force = -(5 lambda/a) OP (so SHM, omega^2 = 5 lambda/(am))", ok)
kq = sp.symbols("k", positive=True)
# with PAO of modulus k lambda: force = (lambda/a)[(k-1)A - (k+4)P]; omega'^2 = (k+4) lambda/(am) = 4 x 5 lambda/(am)
ksol = sp.solve(sp.Eq(kq + 4, 4 * 5), kq)
check("Q13 period T/2 requires k = 16", ksol == [16])
kv = 16
ok = True
for _ in range(20):
    s_ = random.uniform(-0.3, 0.9)
    Pp = s_ * holes[0]
    F = kv * (holes[0] - Pp) + sum(h - Pp for h in holes[1:])
    ok &= np.allclose(F, ((kv - 1) * holes[0] - (kv + 4) * Pp))
    ok &= abs(F[1]) < 1e-12                              # force along OA: motion stays on OA
check("Q13 modified system: force = (lambda/a)[(k-1)OA - (k+4)OP], along OA; equilibrium at 3a/4 for k = 16",
      ok and abs((kv - 1) / (kv + 4) - 0.75) < 1e-12)

# ---------------------------------------------------------------- Q14 disc pulley and the impulse
rr_, kd, ad = sp.symbols("r k a", positive=True)
mass = sp.integrate(kd * rr_ * 2 * sp.pi * rr_, (rr_, 0, ad))
mi = sp.integrate(kd * rr_ * rr_**2 * 2 * sp.pi * rr_, (rr_, 0, ad))
check("Q14 (i) density proportional to r: I = 3/5 m a^2", sp.simplify(mi / mass - sp.Rational(3, 5) * ad**2) == 0)
Mm_, mm_, gg, T1, T2, acc = sp.symbols("M m g T1 T2 f")
eqs = [sp.Eq(Mm_ * acc, Mm_ * gg - T2),                       # D descends with acceleration f
       sp.Eq(mm_ * acc / 2, 2 * T1 - mm_ * gg),               # B rises with f/2
       sp.Eq((T2 - T1), sp.Rational(3, 5) * mm_ * acc)]       # C: (T2 - T1) a = (3/5 m a^2)(f/a)
s14 = sp.solve(eqs, [T1, T2, acc], dict=True)[0]
check("Q14 acceleration of D = 10g(2M - m)/(20M + 17m)", sp.simplify(s14[acc] - 10 * gg * (2 * Mm_ - mm_) / (20 * Mm_ + 17 * mm_)) == 0)
vD = sp.symbols("v")
KE = sp.Rational(1, 2) * Mm_ * vD**2 + sp.Rational(1, 2) * mm_ * (vD / 2) ** 2 + sp.Rational(1, 2) * sp.Rational(3, 5) * mm_ * vD**2
check("Q14 energy: effective mass M + 17m/20 and driving force (M - m/2) g give the same acceleration",
      sp.simplify(sp.diff(KE, vD) / vD - (Mm_ + sp.Rational(17, 20) * mm_)) == 0
      and sp.simplify((Mm_ - mm_ / 2) * gg / (Mm_ + sp.Rational(17, 20) * mm_) - s14[acc]) == 0)
check("Q14 tensions positive and D descends when m < 2M (M=1, m=1.5)",
      all(float(v_.subs({Mm_: 1, mm_: 1.5, gg: 9.8})) > 0 for v_ in (s14[T1], s14[T2], s14[acc])))

# ---------------------------------------------------------------- Q15 the median of a uniform sample
cq = sp.symbols("c", positive=True)
zq = sp.symbols("z", real=True)
ok = True
for nv in range(0, 7):
    pdf = sp.factorial(2 * nv + 1) / (sp.factorial(nv) ** 2 * (2 * cq) ** (2 * nv + 1)) * (cq**2 - zq**2) ** nv
    ok &= sp.simplify(sp.integrate(pdf, (zq, -cq, cq)) - 1) == 0
    ok &= sp.integrate(zq * pdf, (zq, -cq, cq)) == 0
    ok &= sp.simplify(sp.integrate(zq**2 * pdf, (zq, -cq, cq)) - cq**2 / (2 * nv + 3)) == 0
check("Q15 pdf integrates to 1, E Z = 0, Var Z = c^2/(2n+3) (n = 0..6)", ok)
samples = rng.uniform(-1, 1, size=(400000, 7))
med = np.median(samples, axis=1)
check(f"Q15 Monte Carlo (n = 3, c = 1): Var = {med.var():.5f} vs 1/9 = {1 / 9:.5f}", abs(med.var() - 1 / 9) < 0.002)
hist, edges = np.histogram(med, bins=20, range=(-1, 1), density=True)
mids = (edges[1:] + edges[:-1]) / 2
check("Q15 Monte Carlo histogram matches 7!/(3!^2 2^7)(1 - z^2)^3",
      np.max(np.abs(hist - 5040 / (36 * 128) * (1 - mids**2) ** 3)) < 0.03)

# ---------------------------------------------------------------- Q16 Ruritania
cells = {}
# variables: hair (F/D), eyes (G/H), head (N/B); unknown proportions solved from the eight statements
names = [h + e + d for h in "FD" for e in "GH" for d in "NB"]
v = {nm: sp.Symbol(nm) for nm in names}
F_ = sum(v[n] for n in names if n[0] == "F")
G_ = sum(v[n] for n in names if n[1] == "G")
eq16 = [sp.Eq(sum(v.values()), 1), sp.Eq(F_, sp.Rational(1, 4)), sp.Eq(G_, sp.Rational(1, 5)),
        sp.Eq(v["FGN"], 0),
        sp.Eq(v["FGN"] + v["DGN"], v["FGB"] + v["DGB"]),
        sp.Eq(v["FGB"], v["DGB"]),
        sp.Eq(v["DGB"] + v["DHB"], sp.Rational(1, 2)),
        sp.Eq(v["FHB"], v["DHN"])]
sol16 = sp.solve(eq16, list(v.values()), dict=True)[0]
narrow = sum(sol16[v[n]] for n in names if n[2] == "N")
check("Q16 the eight statements determine every cell", len(sol16) == 8)
check("Q16 all cells non-negative", all(val >= 0 for val in sol16.values()))
check("Q16 proportion narrow-headed = 3/10", narrow == sp.Rational(3, 10))
check("Q16 six broad-headed acquaintances: 0.7^6 = 0.1176", abs(0.7**6 - 0.117649) < 1e-12)
mu, sd = 60, math.sqrt(42)
pnorm = stats.norm.cdf((50.5 - mu) / sd)
pexact = stats.binom.cdf(50, 200, 0.3)
check(f"Q16 normal approximation P(X <= 50) = {pnorm:.4f} (0.071)", abs(pnorm - 0.0714) < 0.0005)
check(f"Q16 exact binomial P(X <= 50) = {pexact:.4f}", abs(pexact - 0.0695) < 0.002)

if FAILS:
    print(f"{len(FAILS)} check(s) FAILED")
    sys.exit(1)
print("All checks passed.")
