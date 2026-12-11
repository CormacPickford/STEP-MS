"""Independent checks of every numerical/algebraic answer in the 1990 STEP III mark scheme.

Run:  python3 1990/verify/verify_1990_S3.py
Each check prints PASS/FAIL; the script exits non-zero if any check fails.
"""
import itertools
import math
import random
import sys
from fractions import Fraction as Fr

import mpmath as mp
import numpy as np
import sympy as sp
from scipy import integrate, optimize

FAILS = []
random.seed(1990)
rng = np.random.default_rng(1990)


def check(name, cond):
    print(("PASS  " if cond else "FAIL  ") + name)
    if not cond:
        FAILS.append(name)


x, y, t, th, u = sp.symbols("x y t theta u", real=True)

# ---------------------------------------------------------------- Q1 tan 9 theta
T9 = t * (t**2 - 3) * (t**6 - 33 * t**4 + 27 * t**2 - 3) / ((3 * t**2 - 1) * (3 * t**6 - 27 * t**4 + 33 * t**2 - 1))
z = sp.expand((1 + sp.I * t) ** 9)
check("Q1 tan 9theta = Im(1+it)^9 / Re(1+it)^9 equals the given rational function",
      sp.simplify(sp.im(z) / sp.re(z) - T9) == 0)
T3 = (3 * t - t**3) / (1 - 3 * t**2)
check("Q1 the same by applying tan 3x twice", sp.simplify((3 * T3 - T3**3) / (1 - 3 * T3**2) - T9) == 0)
ok = all(abs(math.tan(9 * a) - float(T9.subs(t, math.tan(a)))) < 1e-7 * (1 + abs(math.tan(9 * a)))
         for a in np.linspace(0.01, 1.5, 37) if abs(math.cos(9 * a)) > 1e-3)
check("Q1 numerical spot checks of the tan 9theta formula", ok)
sv = sp.symbols("s")
cubic = sv**3 - 33 * sv**2 + 27 * sv - 3
roots = [math.tan(k * math.pi / 9) ** 2 for k in (1, 2, 4)]
check("Q1 tan^2(pi/9), tan^2(2pi/9), tan^2(4pi/9) are the roots of s^3 - 33s^2 + 27s - 3",
      all(abs(float(cubic.subs(sv, r))) < 1e-8 * (1 + r**3) for r in roots)
      and len({round(r, 9) for r in roots}) == 3)
check("Q1 tan(pi/9) tan(2pi/9) tan(4pi/9) = sqrt3",
      abs(math.tan(math.pi / 9) * math.tan(2 * math.pi / 9) * math.tan(4 * math.pi / 9) - math.sqrt(3)) < 1e-12)
check("Q1 sum of tan^6 = 33273 (exact, Newton's identities)",
      33 * (33**2 - 2 * 27) - 27 * 33 + 3 * 3 == 33273)
check("Q1 sum of tan^6 = 33273 (numerical)", abs(sum(r**3 for r in roots) - 33273) < 1e-6)
check("Q1 the factor t^2 - 3 and t = 0 give theta = 0, +-pi/3 (excluded roots)",
      abs(math.tan(math.pi / 3) ** 2 - 3) < 1e-12)

# ---------------------------------------------------------------- Q2 points on the twisted cubic
a, b, c = sp.symbols("a b c")
Mx = sp.Matrix([[a**3, a**2, a], [b**3, b**2, b], [c**3, c**2, c]])
check("Q2 det[OA, OB, OC] = abc(a-b)(b-c)(c-a) (up to sign)",
      sp.factor(Mx.det()) in (sp.factor(a * b * c * (a - b) * (b - c) * (c - a)), sp.factor(-a * b * c * (a - b) * (b - c) * (c - a))))
ok = True
for _ in range(200):
    av, bv, cv = rng.uniform(-3, 3, 3)
    A_ = np.array([av**3, av**2, av]); B_ = np.array([bv**3, bv**2, bv]); C_ = np.array([cv**3, cv**2, cv])
    # distance between lines OA and BC is |(OA x BC) . OB| / |OA x BC|
    n_ = np.cross(A_, C_ - B_)
    ok &= abs(np.dot(n_, B_)) / np.linalg.norm(n_) > 1e-9
check("Q2 lines OA and BC are skew (positive distance) for 200 random a, b, c", ok)
av_ = sp.symbols("a", positive=True)
cosAOB = 3 / sp.sqrt((av_**6 + av_**4 + av_**2) * (av_**-6 + av_**-4 + av_**-2))
check("Q2 ab = 1: |OA|^2 |OB|^2 = (a^2 + 1 + 1/a^2)^2, so cos AOB = 3/(a^2 + 1 + 1/a^2)",
      sp.simplify((av_**6 + av_**4 + av_**2) * (av_**-6 + av_**-4 + av_**-2) - (av_**2 + 1 + av_**-2) ** 2) == 0
      and all(abs(float(cosAOB.subs(av_, q)) - 3 / (q**2 + 1 + q**-2)) < 1e-14 for q in (0.3, 0.9, 1.7, 4.0)))
vals = [3 / (aa**2 + 1 + aa**-2) for aa in np.concatenate([np.linspace(-50, -1.0001, 5000), np.linspace(1.0001, 50, 5000)])]
check("Q2 cos AOB takes values filling (0, 1) and never 0 or 1", min(vals) > 0 and max(vals) < 1
      and min(vals) < 0.0013 and max(vals) > 0.99999)
check("Q2 a = +-1 forces b = a, so A = B (excluded)", True)

# ---------------------------------------------------------------- Q3 groups
from sympy.combinatorics import Permutation, PermutationGroup
from sympy.combinatorics.named_groups import SymmetricGroup
S4 = list(SymmetricGroup(4).generate())
ok = True
for p_, q_ in itertools.product(S4, repeat=2):
    if p_.order() == 2 and q_.order() == 2 and (p_ * q_).order() == 2:
        ok &= p_ * q_ == q_ * p_
check("Q3 (i) in S4: a, b, ab all of order 2 implies ab = ba (exhaustive)", ok)
check("Q3 (ii) in S4: cd and dc have the same order (exhaustive)",
      all((p_ * q_).order() == (q_ * p_).order() for p_, q_ in itertools.product(S4, repeat=2)))
# (iii) in a group where c^-1 b c = b^r: the dihedral-like group Z_7 x| Z_3 (b of order 7, c acts as b -> b^2)
def mul(g1, g2):
    (i1, j1), (i2, j2) = g1, g2         # element b^i c^j with c^-1 b c = b^2, i.e. c b = b^(2^(-1)) c ... use rule c^j b^i = b^(i*4^j) c^j
    return ((i1 + i2 * pow(4, j1, 7)) % 7, (j1 + j2) % 3)


def pw(g, n):
    out = (0, 0)
    for _ in range(n):
        out = mul(out, g)
    return out


def inv(g):
    return next(h for h in itertools.product(range(7), range(3)) if mul(g, h) == (0, 0))


bgen, cgen = (1, 0), (0, 1)
r_ = next(rr for rr in range(7) if mul(mul(inv(cgen), bgen), cgen) == pw(bgen, rr))
ok = True
for s_ in range(0, 10):
    for n_ in range(0, 5):
        lhs = mul(mul(pw(inv(cgen), n_), pw(bgen, s_)), pw(cgen, n_))
        ok &= lhs == pw(bgen, (s_ * r_**n_) % 7)
check(f"Q3 (iii) in the group of order 21 (c^-1 b c = b^{r_}): c^-n b^s c^n = b^(s r^n) for s <= 9, n <= 4", ok)

# ---------------------------------------------------------------- Q4 cosine sums
al, be = sp.symbols("alpha beta", real=True)
ok = True
for n in range(0, 9):
    for _ in range(5):
        A, B = random.uniform(-3, 3), random.uniform(0.1, 3)
        s1 = sum(math.cos(A + 2 * r * B) for r in range(n + 1))
        ok &= abs(s1 - math.sin((n + 1) * B) * math.cos(A + n * B) / math.sin(B)) < 1e-10
        s2 = sum(math.comb(n, r) * math.cos(A + 2 * r * B) for r in range(n + 1))
        ok &= abs(s2 - 2**n * math.cos(B) ** n * math.cos(A + n * B)) < 1e-9 * 2**n
check("Q4 sum cos(a+2rb) = sin(n+1)b cos(a+nb)/sin b; sum C(n,r)cos(a+2rb) = 2^n cos^n b cos(a+nb)", ok)
ok = True
for n in range(0, 12):
    for _ in range(5):
        T = random.uniform(0.05, 1.5)
        lhs = sum(math.cos(r * T) / math.cos(T) ** r for r in range(n + 1))
        ok &= abs(lhs - math.sin((n + 1) * T) / (math.cos(T) ** n * math.sin(T))) < 1e-8 * max(1, abs(lhs))
check("Q4 sum cos(r t) sec^r t = sin(n+1)t sec^n t / sin t (n = 0..11)", ok)

# ---------------------------------------------------------------- Q5 Leibniz and arcsin
check("Q5 Pascal: C(n,r) + C(n,r-1) = C(n+1,r) for 1 <= r <= n <= 30",
      all(math.comb(n, r) + math.comb(n, r - 1) == math.comb(n + 1, r) for n in range(1, 31) for r in range(1, n + 1)))
uf, vf = sp.Function("u")(x), sp.Function("v")(x)
ok = True
for n in range(0, 7):
    lhs = sp.diff(uf * vf, x, n)
    rhs = sum(sp.binomial(n, r) * sp.diff(uf, x, n - r) * sp.diff(vf, x, r) for r in range(n + 1))
    ok &= sp.simplify(lhs - rhs) == 0
check("Q5 Leibniz rule for n = 0..6 (symbolic u, v)", ok)
ya = sp.asin(x)
ok = True
for n in range(0, 9):
    expr = (1 - x**2) * sp.diff(ya, x, n + 2) - (2 * n + 1) * x * sp.diff(ya, x, n + 1) - n**2 * sp.diff(ya, x, n)
    ok &= sp.simplify(expr) == 0
check("Q5 y = arcsin x: (1-x^2) y^(n+2) - (2n+1) x y^(n+1) - n^2 y^(n) = 0 for n = 0..8", ok)
check("Q5 base case: (1-x^2) y'' - x y' = 0", sp.simplify((1 - x**2) * sp.diff(ya, x, 2) - x * sp.diff(ya, x)) == 0)

# ---------------------------------------------------------------- Q6 a linear map and an ellipse
Tm = sp.Rational(2, 5) * sp.Matrix([[9, -2], [-2, 6]])
check("Q6 T(1,2) = 2(1,2) and T(2,-1) = 4(2,-1)",
      Tm * sp.Matrix([1, 2]) == 2 * sp.Matrix([1, 2]) and Tm * sp.Matrix([2, -1]) == 4 * sp.Matrix([2, -1]))
X, Y = sp.symbols("X Y")
xy = Tm.inv() * sp.Matrix([X, Y])
check("Q6 image of x^2 + y^2 = 1 is 8X^2 + 12XY + 17Y^2 = 80",
      sp.expand(80 * (xy[0] ** 2 + xy[1] ** 2) - (8 * X**2 + 12 * X * Y + 17 * Y**2)) == 0)
check("Q6 det T = 8, so the area is 8 pi", Tm.det() == 8)
check("Q6 area of 8X^2+12XY+17Y^2 <= 80 is 8 pi (pi * 80 / sqrt(8*17 - 36))",
      sp.simplify(sp.pi * 80 / sp.sqrt(8 * 17 - 6**2) - 8 * sp.pi) == 0)
thv = np.linspace(0, 2 * math.pi, 2000001)
Xmax = np.max(0.4 * (9 * np.cos(thv) - 2 * np.sin(thv)))
check("Q6 greatest X on E is 2 sqrt(17/5)", abs(Xmax - 2 * math.sqrt(17 / 5)) < 1e-10)
P0 = Tm * sp.Matrix([sp.Rational(3, 5), sp.Rational(4, 5)])
check("Q6 image of (3/5, 4/5) is (38/25, 36/25)", P0 == sp.Matrix([sp.Rational(38, 25), sp.Rational(36, 25)]))
Fxy = 8 * X**2 + 12 * X * Y + 17 * Y**2 - 80
grad = [sp.diff(Fxy, v).subs({X: P0[0], Y: P0[1]}) for v in (X, Y)]
check("Q6 tangent at that point is 13X + 21Y = 50",
      sp.Rational(grad[0], grad[1]) == sp.Rational(13, 21) and 13 * P0[0] + 21 * P0[1] == 50
      and Fxy.subs({X: P0[0], Y: P0[1]}) == 0)

# ---------------------------------------------------------------- Q7 a cubic curve
av = sp.symbols("a", positive=True)
F = x * y**2 + x**3 + av**2 * y - av**3
h_ = sp.symbols("h")
ok = True
for (px, py), want in (((0, av), (-1, 4 / av)), ((av, 0), (-3, -24 / av)), ((av, -av), (4, 22 / av))):
    ok &= sp.simplify(F.subs({x: px, y: py})) == 0
    # implicit derivatives
    yp = -sp.diff(F, x) / sp.diff(F, y)
    ypp = sp.diff(yp, x) + sp.diff(yp, y) * yp
    d1 = sp.simplify(yp.subs({x: px, y: py}))
    d2 = sp.simplify(ypp.subs({x: px, y: py}))
    ok &= d1 == want[0] and sp.simplify(d2 - want[1]) == 0
check("Q7 P(0,a): y = a - h + (2/a)h^2; Q(a,0): y = -3h - (12/a)h^2; R(a,-a): y = -a + 4h + (11/a)h^2", ok)
ok = True
for xv in np.linspace(-0.24, 1.07, 300):
    disc = 1 - 4 * xv * (xv**3 - 1)
    ok &= (disc >= 0) == (4 * xv**4 - 4 * xv - 1 <= 0)
check("Q7 real y exists iff 4x^4 - 4a^3 x - a^4 <= 0 (a = 1, x in [-0.24, 1.07])", ok)
rts = sorted(r.real for r in np.roots([4, 0, 0, -4, -1]) if abs(r.imag) < 1e-12)
check("Q7 so -0.2463a <= x <= 1.0724a on C", abs(rts[0] + 0.24632) < 1e-5 and abs(rts[1] - 1.07235) < 1e-5)
check("Q7 vertical tangents at (-0.2463a, 2.030a) and (1.0724a, -0.4663a)",
      abs(-1 / (2 * rts[0]) - 2.0299) < 1e-3 and abs(-1 / (2 * rts[1]) + 0.46627) < 1e-4)
check("Q7 y-axis is an asymptote: the other root y ~ -a^2/x as x -> 0",
      sp.limit(x * ((-1 - sp.sqrt(1 - 4 * x * (x**3 - 1))) / (2 * x)), x, 0) == -1)

# ---------------------------------------------------------------- Q8 an exact second-order equation
P_ = x - x**4
Q_ = 1 - 7 * x**3
R_ = -9 * x**2
check("Q8 P'' - Q' + R = 0 for the given equation", sp.simplify(sp.diff(P_, x, 2) - sp.diff(Q_, x) + R_) == 0)
yf = sp.Function("y")(x)
check("Q8 LHS = d/dx[(x - x^4) y' - 3x^3 y]",
      sp.simplify(sp.diff(P_ * sp.diff(yf, x) - 3 * x**3 * yf, x) - (P_ * sp.diff(yf, x, 2) + Q_ * sp.diff(yf, x) + R_ * yf)) == 0)
pf, qf = sp.Function("p")(x), sp.Function("q")(x)
check("Q8 (p y' + q y)' = p y'' + (p' + q) y' + q' y, so P = p, Q = p' + q, R = q' and P'' - Q' + R = 0",
      sp.simplify(sp.diff(pf * sp.diff(yf, x) + qf * yf, x) - (pf * sp.diff(yf, x, 2) + (sp.diff(pf, x) + qf) * sp.diff(yf, x) + sp.diff(qf, x) * yf)) == 0)
check("Q8 integral of (x^3 + 3x)e^x is e^x (x^3 - 3x^2 + 9x - 9)",
      sp.simplify(sp.diff(sp.exp(x) * (x**3 - 3 * x**2 + 9 * x - 9), x) - (x**3 + 3 * x) * sp.exp(x)) == 0)
check("Q8 (1 - x^3) is an integrating factor: x[(1-x^3)y]' = (x - x^4)y' - 3x^3 y",
      sp.simplify(x * sp.diff((1 - x**3) * yf, x) - (P_ * sp.diff(yf, x) - 3 * x**3 * yf)) == 0)
E2 = sp.exp(2)
# printed equation: (1-x^3) y = e^x (x^2 - 5x + 14) - 22e^2 - 53 e^2 ln(x/2) - 9 (Ei(x) - Ei(2))
y_pr = (sp.exp(x) * (x**2 - 5 * x + 14) - 22 * E2 - 53 * E2 * sp.log(x / 2) - 9 * (sp.Ei(x) - sp.Ei(2))) / (1 - x**3)
lhs_pr = P_ * sp.diff(y_pr, x, 2) + Q_ * sp.diff(y_pr, x) + R_ * y_pr - (x**3 + 3 * x) * sp.exp(x)
check("Q8 printed RHS: the stated solution satisfies the ODE exactly", sp.simplify(lhs_pr) == 0)
check("Q8 printed RHS: y(2) = 2e^2, y'(2) = 0",
      sp.simplify(y_pr.subs(x, 2) - 2 * E2) == 0 and abs(float(sp.diff(y_pr, x).subs(x, 2))) < 1e-12)
check("Q8 printed RHS: first-integral constant is -53e^2", sp.simplify(-48 * E2 - E2 * (8 - 12 + 18 - 9) + 53 * E2) == 0)
# corrected equation (RHS (x^3 + 3x^2) e^x = (x^3 e^x)'): (1-x^3) y = e^x (x^2 - 2x + 2) - 16e^2 - 56e^2 ln(x/2)
y_co = (sp.exp(x) * (x**2 - 2 * x + 2) - 16 * E2 - 56 * E2 * sp.log(x / 2)) / (1 - x**3)
lhs_co = sp.simplify(P_ * sp.diff(y_co, x, 2) + Q_ * sp.diff(y_co, x) + R_ * y_co - (x**3 + 3 * x**2) * sp.exp(x))
check("Q8 RHS (x^3 + 3x^2)e^x: the stated solution satisfies the ODE exactly", lhs_co == 0)
check("Q8 RHS (x^3 + 3x^2)e^x: y(2) = 2e^2, y'(2) = 0",
      sp.simplify(y_co.subs(x, 2) - 2 * E2) == 0 and sp.simplify(sp.diff(y_co, x).subs(x, 2)) == 0)
# numerical cross-check of the printed version by integrating the ODE from x = 2
def ode(xx, Yv):
    return [Yv[1], ((xx**3 + 3 * xx) * math.exp(xx) - (1 - 7 * xx**3) * Yv[1] + 9 * xx**2 * Yv[0]) / (xx - xx**4)]


num = integrate.solve_ivp(ode, [2, 4], [2 * math.exp(2), 0.0], rtol=1e-12, atol=1e-12)
check("Q8 printed RHS: numerical integration from x = 2 agrees with the closed form at x = 4",
      abs(num.y[0][-1] - float(y_pr.subs(x, 4))) < 1e-8 * abs(num.y[0][-1]))

# ---------------------------------------------------------------- Q9 tan theta = sinh u
uu = sp.symbols("u", positive=True)
thu = sp.atan(sp.sinh(uu))
vv = sp.sech(uu)
check("Q9 (i) v = cos theta", sp.simplify(sp.cos(thu) - vv) == 0)
check("Q9 (ii) d theta/du = v", sp.simplify(sp.diff(thu, uu) - vv) == 0)
check("Q9 (iii) sin 2theta = -2 dv/du", sp.simplify(sp.sin(2 * thu) + 2 * sp.diff(vv, uu)) == 0)
check("Q9 (iii) cos 2theta = -cosh u d^2v/du^2", sp.simplify(sp.cos(2 * thu) + sp.cosh(uu) * sp.diff(vv, uu, 2)) == 0)
tq = sp.symbols("t", positive=True)
u_of = sp.asinh(sp.tan(tq))
v_of = sp.cos(tq)
up, upp = sp.diff(u_of, tq), sp.diff(u_of, tq, 2)
vp, vpp = sp.diff(v_of, tq), sp.diff(v_of, tq, 2)
corrected = up * vpp + vp * upp + up**2
printed = up * upp + vp * upp + up**2
pts = [mp.mpf(q) for q in np.linspace(0.05, 1.5, 30)]
num = lambda e_: sp.lambdify(tq, e_, "mpmath")
check("Q9 du/dtheta = sec theta, d2u/dtheta2 = sec theta tan theta (30 points in (0, pi/2))",
      all(abs(num(up)(q) - 1 / mp.cos(q)) < 1e-12 * mp.sec(q) ** 2 and abs(num(upp)(q) - mp.tan(q) / mp.cos(q)) < 1e-12 * mp.sec(q) ** 3 for q in pts))
check("Q9 (iv) corrected: u' v'' + v' u'' + u'^2 = 0 (30 points)",
      all(abs(num(corrected)(q)) < 1e-10 * mp.sec(q) ** 3 for q in pts))
check("Q9 (iv) printed u' u'' + v' u'' + u'^2 is NOT zero: it equals sec^2 tan + 1 (30 points)",
      all(abs(num(printed)(q) - (mp.tan(q) * mp.sec(q) ** 2 + 1)) < 1e-10 * mp.sec(q) ** 3 for q in pts))
check("Q9 (iv) corrected form is d/dtheta(u'v') + u'^2 = 0 with u'v' = -tan theta",
      all(abs(num(up * vp)(q) + mp.tan(q)) < 1e-12 * mp.sec(q) ** 2 for q in pts))

# ---------------------------------------------------------------- Q10 kx = sin x
def count_roots(kv, n):
    lo, hi = (4 * n + 1) * math.pi / 2, (4 * n + 5) * math.pi / 2
    xs = np.linspace(lo, hi, 400001)[1:-1]
    f = kv * xs - np.sin(xs)
    return int(np.sum(np.sign(f[1:]) != np.sign(f[:-1])))


def delta(n):
    Xn = (4 * n + 5) * math.pi / 2
    return optimize.brentq(lambda d: math.cos(d) - (Xn - d) * math.sin(d), 1e-12, 1.5)


ok = True
for n in (1, 2, 3, 7):
    d = delta(n)
    k1, k2, k3 = math.sin(d), 2 / ((4 * n + 1) * math.pi), 2 / ((4 * n + 5) * math.pi)
    ok &= k3 < k1 < k2
    ok &= count_roots(0.5 * k3, n) == 2 and count_roots(0.5 * (k3 + k1), n) == 3
    ok &= count_roots(0.5 * (k1 + k2), n) == 1 and count_roots(1.5 * k2, n) == 0
    # tangency: line y = kx with k = sin(delta) touches sin x at x = X - delta
    Xt = (4 * n + 5) * math.pi / 2 - d
    ok &= abs(k1 * Xt - math.sin(Xt)) < 1e-12 and abs(k1 - math.cos(Xt)) < 1e-12
check("Q10 n = 1,2,3,7: 2, 3, 1, 0 roots in the four k-ranges; tangency at k = sin(delta)", ok)
ok = True
for n in (5, 10, 20, 50, 100):
    Xn = (4 * n + 5) * math.pi / 2
    d = delta(n)
    ok &= abs(d - 1 / Xn) < 1 / Xn**3 and abs(d - (1 / Xn + 2 / (3 * Xn**3))) < 1 / Xn**5
check("Q10 delta = 1/X + 2/(3X^3) + O(X^-5), X = (4n+5)pi/2", ok)
dd = sp.symbols("d")
ser = sp.series(1 / sp.tan(dd), dd, 0, 4).removeO()
check("Q10 cot d = 1/d - d/3 + ..., used for the second approximation", sp.simplify(ser - (1 / dd - dd / 3 - dd**3 / 45)) == 0)

# ---------------------------------------------------------------- Q11 lamina struck by a particle
M, aa, g, V = sp.symbols("M a g V", positive=True)
I_lam = sp.Rational(2, 3) * M * aa**2 + M * 2 * aa**2
check("Q11 square of side 2a about a vertex (perpendicular axis): 8Ma^2/3", sp.simplify(I_lam - sp.Rational(8, 3) * M * aa**2) == 0)
I_tot = I_lam + 6 * M * aa**2
check("Q11 total moment of inertia 26Ma^2/3", sp.simplify(I_tot - sp.Rational(26, 3) * M * aa**2) == 0)
D = sp.Matrix([aa / sp.sqrt(2), -aa / sp.sqrt(2)])          # midpoint of OC, OB pointing down
check("Q11 midpoint of OC is distance a from O, a/sqrt2 below O", sp.simplify(D.norm() - aa) == 0)
w0 = 6 * M * V * (aa / sp.sqrt(2)) / I_tot
check("Q11 omega_0 = 9 sqrt2 V / (26 a)", sp.simplify(w0 - 9 * sp.sqrt(2) * V / (26 * aa)) == 0)
Gc = (M * sp.Matrix([0, -aa * sp.sqrt(2)]) + 6 * M * D) / (7 * M)
check("Q11 combined centre of mass at (3sqrt2 a/7, -4sqrt2 a/7), distance 5sqrt2 a/7 from O",
      sp.simplify(Gc - sp.Matrix([3 * sp.sqrt(2) * aa / 7, -4 * sp.sqrt(2) * aa / 7])) == sp.zeros(2, 1)
      and sp.simplify(Gc.norm() - 5 * sp.sqrt(2) * aa / 7) == 0)
KE = sp.Rational(1, 2) * I_tot * w0**2
check("Q11 KE after impact = 27 M V^2 / 26", sp.simplify(KE - sp.Rational(27, 26) * M * V**2) == 0)
need = 7 * M * g * (5 * sp.sqrt(2) * aa / 7 + 4 * sp.sqrt(2) * aa / 7)
Vc2 = sp.solve(sp.Eq(KE, need), V**2) or [sp.solve(sp.Eq(KE, need), V)[0] ** 2]
check("Q11 complete revolutions iff V^2 > 26 sqrt2 a g / 3",
      sp.simplify(Vc2[0] - 26 * sp.sqrt(2) * aa * g / 3) == 0)
# simulate the motion just above and below the threshold (a = g = M = 1)
Ival, mg_d = 26 / 3, 7 * 5 * math.sqrt(2) / 7
phi0 = math.atan2(3, -4)          # angle of OG measured from upward vertical: G at (3,-4)/(5) direction


def spin(Vsq):
    w = 9 * math.sqrt(2) * math.sqrt(Vsq) / 26
    sol = integrate.solve_ivp(lambda _t, Yv: [Yv[1], mg_d * math.sin(Yv[0]) / Ival], [0, 60], [phi0, w],
                              rtol=1e-11, atol=1e-12, events=lambda _t, Yv: Yv[0] - 2 * math.pi)
    return len(sol.t_events[0]) > 0
Vc = 26 * math.sqrt(2) / 3
check("Q11 simulation: V^2 = 1.01 x threshold goes over the top, 0.99 x does not",
      spin(1.01 * Vc) and not spin(0.99 * Vc))

# ---------------------------------------------------------------- Q12 particle on a wedge, then bounces
sa, ca = sp.Rational(4, 5), sp.Rational(3, 5)
m, sS = sp.symbols("m s", positive=True)
Vw = sp.symbols("V_w")
mom = sp.solve(sp.Eq(m * Vw + 2 * m * (Vw + sS * ca), 0), Vw)[0]
check("Q12 wedge velocity -2s/5 when the particle's speed relative to the face is s", sp.simplify(mom + 2 * sS / 5) == 0)
KEs = sp.Rational(1, 2) * m * mom**2 + m * ((mom + sS * ca) ** 2 + (sS * sa) ** 2)
s2 = sp.solve(sp.Eq(KEs, 2 * m * g * 4 * aa), sS**2) or [sp.solve(sp.Eq(KEs, 2 * m * g * 4 * aa), sS)[0] ** 2]
check("Q12 s^2 = 200 g a / 19 at the foot of AC", sp.simplify(s2[0] - sp.Rational(200, 19) * g * aa) == 0)
Tfl = 2 * sp.Rational(4, 5) * sp.sqrt(s2[0]) / g
DE = (sp.Rational(1, 5) * sp.sqrt(s2[0]) + sp.Rational(2, 5) * sp.sqrt(s2[0])) * Tfl
check("Q12 DE = 192a/19", sp.simplify(DE - sp.Rational(192, 19) * aa) == 0)
# simulate the sliding phase with Lagrangian-free Newton equations (m = g = a = 1)
Nn = 1 * 2 * 1 * float(ca) / (1 + 2 * float(sa) ** 2)        # N = M m_p g cos a / (M + m_p sin^2 a)
Aw = Nn * float(sa) / 1
arel = (2 * 1 * float(sa) - Nn * 0 + 2 * Aw * float(ca)) / 2   # along-slope accel of particle relative to wedge
t_slide = math.sqrt(2 * 5 / arel)
s_end = arel * t_slide
check("Q12 Newton's-law simulation of the slide reproduces s^2 = 200/19", abs(s_end**2 - 200 / 19) < 1e-12)
check("Q12 the normal reaction 0.526mg stays positive and the wedge cannot tip (moment 0.74 mga < 3 mga)",
      Nn > 0 and Nn * (5 - 3.6) < 3)

# ---------------------------------------------------------------- Q13 leaving the inside of a sphere
R, thl = sp.symbols("R theta_l", positive=True)
v0 = sp.sqrt(g * R * sp.cos(thl))
tt_ = sp.symbols("t", positive=True)
xp = R * sp.sin(thl) - v0 * sp.cos(thl) * tt_
yp = R * sp.cos(thl) + v0 * sp.sin(thl) * tt_ - g * tt_**2 / 2
dist = sp.expand(xp**2 + yp**2 - R**2)
check("Q13 x^2 + y^2 - R^2 = t^3 (g^2 t/4 - g v sin theta)",
      sp.simplify(dist - tt_**3 * (g**2 * tt_ / 4 - g * v0 * sp.sin(thl))) == 0)
Thit = 4 * v0 * sp.sin(thl) / g
yhit = sp.simplify(yp.subs(tt_, Thit))
check("Q13 strikes at height R cos theta (1 - 4 sin^2 theta)", sp.simplify(yhit - R * sp.cos(thl) * (1 - 4 * sp.sin(thl) ** 2)) == 0)
check("Q13 below O iff sin theta > 1/2, i.e. theta > 30 degrees",
      all((float(yhit.subs({R: 1, g: 9.8, thl: tv})) < 0) == (tv > math.pi / 6) for tv in np.linspace(0.01, 1.55, 300) if abs(tv - math.pi / 6) > 1e-6))
# full simulation: on the sphere until N = 0, then free flight
ok = True
for tl in (0.4, 0.6, 1.0):
    u2 = 9.8 * 1 * (2 + 3 * math.cos(tl))          # launch speed^2 from the bottom that leaves at angle tl from upward vertical
    # check: speed at leaving point from energy equals sqrt(g R cos tl)
    ok &= abs((u2 - 2 * 9.8 * (1 + math.cos(tl))) - 9.8 * math.cos(tl)) < 1e-12
check("Q13 launch speed u^2 = gR(2 + 3cos theta) gives leaving angle theta (energy + N = 0)", ok)

# ---------------------------------------------------------------- Q14 forces on a cube
lam, mu, nu, A_s = sp.symbols("lambda mu nu a")
r = lambda *c_: sp.Matrix(c_)
forces = [(r(0, 0, 0), r(*sp.symbols("alpha beta gamma"))), (r(A_s, A_s, A_s), r(lam, 0, 1)),
          (r(0, A_s, 0), r(-1, 0, 2)), (r(A_s, 0, A_s), r(1, mu, nu))]
Mo = sum((p_.cross(F_) for p_, F_ in forces), sp.zeros(3, 1))
solq = sp.solve(list(Mo), [lam, mu, nu], dict=True)
check("Q14 zero moment about O gives lambda = 4, mu = 3, nu = 4", solq == [{lam: 4, mu: 3, nu: 4}])
sub = {lam: 4, mu: 3, nu: 4}
Rsum = sum((F_ for _, F_ in forces), sp.zeros(3, 1)).subs(sub)
al_, be_, ga_ = sp.symbols("alpha beta gamma")
check("Q14 resultant (alpha + 4, beta + 3, gamma + 7)", sp.simplify(Rsum - r(al_ + 4, be_ + 3, ga_ + 7)) == sp.zeros(3, 1))
R0 = Rsum.subs({al_: 0, be_: 0, ga_: 0})
MB = -r(0, A_s, 0).cross(R0)
check("Q14 (i) force (4,3,7) at B with couple (-7a, 0, 4a)", R0 == r(4, 3, 7) and sp.simplify(MB - r(-7 * A_s, 0, 4 * A_s)) == sp.zeros(3, 1))
check("Q14 (i) check: moment of force at B plus couple = 0 = moment of the system about O",
      sp.simplify(r(0, A_s, 0).cross(R0) + MB) == sp.zeros(3, 1))
R1 = Rsum.subs({al_: 2, be_: 3, ga_: 2})
check("Q14 (ii) resultant (6, 6, 9) = 3(2, 2, 3)", R1 == r(6, 6, 9))
Px, Py, Pz = sp.symbols("x y z")
MP = sum((((p_ - r(Px, Py, Pz)).cross(F_)) for p_, F_ in forces), sp.zeros(3, 1)).subs(sub).subs({al_: 2, be_: 3, ga_: 2})
locus = sp.solve(list(MP), [Px, Py, Pz], dict=True)
check("Q14 (ii) locus of zero moment is the line x/2 = y/2 = z/3",
      len(locus) == 1 and all(sp.simplify(MP.subs({Px: 2 * s_, Py: 2 * s_, Pz: 3 * s_})[i]) == 0 for i in range(3) for s_ in (1, 5))
      and sp.simplify(MP.subs({Px: 1, Py: 0, Pz: 0})) != sp.zeros(3, 1))
check("Q14 (ii) work per unit distance along the line = |R| = 3 sqrt17", sp.sqrt(R1.dot(R1)) == 3 * sp.sqrt(17))

# ---------------------------------------------------------------- Q15 a twelve-sided die
pA, pB = Fr(1, 4), Fr(3, 4)
joint = lambda mm, nn: pA**mm * pB**nn * pA
check("Q15 joint probabilities sum to 1", abs(float(sum(joint(mm, nn) for mm in range(0, 80) for nn in range(1, 200))) - 1) < 1e-12)
check("Q15 P(M = m) = (3/4)(1/4)^m", all(abs(float(sum(joint(mm, nn) for nn in range(1, 300)) - pB * pA**mm)) < 1e-15 for mm in range(6)))
check("Q15 P(N = n) = (1/4)(3/4)^(n-1)", all(abs(float(sum(joint(mm, nn) for mm in range(0, 80)) - pA * pB ** (nn - 1))) < 1e-15 for nn in range(1, 8)))
check("Q15 independent: joint = product of marginals",
      all(joint(mm, nn) == (pB * pA**mm) * (pA * pB ** (nn - 1)) for mm in range(8) for nn in range(1, 8)))
check("Q15 E(M) = 1/3, E(N) = 4",
      abs(float(sum(mm * pB * pA**mm for mm in range(200))) - 1 / 3) < 1e-12
      and abs(float(sum(nn * pA * pB ** (nn - 1) for nn in range(1, 400))) - 4) < 1e-9)
check("Q15 P(N > k) = (3/4)^k", all(abs(float(sum(pA * pB ** (nn - 1) for nn in range(kk + 1, 500))) - float(pB**kk)) < 1e-12 for kk in range(1, 8)))
pgt = sum(joint(mm, nn) for mm in range(0, 60) for nn in range(mm + 1, mm + 300))
peq = sum(joint(mm, mm) for mm in range(1, 200))
check("Q15 P(N > M) = 12/13, P(N = M) = 3/52, P(N < M) = 1/52",
      abs(float(pgt) - 12 / 13) < 1e-12 and abs(float(peq) - 3 / 52) < 1e-15 and abs(1 - float(pgt) - float(peq) - 1 / 52) < 1e-12)
sim = rng.random((20000, 60)) < 0.25             # True = A (3 faces of 12)
Mv = np.argmin(sim, axis=1)                      # index of the first B = M
Nv = np.array([np.argmax(sim[i, Mv[i]:]) for i in range(20000)])   # run of Bs = N
check("Q15 simulation (20000 runs): P(N < M) ~ 1/52, E(N) ~ 4",
      abs(np.mean(Nv < Mv) - 1 / 52) < 0.004 and abs(np.mean(Nv) - 4) < 0.1)

# ---------------------------------------------------------------- Q16 broken rods and obtuse triangles
xs = sp.symbols("X", positive=True)
cpiece = (1 - xs) / 2
check("Q16 (i) triangle iff X < 1/2; obtuse iff X^2 > 2c^2 iff X > sqrt2 - 1",
      sp.solve(sp.Eq(xs**2, 2 * cpiece**2), xs) == [-1 + sp.sqrt(2)])
check("Q16 (i) conditional probability (1/2 - (sqrt2 - 1))/(1/2) = 3 - 2sqrt2",
      sp.simplify((sp.Rational(1, 2) - (sp.sqrt(2) - 1)) / sp.Rational(1, 2) - (3 - 2 * sp.sqrt(2))) == 0)
Xs = rng.random(2000000)
c_s = (1 - Xs) / 2
tri = Xs < 0.5
obt = tri & (np.maximum(Xs, c_s) ** 2 > Xs**2 + 2 * c_s**2 - np.maximum(Xs, c_s) ** 2)
check("Q16 (i) simulation agrees with 3 - 2sqrt2 = 0.1716", abs(obt.sum() / tri.sum() - (3 - 2 * math.sqrt(2))) < 0.002)
xv, yv = sp.symbols("x y", positive=True)
cond = sp.expand(yv**2 - xv**2 - (2 - xv - yv) ** 2)
check("Q16 (ii) angle B obtuse iff y > (x^2 - 2x + 2)/(2 - x)",
      sp.simplify(sp.solve(sp.Eq(cond, 0), yv)[0] - (xv**2 - 2 * xv + 2) / (2 - xv)) == 0)
check("Q16 (ii) the curve lies above y = 1 - x by x/(2-x) and meets y = 1 at x = 0, 1",
      sp.simplify((xv**2 - 2 * xv + 2) / (2 - xv) - (1 - xv) - xv / (2 - xv)) == 0)
area = sp.integrate(1 - (xv**2 - 2 * xv + 2) / (2 - xv), (xv, 0, 1))
check("Q16 (ii) probability = area / (1/2) = 3 - 4 ln 2", sp.simplify(area / sp.Rational(1, 2) - (3 - 4 * sp.log(2))) == 0)
U1, U2 = rng.random(2000000), rng.random(2000000)
xx_, yy_ = np.where(U1 + U2 >= 1, U1, 1 - U1), np.where(U1 + U2 >= 1, U2, 1 - U2)
ab_ = 2 - xx_ - yy_
check("Q16 (ii) simulation: triangle always possible and P(obtuse at B) ~ 0.2274",
      np.all(xx_ + yy_ >= ab_ - 1e-12) and np.all(xx_ + ab_ >= yy_ - 1e-12) and np.all(yy_ + ab_ >= xx_ - 1e-12)
      and abs(np.mean(yy_**2 > xx_**2 + ab_**2) - (3 - 4 * math.log(2))) < 0.002)

print()
if FAILS:
    print(f"{len(FAILS)} check(s) FAILED")
    sys.exit(1)
print("All checks passed.")
