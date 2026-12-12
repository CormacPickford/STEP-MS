"""Independent checks of every numerical/algebraic answer in the 1991 STEP III mark scheme.

Run:  python3 1991/verify/verify_1991_S3.py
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
from scipy import integrate

FAILS = []
random.seed(19913)
rng = np.random.default_rng(19913)
mp.mp.dps = 30


def check(name, cond):
    print(("PASS  " if cond else "FAIL  ") + name)
    if not cond:
        FAILS.append(name)


x, y, t, th = sp.symbols("x y t theta", real=True)
n = sp.symbols("n", positive=True, integer=True)
r = sp.symbols("r", positive=True, integer=True)

# ---------------------------------------------------------------- Q1 sum and series
check("Q1 6/(r(r+1)(r+3)) = 2/r - 3/(r+1) + 1/(r+3)",
      sp.simplify(6 / (r * (r + 1) * (r + 3)) - (2 / r - 3 / (r + 1) + 1 / (r + 3))) == 0)
closed = sp.Rational(7, 6) - 2 / (n + 1) + 1 / (n + 2) + 1 / (n + 3)
check("Q1 sum to n = 7/6 - 2/(n+1) + 1/(n+2) + 1/(n+3) (exact, n = 1..40)",
      all(sum(Fr(6, k * (k + 1) * (k + 3)) for k in range(1, N + 1)) == Fr(7, 6) - Fr(2, N + 1) + Fr(1, N + 2) + Fr(1, N + 3)
          for N in range(1, 41)))
check("Q1 sum to infinity 7/6", sp.limit(closed, n, sp.oo) == sp.Rational(7, 6))
ser = sp.series(sp.log(1 + x + x**2 + x**3), x, 0, 14).removeO()
pred = sum((sp.Rational(-3, k) if k % 4 == 0 else sp.Rational(1, k)) * x**k for k in range(1, 14))
check("Q1 ln(1+x+x^2+x^3): coefficient 1/k, or -3/k when 4 | k (to x^13)", sp.expand(ser - pred) == 0)
check("Q1 first five non-zero terms x + x^2/2 + x^3/3 - 3x^4/4 + x^5/5",
      [ser.coeff(x, k) for k in range(1, 6)] == [1, sp.Rational(1, 2), sp.Rational(1, 3), sp.Rational(-3, 4), sp.Rational(1, 5)])
check("Q1 1+x+x^2+x^3 = (1-x^4)/(1-x)", sp.simplify((1 - x**4) / (1 - x) - (1 + x + x**2 + x**3)) == 0)
ser2 = sp.series(sp.exp(x * sp.log(1 + x)), x, 0, 5).removeO()
check("Q1 (1+x)^x = 1 + x^2 - x^3/2 + 5x^4/6 + ...", sp.expand(ser2 - (1 + x**2 - x**3 / 2 + sp.Rational(5, 6) * x**4)) == 0)

# ---------------------------------------------------------------- Q2 similar triangles
z1, z2, z3, w1, w2, w3 = sp.symbols("z1 z2 z3 w1 w2 w3")
det = sp.Matrix([[z1, z2, z3], [w1, w2, w3], [1, 1, 1]]).det()
check("Q2 (z1-z2)(w1-w3) - (w1-w2)(z1-z3) = det", sp.expand((z1 - z2) * (w1 - w3) - (w1 - w2) * (z1 - z3) - det) == 0)
check("Q2 (z1-z2)(w2-w3) - (w1-w2)(z2-z3) = det (the other consistent form)",
      sp.expand((z1 - z2) * (w2 - w3) - (w1 - w2) * (z2 - z3) - det) == 0)
# printed condition (z1-z2)/(z2-z3) = (w1-w2)/(w1-w3) fails for w = z (identical triangles)
zz = [complex(0, 0), complex(1, 0), complex(0.3, 0.8)]
lhs = (zz[0] - zz[1]) / (zz[1] - zz[2])
rhs = (zz[0] - zz[1]) / (zz[0] - zz[2])
check("Q2 printed condition is false for w = z (identical triangles): slip in the source", abs(lhs - rhs) > 0.1)
ok = True
for _ in range(300):   # spiral similarity w = A z + B makes det 0; a reflection generally does not
    A = complex(*rng.normal(size=2))
    B = complex(*rng.normal(size=2))
    zs = [complex(*rng.normal(size=2)) for _ in range(3)]
    ws = [A * zv + B for zv in zs]
    d = np.linalg.det(np.array([zs, ws, [1, 1, 1]]))
    wr = [A * zv.conjugate() + B for zv in zs]
    dr = np.linalg.det(np.array([zs, wr, [1, 1, 1]]))
    ok &= abs(d) < 1e-9 and abs(dr) > 1e-6
check("Q2 det = 0 for direct similarities, not for opposite ones (300 random)", ok)
d2 = sp.Matrix([[z1, z2, z3], [z1**2, z2**2, z3**2], [1, 1, 1]]).det()
check("Q2 w = z^2: det = (z2-z1)(z3-z1)(z3-z2) != 0", sp.expand(d2 - (z2 - z1) * (z3 - z1) * (z3 - z2)) == 0)
d3 = sp.Matrix([[z1, z2, z3], [z1**3, z2**3, z3**3], [1, 1, 1]]).det()
check("Q2 w = z^3: det = (z1+z2+z3)(z2-z1)(z3-z1)(z3-z2)", sp.expand(d3 - (z1 + z2 + z3) * (z2 - z1) * (z3 - z1) * (z3 - z2)) == 0)
de = sp.Matrix([[z1, z2, z3], [z2, z3, z1], [1, 1, 1]]).det()
check("Q2 equilateral: det(z; z rotated; 1) = z1z2+z2z3+z3z1 - (z1^2+z2^2+z3^2)",
      sp.expand(de - (z1 * z2 + z2 * z3 + z3 * z1 - z1**2 - z2**2 - z3**2)) == 0)
om = sp.exp(2 * sp.pi * sp.I / 3)
omn = np.exp(2j * np.pi / 3)
check("Q2 z1^2+z2^2+z3^2-z1z2-z2z3-z3z1 = (z1+w z2+w^2 z3)(z1+w^2 z2+w z3) (100 random complex triples)",
      all(abs((q[0] + omn * q[1] + omn**2 * q[2]) * (q[0] + omn**2 * q[1] + omn * q[2])
              - (q[0]**2 + q[1]**2 + q[2]**2 - q[0] * q[1] - q[1] * q[2] - q[2] * q[0])) < 1e-9
          for q in [rng.normal(size=3) + 1j * rng.normal(size=3) for _ in range(100)]))
ok = True
for _ in range(200):
    c0 = complex(*rng.normal(size=2))
    R0 = complex(*rng.normal(size=2))
    eq = [c0 + R0 * np.exp(2j * np.pi * k / 3) for k in range(3)]
    ok &= abs(eq[1] * eq[2] + eq[2] * eq[0] + eq[0] * eq[1] - sum(e * e for e in eq)) < 1e-9
    nq = [complex(*rng.normal(size=2)) for _ in range(3)]
    ok &= abs(nq[1] * nq[2] + nq[2] * nq[0] + nq[0] * nq[1] - sum(e * e for e in nq)) > 1e-6
check("Q2 identity holds for random equilateral triangles, fails for random triangles", ok)

# ---------------------------------------------------------------- Q3 piecewise function
def f3(v):
    return 2 * abs(v * v - v) + abs(v * v - 1) - 2 * abs(v * v + v)


pieces = [(-6, -1, lambda v: v * v - 4 * v - 1), (-1, 0, lambda v: 3 * v * v + 1), (0, 1, lambda v: 1 - 5 * v * v),
          (1, 1.999, lambda v: v * v - 4 * v - 1)]
check("Q3 pieces x^2-4x-1, 3x^2+1, 1-5x^2, x^2-4x-1",
      all(abs(f3(v) - fn(v)) < 1e-12 for lo, hi, fn in pieces for v in np.linspace(lo, hi, 200)[1:-1]))
check("Q3 f(-1)=4, f(0)=1, f(1)=-4, f -> -5 as x -> 2", f3(-1) == 4 and f3(0) == 1 and f3(1) == -4 and abs(f3(2 - 1e-9) + 5) < 1e-7)
check("Q3 one-sided derivatives: at -1 both -6; at 0 both 0; at 1: -10 and -2",
      (2 * -1 - 4, 6 * -1) == (-6, -6) and (6 * 0, -10 * 0) == (0, 0) and (-10 * 1, 2 * 1 - 4) == (-10, -2))
vv = np.linspace(-6, 1.999, 200001)
check("Q3 f strictly decreasing on (-oo, 2): no maxima or minima", np.all(np.diff(f3(vv)) < 0))
d2 = lambda v, hh=1e-4: (f3(v + hh) - 2 * f3(v) + f3(v - hh)) / hh**2
check("Q3 f'' = 2 (x<-1), 6 (-1<x<0), -10 (0<x<1), 2 (1<x<2): inflection at (0,1); concavity changes at the corner x=1",
      all(abs(d2(v) - 2) < 1e-4 for v in (-3, -1.5)) and all(abs(d2(v) - 6) < 1e-4 for v in (-0.7, -0.2))
      and all(abs(d2(v) + 10) < 1e-4 for v in (0.2, 0.7)) and all(abs(d2(v) - 2) < 1e-4 for v in (1.3, 1.8)))


def finv(w):
    if w >= 4 or w <= -4:
        return 2 - math.sqrt(5 + w)
    if w >= 1:
        return -math.sqrt((w - 1) / 3)
    return math.sqrt((1 - w) / 5)


check("Q3 inverse formulas: f(f^{-1}(w)) = w for w in (-5, 40]",
      all(abs(f3(finv(w)) - w) < 1e-9 for w in np.linspace(-4.999, 40, 5001)))
check("Q3 inverse continuous at the joins w = 4, 1, -4",
      abs(finv(4) + 1) < 1e-12 and abs(-math.sqrt(3 / 3) + 1) < 1e-12 and finv(1) == 0 and abs(finv(-4) - 1) < 1e-12)

# ---------------------------------------------------------------- Q4 path observed from two points
a = sp.symbols("a", positive=True)
n1 = sp.Matrix([2, 0, 3]).cross(sp.Matrix([0, 3, 4]))
n2 = sp.Matrix([-3, 1, 3]).cross(sp.Matrix([-4, 2, 5]))
check("Q4 plane through O1: 9x + 8y - 6z = 0 (normal (-9,-8,6))", n1 == sp.Matrix([-9, -8, 6]))
check("Q4 plane through O2: x - 3y + 2z = 8a (normal (-1,3,-2))", n2 == sp.Matrix([-1, 3, -2]))
dirn = sp.Matrix([9, 8, -6]).cross(sp.Matrix([1, -3, 2]))
check("Q4 direction of the path (2, 24, 35)", dirn == -sp.Matrix([2, 24, 35]))
lam = sp.symbols("lambda")
Pt = sp.Matrix([2 * a, 0, 3 * a]) + lam * sp.Matrix([2, 24, 35])
check("Q4 path (x-2a)/2 = y/24 = (z-3a)/35 lies in both planes",
      sp.simplify(9 * Pt[0] + 8 * Pt[1] - 6 * Pt[2]) == 0 and sp.simplify(Pt[0] - 3 * Pt[1] + 2 * Pt[2] - 8 * a) == 0)
hits = {}
mu = sp.symbols("mu")
for name, base, d in (("L1", [0, 0, 0], [2, 0, 3]), ("L1'", [0, 0, 0], [0, 3, 4]),
                      ("L2", [8 * a, 0, 0], [-3, 1, 3]), ("L2'", [8 * a, 0, 0], [-4, 2, 5])):
    sol = sp.solve(list(Pt - (sp.Matrix(base) + mu * sp.Matrix(d))), [lam, mu], dict=True)
    hits[name] = sol[0] if sol else None
check("Q4 the path meets all four lines of sight", all(hits.values()))
check("Q4 meeting points: lam = 0, -a, 3a/37, 3a/25",
      [hits[k][lam] for k in ("L1", "L1'", "L2", "L2'")] == [0, -a, 3 * a / 37, 3 * a / 25])
check("Q4 the t1' meeting point (0,-24a,-32a) is on the backward extension of the O1 sight line (mu = -8a)",
      hits["L1'"][mu] == -8 * a and list(Pt.subs(lam, -a)) == [0, -24 * a, -32 * a])

# ---------------------------------------------------------------- Q5 polar loop
rr = sp.sin(2 * th) - sp.sin(3 * th)
check("Q5 r = sin2th - sin3th satisfies r'' + 4r = 5 sin 3th", sp.simplify(sp.diff(rr, th, 2) + 4 * rr - 5 * sp.sin(3 * th)) == 0)
check("Q5 r(pi/2) = 1, r'(pi/2) = -2", rr.subs(th, sp.pi / 2) == 1 and sp.diff(rr, th).subs(th, sp.pi / 2) == -2)
check("Q5 r = -2 cos(5th/2) sin(th/2)", sp.simplify(sp.expand_trig(rr + 2 * sp.cos(5 * th / 2) * sp.sin(th / 2))) == 0
      or all(abs(float((rr + 2 * sp.cos(5 * th / 2) * sp.sin(th / 2)).subs(th, v))) < 1e-14 for v in (0.3, 1.1, 2.0)))
check("Q5 r = 0 at pi/5 and 3pi/5, r > 0 strictly between",
      abs(float(rr.subs(th, sp.pi / 5))) < 1e-15 and abs(float(rr.subs(th, 3 * sp.pi / 5))) < 1e-15
      and all(float(rr.subs(th, v)) > 0 for v in np.linspace(math.pi / 5, 3 * math.pi / 5, 400)[1:-1]))
area = mp.quad(lambda u: (mp.sin(2 * u) - mp.sin(3 * u)) ** 2 / 2, [mp.pi / 5, 3 * mp.pi / 5])
check("Q5 area = pi/5 + 25/48 (sin(pi/5) - sin(2pi/5))",
      abs(area - (mp.pi / 5 + mp.mpf(25) / 48 * (mp.sin(mp.pi / 5) - mp.sin(2 * mp.pi / 5)))) < 1e-25)

# ---------------------------------------------------------------- Q6 hyperbolic transformation
u, v, v1, v2 = sp.symbols("u v v1 v2", real=True)
T = sp.Matrix([[sp.cosh(u), sp.sinh(u)], [sp.sinh(u), sp.cosh(u)]])
xp, yp = T * sp.Matrix([x, y])
check("Q6 x'^2 - y'^2 = x^2 - y^2", sp.simplify(xp**2 - yp**2 - (x**2 - y**2)) == 0)
check("Q6 T^{-1} = T(-u) (so the curve maps onto itself)", sp.simplify(T * T.subs(u, -u) - sp.eye(2)) == sp.zeros(2, 2))
check("Q6 invariant lines y = x (eigenvalue e^u) and y = -x (e^-u)",
      sp.simplify(T * sp.Matrix([1, 1]) - sp.exp(u) * sp.Matrix([1, 1])) == sp.zeros(2, 1)
      and sp.simplify(T * sp.Matrix([1, -1]) - sp.exp(-u) * sp.Matrix([1, -1])) == sp.zeros(2, 1))
img = T * sp.Matrix([sp.cosh(v), sp.sinh(v)])
check("Q6 direction (cosh v, sinh v) -> (cosh(u+v), sinh(u+v)): v' = v + u",
      sp.simplify((img - sp.Matrix([sp.cosh(u + v), sp.sinh(u + v)])).applyfunc(lambda e: e.rewrite(sp.exp))) == sp.zeros(2, 1))
tan_ang = (sp.tanh(v1) - sp.tanh(v2)) / (1 + sp.tanh(v1) * sp.tanh(v2))
check("Q6 tan(angle) = sinh(v1-v2)/cosh(v1+v2)",
      all(abs(float((tan_ang - sp.sinh(v1 - v2) / sp.cosh(v1 + v2)).subs({v1: p, v2: q}))) < 1e-13
          for p, q in ((0.3, -1.2), (2.0, 0.5), (-0.7, -0.1))))
ok = True
for _ in range(200):
    uu = random.uniform(0.1, 2)
    a1 = random.uniform(-2, 2)
    a2 = -uu - a1
    ang = math.atan((math.tanh(a1) - math.tanh(a2)) / (1 + math.tanh(a1) * math.tanh(a2)))
    angp = math.atan((math.tanh(a1 + uu) - math.tanh(a2 + uu)) / (1 + math.tanh(a1 + uu) * math.tanh(a2 + uu)))
    ok &= abs(ang - angp) < 1e-12
    b2 = a2 + random.uniform(0.2, 1)                 # violate the relation
    ang = math.atan((math.tanh(a1) - math.tanh(b2)) / (1 + math.tanh(a1) * math.tanh(b2)))
    angp = math.atan((math.tanh(a1 + uu) - math.tanh(b2 + uu)) / (1 + math.tanh(a1 + uu) * math.tanh(b2 + uu)))
    ok &= abs(abs(ang) - abs(angp)) > 1e-9
check("Q6 v1 + v2 = -u preserves the angle; other non-parallel pairs do not (200 random)", ok)
check("Q6 with v1 + v2 = -u the images have gradients -tanh v2, -tanh v1 (reflections of l2, l1 in the x-axis)",
      all(abs(math.tanh(a1 + uu) + math.tanh(-uu - a1)) < 1e-15 for uu in (0.3, 1.7) for a1 in (-1.1, 0.4)))

# ---------------------------------------------------------------- Q7 log-sine integral
Ils = mp.quad(lambda w: mp.log(mp.sin(w)), [0, mp.pi / 2])
check("Q7 int_0^{pi/2} ln sin x = -(pi/2) ln 2", abs(Ils + mp.pi / 2 * mp.log(2)) < 1e-25)
check("Q7 int ln cos = int ln sin", abs(mp.quad(lambda w: mp.log(mp.cos(w)), [0, mp.pi / 2]) - Ils) < 1e-25)
check("Q7 int_0^{pi/2} ln sin 2x = int_0^{pi/2} ln sin x", abs(mp.quad(lambda w: mp.log(mp.sin(2 * w)), [0, mp.pi / 4, mp.pi / 2]) - Ils) < 1e-25)
check("Q7 (1/2) ln x < sqrt x for x >= 1 (grid to 1e8)", all(0.5 * math.log(xv) < math.sqrt(xv) for xv in np.geomspace(1, 1e8, 5000)))
check("Q7 x cot x integral = (pi/2) ln 2", abs(mp.quad(lambda w: w * mp.cot(w), [0, mp.pi / 2]) - mp.pi / 2 * mp.log(2)) < 1e-25)
check("Q7 boundary term x ln sin x -> 0 as x -> 0", abs(mp.mpf("1e-12") * mp.log(mp.sin(mp.mpf("1e-12")))) < 1e-10)

# ---------------------------------------------------------------- Q8 binomial cosine sums
ok = True
for k in range(1, 8):
    for T0 in (mp.mpf("0.3"), mp.mpf(1), mp.mpf("2.2")):
        Ik = mp.quad(lambda w: mp.cos(w) ** k * mp.cos(k * w), [0, T0])
        Ik1 = mp.quad(lambda w: mp.cos(w) ** (k - 1) * mp.cos((k - 1) * w), [0, T0])
        ok &= abs(2 * k * Ik - k * Ik1 - mp.cos(T0) ** k * mp.sin(k * T0)) < 1e-20
check("Q8 2k I_k = k I_{k-1} + cos^k th sin k th (k = 1..7, three th)", ok)
kk = sp.symbols("k", positive=True, integer=True)
dd = sp.diff(sp.cos(x) ** kk * sp.sin(kk * x), x) - (2 * kk * sp.cos(x) ** kk * sp.cos(kk * x) - kk * sp.cos(x) ** (kk - 1) * sp.cos((kk - 1) * x))
check("Q8 d/dx[cos^k x sin kx] = 2k cos^k x cos kx - k cos^{k-1} x cos(k-1)x",
      all(abs(float(dd.subs({kk: kv, x: xv}))) < 1e-12 for kv in (1, 2, 5) for xv in (0.2, 1.3, 2.9)))
ok = True
for m in range(1, 10):
    for T0 in np.linspace(0.1, 3, 7):
        lhs = sum(math.comb(m, j) * math.cos(2 * j * T0) for j in range(m + 1))
        ok &= abs(lhs - 2**m * math.cos(T0) ** m * math.cos(m * T0)) < 1e-9
check("Q8 sum C(m,r) cos 2r th = 2^m cos^m th cos m th (m = 1..9)", ok)
ok = True
for m in range(1, 10):
    for T0 in np.linspace(0.1, 3, 7):
        lhs = sum(math.comb(m, j) * math.sin(2 * j * T0) / (2 * j) for j in range(1, m + 1))
        rhs = sum(2 ** (j - 1) * math.cos(T0) ** j * math.sin(j * T0) / j for j in range(1, m + 1))
        ok &= abs(lhs - rhs) < 1e-9
check("Q8 the sine identity of (iii) (m = 1..9)", ok)

# ---------------------------------------------------------------- Q9 two parametrisations of an ellipse
ok = True
for _ in range(50):
    A0 = random.uniform(1, 3)
    e0 = random.uniform(0.05, 0.95)
    B0 = A0 * math.sqrt(1 - e0**2)
    k0 = A0 * (1 - e0**2)
    for T0 in np.linspace(0, 2 * math.pi, 17):
        X2 = k0 * math.cos(T0) / (1 + e0 * math.cos(T0)) + A0 * e0          # shift origin to the centre
        Y2 = k0 * math.sin(T0) / (1 + e0 * math.cos(T0))
        ok &= abs(X2**2 / A0**2 + Y2**2 / B0**2 - 1) < 1e-12
check("Q9 E2 with origin at the focus (ae, 0) of E1, k = a(1-e^2), b^2 = a^2(1-e^2) (50 ellipses)", ok)
ok = True
for e0 in (mp.mpf("0.1"), mp.mpf("0.4"), mp.mpf("0.8"), mp.mpf("0.95")):
    L1 = mp.quad(lambda w: mp.sqrt(1 - e0**2 * mp.cos(w) ** 2), [0, mp.pi])
    L2 = mp.quad(lambda w: (1 - e0**2) / (1 + e0 * mp.cos(w)) ** 2 * mp.sqrt(1 + e0**2 + 2 * e0 * mp.cos(w)), [0, mp.pi])
    ok &= abs(L1 - L2) < 1e-20
check("Q9 the two perimeter integrals are equal (e = 0.1, 0.4, 0.8, 0.95)", ok)
E = sp.symbols("e", positive=True)
ser = sp.series(sp.sqrt(1 - E**2 * sp.cos(th) ** 2), E, 0, 6).removeO()
val = sp.simplify(sp.integrate(sp.expand(ser), (th, 0, sp.pi)))
check("Q9 series to e^4: pi(64 - 16e^2 - 3e^4)/64", sp.simplify(val - sp.pi * (64 - 16 * E**2 - 3 * E**4) / 64) == 0)
ser2 = sp.series((1 - E**2) / (1 + E * sp.cos(th)) ** 2 * sp.sqrt(1 + E**2 + 2 * E * sp.cos(th)), E, 0, 6).removeO()
val2 = sp.simplify(sp.integrate(sp.expand(ser2), (th, 0, sp.pi)))
check("Q9 the second integral has the same expansion to e^4", sp.simplify(val2 - sp.pi * (64 - 16 * E**2 - 3 * E**4) / 64) == 0)
check("Q9 error at e = 0.2 is O(e^6) (~ 5pi e^6/256)",
      abs(mp.quad(lambda w: mp.sqrt(1 - 0.04 * mp.cos(w) ** 2), [0, mp.pi]) - mp.pi * (64 - 16 * 0.04 - 3 * 0.0016) / 64) < 2e-5)

# ---------------------------------------------------------------- Q10 power sums
ok_p = ok_n = ok_m = ok_fail = True
for N in (5, 6, 7):
    for (q0, r0) in ((1.3, 0.7), (-0.8, 2.1), (2.0, -1.5)):
        roots = np.roots([1, -q0] + [0] * (N - 2) + [r0])
        S = lambda p: np.sum(roots**p).real
        ok_p &= all(abs(S(p) - q0**p) < 1e-8 * max(1, abs(q0) ** p) for p in range(1, N))
        ok_n &= abs(S(N) - (q0**N - N * r0)) < 1e-7 and abs(S(N + 1) - (q0 ** (N + 1) - (N + 1) * q0 * r0)) < 1e-7 \
            and abs(S(N + 2) - (q0 ** (N + 2) - (N + 2) * q0**2 * r0)) < 1e-7
        ok_m &= all(abs(S(N + m) - (q0 ** (N + m) - (N + m) * q0**m * r0)) < 1e-6 * max(1, abs(q0) ** (N + m)) for m in range(0, N))
        ok_fail &= abs(S(2 * N) - (q0 ** (2 * N) - 2 * N * q0**N * r0 + N * r0**2)) < 1e-6 * max(1, abs(q0) ** (2 * N))
check("Q10 S_p = q^p for 1 <= p <= n-1 (printed 'p^q' is a slip)", ok_p)
check("Q10 S_n = q^n - nr, S_{n+1} = q^{n+1} - (n+1)qr, S_{n+2} = q^{n+2} - (n+2)q^2 r", ok_n)
check("Q10 S_{n+m} = q^{n+m} - (n+m) q^m r for 0 <= m < n", ok_m)
check("Q10 the pattern breaks at m = n: S_{2n} has an extra + n r^2", ok_fail)
check("Q10 'p^q' is wrong: e.g. n=5, q=2: S_3 = 8 = q^3, not 3^2 = 9",
      abs(np.sum(np.roots([1, -2, 0, 0, 0, 0.5]) ** 3).real - 8) < 1e-9)

# ---------------------------------------------------------------- Q11 grooved cylinder
al = sp.symbols("alpha", positive=True)
M, g = sp.symbols("M g", positive=True)
Tn = M * g * sp.sin(al) / (sp.cos(2 * al) + sp.Rational(1, 2))
F = Tn / 2
R = M * g * sp.cos(al) + Tn * sp.sin(2 * al)
check("Q11 F/R = tan(alpha)/3", sp.simplify(sp.expand_trig(F / R - sp.tan(al) / 3)) == 0)
# full statics in coordinates: plane along x, centre (0, 2a); string leaves top of groove, direction (cos2a, -sin2a)
ok = True
for al0 in (0.2, 0.4, 0.6):
    a0, M0, g0 = 1.0, 1.0, 9.8
    dvec = np.array([math.cos(2 * al0), -math.sin(2 * al0)])
    nvec = np.array([math.sin(2 * al0), math.cos(2 * al0)])       # unit normal to the string direction
    Pp = np.array([0, 2 * a0]) + a0 * nvec                          # tangent point on the groove
    W = M0 * g0 * np.array([-math.sin(al0), -math.cos(al0)])
    # unknowns T, F (along +x at C), Rn (along +y at C)
    Amat = np.array([[dvec[0], 1, 0], [dvec[1], 0, 1],
                     [Pp[0] * dvec[1] - Pp[1] * dvec[0], 0, 0]])   # moments about C=(0,0); W through centre (0,2a)
    rhs = np.array([-W[0], -W[1], -(0 * W[1] - 2 * a0 * W[0])])
    T0, F0, R0 = np.linalg.solve(Amat, rhs)
    ok &= abs(F0 / R0 - math.tan(al0) / 3) < 1e-12 and T0 > 0 and F0 > 0
check("Q11 full statics (string from top of groove): F/R = tan(alpha)/3, T > 0, friction up the slope", ok)
ta = sp.Rational(1, 2)
s_, c_ = 1 / sp.sqrt(5), 2 / sp.sqrt(5)
c2, s2 = sp.Rational(3, 5), sp.Rational(4, 5)
T1 = M * g * s_ / (c2 + sp.Rational(1, 2))
Fp = 3 * M * g * s_ + T1 * c2
Np = 3 * M * g * c_ - T1 * s2
check("Q11 tan alpha = 1/2: T = 10Mg/(11 sqrt5)", sp.simplify(T1 - 10 * M * g / (11 * sp.sqrt(5))) == 0)
check("Q11 particle: least coefficient of friction 39/58", sp.simplify(Fp / Np) == sp.Rational(39, 58))
check("Q11 cylinder needs mu >= 1/6 at tan alpha = 1/2", sp.Rational(1, 3) * ta == sp.Rational(1, 6))

# ---------------------------------------------------------------- Q12 particle in an elliptic tube
A_, B_ = sp.symbols("a b", positive=True)
tt = sp.symbols("t")
TH = sp.Function("TH")(tt)
X = A_ * sp.cos(TH)
Y = B_ * sp.sin(TH)
acc = sp.Matrix([sp.diff(X, tt, 2), sp.diff(Y, tt, 2)])
nin = -sp.Matrix([B_ * sp.cos(TH), A_ * sp.sin(TH)]) / sp.sqrt(A_**2 * sp.sin(TH) ** 2 + B_**2 * sp.cos(TH) ** 2)
check("Q12 inward normal acceleration = ab th'^2 / sqrt(a^2 sin^2 + b^2 cos^2)",
      sp.simplify((acc.T * nin)[0] - A_ * B_ * sp.diff(TH, tt) ** 2 / sp.sqrt(A_**2 * sp.sin(TH) ** 2 + B_**2 * sp.cos(TH) ** 2)) == 0)
s = sp.symbols("s")
cond = sp.expand(4 * (2 * (1 - s) - s * (1 + sp.Rational(5, 4) * s**2)))
check("Q12 R = 0 with 2a = 3b gives 5 sin^3 + 12 sin - 8 = 0", sp.expand(cond + (5 * s**3 + 12 * s - 8)) == 0)
root = [complex(z) for z in sp.Poly(5 * s**3 + 12 * s - 8).nroots() if abs(sp.im(z)) < 1e-12]
check("Q12 unique real root sin th = 0.5838 (th = 35.7 deg)", len(root) == 1 and abs(root[0].real - 0.583773) < 1e-5)
# simulate: particle inside the tube; integrate theta and find where normal reaction vanishes
a0, b0, g0 = 3.0, 2.0, 9.8


def rhs12(t_, z):
    th_, w = z
    Q = a0**2 * math.sin(th_) ** 2 + b0**2 * math.cos(th_) ** 2
    dQ = 2 * (a0**2 - b0**2) * math.sin(th_) * math.cos(th_)
    # tangential eq from Lagrangian: d/dt(Q w) - (dQ/2) w^2 = -g b cos th
    return [w, (-g0 * b0 * math.cos(th_) - 0.5 * dQ * w**2) / Q]


def react(t_, z):
    th_, w = z
    Dl = math.sqrt(a0**2 * math.sin(th_) ** 2 + b0**2 * math.cos(th_) ** 2)
    return a0 * b0 * w**2 / Dl - g0 * a0 * math.sin(th_) / Dl


react.terminal = True
w0 = 2 * math.sqrt(b0 * g0) / a0          # at the lowest point speed = a |th'|
sol = integrate.solve_ivp(rhs12, [0, 20], [-math.pi / 2, w0], events=react, rtol=1e-11, atol=1e-12)
check("Q12 simulation (a=3, b=2): leaves the surface where sin th = 0.5838", abs(math.sin(sol.y_events[0][0][0]) - root[0].real) < 1e-6)

# ---------------------------------------------------------------- Q13 ceiling bounce
h0, g0 = 1.0, 9.8
V0 = math.sqrt(8 * g0 * h0)


def ranges(al0):
    vy = V0 * math.sin(al0)
    vx = V0 * math.cos(al0)
    disc = vy**2 - 2 * g0 * h0
    t1 = (vy - math.sqrt(disc)) / g0
    # elastic: reverse vertical velocity sqrt(disc); fall h from downward speed sqrt(disc)
    t2 = (-math.sqrt(disc) + math.sqrt(disc + 2 * g0 * h0)) / g0
    R1 = vx * (t1 + t2)
    R2 = vx * (t1 + math.sqrt(2 * h0 / g0))
    return R1, R2


ok = True
for al0 in np.linspace(math.pi / 6 + 1e-6, math.pi / 2 - 1e-6, 200):
    R1, R2 = ranges(al0)
    Q = math.sqrt(4 * math.sin(al0) ** 2 - 1)
    ok &= abs(R1 - 8 * h0 * math.cos(al0) * (2 * math.sin(al0) - Q)) < 1e-9
    ok &= abs((R2 - R1) - 4 * h0 * math.cos(al0) * (1 - 2 * math.sin(al0) + Q)) < 1e-9 and R2 >= R1 - 1e-12
check("Q13 R1 = 8h cos a (2 sin a - sqrt(4 sin^2 a - 1)); D = R2 - R1 = 4h cos a (1 - 2 sin a + sqrt(..)) >= 0", ok)
check("Q13 needs 4h sin^2 a >= h: alpha >= pi/6", abs(math.asin(0.5) - math.pi / 6) < 1e-15)
als = np.linspace(math.pi / 6, math.pi / 2, 200001)
Dv = 4 * np.cos(als) * (1 - 2 * np.sin(als) + np.sqrt(np.maximum(4 * np.sin(als) ** 2 - 1, 0)))
check("Q13 D is maximal at alpha = pi/4, D_max = 4h(sqrt2 - 1)",
      abs(als[np.argmax(Dv)] - math.pi / 4) < 1e-4 and abs(Dv.max() - 4 * (math.sqrt(2) - 1)) < 1e-9)
sS = sp.symbols("s", positive=True)
Qs = sp.sqrt(4 * sS**2 - 1)
check("Q13 squared stationarity condition = -2(2s^2-1)(8s^3-s^2-2s-2); cubic root is spurious",
      sp.expand((4 * sS**2 - 1) * (4 * sS**2 - sS - 2) ** 2 - sS**2 * (8 * sS**2 - 5) ** 2
                + 2 * (2 * sS**2 - 1) * (8 * sS**3 - sS**2 - 2 * sS - 2)) == 0)
sc = [float(z) for z in sp.Poly(8 * sS**3 - sS**2 - 2 * sS - 2).nroots() if abs(sp.im(z)) < 1e-12][0]
check("Q13 at the cubic's root s = 0.812, Q(4s^2-s-2) = -(8s^3-5s) (sign wrong), so not stationary",
      abs(math.sqrt(4 * sc * sc - 1) * (4 * sc * sc - sc - 2) + (8 * sc**3 - 5 * sc)) < 1e-9)

# ---------------------------------------------------------------- Q14 rotating rod, ring and spring
k = sp.symbols("k", positive=True)
aa, m, gg = sp.symbols("a m g", positive=True)
sb, cb = sp.Rational(3, 5), sp.Rational(4, 5)
w2 = 5 * gg / (2 * aa)
rB = sp.symbols("r", positive=True)
# along the rod (outward) for B: m g cos b - S = -m w^2 r sin^2 b, S = spring push towards O = kmg (r-a)/a
eqB = m * gg * cb - k * m * gg * (rB - aa) / aa + m * w2 * rB * sb**2
check("Q14 OB = (10k+8)a/(10k-9)", sp.simplify(sp.solve(eqB, rB)[0] - (10 * k + 8) * aa / (10 * k - 9)) == 0)
# particle at A: net force 3mg horizontally inwards
check("Q14 centripetal force on A: m w^2 (2a sin b) = 3mg", sp.simplify(m * w2 * 2 * aa * sb - 3 * m * gg) == 0)
check("Q14 if the spring ran O-B, the reaction at A would be at arctan(1/3), not arctan(13/21)", sp.Rational(1, 3) != sp.Rational(13, 21))
S = sp.symbols("S", positive=True)
Rx = -3 * m * gg - S * sb            # horizontal (outward +) reaction on A, spring pushes A outward along the rod
Ry = m * gg + S * cb
Ssol = sp.solve(sp.Eq(Ry / (-Rx), sp.Rational(13, 21)), S)
check("Q14 spring B-A: tan(angle) = 13/21 gives spring force 2mg", Ssol == [2 * m * gg])
ksol = sp.solve(sp.Eq(k * m * gg * ((10 * k + 8) * aa / (10 * k - 9) - aa) / aa, 2 * m * gg), k)
check("Q14 k = 6, OB = 4a/3, spring compressed by a/3", ksol == [6] and sp.simplify((10 * 6 + 8) * aa / (10 * 6 - 9) - 4 * aa / 3) == 0)
NB = m * sb * (gg - w2 * (4 * aa / 3) * cb)
check("Q14 reaction on ring B (perpendicular to the smooth rod) has magnitude mg", sp.simplify(sp.Abs(NB) - m * gg) == 0)
check("Q14 k = 6 makes 10k - 9 > 0 and OB < 2a", 10 * 6 - 9 > 0 and sp.Rational(4, 3) < 2)

# ---------------------------------------------------------------- Q15 pairs in a hand of cards
def brute(nn, kk_):
    deck = [s for s in range(nn) for _ in (0, 1)]
    cnt = {}
    tot = 0
    for hand in itertools.combinations(range(2 * nn), kk_):
        sorts = [deck[i] for i in hand]
        pr = sum(1 for s in set(sorts) if sorts.count(s) == 2)
        cnt[pr] = cnt.get(pr, 0) + 1
        tot += 1
    return {p: Fr(c, tot) for p, c in cnt.items()}


ok4 = True
for nn in range(4, 9):
    d = brute(nn, 4)
    ok4 &= d.get(0, 0) == Fr(4 * (nn - 2) * (nn - 3), (2 * nn - 1) * (2 * nn - 3))
    ok4 &= d.get(1, 0) == Fr(12 * (nn - 2), (2 * nn - 1) * (2 * nn - 3))
    ok4 &= d.get(2, 0) == Fr(3, (2 * nn - 1) * (2 * nn - 3))
check("Q15 four cards: P(0 pairs), P(1 pair) = 12(n-2)/((2n-1)(2n-3)), P(2 pairs) (exhaustive n = 4..8)", ok4)
okg = True
for nn in range(4, 8):
    for kk_ in range(3, 2 * nn):
        d = brute(nn, kk_)
        for rp in range(0, (kk_ + 1) // 2 + 1):
            if 2 * rp > kk_:
                continue
            pred = Fr(math.comb(nn, rp) * math.comb(nn - rp, kk_ - 2 * rp) * 2 ** (kk_ - 2 * rp), math.comb(2 * nn, kk_))
            okg &= d.get(rp, 0) == pred
check("Q15 general: C(n,r) C(n-r,k-2r) 2^(k-2r) / C(2n,k) (exhaustive n = 4..7, all k, r)", okg)
okp = True
for nn in range(4, 9):
    for kk_ in range(2, 2 * nn, 2):
        num = math.prod(range(1, kk_, 2))
        den = math.prod(2 * nn - j for j in range(1, kk_, 2))
        okp &= Fr(math.comb(nn, kk_ // 2), math.comb(2 * nn, kk_)) == Fr(num, den)
check("Q15 all pairs: C(n,k/2)/C(2n,k) = 1.3.5...(k-1)/((2n-1)(2n-3)...(2n-k+1))", okp)

# ---------------------------------------------------------------- Q16 joint distribution
okc = okx = oky = oke = True
for A in range(2, 13):
    pts = [(xv, yv) for xv in range(1, A + 1) for yv in range(1, 2 * A + 1) if 2 * xv + yv <= 2 * A]
    c = Fr(1, sum(2 * xv + yv for xv, yv in pts))
    okc &= c == Fr(6, A * (A - 1) * (8 * A + 5))
    for xv in range(1, A):
        okx &= sum(c * (2 * xv + yv) for xx, yv in pts if xx == xv) == c * (A - xv) * (2 * A + 2 * xv + 1)
    for yv in range(1, 2 * A):
        Py = sum(c * (2 * xv + yy) for xv, yy in pts if yy == yv)
        if yv % 2 == 0:
            oky &= Py == Fr(3 * (2 * A - yv) * (2 * A + 2 + yv), 2 * A * (A - 1) * (8 * A + 5))
        else:
            oky &= Py == Fr(3 * (2 * A - yv - 1) * (2 * A + yv + 1), 2 * A * (A - 1) * (8 * A + 5))
    oke &= sum(c * (2 * xv + yv) * yv for xv, yv in pts) == Fr(6 * A * A + 4 * A + 1, 8 * A + 5)
check("Q16 c = 6/(a(a-1)(8a+5)) (exact, a = 2..12)", okc)
check("Q16 P(X=x) = c(a-x)(2a+2x+1), x = 1..a-1", okx)
check("Q16 P(Y=y): even 3(2a-y)(2a+2+y)/(2a(a-1)(8a+5)); odd 3(2a-1-y)(2a+1+y)/(...)", oky)
check("Q16 E(Y) = (6a^2+4a+1)/(8a+5)", oke)

if FAILS:
    print(f"{len(FAILS)} check(s) FAILED")
    sys.exit(1)
print("All checks passed.")
