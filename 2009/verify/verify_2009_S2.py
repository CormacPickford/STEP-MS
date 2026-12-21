"""Independent checks of the answers in the 2009 STEP II mark scheme.

Run:  python3 2009/verify/verify_2009_S2.py
Each check prints PASS/FAIL; the script exits non-zero if any check fails.
"""
import math
import sys
from fractions import Fraction as Fr

import numpy as np
import sympy as sp
from scipy import integrate
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from scipy.stats import norm

FAILS = []
rng = np.random.default_rng(2009)


def check(name, cond):
    print(("PASS  " if cond else "FAIL  ") + name)
    if not cond:
        FAILS.append(name)


# ---------------- Q1 ----------------
def corners(u, v):
    # x^8 - u x^4 + v^4 = 0
    a4 = (u + math.sqrt(u * u - 4 * v ** 4)) / 2
    b4 = (u - math.sqrt(u * u - 4 * v ** 4)) / 2
    return a4 ** 0.25, b4 ** 0.25


al, be = corners(81, 4)
check("Q1 A on both curves (u=81, v=4)", abs(al ** 4 + be ** 4 - 81) < 1e-9 and abs(al * be - 4) < 1e-9)
A, B, C, D = (al, be), (be, al), (-al, -be), (-be, -al)
for P in (B, C, D):
    check(f"Q1 {P} on both curves", abs(P[0] ** 4 + P[1] ** 4 - 81) < 1e-9 and abs(P[0] * P[1] - 4) < 1e-9)
angs = [math.atan2(P[1], P[0]) % (2 * math.pi) for P in (A, B, C, D)]
check("Q1 A,B,C,D anticlockwise", angs == sorted(angs))


def grad(P, Q):
    return (Q[1] - P[1]) / (Q[0] - P[0])


check("Q1 gradients CB = DA = 1", abs(grad(C, B) - 1) < 1e-12 and abs(grad(D, A) - 1) < 1e-12)
check("Q1 gradients BA = DC = -1", abs(grad(B, A) + 1) < 1e-12 and abs(grad(D, C) + 1) < 1e-12)
area = math.dist(C, B) * math.dist(B, A)
check("Q1 lengths", abs(math.dist(C, B) - (al + be) * math.sqrt(2)) < 1e-12 and abs(math.dist(B, A) - (al - be) * math.sqrt(2)) < 1e-12)
check("Q1 area = 2(a^2-b^2) = 14", abs(area - 2 * (al ** 2 - be ** 2)) < 1e-9 and abs(area - 14) < 1e-9)
ok = True
for _ in range(200):
    v = rng.uniform(0.1, 3)
    u = 2 * v * v + rng.uniform(0.01, 50)
    a_, b_ = corners(u, v)
    ok &= abs(2 * (a_ ** 2 - b_ ** 2) - 2 * math.sqrt(u - 2 * v * v)) < 1e-7
check("Q1 area = 2 sqrt(u - 2v^2) for 200 random u > 2v^2", ok)

# ---------------- Q2 ----------------
X, A_ = sp.symbols("x a", positive=True)
xs = sp.symbols("x", real=True)
ycurve = A_ ** sp.sin(sp.pi * sp.exp(xs))
dy = sp.diff(ycurve, xs)
ok = True
for nn in range(8):
    x0 = sp.log(sp.Rational(2 * nn + 1, 2))
    ok &= sp.simplify(dy.subs(xs, x0)) == 0
    yv = sp.simplify(ycurve.subs(xs, x0))
    ok &= sp.simplify(yv - (A_ if nn % 2 == 0 else 1 / A_)) == 0
check("Q2 stationary points x=ln(n+1/2), y = a (n even), 1/a (n odd)", ok)
ser = sp.series(ycurve, xs, 0, 2).removeO()
check("Q2 y = 1 - pi x ln a + O(x^2)", sp.simplify(ser - (1 - sp.pi * xs * sp.log(A_))) == 0)
ok = True
okex = True
for av in (1.5, 2.0, 5.0):
    for kk in range(1, 9):
        x1, x2, x3 = math.log(2 * kk - 1.5), math.log(2 * kk - 0.5), math.log(2 * kk + 0.5)
        trap = 0.5 * (av + 1 / av) * (x2 - x1) + 0.5 * (av + 1 / av) * (x3 - x2)
        closed = (av * av + 1) / (2 * av) * math.log(1 + 1 / (kk - 0.75))
        ok &= abs(trap - closed) < 1e-12
        exact = integrate.quad(lambda t: av ** math.sin(math.pi * math.exp(t)), x1, x3, limit=200)[0]
        okex &= exact > 0 and abs(exact - closed) / exact < 0.5
check("Q2 trapezia = (a^2+1)/(2a) ln(1+1/(k-3/4)) for k=1..8, a=1.5,2,5", ok)
check("Q2 approximation within 50% of the exact area (sanity)", okex)

# ---------------- Q3 ----------------
xs3 = sp.symbols("x", real=True)
ident = sp.tan(sp.pi / 4 - xs3 / 2) - (1 / sp.cos(xs3) - sp.tan(xs3))
check("Q3 (*) at 50 random points", all(abs(float(ident.subs(xs3, val))) < 1e-10 for val in rng.uniform(-1.5, 1.5, 50)))
check("Q3 (*) symbolically", sp.simplify(sp.expand_trig(ident.rewrite(sp.sin))) == 0 or sp.simplify(ident) == 0)
r2, r3, r6 = sp.sqrt(2), sp.sqrt(3), sp.sqrt(6)
check("Q3 tan(pi/8) = sqrt2 - 1", sp.simplify(sp.tan(sp.pi / 8) - (r2 - 1)) == 0)
f1 = (r3 + r2 - 1) / (r3 - r6 + 1)
T = 2 + r2 + r3 + r6
check("Q3 tan(11pi/24) = first form", abs(sp.N(sp.tan(11 * sp.pi / 24) - f1, 30)) < 1e-25)
check("Q3 first form = 2+sqrt2+sqrt3+sqrt6 (exact)", sp.expand((r3 - r6 + 1) * T - (r3 + r2 - 1)) == 0)
check("Q3 (ii) working: first rationalisation", sp.expand((r3 + r2 - 1) * (r3 + 1 + r6) - (2 + 4 * r2 + 2 * r3)) == 0 and sp.expand((r3 + 1) ** 2 - 6 - (2 * r3 - 2)) == 0)
check("Q3 (ii) working: second", sp.expand((1 + 2 * r2 + r3) * (r3 + 1) - (4 + 2 * r2 + 2 * r3 + 2 * r6)) == 0)
check("Q3 t^2 = 15+10sqrt2+8sqrt3+6sqrt6", sp.expand(T ** 2 - (15 + 10 * r2 + 8 * r3 + 6 * r6)) == 0)
check("Q3 tan(pi/48) closed form", abs(sp.N(sp.tan(sp.pi / 48) - (sp.sqrt(16 + 10 * r2 + 8 * r3 + 6 * r6) - T), 30)) < 1e-25)

# ---------------- Q4 ----------------
z = sp.symbols("z")
p4 = sp.Rational(1, 128) * (35 * z**9 - 180 * z**7 + 378 * z**5 - 420 * z**3 + 315 * z)
check("Q4 (x-1)^5 | p-1", sp.rem(sp.Poly(p4 - 1, z), sp.Poly((z - 1) ** 5, z)).is_zero)
check("Q4 (x+1)^5 | p+1", sp.rem(sp.Poly(p4 + 1, z), sp.Poly((z + 1) ** 5, z)).is_zero)
check("Q4 p' = 315/128 (x^2-1)^4", sp.expand(sp.diff(p4, z) - sp.Rational(315, 128) * (z**2 - 1) ** 4) == 0)
cs = sp.symbols("c0:10")
gen = sum(cs[i] * z**i for i in range(10))
eqs = [sp.diff(gen - 1, z, j).subs(z, 1) for j in range(5)] + [sp.diff(gen + 1, z, j).subs(z, -1) for j in range(5)]
sol = sp.solve(eqs, cs, dict=True)
check("Q4 unique degree-9 solution equals p", len(sol) == 1 and sp.expand(gen.subs(sol[0]) - p4) == 0)

# ---------------- Q5 ----------------
sq = math.sqrt
i1 = integrate.quad(lambda s: (sq(s + 2 * sq(s - 1)) + sq(s - 2 * sq(s - 1))) / sq(s - 1), 5, 10)[0]
check("Q5 (i) = 10", abs(i1 - 10) < 1e-9)
curve = lambda s: sq(max(s - 2 * sq(s - 1), 0.0)) / sq(s - 1)
check("Q5 (ii) curve zero at x=2", abs(curve(2.0)) < 1e-12)
a2 = integrate.quad(curve, 1.25, 2, limit=200)[0] + integrate.quad(curve, 2, 10, limit=200)[0]
check("Q5 (ii) area = 17/4", abs(a2 - 4.25) < 1e-8)
i3 = integrate.quad(lambda s: (sq(s + 2 * sq(s - 1)) + sq(s - 2 * sq(s + 1) + 2)) / sq(s * s - 1), 1.25, 10)[0]
check("Q5 (iii) = 2(sqrt11+1)", abs(i3 - 2 * (sq(11) + 1)) < 1e-8)
ok = all(abs(sq(s - 2 * sq(s + 1) + 2) - (sq(s + 1) - 1)) < 1e-9 for s in rng.uniform(0, 20, 100))
check("Q5 sqrt(x-2sqrt(x+1)+2) = sqrt(x+1)-1 for x>=0", ok)

# ---------------- Q6 ----------------
F = [0, 1, 1]
while len(F) < 120:
    F.append(F[-1] + F[-2])
check("Q6 F3..F10", F[3:11] == [2, 3, 5, 8, 13, 21, 34, 55])
check("Q6 1/F_i > 1/(2F_{i-1}) for 4<=i<=60", all(2 * F[i - 1] > F[i] for i in range(4, 61)))
check("Q6 1/F_i <= 1/(2F_{i-2}) for 3<=i<=60 (strict i>=4)", F[3] == 2 * F[1] and all(F[i] > 2 * F[i - 2] for i in range(4, 61)))
S = float(sum(Fr(1, F[i]) for i in range(1, 110)))
lo1 = Fr(1) + 1 + Fr(1, 2) * 2
hi1 = 1 + Fr(1, 2) * 2 + 1 + Fr(1, 3) * 2
lo2 = 1 + 1 + Fr(1, 2) + Fr(1, 3) + Fr(1, 5) * 2
hi2 = 1 + 1 + Fr(1, 2) + Fr(1, 3) + Fr(1, 5) * 2 + Fr(1, 8) * 2
check("Q6 bounds 3, 11/3, 97/30, 209/60 exact", (lo1, hi1, lo2, hi2) == (3, Fr(11, 3), Fr(97, 30), Fr(209, 60)))
check("Q6 3.2 < 97/30 and 209/60 < 3.5", lo2 > Fr(16, 5) and hi2 < Fr(7, 2))
check("Q6 S = 3.35988566... within all bounds", abs(S - 3.359885666243177) < 1e-12 and lo2 < S < hi2)
check("Q6 'not enough' bounds 19/6 and 107/30", 1 + 1 + Fr(1, 2) + Fr(1, 3) * 2 == Fr(19, 6) and 1 + Fr(1, 2) + Fr(1, 5) * 2 + 1 + Fr(1, 3) * 2 == Fr(107, 30))
check("Q6 Alt 6.1 bound = 7/2", Fr(5, 2) + Fr(1, 3) / (1 - Fr(2, 3)) == Fr(7, 2) and all(2 * F[i + 1] > 3 * F[i] for i in range(4, 60)))

# ---------------- Q7 ----------------
nn7, aa7, bb7 = sp.symbols("n a b")
xx7 = sp.symbols("x")
y7 = (xx7 - aa7) ** nn7 * sp.exp(bb7 * xx7) * sp.sqrt(1 + xx7**2)
qgen = bb7 * xx7**3 + (nn7 + 1 - aa7 * bb7) * xx7**2 + (bb7 - aa7) * xx7 + (nn7 - aa7 * bb7)
target = (xx7 - aa7) ** (nn7 - 1) * sp.exp(bb7 * xx7) * qgen / sp.sqrt(1 + xx7**2)
ratio = sp.diff(y7, xx7) / target
ok = True
for _ in range(40):
    sub = {nn7: int(rng.integers(1, 9)), aa7: float(rng.uniform(-3, 3)), bb7: float(rng.uniform(-3, 3)), xx7: float(rng.uniform(-3, 3))}
    ok &= abs(float(ratio.subs(sub)) - 1) < 1e-9
check("Q7 general q(x) (40 random n, a, b, x)", ok)
check("Q7 general q(x) symbolically for n = 5", sp.simplify((sp.diff(y7, xx7) - target).subs(nn7, 5)) == 0)
ints = [
    ((xx7 - 4) ** 14 * sp.exp(4 * xx7) * (4 * xx7**3 - 1), (xx7 - 4) ** 15 * sp.exp(4 * xx7) * sp.sqrt(1 + xx7**2)),
    ((xx7 - 1) ** 21 * sp.exp(12 * xx7) * (12 * xx7**4 - xx7**2 - 11), (xx7 - 1) ** 23 * sp.exp(12 * xx7) * sp.sqrt(1 + xx7**2)),
    ((xx7 - 2) ** 6 * sp.exp(4 * xx7) * (4 * xx7**4 + xx7**3 - 2), xx7 * (xx7 - 2) ** 7 * sp.exp(4 * xx7) * sp.sqrt(1 + xx7**2)),
]
for lab, (num, ans) in zip(("i", "ii", "iii"), ints):
    check(f"Q7 ({lab}) derivative of answer = integrand", sp.simplify(sp.diff(ans, xx7) * sp.sqrt(1 + xx7**2) / num - 1) == 0)
check("Q7 (ii) factorisation", sp.expand((xx7 - 1) * (12 * xx7**3 + 12 * xx7**2 + 11 * xx7 + 11) - (12 * xx7**4 - xx7**2 - 11)) == 0)
check("Q7 (iii) decomposition", sp.expand((4 * xx7**4 - 7 * xx7**3 - 4 * xx7) + 2 * (4 * xx7**3 + 2 * xx7 - 1) - (4 * xx7**4 + xx7**3 - 2)) == 0
      and sp.expand((xx7 - 2) * (4 * xx7**3 + xx7**2 + 2 * xx7) - (4 * xx7**4 - 7 * xx7**3 - 4 * xx7)) == 0)

# ---------------- Q8 ----------------
ok_len = ok_line = True
for _ in range(100):
    A8, B8, C8 = rng.normal(size=(3, 2))
    lam8 = rng.uniform(0.05, 0.95)
    mu8 = 1 / lam8
    P8 = lam8 * A8 + (1 - lam8) * B8
    Q8 = mu8 * A8 + (1 - mu8) * C8
    ok_len &= abs(np.linalg.norm(Q8 - C8) - mu8 * np.linalg.norm(A8 - C8)) < 1e-9 and abs(np.linalg.norm(P8 - B8) - lam8 * np.linalg.norm(A8 - B8)) < 1e-9
    D8 = -A8 + B8 + C8
    u8, w8 = Q8 - P8, D8 - P8
    ok_line &= abs(u8[0] * w8[1] - u8[1] * w8[0]) < 1e-9 * (1 + np.linalg.norm(u8) * np.linalg.norm(w8))
check("Q8 CQ = mu AC, BP = lambda AB", ok_len)
check("Q8 D on PQ for 100 random configurations", ok_line)
L8, T8 = sp.symbols("lambda t")
coef = (T8 * L8 + (1 - T8) / L8, T8 * (1 - L8), (1 - T8) * (1 - 1 / L8))
check("Q8 t = 1/(1-lambda) gives (-1, 1, 1)", all(sp.simplify(c.subs(T8, 1 / (1 - L8)) - e) == 0 for c, e in zip(coef, (-1, 1, 1))))

# ---------------- Q9 ----------------
def poly_centroid(pts):
    A_ = cx = cy = Fr(0)
    for (x0, y0), (x1, y1) in zip(pts, pts[1:] + pts[:1]):
        cr = Fr(x0) * y1 - Fr(x1) * y0
        A_ += cr
        cx += (x0 + x1) * cr
        cy += (y0 + y1) * cr
    return A_ / 2, cx / (3 * A_), cy / (3 * A_)


trap = [(0, 0), (9, 0), (18, 40), (0, 40)]
area9, cx9, _ = poly_centroid(trap)
check("Q9 XY = 41", math.dist((9, 0), (18, 40)) == 41)
check("Q9 (i) area 540, centroid 7 from OZ", area9 == 540 and cx9 == 7)
ok = True
for dd in range(1, 51):
    num = 2 * 540 * 7 + 41 * dd * Fr(27, 2) + 9 * dd * Fr(9, 2)
    den = 1080 + 90 * dd
    ok &= num / den == Fr(3 * (140 + 11 * dd), 5 * (12 + dd))
check("Q9 (ii) empty tank formula, d = 1..50", ok)
kk9 = sp.symbols("k", positive=True)
xf = (2880 * sp.Rational(27, 4) + 10800 * kk9 * 7) / (2880 + 10800 * kk9)
check("Q9 (ii) filled d=20: (27+105k)/(4+15k)", sp.simplify(xf - (27 + 105 * kk9) / (4 + 15 * kk9)) == 0 and Fr(3 * 360, 5 * 32) == Fr(27, 4))

# ---------------- Q10 ----------------
m1, m2, m3, m4, e10, u10, w1, w2 = sp.symbols("m1 m2 m3 m4 e u w1 w2", positive=True)
s10 = sp.solve([m1 * u10 - m1 * w1 - m2 * w2, e10 * u10 - (w2 - w1)], [w1, w2], dict=True)[0]
check("Q10 v1, v2", sp.simplify(s10[w1] - (m1 - e10 * m2) * u10 / (m1 + m2)) == 0 and sp.simplify(s10[w2] - m1 * (1 + e10) * u10 / (m1 + m2)) == 0)
ok = True
for _ in range(50):
    M1v, M2v = rng.uniform(1, 3), rng.uniform(0.2, 1)
    ev = rng.uniform(0.05, 0.95)
    ratio10 = M2v / M1v
    M4v = rng.uniform(1, 3)
    M3v = ratio10 * M4v
    Xv = Yv = rng.uniform(0.5, 2)
    V1, V2 = (M1v - ev * M2v) / (M1v + M2v), M1v * (1 + ev) / (M1v + M2v)
    V4, V3 = (M4v - ev * M3v) / (M3v + M4v), M4v * (1 + ev) / (M3v + M4v)
    ok &= abs(Xv / V2 - Yv / V3) < 1e-12 and abs(Xv / V1 - Yv / V4) < 1e-12
check("Q10 m2/m1 = m3/m4 and X = Y give both meetings at O (50 random cases)", ok)
X10, Y10 = sp.symbols("X Y", positive=True)
eqA = (m1 + m2) * X10 / m1 - (m3 + m4) * Y10 / m4
eqB = (m1 + m2) * X10 / (m1 - e10 * m2) - (m3 + m4) * Y10 / (m4 - e10 * m3)
solXY = sp.solve([eqA, eqB], [X10, m3], dict=True)
check("Q10 elimination: m3 = m2 m4 / m1 and X = Y", any(sp.simplify(s_[m3] - m2 * m4 / m1) == 0 and sp.simplify(s_[X10] - Y10) == 0 for s_ in solXY))

# ---------------- Q11 ----------------
Pp, Rr, Mm, Vv, vv, nn11 = sp.symbols("P R M V v n", positive=True)
c11 = (nn11 + 1) * Rr
Texact = sp.integrate((nn11 + 1) * Mm * vv / (Pp - c11 * vv), (vv, 0, Vv), conds="none")
Tform = -Mm * Pp / ((nn11 + 1) * Rr**2) * sp.log(1 - c11 * Vv / Pp) - Mm * Vv / Rr
subs11 = {Pp: 50, Rr: 2, Mm: 3, Vv: 4, nn11: 3}
check("Q11 T formula (symbolic integral, numeric point)", abs(float((Texact - Tform).subs(subs11))) < 1e-9)
ser11 = sp.series(Tform.subs(Vv, sp.Symbol("eps") * Pp / c11), sp.Symbol("eps"), 0, 3).removeO()
check("Q11 PT ~ (n+1)MV^2/2 to second order", sp.simplify(Pp * ser11.subs(sp.Symbol("eps"), c11 * Vv / Pp) - (nn11 + 1) * Mm * Vv**2 / 2) == 0)
Xdirect = sp.integrate((nn11 + 1) * Mm * vv**2 / (Pp - c11 * vv), (vv, 0, Vv), conds="none")
Xform = (2 * Pp * Tform - (nn11 + 1) * Mm * Vv**2) / (2 * (nn11 + 1) * Rr)
check("Q11 X formula = direct integral of v dt", abs(float((Xdirect - Xform).subs(subs11))) < 1e-9)

P_, R_, M_, n_ = 50.0, 2.0, 3.0, 3
sol11 = solve_ivp(lambda t_, s_: [(P_ / s_[0] - (n_ + 1) * R_) / ((n_ + 1) * M_), s_[0]], [0, float(Tform.subs(subs11))], [1e-9, 0], rtol=1e-11, atol=1e-12)
check("Q11 ODE reaches V=4 at time T", abs(sol11.y[0, -1] - 4) < 1e-4)

# ---------------- Q12 ----------------
xx12 = sp.symbols("x", nonnegative=True)
k12 = 1 / sp.integrate(sp.exp(-2 * xx12**2), (xx12, 0, sp.oo))
EX = k12 * sp.integrate(xx12 * sp.exp(-2 * xx12**2), (xx12, 0, sp.oo))
EX2 = k12 * sp.integrate(xx12**2 * sp.exp(-2 * xx12**2), (xx12, 0, sp.oo))
check("Q12 k = 4/sqrt(2 pi)", sp.simplify(k12 - 4 / sp.sqrt(2 * sp.pi)) == 0)
check("Q12 E(X) = 1/sqrt(2 pi)", sp.simplify(EX - 1 / sp.sqrt(2 * sp.pi)) == 0)
check("Q12 E(X^2) = 1/4, Var = 1/4 - 1/(2 pi)", sp.simplify(EX2 - sp.Rational(1, 4)) == 0 and sp.simplify(EX2 - EX**2 - (sp.pi - 2) / (4 * sp.pi)) == 0)
kf = 4 / math.sqrt(2 * math.pi)
med = brentq(lambda m_: integrate.quad(lambda s_: kf * math.exp(-2 * s_ * s_), 0, m_)[0] - 0.5, 0.01, 2)
check("Q12 median = 0.337 (3 s.f.)", abs(med - norm.ppf(0.75) / 2) < 1e-9 and round(med, 3) == 0.337)

# ---------------- Q13 ----------------
p13, K13 = sp.symbols("p K", positive=True)
q13 = 1 - p13
def pr(nn_, r_):
    return sp.binomial(nn_, r_) * p13**r_ * q13 ** (nn_ - r_)
EA = sum((r_ * K13 if r_ <= 1 else 4 * K13) * pr(4, r_) for r_ in range(5))
EB = sum((r_ * K13 if r_ <= 2 else 6 * K13) * pr(6, r_) for r_ in range(7))
check("Q13 Andover = 4Kp(1+q+q^2-2q^3)", sp.expand(EA - 4 * K13 * p13 * (1 + q13 + q13**2 - 2 * q13**3)) == 0)
check("Q13 Basingstoke = 6Kp(1+q+q^2+q^3-9q^4+6q^5)", sp.expand(EB - 6 * K13 * p13 * (1 + q13 + q13**2 + q13**3 - 9 * q13**4 + 6 * q13**5)) == 0)
pr13 = sp.symbols("pp")
sols13 = sp.solve(sp.expand((EA - sp.Rational(2, 3) * EB).subs(p13, pr13)), pr13)
check("Q13 solutions p = 0, 1/2, 1", set(sols13) == {0, sp.Rational(1, 2), 1})
qq = sp.symbols("q")
check("Q13 factorisation", sp.expand(3 * qq**3 - 9 * qq**4 + 6 * qq**5 - 3 * qq**3 * (1 - qq) * (1 - 2 * qq)) == 0)

if FAILS:
    print(f"\n{len(FAILS)} FAILED")
    sys.exit(1)
print("\nall checks pass")
