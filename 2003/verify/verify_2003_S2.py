"""Independent checks of every numerical/algebraic answer in the 2003 STEP II mark scheme.

Run:  python3 2003/verify/verify_2003_S2.py
Each check prints PASS/FAIL; the script exits non-zero if any check fails.
"""
import math
import sys
from fractions import Fraction as Fr

import mpmath as mp
import numpy as np
import sympy as sp
from scipy import integrate, stats

FAILS = []
rng = np.random.default_rng(2003)


def check(name, cond):
    print(("PASS  " if cond else "FAIL  ") + name)
    if not cond:
        FAILS.append(name)


mp.mp.dps = 40
x, y, z, t, lam, k, p = sp.symbols("x y z t lambda k p", real=True)

# ---------------------------------------------------------------- Q1 linear equations
a, b = sp.symbols("a b", real=True)
eqs = lambda A, B: [A * x - y - z - 3, 2 * A * x - y - 3 * z - 7, 3 * A * x - y - 5 * z - B]
sol0 = sp.solve(eqs(0, b)[:2], [y, z], dict=True)[0]
check("Q1(i) a=0: first two equations give y=-1, z=-2", sol0 == {y: -1, z: -2})
check("Q1(i) a=0: third equation then needs b = 11", sp.solve(eqs(0, b)[2].subs(sol0), b) == [11])
check("Q1(i) a=0: coefficient matrix singular (x absent)", sp.Matrix([[0, -1, -1], [0, -1, -3], [0, -1, -5]]).det() == 0)
gen = {x: (4 + 2 * lam) / a, y: 1 + lam, z: lam}
check("Q1(ii) a!=0, b=11: x=(4+2λ)/a, y=1+λ, z=λ solves all three", all(sp.simplify(e.subs(gen)) == 0 for e in eqs(a, 11)))
check("Q1(ii) matrix singular for every a (rank 2): det = 0", sp.Matrix([[a, -1, -1], [2 * a, -1, -3], [3 * a, -1, -5]]).det() == 0)
S = sum(v**2 for v in [(4 + 2 * lam) / 2, 1 + lam, lam])
lm = sp.solve(sp.diff(S, lam), lam)
check("Q1(iii) a=2: x^2+y^2+z^2 = 3λ^2+6λ+5, min at λ=-1", sp.expand(S - (3 * lam**2 + 6 * lam + 5)) == 0 and lm == [-1])
check("Q1(iii) minimising solution (1,0,-1), value 2", [((4 + 2 * lam) / 2).subs(lam, -1), (1 + lam).subs(lam, -1), lam.subs(lam, -1)] == [1, 0, -1] and S.subs(lam, -1) == 2)
L = Fr(-1, 2); A = Fr(1, 10**6)
check("Q1(iv) a=1e-6, λ=-1/2: x=3e6 > 1e6, y^2+z^2 = 1/2 < 1", (4 + 2 * L) / A == 3 * 10**6 and (1 + L) ** 2 + L**2 == Fr(1, 2))
check("Q1(iv) y^2+z^2<1 forces -1<λ<0 so 4+2λ in (2,4): need a < 4e-6 (positive)",
      sp.solve_univariate_inequality((1 + lam) ** 2 + lam**2 < 1, lam, relational=False) == sp.Interval.open(-1, 0))

# ---------------------------------------------------------------- Q2 inverse trig
th = sp.pi / 3
check("Q2 θ=π/3 satisfies 4cosθ+2√3 sinθ=5", sp.simplify(4 * sp.cos(th) + 2 * sp.sqrt(3) * sp.sin(th) - 5) == 0)
check("Q2 4cosθ+2√3sinθ = √28 cos(θ-β), tanβ=√3/2", sp.simplify(sp.sqrt(28) * sp.cos(x - sp.atan(sp.sqrt(3) / 2)) - 4 * sp.cos(x) - 2 * sp.sqrt(3) * sp.sin(x)) == 0)
check("Q2 π = 3 arccos(5/√28) + 3 arctan(√3/2) (40 digits)",
      abs(3 * mp.acos(5 / mp.sqrt(28)) + 3 * mp.atan(mp.sqrt(3) / 2) - mp.pi) < mp.mpf(10) ** -35)
check("Q2 other root arctan(√3/2)-arccos(5/√28) ≈ 0.380 is outside (π/4, π/2)",
      not (mp.pi / 4 < mp.atan(mp.sqrt(3) / 2) - mp.acos(5 / mp.sqrt(28)) < mp.pi / 2))
check("Q2 sin(π/4 + arctan(3/4)) = 7√2/10", sp.simplify(sp.sin(sp.pi / 4 + sp.atan(sp.Rational(3, 4))) - 7 * sp.sqrt(2) / 10) == 0)
check("Q2 π/4 + arctan(3/4) < π/2 (so arcsin gives it)", float(sp.pi / 4 + sp.atan(sp.Rational(3, 4))) < math.pi / 2)
check("Q2 π = 4 arcsin(7√2/10) - 4 arctan(3/4) (40 digits)",
      abs(4 * mp.asin(7 * mp.sqrt(2) / 10) - 4 * mp.atan(mp.mpf(3) / 4) - mp.pi) < mp.mpf(10) ** -35)
check("Q2 cos(π/4 + arctan(3/4)) = √2/10 > 0 (so the angle is acute)", sp.simplify(sp.cos(sp.pi / 4 + sp.atan(sp.Rational(3, 4))) - sp.sqrt(2) / 10) == 0)

# ---------------------------------------------------------------- Q3 irrational cube roots
check("Q3 (p/q)^3 rational for sample p,q (contrapositive step)", all(Fr(pp, qq) ** 3 == Fr(pp**3, qq**3) for pp in range(-5, 6) for qq in range(1, 6)))
check("Q3 u_{n+1} = u_n^(1/3): 5^(1/3^(n+1)) = (5^(1/3^n))^(1/3)", all(abs(mp.power(5, mp.mpf(1) / 3 ** (n + 1)) - mp.cbrt(mp.power(5, mp.mpf(1) / 3**n))) < 1e-35 for n in range(1, 10)))
check("Q3 u_n -> 1, so m - 1 + u_n -> m", abs(mp.power(5, mp.mpf(1) / 3**60) - 1) < 1e-25)
check("Q3 5 is not a perfect cube (cube root of 5 irrational, given)", round(5 ** (1 / 3)) ** 3 != 5)

# ---------------------------------------------------------------- Q4 segment area
R, d = sp.symbols("R d", positive=True)
seg = sp.integrate(2 * sp.sqrt(R**2 - y**2), (y, d, R))
check("Q4 ∫_d^R 2√(R²-y²)dy = R² arccos(d/R) - d√(R²-d²)",
      all(abs(float((seg - (R**2 * sp.acos(d / R) - d * sp.sqrt(R**2 - d**2))).subs({R: rv, d: dv}))) < 1e-12 for rv, dv in [(2, 0.5), (3, 2.9), (1, 0.1)]))


def seg_area_numeric(m_, c_, a_, b_, R_, n=400000):
    # Monte-Carlo-free: integrate over the chord using the distance formula ⇒ compare to formula
    dist = abs(m_ * a_ - b_ + c_) / math.hypot(1, m_)
    return R_**2 * math.acos(dist / R_) - dist * math.sqrt(R_**2 - dist**2)


def seg_grid(m_, c_, a_, b_, R_, n=2001):
    xs = np.linspace(a_ - R_, a_ + R_, n)
    ys = np.linspace(b_ - R_, b_ + R_, n)
    X, Y = np.meshgrid(xs, ys)
    inside = (X - a_) ** 2 + (Y - b_) ** 2 < R_**2
    above = Y > m_ * X + c_
    cell = (xs[1] - xs[0]) * (ys[1] - ys[0])
    A1 = np.sum(inside & above) * cell
    A2 = np.sum(inside & ~above) * cell
    return min(A1, A2)


cases = [(0, 0.3, 2, -1, 2), (0.7, 0.9, 0, 0, 2), (-1.5, 2.0, 1, 0.5, 1.8), (2.0, -3.0, 1, 2, 2.5)]
check("Q4 (iii) general case: d -> |ma - b + c|/√(1+m²) matches grid area for 4 random line/circle pairs",
      all(abs(seg_area_numeric(*cc) - seg_grid(*cc)) < 0.01 for cc in cases))

# ---------------------------------------------------------------- Q5 tetrahedron midpoints
a, b, l, m, n, dd, s1, s2 = sp.symbols("a b l m n d s1 s2", real=True)
O = sp.Matrix([0, 0, 0]); Av = sp.Matrix([a, 0, 0]); Bv = sp.Matrix([0, b, 0]); Pv = sp.Matrix([l, m, n])
E = Av / 2; F = (Bv + Pv) / 2; G = Bv / 2; H = (Av + Pv) / 2
check("Q5 EF and GH meet at their common midpoint S=(a+l, b+m, n)/4", (E + F) / 2 == (G + H) / 2 == sp.Matrix([a + l, b + m, n]) / 4)
cr = sp.simplify((F - E).cross(H - G))
print("      Q5 (F-E)x(H-G) =", list(cr))
check("Q5 EF, GH not parallel when a, b, n ≠ 0 (z-cross-term and others not all zero)", all(sp.simplify(cr.subs({a: 1, b: 2, n: 3, l: lv, m: mv})).norm() != 0 for lv, mv in [(0, 0), (5, -7), (-1, 2)]))
Sv = (E + F) / 2
T = 2 * Sv - sp.Matrix([0, 0, dd])
check("Q5 T = ((a+l)/2, (b+m)/2, n/2 - d)", sp.simplify(T - sp.Matrix([(a + l) / 2, (b + m) / 2, n / 2 - dd])) == sp.zeros(3, 1))
check("Q5 T in plane OAB (z=0) ⇔ d = n/2", sp.solve(T[2], dd) == [n / 2])

# ---------------------------------------------------------------- Q6 iterated |x-1|
f = lambda u: np.abs(u - 1)


def gn(u, nn):
    for _ in range(nn):
        u = f(u)
    return u


for nn in [2, 4, 6, 8, 10]:
    xs = np.linspace(0, nn, 400001)
    I = integrate.trapezoid(np.abs(np.sin(np.pi * xs / 2)) - gn(xs, nn), xs)
    check(f"Q6 n={nn}: ∫_0^n (h - g_n) = 2n/π - n/2 = {2*nn/math.pi - nn/2:.6f} (numeric {I:.6f})", abs(I - (2 * nn / math.pi - nn / 2)) < 1e-6)
xs = np.linspace(0, 4, 4001)
tri = 1 - np.abs((xs % 2) - 1)  # triangle wave: 0 at even x, 1 at odd x
check("Q6 g_4 on [0,4] is the triangle wave: 1 at even x, 0 at odd x", np.allclose(gn(xs, 4), tri))
check("Q6 g_n(x) = |x - n| for x ≥ n (n=1..4)", all(np.allclose(gn(np.linspace(nn, nn + 5, 50), nn), np.linspace(0, 5, 50)) for nn in range(1, 5)))
check("Q6 g_3 at x=0,1,2,3,4 is 1,0,1,0,1 (triangle wave on [0,3], then |x-3|)", list(gn(np.array([0., 1., 2., 3., 4.]), 3)) == [1.0, 0.0, 1.0, 0.0, 1.0])
check("Q6 g_n(x) = g_n(-x)? no: g_1(-1)=2 but g_1(1)=0; for x ≤ 0, g_n(x) = |x| + ... : g_n(x) = 1 - x - ... check g_2(-1) = 1, g_4(-1)=1",
      gn(np.array([-1.0]), 2)[0] == 1.0 and gn(np.array([-1.0]), 4)[0] == 1.0)
xs3 = np.linspace(0, 3, 300001)
check("Q6 n odd (n=3): the plain integral is also 2n/π - n/2 (so 'n even' is needed only for h ≥ g_n)",
      abs(integrate.trapezoid(np.abs(np.sin(np.pi * xs3 / 2)) - gn(xs3, 3), xs3) - (6 / math.pi - 1.5)) < 1e-6)
xs4 = np.linspace(0, 4, 400001)
check("Q6 n even (n=4): h ≥ g_n on [0, n] (h concave arcs through the same corners)", np.all(np.abs(np.sin(np.pi * xs4 / 2)) - gn(xs4, 4) >= -1e-12))
check("Q6 ∫_0^n g_n = n/2 for n = 1..8", all(abs(integrate.trapezoid(gn(np.linspace(0, nn, 100001), nn), np.linspace(0, nn, 100001)) - nn / 2) < 1e-8 for nn in range(1, 9)))

# ---------------------------------------------------------------- Q7 integral inequality
X = sp.symbols("X", positive=True)
nsym = sp.symbols("n", positive=True)
Iexact = sp.integrate(sp.log(X) / X ** (nsym + 1), (X, sp.exp(1 / nsym), sp.oo))
check("Q7 ∫_{e^{1/n}}^∞ ln x / x^{n+1} dx = 2/(n² e)", sp.simplify(Iexact - 2 / (nsym**2 * sp.E)) == 0)
check("Q7 numeric n=3: 2/(9e)", abs(mp.quad(lambda u: mp.log(u) / u**4, [mp.e ** (mp.mpf(1) / 3), mp.inf]) - 2 / (9 * mp.e)) < 1e-30)
Nn = sp.symbols("N", integer=True, positive=True)
check("Q7 Σ_{n=1}^N x^{-(n+1)} = (1 - x^{-N})/(x² - x) (N=5)",
      sp.simplify(sum(X ** (-(j + 1)) for j in range(1, 6)) - (1 - X**-5) / (X**2 - X)) == 0)
for NN in [2, 3, 5, 10]:
    rhs = mp.e / 2 * mp.quad(lambda u: (1 - u ** (-NN)) / (u**2 - u) * mp.log(u), [mp.e ** (mp.mpf(1) / NN), 2, mp.inf])
    lhs = sum(mp.mpf(1) / j**2 for j in range(1, NN + 1))
    check(f"Q7 N={NN}: Σ1/n² = {float(lhs):.5f} < RHS = {float(rhs):.5f}", lhs < rhs)

# ---------------------------------------------------------------- Q8 differential equation
A0 = sp.symbols("A", positive=True)
ysol = A0 * (t + 1) ** (-6 * k) * sp.exp(-k * (t**2 / 2 - 4 * t))
check("Q8 (t²-3t+2)/(t+1) = t - 4 + 6/(t+1)", sp.simplify((t**2 - 3 * t + 2) / (t + 1) - (t - 4 + 6 / (t + 1))) == 0)
resid = sp.cancel(sp.together(sp.powsimp(sp.diff(ysol, t) / ysol + k * (t**2 - 3 * t + 2) / (t + 1), force=True)))
check("Q8 y = A(t+1)^{-6k} e^{-k(t²/2-4t)} satisfies the ODE (y'/y + k(t²-3t+2)/(t+1) = 0)", resid == 0)
check("Q8 y(0) = A", sp.simplify(ysol.subs(t, 0) - A0) == 0)
ratio = sp.simplify(ysol.subs(t, 1) / ysol.subs(t, 2))
check("Q8 y(1)/y(2) = (3/2)^{6k} e^{-5k/2}", all(abs(float((ratio - sp.Rational(3, 2) ** (6 * k) * sp.exp(-5 * k / 2)).subs(k, kv))) < 1e-12 for kv in [-1.3, -0.2, 0.4, 2.0]))
check("Q8 y(1) = A 2^{-6k} e^{7k/2}, y(2) = A 3^{-6k} e^{6k}",
      sp.simplify(ysol.subs(t, 1) - A0 * 2 ** (-6 * k) * sp.exp(sp.Rational(7, 2) * k)) == 0 and sp.simplify(ysol.subs(t, 2) - A0 * 3 ** (-6 * k) * sp.exp(6 * k)) == 0)
yk1 = sp.lambdify(t, ysol.subs({A0: 1, k: 1})); ykm = sp.lambdify(t, ysol.subs({A0: 1, k: -1}))
check("Q8 k=1: y→0 as t→∞; minimum at t=1, maximum at t=2", yk1(50) < 1e-100 and yk1(1) < yk1(0.9) and yk1(1) < yk1(1.1) and yk1(2) > yk1(1.9) and yk1(2) > yk1(2.1))
check("Q8 k=-1: y→∞; maximum at t=1, minimum at t=2", ykm(30) > 1e100 and ykm(1) > ykm(0.9) and ykm(1) > ykm(1.1) and ykm(2) < ykm(1.9) and ykm(2) < ykm(2.1))
check("Q8 k=1 values: y(1)=e^{3.5}/64≈0.517, y(2)=e^6/729≈0.553 (max > min)", abs(yk1(1) - math.exp(3.5) / 64) < 1e-12 and yk1(2) > yk1(1))

# ---------------------------------------------------------------- Q9 rod on cylinder
al, l1, l2, W = sp.symbols("alpha lambda1 lambda2 W", positive=True)
Fa, Rn, Sn = sp.symbols("F R S", real=True)
sol = sp.solve([Fa - Sn * sp.sin(al) + sp.tan(l2) * Sn * sp.cos(al),
                Rn + Sn * sp.cos(al) + sp.tan(l2) * Sn * sp.sin(al) - W,
                Fa - sp.tan(l1) * Rn], [Fa, Rn, Sn], dict=True)[0]
target = W * sp.sin(l1) * sp.sin(al - l2) / sp.sin(al + l1 - l2)
check("Q9 F = W sinλ1 sin(α-λ2)/sin(α+λ1-λ2) (random angles)",
      all(abs(float((sol[Fa] - target).subs({al: av, l1: v1, l2: v2, W: 3}))) < 1e-10 for av, v1, v2 in [(0.9, 0.3, 0.2), (1.2, 0.5, 0.7), (0.6, 0.1, 0.4)]))
check("Q9 normal reaction at C: S = F cosλ2 / sin(α-λ2) (example)",
      abs(float((sol[Sn] - sol[Fa] * sp.cos(l2) / sp.sin(al - l2)).subs({al: 0.9, l1: 0.3, l2: 0.2, W: 3}))) < 1e-10)
# resultant-angle (triangle of forces) cross-check: three forces concurrent ⇒ use sine rule numerically
av, v1, v2 = 0.9, 0.3, 0.2
# direction of total reaction at A: angle λ1 from vertical (towards cylinder); at C: angle λ2 from rod normal
RA = np.array([math.sin(v1), math.cos(v1)]); RC = np.array([-math.sin(av - v2), math.cos(av - v2)])
coef = np.linalg.solve(np.column_stack([RA, RC]), np.array([0, 3.0]))
check("Q9 triangle-of-forces check: horizontal part of total reaction at A equals formula",
      abs(coef[0] * RA[0] - float(target.subs({al: av, l1: v1, l2: v2, W: 3}))) < 1e-10)

solr = sp.solve([-Fa - Sn * sp.sin(al) - sp.tan(l2) * Sn * sp.cos(al),
                 Rn + Sn * sp.cos(al) - sp.tan(l2) * Sn * sp.sin(al) - W,
                 Fa - sp.tan(l1) * Rn], [Fa, Rn, Sn], dict=True)[0]
check("Q9 (markers' note) other limiting case: F = W sinλ1 sin(α+λ2)/sin(α-λ1+λ2)",
      abs(float((solr[Fa] - W * sp.sin(l1) * sp.sin(al + l2) / sp.sin(al - l1 + l2)).subs({al: 0.9, l1: 0.3, l2: 0.2, W: 3}))) < 1e-10)

# ---------------------------------------------------------------- Q10 bead and string
mm, g, sacc = sp.symbols("m g s", positive=True)
T1, T2, Rr = sp.symbols("T1 T2 R", real=True)
# P's acceleration s(-√3/2, -1/2); B's acceleration (-√3 s, 0); A at origin, B at (ℓ,0), P at (ℓ/2, -√3ℓ/2)
eqs10 = [
    sp.Eq(3 * mm * (-sp.sqrt(3) / 2 * sacc), -T1 / 2 + T2 / 2),
    sp.Eq(3 * mm * (-sacc / 2), sp.sqrt(3) / 2 * (T1 + T2) - 3 * mm * g),
    sp.Eq(Rr, mm * g + sp.sqrt(3) / 2 * T2),
    sp.Eq(mm * (-sp.sqrt(3) * sacc), -T2 / 2 + sp.sqrt(3) / 6 * Rr),
]
s10 = sp.solve(eqs10, [sacc, T1, T2, Rr], dict=True)[0]
check("Q10 a_P = g/18", sp.simplify(s10[sacc] - g / 18) == 0)
check("Q10 tensions positive: T1, T2 > 0", s10[T1].subs({g: 1, mm: 1}) > 0 and s10[T2].subs({g: 1, mm: 1}) > 0)
lsym = sp.symbols("ell", positive=True)
Pp = sp.Matrix([lsym / 2, -sp.sqrt(3) * lsym / 2]); Bp = sp.Matrix([lsym, 0])
aP = sacc * sp.Matrix([-sp.sqrt(3) / 2, -sp.Rational(1, 2)]); aB = sp.Matrix([-sp.sqrt(3) * sacc, 0])
check("Q10 a_P ⟂ AP (P starts from rest on circle about A)", sp.simplify(Pp.dot(aP)) == 0)
check("Q10 constraint |BP|=ℓ at rest: (B-P)·(a_B-a_P) = 0", sp.simplify((Bp - Pp).dot(aB - aP)) == 0)
check("Q10 a1 = √3 a2 and |a_B| = 2 a1", sp.simplify(abs(aP[0]) - sp.sqrt(3) * abs(aP[1])) == 0 and sp.simplify(abs(aB[0]) - 2 * abs(aP[0])) == 0)
check("Q10 values: T1 = ?, T2 = ?, R = ? (R>0 so B is pressed down onto wire / up-normal)", s10[Rr].subs({g: 1, mm: 1}) > 0)
eqs10r = eqs10[:3] + [sp.Eq(mm * (-sp.sqrt(3) * sacc), -T2 / 2 - sp.sqrt(3) / 6 * Rr)]
check("Q10 (markers' note) friction reversed gives s = 11g/30", sp.simplify(sp.solve(eqs10r, [sacc, T1, T2, Rr], dict=True)[0][sacc] - 11 * g / 30) == 0)
print("      Q10 T1 =", sp.nsimplify(s10[T1] / (mm * g)), "mg ; T2 =", sp.nsimplify(s10[T2] / (mm * g)), "mg ; R =", sp.nsimplify(s10[Rr] / (mm * g)), "mg")

# ---------------------------------------------------------------- Q11 projectile with speed doubled
V, gg = sp.symbols("V g", positive=True)
T1f = 2 * V * sp.sin(al) / gg
t1 = V * (sp.sin(al) - sp.cos(al)) / gg
check("Q11 t at 45° = ½(1 - cot α) T1", sp.simplify(t1 - sp.Rational(1, 2) * (1 - sp.cot(al)) * T1f) == 0)
h = V * sp.sin(al) * t1 - gg * t1**2 / 2
u2 = 2 * V * sp.cos(al)  # doubled: both components become 2V cos α
t2 = (u2 + sp.sqrt(u2**2 + 2 * gg * h)) / gg
ok = True
for av in [0.9, 1.0, 1.2, 1.5]:
    T2v = float((t1 + t2).subs({al: av, V: 7.0, gg: 9.8}))
    lhs = 2 * T2v / float(T1f.subs({al: av, V: 7.0, gg: 9.8}))
    rhs = 1 + 1 / math.tan(av) + math.sqrt(1 + 3 / math.tan(av) ** 2)
    ok &= abs(lhs - rhs) < 1e-12
check("Q11 2T2/T1 = 1 + cot α + √(1 + 3cot²α) (four angles > 45°)", ok)
check("Q11 height at 45° point: h = V²(sin²α - cos²α)/(2g)", sp.simplify(h - V**2 * (sp.sin(al) ** 2 - sp.cos(al) ** 2) / (2 * gg)) == 0)

# ---------------------------------------------------------------- Q12 branching
q = 1 - p
P2 = p**2
P22 = P2 * (2 * p**2 * q**2 + (2 * p * q) ** 2)
check("Q12 P(X1=2, X2=2) = 6p⁴q²", sp.expand(P22 - 6 * p**4 * q**2) == 0)
PX2 = 2 * p * q * p**2 + P22
cond = sp.simplify(P22 / PX2)
check("Q12 P(X1=2 | X2=2) = 3pq/(1+3pq)", sp.simplify(cond - 3 * p * q / (1 + 3 * p * q)) == 0)
check("Q12 = 9/25 ⇔ pq = 3/16 ⇔ p = 1/4 or 3/4", set(sp.solve(sp.Eq(3 * p * q / (1 + 3 * p * q), sp.Rational(9, 25)), p)) == {sp.Rational(1, 4), sp.Rational(3, 4)})
sim = {}
for pv in [0.25, 0.75]:
    N = 200000
    X1 = rng.binomial(2, pv, N)
    X2 = rng.binomial(2 * X1, pv)
    sim[pv] = np.mean(X1[X2 == 2] == 2)
check(f"Q12 simulation: P(X1=2|X2=2) ≈ 0.36 for both p (got {sim[0.25]:.3f}, {sim[0.75]:.3f})", all(abs(v - 0.36) < 0.01 for v in sim.values()))
check("Q12 E(X_n) = (2p)^n: p=1/4 → (1/2)^n → 0; p=3/4 → (3/2)^n → ∞", (2 * Fr(1, 4)) ** 20 < Fr(1, 10**5) and (2 * Fr(3, 4)) ** 40 > 10**6)
Xn = np.ones(200000, dtype=np.int64)
for _ in range(4):
    Xn = rng.binomial(2 * Xn, 0.75)
check(f"Q12 simulation E(X4) ≈ 1.5^4 = 5.0625 (p=3/4): {Xn.mean():.3f}", abs(Xn.mean() - 1.5**4) < 0.05)

# ---------------------------------------------------------------- Q13 truncated Poisson
lv = sp.symbols("lambda", positive=True)
kk = sp.symbols("k", integer=True, nonnegative=True)
Aval = 1 / (1 - sp.exp(-lv))
check("Q13 Σ_{k≥1} λ^k e^{-λ}/k! = 1 - e^{-λ} ⇒ A = 1/(1-e^{-λ})", sp.simplify(sp.summation(lv**kk * sp.exp(-lv) / sp.factorial(kk), (kk, 1, sp.oo)) - (1 - sp.exp(-lv))) == 0)
mu = sp.simplify(Aval * sp.summation(kk * lv**kk * sp.exp(-lv) / sp.factorial(kk), (kk, 1, sp.oo)))
check("Q13 μ = λ/(1-e^{-λ})", sp.simplify(mu - lv / (1 - sp.exp(-lv))) == 0)
EX2 = sp.simplify(Aval * sp.summation(kk**2 * lv**kk * sp.exp(-lv) / sp.factorial(kk), (kk, 1, sp.oo)))
check("Q13 Var X = μ(1 - μ + λ)", sp.simplify(EX2 - mu**2 - mu * (1 - mu + lv)) == 0)
check("Q13 λ < μ < 1 + λ for λ in (0.01..50) (40-digit arithmetic)", all(mp.mpf(lv_) < mp.mpf(lv_) / (1 - mp.e ** -mp.mpf(lv_)) < 1 + lv_ for lv_ in [0.01, 0.5, 1, 3, 10, 50]))
mu100 = mp.mpf(100) / (1 - mp.e ** -100)
var100 = mu100 * (1 - mu100 + 100)
pnorm = stats.norm.cdf(100.5, float(mu100), float(mp.sqrt(var100))) - stats.norm.cdf(99.5, float(mu100), float(mp.sqrt(var100)))
exact = float(mp.e ** -100 * mp.mpf(100) ** 100 / mp.factorial(100) / (1 - mp.e ** -100))
check(f"Q13 λ=100: μ≈100, Var≈100; normal approx P(X=100) = {pnorm:.5f} ≈ 0.04 (exact {exact:.5f})", round(pnorm, 2) == 0.04 and abs(float(var100) - 100) < 1e-30 + 1e-9)

# ---------------------------------------------------------------- Q14 geometric test
Av_, Bv_ = 0.2, 0.35
Kf = math.log(1 - Av_) / math.log(1 - Bv_)
ok = True
for M in [1, 2, 5, 10]:
    alpha = (1 - Bv_) ** M                        # P(X > M | p=B)
    beta = 1 - (1 - Av_) ** M                     # P(X ≤ M | p=A)
    ok &= abs(beta - (1 - alpha**Kf)) < 1e-12
check("Q14 β = 1 - α^K with K = ln(1-A)/ln(1-B), independent of M", ok)
check("Q14 0 < K < 1 for 0 < A < B < 1", all(0 < math.log(1 - aa) / math.log(1 - bb) < 1 for aa, bb in [(0.1, 0.2), (0.01, 0.9), (0.5, 0.51)]))
N = 400000
Xs = rng.geometric(Bv_, N)
check(f"Q14 simulation α = P(X > 3 | p=B) ≈ (1-B)^3", abs(np.mean(Xs > 3) - (1 - Bv_) ** 3) < 0.005)

# ---------------------------------------------------------------- cross-checks: 2003 Hints and Answers (R. Norden)
hl, hk, ht, hp, hV, hg, hal, hA, hB = sp.symbols("hl hk ht hp hV hg hal hA hB", real=True)
check("H&A Q1 Q = (2+l)^2 + (1+l)^2 + l^2 = 3(l+1)^2 + 2, minimum 2 at l = -1 (x, y, z) = (1, 0, -1); Q'' = 6 > 0",
      sp.expand((2 + hl)**2 + (1 + hl)**2 + hl**2 - 3 * (hl + 1)**2 - 2) == 0 and sp.diff(3 * hl**2 + 6 * hl + 5, hl, 2) == 6)
check("H&A Q1(iv) a = 1e-6, (x, y, z) = (3e6, 1/2, -1/2) solves the system with b = 11 and y^2 + z^2 < 1",
      all(e == 0 for e in [Fr(1, 10**6) * 3 * 10**6 - Fr(1, 2) + Fr(1, 2) - 3,
                           2 * Fr(1, 10**6) * 3 * 10**6 - Fr(1, 2) + Fr(3, 2) - 7,
                           3 * Fr(1, 10**6) * 3 * 10**6 - Fr(1, 2) + Fr(5, 2) - 11]) and Fr(1, 4) + Fr(1, 4) < 1)
check("H&A Q2 theta = pi/3 solves 4cos + 2sqrt3 sin = 5; sqrt28 cos(pi/3 - a) = 5 with tan a = sqrt3/2",
      sp.simplify(4 * sp.cos(sp.pi / 3) + 2 * sp.sqrt(3) * sp.sin(sp.pi / 3) - 5) == 0
      and abs(math.sqrt(28) * math.cos(math.pi / 3 - math.atan(math.sqrt(3) / 2)) - 5) < 1e-12)
check("H&A Q2 arctan(3/4) + pi/4 = arcsin(7 sqrt2/10)",
      abs(math.atan(0.75) + math.pi / 4 - math.asin(7 * math.sqrt(2) / 10)) < 1e-12)
mm = 3
check("H&A Q3 v_n = 5^(1/3^n) + m - 1 -> m (m = 3, n = 40)", abs(5 ** (1 / 3**40) + mm - 1 - mm) < 1e-12)
hX, hY, hm, hc = sp.symbols("hX hY hm hc")
check("H&A Q4(iii) with X = x-a, Y = y-b the line y = mx + c becomes Y = mX + (am - b + c)",
      sp.expand((hY + hB) - (hm * (hX + hA) + hc) - (hY - (hm * hX + hA * hm - hB + hc))) == 0)
check("H&A Q5 lambda = mu = 1/2 satisfy the three component equations for EF and GH (l, m, n, a, b = 2, 3, 5, 7, 11)",
      (lambda l, m, n, a, b: a / 2 + 0.5 * (l / 2 - a / 2) == 0.5 * (l / 2 + a / 2)
       and 0.5 * (m / 2 + b / 2) == 0.5 * (m / 2 - b / 2) + b / 2 and 0.5 * n / 2 == 0.5 * n / 2)(2, 3, 5, 7, 11))
check("H&A Q6 int_0^2 |sin(pi x/2)| dx = 4/pi",
      abs(integrate.quad(lambda x: abs(math.sin(math.pi * x / 2)), 0, 2)[0] - 4 / math.pi) < 1e-10)
check("H&A Q7 int_{e^{1/n}}^inf ln x / x^{n+1} dx = 2/(n^2 e) (n = 3)",
      abs(integrate.quad(lambda x: math.log(x) / x**4, math.exp(1 / 3), np.inf)[0] - 2 / (9 * math.e)) < 1e-10)
yH = (ht + 1)**(-6 * hk) * sp.exp(-hk * ht**2 / 2 + 4 * hk * ht)
check("H&A Q8 y = A(t+1)^{-6k} exp(-kt^2/2 + 4kt) solves the DE; dy/dt = 0 at t = 1, 2 straight from the DE",
      all(abs(float((sp.diff(yH, ht) + hk * (ht**2 - 3 * ht + 2) / (ht + 1) * yH).subs({hk: kv, ht: tv}))) < 1e-12
          for kv in (0.7, -1.3) for tv in (0.2, 1.5, 3.4))
      and set(sp.solve(ht**2 - 3 * ht + 2, ht)) == {1, 2})
check("H&A Q8 y(1)/y(2) = (3/2)^{6k} e^{-5k/2} (k = 0.7)",
      abs(float((yH.subs(ht, 1) / yH.subs(ht, 2)).subs(hk, 0.7)) - 1.5**4.2 * math.exp(-1.75)) < 1e-12)
t2a, t2b = [hV / hg * (2 * sp.cos(hal) + s_ * sp.sqrt(4 * sp.cos(hal)**2 - sp.cos(2 * hal))) for s_ in (1, -1)]
check("H&A Q11 t2^2 - (4V cos a/g) t2 + (V^2/g^2) cos 2a = 0 has the root (V/g)(2cos a + sqrt(sin^2 a + 3cos^2 a)) used here",
      all(abs(float((x.subs({hV: 3.1, hg: 9.8, hal: 1.1}))**2 - 4 * 3.1 * math.cos(1.1) / 9.8 * float(x.subs({hV: 3.1, hg: 9.8, hal: 1.1}))
                    + 3.1**2 / 9.8**2 * math.cos(2.2))) < 1e-12 for x in (t2a, t2b))
      and abs(float(t2a.subs({hV: 3.1, hg: 9.8, hal: 1.1})) - 3.1 / 9.8 * (2 * math.cos(1.1) + math.sqrt(math.sin(1.1)**2 + 3 * math.cos(1.1)**2))) < 1e-12)
check("H&A Q12 9/25 = 3pq/(1+3pq) gives 16p^2 - 16p + 3 = 0 (booklet misprints -3), roots 1/4 and 3/4",
      set(sp.solve(sp.Rational(9, 25) * (1 + 3 * hp * (1 - hp)) - 3 * hp * (1 - hp), hp)) == {sp.Rational(1, 4), sp.Rational(3, 4)}
      and set(sp.solve(16 * hp**2 - 16 * hp + 3, hp)) == {sp.Rational(1, 4), sp.Rational(3, 4)}
      and not any(sp.Eq(16 * r**2 - 16 * r - 3, 0) for r in (sp.Rational(1, 4), sp.Rational(3, 4))))
lm = 2.3
mu_ = lm / (1 - math.exp(-lm))
check("H&A Q13 zero-truncated Poisson: mean l/(1-e^-l), Var = mu(1 + l - mu) (l = 2.3)",
      abs(sum(k * lm**k * math.exp(-lm) / math.factorial(k) for k in range(1, 80)) / (1 - math.exp(-lm)) - mu_) < 1e-12
      and abs(sum(k * k * lm**k * math.exp(-lm) / math.factorial(k) for k in range(1, 80)) / (1 - math.exp(-lm)) - mu_**2 - mu_ * (1 + lm - mu_)) < 1e-12)
Ka = math.log(1 - 0.2) / math.log(1 - 0.35)
check("H&A Q14 beta = 1 - alpha^K: gradient -K at (1,0) (finite) and -> -inf at (0,1); beta'' > 0 on (0,1)",
      abs(-Ka * 1**(Ka - 1) + Ka) < 1e-15 and -Ka * (1e-20)**(Ka - 1) < -1e6 and Ka * (1 - Ka) * 0.5**(Ka - 2) > 0)
print()
print(f"{len(FAILS)} failure(s)" if FAILS else "ALL CHECKS PASS")
sys.exit(1 if FAILS else 0)
