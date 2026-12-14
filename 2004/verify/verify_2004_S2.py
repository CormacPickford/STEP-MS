"""Independent checks of every numerical/algebraic answer in the 2004 STEP II mark scheme.

Run:  python3 2004/verify/verify_2004_S2.py
Each check prints PASS/FAIL; the script exits non-zero if any check fails.
"""
import math
import sys
from fractions import Fraction as Fr
from itertools import product

import mpmath as mp
import numpy as np
import sympy as sp
from scipy import integrate, optimize

FAILS = []
rng = np.random.default_rng(2004)


def check(name, cond):
    print(("PASS  " if cond else "FAIL  ") + name)
    if not cond:
        FAILS.append(name)


mp.mp.dps = 40
x, t, s = sp.symbols("x t s", real=True)

# ---------------------------------------------------------------- Q1 surd equations
def roots_of(fun):
    """All real roots x >= 0 of fun on [0, 50] (sign changes + touching zeros by fine scan)."""
    xs = np.linspace(0, 50, 500001)
    v = np.array([fun(xx) for xx in xs[::50]])
    return v

f1 = lambda X: math.sqrt(3 * X * X + 1) + math.sqrt(X) - 2 * X - 1
f2 = lambda X: math.sqrt(3 * X * X + 1) - 2 * math.sqrt(X) + X - 1
f3 = lambda X: math.sqrt(3 * X * X + 1) - 2 * math.sqrt(X) - X + 1
check("Q1(i) squaring with s=√x gives s(s-1)^2(s-2)=0",
      sp.factor(sp.expand(3 * s**4 + 1 - (2 * s**2 - s + 1) ** 2)) == sp.factor(-s * (s - 1) ** 2 * (s - 2)))
check("Q1(i) x = 0, 1, 4 all satisfy the equation", all(abs(f1(X)) < 1e-12 for X in [0, 1, 4]))
check("Q1(ii) squaring gives 2s(s-1)(s+1)(s+2)=0",
      sp.expand(3 * s**4 + 1 - (-s**2 + 2 * s + 1) ** 2 - 2 * s * (s - 1) * (s + 1) * (s + 2)) == 0)
check("Q1(ii) x = 0, 1 satisfy the equation", all(abs(f2(X)) < 1e-12 for X in [0, 1]))
check("Q1(iii) squaring gives 2s(s-1)(s+1)(s-2)=0",
      sp.expand(3 * s**4 + 1 - (s**2 + 2 * s - 1) ** 2 - 2 * s * (s - 1) * (s + 1) * (s - 2)) == 0)
check("Q1(iii) x = 1, 4 satisfy; x = 0 does not (f(0)=2)", abs(f3(1)) < 1e-12 and abs(f3(4)) < 1e-12 and abs(f3(0) - 2) < 1e-12)
# numeric scan: no other roots (count sign changes / near-zeros on a fine grid)
def zero_count(fun, lo=1e-9, hi=60, n=600001):
    xs = np.linspace(lo, hi, n)
    v = np.array([fun(X) for X in xs])
    near = xs[np.abs(v) < 1e-6]
    clusters = []
    for X in near:
        if not clusters or X - clusters[-1][-1] > 1e-3:
            clusters.append([X])
        else:
            clusters[-1].append(X)
    return [round(float(np.mean(c)), 3) for c in clusters]
check("Q1 numeric scan (0,60]: (i) zeros only near 1, 4", zero_count(f1) == [1.0, 4.0])
check("Q1 numeric scan (0,60]: (ii) zero only near 1", zero_count(f2) == [1.0])
check("Q1 numeric scan (0,60]: (iii) zeros only near 1, 4", zero_count(f3) == [1.0, 4.0])

# ---------------------------------------------------------------- Q2 inequality with |x|
al = sp.symbols("alpha", positive=True)
yv = sp.symbols("y", real=True)
check("Q2 discriminant of y^2 - αy + 2 is α^2 - 8", sp.discriminant(yv**2 - al * yv + 2, yv) == al**2 - 8)
sol3 = sp.solve_univariate_inequality(x**2 - 3 * sp.Abs(x) + 2 < 0, x, relational=False)
check("Q2 α=3: solution set (-2,-1) ∪ (1,2)", sol3 == sp.Union(sp.Interval.open(-2, -1), sp.Interval.open(1, 2)))
def S_num(A):
    xs = np.linspace(-A - 1, A + 1, 2000001)
    return np.mean(xs**2 - A * np.abs(xs) + 2 < 0) * (2 * A + 2)
check("Q2 S(α) = 2√(α²-8): numeric at α = 3, 4, 10",
      all(abs(S_num(A) - 2 * math.sqrt(A * A - 8)) < 1e-3 for A in [3, 4, 10]))
check("Q2 S < 2α since α²-8 < α²", sp.simplify((2 * al) ** 2 - (2 * sp.sqrt(al**2 - 8)) ** 2) == 32)
check("Q2 α < -2√2: both roots of y^2-αy+2 negative (no solutions), e.g. α=-4", all(r < 0 for r in sp.solve(yv**2 + 4 * yv + 2, yv)))
check("Q2 2α - S -> 0 as α -> ∞ (asymptote S = 2α)", sp.limit(2 * al - 2 * sp.sqrt(al**2 - 8), al, sp.oo) == 0)

# ---------------------------------------------------------------- Q3 curve sketching
Y = x * (x + 1) * (x - 2) ** 4
dY = sp.factor(sp.diff(Y, x))
check("Q3 y' = (x-2)^3 (2x-1)(3x+2)", sp.expand(dY - (x - 2) ** 3 * (2 * x - 1) * (3 * x + 2)) == 0)
check("Q3 stationary values: y(1/2)=243/64, y(-2/3)=-8192/729, y(2)=0",
      Y.subs(x, sp.Rational(1, 2)) == sp.Rational(243, 64) and Y.subs(x, sp.Rational(-2, 3)) == sp.Rational(-8192, 729) and Y.subs(x, 2) == 0)
d2 = sp.diff(Y, x, 2)
check("Q3 natures: max at 1/2 (y''<0), min at -2/3 (y''>0)", d2.subs(x, sp.Rational(1, 2)) < 0 and d2.subs(x, sp.Rational(-2, 3)) > 0)
check("Q3 x=2: y''=y'''=0, y''''>0 (minimum, y'(x) changes - to +)",
      d2.subs(x, 2) == 0 and sp.diff(Y, x, 3).subs(x, 2) == 0 and sp.diff(Y, x, 4).subs(x, 2) > 0)
check("Q3 sign of y' on intervals: -,+,-,+ (x=-1,0,1,3)", [sp.sign(dY.subs(x, v)) for v in [-1, 0, 1, 3]] == [-1, 1, -1, 1])
Y2 = x**2 * (x**2 + 1) * (x**2 - 2) ** 4
dY2 = sp.factor(sp.diff(Y2, x))
crit = sorted(set(sp.solve(dY2, x)), key=lambda r: float(r))
check("Q3(ii) stationary points at 0, ±1/√2, ±√2 only",
      crit == sorted([0, -1 / sp.sqrt(2), 1 / sp.sqrt(2), -sp.sqrt(2), sp.sqrt(2)], key=float))
check("Q3(ii) y(±1/√2) = 243/64", sp.simplify(Y2.subs(x, 1 / sp.sqrt(2)) - sp.Rational(243, 64)) == 0)
check("Q3(i) y^2 = x(x+1)(x-2)^4 needs x(x+1) >= 0: x <= -1 or x >= 0",
      sp.solve_univariate_inequality(x * (x + 1) >= 0, x, relational=False) == sp.Union(sp.Interval(-sp.oo, -1), sp.Interval(0, sp.oo)))

# ---------------------------------------------------------------- Q4 corridors
th = sp.symbols("theta", positive=True)
A_, B_, W_ = sp.symbols("a b w", positive=True)
Lf = A_ / sp.sin(th) + B_ / sp.cos(th)
crit_eq = sp.simplify(sp.diff(Lf, th) * sp.sin(th) ** 2 * sp.cos(th) ** 2)
check("Q4(i) dL/dθ = 0  <=>  b sin^3θ = a cos^3θ (tan^3θ = a/b)",
      sp.simplify(crit_eq - (B_ * sp.sin(th) ** 3 - A_ * sp.cos(th) ** 3)) == 0)
ok = True
for av, bv in [(1, 2), (3, 1), (1.5, 2.5)]:
    al_ = math.atan((av / bv) ** (1 / 3))
    res = optimize.minimize_scalar(lambda T: av / math.sin(T) + bv / math.cos(T), bounds=(1e-6, math.pi / 2 - 1e-6), method="bounded")
    ok &= abs(res.fun - (av / math.sin(al_) + bv / math.cos(al_))) < 1e-7
check("Q4(i) numeric minimum of a cosecθ + b secθ is at tan^3θ = a/b", ok)
# table-top: chord of the outer edge (distance w from the inner corner) between the outer walls
def chord(av, bv, wv, T):
    x1 = (wv - av * math.cos(T)) / math.sin(T)       # point on y=a
    y2 = (wv - bv * math.sin(T)) / math.cos(T)       # point on x=b
    return math.hypot(bv - x1, y2 - av)
ok = True
for av, bv, wv, T in [(2, 3, 0.5, 0.7), (1, 1.5, 0.3, 0.4), (3, 2, 0.8, 1.0)]:
    ok &= abs(chord(av, bv, wv, T) - (av / math.sin(T) + bv / math.cos(T) - 2 * wv / math.sin(2 * T))) < 1e-12
check("Q4(ii) outer-edge chord = a cosecθ + b secθ - 2w cosec2θ (coordinates)", ok)
g = A_ / sp.sin(th) + B_ / sp.cos(th) - 2 * W_ / sp.sin(2 * th)
wsol = sp.solve(sp.diff(g, th), W_)[0]
check("Q4(ii) g'(β)=0  <=>  w = (a - b tan^3β) cosβ/(1 - tan^2β)",
      sp.simplify(sp.expand_trig(wsol - (A_ - B_ * sp.tan(th) ** 3) / (1 - sp.tan(th) ** 2) * sp.cos(th))) == 0)
ok = True
for av, bv, wv in [(2, 3, 0.5), (1, 1.5, 0.3), (3, 2, 0.4)]:
    gf = lambda T: av / math.sin(T) + bv / math.cos(T) - 2 * wv / math.sin(2 * T)
    res = optimize.minimize_scalar(gf, bounds=(0.05, math.pi / 2 - 0.05), method="bounded", options={"xatol": 1e-12})
    bt = res.x
    ok &= abs(wv - (av - bv * math.tan(bt) ** 3) / (1 - math.tan(bt) ** 2) * math.cos(bt)) < 1e-6
check("Q4(ii) numeric: at the minimising β the stated relation for w holds", ok)

# ---------------------------------------------------------------- Q5 integral equation
check("Q5 ∫0^π x sin x dx = π", sp.integrate(x * sp.sin(x), (x, 0, sp.pi)) == sp.pi)
check("Q5 ∫0^π x cos x dx = -2", sp.integrate(x * sp.cos(x), (x, 0, sp.pi)) == -2)
Aa, Bb = sp.symbols("A B")
ft = x + Aa * sp.sin(x) + Bb * sp.cos(x)
eqA = sp.Eq(Aa, sp.integrate(ft * sp.cos(x), (x, 0, sp.pi)))
eqB = sp.Eq(Bb, sp.integrate(ft * sp.sin(x), (x, 0, sp.pi)))
solAB = sp.solve([eqA, eqB], [Aa, Bb], dict=True)
check("Q5 A = -2 + πB/2, B = π + πA/2 give A = -2, B = 0", solAB == [{Aa: -2, Bb: 0}])
fsol = lambda T: T - 2 * math.sin(T)
ok = all(abs(fsol(T) - (T + integrate.quad(lambda X: fsol(X) * math.sin(X + T), 0, math.pi)[0])) < 1e-10 for T in [-1, 0.3, 2, 5])
check("Q5 f(t) = t - 2 sin t satisfies the integral equation (numeric)", ok)

# ---------------------------------------------------------------- Q6 vectors
# concrete instance: a = e1, b with a.b=3, |b|=5; c with a.c=-2, b.c=2 and c not in the plane
a = np.array([1.0, 0, 0]); b = np.array([3.0, 4, 0]); c = np.array([-2.0, 2.0, 7.0])
check("Q6 instance: |a|=1, a.b=3, |b|=5, a.c=-2, b.c=2", abs(a @ a - 1) < 1e-12 and abs(a @ b - 3) < 1e-12 and abs(b @ b - 25) < 1e-12 and abs(a @ c + 2) < 1e-12 and abs(b @ c - 2) < 1e-12)
p_ = 4 * a; q_ = b - 3 * a
check("Q6 p = (a.(a+b))a = 4a ∥ a, q = b - 3a ⟂ a, p + q = a + b", abs(q_ @ a) < 1e-12 and np.allclose(p_ + q_, a + b))
check("Q6 |q|^2 = |b|^2 - 9 = 16", abs(q_ @ q_ - 16) < 1e-12)
P_ = 2 * a; Q_ = 1.5 * (b - 3 * a); R_ = c + 3.5 * a - 0.5 * b
n = np.cross(a, b)
check("Q6 P = 2a, Q = (3/2)(b-3a), R = c + (7/2)a - (1/2)b sum to a+b+c", np.allclose(P_ + Q_ + R_, a + b + c))
check("Q6 R ⟂ a and R ⟂ b (normal to Π)", abs(R_ @ a) < 1e-12 and abs(R_ @ b) < 1e-12)
# symbolic check with general vectors in a frame (a = e1, b = 3e1 + 4e2, c = -2e1 + c2 e2 + c3 e3 with b.c = 2)
c2, c3 = sp.symbols("c2 c3", real=True)
av = sp.Matrix([1, 0, 0]); bv = sp.Matrix([3, 4, 0]); c2v = sp.solve(sp.Eq((bv.T * sp.Matrix([-2, c2, c3]))[0], 2), c2)[0]
cv = sp.Matrix([-2, c2v, c3])
Rv = cv + sp.Rational(7, 2) * av - sp.Rational(1, 2) * bv
check("Q6 symbolic: R ⟂ Π for every admissible c", sp.simplify((Rv.T * av)[0]) == 0 and sp.simplify((Rv.T * bv)[0]) == 0)

# ---------------------------------------------------------------- Q7 bisection
f7 = lambda X: 2 * math.sin(X) - X
r7 = optimize.brentq(f7, math.pi / 2, math.pi)
check("Q7 exactly one root of 2 sin x = x in [π/2, π] (f decreasing there)",
      all(2 * math.cos(X) - 1 < 0 for X in np.linspace(math.pi / 2, math.pi, 1001)) and f7(math.pi / 2) > 0 > f7(math.pi))
pi_ = math.sqrt(10); r2 = 0.7
check("Q7 c0 = 3π/4: (2/√2)^2 = 2 < (3π/4)^2 ≈ 90/16 so f(c0) < 0", 2 < 9 * pi_**2 / 16 and f7(3 * math.pi / 4) < 0)
check("Q7 c1 = 5π/8: (2cos π/8)^2 = 2+√2 ≈ 3.4 < 25π²/64 ≈ 3.91 so f(c1) < 0", 2 + 2 * r2 < 25 * pi_**2 / 64 and f7(5 * math.pi / 8) < 0)
check("Q7 (2 cos π/8)^2 = 2 + √2 exactly", sp.simplify((2 * sp.cos(sp.pi / 8)) ** 2 - 2 - sp.sqrt(2)) == 0)
check("Q7 c2 = 9π/16: (2cos π/16)^2 = 2+2cos π/8 ≈ 3.84 > 81π²/256 ≈ 3.16 so f(c2) > 0",
      2 + 2 * math.sqrt((1 + r2) / 2) > 81 * pi_**2 / 256 and f7(9 * math.pi / 16) > 0)
check("Q7 I3 = [9π/16, 5π/8] contains the root 1.8955", 9 * math.pi / 16 < r7 < 5 * math.pi / 8 and abs(r7 - 1.8955) < 1e-4)

# ---------------------------------------------------------------- Q8 dx/dt = (1-x^n)^(1/n)
check("Q8(i) x = 1 - e^{-t} solves x' = 1 - x, x(0)=0", sp.simplify(sp.diff(1 - sp.exp(-t), t) - (1 - (1 - sp.exp(-t)))) == 0)
check("Q8(ii) 1-x < √(1-x²) on (0,1) <=> (1-x)^2 < 1-x^2 <=> x > 0", sp.factor((1 - x**2) - (1 - x) ** 2) == 2 * x * (1 - x) or sp.expand((1 - x**2) - (1 - x) ** 2 - 2 * x * (1 - x)) == 0)
check("Q8(ii) x = sin t solves x' = √(1-x²) for 0<t<π/2 (cos t > 0 there)", all(abs(math.cos(T) - math.sqrt(1 - math.sin(T) ** 2)) < 1e-12 for T in np.linspace(0, math.pi / 2, 50)))
sol = integrate.solve_ivp(lambda T, X: [(max(1 - X[0] ** 3, 0)) ** (1 / 3)], [0, 1.5], [0.0], dense_output=True, rtol=1e-10, atol=1e-12, max_step=1e-3)
ts = np.linspace(0.01, 1.2, 200)
x3 = sol.sol(ts)[0]
check("Q8(iii) numerically x_3(t) > sin t > 1 - e^{-t} on (0, 1.2]", np.all(x3 > np.sin(ts)) and np.all(np.sin(ts) > 1 - np.exp(-ts)))
T3 = mp.quad(lambda X: (1 - X**3) ** (-mp.mpf(1) / 3), [0, 1])
check("Q8(iii) time for n=3 to reach x=1 is ∫(1-x³)^(-1/3)dx = 2π/(3√3) ≈ 1.209 < π/2", abs(T3 - 2 * mp.pi / (3 * mp.sqrt(3))) < 1e-20 and T3 < mp.pi / 2)
check("Q8(iii) inequality (1-x²)^(1/2) < (1-x³)^(1/3) on (0,1) (grid)",
      all((1 - X**2) ** 0.5 < (1 - X**3) ** (1 / 3) for X in np.linspace(0.001, 0.999, 999)))

# ---------------------------------------------------------------- Q9 hemisphere
M_, m_, r_, p_s, q_s = sp.symbols("M m r p q", positive=True)
tana = (M_ * q_s + m_ * r_) / (M_ * p_s)
tanb = (M_ * q_s - m_ * r_) / (M_ * p_s)
check("Q9 tan(α-β) = 2mMrp/(M²(p²+q²) - m²r²)",
      sp.simplify((tana - tanb) / (1 + tana * tanb) - 2 * m_ * M_ * r_ * p_s / (M_**2 * (p_s**2 + q_s**2) - m_**2 * r_**2)) == 0)
# numeric: equilibrium of rocking hemisphere = combined G directly below centre O; find tilt by minimising height of G
def tilt(Mv, mv, rv, pv, qv, side):
    # body frame: O origin, axis e_z' (into the hemisphere), G=(q,0,p) [x' along base], particle at (side*r,0,0)
    def height(phi):  # rotate about y' by phi; vertical "down" = +z'' ; height of combined CoM = -(z component)
        R = np.array([[math.cos(phi), 0, math.sin(phi)], [0, 1, 0], [-math.sin(phi), 0, math.cos(phi)]])
        G = R @ np.array([qv, 0, pv]); A = R @ np.array([side * rv, 0, 0])
        return -(Mv * G[2] + mv * A[2])
    res = optimize.minimize_scalar(height, bounds=(-1.5, 1.5), method="bounded", options={"xatol": 1e-12})
    return res.x
Mv, mv, rv, pv, qv = 5.0, 1.0, 2.0, 0.6, 0.3
# lowest rim point when unloaded is on the +x' side (same side as q): check
phi0 = tilt(Mv, 0.0, rv, pv, qv, 1)
check("Q9 unloaded: lowest point of rim is on the same side as the offset q", abs(math.tan(abs(phi0)) - qv / pv) < 1e-6)
aN = abs(tilt(Mv, mv, rv, pv, qv, 1)); bN = tilt(Mv, mv, rv, pv, qv, -1)
check("Q9 numeric: tan α = (Mq+mr)/(Mp)", abs(math.tan(aN) - (Mv * qv + mv * rv) / (Mv * pv)) < 1e-6)
check("Q9 numeric: tan β = (Mq-mr)/(Mp) (signed)", abs(abs(math.tan(bN)) - abs(Mv * qv - mv * rv) / (Mv * pv)) < 1e-6)

# ---------------------------------------------------------------- Q10 particles on a rough slope
mu = 1 / (5 * math.sqrt(3)); gg = 10.0
up = gg * 0.5 + mu * gg * math.cos(math.pi / 6); down = gg * 0.5 - mu * gg * math.cos(math.pi / 6)
check("Q10 deceleration up the slope 6 m/s², acceleration down 4 m/s²", abs(up - 6) < 1e-12 and abs(down - 4) < 1e-12)
check("Q10 friction force = μ·4g cos30° = 4 N", abs(mu * 4 * gg * math.cos(math.pi / 6) - 4) < 1e-12)
Tt = sp.symbols("T", positive=True)
sP = 3 - 2 * (t - 1) ** 2; sQ = 6 * (t - Tt) - 3 * (t - Tt) ** 2
tc = (3 - sp.sqrt(6)) * Tt + 1
check("Q10(a) s_P = s_Q at t = (3-√6)T + 1", sp.simplify((sP - sQ).subs(t, tc)) == 0)
check("Q10(a) P back at A at t = 1+√(3/2); Q still rising at collision iff T < 1+√(3/2)",
      sp.simplify(sP.subs(t, 1 + sp.sqrt(sp.Rational(3, 2)))) == 0 and sp.simplify(1 / (sp.sqrt(6) - 2) - (1 + sp.sqrt(sp.Rational(3, 2)))) == 0)
# simulate collision time numerically for T = 1.3
def sim_collision(Tv):
    def pos(tt, t0):
        u = tt - t0
        if u < 0: return None
        if u <= 1: return 6 * u - 3 * u * u
        return 3 - 2 * (u - 1) ** 2
    tt = Tv
    while tt < 10:
        if pos(tt, 0) - pos(tt, Tv) <= 0: return tt
        tt += 1e-6
check("Q10(a) simulation T=1.3: collision at (3-√6)T+1", abs(sim_collision(1.3) - ((3 - math.sqrt(6)) * 1.3 + 1)) < 1e-5)
T2 = 1 + sp.sqrt(sp.Rational(2, 3))
tc2 = sp.simplify(tc.subs(Tt, T2))
check("Q10(b) T = 1+√(2/3): collision at t = 2, 1 m up the slope", tc2 == 2 and sP.subs(t, 2) == 1 and sp.simplify(sQ.subs({t: 2, Tt: T2})) == 1)
distP = 3 + (3 - sP.subs(t, 2)); distQ = sp.simplify(sQ.subs({t: 2, Tt: T2}))
check("Q10(b) P travels 3+2 = 5 m, Q travels 1 m (Q still rising): friction work 4×6 = 24 J", distP == 5 and distQ == 1 and sp.simplify(2 - T2) < 1 and 4 * (distP + distQ) == 24)
KEloss = 2 * 36 - sp.Rational(1, 2) * 4 * 4**2 - 4 * 10 * sp.Rational(1, 2) * 1  # P
KEq = 2 * 36 - sp.Rational(1, 2) * 4 * (6 - 6 * (2 - T2)) ** 2 - 4 * 10 * sp.Rational(1, 2) * 1
check("Q10(b) energy check: P loses 20 J, Q loses 4 J to friction", KEloss == 20 and sp.simplify(KEq) == 4)

# ---------------------------------------------------------------- Q11 two trains
P0, k0, m0 = 3.0, 0.7, 2.0
vA = lambda T: P0**2 * (1 - math.exp(-k0 * T / (2 * m0))) ** 2 / k0**2
vB = lambda T: 4 * P0**2 * (1 - math.exp(-k0 * T / (4 * m0))) ** 2 / k0**2
sA = integrate.solve_ivp(lambda T, V: [(P0 * math.sqrt(max(V[0], 0)) - k0 * V[0]) / m0], [0, 10], [1e-14], rtol=1e-11, atol=1e-14, dense_output=True)
sB = integrate.solve_ivp(lambda T, V: [(2 * P0 * math.sqrt(max(V[0], 0)) - k0 * V[0]) / (2 * m0)], [0, 10], [1e-14], rtol=1e-11, atol=1e-14, dense_output=True)
check("Q11(i) v_A formula matches m v' = P√v - kv (numeric)", all(abs(sA.sol(T)[0] - vA(T)) < 1e-5 for T in [1, 3, 8]))
check("Q11(i) v_B = 4P²(1-e^{-kt/4m})²/k² matches 2m v' = 2P√v - kv", all(abs(sB.sol(T)[0] - vB(T)) < 1e-5 for T in [1, 3, 8]))
E_ = sp.symbols("E", positive=True)
check("Q11(ii) 3(1-E²) = 4(1-E) gives E = e^{-kt/4m} = 1/3", sp.solve(sp.Eq(3 * (1 - E_**2), 4 * (1 - E_)), E_) == [sp.Rational(1, 3), 1] or set(sp.solve(sp.Eq(3 * (1 - E_**2), 4 * (1 - E_)), E_)) == {sp.Rational(1, 3), 1})
tstar = 4 * m0 * math.log(3) / k0
check("Q11(ii) v_A = 64P²/(81k²), v_B = 16P²/(9k²) and 9v_A = 4v_B",
      abs(vA(tstar) - 64 * P0**2 / (81 * k0**2)) < 1e-10 and abs(vB(tstar) - 16 * P0**2 / (9 * k0**2)) < 1e-10 and abs(9 * vA(tstar) - 4 * vB(tstar)) < 1e-9)
ok = True
for tp in [0.5, 2, 6]:
    va = vA(tstar) * math.exp(-k0 * tp / m0); vb = vB(tstar) * math.exp(-k0 * tp / (2 * m0))
    ok &= abs(k0**2 * vb**2 - 4 * P0**2 * va) < 1e-9
check("Q11(iii) after switch-off k² v_B² = 4P² v_A", ok)

# ---------------------------------------------------------------- Q12 pdf kx e^{-ax^2}
a_ = sp.symbols("a", positive=True)
kk = 2 * a_ / (1 - sp.exp(-a_))
check("Q12 k = 2a/(1-e^{-a}) normalises", sp.simplify(sp.integrate(kk * x * sp.exp(-a_ * x**2), (x, 0, 1)) - 1) == 0)
check("Q12 f' = k e^{-ax²}(1-2ax²): turning point x = 1/√(2a)",
      sp.simplify(sp.diff(x * sp.exp(-a_ * x**2), x) - sp.exp(-a_ * x**2) * (1 - 2 * a_ * x**2)) == 0)
F = lambda X, A: (1 - math.exp(-A * X * X)) / (1 - math.exp(-A))
h = lambda A: math.sqrt(-math.log((1 + math.exp(-A)) / 2) / A)
check("Q12 median h = √(-(1/a) ln((1+e^{-a})/2)) (numeric a=0.3, 2, 5)", all(abs(F(h(A), A) - 0.5) < 1e-12 for A in [0.3, 2, 5]))
a_star = -math.log(2 * math.exp(-0.5) - 1)
check("Q12 threshold -ln(2e^{-1/2}-1) ≈ 1.546 > 1/2", abs(a_star - 1.5460) < 1e-3 and a_star > 0.5)
mode = lambda A: 1.0 if A <= 0.5 else 1 / math.sqrt(2 * A)
check("Q12 h > m exactly when a > threshold (scan a in (0,6))",
      all((h(A) > mode(A)) == (A > a_star) for A in np.linspace(0.01, 6, 3000) if abs(A - a_star) > 1e-6))
ok = True
for A in [1.7, 3, 6]:
    m = mode(A)
    cond = (F(h(A), A) - F(m, A)) / F(h(A), A)
    ok &= abs(cond - (2 * math.exp(-0.5) - math.exp(-A) - 1) / (1 - math.exp(-A))) < 1e-12
check("Q12 P(X>m | X<h) = (2e^{-1/2} - e^{-a} - 1)/(1-e^{-a})", ok)
check("Q12 sketch: inflection of kxe^{-ax²} at x = √(3/(2a))",
      sp.simplify(sp.diff(x * sp.exp(-a_ * x**2), x, 2).subs(x, sp.sqrt(3 / (2 * a_)))) == 0)

# ---------------------------------------------------------------- Q13 red and white balls
def exp_reward(b, r, n):
    """Strategy: draw until n whites (or a red). Reward n * P(first n white)."""
    if n > b - r: return Fr(0)
    pr = Fr(1)
    for i in range(n):
        pr *= Fr(b - r - i, b - i)
    return n * pr
ok = True
for b in range(2, 30):
    for r in range(1, b):
        best = max(exp_reward(b, r, n) for n in range(0, b - r + 1))
        ok &= exp_reward(b, r, (b + 1) // (r + 1)) == best
check("Q13 n = ⌊(b+1)/(r+1)⌋ maximises expected reward (all 1 ≤ r < b < 30)", ok)
ok = True
for b in range(3, 25):
    for r in range(1, b):
        for n in range(0, b - r):
            g = Fr(b - r - n, b - n) - Fr(r * n, b - n)
            ok &= (g == Fr(b - r - n * (r + 1), b - n))
check("Q13 expected gain of next draw = (b - r - n(r+1))/(b-n), zero at n = (b-r)/(r+1)", ok)
check("Q13 r = 1, b even: reward b/4", all(exp_reward(b, 1, (b + 1) // 2) == Fr(b, 4) for b in range(2, 60, 2)))
check("Q13 r = 1, b odd: reward (b²-1)/(4b)", all(exp_reward(b, 1, (b + 1) // 2) == Fr(b * b - 1, 4 * b) for b in range(3, 60, 2)))
# Monte Carlo: b=9, r=2
def mc(b, r, n, N=200000):
    tot = 0
    for _ in range(N):
        perm = rng.permutation(b)
        if np.all(perm[:n] >= r): tot += n
    return tot / N
check("Q13 simulation b=9, r=2, n=3: mean ≈ exact", abs(mc(9, 2, 3) - float(exp_reward(9, 2, 3))) < 0.02)

# ---------------------------------------------------------------- Q14 sixpences
def p_all(r):
    return Fr(sum(1 for w in product(range(3), repeat=r) if len(set(w)) == 3), 3**r)
check("Q14 P(every pudding has one) = 1 - 3(2/3)^r + 3(1/3)^r (r=1..8, enumeration)",
      all(p_all(r) == 1 - 3 * Fr(2, 3) ** r + 3 * Fr(1, 3) ** r for r in range(1, 9)))
check("Q14 P(some pudding empty) < 1/3 iff r >= 6 (r=1..40)", all(((1 - (1 - 3 * Fr(2, 3) ** r + 3 * Fr(1, 3) ** r)) < Fr(1, 3)) == (r >= 6) for r in range(1, 41)))
check("Q14 r=5: P(empty) = 31/81 > 1/3; r=6: 63/243 = 7/27 < 1/3",
      1 - p_all(5) == Fr(31, 81) and 1 - p_all(6) == Fr(7, 27))
cnt222 = sum(1 for w in product(range(3), repeat=6) if all(w.count(i) == 2 for i in range(3)))
check("Q14 P(2,2,2 | none empty) = 90/540 = 1/6", cnt222 == 90 and Fr(cnt222, 3**6) / p_all(6) == Fr(1, 6))
U = rng.random((400000, 3)) < 0.3
lhs = np.mean(U.any(axis=1))
pa, pb, pc = U.mean(axis=0)
rhs = pa + pb + pc - np.mean(U[:, 0] & U[:, 1]) - np.mean(U[:, 1] & U[:, 2]) - np.mean(U[:, 2] & U[:, 0]) + np.mean(U.all(axis=1))
check("Q14 inclusion-exclusion identity holds exactly on simulated events", abs(lhs - rhs) < 1e-12)

# ---------------------------------------------------------------- cross-checks: 2004 Hints and Answers (OCR)
xx = sp.symbols("xx")
# Q1: H&A says squaring twice gives x^4 - 6x^3 + 9x^2 - 4x = 0 for all three parts (roots 0, 1, 4)
quart = xx**4 - 6 * xx**3 + 9 * xx**2 - 4 * xx
check("H&A Q1 quartic x^4-6x^3+9x^2-4x = x(x-1)^2(x-4)", sp.expand(xx * (xx - 1)**2 * (xx - 4) - quart) == 0)
# (i) sqrt(3x^2+1) = 2x+1 - sqrt x -> 2(2x+1)sqrt x = x^2+5x -> 4x(2x+1)^2 - x^2(x+5)^2
e1 = sp.expand(4 * xx * (2 * xx + 1)**2 - xx**2 * (xx + 5)**2)
# (ii) sqrt(3x^2+1) = 2 sqrt x - x + 1 -> 3x^2+1 = 4x + (1-x)^2 + 4(1-x)sqrt x -> 2x^2+2x... square
e2 = sp.expand((3 * xx**2 + 1 - 4 * xx - (1 - xx)**2)**2 - 16 * (1 - xx)**2 * xx)
# (iii) sqrt(3x^2+1) = 2 sqrt x + x - 1
e3 = sp.expand((3 * xx**2 + 1 - 4 * xx - (xx - 1)**2)**2 - 16 * (xx - 1)**2 * xx)
check("H&A Q1 each part squares out to a multiple of the same quartic",
      all(sp.simplify(sp.cancel(e / quart)).is_number for e in [e1, e2, e3]))
# Q2: S = 2 sqrt(alpha^2 - 8) lies on 4 alpha^2 - S^2 = 32
al = sp.symbols("al", positive=True)
check("H&A Q2 S=2sqrt(a^2-8) is the hyperbola 4a^2 - S^2 = 32, through (2sqrt2, 0), asymptote S = 2a",
      sp.simplify(4 * al**2 - (2 * sp.sqrt(al**2 - 8))**2 - 32) == 0 and sp.limit(2 * sp.sqrt(al**2 - 8) - 2 * al, al, sp.oo) == 0)
# Q3: near x = 2, y ~ 6(x-2)^4 (a minimum, not an inflexion)
yy = xx * (xx + 1) * (xx - 2)**4
check("H&A Q3 y/(x-2)^4 -> 6 as x -> 2", sp.limit(yy / (xx - 2)**4, xx, 2) == 6)
# Q5: putting t = 0 and t = pi/2 gives B = pi + (pi/2)A and A = -2 + (pi/2)B, so A = -2, B = 0
A_, B_ = sp.symbols("A_ B_")
I = lambda tt: sp.integrate((xx + A_ * sp.sin(xx) + B_ * sp.cos(xx)) * sp.sin(xx + tt), (xx, 0, sp.pi))
eqs = [sp.Eq(B_, 0 + I(0)), sp.Eq(sp.pi / 2 + A_, sp.pi / 2 + I(sp.pi / 2))]
check("H&A Q5 t=0 and t=pi/2 equations give A=-2, B=0", sp.solve(eqs, [A_, B_]) == {A_: -2, B_: 0})
# Q7: x = sin(5pi/8) satisfies 8x^4 - 8x^2 + 1 = 0 with x^2 = 1/2 + 1/(2 sqrt2)
s58 = sp.sin(5 * sp.pi / 8)
check("H&A Q7 sin^2(5pi/8) = 1/2 + 1/(2sqrt2), root of 8x^4-8x^2+1",
      abs(float(s58**2 - (sp.Rational(1, 2) + 1 / (2 * sp.sqrt(2))))) < 1e-14 and abs(float(8 * s58**4 - 8 * s58**2 + 1)) < 1e-14)
# Q10(ii): at t=2, KE = 32 + 48 = 80 J, PE gained 40 J, initial KE 144 J, so friction 24 J
vP, vQ = 4.0, 6 - 6 * (1 - math.sqrt(2 / 3))
check("H&A Q10 v_Q(2) = 2sqrt6; KE 80 J; PE 40 J; 144 - 80 - 40 = 24 J",
      abs(vQ - 2 * math.sqrt(6)) < 1e-12 and abs(0.5 * 4 * vP**2 + 0.5 * 4 * vQ**2 - 80) < 1e-9
      and abs(4 * 10 * 0.5 * (1 + 1) - 40) < 1e-12 and abs(2 * 0.5 * 4 * 36 - 80 - 40 - 24) < 1e-12)
# Q12: H&A form of h, sqrt((1/a) ln(2/(1+e^-a))), equals ours
check("H&A Q12 h = sqrt((1/a) ln(2/(1+e^{-a}))) agrees with the scheme",
      all(abs(math.sqrt(math.log(2 / (1 + math.exp(-A))) / A) - math.sqrt(-math.log((1 + math.exp(-A)) / 2) / A)) < 1e-14 for A in [0.3, 1, 2.5]))
# Q14: original paper asks P(at least one pudding empty) = 3[(2/3)^r - (1/3)^r]
check("H&A Q14 P_r = 3[(2/3)^r - (1/3)^r] = 1 - P(none empty)",
      all(3 * (Fr(2, 3) ** r - Fr(1, 3) ** r) == 1 - p_all(r) for r in range(1, 12)))

print()
print(f"{len(FAILS)} failure(s)" if FAILS else "ALL CHECKS PASS")
sys.exit(1 if FAILS else 0)
