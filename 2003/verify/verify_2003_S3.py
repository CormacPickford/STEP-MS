"""Independent checks of every numerical/algebraic answer in the 2003 STEP III mark scheme.

Run:  python3 2003/verify/verify_2003_S3.py
Each check prints PASS/FAIL; the script exits non-zero if any check fails.
"""
import itertools
import math
import sys
from fractions import Fraction as Fr

import mpmath as mp
import numpy as np
import sympy as sp
from scipy import integrate, optimize

FAILS = []
rng = np.random.default_rng(20033)


def check(name, cond):
    print(("PASS  " if cond else "FAIL  ") + name)
    if not cond:
        FAILS.append(name)


mp.mp.dps = 40
x, t, T, th = sp.symbols("x t T theta", real=True)

# ---------------------------------------------------------------- Q1 inverse-function derivatives
a, b = sp.symbols("a b", real=True)
dsin = sp.diff(sp.asin((x + a) / (x + b)), x)
dcosh = sp.diff(sp.acosh((x + b) / (x + a)), x)
ok1 = ok2 = True
for av, bv, xv in [(1, 5, 0.3), (-1, 3, -0.5), (2, 7, 4.0), (0.5, 0.9, 1.1)]:
    sub = {a: av, b: bv, x: xv}
    ok1 &= abs(float(dsin.subs(sub)) - math.sqrt(bv - av) / ((xv + bv) * math.sqrt(av + bv + 2 * xv))) < 1e-12
    if xv + av > 0:
        ok2 &= abs(float(dcosh.subs(sub)) + math.sqrt(bv - av) / ((xv + av) * math.sqrt(av + bv + 2 * xv))) < 1e-12
check("Q1 d/dx arcsin((x+a)/(x+b)) = √(b-a)/((x+b)√(a+b+2x)) (incl. a case with x+a<0 but x+b>0, a+b+2x>0)", ok1)
check("Q1 d/dx arcosh((x+b)/(x+a)) = -√(b-a)/((x+a)√(a+b+2x))", ok2)
F1 = -sp.acosh((x + 5) / (x + 1)) / sp.sqrt(2)
F2 = sp.asin((x - 1) / (x + 3)) / sp.sqrt(2)
check("Q1(i) d/dx[-(1/√2) arcosh((x+5)/(x+1))] = 1/((x+1)√(x+3)) on x>-1",
      all(abs(float(sp.diff(F1, x).subs(x, xv)) - 1 / ((xv + 1) * math.sqrt(xv + 3))) < 1e-12 for xv in [-0.9, -0.2, 0.5, 3, 20]))
check("Q1(ii) d/dx[(1/√2) arcsin((x-1)/(x+3))] = 1/((x+3)√(x+1)) on x>-1 (including -1<x<1, where x+a<0)",
      all(abs(float(sp.diff(F2, x).subs(x, xv)) - 1 / ((xv + 3) * math.sqrt(xv + 1))) < 1e-12 for xv in [-0.9, -0.2, 0.5, 3, 20]))
check("Q1(ii) agrees with √2 arctan(√((x+1)/2)) up to a constant",
      len({round(float(F2.subs(x, xv)) - math.sqrt(2) * math.atan(math.sqrt((xv + 1) / 2)), 12) for xv in [-0.9, 0, 1, 5, 40]}) == 1)
check("Q1(i) agrees with (1/√2) ln|(√(x+3)-√2)/(√(x+3)+√2)| up to a constant",
      len({round(float(F1.subs(x, xv)) - math.log(abs((math.sqrt(xv + 3) - math.sqrt(2)) / (math.sqrt(xv + 3) + math.sqrt(2)))) / math.sqrt(2), 12) for xv in [-0.9, 0, 1, 5, 40]}) == 1)
check("Q1(ii) (x-1)/(x+3) ∈ (-1, 1) for all x > -1", all(-1 < (xv - 1) / (xv + 3) < 1 for xv in np.linspace(-0.999, 1000, 5000)))

# ---------------------------------------------------------------- Q2 binomial series
check("Q2 C(2r,r) = (1·3···(2r-1))/r! · 2^r for r = 1..30",
      all(math.comb(2 * r, r) == math.prod(range(1, 2 * r, 2)) * 2**r // math.factorial(r) and math.prod(range(1, 2 * r, 2)) * 2**r % math.factorial(r) == 0 for r in range(1, 31)))
p = sp.symbols("p")
ser = sp.series((1 - p) ** sp.Rational(-1, 2), p, 0, 4).removeO()
check("Q2(i) (1-p)^{-1/2} = 1 + p/2 + 3p²/8 + 5p³/16 + ...", sp.expand(ser - (1 + p / 2 + 3 * p**2 / 8 + 5 * p**3 / 16)) == 0)
check("Q2(i) coefficient of p^r is C(2r,r)/4^r (r=0..12)",
      all(sp.series((1 - p) ** sp.Rational(-1, 2), p, 0, 13).removeO().coeff(p, r) == sp.Rational(math.comb(2 * r, r), 4**r) for r in range(13)))
check("Q2(i) Σ C(2r,r)/8^r = √2 (p = 1/2; 400 terms)", abs(mp.nsum(lambda r: mp.binomial(2 * r, r) / mp.mpf(8) ** r, [0, mp.inf]) - mp.sqrt(2)) < 1e-30)
check("Q2(ii) Σ (2r+1)C(2r,r)/5^r = 5√5", abs(mp.nsum(lambda r: (2 * r + 1) * mp.binomial(2 * r, r) / mp.mpf(5) ** r, [0, mp.inf]) - mp.sqrt(5) ** 3) < 1e-30)
u = sp.symbols("u")
fser = (1 - 4 * u) ** sp.Rational(-1, 2)
check("Q2(ii) f + 2u f' = (1-4u)^{-3/2} where f = Σ C(2r,r) u^r", sp.simplify(fser + 2 * u * sp.diff(fser, u) - (1 - 4 * u) ** sp.Rational(-3, 2)) == 0)

# ---------------------------------------------------------------- Q3 tanh-type function
mm = sp.symbols("m", positive=True, integer=True)
check("Q3 (1+x)^m + (1-x)^m > 0 for all real x (m=1..9, dense grid)",
      all(np.all((1 + xs) ** m_ + (1 - xs) ** m_ > 0) for m_ in range(1, 10) for xs in [np.linspace(-50, 50, 20001)]))
ok = True
for m_ in range(1, 8):
    f = ((1 + x) ** m_ - (1 - x) ** m_) / ((1 + x) ** m_ + (1 - x) ** m_)
    ok &= sp.simplify(sp.diff(f, x) - 4 * m_ * (1 - x**2) ** (m_ - 1) / ((1 + x) ** m_ + (1 - x) ** m_) ** 2) == 0
check("Q3 f'(x) = 4m(1-x²)^{m-1}/((1+x)^m + (1-x)^m)² (m = 1..7)", ok)
f5 = ((1 + x) ** 5 - (1 - x) ** 5) / ((1 + x) ** 5 + (1 - x) ** 5)
check("Q3 m=5: f = x(x⁴+10x²+5)/(5x⁴+10x²+1)", sp.simplify(f5 - x * (x**4 + 10 * x**2 + 5) / (5 * x**4 + 10 * x**2 + 1)) == 0)
check("Q3 m=5: f(1/x) = 1/f(x)", sp.simplify(f5.subs(x, 1 / x) - 1 / f5) == 0)
check("Q3 m=5: oblique asymptote y = x/5 (f - x/5 → 0)", sp.limit(f5 - x / 5, x, sp.oo) == 0)
check("Q3 m=5: f(1) = 1, f(-1) = -1, f odd, f(0) = 0", f5.subs(x, 1) == 1 and f5.subs(x, -1) == -1 and sp.simplify(f5.subs(x, -x) + f5) == 0)
check("Q3 m=5: f = tanh(5 artanh x) on (-1,1)", all(abs(float(f5.subs(x, xv)) - math.tanh(5 * math.atanh(xv))) < 1e-12 for xv in [-0.9, -0.3, 0.2, 0.7]))
check("Q3 m=5: f - x/5 = 16x(x²+... )/(...) has sign of x (curve above asymptote for x>0)",
      all((float(f5.subs(x, xv)) - xv / 5) * xv > 0 for xv in [-10, -2, -0.5, 0.5, 2, 10]))
check("Q3 m=5: f(x) = ±1 only at x = ±1 (curves y=f, y=1/f meet only at (1,1), (-1,-1))",
      set(sp.solve(sp.numer(sp.together(f5 - 1)), x)) == {1} and set(sp.solve(sp.numer(sp.together(f5 + 1)), x)) == {-1})

# ---------------------------------------------------------------- Q4 tangents to x=t², y=t+t³
quadT = sp.expand((2 * t * (1 + T**2 + T * t + t**2) - (1 + 3 * t**2) * (T + t)))
check("Q4 chord/tangent condition: 2tT² - (1+t²)T + t(1-t²) = 0", sp.expand(quadT - (2 * t * T**2 - (1 + t**2) * T + t * (1 - t**2))) == 0)
check("Q4 roots T = t and T = (1-t²)/(2t)", set(sp.solve(quadT, T)) == {t, (1 - t**2) / (2 * t)})
check("Q4 (1-t²)/(2t) = t ⇔ 3t² = 1", set(sp.solve(sp.Eq((1 - t**2) / (2 * t), t), t)) == {-1 / sp.sqrt(3), 1 / sp.sqrt(3)})
check("Q4 the point T on the curve lies on the tangent at t (t = 0.7)",
      abs(((0.7 + 0.7**3) + (1 + 3 * 0.49) / 1.4 * (((1 - 0.49) / 1.4) ** 2 - 0.49)) - ((1 - 0.49) / 1.4 + ((1 - 0.49) / 1.4) ** 3)) < 1e-12)
check("Q4 T(tan φ) = tan(π/2 - 2φ)", all(abs((1 - math.tan(ph) ** 2) / (2 * math.tan(ph)) - math.tan(math.pi / 2 - 2 * ph)) < 1e-9 for ph in [0.2, 0.7, 1.1, 2.0]))
Tm = lambda tt: (mp.mpf(1) - tt**2) / (2 * tt)
t0 = mp.tan(7 * mp.pi / 18)
orbit = [t0, Tm(t0), Tm(Tm(t0)), Tm(Tm(Tm(t0)))]
check("Q4 t0 = tan(7π/18): t1 = tan(-5π/18), t2 = tan(π/18), t3 = t0 (P3 = P0, P1 ≠ P0)",
      abs(orbit[1] - mp.tan(-5 * mp.pi / 18)) < 1e-30 and abs(orbit[2] - mp.tan(mp.pi / 18)) < 1e-30 and abs(orbit[3] - t0) < 1e-30 and abs(orbit[1] - t0) > 1)
for tv, nm in [(mp.tan(5 * mp.pi / 18), "tan(5π/18)"), (mp.tan(mp.pi / 18), "tan(π/18)")]:
    o = [tv]
    for _ in range(3):
        o.append(Tm(o[-1]))
    check(f"Q4 second value t0 = {nm}: P3 = P0, P1 ≠ P0", abs(o[3] - tv) < 1e-30 and abs(o[1] - tv) > 1e-3)
# exhaustive: all t0 = tan φ, φ ∈ (0, π/2), 3-cycles: φ = π/6 + kπ/9 minus fixed points
sols = []
for kk in range(9):
    ph = mp.pi / 6 + kk * mp.pi / 9
    ph = ph - mp.pi * mp.floor(ph / mp.pi)
    if 0 < ph < mp.pi / 2 and abs(ph - mp.pi / 6) > 1e-20:
        sols.append(int(mp.nint(ph * 18 / mp.pi)))
check("Q4 all positive t0 with P3 = P0 ≠ P1: φ ∈ {π/18, 5π/18, 7π/18}", sorted(sols) == [1, 5, 7])
# brute-force numeric scan of positive t0 for 3-cycles (sign changes of t3 - t0, excluding poles)
def t3m(t_):
    for _ in range(3):
        t_ = (1 - t_**2) / (2 * t_)
    return t_


ts = np.linspace(0.02, 12, 600001)
vals = t3m(ts) - ts
found = []
for i in np.where(np.sign(vals[:-1]) != np.sign(vals[1:]))[0]:
    if abs(vals[i]) < 1 and abs(vals[i + 1]) < 1:  # genuine root, not a pole
        r = optimize.brentq(lambda u: t3m(u) - u, ts[i], ts[i + 1])
        found.append(round(math.degrees(math.atan(r)), 6))
check(f"Q4 numeric scan of t0 in (0.02, 12): P3 = P0 at φ = {found} degrees (30° is the fixed point 3t² = 1)",
      found == [10.0, 30.0, 50.0, 70.0])

# ---------------------------------------------------------------- Q5 roots of cubics
bb, cc, aa = sp.symbols("b c a", real=True)
check("Q5 quadratic turning point (b, c - b²)", sp.solve(sp.diff(x**2 - 2 * bb * x + cc, x), x) == [bb])
cub = x**3 - 3 * bb**2 * x + cc
check("Q5 cubic: y(-b) = c + 2b³, y(b) = c - 2b³", sp.expand(cub.subs(x, -bb) - (cc + 2 * bb**3)) == 0 and sp.expand(cub.subs(x, bb) - (cc - 2 * bb**3)) == 0)


def n_pos_distinct(coeffs):
    r = np.roots(coeffs)
    real = sorted(rr.real for rr in r if abs(rr.imag) < 1e-9)
    return len(real) == 3 and min(np.diff(real)) > 1e-7 and real[0] > 1e-12


ok = True
for _ in range(20000):
    av, bv, cv = rng.uniform(-3, 3), rng.uniform(0.05, 2), rng.uniform(-8, 8)
    poly = np.poly1d([1, 0, -3 * bv**2, cv])
    shifted = np.polyadd(np.poly1d([1, -av]) ** 3, np.polyadd(-3 * bv**2 * np.poly1d([1, -av]), np.poly1d([cv])))
    pred = abs(cv) < 2 * bv**3 and av > bv and cv < av**3 - 3 * av * bv**2
    ok &= (n_pos_distinct(shifted.coeffs) == pred) or abs(abs(cv) - 2 * bv**3) < 1e-6 or abs(cv - (av**3 - 3 * av * bv**2)) < 1e-6
check("Q5 three distinct positive roots ⇔ |c| < 2b³, a > b, c < a³ - 3ab² (20000 random cases)", ok)
ok = True
for _ in range(5000):
    bv, cv = rng.uniform(-3, 3), rng.uniform(-5, 5)
    r = np.roots([1, -2 * bv, cv])
    two_pos = all(abs(rr.imag) < 1e-12 and rr.real > 0 for rr in r) and abs(r[0] - r[1]) > 1e-9
    ok &= two_pos == (cv < bv**2 and bv > 0 and cv > 0) or abs(cv - bv**2) < 1e-6 or abs(cv) < 1e-6
check("Q5 quadratic two distinct positive roots ⇔ c < b², b > 0, c > 0 (5000 cases)", ok)
av, b2, cv = Fr(3, 2), Fr(13, 12), Fr(-2)
check("Q5 2x³-9x²+7x-1 = 2[(x-3/2)³ - 3(13/12)(x-3/2) - 2]",
      sp.expand(2 * ((x - sp.Rational(3, 2)) ** 3 - 3 * sp.Rational(13, 12) * (x - sp.Rational(3, 2)) - 2) - (2 * x**3 - 9 * x**2 + 7 * x - 1)) == 0)
check("Q5 conditions hold: c²=4 < 4b⁶ = 4(13/12)³, a² = 9/4 > b² = 13/12, c = -2 < a³-3ab² = -3/2",
      cv**2 < 4 * b2**3 and av**2 > b2 and cv < av**3 - 3 * av * b2)
rts = sorted(np.roots([2, -9, 7, -1]).real)
check(f"Q5 roots of 2x³-9x²+7x-1: {rts[0]:.4f}, {rts[1]:.4f}, {rts[2]:.4f} all positive, distinct", all(r > 0 for r in rts) and min(np.diff(rts)) > 0.1)

# ---------------------------------------------------------------- Q6 cosine sums
check("Q6 2 sin(θ/2) cos rθ = sin(r+½)θ - sin(r-½)θ", sp.simplify(sp.expand_trig(2 * sp.sin(th / 2) * sp.cos(3 * th) - sp.sin(sp.Rational(7, 2) * th) + sp.sin(sp.Rational(5, 2) * th))) == 0)
ok = True
for A_, B_ in [(1, 3), (2, 5), (3, 7), (1, 6), (4, 6)]:
    S = lambda v: sum(math.cos(r * v) for r in range(A_, B_))
    for v in np.linspace(0.013, 6.2, 400):
        ok &= abs(2 * math.sin(v / 2) * S(v) - 2 * math.cos((A_ + B_ - 1) * v / 2) * math.sin((B_ - A_) * v / 2)) < 1e-10
check("Q6 sum = cos((a+b-1)θ/2) sin((b-a)θ/2) / sin(θ/2)", ok)
ok = True
for A_, B_ in [(1, 3), (2, 5), (3, 7), (1, 6), (4, 6), (2, 9)]:
    S = lambda v: sum(math.cos(r * v) for r in range(A_, B_))
    pred = sorted({(2 * n + 1) * math.pi / (A_ + B_ - 1) for n in range(-50, 50) if 0 < (2 * n + 1) * math.pi / (A_ + B_ - 1) < 2 * math.pi}
                  | {2 * n * math.pi / (B_ - A_) for n in range(1, B_ - A_)})
    grid = np.linspace(1e-4, 2 * math.pi - 1e-4, 40001)
    vals = sum(np.cos(r * grid) for r in range(A_, B_))
    roots = []
    for i in np.where(np.sign(vals[:-1]) * np.sign(vals[1:]) <= 0)[0]:
        roots.append(optimize.brentq(S, grid[i], grid[i + 1]))
    # every predicted value is a zero, and every sign change found lies at a predicted value
    ok &= all(abs(S(r)) < 1e-9 for r in pred) and all(any(abs(r - q) < 1e-6 for q in pred) for r in roots)
    ok &= abs(S(0.0) - (B_ - A_)) < 1e-12
check("Q6 zeros in (0,2π) are exactly θ = (2n+1)π/(a+b-1) and θ = 2nπ/(b-a) (b-a ∤ n); θ = 2kπ never a zero (6 (a,b) pairs)", ok)

# ---------------------------------------------------------------- Q7 Simson line
s, tt, A, B = sp.symbols("s t a b", real=True)
Nx = (A * B**2 - A * (B * tt - A * s)) / (A**2 + B**2)
Ny = (A**2 * B + B * (B * tt - A * s)) / (A**2 + B**2)
check("Q7 N lies on AB: x/a + y/b = 1", sp.simplify(Nx / A + Ny / B - 1) == 0)
check("Q7 PN ⟂ AB: (N - P)·(-a, b) = 0", sp.simplify((Nx - s) * (-A) + (Ny - tt) * B) == 0)
# on XY: x/s + y/t = 1 under the circle condition (t-b)t = -s(s-a)
circ = sp.expand((tt - B) * tt + s * (s - A))
onXY = sp.together(Nx * tt + Ny * s - s * tt)
check("Q7 condition ((t-b)/s)(t/(s-a)) = -1 ⇔ s² + t² - as - bt = 0 (circle on diameter AB, through O)",
      sp.expand(circ - (s**2 + tt**2 - A * s - B * tt)) == 0)
red = sp.simplify(sp.numer(onXY))
check("Q7 (a²+b²)(N_x t + N_y s - st) = (a s - b t)... factor contains circle", sp.rem(sp.Poly(sp.expand(sp.numer(onXY)), s), sp.Poly(circ, s)).is_zero)
ok = True
for _ in range(200):
    av, bv = rng.uniform(0.5, 3, 2)
    ang = rng.uniform(0, 2 * math.pi)
    cx, cy, r = av / 2, bv / 2, math.hypot(av, bv) / 2
    sv, tv = cx + r * math.cos(ang), cy + r * math.sin(ang)
    nx = float(Nx.subs({A: av, B: bv, s: sv, tt: tv})); ny = float(Ny.subs({A: av, B: bv, s: sv, tt: tv}))
    ok &= abs(nx * tv + ny * sv - sv * tv) < 1e-9
check("Q7 random P on circumcircle of OAB: N, X, Y collinear (Simson line)", ok)

# ---------------------------------------------------------------- Q8 differential equations
X, Y = sp.symbols("x y", real=True)
c0 = sp.symbols("c")
Fc = (Y + 2 * X) ** 3 * (Y - 4 * X)
check("Q8 gradient of (y+2x)³(y-4x)=c is (16x-y)/(2y-5x)", sp.simplify(-sp.diff(Fc, X) / sp.diff(Fc, Y) - (16 * X - Y) / (2 * Y - 5 * X)) == 0)
Fn = (Y - 5 * X) ** 2 * (Y - 2 * X)
check("Q8 (y-5x)²(y-2x) = C gives dy/dx = (10x-4y)/(3x-y)", sp.simplify(-sp.diff(Fn, X) / sp.diff(Fn, Y) - (10 * X - 4 * Y) / (3 * X - Y)) == 0)
n_, a_, b_ = sp.symbols("n a b")
Fg = (Y + a_ * X) ** n_ * (Y + b_ * X)
grad = sp.simplify(-sp.diff(Fg, X) / sp.diff(Fg, Y))
solsab = sp.solve([sp.Eq(a_ + b_, -7), sp.Eq(a_ * b_, 10), sp.Eq((n_ - 1) * (b_ - a_), n_ + 1)], [a_, b_, n_], dict=True)
check("Q8 matching gives (a,b,n) = (-5,-2,2) or (-2,-5,1/2)", {(s_[a_], s_[b_], s_[n_]) for s_ in solsab} == {(-5, -2, 2), (-2, -5, sp.Rational(1, 2))})
check("Q8 generic gradient formula equals target for (a,b,n)=(-5,-2,2)", sp.simplify(grad.subs({a_: -5, b_: -2, n_: 2}) - (10 * X - 4 * Y) / (3 * X - Y)) == 0)
sol_ivp = integrate.solve_ivp(lambda xx, yy: (10 * xx - 4 * yy) / (3 * xx - yy), [1, 1.6], [7.0], rtol=1e-11, atol=1e-12, dense_output=True)
inv = [(yy - 5 * xx) ** 2 * (yy - 2 * xx) for xx, yy in zip(sol_ivp.t, sol_ivp.y[0])]
check("Q8 numerical solution of the ODE keeps (y-5x)²(y-2x) constant", max(inv) - min(inv) < 1e-6)

# ---------------------------------------------------------------- Q9 elastic string on a hoop
m, g, aR, al = sp.symbols("m g a alpha", positive=True)
V = -m * g * aR * sp.cos(th) + al * m * g / (2 * aR) * (2 * aR * sp.cos(th / 2) - aR) ** 2
dV = sp.diff(V, th)
check("Q9 V'(θ) = mga sin(θ/2)[2cos(θ/2) - α(2cos(θ/2) - 1)]",
      sp.simplify(dV - m * g * aR * sp.sin(th / 2) * (2 * sp.cos(th / 2) - al * (2 * sp.cos(th / 2) - 1))) == 0)
check("Q9 equilibrium cos(θ/2) = α/(2(α-1)) ∈ (1/2, 1) ⇔ α > 2 (α = 2.5, 3, 10)", all(0.5 < av / (2 * (av - 1)) < 1 for av in [2.5, 3, 10]) and not (1.5 / (2 * 0.5) < 1))
alv = 2 + sp.sqrt(2)
check("Q9 α = 2+√2 gives θ = π/2", sp.simplify(dV.subs({al: alv, th: sp.pi / 2})) == 0)
k2 = sp.simplify(sp.diff(V, th, 2).subs({al: alv, th: sp.pi / 2}) / (m * aR**2))
check("Q9 φ'' ≈ -g(√2+1)/(2a) φ (V''/(ma²) at θ=π/2)", sp.simplify(k2 - g * (sp.sqrt(2) + 1) / (2 * aR)) == 0)
# numerical integration of the full equation from θ = π/2 + 0.01
gv, av_ = 9.8, 1.0
acc = sp.lambdify(th, (-dV / (m * aR**2)).subs({al: alv, g: gv, aR: av_, m: 1}))
sol = integrate.solve_ivp(lambda tt_, Z: [Z[1], acc(Z[0])], [0, 5], [math.pi / 2 + 0.01, 0], rtol=1e-11, atol=1e-13, max_step=0.01)
om = math.sqrt(gv * (math.sqrt(2) + 1) / (2 * av_))
check("Q9 simulation: small displacement gives SHM about π/2 with ω² = g(√2+1)/(2a)",
      abs(sol.y[0][-1] - (math.pi / 2 + 0.01 * math.cos(om * 5))) < 2e-4 and np.max(np.abs(sol.y[0] - math.pi / 2)) < 0.0101)
check("Q9 string taut at θ=π/2: HP = a√2 > a", math.sqrt(2) > 1)

# ---------------------------------------------------------------- Q10 x'' = k x x'
k, d, U = sp.symbols("k d U", positive=True)
xi = d * sp.tan(sp.pi / 4 + k * d * t / 2)
check("Q10(i) x = d tan(π/4 + kdt/2) solves x'' = kx x', x(0)=d, x'(0)=kd²",
      sp.simplify(sp.diff(xi, t, 2) - k * xi * sp.diff(xi, t)) == 0 and sp.simplify(xi.subs(t, 0) - d) == 0 and sp.simplify(sp.diff(xi, t).subs(t, 0) - k * d**2) == 0)
check("Q10(i) blow-up when π/4 + kdt/2 = π/2, t = π/(2dk)", sp.solve(sp.Eq(sp.pi / 4 + k * d * t / 2, sp.pi / 2), t) == [sp.pi / (2 * d * k)])
Un = sp.symbols("U_n", negative=True)
c = sp.sqrt(d**2 - 2 * Un / k)
K = (c - d) / (c + d)
xii = c * (1 - K * sp.exp(c * k * t)) / (1 + K * sp.exp(c * k * t))
check("Q10(ii) x = c(1 - K e^{ckt})/(1 + K e^{ckt}), c² = d² - 2U/k, K = (c-d)/(c+d) solves the ODE",
      all(abs(float((sp.diff(xii, t, 2) - k * xii * sp.diff(xii, t)).subs({k: 0.7, d: 1.3, Un: -0.9, t: tv}))) < 1e-10 for tv in [0, 0.5, 2, 5]))
check("Q10(ii) initial conditions x(0)=d, x'(0)=U", sp.simplify(xii.subs(t, 0) - d) == 0 and abs(float(sp.diff(xii, t).subs(t, 0).subs({k: 0.7, d: 1.3, Un: -0.9})) + 0.9) < 1e-12)
check("Q10(ii) x → -√(d² - 2U/k) as t → ∞ (k=0.7, d=1.3, U=-0.9)",
      abs(float(xii.subs({k: 0.7, d: 1.3, Un: -0.9, t: 60})) + math.sqrt(1.3**2 + 2 * 0.9 / 0.7)) < 1e-12)
sol = integrate.solve_ivp(lambda tt_, Z: [Z[1], 0.7 * Z[0] * Z[1]], [0, 40], [1.3, -0.9], rtol=1e-11, atol=1e-12)
check("Q10(ii) numerical integration agrees with the limit", abs(sol.y[0][-1] + math.sqrt(1.3**2 + 2 * 0.9 / 0.7)) < 1e-6)

# ---------------------------------------------------------------- Q11 interception
ok = True
for _ in range(3000):
    dv, av, beta, vv = rng.uniform(0.5, 5), rng.uniform(0.2, 5), rng.uniform(0, 2 * math.pi), rng.uniform(0.1, 6)
    # f(t) = |P(t) - A|² - v²t², P(t) - A = (0,-d) + ½at²(sinβ, cosβ)
    tt_ = np.linspace(1e-6, 60, 60001)
    sx = 0.5 * av * tt_**2
    fvals = (sx * math.sin(beta)) ** 2 + (-dv + sx * math.cos(beta)) ** 2 - vv**2 * tt_**2
    hit = np.any(fvals <= 0)
    crit = vv**2 - av * dv * (1 - math.cos(beta))
    if abs(crit) > 1e-2:
        ok &= hit == (crit > 0)
    if crit > 1e-2 and hit:
        idx = np.argmax(fvals <= 0)
        ok &= sx[idx] < dv + 1e-6
check("Q11 Q can hit P ⇔ v² ≥ ad(1-cosβ); if strict, first hit before P has moved distance d (3000 random cases)", ok)
sS = sp.symbols("s", positive=True)
vS, aS, dS, bS = sp.symbols("v a d beta", positive=True)
quad = sp.expand((sS * sp.sin(bS)) ** 2 + (-dS + sS * sp.cos(bS)) ** 2 - 2 * vS**2 * sS / aS)
check("Q11 with s = ½at²: s² - 2s(d cosβ + v²/a) + d² = 0", sp.simplify(quad - (sS**2 - 2 * sS * (dS * sp.cos(bS) + vS**2 / aS) + dS**2)) == 0)

# ---------------------------------------------------------------- Q12 interruptions
check("Q12 P(T > 30) = e^{-3}; E(number of short gaps before a long one) = (1-q)/q = e³ - 1", abs((1 - math.exp(-3)) / math.exp(-3) - (math.e**3 - 1)) < 1e-12)
cm = integrate.quad(lambda s_: s_ * 0.1 * math.exp(-s_ / 10), 0, 30)[0] / (1 - math.exp(-3))
check("Q12 E(T | T < 30) = 10 - 30/(e³ - 1) ≈ 8.428", abs(cm - (10 - 30 / (math.e**3 - 1))) < 1e-10)
check("Q12 expected wait = (e³-1)(10 - 30/(e³-1)) = 10e³ - 40 ≈ 160.86 min", abs((math.e**3 - 1) * cm - (10 * math.e**3 - 40)) < 1e-9)
N = 200000
waits = np.zeros(N); counts = np.zeros(N)
active = np.ones(N, bool)
while active.any():
    gaps = rng.exponential(10, active.sum())
    long_ = gaps >= 30
    idx = np.where(active)[0]
    waits[idx[~long_]] += gaps[~long_]
    counts[idx[~long_]] += 1
    active[idx[long_]] = False
check(f"Q12 simulation: mean count {counts.mean():.3f} ≈ e³-1 = {math.e**3-1:.3f}; mean wait {waits.mean():.2f} ≈ {10*math.e**3-40:.2f}",
      abs(counts.mean() - (math.e**3 - 1)) < 0.15 and abs(waits.mean() - (10 * math.e**3 - 40)) < 1.5)

# ---------------------------------------------------------------- Q13 rabbit burrow
M = sp.Matrix([[1, -sp.Rational(1, 3), 0, -sp.Rational(1, 3)],
               [-sp.Rational(1, 3), 1, -sp.Rational(1, 3), 0],
               [0, -sp.Rational(1, 3), 1, -sp.Rational(1, 3)],
               [-sp.Rational(1, 3), 0, -sp.Rational(1, 3), 1]])
pv = M.solve(sp.Matrix([sp.Rational(1, 3), 0, 0, 0]))
check("Q13 p_A = 7/15, p_B = p_D = 1/5, p_C = 2/15", list(pv) == [sp.Rational(7, 15), sp.Rational(1, 5), sp.Rational(2, 15), sp.Rational(1, 5)])
Mq = sp.Matrix([[1, -sp.Rational(1, 3), -sp.Rational(1, 3)], [-sp.Rational(1, 3), 1, 0], [-sp.Rational(1, 3), 0, 1]])
qv = Mq.solve(sp.Matrix([sp.Rational(1, 3), 0, 0]))
check("Q13 P(leave by A without visiting C | start A) = 3/7", qv[0] == sp.Rational(3, 7))
check("Q13 (iii) conditional probability = (3/7)/(7/15) = 45/49", qv[0] / pv[0] == sp.Rational(45, 49))
N = 200000
nb = {0: (1, 3), 1: (0, 2), 2: (1, 3), 3: (0, 2)}
exitA = 0; exitA_noC = 0
pos = np.zeros(N, int); alive = np.ones(N, bool); seenC = np.zeros(N, bool); left = np.full(N, -1)
while alive.any():
    idx = np.where(alive)[0]
    r = rng.integers(0, 3, idx.size)
    leave = r == 0
    left[idx[leave]] = pos[idx[leave]]
    alive[idx[leave]] = False
    mv = idx[~leave]
    rr = r[~leave]
    newpos = np.array([nb[pp][q - 1] for pp, q in zip(pos[mv], rr)])
    pos[mv] = newpos
    seenC[mv] |= newpos == 2
pA = np.mean(left == 0)
cond = np.mean(~seenC[left == 0])
check(f"Q13 simulation: p_A ≈ {pA:.4f} (7/15 = 0.4667), conditional ≈ {cond:.4f} (45/49 = 0.9184)", abs(pA - 7 / 15) < 0.006 and abs(cond - 45 / 49) < 0.006)

# ---------------------------------------------------------------- Q14 dice generating functions
tz = sp.symbols("t")
G6 = sum(tz**i for i in range(1, 7)) / 6
check("Q14 G² = t²(1+t)²(1-t+t²)²(1+t+t²)²/36", sp.expand(G6**2 - tz**2 * (1 + tz) ** 2 * (1 - tz + tz**2) ** 2 * (1 + tz + tz**2) ** 2 / 36) == 0)
D1 = sum(tz**i for i in [1, 2, 2, 3, 3, 4]); D2 = sum(tz**i for i in [1, 3, 4, 5, 6, 8])
check("Q14 die 1,2,2,3,3,4: t(1+t)(1+t+t²)", sp.expand(D1 - tz * (1 + tz) * (1 + tz + tz**2)) == 0)
check("Q14 die 1,3,4,5,6,8: t(1+t)(1+t+t²)(1-t+t²)²", sp.expand(D2 - tz * (1 + tz) * (1 + tz + tz**2) * (1 - tz + tz**2) ** 2) == 0)
check("Q14 product equals that of two standard dice", sp.expand(D1 * D2 / 36 - G6**2) == 0)
std4 = sorted(i + j for i in range(1, 5) for j in range(1, 5))
found = set()
for d1 in itertools.combinations_with_replacement(range(1, 12), 4):
    for d2 in itertools.combinations_with_replacement(range(1, 12), 4):
        if d1 <= d2 and sorted(i + j for i in d1 for j in d2) == std4:
            found.add((d1, d2))
check(f"Q14 exhaustive search (labels 1..11): four-faced solutions {sorted(found)}",
      found == {((1, 2, 3, 4), (1, 2, 3, 4)), ((1, 2, 2, 3), (1, 3, 3, 5))})
check("Q14 t(1+t)² ↔ 1,2,2,3 and t(1+t²)² ↔ 1,3,3,5", sp.expand(tz * (1 + tz) ** 2 - (tz + 2 * tz**2 + tz**3)) == 0 and sp.expand(tz * (1 + tz**2) ** 2 - (tz + 2 * tz**3 + tz**5)) == 0)
check("Q14 standard four-faced: (t(1+t)(1+t²))²/16", sp.expand((sum(tz**i for i in range(1, 5)) / 4) ** 2 - (tz * (1 + tz) * (1 + tz**2)) ** 2 / 16) == 0)

# ---------------------------------------------------------------- cross-checks: 2003 Hints and Answers (M. Davies)
hx, hy, hth, hp_, ht_ = sp.symbols("hx hy hth hp_ ht_", positive=True)
F1 = -sp.acosh((hx + 5) / (hx + 1)) / sp.sqrt(2)
F2 = sp.asin((hx - 1) / (hx + 3)) / sp.sqrt(2)
check("H&A Q1 d/dx[-(1/sqrt2) arcosh((x+5)/(x+1))] = 1/((x+1)sqrt(x+3)) and d/dx[(1/sqrt2) arcsin((x-1)/(x+3))] = 1/((x+3)sqrt(x+1))",
      all(abs(float(sp.diff(F1, hx).subs(hx, xv)) - 1 / ((xv + 1) * math.sqrt(xv + 3))) < 1e-12
          and abs(float(sp.diff(F2, hx).subs(hx, xv)) - 1 / ((xv + 3) * math.sqrt(xv + 1))) < 1e-12 for xv in (0.3, 2.0, 7.5)))
check("H&A Q2 sum C(2r,r) 8^-r = sqrt2 and sum (2r+1) C(2r,r) 5^-r = 5^(3/2)",
      abs(sum(math.comb(2 * r, r) / 8**r for r in range(200)) - math.sqrt(2)) < 1e-12
      and abs(sum((2 * r + 1) * math.comb(2 * r, r) / 5**r for r in range(400)) - 5**1.5) < 1e-9)
m5 = 5
fH = ((1 + hx)**m5 - (1 - hx)**m5) / ((1 + hx)**m5 + (1 - hx)**m5)
check("H&A Q3 f'(x) = 4m(1-x^2)^{m-1}/((1+x)^m+(1-x)^m)^2 (m = 5); f ~ x/5 for large x; f(1) = 1",
      sp.simplify(sp.diff(fH, hx) - 4 * m5 * (1 - hx**2)**(m5 - 1) / ((1 + hx)**m5 + (1 - hx)**m5)**2) == 0
      and sp.limit(fH - hx / 5, hx, sp.oo) == 0 and fH.subs(hx, 1) == 1)
Tn = lambda t: (1 - t * t) / (2 * t)
t0 = math.tan(7 * math.pi / 18); t1 = Tn(t0)
check("H&A Q4 T = (1-t^2)/(2t) = cot 2theta: tan(7pi/18) -> tan(pi/18)... P3 = P0, P1 != P0; tan(5pi/18) also returns after 3 steps",
      abs(Tn(Tn(Tn(t0))) - t0) < 1e-9 and abs(t1 - t0) > 0.1
      and abs(Tn(Tn(Tn(math.tan(5 * math.pi / 18)))) - math.tan(5 * math.pi / 18)) < 1e-9
      and abs(Tn(math.tan(5 * math.pi / 18)) - math.tan(5 * math.pi / 18)) > 0.1)
aH, bH, cH = 1.5, math.sqrt(13 / 12), -2.0
check("H&A Q5 2x^3 - 9x^2 + 7x - 1 = 2[(x-3/2)^3 - 3(13/12)(x-3/2) - 2]: a = 3/2, b^2 = 13/12, c = -2 satisfy the four conditions",
      sp.expand(2 * ((hx - sp.Rational(3, 2))**3 - 3 * sp.Rational(13, 12) * (hx - sp.Rational(3, 2)) - 2) - (2 * hx**3 - 9 * hx**2 + 7 * hx - 1)) == 0
      and cH + 2 * bH**3 > 0 and cH - 2 * bH**3 < 0 and aH > bH and -aH**3 + 3 * bH**2 * aH + cH < 0)
aa_, bb_ = 3, 8
sols = [2 * n * math.pi / (bb_ - aa_) for n in range(1, 12) if n % (bb_ - aa_)] + [(2 * n + 1) * math.pi / (aa_ + bb_ - 1) for n in range(0, 12)]
check("H&A Q6 theta = 2n pi/(b-a) (b-a not dividing n) and (2n+1)pi/(b+a-1) solve the cosine sum (a, b = 3, 8); theta = 2m pi does not",
      all(abs(sum(math.cos(r * th) for r in range(aa_, bb_))) < 1e-9 for th in sols)
      and abs(sum(math.cos(r * 2 * math.pi) for r in range(aa_, bb_))) > 1)
sa, sb, ss = sp.symbols("sa sb ss", positive=True); st_ = sp.symbols("st_")
Ny = (sa**2 * sb + sb * (sb * st_ - sa * ss)) / (sa**2 + sb**2); Nx = (sa * sb**2 - sa * (sb * st_ - sa * ss)) / (sa**2 + sb**2)
check("H&A Q7 s*N_y + t*N_x - st = -ab(t(t-b) + s(s-a))/(a^2+b^2), so N is on XY when t(t-b) + s(s-a) = 0",
      sp.simplify(ss * Ny + st_ * Nx - ss * st_ + sa * sb * (st_ * (st_ - sb) + ss * (ss - sa)) / (sa**2 + sb**2)) == 0)
hn, ha8, hb8, hkk = sp.symbols("hn ha8 hb8 hkk")
sol8 = sp.solve([-ha8 * hb8 * (hn + 1) - 10 * hkk, -(ha8 * hn + hb8) + 4 * hkk, ha8 + hb8 * hn - 3 * hkk, hn + 1 + hkk], [ha8, hb8, hn, hkk], dict=True)
check("H&A Q8 matching gives (a, b, n) = (-5, -2, 2) or (-2, -5, 1/2); both give (y-2x)(y-5x)^2 = const",
      {(d[ha8], d[hb8], d[hn]) for d in sol8 if d[hkk] != 0} == {(-5, -2, 2), (-2, -5, sp.Rational(1, 2))})
al = 2 + math.sqrt(2)
fdd = lambda th: (al * math.sin(th / 2) * (2 * math.cos(th / 2) - 1) - math.sin(th))   # theta'' a/g
check("H&A Q9 theta'' = (g/a) sin(th/2)[2(al-1)cos(th/2) - al]: equilibrium cos(th/2) = al/(2(al-1)); al = 2+sqrt2 gives th = pi/2 and "
      "omega^2 = g(sqrt2+1)/(2a)",
      all(abs(fdd(th) - math.sin(th / 2) * (2 * (al - 1) * math.cos(th / 2) - al)) < 1e-12 for th in (0.4, 1.3, 2.9))
      and abs(al / (2 * (al - 1)) - math.cos(math.pi / 4)) < 1e-12
      and abs(-(fdd(math.pi / 2 + 1e-6) - fdd(math.pi / 2 - 1e-6)) / 2e-6 - (math.sqrt(2) + 1) / 2) < 1e-6)
kk, dd = 0.7, 1.3
xs = lambda t: dd * math.tan(dd * kk * t / 2 + math.pi / 4)
check("H&A Q10(i) x = d tan(dkt/2 + pi/4) satisfies xdot = k(x^2 + d^2)/2, x(0) = d, and blows up at t = pi/(2dk)",
      abs((xs(0.31 + 1e-6) - xs(0.31 - 1e-6)) / 2e-6 - kk * (xs(0.31)**2 + dd**2) / 2) < 1e-5 and abs(xs(0) - dd) < 1e-12
      and abs((math.pi / 2 - math.pi / 4) * 2 / (dd * kk) - math.pi / (2 * dd * kk)) < 1e-12)
U = -0.4; lam = math.sqrt(dd**2 - 2 * U / kk); A_ = (lam - dd) / (lam + dd)
xu = lambda t: lam * (1 - A_ * math.exp(lam * kk * t)) / (1 + A_ * math.exp(lam * kk * t))
check("H&A Q10(ii) x = lam(1 - A e^{lam k t})/(1 + A e^{lam k t}), A = (lam-d)/(lam+d): x(0) = d, xdot(0) = U, x -> -lam",
      abs(xu(0) - dd) < 1e-12 and abs((xu(1e-6) - xu(-1e-6)) / 2e-6 - U) < 1e-6 and abs(xu(60) + lam) < 1e-9)
vv, aa1, d1, be = 1.6, 0.8, 1.7, 2.0
qq = aa1 * d1 * math.cos(be) + vv**2
T2 = 2 / aa1**2 * (qq - math.sqrt(qq**2 - aa1**2 * d1**2))
check("H&A Q11 (vT)^2 = d^2 + (aT^2/2)^2 - d aT^2 cos(beta) at the smaller root; BC = aT^2/2 <= d when ad cos(beta) + v^2 >= ad",
      abs(vv**2 * T2 - (d1**2 + (aa1 * T2 / 2)**2 - d1 * aa1 * T2 * math.cos(be))) < 1e-12 and qq >= aa1 * d1 and aa1 * T2 / 2 <= d1)
f12 = lambda t: math.exp(-t / 10) / 10
num = integrate.quad(lambda t: t * f12(t), 0, 30)[0]; den = integrate.quad(f12, 0, 30)[0]
check("H&A Q12 E[N] = e^3; mean short gap = 10(e^3-4)/(e^3-1); wait = 10(e^3-4) ~ 160.9 min",
      abs(num / den - 10 * (math.e**3 - 4) / (math.e**3 - 1)) < 1e-10 and abs((math.e**3 - 1) * num / den - 10 * (math.e**3 - 4)) < 1e-9
      and abs(10 * (math.e**3 - 4) - 160.855) < 1e-3)
check("H&A Q13 p = (1/3)p_C + (1/3)p_A, p_C = (2/3)p: p_A = 7/15; P = 1/3 + (2/9)P = 3/7; (3/7)/(7/15) = 45/49",
      Fr(1, 3) / (1 - Fr(2, 9)) == Fr(3, 7) and Fr(3, 7) / Fr(7, 15) == Fr(45, 49)
      and (lambda pA: pA == Fr(1, 3) + Fr(2, 3) * Fr(3, 7) * pA)(Fr(7, 15)))
check("H&A Q14 t(1+t)^2/4 * t(1+t^2)^2/4 = t^2(1+t)^2(1+t^2)^2/16, i.e. dice {1,2,2,3} and {1,3,3,5}",
      sp.expand((ht_ + 2 * ht_**2 + ht_**3) * (ht_ + 2 * ht_**3 + ht_**5) - (ht_ + ht_**2 + ht_**3 + ht_**4)**2) == 0)
print()
print(f"{len(FAILS)} failure(s)" if FAILS else "ALL CHECKS PASS")
sys.exit(1 if FAILS else 0)
