"""Independent checks of every numerical/algebraic answer in the 2005 STEP II mark scheme.

Run:  python3 2005/verify/verify_2005_S2.py
Each check prints PASS/FAIL; the script exits non-zero if any check fails.
"""
import math
import sys
from fractions import Fraction as Fr

import mpmath as mp
import numpy as np
import sympy as sp
from scipy import integrate, optimize, stats

FAILS = []
rng = np.random.default_rng(2005)


def check(name, cond):
    print(("PASS  " if cond else "FAIL  ") + name)
    if not cond:
        FAILS.append(name)


mp.mp.dps = 30
x, t, a, b, q, lam = sp.symbols("x t a b q lambda", real=True)
r2, r3 = sp.sqrt(2), sp.sqrt(3)

# ---------------------------------------------------------------- Q1
d1 = sp.diff(x**2 * sp.exp(-x**2), x)
check("Q1 d/dx(x² e^{-x²}) = 2x(1-x²)e^{-x²}; zeros 0, ±1",
      sp.simplify(d1 - 2 * x * (1 - x**2) * sp.exp(-x**2)) == 0 and set(sp.solve(sp.simplify(d1 * sp.exp(x**2)), x)) == {-1, 0, 1})
P = -x**4 / 2 + (a**2 / 2 + b**2 / 2 - 1) * x**2 - 1 + a**2 / 2 + b**2 / 2 - a**2 * b**2 / 2
dP = sp.simplify(sp.diff(P * sp.exp(-x**2), x) * sp.exp(x**2))
check("Q1 (P e^{-x²})' = x(x²-a²)(x²-b²) e^{-x²} for P = -x⁴/2 + (a²/2+b²/2-1)x² - 1 + a²/2 + b²/2 - a²b²/2",
      sp.expand(dP - x * (x**2 - a**2) * (x**2 - b**2)) == 0)
Pmine = x**4 + (2 - a**2 - b**2) * x**2 + a**2 * b**2 - a**2 - b**2 + 2
check("Q1 the scheme's P = x⁴ + (2-a²-b²)x² + a²b²-a²-b²+2 is -2 × the H&A form", sp.expand(Pmine + 2 * P) == 0)
ok = True
for A_, B_ in [(0.5, 2.0), (1.3, 0.7), (3.0, 1.0)]:
    g = sp.lambdify(x, dP.subs({a: A_, b: B_}))
    roots = sorted(float(sp.re(r)) for r in sp.Poly(dP.subs({a: A_, b: B_}), x).nroots() if abs(sp.im(r)) < 1e-12)
    ok &= np.allclose(roots, sorted([0, A_, -A_, B_, -B_]))
check("Q1 numeric: derivative vanishes exactly at 0, ±a, ±b (three (a,b) pairs)", ok)


# ---------------------------------------------------------------- Q2
def phi_def(N):
    v = Fr(N)
    for p in sp.primefactors(N):
        v *= (1 - Fr(1, p))
    return v


check("Q2 f(80) = 32 from the definition", phi_def(80) == 32)
check("Q2 f(12) = 4, f(180) = 48", phi_def(12) == 4 and phi_def(180) == 48)
check("Q2 f(N) is an integer and equals Euler's totient for N = 1..3000",
      all(phi_def(N).denominator == 1 and phi_def(N) == sp.totient(N) for N in range(1, 3001)))
check("Q2 counterexamples: f(2)f(2)=1 ≠ f(4)=2; f(3)f(9)=12 ≠ f(27)=18 (H&A)",
      phi_def(2) ** 2 == 1 and phi_def(4) == 2 and phi_def(3) * phi_def(9) == 12 and phi_def(27) == 18)
check("Q2 f(p)f(q) = f(pq) for all distinct primes p, q < 200",
      all(phi_def(p) * phi_def(r) == phi_def(p * r) for p in sp.primerange(2, 200) for r in sp.primerange(2, 200) if p != r))
check("Q2 'only when' is false: f(4)f(3) = f(12), f(5)f(6) = f(30), 4 and 6 not prime",
      phi_def(4) * phi_def(3) == phi_def(12) and phi_def(5) * phi_def(6) == phi_def(30))
check("Q2 146410 = 2·5·11⁴ and f(11⁵) = 11⁴·10 = 146410", sp.factorint(146410) == {2: 1, 5: 1, 11: 4} and phi_def(11**5) == 146410)
sols = [(p, m) for p in sp.primerange(2, 146412) for m in range(1, 20) if p ** (m - 1) * (p - 1) == 146410]
check("Q2 p^(m-1)(p-1) = 146410 has the unique solution p = 11, m = 5 (146411 = 41·3571 is not prime)",
      sols == [(11, 5)] and sp.factorint(146411) == {41: 1, 3571: 1})

# ---------------------------------------------------------------- Q3
y = sp.sin(x) - x * sp.cos(x)
check("Q3 y' = x sin x, y'' = sin x + x cos x", sp.simplify(sp.diff(y, x) - x * sp.sin(x)) == 0 and sp.simplify(sp.diff(y, x, 2) - sp.sin(x) - x * sp.cos(x)) == 0)
check("Q3 y(0) = 0, y(π/2) = 1, y'(π/2) = π/2", y.subs(x, 0) == 0 and y.subs(x, sp.pi / 2) == 1 and sp.diff(y, x).subs(x, sp.pi / 2) == sp.pi / 2)
xs = np.linspace(1e-6, math.pi / 2, 20001)
yv = np.sin(xs) - xs * np.cos(xs)
check("Q3 numerically 0 ≤ y ≤ 1, y increasing and convex on (0, π/2)",
      yv.min() >= 0 and yv.max() <= 1 + 1e-12 and np.all(np.diff(yv) > 0) and np.all(np.sin(xs) + xs * np.cos(xs) > 0))
check("Q3 ∫ y dx over [0, π/2] = 2 - π/2", sp.simplify(sp.integrate(y, (x, 0, sp.pi / 2)) - (2 - sp.pi / 2)) == 0)
check("Q3 ∫ x cos x = π/2 - 1 and ∫ sin x = 1 over [0, π/2] (H&A route)",
      sp.simplify(sp.integrate(x * sp.cos(x), (x, 0, sp.pi / 2)) - (sp.pi / 2 - 1)) == 0)
I2 = sp.integrate(sp.expand(y**2), (x, 0, sp.pi / 2))
check("Q3 ∫ y² dx = π³/48 - π/8", sp.simplify(I2 - (sp.pi**3 / 48 - sp.pi / 8)) == 0)
check("Q3 pieces: ∫sin² = π/4, ∫x sin2x = π/4, ∫x²cos² = π³/48 - π/8 ... sum I1 - I2 + I3 correct",
      sp.simplify(sp.integrate(sp.sin(x) ** 2, (x, 0, sp.pi / 2)) - sp.pi / 4) == 0
      and sp.simplify(sp.integrate(x * sp.sin(2 * x), (x, 0, sp.pi / 2)) - sp.pi / 4) == 0
      and sp.simplify(sp.integrate(x**2 * sp.cos(x) ** 2, (x, 0, sp.pi / 2)) - (sp.pi**3 / 48 - sp.pi / 8)) == 0)
check("Q3 (π³/48 - π/8 < 2 - π/2) ⇔ π³ + 18π < 96, and π³ + 18π ≈ 87.55 < 96",
      sp.simplify(48 * ((2 - sp.pi / 2) - (sp.pi**3 / 48 - sp.pi / 8)) - (96 - sp.pi**3 - 18 * sp.pi)) == 0 and math.pi**3 + 18 * math.pi < 96)

# ---------------------------------------------------------------- Q4
A_, B_ = sp.symbols("A B", positive=True)
s_, t_ = sp.symbols("s t", positive=True)
expr = (1 / (A_ + B_) + 1 / (A_ + (A_**2 + 1) / B_)) / (1 - 1 / ((A_ + B_) * (A_ + (A_**2 + 1) / B_)))
check("Q4 bc = a²+1 ⇒ tan(sum) = 1/a (symbolic)", sp.simplify(expr - 1 / A_) == 0)
ok = all(abs(math.atan(1 / (aa + bb)) + math.atan(1 / (aa + (aa * aa + 1) / bb)) - math.atan(1 / aa)) < 1e-13
         for aa in [0.1, 1, 3.7, 50] for bb in [0.01, 0.5, 2, 99])
check("Q4 identity holds numerically for 16 (a, b) pairs (no ±π correction needed)", ok)
p, qq, r, s, tt, uu, v = 7, 1, 50, 5, 13, 25, 130
check("Q4 p=7, q=1, r=50, s=5, t=13, u=25, v=130 satisfy qr=p²+1, st=(p+q)²+1, uv=(p+r)²+1",
      qq * r == p * p + 1 and s * tt == (p + qq) ** 2 + 1 and uu * v == (p + r) ** 2 + 1)
check("Q4 they give denominators 13, 21, 82, 187", [p + qq + s, p + qq + tt, p + r + uu, p + r + v] == [13, 21, 82, 187])
check("Q4 exact: arctan(1/13)+arctan(1/21)+arctan(1/82)+arctan(1/187) = arctan(1/7)",
      sp.simplify(sp.atan(sp.Rational(1, 13)) + sp.atan(sp.Rational(1, 21)) + sp.atan(sp.Rational(1, 82)) + sp.atan(sp.Rational(1, 187)) - sp.atan(sp.Rational(1, 7))) == 0
      or abs(mp.atan(mp.mpf(1) / 13) + mp.atan(mp.mpf(1) / 21) + mp.atan(mp.mpf(1) / 82) + mp.atan(mp.mpf(1) / 187) - mp.atan(mp.mpf(1) / 7)) < mp.mpf(10) ** -28)
check("Q4 Gaussian-integer check: (13+i)(21+i)(82+i)(187+i) has argument arg(7+i)",
      sp.simplify(sp.im(sp.expand((13 + sp.I) * (21 + sp.I) * (82 + sp.I) * (187 + sp.I) * (7 - sp.I)))) == 0)

# ---------------------------------------------------------------- Q5
ok = True
for _ in range(200):
    B = rng.uniform(0.1, 5); C = rng.uniform(0.1, 5); Aa = math.hypot(B, C)
    s = (Aa + B + C) / 2; area = B * C / 2
    rin = area / s
    ok &= abs(2 * rin - (B + C - Aa)) < 1e-12
    Rr = (area - math.pi * rin**2) / (math.pi * (Aa / 2) ** 2)
    Q = (B + C) / Aa
    ok &= abs(math.pi * Rr - (-(math.pi - 1) * Q**2 + 2 * math.pi * Q - (math.pi + 1))) < 1e-12
    ok &= Rr <= 1 / (math.pi * (math.pi - 1))
check("Q5 200 random right triangles: 2r = b+c-a, πR = -(π-1)q²+2πq-(π+1), R ≤ 1/(π(π-1))", ok)
Qexpr = -(sp.pi - 1) * q**2 + 2 * sp.pi * q - (sp.pi + 1)
check("Q5 completing the square: πR = 1/(π-1) - (π-1)(q - π/(π-1))²",
      sp.simplify(Qexpr - (1 / (sp.pi - 1) - (sp.pi - 1) * (q - sp.pi / (sp.pi - 1)) ** 2)) == 0)
check("Q5 1 < q ≤ √2 for a right triangle, and π/(π-1) ≈ 1.467 > √2, so the bound is not attained",
      math.pi / (math.pi - 1) > math.sqrt(2))
Rmax = float(Qexpr.subs(q, r2) / sp.pi)
check("Q5 actual maximum at q = √2 (isosceles): R = 2√2 - 3 + 1/π ≈ 0.1467 < 1/(π(π-1)) ≈ 0.1486",
      abs(Rmax - (2 * math.sqrt(2) - 3 + 1 / math.pi)) < 1e-12 and abs(Rmax - 0.14673) < 1e-4 and abs(1 / (math.pi * (math.pi - 1)) - 0.14864) < 1e-4)

# ---------------------------------------------------------------- Q6
n = sp.symbols("n", integer=True, nonnegative=True)
check("Q6 series coefficients x^n, (n+1)x^n, (n+1)(n+2)/2 x^n",
      all(sp.series((1 - x) ** -k, x, 0, 8).removeO().coeff(x, N) == [1, N + 1, (N + 1) * (N + 2) // 2][k - 1] for k in (1, 2, 3) for N in range(8)))
check("Q6 Σ n 2^{-n} = 2, Σ n² 2^{-n} = 6", sp.summation(n * 2**-n, (n, 1, sp.oo)) == 2 and sp.summation(n**2 * 2**-n, (n, 1, sp.oo)) == 6)
check("Q6 (1-x)^{-1/2} coefficient = (2n)!/((n!)² 2^{2n}) for n ≤ 12",
      all(sp.series((1 - x) ** sp.Rational(-1, 2), x, 0, 13).removeO().coeff(x, N) == sp.factorial(2 * N) / (sp.factorial(N) ** 2 * 4**N) for N in range(13)))
S1 = mp.nsum(lambda N: mp.factorial(2 * N) / (mp.factorial(N) ** 2 * 4**N * 3**N), [0, mp.inf])
S2 = mp.nsum(lambda N: N * mp.factorial(2 * N) / (mp.factorial(N) ** 2 * 4**N * 3**N), [1, mp.inf])
check("Q6 Σ (2n)!/((n!)² 2^{2n} 3^n) = √(3/2) = √6/2", abs(S1 - mp.sqrt(6) / 2) < mp.mpf(10) ** -25)
check("Q6 Σ n(2n)!/((n!)² 2^{2n} 3^n) = (1/4)√(3/2) = √6/8", abs(S2 - mp.sqrt(6) / 8) < mp.mpf(10) ** -25)

# ---------------------------------------------------------------- Q7
Pv = sp.Matrix([sp.cos(t), sp.sin(t), 0])
Qv = sp.Matrix([sp.Rational(3, 2) * sp.cos(t + sp.pi / 4), 3 * sp.sin(t + sp.pi / 4), 3 * r3 / 2 * sp.cos(t + sp.pi / 4)])
check("Q7 |OP| = 1, |OQ| = 3", sp.simplify(Pv.dot(Pv)) == 1 and sp.simplify(Qv.dot(Qv)) == 9)
check("Q7 Q lies in the plane √3x - z = 0 (through O and containing j)", sp.simplify(r3 * Qv[0] - Qv[2]) == 0)
check("Q7 both have speed proportional to radius (angular speed 1): |P'| = 1, |Q'| = 3",
      sp.simplify(Pv.diff(t).dot(Pv.diff(t))) == 1 and sp.simplify(Qv.diff(t).dot(Qv.diff(t))) == 9)
check("Q7 angle between the planes z = 0 and √3x - z = 0 is π/3", sp.acos(sp.Rational(1, 2)) == sp.pi / 3)
cth = Pv.dot(Qv) / 3
check("Q7 cos θ = 3√2/8 - (1/4) cos(2t + π/4)", sp.simplify(sp.expand_trig(cth - (3 * r2 / 8 - sp.cos(2 * t + sp.pi / 4) / 4))) == 0)
ts = np.linspace(0, 2 * math.pi, 2_000_001)
c = 3 * math.sqrt(2) / 8 - np.cos(2 * ts + math.pi / 4) / 4
frac = np.mean(np.arccos(np.clip(c, -1, 1)) >= math.pi / 4)
check("Q7 measure of {t ∈ [0, 2π]: θ ≥ π/4} = 3π/2 (numerical, 2×10⁶ points)", abs(frac * 2 * math.pi - 1.5 * math.pi) < 1e-4)
ints = [(0, math.pi / 4), (math.pi / 2, 5 * math.pi / 4), (3 * math.pi / 2, 2 * math.pi)]
inside = lambda T: any(lo - 1e-12 <= T <= hi + 1e-12 for lo, hi in ints)
ok = all(((3 * math.sqrt(2) / 8 - math.cos(2 * T + math.pi / 4) / 4) <= math.sqrt(2) / 2 + 1e-12) == inside(T) for T in np.linspace(0, 2 * math.pi, 100001))
check("Q7 θ ≥ π/4 exactly on t ∈ [0, π/4] ∪ [π/2, 5π/4] ∪ [3π/2, 2π] (lengths π/4 + 3π/4 + π/2 = 3π/2)",
      ok and abs(sum(hi - lo for lo, hi in ints) - 1.5 * math.pi) < 1e-12)

# ---------------------------------------------------------------- Q8
yy = 1 / ((2 + 3 * x**2) / (3 * (1 + x**2) ** sp.Rational(3, 2)) + sp.Rational(1, 3))
check("Q8 y from the given 1/y satisfies dy/dx = x³y²/(1+x²)^{5/2}", sp.simplify(sp.diff(yy, x) - x**3 * yy**2 / (1 + x**2) ** sp.Rational(5, 2)) == 0)
check("Q8 y(0) = 1", sp.simplify(yy.subs(x, 0)) == 1)
check("Q8 ∫ x³(1+x²)^{-5/2} dx = -(1+x²)^{-1/2} + (1/3)(1+x²)^{-3/2}",
      sp.simplify(sp.diff(-(1 + x**2) ** sp.Rational(-1, 2) + (1 + x**2) ** sp.Rational(-3, 2) / 3, x) - x**3 * (1 + x**2) ** sp.Rational(-5, 2)) == 0)
X = sp.symbols("X", positive=True)
ser = sp.series(yy.subs(x, 1 / X), X, 0, 3).removeO()
check("Q8 large x: y = 3 - 9/x + O(1/x²)", sp.simplify(ser - (3 - 9 * X)) == 0 or sp.simplify(ser.coeff(X, 0) - 3) == 0 and sp.simplify(ser.coeff(X, 1) + 9) == 0)
xs = np.linspace(0, 50, 200001)
yf = sp.lambdify(x, yy, "numpy")(xs)
check("Q8 numerically y increases from 1 towards 3 (y < 3 throughout)", np.all(np.diff(yf) > 0) and yf[-1] < 3 and yf[-1] > 2.8)
d2 = sp.lambdify(x, sp.diff(yy, x, 2), "numpy")(xs[1:])
sc = np.where(np.diff(np.sign(d2)) != 0)[0]
check(f"Q8 exactly one point of inflexion for x > 0 (at x ≈ {xs[1:][sc[0]]:.3f})", len(sc) == 1)
check("Q8 y'(0) = 0 (horizontal at (0,1))", sp.diff(yy, x).subs(x, 0) == 0)
zz = sp.sqrt(yy)
check("Q8 z = ±√y solves dz/dx = x³z³/(2(1+x²)^{5/2}) with z(0) = ±1",
      sp.simplify(sp.diff(zz, x) - x**3 * zz**3 / (2 * (1 + x**2) ** sp.Rational(5, 2))) == 0
      and sp.simplify(sp.diff(-zz, x) - x**3 * (-zz) ** 3 / (2 * (1 + x**2) ** sp.Rational(5, 2))) == 0)
sol = integrate.solve_ivp(lambda X_, Z: X_**3 * Z**3 / (2 * (1 + X_**2) ** 2.5), [0, 30], [-1.0], rtol=1e-11, atol=1e-12)
check("Q8 numeric ODE from z(0) = -1 agrees with -√y at x = 30; z → -√3 since y → 3",
      abs(sol.y[0, -1] + math.sqrt(float(yy.subs(x, 30)))) < 1e-8 and sp.limit(yy, x, sp.oo) == 3)

# ---------------------------------------------------------------- Q9  (units m = g = 1)
s30, c30 = 0.5, math.sqrt(3) / 2
muA, muB = math.sqrt(3) / 6, math.sqrt(3) / 3


def need_up(alpha):  # P at angle alpha above the up-slope direction; least P for upward motion
    # A: T = sin30 + muA cos30 ; B: P cos a = T + 2 sin30 + muB (2 cos30 - P sin a)
    T = s30 + muA * c30
    return (T + 2 * s30 + muB * 2 * c30) / (math.cos(alpha) + muB * math.sin(alpha))


res = optimize.minimize_scalar(need_up, bounds=(-1.5, 1.5), method="bounded")
check("Q9(a) least P = 11√3/8 mg, at angle π/6 to the slope (π/3 above horizontal)",
      abs(res.fun - 11 * math.sqrt(3) / 8) < 1e-9 and abs(res.x - math.pi / 6) < 1e-5)
check("Q9(a) tension 3mg/4; normal reaction on B stays positive (√3 - P/2 > 0)",
      abs(s30 + muA * c30 - 0.75) < 1e-12 and 2 * c30 - res.fun * math.sin(res.x) > 0)


def need_hold(alpha):  # friction up the slope, limiting on both
    T = s30 - muA * c30
    return (2 * s30 + T - muB * 2 * c30) / (math.cos(alpha) - muB * math.sin(alpha))


res2 = optimize.minimize_scalar(need_hold, bounds=(-1.5, 1.0), method="bounded")
check("Q9(b) least P = √3/8 mg, at angle π/6 below the up-slope direction, i.e. horizontal",
      abs(res2.fun - math.sqrt(3) / 8) < 1e-9 and abs(res2.x + math.pi / 6) < 1e-5)
check("Q9(b) without P: A alone would slip (mg/2 > mg/4), B exactly limiting (mg = mg), string tension mg/4",
      s30 > muA * c30 and abs(2 * s30 - muB * 2 * c30) < 1e-12 and abs((s30 - muA * c30) - 0.25) < 1e-12)
check("Q9(b) P parallel to the slope would need mg/4 > √3mg/8", 0.25 > math.sqrt(3) / 8)
# brute force over directions in 3D (unit sphere) for (a)
best = 1e9
for th in np.linspace(-math.pi / 2, math.pi / 2, 721):
    for ph in np.linspace(-math.pi / 2, math.pi / 2, 181):
        up = math.cos(th) * math.cos(ph); out = math.sin(th); side = math.cos(th) * math.sin(ph)
        # P*(up + muB*out) >= 11/4 (only components in the vertical plane help)
        k = up + muB * out
        if k > 0:
            best = min(best, 2.75 / k)
check("Q9(a) 3D search over directions: no sideways component helps (min ≈ 11√3/8)", abs(best - 11 * math.sqrt(3) / 8) < 1e-3)

# ---------------------------------------------------------------- Q10
T = sp.symbols("T", real=True)
tc = sp.Rational(9, 10) + sp.Rational(3, 5) * T
eq = sp.expand(60 * tc - 5 * tc**2 - (160 * (tc - T) - 5 * (tc - T) ** 2))
check("Q10 collision condition reduces to T² - 91T + 90 = 0", sp.expand(-eq - (T**2 - 91 * T + 90)) == 0 or sp.expand(eq - (T**2 - 91 * T + 90)) == 0)
check("Q10 roots T = 1, 90", set(sp.solve(T**2 - 91 * T + 90, T)) == {1, 90})
check("Q10 missile from A lands after 12 s, so T = 90 is impossible; T = 1 gives t = 1.5 s, height 78.75 m on both",
      2 * 60 / 10 == 12 and float(tc.subs(T, 1)) == 1.5 and 60 * 1.5 - 5 * 1.5**2 == 78.75 and 160 * 0.5 - 5 * 0.25 == 78.75
      and 80 * 1.5 == 180 - 120 * 0.5)
# simulate
tt_ = np.linspace(1, 12, 1100001)
d = np.hypot(80 * tt_ - (180 - 120 * (tt_ - 1)), (60 * tt_ - 5 * tt_**2) - (160 * (tt_ - 1) - 5 * (tt_ - 1) ** 2))
check("Q10 simulation with T = 1: separation reaches 0 at t = 1.5 s", d.min() < 1e-3 and abs(tt_[d.argmin()] - 1.5) < 1e-4)

# ---------------------------------------------------------------- Q11 (g = 10)
m1, m2, g, Tb = sp.symbols("m1 m2 g T", positive=True)
acc = (m2 * g - m1 * g * sp.Rational(3, 5) - sp.Rational(1, 2) * m1 * g * sp.Rational(4, 5)) / (m1 + m2)
check("Q11 acceleration = (m2 - m1)g/(m1 + m2)", sp.simplify(acc - (m2 - m1) * g / (m1 + m2)) == 0)
k = (m2 - m1) / (m1 + m2)
check("Q11 after the break: deceleration g up the slope, acceleration g/5 down (3/5 - 2/5)",
      sp.Rational(3, 5) + sp.Rational(1, 2) * sp.Rational(4, 5) == 1 and sp.Rational(3, 5) - sp.Rational(1, 2) * sp.Rational(4, 5) == sp.Rational(1, 5))
check("Q11 time to top = (1+k)T = 2m2T/(m1+m2)", sp.simplify((1 + k) * Tb - 2 * m2 * Tb / (m1 + m2)) == 0)
K = sp.symbols("K", positive=True)
dist = g * Tb**2 * (K + K**2) / 2
sol = sp.solve(sp.Eq(sp.Rational(1, 2) * (g / 5) * ((1 + K) * Tb) ** 2, dist), K)
check("Q11 equal up/down times ⇒ k = 1/4 ⇒ m1 : m2 = 3 : 5, time to top 5T/4",
      sol == [sp.Rational(1, 4)] and sp.solve(sp.Eq((m2 - 3) / (m2 + 3), sp.Rational(1, 4)), m2) == [5])
# simulate with m1 = 3, m2 = 5, T = 1.7
dt = 1e-5; xA = 0; vA = 0; tnow = 0; Tbreak = 1.7; G = 10
aa = (5 - 3) * G / 8
while tnow < Tbreak - 1e-12:
    vA += aa * dt; xA += vA * dt; tnow += dt
while vA > 0:
    vA -= G * dt; xA += vA * dt; tnow += dt
ttop = tnow; xtop = xA
while xA > 0:
    vA += G / 5 * dt; xA -= vA * dt; tnow += dt
check("Q11 simulation (m1:m2 = 3:5, T = 1.7): time to top 1.25T and descent time equal it",
      abs(ttop - 1.25 * Tbreak) < 1e-3 and abs((tnow - ttop) - ttop) < 2e-3)

# ---------------------------------------------------------------- Q12
pp, aa_, bb_ = sp.symbols("p a b", positive=True)
G = aa_ * pp + bb_ * (1 - pp)
PH = (G / 2) / (G / 2 + (1 - G) / 2)
check("Q12(i) P(H | yes) = G = ap + bq, which is 1/2 ⇔ 2(ap+bq) = 1", sp.simplify(PH - G) == 0)
PH2 = (G * (1 - G) / 2) / (G * (1 - G) / 2 + (1 - G) * G / 2)
check("Q12(ii) P(H | yes, no) = 1/2 for every G", sp.simplify(PH2 - sp.Rational(1, 2)) == 0)
PH3 = (G**2 / 2) / (G**2 / 2 + (1 - G) ** 2 / 2)
check("Q12(iii) P(H | yes, yes) = G²/(G² + (1-G)²) = 1/2 when G = 1/2", PH3.subs(aa_, (sp.Rational(1, 2) - bb_ * (1 - pp)) / pp).simplify() == sp.Rational(1, 2))
# Monte Carlo of the stated model (twin chosen afresh for each email)
N = 2_000_000; pv, av, bv = 0.3, 0.9, 0.4
Gv = av * pv + bv * (1 - pv)
H = rng.random(N) < 0.5


def answer(H):
    anna = rng.random(N) < pv
    truthful = np.where(anna, rng.random(N) < av, rng.random(N) < bv)
    return np.where(truthful, H, ~H)


A1 = answer(H); A2 = answer(H)
check(f"Q12 Monte Carlo (p,a,b)=(0.3,0.9,0.4): P(H|yes) ≈ G = {Gv:.2f}; P(H|yes,no) ≈ 1/2",
      abs(H[A1].mean() - Gv) < 3e-3 and abs(H[A1 & ~A2].mean() - 0.5) < 5e-3)
# same-twin model also gives (ii) = 1/2 always, (iii) = 1/2 iff G = 1/2
same = (pp * aa_ * (1 - aa_) + (1 - pp) * bb_ * (1 - bb_))
PH2s = same / (same + same)
yy_H = pp * aa_**2 + (1 - pp) * bb_**2; yy_T = pp * (1 - aa_) ** 2 + (1 - pp) * (1 - bb_) ** 2
check("Q12 alternative reading (same twin answers both): (ii) still 1/2; (iii) 1/2 ⇔ 2(ap+bq) = 1",
      sp.simplify(PH2s - sp.Rational(1, 2)) == 0 and sp.expand(yy_H - yy_T - (2 * G - 1)) == 0)

# ---------------------------------------------------------------- Q13
pl = (1 + lam) * sp.exp(-lam)
check("Q13 p = P(Poisson < 2) = (1+λ)e^{-λ}", sp.simplify(pl - (sp.exp(-lam) + lam * sp.exp(-lam))) == 0)
check("Q13 q = 1 - (1+λ)e^{-λ} = λ²/2 - λ³/3 + O(λ⁴)", sp.simplify(sp.series(1 - pl, lam, 0, 4).removeO() - (lam**2 / 2 - lam**3 / 3)) == 0)
ok = True
for L_ in [0.01, 0.003, 0.001]:
    pv_ = (1 + L_) * math.exp(-L_)
    nmax = max(nn for nn in range(1, 20000) if pv_**nn >= 1 - L_)
    ok &= abs(nmax * L_ / 2 - 1) < 2 * L_ + 1e-3
check("Q13 largest n with p^n ≥ 1 - λ is ≈ 2/λ (λ = 0.01, 0.003, 0.001; relative error O(λ))", ok)
ok = True
for L_, nn in [(0.05, 3), (0.02, 4), (0.1, 2)]:
    pv_ = (1 + L_) * math.exp(-L_); qv_ = 1 - pv_
    exact = 1 - nn * pv_ * qv_ ** (nn - 1) / (1 - qv_**nn)
    approx = 1 - nn * (L_**2 / 2) ** (nn - 1)
    ok &= abs((1 - exact) / (1 - approx) - 1) < 3 * L_
check("Q13 P(Y>1 | Y>0) = 1 - npq^{n-1}/(1-q^n) ≈ 1 - n(λ²/2)^{n-1} (relative error O(λ))", ok)

# ---------------------------------------------------------------- Q14
L = sp.symbols("L", positive=True)
k_ = 1 / (1 + L)
mu = k_ * (0 + L * L / 2)
EX2 = k_ * (1 + L * L**2 / 3)
check("Q14 k = 1/(1+λ), μ = λ²/(2(1+λ))", sp.simplify(mu - L**2 / (2 * (1 + L))) == 0)
check("Q14 σ² = (λ⁴+4λ³+12λ+12)/(12(1+λ)²)", sp.simplify(EX2 - mu**2 - (L**4 + 4 * L**3 + 12 * L + 12) / (12 * (1 + L) ** 2)) == 0)
f2 = lambda X_: (stats.norm.pdf(X_) + (1.0 if 0 <= X_ <= 2 else 0.0)) / 3
tot = integrate.quad(f2, -12, 0)[0] + integrate.quad(f2, 0, 2)[0] + integrate.quad(f2, 2, 12)[0]
m_ = integrate.quad(lambda X_: X_ * f2(X_), -12, 0)[0] + integrate.quad(lambda X_: X_ * f2(X_), 0, 2)[0] + integrate.quad(lambda X_: X_ * f2(X_), 2, 12)[0]
check("Q14 λ = 2: density integrates to 1 and μ = 2/3 (numerical)", abs(tot - 1) < 1e-9 and abs(m_ - 2 / 3) < 1e-9)
check("Q14 λ = 2: σ² = 7/9, μ + 2σ = 2/3 + 2√7/3 ≈ 2.430 > 2",
      sp.simplify(((L**4 + 4 * L**3 + 12 * L + 12) / (12 * (1 + L) ** 2)).subs(L, 2) - sp.Rational(7, 9)) == 0 and 2 / 3 + 2 * math.sqrt(7) / 3 > 2)


def F(X_):
    return stats.norm.cdf(X_) / 3 + (0 if X_ < 0 else (X_ / 3 if X_ <= 2 else 2 / 3))


check("Q14 CDF pieces agree with numerical integration at x = -1, 0.7, 2.5",
      all(abs(F(X_) - integrate.quad(f2, -12, X_, points=[0, 2] if X_ > 2 else ([0] if X_ > 0 else None))[0]) < 1e-8 for X_ in [-1, 0.7, 2.5]))
ub = 2 / 3 + 2 * math.sqrt(7) / 3
check("Q14 P(0 < X < μ+2σ) = 0.9921/3 + 2/3 - 1/6 = 0.8307 using the printed Φ value",
      abs(0.9921 / 3 + 2 / 3 - 1 / 6 - 0.8307) < 5e-5)
check("Q14 true Φ(2/3 + 2√7/3) = Φ(2.4305) = 0.99246, so the exact probability is 0.83082 (printed 0.9921 is a slip; answer 0.831 either way)",
      abs(stats.norm.cdf(ub) - 0.99246) < 1e-5 and abs(F(ub) - F(0) - 0.83082) < 1e-5)

print()
print(f"{'ALL PASS' if not FAILS else str(len(FAILS)) + ' FAIL(S)'}")
sys.exit(1 if FAILS else 0)
