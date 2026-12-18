"""Independent checks of every numerical/algebraic answer in the 2008 STEP II mark scheme.

Run:  python3 2008/verify/verify_2008_S2.py
Each check prints PASS/FAIL; the script exits non-zero if any check fails.
"""
import itertools
import math
import sys
from fractions import Fraction as Fr

import mpmath as mp
import numpy as np
import sympy as sp
from scipy import optimize

FAILS = []
rng = np.random.default_rng(2008)


def check(name, cond):
    print(("PASS  " if cond else "FAIL  ") + name)
    if not cond:
        FAILS.append(name)


mp.mp.dps = 30
x, y, t, u, n = sp.symbols("x y t u n", real=True)
a, b, k, lam = sp.symbols("a b k lambda", real=True)
pi = sp.pi

# ---------------------------------------------------------------- Q1
# (i) a = 1, b = -1: fixed points of (x, y) -> (x^2 - y^2 + 1, 2xy + 1)
quart = sp.expand((4 * x**4 - 8 * x**3 + 9 * x**2 - 5 * x))
yx = 1 / (1 - 2 * x)
check("Q1(i) y = 1/(1-2x) in y^2 = x^2 - x + 1 gives 4x^4 - 8x^3 + 9x^2 - 5x = 0",
      sp.simplify(sp.numer(sp.together(yx**2 - (x**2 - x + 1))) + quart) == 0
      or sp.simplify(sp.numer(sp.together(yx**2 - (x**2 - x + 1))) - quart) == 0)
check("Q1(i) 4x^4 - 8x^3 + 9x^2 - 5x = x(x-1)(4x^2-4x+5); discriminant 16 - 80 = -64 < 0",
      sp.expand(x * (x - 1) * (4 * x**2 - 4 * x + 5)) == quart and sp.discriminant(4 * x**2 - 4 * x + 5, x) == -64)
sols = sp.solve([x**2 - y**2 + 1 - x, 2 * x * y + 1 - y], [x, y], dict=True)
real = sorted({(s[x], s[y]) for s in sols if s[x].is_real and s[y].is_real})
check("Q1(i) the real fixed points are exactly (0, 1) and (1, -1)", real == [(0, 1), (1, -1)])
cubic = 4 * y**3 + 4 * y**2 + y + 1
check("Q1(i) alternative route: cubic 4y^3 + 4y^2 + y + 1 = (y+1)(4y^2+1)", sp.expand((y + 1) * (4 * y**2 + 1) - cubic) == 0)
# (ii) (x1, y1) = (-1, 1): x2 = (a, b), x3 = (a^2 - b^2 + a, 2ab + b + 2)
sols2 = sp.solve([a**2 - b**2 + a + 1, 2 * a * b + b + 2 - 1], [a, b], dict=True)
real2 = sorted({(s[a], s[b]) for s in sols2 if s[a].is_real and s[b].is_real})
check("Q1(ii) x3 = x1 has real solutions (a, b) = (-1, 1) and (0, -1) only", real2 == [(-1, 1), (0, -1)])


def orbit(av, bv, p0, m=8):
    pts = [p0]
    for _ in range(m):
        xx, yy = pts[-1]
        pts.append((xx * xx - yy * yy + av, 2 * xx * yy + bv + 2))
    return pts


o1 = orbit(-1, 1, (-1, 1))
o2 = orbit(0, -1, (-1, 1))
check("Q1(ii) (a, b) = (-1, 1) gives the constant sequence (-1, 1), ... (rejected)", all(p == (-1, 1) for p in o1))
check("Q1(ii) (a, b) = (0, -1) gives (-1,1), (0,-1), (-1,1), ...: period exactly 2",
      o2[:5] == [(-1, 1), (0, -1), (-1, 1), (0, -1), (-1, 1)])
check("Q1(ii) the substitution a = -x, b = -y turns the (ii) equations into the (i) equations",
      sp.expand((a**2 - b**2 + a + 1).subs({a: -x, b: -y}) - (x**2 - y**2 + 1 - x)) == 0
      and sp.expand((2 * a * b + b + 1).subs({a: -x, b: -y}) - (2 * x * y + 1 - y)) == 0)

# ---------------------------------------------------------------- Q2
F = (1 + x) / ((1 - x) ** 2 * (1 + x**2))
pf = sp.Rational(1, 2) / (1 - x) + 1 / (1 - x) ** 2 + (x / 2 - sp.Rational(1, 2)) / (1 + x**2)
check("Q2 partial fractions A = 1/2, B = 1, C = 1/2, D = -1/2", sp.simplify(F - pf) == 0)
ser = sp.series(F, x, 0, 80).removeO()
coeffs = [ser.coeff(x, m) for m in range(80)]
ok = all(coeffs[m] == (m + 1 if m % 4 in (0, 3) else m + 2) for m in range(80))
check("Q2 a_n = n+1 for n ≡ 0, 3 (mod 4) and a_n = n+2 for n ≡ 1, 2 (mod 4), n = 0..79", ok)
check("Q2 the four general-term sums: 1/2 + (n+1) + {0, 1/2, 0, -1/2} - {1/2, 0, -1/2, 0}",
      all(Fr(1, 2) + (m + 1) + [0, Fr(1, 2), 0, Fr(-1, 2)][m % 4] - [Fr(1, 2), 0, Fr(-1, 2), 0][m % 4] == coeffs[m] for m in range(80)))
check("Q2 F(0.1) = 1.1/(0.81 × 1.01) = 11000/8181 exactly", Fr(11, 10) / (Fr(81, 100) * Fr(101, 100)) == Fr(11000, 8181))
val = mp.mpf(11000) / 8181
check(f"Q2 11000/8181 = {mp.nstr(val, 15)} → 1.34457890 to 9 s.f.", mp.nstr(val, 9) == "1.3445789" and abs(val - mp.mpf("1.34457890")) < 5e-9)
partial = sum(Fr(c) * Fr(1, 10) ** m for m, c in enumerate(coeffs[:12]))
check("Q2 the series to x^11 at x = 0.1 already gives 1.34457890 to 9 s.f.", abs(float(partial) - 1.3445789) < 5e-9)
check("Q2 series starts 1 + 3x + 4x^2 + 4x^3 + 5x^4 + 7x^5 + 8x^6 + 8x^7 + 9x^8", coeffs[:9] == [1, 3, 4, 4, 5, 7, 8, 8, 9])

# ---------------------------------------------------------------- Q3
cub = 27 * x**3 - 27 * x**2 + 4
tps = sp.solve(sp.diff(cub, x), x)
check("Q3 turning points of 27x^3 - 27x^2 + 4 at (0, 4) and (2/3, 0)",
      sorted((tp, cub.subs(x, tp)) for tp in tps) == [(0, 4), (sp.Rational(2, 3), 0)])
check("Q3 27x^3 - 27x^2 + 4 = (3x-2)^2 (3x+1) ≥ 0 for x ≥ 0, i.e. x^2(1-x) ≤ 4/27",
      sp.expand((3 * x - 2) ** 2 * (3 * x + 1) - cub) == 0)
xs = np.linspace(0, 5, 500001)
check("Q3 max of x^2(1-x) on x ≥ 0 is 4/27 at x = 2/3", abs((xs**2 * (1 - xs)).max() - 4 / 27) < 1e-10)
ok = True
for _ in range(200000):
    A, B, C = rng.uniform(0, 1, 3)
    ok &= min(B * C * (1 - A), C * A * (1 - B), A * B * (1 - C)) <= 4 / 27 + 1e-15
check("Q3(i) min of bc(1-a), ca(1-b), ab(1-c) ≤ 4/27 (200000 random triples in (0,1)^3)", ok)
check("Q3(i) product identity bc(1-a)·ca(1-b)·ab(1-c) = a^2(1-a)·b^2(1-b)·c^2(1-c)",
      sp.expand(b * k * (1 - a) * k * a * (1 - b) * a * b * (1 - k) - a**2 * (1 - a) * b**2 * (1 - b) * k**2 * (1 - k)) == 0)
cmax = max(min(B * C * (1 - A), C * A * (1 - B), A * B * (1 - C)) for A, B, C in
           itertools.product(np.linspace(0.01, 0.99, 99), repeat=3))
check(f"Q3(i) bound is sharp: grid maximum of the minimum ≈ {cmax:.5f} vs 4/27 = {4 / 27:.5f}", abs(cmax - 4 / 27) < 2e-3)
ok = True
for _ in range(200000):
    P, Q = rng.uniform(0, 1, 2)
    ok &= min(P * (1 - Q), Q * (1 - P)) <= 0.25 + 1e-15
check("Q3(ii) min of p(1-q), q(1-p) ≤ 1/4 (200000 random pairs; equality at p = q = 1/2)", ok and abs(0.5 * 0.5 - 0.25) < 1e-15)

# ---------------------------------------------------------------- Q4
G = x**2 + y**2 + 2 * a * x * y - 1
dydx = -sp.diff(G, x) / sp.diff(G, y)
check("Q4 dy/dx = -(x + ay)/(ax + y)", sp.simplify(dydx + (x + a * y) / (a * x + y)) == 0)
ok = True
ok_tan = True
for _ in range(400):
    av = rng.uniform(0.05, 0.95)
    phi = rng.uniform(0, 2 * math.pi)
    # parametrise: x = r cos phi, y = r sin phi, r^2 (1 + a sin 2phi) = 1
    r = 1 / math.sqrt(1 + av * math.sin(2 * phi))
    X, Y = r * math.cos(phi), r * math.sin(phi)
    if abs(av * X + Y) < 1e-3 or abs(X + av * Y) < 1e-3:
        continue
    nvec = np.array([X + av * Y, av * X + Y])  # gradient of G / 2 = normal direction
    op = np.array([X, Y])
    cosang = abs(nvec @ op) / (np.linalg.norm(nvec) * np.linalg.norm(op))
    theta = math.acos(min(1, cosang))
    ok_tan &= abs(math.tan(theta) - av * abs(Y * Y - X * X)) < 1e-9
check("Q4 tan θ = a|y^2 - x^2| (acute angle between OP and the normal, 400 random points, random a)", ok_tan)
# stationary theta: maximise a|y^2-x^2| on the curve and compare
ok = True
for av in [0.1, 0.3, 0.5, 0.7, 0.9]:
    phis = np.linspace(0, 2 * math.pi, 2000001)
    r2_ = 1 / (1 + av * np.sin(2 * phis))
    X, Y = np.sqrt(r2_) * np.cos(phis), np.sqrt(r2_) * np.sin(phis)
    tt = av * np.abs(Y**2 - X**2)
    i = np.argmax(tt)
    ok &= abs(tt.max() - av / math.sqrt(1 - av**2)) < 1e-7
    Xi, Yi = X[i], Y[i]
    ok &= abs(av * (Xi**2 + Yi**2) + 2 * Xi * Yi) < 1e-4 and abs((1 + av) * (Xi + Yi) ** 2 - 1) < 1e-4 and abs((1 - av) * (Yi - Xi) ** 2 - 1) < 1e-4
check("Q4 at stationary θ: a(x^2+y^2)+2xy = 0, (1+a)(x+y)^2 = 1, (1-a)(y-x)^2 = 1, tan θ = a/√(1-a^2) (a = 0.1..0.9)", ok)
check("Q4 (1+a)(x+y)^2 = sum, (1-a)(y-x)^2 = difference of the two equations (identities)",
      sp.expand((x**2 + y**2 + 2 * a * x * y) + (a * (x**2 + y**2) + 2 * x * y) - (1 + a) * (x + y) ** 2) == 0
      and sp.expand((x**2 + y**2 + 2 * a * x * y) - (a * (x**2 + y**2) + 2 * x * y) - (1 - a) * (y - x) ** 2) == 0)

# ---------------------------------------------------------------- Q5
I1 = mp.quad(lambda s: mp.sin(2 * s) / (1 + mp.sin(s) ** 2), [0, mp.pi / 2])
I2 = mp.quad(lambda s: mp.sin(s) / (1 + mp.sin(s) ** 2), [0, mp.pi / 2])
check(f"Q5 first integral = ln 2 ({mp.nstr(I1, 12)})", abs(I1 - mp.log(2)) < 1e-25)
check(f"Q5 second integral = ln(1+√2)/√2 ({mp.nstr(I2, 12)})", abs(I2 - mp.log(1 + mp.sqrt(2)) / mp.sqrt(2)) < 1e-25)
check("Q5 ∫_0^1 dc/(2-c^2) = (1/(2√2)) ln((√2+1)/(√2-1)) = ln(1+√2)/√2",
      abs(mp.quad(lambda c: 1 / (2 - c * c), [0, 1]) - mp.log((mp.sqrt(2) + 1) / (mp.sqrt(2) - 1)) / (2 * mp.sqrt(2))) < 1e-25
      and sp.simplify(sp.expand((1 + sp.sqrt(2)) ** 2) - (sp.sqrt(2) + 1) / (sp.sqrt(2) - 1)) == 0)
check("Q5 (1+√2)^5 = 41 + 29√2 ≈ 81.01 < 99", sp.expand((1 + sp.sqrt(2)) ** 5) == 41 + 29 * sp.sqrt(2) and (41 + 29 * math.sqrt(2)) < 99)
check("Q5 √2 > 1.4 (1.96 < 2) and 2^1.4 = 2^(7/5) > 1 + √2 (2^7 = 128 > 41 + 29√2)", 1.96 < 2 and 128 > 41 + 29 * math.sqrt(2))
check("Q5 2^√2 > 1 + √2, so ln 2 > ln(1+√2)/√2: first integral is the greater",
      2 ** math.sqrt(2) > 1 + math.sqrt(2) and I1 > I2 and abs(float(I1 - I2) - 0.0699) < 1e-3)

# ---------------------------------------------------------------- Q6
f6 = lambda X: np.cos(2 * X + np.pi / 3) + np.sin(1.5 * X - np.pi / 4)
X = np.linspace(-20, 20, 200001)
check("Q6(i) f(x + 4π) = f(x)", np.allclose(f6(X + 4 * np.pi), f6(X), atol=1e-12))
ok = all(np.abs(f6(X + 4 * np.pi * m / j) - f6(X)).max() > 1e-3 for j in range(2, 30) for m in range(1, j) if math.gcd(m, j) == 1)
check("Q6(i) no smaller period of the form 4πm/j (j < 30): period is exactly 4π", ok)
roots = [-31 * np.pi / 42, -np.pi / 6, 17 * np.pi / 42, 41 * np.pi / 42]
check("Q6(ii) f = 0 at -31π/42, -π/6, 17π/42, +41π/42", all(abs(f6(r)) < 1e-12 for r in roots))
check("Q6(ii) the official scheme's '-41π/42' is a slip: f(-41π/42) ≠ 0", abs(f6(-41 * np.pi / 42)) > 0.1)
# find all zeros in [-pi, pi] numerically (sign changes plus touching points)
grid = np.linspace(-np.pi, np.pi, 2000001)
vals = f6(grid)
sc = np.where(np.sign(vals[:-1]) * np.sign(vals[1:]) < 0)[0]
found = sorted(optimize.brentq(f6, grid[i], grid[i + 1]) for i in sc)
check("Q6(ii) sign changes in [-π, π] only at -31π/42, 17π/42, 41π/42",
      len(found) == 3 and np.allclose(found, [roots[0], roots[2], roots[3]], atol=1e-10))
d6 = lambda X: -2 * np.sin(2 * X + np.pi / 3) + 1.5 * np.cos(1.5 * X - np.pi / 4)
check("Q6(ii) at x = -π/6: f = f' = 0 and f'' ≠ 0, so the curve touches the axis (double root); f ≤ 0 nearby",
      abs(f6(-np.pi / 6)) < 1e-12 and abs(d6(-np.pi / 6)) < 1e-12 and f6(-np.pi / 6 + 1e-3) < 0 and f6(-np.pi / 6 - 1e-3) < 0)
check("Q6(ii) the |minimum| of |f| away from the four roots is not near 0 (no other zeros)",
      all(min(abs(g - r) for r in roots) < 2e-3 for g in grid[np.abs(vals) < 1e-6]))
g02 = np.linspace(0, 2 * np.pi, 4000001)
v2 = f6(g02)
check("Q6(iii) on [0, 2π] max f = 2 attained only at x = 11π/6",
      abs(f6(11 * np.pi / 6) - 2) < 1e-12 and np.all(np.abs(g02[v2 > 2 - 1e-9] - 11 * np.pi / 6) < 1e-3))

# ---------------------------------------------------------------- Q7
for m in [2, 3, 4, 5, 6]:
    Y = (m + 1) * (1 + x**m) ** sp.Rational(1, m) / ((m + 2) - (1 + x**m) ** (1 + sp.Rational(1, m)))
    lhs = sp.diff(Y, x) / Y
    rhs = x ** (m - 1) * Y + x ** (m - 1) / (1 + x**m)
    okm = all(abs(complex((lhs - rhs).subs(x, xv).evalf())) < 1e-12 for xv in [0.1, 0.3, 0.55, 0.8])
    check(f"Q7 n = {m}: y = (n+1)(1+x^n)^(1/n) / ((n+2) - (1+x^n)^(1+1/n)) solves the equation, y(0) = 1"
          + ("  [= part (i)]" if m == 2 else "  [= part (ii)]" if m == 3 else ""), okm and Y.subs(x, 0) == 1)
Y1 = 3 * sp.sqrt(1 + x**2) / (4 - (1 + x**2) ** sp.Rational(3, 2))
check("Q7(i) answer y = 3√(1+x^2)/(4 - (1+x^2)^(3/2)) symbolically", sp.simplify(sp.diff(Y1, x) / Y1 - x * Y1 - x / (1 + x**2)) == 0)
U = sp.Function("U")
check("Q7(i) with y = u√(1+x^2) the equation becomes u'/u = x u √(1+x^2)",
      sp.simplify(sp.diff(U(x) * sp.sqrt(1 + x**2), x) / (U(x) * sp.sqrt(1 + x**2)) - x * U(x) * sp.sqrt(1 + x**2) - x / (1 + x**2)
                  - (sp.diff(U(x), x) / U(x) - x * U(x) * sp.sqrt(1 + x**2))) == 0)

# ---------------------------------------------------------------- Q8
ok = True
for _ in range(500):
    A = rng.normal(size=2) * rng.uniform(0.2, 5)
    B = rng.normal(size=2) * rng.uniform(0.2, 5)
    if abs(A[0] * B[1] - A[1] * B[0]) < 1e-2:
        continue
    av, bv = np.linalg.norm(A), np.linalg.norm(B)
    L = bv / (av + bv)
    P = L * A + (1 - L) * B
    ang1 = math.acos(A @ P / (av * np.linalg.norm(P)))
    ang2 = math.acos(B @ P / (bv * np.linalg.norm(P)))
    ok &= abs(ang1 - ang2) < 1e-9
    ok &= abs(np.linalg.norm(A - P) / np.linalg.norm(P - B) - (1 - L) / L) < 1e-9
    Q = (1 - L) * A + L * B
    ok &= abs(np.linalg.norm(A - P) - np.linalg.norm(B - Q)) < 1e-9
    ok &= abs((Q @ Q - P @ P) - (bv - av) ** 2) < 1e-8
check("Q8 λ = b/(a+b) makes OP bisect angle AOB; AP = BQ; OQ^2 - OP^2 = (b-a)^2 (500 random triangles)", ok)
check("Q8 OQ^2 - OP^2 = (b^2 - a^2)(2λ - 1) and 2λ - 1 = (b-a)/(a+b)",
      sp.simplify((b**2 - a**2) * (2 * b / (a + b) - 1) - (b - a) ** 2) == 0)

# ---------------------------------------------------------------- Q9
h = sp.symbols("h", positive=True)
quad = 5 * t**2 - 80 * t - (4 * h - 5)
traj = h + 20 * t - sp.Rational(10 * 400, 2 * 1600) * (1 + t**2)
check("Q9 trajectory at x = 20: 0 = h + 20 tanα - (5/4)(1 + tan^2 α), i.e. 5t^2 - 80t - (4h - 5) = 0",
      sp.expand(-4 * traj - quad) == 0)
roots9 = sp.solve(quad, t)
check("Q9(i) tan α = 8 ± √(63 + 4h/5)", sorted([sp.simplify(r - 8) ** 2 for r in roots9], key=str)[0] == 63 + 4 * h / 5)
ok = True
for hv in [0.5, 1.0, 2.0, 2.5, 3.0]:
    tl = 8 - math.sqrt(63 + 0.8 * hv)
    al = math.atan(tl)
    T = 20 / (40 * math.cos(al))
    yland = hv + 20 * tl - 10 * 400 / (2 * 1600 * math.cos(al) ** 2)
    ok &= abs(yland) < 1e-9 and 0.5 <= T < 0.51
check("Q9(i) smaller root: ball lands at x = 20, time 20/(40 cos α) ∈ [0.5, 0.51) s for h = 0.5..3", ok)
th = 8 + math.sqrt(63 + 0.8 * 2)
check(f"Q9(i) larger root: α ≈ {math.degrees(math.atan(th)):.1f}°, flight time ≈ {20 / (40 * math.cos(math.atan(th))):.1f} s (not a bowling delivery)",
      math.degrees(math.atan(th)) > 80 and 20 / (40 * math.cos(math.atan(th))) > 7)
check("Q9(ii) tan α < 0 ⇔ √(63 + 4h/5) > 8 ⇔ h > 5/4", sp.solve(sp.Eq(63 + 4 * h / 5, 64), h) == [sp.Rational(5, 4)])
ta = 8 - math.sqrt(65)
check(f"Q9(iii) h = 2.5: tan α = 8 - √65 = {ta:.6f} ≈ -1/16; α ≈ {math.degrees(math.atan(ta)):.3f}° → 3.6° below the horizontal",
      abs(ta + 1 / 16) < 3e-4 and round(math.degrees(math.atan(ta)), 1) == -3.6 and round(math.degrees(1 / 16), 1) == 3.6)

# ---------------------------------------------------------------- Q10
ok = True
ok_ke = True
for _ in range(300):
    av, bv = rng.uniform(0.5, 3, 2)
    e = rng.uniform(0.01, 1)
    ta = bv * (1 + 2 * e) / (av * (1 + e))
    # coordinates: B=(0,0), C=(2b,0), D=(2b,a), A=(0,a); M midpoint of AD = (b, a)
    pos = np.array([0.0, av])
    vel = np.array([math.sin(math.atan(ta)), -math.cos(math.atan(ta))])
    # to BC (y = 0)
    s = pos[1] / -vel[1]
    Xp = pos + s * vel
    ok &= bv < Xp[0] < 2 * bv
    vel = np.array([vel[0], -e * vel[1]])
    s = (2 * bv - Xp[0]) / vel[0]
    Yp = Xp + s * vel
    ok &= 0 < Yp[1] < av
    vel = np.array([-e * vel[0], vel[1]])
    s = (av - Yp[1]) / vel[1]
    Mp = Yp + s * vel
    ok &= abs(Mp[0] - bv) < 1e-9
    al, be = math.atan(ta), math.atan2(Yp[1] - Xp[1], Yp[0] - Xp[0])  # angle CXY
    ok &= abs(math.tan(al) * math.tan(be) - e) < 1e-9
    ga = math.atan2(Yp[0] - Mp[0], Mp[1] - Yp[1])  # angle DYM measured from YD (vertical)
    ok &= abs(ga - al) < 1e-9
    ok_ke &= abs(np.linalg.norm(vel) ** 2 - e**2) < 1e-12
check("Q10 tan α = b(1+2e)/(a(1+e)) sends the ball A → BC (between N and C) → DC → M, with tan α tan β = e, γ = α (300 random tables)", ok)
check("Q10(iii) final speed = e × initial speed, so fraction of KE lost = 1 - e^2", ok_ke)
check("Q10(ii) b/a < tan α < 2b/a for all e > 0 (and < 3b/(2a) for e ≤ 1)",
      all(1 < (1 + 2 * e) / (1 + e) < 2 and (1 + 2 * e) / (1 + e) <= 1.5 for e in np.linspace(1e-4, 1, 1000)))

# ---------------------------------------------------------------- Q11
def wedge(kv, thv, muv, g=9.8):
    """Solve the wedge problem exactly with unknowns a (rel. accel. down slope), b (wedge accel.), R."""
    # coordinates: slope descends to the right; wedge pushed to the left (accel -b along x)
    # P absolute accel: (a cosθ - b, -a sinθ); friction F = μR up the slope (-cosθ, +sinθ); normal R (sinθ, cosθ)
    Aa = np.array([[math.cos(thv), -1, -(math.sin(thv) - muv * math.cos(thv))],
                   [-math.sin(thv), 0, -(math.cos(thv) + muv * math.sin(thv))],
                   [0, kv, -(math.sin(thv) - muv * math.cos(thv))]])
    rhs = np.array([0, -g, 0])
    # rows: m(a cosθ - b) = R sinθ - μR cosθ ; m(-a sinθ) = R cosθ + μR sinθ - mg ; k m b = R sinθ - μR cosθ (m = 1)
    sol = np.linalg.solve(Aa, rhs)
    return sol


ok = True
for kv in [0.5, 1, 2, 3, 7]:
    thv = math.atan(kv / (kv + 1))
    for muv in [0.0, 0.1, 0.3]:
        if muv >= math.tan(thv):
            continue
        av_, bv_, Rv = wedge(kv, thv, muv)
        ok &= abs(bv_ - av_ * math.cos(thv) / (kv + 1)) < 1e-12
        ok &= abs((av_ * math.cos(thv) - bv_) - av_ * math.sin(thv)) < 1e-12  # 45 degree path
check("Q11(i) wedge acceleration = a cosθ/(k+1), and tanθ = k/(k+1) makes P's path 45° (k = 0.5..7, μ = 0..0.3)", ok)
ok = True
for muv in [0.0, 0.1, 0.25, 0.5, 0.7]:
    av_, bv_, Rv = wedge(3, math.atan(0.75), muv, g=1.0)
    ok &= abs(av_ - 5 * (3 - 4 * muv) / (3 * (7 - muv))) < 1e-12 and abs(bv_ - av_ / 5) < 1e-12
check("Q11(i) k = 3: a = 5(3 - 4μ)g / (3(7 - μ)) and wedge acceleration a/5 (μ = 0..0.7 < 3/4)", ok)
ok = True
for thv, muv in [(0.3, 0.4), (0.5, 0.6), (0.6, math.tan(0.6))]:
    # equilibrium with everything at rest: friction needed = mg sinθ ≤ μ mg cosθ; net horizontal force on wedge = 0
    Rv, Fv = math.cos(thv), math.sin(thv)
    ok &= Fv <= muv * Rv + 1e-12 and abs(Rv * math.sin(thv) - Fv * math.cos(thv)) < 1e-12
check("Q11(ii) tanθ ≤ μ: P can stay at rest with F = mg sinθ ≤ μR, and the wedge then has zero net horizontal force", ok)

# ---------------------------------------------------------------- Q12
p = sp.symbols("p", positive=True)
probs = [p, p / 3, p**2]
EX = sum(probs)
check("Q12 E(X) = 4p/3 + p^2 = 4/3 ⇒ 3p^2 + 4p - 4 = (3p-2)(p+2) = 0 ⇒ p = 2/3",
      sp.solve(sp.Eq(EX, sp.Rational(4, 3)), p) == [sp.Rational(2, 3)] and sp.expand((3 * p - 2) * (p + 2) - (3 * p**2 + 4 * p - 4)) == 0)
pv = [Fr(2, 3), Fr(2, 9), Fr(4, 9)]
dist = [Fr(0)] * 4
for bits in itertools.product([0, 1], repeat=3):
    pr = Fr(1)
    for bi, q in zip(bits, pv):
        pr *= q if bi else 1 - q
    dist[sum(bits)] += pr
check("Q12 with p = 2/3: P(X = 0, 1, 2, 3) = 35, 108, 84, 16 (/243)", [d * 243 for d in dist] == [35, 108, 84, 16])
check("Q12 the general distribution formulas in the scheme",
      sp.simplify((1 - p) * (1 - p / 3) * (1 - p**2) - sp.prod([1 - q for q in probs])) == 0
      and sp.simplify(sp.Rational(1, 3) * p**4 - p * p / 3 * p**2) == 0
      and sp.simplify(p * (1 - p) * (sp.Rational(4, 3) + sp.Rational(5, 3) * p - p**2)
                      - (p * (1 - p / 3) * (1 - p**2) + (1 - p) * p / 3 * (1 - p**2) + (1 - p) * (1 - p / 3) * p**2)) == 0
      and sp.simplify(sp.Rational(1, 3) * p**2 * (1 + 4 * p - 3 * p**2)
                      - (p * p / 3 * (1 - p**2) + p * (1 - p / 3) * p**2 + (1 - p) * p / 3 * p**2)) == 0)
tt = sp.symbols("t")
pc = tt * sp.Rational(100, 243) + (1 - tt) * sp.Rational(143, 243)
check("Q12 P(King correct) = (100t + 143(1-t))/243 = (143 - 43t)/243 = 1/2 ⇒ t = 1/2",
      sp.solve(sp.Eq(pc, sp.Rational(1, 2)), tt) == [sp.Rational(1, 2)] and dist[2] + dist[3] == Fr(100, 243))

# ---------------------------------------------------------------- Q13
def exact13(nv, kv, blackQ):
    """Exact probability by enumerating every equally likely choice of counters."""
    Pbag = ["B"] + ["W"] * (nv - 1)
    Qbag = (["B2"] if blackQ else []) + ["W"] * (nv - (1 if blackQ else 0))
    tot = Fr(0)
    c1 = list(itertools.combinations(range(nv), kv))
    for ch1 in c1:
        moved = [Pbag[i] for i in ch1]
        Pleft = [Pbag[i] for i in range(nv) if i not in ch1]
        Qnew = Qbag + moved
        c2 = list(itertools.combinations(range(len(Qnew)), kv))
        for ch2 in c2:
            back = [Qnew[i] for i in ch2]
            Pfinal = Pleft + back
            if blackQ:
                good = (("B" in Pfinal) == ("B2" in Pfinal))
            else:
                good = "B" in Pfinal
            if good:
                tot += Fr(1, len(c1) * len(c2))
    return tot


ok1 = ok2 = okmax = True
for nv in range(2, 8):
    pr1 = [exact13(nv, kv, False) for kv in range(nv + 1)]
    pr2 = [exact13(nv, kv, True) for kv in range(nv + 1)]
    ok1 &= all(pr1[kv] == Fr(nv, nv + kv) for kv in range(nv + 1))
    ok2 &= all(pr2[kv] == Fr(2 * kv * (nv - 1), (nv + kv) * (nv + kv - 1)) for kv in range(nv + 1))
    best = max(pr2)
    okmax &= [kv for kv in range(nv + 1) if pr2[kv] == best] == [nv - 1, nv] and best == Fr(nv - 1, 2 * nv - 1)
    okmax &= [kv for kv in range(nv + 1) if pr1[kv] == max(pr1)] == [0]
check("Q13(i) P(black ends in P) = n/(n+k) (exact enumeration, n = 2..7, all k)", ok1)
check("Q13(ii) P(blacks in same bag) = 2k(n-1)/((n+k)(n+k-1)) (exact enumeration, n = 2..7, all k)", ok2)
check("Q13 maximisers: (i) k = 0 only; (ii) k = n-1 and k = n, both giving (n-1)/(2n-1)", okmax)
pk = 2 * k * (n - 1) / ((n + k) * (n + k - 1))
check("Q13(ii) dp/dk = 0 ⇔ k^2 = n(n-1), and n-1 < √(n(n-1)) < n",
      sp.solve(sp.numer(sp.together(sp.diff(pk, k))), k) in ([-sp.sqrt(n * (n - 1)), sp.sqrt(n * (n - 1))], [sp.sqrt(n * (n - 1)), -sp.sqrt(n * (n - 1))],
                                                         [-sp.sqrt(n**2 - n), sp.sqrt(n**2 - n)], [sp.sqrt(n**2 - n), -sp.sqrt(n**2 - n)])
      and all(m - 1 < math.sqrt(m * (m - 1)) < m for m in range(2, 1000)))

print()
print(f"{'ALL PASS' if not FAILS else str(len(FAILS)) + ' FAIL(S)'}")
sys.exit(1 if FAILS else 0)
