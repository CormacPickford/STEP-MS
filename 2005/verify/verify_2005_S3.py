"""Independent checks of every numerical/algebraic answer in the 2005 STEP III mark scheme.

Run:  python3 2005/verify/verify_2005_S3.py
Each check prints PASS/FAIL; the script exits non-zero if any check fails.
"""
import math
import sys

import mpmath as mp
import numpy as np
import sympy as sp
from scipy import integrate, optimize

FAILS = []
rng = np.random.default_rng(2005)


def check(name, cond):
    print(("PASS  " if cond else "FAIL  ") + name)
    if not cond:
        FAILS.append(name)


mp.mp.dps = 30
x, y, t, u = sp.symbols("x y t u", real=True)
a, b, c, d, k = sp.symbols("a b c d k", real=True)
r2, r3, r5 = sp.sqrt(2), sp.sqrt(3), sp.sqrt(5)

# ---------------------------------------------------------------- Q1
ok = True
for _ in range(2000):
    B = rng.uniform(-10, 10)
    n = int(rng.integers(-3, 4)); sgn = rng.choice([-1, 1])
    A = (4 * n + 1) * math.pi / 2 + sgn * B
    ok &= abs(math.sin(A) - math.cos(B)) < 1e-12
check("Q1 sufficiency: A = (4n+1)π/2 ± B ⇒ sin A = cos B (2000 random cases)", ok)
ok = True
for _ in range(2000):
    A, B = rng.uniform(-10, 10, 2)
    if abs(math.sin(A) - math.cos(B)) < 1e-9:
        pass
    # necessity: solve for B given A on a grid instead
for A in np.linspace(-7, 7, 141):
    for B in np.linspace(-7, 7, 2801):
        if abs(math.sin(A) - math.cos(B)) < 1e-4 and abs(math.sin(A)) < 0.99:
            m1 = (A - B - math.pi / 2) / (2 * math.pi); m2 = (A + B - math.pi / 2) / (2 * math.pi)
            ok &= min(abs(m1 - round(m1)), abs(m2 - round(m2))) < 2e-3
check("Q1 necessity: grid search finds no solution of sin A = cos B off the two families", ok)
xs = np.linspace(0, 2 * math.pi, 400001)
check("Q1 |sin x ± cos x| ≤ √2 (max attained)", abs(np.abs(np.sin(xs) + np.cos(xs)).max() - math.sqrt(2)) < 1e-9 and np.abs(np.sin(xs) - np.cos(xs)).max() <= math.sqrt(2) + 1e-12)
check("Q1 √2 < π/2, so sin x ∓ cos x = (4n+1)π/2 is impossible", math.sqrt(2) < math.pi / 2)
gap = np.cos(np.cos(xs)) - np.sin(np.sin(xs))
check(f"Q1 cos(cos x) - sin(sin x) > 0 everywhere (min ≈ {gap.min():.4f}, near x ≈ 2.26 and 4.02): the curves never meet", gap.min() > 0.1)
check("Q1 sin(sin x): range [-sin 1, sin 1]; cos(cos x): range [cos 1, 1], period π",
      abs(np.sin(np.sin(xs)).max() - math.sin(1)) < 1e-9 and abs(np.cos(np.cos(xs)).min() - math.cos(1)) < 1e-9
      and np.allclose(np.cos(np.cos(xs + math.pi)), np.cos(np.cos(xs))))
f3 = np.sin(2 * np.sin(xs))
i1 = (xs > 0.5) & (xs < 2.6)
loc = xs[i1][np.argmax(f3[i1])]
check("Q1 sin(2 sin x): local MIN sin 2 ≈ 0.909 at π/2, maxima 1 at x = arcsin(π/4) ≈ 0.903 and π - 0.903",
      abs(math.sin(2) - 0.909) < 1e-3 and abs(loc - math.asin(math.pi / 4)) < 1e-3
      and sp.diff(sp.sin(2 * sp.sin(x)), x, 2).subs(x, sp.pi / 2).evalf() > 0)

# ---------------------------------------------------------------- Q2
A_ = sp.symbols("A", positive=True)
C_ = sp.symbols("C", positive=True)
Y = C_ / sp.sqrt(x**2 + A_**2)
check("Q2 y = c/√(x²+a²) solves dy/dx = -xy/(x²+a²)", sp.simplify(sp.diff(Y, x) + x * Y / (x**2 + A_**2)) == 0)
D = x**2 + C_**2 / (x**2 + A_**2)
check("Q2 d/dx(x²+y²) = 2x(1 - c²/(x²+a²)²)", sp.simplify(sp.diff(D, x) - 2 * x * (1 - C_**2 / (x**2 + A_**2) ** 2)) == 0)
check("Q2 second derivative = 2(1 - c²/(x²+a²)²) + 8c²x²/(x²+a²)³",
      sp.simplify(sp.diff(D, x, 2) - (2 * (1 - C_**2 / (x**2 + A_**2) ** 2) + 8 * C_**2 * x**2 / (x**2 + A_**2) ** 3)) == 0)
ok = True
for av, cv in [(2, 1), (2, 3.9), (1, 0.5)]:
    xs = np.linspace(-20, 20, 400001)
    Dv = xs**2 + cv**2 / (xs**2 + av**2)
    ok &= abs(xs[Dv.argmin()]) < 1e-3 and abs(Dv.min() - (cv / av) ** 2) < 1e-6
check("Q2(i) 0 < c < a²: nearest points (0, ±c/a) (numerical, three cases)", ok)
ok = True
for av, cv in [(1, 2), (2, 7), (0.5, 0.3)]:
    xs = np.linspace(-20, 20, 800001)
    Dv = xs**2 + cv**2 / (xs**2 + av**2)
    ok &= abs(abs(xs[Dv.argmin()]) - math.sqrt(cv - av**2)) < 1e-3 and abs(Dv.min() - (2 * cv - av**2)) < 1e-6
check("Q2(ii) c > a²: nearest points (±√(c-a²), ±√c), distance² 2c - a² (numerical, three cases)", ok)
check("Q2(ii) c²/a² - (2c - a²) = (c - a²)²/a² ≥ 0, so x = 0 is not the minimum", sp.simplify(C_**2 / A_**2 - (2 * C_ - A_**2) - (C_ - A_**2) ** 2 / A_**2) == 0)
check("Q2(ii) second derivative at x² = c - a² equals 8(c - a²)/c > 0",
      sp.simplify(sp.diff(D, x, 2).subs(x, sp.sqrt(C_ - A_**2)) - 8 * (C_ - A_**2) / C_) == 0)

# ---------------------------------------------------------------- Q3
p, q, r, s = sp.symbols("p q r s", real=True)
g = x**2 + r * x + s
fg = sp.expand(g**2 + p * g + q)
check("Q3 f(g(x)) = x⁴ + 2r x³ + (r²+2s+p)x² + r(2s+p)x + s²+ps+q",
      sp.expand(fg - (x**4 + 2 * r * x**3 + (r**2 + 2 * s + p) * x**2 + r * (2 * s + p) * x + s**2 + p * s + q)) == 0)
cond = a**3 - 4 * a * b + 8 * c
sub = {a: 2 * r, b: r**2 + 2 * s + p, c: r * (2 * s + p)}
check("Q3 necessity: a³ - 4ab + 8c = 0 for every f(g(x))", sp.expand(cond.subs(sub)) == 0)
ok = True
for _ in range(50):
    av, bv, dv = [sp.Rational(int(z), 7) for z in rng.integers(-40, 40, 3)]
    cv = (4 * av * bv - av**3) / 8
    rv = av / 2; pv = 0; sv = (4 * bv - av**2) / 8; qv = dv - sv**2
    ok &= sp.expand(fg.subs({r: rv, p: pv, s: sv, q: qv}) - (x**4 + av * x**3 + bv * x**2 + cv * x + dv)) == 0
check("Q3 sufficiency: with the condition, r = a/2, p = 0, s = (4b - a²)/8, q = d - s² reproduces the quartic (50 rational cases)", ok)
v, w, K = sp.symbols("v w K", real=True)
e2 = sp.Poly(sp.expand((x**2 + v * x + w) ** 2 - K), x)
cf = e2.all_coeffs()
check("Q3 (x²+vx+w)² - k satisfies the condition", sp.expand(cond.subs({a: cf[1], b: cf[2], c: cf[3]})) == 0)
quart = x**4 - 4 * x**3 + 10 * x**2 - 12 * x + 4
check("Q3 quartic: a=-4, b=10, c=-12 satisfies a³ - 4ab + 8c = 0; = (x²-2x+3)² - 5",
      cond.subs({a: -4, b: 10, c: -12}) == 0 and sp.expand((x**2 - 2 * x + 3) ** 2 - 5 - quart) == 0)
roots = [1 + sp.sqrt(r5 - 2), 1 - sp.sqrt(r5 - 2), 1 + sp.I * sp.sqrt(2 + r5), 1 - sp.I * sp.sqrt(2 + r5)]
check("Q3 roots 1 ± √(√5-2), 1 ± i√(2+√5)", all(abs(sp.N(quart.subs(x, R), 30)) < 1e-25 for R in roots))

# ---------------------------------------------------------------- Q4
ok = True
for av, bv, kv in [(2.0, 3.0, 1.7), (-1.5, 0.7, 2.2), (1.0, -2.0, 0.3), (3.0, 1.0, -0.4)]:
    if abs(bv - kv * av) < 1e-9:
        continue
    U = [av, bv]
    for i in range(30):
        U.append(U[-1] / U[-2] * (kv * U[-2] - U[-1]))
    cv = (kv * av - bv) / av
    for nn in range(1, 15):
        ok &= abs(U[2 * nn - 1] - (bv / av) * U[2 * nn - 2]) < 1e-6 * max(1, abs(U[2 * nn - 1]))
        ok &= abs(U[2 * nn] - cv * U[2 * nn - 1]) < 1e-6 * max(1, abs(U[2 * nn]))
        ok &= abs(U[2 * nn - 2] - av * (bv * cv / av) ** (nn - 1)) < 1e-6 * max(1, abs(U[2 * nn - 2]))
        ok &= abs(U[2 * nn - 1] - bv * (bv * cv / av) ** (nn - 1)) < 1e-6 * max(1, abs(U[2 * nn - 1]))
check("Q4 u_{2n} = (b/a)u_{2n-1}, u_{2n+1} = c u_{2n}, c = (ka-b)/a = k - b/a; closed forms (4 numeric cases)", ok)
cc = k - b / a
check("Q4 induction step: k - c = b/a", sp.simplify(k - cc - b / a) == 0)


def seq(av, bv, kv, N=12):
    U = [av, bv]
    for i in range(N):
        U.append(U[-1] / U[-2] * (kv * U[-2] - U[-1]))
    return U


U = seq(2.0, 3.0, 3.0)  # 2b = ka
check("Q4(i) geometric iff ka = 2b (a=2, b=3, k=3: ratio 3/2 throughout)", all(abs(U[i + 1] / U[i] - 1.5) < 1e-9 for i in range(10)))
U = seq(2.0, 3.0, (4 + 9) / 6)  # kab = a² + b²
check("Q4(ii) period 2 iff kab = a² + b² (a=2, b=3, k=13/6)", all(abs(U[i + 2] - U[i]) < 1e-9 for i in range(10)) and abs(U[1] - U[0]) > 0.5)
U = seq(2.0, 3.0, (9 - 4) / 6)  # kab = b² - a²
check("Q4(iii) period 4 iff kab = b² - a² (a=2, b=3, k=5/6): 2, 3, -2, -3, ...",
      all(abs(U[i + 4] - U[i]) < 1e-9 for i in range(8)) and abs(U[2] + 2) < 1e-12 and abs(U[3] + 3) < 1e-12)

# ---------------------------------------------------------------- Q5
m = sp.symbols("m", real=True)
a1, a2, b1, b2, c1, c2 = sp.symbols("a1 a2 b1 b2 c1 c2", real=True)
x0 = (m - b) / (2 * a)
check("Q5 tangent at the point of gradient m: y - mx = c - (m-b)²/(4a)",
      sp.simplify((a * x0**2 + b * x0 + c) - m * x0 - (c - (m - b) ** 2 / (4 * a))) == 0)
lhs = 4 * a1 * a2 * ((c1 - (m - b1) ** 2 / (4 * a1)) - (c2 - (m - b2) ** 2 / (4 * a2)))
target = (a2 - a1) * m**2 + 2 * (a1 * b2 - a2 * b1) * m + 4 * a1 * a2 * (c2 - c1) + a2 * b1**2 - a1 * b2**2
check("Q5 common tangent condition is the given quadratic (× -4a1a2)", sp.expand(lhs + target) == 0)
disc = sp.expand((2 * (a1 * b2 - a2 * b1)) ** 2 - 4 * (a2 - a1) * (4 * a1 * a2 * (c2 - c1) + a2 * b1**2 - a1 * b2**2))
check("Q5 discriminant = 4a1a2[(b1-b2)² - 4(a1-a2)(c1-c2)]", sp.expand(disc - 4 * a1 * a2 * ((b1 - b2) ** 2 - 4 * (a1 - a2) * (c1 - c2))) == 0)
# touching example: y = x² and y = 2x² - 2x + 1 touch at x = 1 (difference (x-1)²)
ex = target.subs({a1: 1, b1: 0, c1: 0, a2: 2, b2: -2, c2: 1})
check("Q5 example: y = x² and y = 2x²-2x+1 touch at (1,1); common-tangent quadratic has the double root m = 2",
      sp.factor(ex) in (-(m - 2) ** 2, (m - 2) ** 2, sp.factor(-(m - 2) ** 2)) or sp.solve(ex, m) == [2])
lin = target.subs({a2: a1})
check("Q5 a1 = a2 = a: condition is linear, 2a(b2-b1)m + a(b1²-b2²) + 4a²(c2-c1) = 0, so exactly one tangent iff b1 ≠ b2",
      sp.expand(lin - (2 * a1 * (b2 - b1) * m + a1 * (b1**2 - b2**2) + 4 * a1**2 * (c2 - c1))) == 0)

# ---------------------------------------------------------------- Q6
T_ = sp.symbols("T", positive=True)
A6 = sp.symbols("A", positive=True)
X6 = 2 * A6 * sp.cosh(T_ / 3)
check("Q6 x = 2a cosh(T/3) satisfies x³ - 3a²x = 2a³ cosh T", sp.simplify((X6**3 - 3 * A6**2 * X6 - 2 * A6**3 * sp.cosh(T_)).rewrite(sp.exp)) == 0)
ok = True
for bv, cv in [(2, 3), (1, 1), (3, 10), (2, -3), (1, -5)]:
    uv = mp.cbrt(cv + mp.sqrt(cv * cv - bv**3)) if cv + math.sqrt(cv * cv - bv**3) >= 0 else -mp.cbrt(-(cv + mp.sqrt(cv * cv - bv**3)))
    x1 = uv + bv / uv
    ok &= abs(x1**3 - 3 * bv * x1 - 2 * cv) < mp.mpf(10) ** -20
    om = (-1 + mp.sqrt(3) * 1j) / 2
    for xr in [om * uv + om**2 * bv / uv, om**2 * uv + om * bv / uv]:
        ok &= abs(xr**3 - 3 * bv * xr - 2 * cv) < mp.mpf(10) ** -20
        ok &= abs(xr**2 + x1 * xr + uv**2 + bv**2 / uv**2 - bv) < mp.mpf(10) ** -20
check("Q6 u + b/u, ωu + ω²b/u, ω²u + ωb/u are the roots and the last two satisfy the quadratic (5 cases incl. c < 0)", ok)
U_, B_ = sp.symbols("U B", positive=True)
x1s = U_ + B_ / U_
check("Q6 division: x³ - 3bx - 2c = (x - x1)(x² + x1 x + x1² - 3b) when 2c = x1³ - 3b x1; x1² - 3b = u² + b²/u² - b",
      sp.expand((x - x1s) * (x**2 + x1s * x + x1s**2 - 3 * B_) - (x**3 - 3 * B_ * x - (x1s**3 - 3 * B_ * x1s))) == 0
      and sp.simplify(x1s**2 - 3 * B_ - (U_**2 + B_**2 / U_**2 - B_)) == 0)
rr = [2 ** sp.Rational(2, 3) + 2 ** sp.Rational(1, 3)]
om = sp.Rational(-1, 2) + sp.I * r3 / 2
rr += [om * 2 ** sp.Rational(2, 3) + om**2 * 2 ** sp.Rational(1, 3), om**2 * 2 ** sp.Rational(2, 3) + om * 2 ** sp.Rational(1, 3)]
check("Q6 x³ - 6x = 6: roots 2^{2/3}+2^{1/3}, ω2^{2/3}+ω²2^{1/3}, ω²2^{2/3}+ω2^{1/3} (b=2, c=3, u = 4^{1/3})",
      all(abs(sp.N(R**3 - 6 * R - 6, 30)) < 1e-25 for R in rr) and abs(float(rr[0]) - 2.84732) < 1e-4)

# ---------------------------------------------------------------- Q7
n_ = sp.symbols("n", positive=True)
xp = sp.symbols("x", positive=True)
ok = True
for nv in [3, 4, sp.Rational(5, 2), 7]:
    F1 = sp.log(sp.Abs(xp ** (nv - 1) - 1) / xp ** (nv - 1)) / (nv - 1)
    for X0 in [sp.Rational(1, 2), 3]:
        ok &= abs(sp.N(sp.diff(F1, xp).subs(xp, X0) - 1 / (X0**nv - X0))) < 1e-20
check("Q7(i) d/dx [ln|1 - x^{1-n}|/(n-1)] = 1/(xⁿ - x) (n = 3, 4, 5/2, 7)", ok)
ok = True
for nv in [3, 4, 5, sp.Rational(7, 2), 1]:
    sq = sp.sqrt(xp ** (nv - 2) + 1)
    F2 = sp.log((sq - 1) / (sq + 1)) / (nv - 2)
    for X0 in [sp.Rational(1, 3), 2]:
        ok &= abs(sp.N(sp.diff(F2, xp).subs(xp, X0) - 1 / sp.sqrt(X0**nv + X0**2))) < 1e-20
check("Q7(ii) d/dx [ln((√(x^{n-2}+1) - 1)/(√(x^{n-2}+1) + 1))/(n-2)] = 1/√(xⁿ+x²) for x > 0 (n = 3, 4, 5, 7/2, 1)", ok)
check("Q7(ii) n = 2 special case: ∫ dx/(√2 x) = ln x/√2", sp.simplify(sp.diff(sp.log(xp) / r2, xp) - 1 / sp.sqrt(2 * xp**2)) == 0)
uu, vv = sp.symbols("u v", positive=True)
check("Q7 general result: u = x^m turns m dx/(x f(x^m)) into du/(u f(u))", sp.simplify(sp.diff(xp**n_, xp) / (xp**n_) - n_ / xp) == 0)
check("Q7 ∫ du/(u√(u+1)) = ln((√(u+1)-1)/(√(u+1)+1)) via u = v² - 1",
      sp.simplify(sp.diff(sp.log((sp.sqrt(uu + 1) - 1) / (sp.sqrt(uu + 1) + 1)), uu) - 1 / (uu * sp.sqrt(uu + 1))) == 0)

# ---------------------------------------------------------------- Q8
ok = True
for _ in range(300):
    av = complex(*rng.normal(size=2)); cv = complex(*rng.normal(size=2))
    ok &= abs(abs(av - cv) ** 2 - (av * av.conjugate() + cv * cv.conjugate() - av * cv.conjugate() - cv * av.conjugate()).real) < 1e-12
check("Q8 |a-c|² = aa* + cc* - ac* - ca* (300 random cases)", ok)
ok = True
for _ in range(300):
    av = complex(*rng.normal(size=2)); tvec = 1j * av * rng.normal()  # perpendicular to a
    cv = av + tvec  # angle OAC right
    ok &= abs(2 * abs(av) ** 2 - (av * cv.conjugate() + cv * av.conjugate()).real) < 1e-9
    cw = av + complex(*rng.normal(size=2))
    right = abs(((cw - av) / av).real) < 1e-9
    ok &= (abs(2 * abs(av) ** 2 - (av * cw.conjugate() + cw * av.conjugate()).real) < 1e-9) == right
check("Q8 angle OAC right ⇔ 2aa* = ac* + ca*", ok)
ok = True
for _ in range(500):
    av = complex(*rng.normal(size=2)); cv = av + 1j * av * rng.normal()
    R = abs(av - cv)
    bv = complex(*rng.normal(size=2))
    on1 = abs(abs(av * bv - cv) - R) < 1e-9
    P2 = av / bv.conjugate()
    on2 = abs(abs(P2 - cv) - R) < 1e-9
    ok &= on1 == on2
    # construct b with ab on the circle and test a/b* is on it
    th = rng.uniform(0, 2 * math.pi)
    Z = cv + R * complex(math.cos(th), math.sin(th))
    bz = Z / av
    ok &= abs(abs(av / bz.conjugate() - cv) - R) < 1e-8
check("Q8 OA tangent ⇒ (ab on circle ⇔ a/b* on circle) (500 random circles; inversion in |z| = |a|)", ok)
ok = True
for _ in range(300):
    av = complex(*rng.normal(size=2)); cv = complex(*rng.normal(size=2))
    R = abs(av - cv)
    # find b with ab on circle and |b| != 1, then test whether a/b* also on circle only when tangent
    th = rng.uniform(0, 2 * math.pi)
    bz = (cv + R * complex(math.cos(th), math.sin(th))) / av
    both = abs(abs(av / bz.conjugate() - cv) - R) < 1e-8
    tangent = abs(2 * abs(av) ** 2 - 2 * (av * cv.conjugate()).real) < 1e-8
    if abs(abs(bz) - 1) > 1e-6 and both:
        ok &= tangent
check("Q8 converse: ab and a/b* both on the circle with |b| ≠ 1 forces the tangency condition (random search)", ok)
A8, B8 = sp.symbols("A B", real=True)  # A = aa*, Kc = aa* - ac* - a*c
Kc = sp.symbols("K", real=True); Xs = sp.symbols("X", real=True)
sol = sp.solve([sp.Eq(A8 * B8 - Xs, Kc), sp.Eq(A8 - Xs, B8 * Kc)], [Kc, Xs], dict=True)
check("Q8 converse algebra: P and P' conditions give (bb*-1)(aa* + K) = 0, so K = -aa* when bb* ≠ 1",
      all(sp.simplify(S_[Kc] + A8) == 0 for S_ in sol))

# ---------------------------------------------------------------- Q9
e, v, m_ = sp.symbols("e v m", positive=True)
VA, VB = sp.symbols("V_A V_B")
sol = sp.solve([sp.Eq(4 * e * m_ * VA + (1 - e) ** 2 * m_ * VB, 4 * e * m_ * (1 - e) * v + (1 - e) ** 2 * m_ * (-2 * e * v)),
                sp.Eq(VB - VA, e * ((1 - e) * v + 2 * e * v))], [VA, VB], dict=True)[0]
check("Q9 after collision (towards wall positive): A moves at e(1-e)v, B at 2ev, both towards the wall",
      sp.simplify(sol[VA] - e * (1 - e) * v) == 0 and sp.simplify(sol[VB] - 2 * e * v) == 0)
check("Q9 total mass 4e + (1-e)² = (1+e)²", sp.expand(4 * e + (1 - e) ** 2 - (1 + e) ** 2) == 0)


def simulate(ev, vv_, dd, ncoll=6):
    """Event-driven simulation; x = distance from wall. Returns list of (time, position) of A-B collisions."""
    mA, mB = 4 * ev, (1 - ev) ** 2
    # start at first collision: both at distance dd, pre-collision velocities (dx/dt): A -(1-e)v, B +2ev
    xA = xB = dd; vA, vB = -(1 - ev) * vv_, 2 * ev * vv_
    tnow = 0.0; out = []
    for _ in range(ncoll * 3):
        # A-B collision if they are together and approaching
        if abs(xA - xB) < 1e-9 * dd and (vB - vA) > 0:
            out.append((tnow, xA))
            if len(out) == ncoll:
                break
            mom = mA * vA + mB * vB
            nA = (mom + mB * ev * (vB - vA)) / (mA + mB)
            nB = nA - ev * (vB - vA)
            vA, vB = nA, nB
            continue
        # next events: B hits wall (xB -> 0) or A-B meet
        tw = xB / -vB if vB < 0 else math.inf
        tm = (xA - xB) / (vB - vA) if (vB - vA) > 1e-15 and xA - xB > 1e-15 else math.inf
        dt = min(tw, tm)
        xA += vA * dt; xB += vB * dt; tnow += dt
        if dt == tw:
            xB = 0.0; vB = -ev * vB
        else:
            xB = xA
    return out


ok = True
for ev in [0.3, 0.5, 0.8]:
    out = simulate(ev, 1.0, 1.0, 6)
    pos = [p_ for _, p_ in out]; times = [t_ for t_, _ in out]
    ok &= len(out) == 6 and all(abs(pos[i] - ev**i) < 1e-9 for i in range(6))
    ok &= all(abs((times[i + 1] - times[i]) - 1 / ev) < 1e-9 for i in range(5))
check("Q9 simulation (e = 0.3, 0.5, 0.8; d = v = 1): nth collision at d eⁿ⁻¹, equal intervals d/(ev)", ok)

# ---------------------------------------------------------------- Q10 (units m = g = r = 1)
def tension(D):  # D = distance between centres; extension 2D
    return (math.pi / 12) * (2 * D) / (2 * math.pi)


check("Q10 band length 2πr + 2D, extension 2D; T = mgD/(12r); force on each disc 2T = mgD/(6r) (= mg at D = 6r)",
      abs(tension(6) - 0.5) < 1e-12 and abs(2 * tension(6) - 1) < 1e-12)
EPE = lambda D: (math.pi / 12) * (2 * D) ** 2 / (2 * 2 * math.pi)
check("Q10 EPE = mgD²/(12r): 3mgr at D = 6r, mgr/3 at D = 2r", abs(EPE(6) - 3) < 1e-12 and abs(EPE(2) - 1 / 3) < 1e-12)
mu = sp.symbols("mu", positive=True)
KE = 3 - sp.Rational(1, 3) - 4 * mu
check("Q10(ii) KE before first collision = (4/3)mgr(2 - 3μ)", sp.simplify(KE - sp.Rational(4, 3) * (2 - 3 * mu)) == 0)


def run(muv, dt=2e-6, tmax=60):
    """Simulate one disc (symmetric); s = distance of each centre from the midpoint. Returns events."""
    sp_ = 3.0; vel = 0.0; tnow = 0.0; events = []; resting = False; collided = 0
    # check whether it starts
    if 2 * tension(2 * sp_) <= muv:
        return ["never moves"]
    while tnow < tmax:
        F = -2 * tension(2 * sp_)  # towards midpoint (negative s direction)
        if abs(vel) < 1e-12 or resting:
            if abs(F) <= muv:
                events.append(("rest", 2 * sp_)); return events
            fr = muv if F < 0 else -muv
        else:
            fr = -muv * math.copysign(1, vel)
        acc = F + fr
        nv = vel + acc * dt
        if vel != 0 and nv * vel < 0:  # stops
            vel = 0.0; resting = True
            events.append(("stop", 2 * sp_))
            if abs(F) <= muv:
                events.append(("rest", 2 * sp_)); return events
            resting = False
            continue
        vel = nv; sp_ += vel * dt; tnow += dt; resting = False
        if sp_ <= 1.0 and vel < 0:  # contact (D = 2r)
            collided += 1
            events.append(("collide", 2 * vel * vel / 2))  # total KE = 2 * (1/2) v²
            vel = -vel / math.sqrt(2); sp_ = 1.0
    return events


ok = True
for muv in [0.7, 0.8, 0.95]:
    ev_ = run(muv)
    ok &= ev_[0][0] == "stop" and ev_[-1][0] == "rest" and all(e_[0] != "collide" for e_ in ev_)
for muv in [0.2, 0.5, 0.6]:
    ev_ = run(muv)
    ok &= ev_[0][0] == "collide" and abs(ev_[0][1] - 4 / 3 * (2 - 3 * muv)) < 2e-3
ok &= run(1.05) == ["never moves"]
check("Q10(i),(ii) simulation: μ = 0.7, 0.8, 0.95 stop without colliding; μ = 0.2, 0.5, 0.6 collide with KE (4/3)(2-3μ); μ > 1 never moves", ok)
D1 = lambda muv: math.sqrt(36 * muv**2 + 20) - 6 * muv
check("Q10(iii) after rebound they stop at D1 = r(√(36μ²+20) - 6μ) and stay iff D1 ≤ 6μr ⇔ μ² ≥ 5/27",
      all((D1(muv) <= 6 * muv) == (muv**2 >= 5 / 27) for muv in np.linspace(0.05, 0.66, 200)))
ok = True
for muv in [0.45, 0.5, 0.6, 0.65]:  # μ² in (5/27, 4/9)
    ev_ = run(muv)
    ok &= [e_[0] for e_ in ev_] == ["collide", "stop", "rest"] and abs(ev_[1][1] - D1(muv)) < 2e-3
for muv in [0.2, 0.3, 0.4]:  # μ² < 5/27: they move again after stopping
    ev_ = run(muv)
    ok &= [e_[0] for e_ in ev_][:2] == ["collide", "stop"] and len(ev_) > 3
check("Q10(iii) simulation: μ = 0.45, 0.5, 0.6, 0.65 give collide → stop → stay at rest (once); μ = 0.2, 0.3, 0.4 move again", ok)

# ---------------------------------------------------------------- Q11
th = sp.symbols("theta", real=True)
A11, B11, C11 = 5, 3, 1
V = -(A11 * sp.cos(th) + B11 * sp.cos(th + 2 * sp.pi / 3) + C11 * sp.cos(th + 4 * sp.pi / 3))
dV = sp.diff(V, th)
R = math.sqrt(((A11 - B11) ** 2 + (B11 - C11) ** 2 + (C11 - A11) ** 2) / 2)
tanth = -(B11 - C11) * math.sqrt(3) / (2 * A11 - B11 - C11)
crit = optimize.brentq(lambda z: float(dV.subs(th, z)), -1.0, 0.5)
check("Q11 (a,b,c) = (5,3,1): equilibrium at tan θ = -(b-c)√3/(2a-b-c)", abs(math.tan(crit) - tanth) < 1e-9)
check("Q11 stable one has cos θ = (2a-b-c)/(2R) > 0, sin θ = -(b-c)√3/(2R); V'' > 0 there and < 0 at θ + π",
      abs(math.cos(crit) - (2 * A11 - B11 - C11) / (2 * R)) < 1e-9 and abs(math.sin(crit) + (B11 - C11) * math.sqrt(3) / (2 * R)) < 1e-9
      and float(sp.diff(V, th, 2).subs(th, crit)) > 0 and float(sp.diff(V, th, 2).subs(th, crit + math.pi)) < 0)
check("Q11 amplitude: (a - (b+c)/2)² + 3(b-c)²/4 = R² with 2R² = Σ(a-b)²",
      sp.expand((a - (b + c) / 2) ** 2 + 3 * (b - c) ** 2 / 4 - ((a - b) ** 2 + (b - c) ** 2 + (c - a) ** 2) / 2) == 0)
I = A11**2 + B11**2 + C11**2
wmin = math.sqrt(4 * 10 * R / I)
sim_ok = True
for factor, expect in [(1.001, True), (0.999, False)]:
    w0 = wmin * factor
    sol_ = integrate.solve_ivp(lambda tt_, Y: [Y[1], -10 * float(np.sin(Y[0]) * (A11 - (B11 + C11) / 2) + np.cos(Y[0]) * (B11 - C11) * math.sqrt(3) / 2) / I],
                               [0, 40], [crit, w0], rtol=1e-10, atol=1e-12, max_step=0.01)
    sim_ok &= (sol_.y[0].max() - crit > 2 * math.pi) == expect
check("Q11 complete revolutions need ω ≥ √(4gR/(a²+b²+c²)) at the stable position (simulated just above/below)", sim_ok)

# ---------------------------------------------------------------- Q12
aa = sp.symbols("a", real=True)
check("Q12 minimise a² + 4(1-a)²: a = 4/5, b = 1/5, Var X = 4σ²/5",
      sp.solve(sp.diff(aa**2 + 4 * (1 - aa) ** 2, aa), aa) == [sp.Rational(4, 5)] and (aa**2 + 4 * (1 - aa) ** 2).subs(aa, sp.Rational(4, 5)) == sp.Rational(4, 5))
check("Q12 Y = (T - ΣTi)/√5: c + d = 0, c² + 4d² = 1", abs((1 / math.sqrt(5)) ** 2 + 4 * (1 / math.sqrt(5)) ** 2 - 1) < 1e-15)
sig = 0.7; tl = np.array([50.0, 60.0, 55.0, 55.5]); N = 1_000_000
Tm = tl.sum() + sig * rng.standard_normal(N); Tl = tl + sig * rng.standard_normal((N, 4))
Xs = 0.8 * Tm + 0.2 * Tl.sum(1); Ys = (Tm - Tl.sum(1)) / math.sqrt(5)
check("Q12 simulation: E[X] = true time, Var X = 0.8σ², E[Y²] = σ²",
      abs(Xs.mean() - tl.sum()) < 3e-3 and abs(Xs.var() / sig**2 - 0.8) < 5e-3 and abs((Ys**2).mean() / sig**2 - 1) < 5e-3)
Xv = 0.8 * 220 + 0.2 * 220.5; Y2 = (220 - 220.5) ** 2 / 5
check("Q12 data: X = 220.1, Y² = 0.05, est. s.d. of X = √(0.8 × 0.05) = 0.2; X ± 2 s.e. = [219.7, 220.5]",
      abs(Xv - 220.1) < 1e-9 and abs(Y2 - 0.05) < 1e-12 and abs(math.sqrt(0.8 * Y2) - 0.2) < 1e-12)

# ---------------------------------------------------------------- Q13
W = sp.symbols("w", positive=True); rr_ = sp.symbols("r", integer=True, nonnegative=True)
check("Q13 P(£r) = w^r/(w+1)^{r+1} sums to 1 and has mean w",
      sp.simplify(sp.summation(W**rr_ / (W + 1) ** (rr_ + 1), (rr_, 0, sp.oo)) - 1) == 0
      and sp.simplify(sp.summation(rr_ * W**rr_ / (W + 1) ** (rr_ + 1), (rr_, 0, sp.oo)) - W) == 0)
ok = True
for nv, wv in [(6, 3), (10, 7), (4, 4)]:
    M = 400_000
    draws = rng.integers(0, nv + 1, size=(M, 200))
    first0 = np.argmax(draws == 0, axis=1)
    wins = np.array([np.sum((row[:f] >= 1) & (row[:f] <= wv)) for row, f in zip(draws[:20000], first0[:20000])])
    ok &= abs(wins.mean() - wv) < 0.12 and abs(np.mean(wins == 3) - wv**3 / (wv + 1) ** 4) < 0.01
    perms = np.argsort(rng.random((M, nv + 1)), axis=1)  # position of each card
    pos0 = perms[:, 0]
    wins2 = (perms[:, 1:wv + 1] < pos0[:, None]).sum(1)
    ok &= abs(wins2.mean() - wv / 2) < 0.02
check("Q13 simulation (n, w) = (6,3), (10,7), (4,4): with replacement mean w and P(£3) = w³/(w+1)⁴; without replacement mean w/2", ok)

# ---------------------------------------------------------------- Q14
ok = True
for mv, nv, kv in [(1, 2, 1.5), (2, 4, 0.7), (3, 3, 2.0), (0, 5, 1.0)]:
    lhs = mp.quad(lambda T: T**mv / (T + kv) ** (nv + 2), [0, mp.inf])
    rhs = mp.factorial(mv) * mp.factorial(nv - mv) / (mp.factorial(nv + 1) * mp.mpf(kv) ** (nv - mv + 1))
    ok &= abs(lhs - rhs) < mp.mpf(10) ** -20
check("Q14 the given integral formula (4 cases)", ok)
ok = True
for av, kv in [(1, 1.0), (2, 0.5), (3, 2.0)]:
    C = mp.factorial(2 * av + 1) / mp.factorial(av) ** 2
    f = lambda X: C * kv ** (av + 1) * X**av / (X + kv) ** (2 * av + 2)
    ok &= abs(mp.quad(f, [0, mp.inf]) - 1) < 1e-20
    ok &= abs(mp.quad(f, [0, kv]) - mp.mpf(1) / 2) < 1e-20
    ok &= abs(mp.quad(lambda X: X * f(X), [0, mp.inf]) - kv * (av + 1) / av) < 1e-15
    vv_ = 0.37 * kv
    ok &= abs(mp.quad(lambda X: X**av / (X + kv) ** (2 * av + 2), [0, vv_]) - mp.quad(lambda U: U**av / (U + kv) ** (2 * av + 2), [kv**2 / vv_, mp.inf])) < 1e-14
check("Q14 C = (2a+1)!/(a!)², substitution identity, median k, E[V] = k(a+1)/a (a = 1, 2, 3)", ok)
ok = True
for av, kv, sv in [(1, 1.0, 2.0), (2, 0.5, 3.0), (3, 2.0, 1.0)]:
    C = mp.factorial(2 * av + 1) / mp.factorial(av) ** 2
    fV = lambda X: C * kv ** (av + 1) * X**av / (X + kv) ** (2 * av + 2)
    k2 = sv / kv
    fT = lambda T: C * k2 ** (av + 1) * T**av / (T + k2) ** (2 * av + 2)
    for t0 in [0.3, 1.0, 4.0]:
        ok &= abs(mp.quad(fV, [sv / t0, mp.inf]) - mp.quad(fT, [0, t0])) < 1e-15
    ok &= abs(k2 * kv - sv) < 1e-12
    ET = k2 * (av + 1) / av; EV = kv * (av + 1) / av
    ok &= abs(ET * EV - sv * (av + 1) ** 2 / av**2) < 1e-12 and ET * EV > sv
check("Q14 T = s/V has the same density with k → s/k; median(T)·median(V) = s; E[T]E[V] = s(a+1)²/a² > s", ok)

print()
print(f"{'ALL PASS' if not FAILS else str(len(FAILS)) + ' FAIL(S)'}")
sys.exit(1 if FAILS else 0)
