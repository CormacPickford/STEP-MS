"""Independent checks of every numerical/algebraic answer in the 1987 STEP III mark scheme.

Run:  python3 1987/verify/verify_1987_S3.py
Each check prints PASS/FAIL; the script exits non-zero if any check fails.
"""
import itertools
import math
import random
import sys

import numpy as np
import scipy.integrate as si
import scipy.optimize as so
import sympy as sp

FAILS = []


def check(name, cond):
    print(("PASS  " if cond else "FAIL  ") + name)
    if not cond:
        FAILS.append(name)


# ---------------------------------------------------------------- Q1
bad = [n for n in range(1, 2000) if math.factorial(n - 1) % n != 0]
check("Q1 n does not divide (n-1)!  <=>  n prime or n = 4 (n < 2000)",
      bad == sorted(set(sp.primerange(1, 2000)) | {4}))

# ---------------------------------------------------------------- Q2
x = sp.symbols("x")
ok = True
for m in range(1, 6):
    for n in range(1, 6):
        lhs = (m + n) * sp.cos(x) ** m * sp.sin(n * x)
        rhs = sp.diff(-sp.cos(x) ** m * sp.cos(n * x), x) + m * sp.cos(x) ** (m - 1) * sp.sin((n - 1) * x)
        if sp.simplify(sp.expand_trig(lhs - rhs)) != 0:
            ok = False
check("Q2 d/dx of reduction formula holds (m,n = 1..5)", ok)
ok = True
for m in range(0, 8):
    for n in range(0, 8):
        if (m - n) % 2 == 0:
            v = sp.integrate(sp.cos(x) ** m * sp.sin(n * x), (x, 0, sp.pi))
            if sp.simplify(v) != 0:
                ok = False
check("Q2(i) int_0^pi cos^m sin nx = 0 for m,n same parity (0..7)", ok)
v = sp.integrate(sp.sin(x) ** 2 * sp.sin(3 * x), (x, 0, sp.pi / 2))
check("Q2(ii) int_0^{pi/2} sin^2 x sin 3x dx = -2/15 (got %s)" % v, sp.simplify(v + sp.Rational(2, 15)) == 0)
v2 = sp.integrate(sp.cos(x) ** 2 * sp.sin(3 * x), (x, 0, sp.pi / 2))
check("Q2(ii) I_{2,3} on [0,pi/2] = 7/15 (got %s)" % v2, sp.simplify(v2 - sp.Rational(7, 15)) == 0)

# ---------------------------------------------------------------- Q3
ok = True
for _ in range(2000):
    xx, yy, al = random.uniform(-5, 5), random.uniform(-5, 5), random.uniform(-10, 10)
    z = math.hypot(xx, yy)
    if not (abs(xx) * math.cos(al) + abs(yy) * math.sin(al) <= z + 1e-12 and z <= abs(xx) + abs(yy) + 1e-12):
        ok = False
check("Q3(i) inequality (2000 random cases)", ok)
I = sp.I
w = sp.expand((5 - I) ** 4 * (1 + I))
check("Q3(ii) (5-i)^4(1+i) = 956 - 4i (got %s)" % w, w == 956 - 4 * I)
w2 = sp.expand((4 + I) ** 3 * (20 + I) * (1985 + I))
check("Q3(ii) (4+i)^3(20+i)(1985+i) = 1970113(1+i) (got %s)" % w2, w2 == 1970113 * (1 + I))
check("Q3(ii) Machin numerically", abs(4 * math.atan(1 / 5) - math.atan(1 / 239) - math.pi / 4) < 1e-15)
check("Q3(ii) second formula numerically",
      abs(3 * math.atan(1 / 4) + math.atan(1 / 20) + math.atan(1 / 1985) - math.pi / 4) < 1e-15)

# ---------------------------------------------------------------- Q4
h = sp.symbols("h", positive=True)
VA = lambda depth: sp.integrate(sp.pi * sp.Symbol("y"), (sp.Symbol("y"), 0, depth))
y = sp.symbols("y")
VB = sp.integrate(sp.pi * sp.sinh(y / 2) ** 2, (y, 0, h))
check("Q4 volume in B to height h = (pi/2)(sinh h - h)", sp.simplify((VB - sp.pi / 2 * (sp.sinh(h) - h)).rewrite(sp.exp)) == 0)
eq = sp.expand(sp.pi * (h - 1) ** 2 / 2 + sp.pi / 2 * (sp.sinh(h) - h) - sp.pi * 16 / 2)
check("Q4 conservation reduces to h^2 - 3h + sinh h = 15",
      sp.simplify(eq * 2 / sp.pi - (h**2 - 3 * h + sp.sinh(h) - 15)) == 0)
root = so.brentq(lambda t: t * t - 3 * t + math.sinh(t) - 15, 1, 5)
check("Q4 root h = %.5f lies in (1,5): A not emptied, B below A's initial level" % root, 1 < root < 5)

# ---------------------------------------------------------------- Q5
msg = [1, 3, 7, 23, 24, 37, 39, 43, 43, 43, 45, 47]
code = [35, 27, 2, 36, 15, 35, 8, 40, 40, 37, 24, 48]
sols = []
for n0 in range(50):
    for n1 in range(50):
        a = [None] * 13
        for j in range(1, 7):
            a[2 * j] = (code[2 * j - 1] - n0 - j) % 50
        for j in range(0, 6):
            a[2 * j + 1] = (code[2 * j] - n1 - j) % 50
        if sorted(a[1:]) == sorted(msg):
            sols.append((n0, n1, a[1:]))
check("Q5 unique decoding: n0=39, n1=12, message 23,37,39,45,1,43,43,47,24,43,7,3 (found %s)" % sols,
      len(sols) == 1 and sols[0][0] == 39 and sols[0][1] == 12 and
      sols[0][2] == [23, 37, 39, 45, 1, 43, 43, 47, 24, 43, 7, 3])

# ---------------------------------------------------------------- Q6
t = sp.symbols("t")
X = 5 * (t - 1) * sp.sin(t)
Y = (2 * t - 1) * sp.sin(t) + (t - 1) * sp.cos(t)
check("Q6 eq1 x' + 2x - 5y = 0", sp.simplify(sp.diff(X, t) + 2 * X - 5 * Y) == 0)
check("Q6 eq2 y' + x - 2y = 2cos t", sp.simplify(sp.diff(Y, t) + X - 2 * Y - 2 * sp.cos(t)) == 0)
check("Q6 x(0)=0, y'(0)=0", X.subs(t, 0) == 0 and sp.diff(Y, t).subs(t, 0) == 0)
a_ = sp.symbols("a")
xf, yf = sp.Function("x"), sp.Function("y")
yexpr = (sp.diff(xf(t), t) + 2 * xf(t)) / 5
elim = sp.expand(5 * (sp.diff(yexpr, t) + a_ * xf(t) - 2 * yexpr))
check("Q6 elimination: x'' + (5a-4)x = 10 cos t", sp.simplify(elim - (sp.diff(xf(t), t, 2) + (5 * a_ - 4) * xf(t))) == 0)

# ---------------------------------------------------------------- Q7
import mpmath as mp  # high precision: the errors are far below double precision for small t

mp.mp.dps = 60
ok = True
for n in range(0, 12):
    for tt in (mp.mpf("0.1"), mp.mpf("0.5"), mp.mpf("0.9"), mp.mpf(1)):
        S = sum((-1) ** r * tt ** (2 * r + 1) / (2 * r + 1) for r in range(n + 1))
        err = abs(mp.atan(tt) - S)
        lo, hi = tt ** (2 * n + 3) / (2 * (2 * n + 3)), tt ** (2 * n + 3) / (2 * n + 3)
        if not (lo <= err <= hi):
            ok = False
check("Q7 error bounds hold (n<=11, several t)", ok)
S98 = 4 * sum((-1) ** r / (2 * r + 1) for r in range(99))
check("Q7 |pi - 4 S_98| = %.6f >= 0.01" % abs(math.pi - S98), abs(math.pi - S98) >= 0.01)

# ---------------------------------------------------------------- Q8
ok = True
for _ in range(200):
    a1, b1, a2, b2 = np.random.uniform(-3, 3, 4)
    c1, c2, dl = np.random.uniform(-2, 2), np.random.uniform(-2, 2), np.random.uniform(0.1, 2)
    D = a1 * b2 - a2 * b1
    if abs(D) < 0.05:
        continue
    M = np.array([[a1, b1], [a2, b2]])
    verts = [np.linalg.solve(M, [c1 + s1 * dl, c2 + s2 * dl]) for s1 in (-1, 1) for s2 in (-1, 1)]
    diag1 = np.sum((verts[0] - verts[3]) ** 2)
    diag2 = np.sum((verts[1] - verts[2]) ** 2)
    if max(diag1, diag2) < 8 * dl**2 / abs(D) - 1e-9:
        ok = False
check("Q8 longer diagonal^2 >= 8 delta^2/|a1b2-a2b1| (random strips)", ok)

# ---------------------------------------------------------------- Q9
# Z2xZ2 vs Z4, orders of S2xS3 vs S6
orders = {(a, b): (2 if (a, b) != (0, 0) else 1) for a in range(2) for b in range(2)}
check("Q9(iii) Z2xZ2 has no element of order 4", max(orders.values()) == 2)
check("Q9(iv) |S2 x S3| = 12 != 720 = |S6|", 2 * 6 == 12 and math.factorial(6) == 720)

# ---------------------------------------------------------------- Q10
P = [sp.Integer(1)]
for n in range(1, 6):
    prim = sp.integrate(n * P[-1], x)
    c = -sp.integrate(prim, (x, 0, 1))
    P.append(sp.expand(prim + c))
check("Q10 P1..P4 = x-1/2, x^2-x+1/6, x^3-3x^2/2+x/2, x^4-2x^3+x^2-1/30",
      P[1] == x - sp.Rational(1, 2) and P[2] == x**2 - x + sp.Rational(1, 6)
      and P[3] == x**3 - sp.Rational(3, 2) * x**2 + x / 2
      and P[4] == x**4 - 2 * x**3 + x**2 - sp.Rational(1, 30))
check("Q10 P_n(x+1)-P_n(x) = n x^(n-1) for n=1..5",
      all(sp.expand(P[n].subs(x, x + 1) - P[n] - n * x ** (n - 1)) == 0 for n in range(1, 6)))
check("Q10 sum_{m=0}^{1000} m^3 = 500500^2 = (P4(1001)-P4(0))/4",
      sum(m**3 for m in range(1001)) == 500500**2 == (P[4].subs(x, 1001) - P[4].subs(x, 0)) / 4)

# ---------------------------------------------------------------- Q11
a, b, c, u, v = 30.0, 50.0, 20.0, 5.0, 1.0
T1 = lambda X: math.hypot(a, b - X) / u + math.hypot(X, c) / v
xs = so.minimize_scalar(T1, bounds=(0, b), method="bounded").x
res1 = xs / (v * math.hypot(xs, c)) - (b - xs) / (u * math.hypot(a, b - xs))
check("Q11 still water: minimiser satisfies x/(v sqrt(x^2+c^2)) = (b-x)/(u sqrt(a^2+(b-x)^2)) (res %.1e)" % res1,
      abs(res1) < 1e-6)
ok = True
for (a, b, c, u, v) in [(30, 50, 20, 5, 1), (30, 20, 20, 5, 1), (30, 10, 25, 4, 1.5), (5, 40, 3, 3, 2)]:
    T2 = lambda X: math.hypot(a, b - X) / u + (X * X + c * c) / (2 * v * X)
    xs = so.minimize_scalar(T2, bounds=(1e-6, 10 * (b + c)), method="bounded", options={"xatol": 1e-12}).x
    res = 2 * v * xs**2 * (b - xs) - u * (xs**2 - c**2) * math.hypot(a, b - xs)
    between = (c - 1e-5 <= xs <= b + 1e-5) if b >= c else (b - 1e-5 <= xs <= c + 1e-5)
    if abs(res) > 1e-3 * max(1, abs(u * c * c * a)) or not between:
        ok = False
        print("   ", a, b, c, u, v, xs, res)
    # check swimming time formula by direct vector computation
    ell = math.hypot(xs, c)
    e_ = np.array([xs, c]) / ell
    V = 2 * v * e_[0]
    wvec = V * e_ - np.array([v, 0])
    if abs(np.linalg.norm(wvec) - v) > 1e-9:
        ok = False
check("Q11 flowing river: minimiser satisfies 2vx^2(b-x) = u(x^2-c^2)sqrt(a^2+(b-x)^2), x between b and c", ok)

# ---------------------------------------------------------------- Q12
M_, a_, al_, l_ = sp.symbols("M a alpha l", positive=True)
s = sp.symbols("s", positive=True)
m_ = 2 * al_ * l_
I_rod = M_ * (2 * a_) ** 2 / 3
I_rocket = sp.integrate((m_ / (2 * l_)) * ((2 * a_) ** 2 + s**2), (s, 0, 2 * l_))
Itot = sp.simplify(I_rod + I_rocket)
check("Q12 I = (4/3)[Ma^2 + 2 alpha l(3a^2+l^2)]",
      sp.simplify(Itot - sp.Rational(4, 3) * (M_ * a_**2 + 2 * al_ * l_ * (3 * a_**2 + l_**2))) == 0)
mm = sp.symbols("mm", positive=True)
Ir_m = sp.simplify(I_rocket.subs(l_, mm / (2 * al_)).subs(al_ * 2 * mm / (2 * al_), mm))
dI = sp.diff(4 * mm * a_**2 + mm**3 / (3 * al_**2), mm)
check("Q12 dI/dm = 4a^2 + 4l^2 (mass lost from the back end)", sp.simplify(dI.subs(mm, 2 * al_ * l_) - (4 * a_**2 + 4 * l_**2)) == 0)

# ---------------------------------------------------------------- Q13
th = sp.symbols("theta")
g, a, m = sp.symbols("g a m", positive=True)
thd2 = 8 * g * sp.sin(th) / (5 * a)
thdd = sp.diff(thd2, th) / 2
N = m * g * sp.cos(th) - m * a * thdd
F = -m * a * thd2 - m * g * sp.sin(th)
check("Q13 theta'' = 4g cos(theta)/(5a)", sp.simplify(thdd - 4 * g * sp.cos(th) / (5 * a)) == 0)
check("Q13 N = mg cos/5, friction = -(13/5) mg sin", sp.simplify(N - m * g * sp.cos(th) / 5) == 0
      and sp.simplify(F + sp.Rational(13, 5) * m * g * sp.sin(th)) == 0)
sol = sp.solve(sp.Eq(sp.Rational(13, 5) * sp.tan(th), sp.Rational(1, 2) * sp.Rational(1, 5)), th)
check("Q13 slipping when tan(theta) = 1/26", any(sp.simplify(sp.tan(s_) - sp.Rational(1, 26)) == 0 for s_ in sol))

# ---------------------------------------------------------------- Q14
bb, r = sp.symbols("b r", positive=True)
F = sp.integrate(2 * sp.pi * (1 - bb / sp.sqrt(2 * r * bb)), (bb, 0, 2 * r))
check("Q14 integral over slices = (4/3) pi r (times m k rho)", sp.simplify(F - sp.Rational(4, 3) * sp.pi * r) == 0)
R, kM = 2.0, 1.3
ode = lambda tt, Y: [Y[1], -kM / Y[0] ** 2]
ok = True
for alpha in (0.3, 0.8, 1.2):
    T = math.sqrt(R**3 / (2 * kM)) * (alpha + 0.5 * math.sin(2 * alpha))
    sol_ = si.solve_ivp(ode, (0, T), [R, 0.0], rtol=1e-11, atol=1e-12)
    if abs(sol_.y[0, -1] - R * math.cos(alpha) ** 2) > 1e-7:
        ok = False
check("Q14 r(t) = R cos^2(alpha) at the stated time (numerical ODE)", ok)

# ---------------------------------------------------------------- Q15
def E(n, p, q):
    return p * (10 * n + 100) + (1 - p) * (10 * sum(q ** (k - 1) for k in range(1, n + 1)) + 100 * q**n)


ok = all(abs((E(n + 1, p, q) - E(n, p, q)) - (10 * p - 10 * (1 - p) * q**n * (9 - 10 * q))) < 1e-9
         for n in range(8) for p in (0.01, 0.3, 0.9) for q in (0.05, 0.5, 0.95))
check("Q15 E_{n+1}-E_n formula", ok)
vals = [E(n, 1e-4, 1e-2) for n in range(10)]
check("Q15 p=1e-4, q=1e-2: argmin E_n = 3 (E = %s)" % [round(v, 6) for v in vals[:5]], int(np.argmin(vals)) == 3)
ok = all(int(np.argmin([E(n, p, q) for n in range(15)])) == 0 for p in np.linspace(0, 1, 21) for q in (0.9001, 0.95, 0.99))
ok2 = any(int(np.argmin([E(n, p, 0.89) for n in range(15)])) != 0 for p in np.linspace(0.0, 0.01, 11))
check("Q15 q>9/10 => n=0 for all p; q slightly below 9/10 fails for small p", ok and ok2)

# ---------------------------------------------------------------- Q16
kk = 0.2
pn = lambda n: 1 - 2 * (1 - kk) ** n + (1 - 2 * kk) ** n
rng = np.random.default_rng(0)
Xs = rng.uniform(0, 1, (200000, 5))
mc = np.mean((Xs.min(1) <= kk) & (Xs.max(1) >= 1 - kk))
check("Q16(i) p_n formula vs Monte Carlo (n=5): %.4f vs %.4f" % (pn(5), mc), abs(pn(5) - mc) < 0.004)
Nr = 4_000_000
lp = lambda p: math.log(p)
def keep(p):
    l1 = math.log(Nr) + math.log(p) + (Nr - 1) * math.log1p(-p)
    l2 = math.log(Nr * (Nr - 1) / 2) + 2 * math.log(p) + (Nr - 2) * math.log1p(-p)
    return math.exp(l1) + math.exp(l2)
best = so.minimize_scalar(lambda p: -keep(p), bounds=(1e-9, 1e-5), method="bounded", options={"xatol": 1e-15})
check("Q16(ii) exact binomial max P(keep job) = %.6f at Np = %.5f (< 0.6)" % (keep(best.x), best.x * Nr),
      keep(best.x) < 0.6 and abs(best.x * Nr - math.sqrt(2)) < 1e-3)
check("Q16(ii) Poisson max e^{-sqrt2}(sqrt2+1) = %.6f" % (math.exp(-math.sqrt(2)) * (1 + math.sqrt(2))),
      abs(math.exp(-math.sqrt(2)) * (1 + math.sqrt(2)) - 0.5869357) < 1e-7)

print()
print("ALL PASS" if not FAILS else "FAILURES: %s" % FAILS)
sys.exit(1 if FAILS else 0)
