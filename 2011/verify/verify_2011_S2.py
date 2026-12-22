"""Independent checks of the answers in the 2011 STEP II mark scheme.

Run:  python3 2011/verify/verify_2011_S2.py
Each check prints PASS/FAIL; the script exits non-zero if any check fails.
"""
import itertools
import math
import sys
from fractions import Fraction as Fr

import mpmath as mp
import numpy as np
import sympy as sp

FAILS = []
COUNT = 0
rng = np.random.default_rng(2011)


def check(name, cond):
    global COUNT
    COUNT += 1
    print(("PASS  " if cond else "FAIL  ") + name)
    if not cond:
        FAILS.append(name)


mp.mp.dps = 30
x, t, u, g, k, n = sp.symbols("x t u g k n", real=True)


def sign_changes(f, a, b, m=20000):
    """Roots of f in [a, b] located by sign changes (or exact zeros) on a grid."""
    xs = np.linspace(a, b, m + 1)
    vals = [f(v) for v in xs]
    roots = []
    for i in range(m):
        if vals[i] == 0:
            roots.append(xs[i])
        elif vals[i] * vals[i + 1] < 0:
            roots.append(float(mp.findroot(f, (xs[i], xs[i + 1]), solver="bisect", tol=1e-20)))
    if vals[m] == 0:
        roots.append(xs[m])
    return roots


# ---------------------------------------------------------------- Q1
y1 = lambda v: math.sqrt(max(1 - v, 0)) + math.sqrt(max(3 + v, 0))
check("Q1(i) end points (-3, 2), (1, 2), intercept 1+sqrt3, maximum 2 sqrt2 at x = -1",
      y1(-3) == 2 and y1(1) == 2 and abs(y1(0) - 1 - math.sqrt(3)) < 1e-12 and abs(y1(-1) - 2 * math.sqrt(2)) < 1e-12
      and all(y1(v) <= y1(-1) + 1e-12 for v in np.linspace(-3, 1, 4001)))
check("Q1(i) symmetric in x = -1", all(abs(y1(v) - y1(-2 - v)) < 1e-12 for v in np.linspace(-3, 1, 401)))
r = sign_changes(lambda v: y1(v) - v - 1, -3, 1)
check("Q1(i) exactly one root, x = 1", len(r) == 1 and abs(r[0] - 1) < 1e-9)
f2 = lambda v: 2 * mp.sqrt(1 - v) - mp.sqrt(3 + v) - mp.sqrt(3 - v)
r = sign_changes(f2, -3, 1)
root = -2 * (1 + math.sqrt(11)) / 5
check("Q1(ii) exactly one root, x = -(2/5)(1+sqrt11)", len(r) == 1 and abs(r[0] - root) < 1e-9)
check("Q1(ii) quadratic 5x^2+4x-8 = 0; the other root fails sqrt(9-x^2) = -(2x+1)",
      abs(5 * root**2 + 4 * root - 8) < 1e-12 and -(2 * (-2 * (1 - math.sqrt(11)) / 5) + 1) < 0)

# ---------------------------------------------------------------- Q2
check("Q2(i) x^3 + (k-x)^3 = k(k^2 - 3kx + 3x^2)", sp.expand(x**3 + (k - x) ** 3 - k * (k**2 - 3 * k * x + 3 * x**2)) == 0)
check("Q2(i) (4z^3 - k^2)/3 = (k - 2x)^2", sp.expand((4 * (k**2 - 3 * k * x + 3 * x**2) - k**2) / 3 - (k - 2 * x) ** 2) == 0)
zs = [z for z in range(1, 50) if 100 <= z**3 < 400]
check("Q2(i) k = 20: z in {5,6,7}; values 100/3, 464/3 (not 88), 324",
      zs == [5, 6, 7] and [Fr(4 * z**3 - 400, 3) for z in zs] == [Fr(100, 3), Fr(464, 3), 324])
check("Q2(i) 20 = (1/7)^3 + (19/7)^3", Fr(1, 7) ** 3 + Fr(19, 7) ** 3 == 20)
zs = [z for z in range(1, 50) if 19 < z**3 <= 76]
check("Q2(ii) k = 19: z in {3,4}; z(76-z^3)/3 = 49, 16", zs == [3, 4] and [z * (76 - z**3) // 3 for z in zs] == [49, 16])
check("Q2(ii) 19 = (1/3)^3+(8/3)^3 = (3/2)^3+(5/2)^3",
      Fr(1, 3) ** 3 + Fr(8, 3) ** 3 == 19 and Fr(3, 2) ** 3 + Fr(5, 2) ** 3 == 19)
found = [(a, b, z) for z in (3, 4) for a in range(1, z**2) for b in range(a + 1, z**2) if a + b == z * z and a**3 + b**3 == 19 * z**3]
check("Q2(ii) exhaustive search with x+y = z^2 gives (1,8,3) and (6,10,4)", found == [(1, 8, 3), (6, 10, 4)])

# ---------------------------------------------------------------- Q3
check("Q3(a) derivative of sin x - x cos x is x sin x", sp.simplify(sp.diff(sp.sin(x) - x * sp.cos(x), x) - x * sp.sin(x)) == 0)
check("Q3(c) derivative of x/sin x", sp.simplify(sp.diff(x / sp.sin(x), x) - (sp.sin(x) - x * sp.cos(x)) / sp.sin(x) ** 2) == 0)
check("Q3(ii) derivative of tan x / x = (2x - sin 2x)/(2x^2 cos^2 x)",
      all(abs((sp.diff(sp.tan(x) / x, x) - (2 * x - sp.sin(2 * x)) / (2 * x**2 * sp.cos(x) ** 2)).subs(x, v).evalf()) < 1e-10
          for v in (0.2, 0.7, 1.3)))
g01 = np.linspace(1e-4, 1 - 1e-6, 5000)
check("Q3 inequalities arcsin x >= x and arcsin x / x >= x/sin x on (0,1)",
      np.all(np.arcsin(g01) >= g01) and np.all(np.arcsin(g01) / g01 >= g01 / np.sin(g01)))
gp = np.linspace(1e-3, math.pi / 2 - 1e-3, 5000)
check("Q3 tan x arctan x >= x^2 and sin x >= x cos x on (0, pi/2)",
      np.all(np.tan(gp) * np.arctan(gp) >= gp**2) and np.all(np.sin(gp) - gp * np.cos(gp) >= 0))

# ---------------------------------------------------------------- Q4
rad = math.radians
r = sign_changes(lambda d: math.cos(rad(d)) - math.sin(rad(4 * d)), 0.5, 179.5, 35800)
check("Q4(i) roots are 18, 30, 90, 150, 162 degrees", len(r) == 5 and np.allclose(r, [18, 30, 90, 150, 162]))
check("Q4(i) sin 18 = (sqrt5 - 1)/4 and 8s^3-4s+1 = (2s-1)(4s^2+2s-1)",
      abs(math.sin(rad(18)) - (math.sqrt(5) - 1) / 4) < 1e-15 and sp.expand((2 * x - 1) * (4 * x**2 + 2 * x - 1) - (8 * x**3 - 4 * x + 1)) == 0)
sols = sp.solve(16 * x**4 - 12 * x**2 + 1, x)
want = [(sp.sqrt(5) + 1) / 4, (sp.sqrt(5) - 1) / 4, -(sp.sqrt(5) + 1) / 4, -(sp.sqrt(5) - 1) / 4]
check("Q4(ii) the four roots are +-(sqrt5 +- 1)/4",
      sorted(float(s) for s in sols) == sorted(float(s) for s in want) or np.allclose(sorted(float(s) for s in sols), sorted(float(s) for s in want)))
f3 = lambda d: math.sin(rad(3 * d)) ** 2 + math.sin(rad(5 * d)) ** 2 - math.sin(rad(6 * d)) ** 2
r = sign_changes(f3, 0.05, 89.95, 89900)
check("Q4(iii) all acute solutions are 6, 42, 45, 66, 78 degrees", len(r) == 5 and np.allclose(r, [6, 42, 45, 66, 78]))

# ---------------------------------------------------------------- Q5
a1, b1, b2 = sp.symbols("a1 b1 b2", real=True)
A, B = sp.Matrix([a1, 0]), sp.Matrix([b1, b2])


def reflect(p, d):
    return 2 * (p.dot(d)) / d.dot(d) * d - p


C = reflect(B, A)
D = reflect(C, B)
lam = 2 * A.dot(B) / A.dot(A)
mu = 4 * A.dot(B) ** 2 / (A.dot(A) * B.dot(B)) - 1
check("Q5 c = lambda a - b", sp.simplify(C - (lam * A - B)) == sp.zeros(2, 1))
check("Q5 d = mu b - lambda a", sp.simplify(D - (mu * B - lam * A)) == sp.zeros(2, 1))
cross = lambda p, q: p[0] * q[1] - p[1] * q[0]
check("Q5 A, B, D collinear iff (lambda + 1 - mu) cross(a,b) = 0",
      sp.simplify(cross(B - A, D - A) - (lam + 1 - mu) * cross(A, B)) == 0)
ct = -math.sqrt(3 / 8)
An = sp.Matrix([1, 0]).evalf() * math.sqrt(6)
Bn = sp.Matrix([ct, math.sqrt(1 - ct * ct)])
lamv = float(2 * An.dot(Bn) / An.dot(An))
Dn = reflect(reflect(Bn, An), Bn)
check("Q5 |a| = sqrt6 |b|, cos = -sqrt(3/8): lambda = -1/2 and D is the mid-point of AB",
      abs(lamv + 0.5) < 1e-12 and max(abs(float(v)) for v in (Dn - (An + Bn) / 2)) < 1e-12)

# ---------------------------------------------------------------- Q6
F = sp.Function("f")(x)
for nv in (1, 2, 5):
    I = sp.diff(F, x) * F ** (nv + 1) / (nv + 1) - k * F ** (nv + 3) / ((nv + 1) * (nv + 3))
    d = sp.diff(I, x).subs(sp.diff(F, x, 2), k * F * sp.diff(F, x))
    check(f"Q6 general antiderivative, n = {nv}", sp.simplify(d - sp.diff(F, x) ** 2 * F**nv) == 0)


def deriv_ok(anti, integrand):
    return all(abs(mp.diff(anti, v) - integrand(v)) < 1e-12 * (1 + abs(integrand(v))) for v in (0.1, 0.5, 0.9, 1.2))


sec = lambda v: 1 / mp.cos(v)
check("Q6(i) integral of sin^4/cos^8",
      deriv_ok(lambda v: sec(v) ** 2 * mp.tan(v) ** 5 / 5 - 2 * mp.tan(v) ** 7 / 35, lambda v: mp.sin(v) ** 4 / mp.cos(v) ** 8))
h = lambda v: sec(v) + mp.tan(v)
check("Q6(ii) integral of sec^2 (sec + tan)^6",
      deriv_ok(lambda v: sec(v) * h(v) ** 6 / 5 - h(v) ** 7 / 35, lambda v: sec(v) ** 2 * h(v) ** 6))


# ---------------------------------------------------------------- Q7  (exact arithmetic in Z[sqrt2]: p + q sqrt2)
def mul(p, q):
    return (p[0] * q[0] + 2 * p[1] * q[1], p[0] * q[1] + p[1] * q[0])


def powers(base, m):
    out = [(1, 0)]
    for _ in range(m):
        out.append(mul(out[-1], base))
    return out


L, M = powers((1, 1), 120), powers((1, -1), 120)
a_ = [L[i][0] + M[i][0] for i in range(121)]
b_ = [L[i][1] - M[i][1] for i in range(121)]  # b_n = b_[n] * sqrt2
ok1 = ok2 = ok3 = True
for nv in range(41):
    ok1 &= sum(b_[: nv + 1]) * 2 == a_[nv + 1] - 2  # sum b_r = -sqrt2 + a_{n+1}/sqrt2, times sqrt2
    ok1 &= sum(a_[: nv + 1]) == b_[nv + 1]  # sum a_r = b_{n+1}/sqrt2
    double = sum(sum(a_[: m + 1]) for m in range(2 * nv + 1))
    half_b2 = b_[nv + 1] ** 2  # (1/2) b_{n+1}^2 = b_[n+1]^2
    ok2 &= double == (half_b2 if nv % 2 else half_b2 - 2)
    ok2 &= nv % 2 == 1 or 2 * double == a_[nv + 1] ** 2
    diff = sum(a_[: nv + 1]) ** 2 - sum(a_[2 * r + 1] for r in range(nv + 1))
    ok3 &= diff == (0 if nv % 2 else 2)
check("Q7(i) both sums, n = 0..40", ok1)
check("Q7(ii) double sum for both parities (and a_{n+1}^2/2 for even n)", ok2)
check("Q7(iii) difference is 2 (n even), 0 (n odd)", ok3)

# ---------------------------------------------------------------- Q8
X, Y = sp.cos(t) + t * sp.sin(t), sp.sin(t) - t * sp.cos(t)
check("Q8 dx/dt = t cos t; |B - C| = t", sp.simplify(sp.diff(X, t) - t * sp.cos(t)) == 0
      and sp.simplify((X - sp.cos(t)) ** 2 + (Y - sp.sin(t)) ** 2 - t**2) == 0)
integrand = sp.lambdify(t, Y * sp.diff(X, t), "mpmath")
A_up = mp.quad(integrand, [mp.pi, mp.pi / 2])
A_low = mp.quad(integrand, [0, mp.pi / 2])
check("Q8 area under upper part = 7pi^3/48 + 3pi/4", abs(A_up - (7 * mp.pi**3 / 48 + 3 * mp.pi / 4)) < 1e-20)
check("Q8 area under lower arc = pi/4 - pi^3/48 (positive)", abs(A_low - (mp.pi / 4 - mp.pi**3 / 48)) < 1e-20 and A_low > 0)
check("Q8 swept area = pi^3/6", abs(A_up - A_low - mp.pi / 2 - mp.pi**3 / 6) < 1e-20)
check("Q8 the scheme's printed sum (adding the lower area) would not give pi^3/6",
      abs(A_up + A_low - mp.pi / 2 - (mp.pi**3 / 8 + mp.pi / 2)) < 1e-20)

# ---------------------------------------------------------------- Q9
e, f, va, vb, wa, wb = sp.symbols("e f va vb wa wb")
s1 = sp.solve([2 * va + vb - 3 * u, vb - va - 3 * e * u], [va, vb])
check("Q9 v_A = u(1-e), v_B = u(1+2e)", sp.simplify(s1[va] - u * (1 - e)) == 0 and sp.simplify(s1[vb] - u * (1 + 2 * e)) == 0)
s2 = sp.solve([f * s1[vb] - 2 * s1[va] - (2 * wa - wb), wa + wb - e * (s1[va] + f * s1[vb])], [wa, wb])
wbf = sp.Rational(1, 3) * u * (2 * (1 - e**2) - f * (1 - 4 * e**2))
check("Q9 w_B as stated", sp.simplify(s2[wb] - wbf) == 0)
fw = sp.lambdify((e, f), wbf.subs(u, 1))
E_, F_ = np.meshgrid(np.linspace(1e-3, 1, 1000), np.linspace(1e-3, 1, 1000))
check("Q9 w_B > 0 for all 0 < e, f <= 1", np.all(fw(E_, F_) > 0))

# ---------------------------------------------------------------- Q10
ok = True
for uv, th, gv in [(10, 0.4, 9.8), (7, math.atan(2), 9.81), (25, 1.3, 1.6)]:
    H = uv**2 * math.sin(th) ** 2 / (2 * gv)
    vy = uv * math.sin(th)
    t1 = min(np.roots([gv / 2, -vy, H / 2]).real)
    ok &= abs(t1 - (math.sqrt(2) - 1) * math.sqrt(H / gv)) < 1e-10
    w = (vy - gv * t1) / 2  # equal masses share the vertical momentum
    t2 = 2 * w / gv
    D = uv * math.cos(th) * (t1 + t2)
    ok &= abs(D - uv**2 * math.sin(th) * math.cos(th) / gv) < 1e-9
    if abs(th - math.atan(2)) < 1e-12:
        ok &= abs(D - H) < 1e-9
check("Q10 time to tauten, D = u^2 sin cos / g, and D = H when tan = 2 (simulated stages)", ok)

# ---------------------------------------------------------------- Q11
th, ph = math.atan(math.sqrt(2)), math.atan(math.sqrt(2) / 4)


def unit(angle_from_j, from_vertical, side):
    h_ = math.sin(from_vertical)
    return np.array([side * h_ * math.sin(angle_from_j), h_ * math.cos(angle_from_j), math.cos(from_vertical)])


eA = unit(0.0, math.pi / 6, 1)
eB = unit(math.pi / 2 + th, math.pi / 2 - th, -1)
eC = unit(math.pi / 2 + ph, math.pi / 3, 1)
check("Q11(i) unit vector PB", np.allclose(eB, [-1 / 3, -math.sqrt(2) / 3, math.sqrt(2 / 3)]))
check("Q11(ii) unit vector PC", np.allclose(eC, 0.5 * np.array([2 * math.sqrt(2 / 3), -1 / math.sqrt(3), 1])))
T, U, V = np.linalg.solve(np.column_stack([eA, eB, eC]), [0, 0, 1])
check("Q11(iii) T = W/sqrt3, U = sqrt6 W/5, V = W/5", np.allclose([T, U, V], [1 / math.sqrt(3), math.sqrt(6) / 5, 0.2]))

# ---------------------------------------------------------------- Q12
p = sp.symbols("p")
w = sp.symbols("w")
wsol = sp.solve(p * (1 - p**2) + (1 - p) ** 2 * w - w, w)[0]
check("Q12 w = (1-p^2)/(2-p)", sp.simplify(wsol - (1 - p**2) / (2 - p)) == 0)
pv = Fr(2, 3)
tot = Fr(0)
for seq in itertools.product("XY", repeat=3):
    pr = pv if seq[0] == "X" else 1 - pv
    for i in (1, 2):
        pr *= pv if seq[i] == seq[i - 1] else 1 - pv
    s = "".join(seq)
    if "YY" in s and not s.startswith("XX"):
        tot += pr
check("Q12 tree at p = 2/3: P(Y wins) = 5/12", tot / (1 - (1 - pv) ** 2) == Fr(5, 12))
check("Q12 w - 1/2 = p(1-2p)/(2(2-p))", sp.simplify((1 - p**2) / (2 - p) - sp.Rational(1, 2) - p * (1 - 2 * p) / (2 * (2 - p))) == 0)
dw = sp.diff((1 - p**2) / (2 - p), p)
check("Q12 dw/dp = (p^2-4p+1)/(2-p)^2, turning at 2 - sqrt3",
      sp.simplify(dw - (p**2 - 4 * p + 1) / (2 - p) ** 2) == 0 and dw.subs(p, 0.1) > 0 and dw.subs(p, 0.5) < 0)
check("Q12(ii) k = 7/5 makes the game fair", Fr(7, 12) * 1 == Fr(5, 12) * Fr(7, 5))
N = 200000
won = 0
for _ in range(N):
    while True:
        a_pt = rng.random() < 2 / 3  # True: X wins the point
        b_pt = a_pt if rng.random() < 2 / 3 else not a_pt
        if a_pt == b_pt:
            break
        c_pt = b_pt if rng.random() < 2 / 3 else not b_pt
        if b_pt == c_pt:
            a_pt = c_pt
            break
    won += not a_pt
check("Q12 simulation at p = 2/3", abs(won / N - 5 / 12) < 0.005)

# ---------------------------------------------------------------- Q13
ex = [sp.integrate(2 * x ** (m + 1), (x, 0, 1)) for m in (1, 2, 3)]
mu_, var_ = ex[0], ex[1] - ex[0] ** 2
gam = (ex[2] - 3 * mu_ * var_ - mu_**3) / var_ ** sp.Rational(3, 2)
central = sp.integrate((x - mu_) ** 3 * 2 * x, (x, 0, 1)) / var_ ** sp.Rational(3, 2)
check("Q13(i) mu = 2/3, var = 1/18, E X^3 = 2/5", (mu_, var_, ex[2]) == (sp.Rational(2, 3), sp.Rational(1, 18), sp.Rational(2, 5)))
check("Q13(i) gamma = -2 sqrt2 / 5", sp.simplify(gam + 2 * sp.sqrt(2) / 5) == 0 and sp.simplify(central - gam) == 0)
Fi = lambda q: sp.sqrt(q)
Dv = (Fi(sp.Rational(9, 10)) - 2 * Fi(sp.Rational(1, 2)) + Fi(sp.Rational(1, 10))) / (Fi(sp.Rational(9, 10)) - Fi(sp.Rational(1, 10)))
check("Q13(ii) D = 2 - sqrt5", abs(sp.N(Dv - (2 - sp.sqrt(5)), 30)) < 1e-25)
P_ = 3 * (mu_ - 1 / sp.sqrt(2)) / sp.sqrt(var_)
check("Q13(ii) P = 6 sqrt2 - 9", abs(sp.N(P_ - (6 * sp.sqrt(2) - 9), 30)) < 1e-25)
check("Q13(ii) D > P > gamma; 2048 > 2025", sp.N(Dv) > sp.N(P_) > sp.N(gam) and 2048 > 2025)

print(f"\n{COUNT} checks, {len(FAILS)} failures")
sys.exit(1 if FAILS else 0)
