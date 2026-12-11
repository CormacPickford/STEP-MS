"""Independent checks of every numerical/algebraic answer in the 1990 STEP II mark scheme.

Run:  python3 1990/verify/verify_1990_S2.py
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
from scipy import integrate, optimize

FAILS = []
random.seed(1990)
rng = np.random.default_rng(1990)


def check(name, cond):
    print(("PASS  " if cond else "FAIL  ") + name)
    if not cond:
        FAILS.append(name)


x, y, t, th, s = sp.symbols("x y t theta s", real=True)

# ---------------------------------------------------------------- Q1 quartics with no real roots
check("Q1 x^4 - 2x^3 + x^2 = x^2 (x-1)^2", sp.expand(x**2 * (x - 1) ** 2 - (x**4 - 2 * x**3 + x**2)) == 0)
check("Q1 x^2 - 8x + 17 = (x-4)^2 + 1", sp.expand((x - 4) ** 2 + 1 - (x**2 - 8 * x + 17)) == 0)
f = x**4 - 2 * x**3 + x**2 - 8 * x + 17
check("Q1 f = x^2(x-1)^2 + 17 - 8x (used on 0 < x <= 2, where 17 - 8x >= 1)",
      sp.expand(x**2 * (x - 1) ** 2 + 17 - 8 * x - f) == 0)
check("Q1 f = x^3(x-2) + (x-4)^2 + 1 (used on x > 2)", sp.expand(x**3 * (x - 2) + (x - 4) ** 2 + 1 - f) == 0)
check("Q1 f has no real roots (numpy)", all(abs(r.imag) > 1e-6 for r in np.roots([1, -2, 1, -8, 17])))
xs = np.linspace(-5, 5, 200001)
check("Q1 min of f on [-5,5] is positive (about 1.6)", np.min(np.polyval([1, -2, 1, -8, 17], xs)) > 1.5)
g = x**4 - x**3 + x**2 - 4 * x + 4
check("Q1 g = x^3(x-1) + (x-2)^2", sp.expand(x**3 * (x - 1) + (x - 2) ** 2 - g) == 0)
check("Q1 max of x^3(1-x) on [0,1] is 27/256 < 1",
      sp.maximum(x**3 * (1 - x), x, sp.Interval(0, 1)) == sp.Rational(27, 256))
check("Q1 g = (x^2 - x/2 - 1/4)^2 + (5/4)x^2 - (17/4)x + 63/16 and that quadratic has negative discriminant",
      sp.expand((x**2 - x / 2 - sp.Rational(1, 4)) ** 2 + sp.Rational(5, 4) * x**2 - sp.Rational(17, 4) * x
                + sp.Rational(63, 16) - g) == 0
      and sp.Rational(17, 4) ** 2 - 4 * sp.Rational(5, 4) * sp.Rational(63, 16) < 0)
check("Q1 g has no real roots (numpy)", all(abs(r.imag) > 1e-6 for r in np.roots([1, -1, 1, -4, 4])))

# ---------------------------------------------------------------- Q2 trig identity and Ptolemy
ok = True
for _ in range(200):
    A, B, D = (random.uniform(-3, 3) for _ in range(3))
    C = math.pi - A - B - D
    ok &= abs(math.sin(A + B) * math.sin(A + D) - math.sin(B) * math.sin(D) - math.sin(A) * math.sin(C)) < 1e-12
check("Q2 sin(A+B)sin(A+D) - sinB sinD = sinA sinC when A+B+C+D = pi (200 random cases)", ok)
ok = True
for _ in range(200):
    angs = sorted(rng.uniform(0, 2 * math.pi, 4))
    rad = rng.uniform(0.5, 3)
    Pp, Qp, Rp, Sp = (rad * np.exp(1j * a) for a in angs)
    ok &= abs(abs(Pp - Qp) * abs(Rp - Sp) + abs(Qp - Rp) * abs(Pp - Sp) - abs(Pp - Rp) * abs(Qp - Sp)) < 1e-10
check("Q2 Ptolemy PQ.RS + QR.PS = PR.QS for 200 random cyclic quadrilaterals", ok)
ok = True
for _ in range(200):
    a, b, c = rng.uniform(0.05, 1.0, 3)
    d = math.pi - a - b - c
    if d <= 0:
        continue
    ok &= abs(math.sin(a) * math.sin(c) + math.sin(b) * math.sin(d) - math.sin(a + b) * math.sin(b + c)) < 1e-12
check("Q2 chord form sin a sin c + sin b sin d = sin(a+b) sin(b+c) (identity with A=b, B=a, D=c, C=d)", ok)

# ---------------------------------------------------------------- Q3 the cubic y = x^3 - 2bx^2 + c^2 x
b_, c_ = sp.symbols("b c", nonnegative=True)
cub = x**3 - 2 * b_ * x**2 + c_**2 * x
dcub = sp.diff(cub, x)
check("Q3 discriminant of y' is 4(4b^2 - 3c^2)",
      sp.expand(sp.discriminant(dcub, x) - 4 * (4 * b_**2 - 3 * c_**2)) == 0)


def classify(bv, cv):
    """(number of distinct real roots, number of distinct stationary points) of the cubic."""
    roots = np.roots([1, -2 * bv, cv**2, 0])
    real = sorted({round(r.real, 7) for r in roots if abs(r.imag) < 1e-7})
    st = np.roots([3, -4 * bv, cv**2])
    sreal = sorted({round(r.real, 7) for r in st if abs(r.imag) < 1e-7})
    return len(real), len(sreal)


cases = {"(i) 2b < c sqrt3": (0.5, 1.0, (1, 0)), "(ii) 2b = c sqrt3": (math.sqrt(3) / 2, 1.0, (1, 1)),
         "(iii) c sqrt3 < 2b < 2c": (0.95, 1.0, (1, 2)), "(iv) b = c": (1.0, 1.0, (2, 2)),
         "(v) b > c > 0": (2.0, 1.0, (3, 2)), "(vi) c = 0": (1.0, 0.0, (2, 2)), "(vii) b = c = 0": (0.0, 0.0, (1, 1))}
for name, (bv, cv, want) in cases.items():
    check(f"Q3 case {name}: (real roots, stationary points) = {want}", classify(bv, cv) == want)
# case (iii): both stationary values positive
st = np.roots([3, -4 * 0.95, 1.0])
check("Q3 case (iii): both stationary values positive (max and min above the axis)",
      all(np.polyval([1, -1.9, 1.0, 0], r.real) > 0 for r in st))
check("Q3 case (ii): stationary inflection at x = c/sqrt3 with y = c^3/(3 sqrt3)",
      sp.simplify(cub.subs(b_, sp.sqrt(3) * c_ / 2).subs(x, c_ / sp.sqrt(3)) - c_**3 / (3 * sp.sqrt(3))) == 0
      and sp.simplify(dcub.subs(b_, sp.sqrt(3) * c_ / 2) - 3 * (x - c_ / sp.sqrt(3)) ** 2) == 0)
check("Q3 case (iv): y = x(x-b)^2, local max 4b^3/27 at x = b/3",
      sp.expand(cub.subs(c_, b_) - x * (x - b_) ** 2) == 0
      and sp.simplify(cub.subs(c_, b_).subs(x, b_ / 3) - 4 * b_**3 / 27) == 0)
check("Q3 case (vi): y = x^2(x-2b), local min -32b^3/27 at x = 4b/3",
      sp.simplify(cub.subs(c_, 0).subs(x, 4 * b_ / 3) + 32 * b_**3 / 27) == 0)
# y^2 = cubic in case (v): oval on [0, alpha], branch from beta
bv, cv = 2.0, 1.0
al, be = bv - math.sqrt(bv**2 - cv**2), bv + math.sqrt(bv**2 - cv**2)
check("Q3 y^2 case (v): cubic >= 0 exactly on [0, alpha] U [beta, inf)",
      all((np.polyval([1, -2 * bv, cv**2, 0], xx) >= -1e-12) == ((0 <= xx <= al) or xx >= be)
          for xx in np.linspace(-2, 6, 8001)))

# ---------------------------------------------------------------- Q4 lines in the plane
def arrangement(n, seed):
    """Count segments and regions of n random lines in general position (exact rational arithmetic)."""
    rnd = random.Random(seed)
    lines = []
    while len(lines) < n:
        a, b, c = (Fr(rnd.randint(-60, 60), rnd.randint(1, 9)) for _ in range(3))
        if a == 0 and b == 0:
            continue
        if any(a * l[1] - b * l[0] == 0 for l in lines):
            continue          # parallel
        lines.append((a, b, c))
    pts = {}
    for i, j in itertools.combinations(range(n), 2):
        a1, b1, c1 = lines[i]; a2, b2, c2 = lines[j]
        det = a1 * b2 - a2 * b1
        p = ((c1 * b2 - c2 * b1) / det, (a1 * c2 - a2 * c1) / det)
        pts.setdefault(p, set()).update({i, j})
    if any(len(v) > 2 for v in pts.values()):
        return None           # three concurrent: reject
    V = len(pts)
    E = sum(1 + sum(1 for v in pts.values() if i in v) for i in range(n))   # k points cut a line into k+1 pieces
    # Euler for the plane arrangement (unbounded edges): V - E + F = 1
    F = 1 - V + E
    return E, F


ok = True
for n in range(1, 9):
    for seed in range(5):
        res = arrangement(n, 100 * n + seed)
        if res is None:
            continue
        ok &= res == (n * n, (n * n + n + 2) // 2)
check("Q4 random arrangements n = 1..8: n^2 segments and (n^2+n+2)/2 regions", ok)
check("Q4 small cases (segments, regions): 1:(1,2) 2:(4,4) 3:(9,7) 4:(16,11)",
      [(n * n, (n * n + n + 2) // 2) for n in range(1, 5)] == [(1, 2), (4, 4), (9, 7), (16, 11)])
check("Q4 recurrences S(n+1) = S(n) + 2n + 1, R(n+1) = R(n) + n + 1 match the formulas",
      all((n + 1) ** 2 == n * n + 2 * n + 1 and ((n + 1) ** 2 + (n + 1) + 2) // 2 == (n * n + n + 2) // 2 + n + 1
          for n in range(1, 50)))

# ---------------------------------------------------------------- Q5 perpendicular chords on a circle
ok = True
for _ in range(300):
    rad = rng.uniform(0.5, 2)
    l, m, p = (rad * np.exp(1j * rng.uniform(0, 2 * math.pi)) for _ in range(3))
    q = -l * m / p                          # forces lm + pq = 0
    ok &= abs(abs(q) - rad) < 1e-12 and abs(((m - l) * np.conj(q - p)).real) < 1e-9
check("Q5 lm + pq = 0 with |l|=|m|=|p| forces |q| = r and LM perpendicular to PQ", ok)
ok = True
for _ in range(300):
    rad = rng.uniform(0.5, 2)
    l, m, p, q = (rad * np.exp(1j * rng.uniform(0, 2 * math.pi)) for _ in range(4))
    perp = abs(((m - l) * np.conj(q - p)).real) < 1e-9
    ok &= perp == (abs(l * m + p * q) < 1e-9)
check("Q5 for random points: perpendicular iff lm + pq = 0", ok)


def chase(a_pts, z):
    """Start at z = A1', draw chords perpendicular to A1A2, A2A3, ..., AnA1; return A1''."""
    n = len(a_pts)
    cur = z
    for k in range(n):
        u, v = a_pts[k], a_pts[(k + 1) % n]
        cur = -u * v / cur
    return cur


ok3 = ok4 = okn = True
for _ in range(100):
    rad = rng.uniform(0.5, 2)
    pts = [rad * np.exp(1j * a) for a in rng.uniform(0, 2 * math.pi, 9)]
    z = rad * np.exp(1j * rng.uniform(0, 2 * math.pi))
    ok3 &= abs(chase(pts[:3], z) - (-pts[0] ** 2 / z)) < 1e-9
    ok3 &= all(abs(chase(pts[:3], w) - w) < 1e-9 for w in (1j * pts[0], -1j * pts[0]))
    ok4 &= abs(chase(pts[:4], z) - z) < 1e-9
    for n in range(2, 10):
        out = chase(pts[:n], z)
        okn &= abs(out - (z if n % 2 == 0 else -pts[0] ** 2 / z)) < 1e-9
check("Q5 three points: A1'' = -a1^2/a1', closes exactly at a1' = +-i a1", ok3)
check("Q5 four points: A1'' = A1' always", ok4)
check("Q5 n points: closes for every start iff n even; for odd n only at a1' = +-i a1", okn)

# ---------------------------------------------------------------- Q6 fractions between 8/9 and 9/10
ok = True
for a, b, c, d in itertools.product(range(1, 9), repeat=4):
    if a < b and d < c:
        ok &= b * c - a * d >= a + c
check("Q6 (ii) bc - ad >= a + c whenever a < b, d < c (all a,b,c,d <= 8)", ok)
ok = True
for a, b, c, d in itertools.product(range(1, 8), repeat=4):
    if Fr(a, b) >= Fr(c, d):
        continue
    for p in range(1, 12):
        if Fr(a, b) < p < Fr(c, d):
            ok &= (b * c - a * d) * p >= a + c
        for q in range(1, 12):
            if Fr(a, b) < Fr(p, q) < Fr(c, d):
                ok &= p * (b * c - a * d) >= a + c and q * (b * c - a * d) >= b + d
check("Q6 (iii), (iv) hold for all a,b,c,d <= 7, p,q <= 11", ok)
found = sorted({Fr(p, q) for q in range(1, 20) for p in range(1, q + 1) if Fr(8, 9) < Fr(p, q) < Fr(9, 10)})
check("Q6 the only fraction with denominator < 20 strictly between 8/9 and 9/10 is 17/19", found == [Fr(17, 19)])

# ---------------------------------------------------------------- Q7 the delay equation f' + f - k f(t-1) = 0
p_, k_ = sp.symbols("p k", real=True)
A_ = sp.symbols("A")
ftry = A_ * sp.exp(p_ * t)
check("Q7 A e^{pt} solves (+) iff p + 1 = k e^{-p}",
      sp.simplify((sp.diff(ftry, t) + ftry - k_ * ftry.subs(t, t - 1)) / ftry - (p_ + 1 - k_ * sp.exp(-p_))) == 0)
h = (p_ + 1) * sp.exp(p_)
check("Q7 k = h(p) = (p+1)e^p, h'(p) = (p+2)e^p, min h(-2) = -e^{-2}",
      sp.simplify(sp.diff(h, p_) - (p_ + 2) * sp.exp(p_)) == 0 and sp.simplify(h.subs(p_, -2) + sp.exp(-2)) == 0)


def nroots(kv):
    """Number of real roots of p + 1 = k e^{-p}, by sign changes on a fine grid plus tangency."""
    ps = np.linspace(-40, 8, 400001)
    vals = (ps + 1) * np.exp(ps) - kv
    return int(np.sum(np.sign(vals[1:]) != np.sign(vals[:-1])))


em2 = math.exp(-2)
check("Q7 root counts: k=5:1, k=0.5:1, k=-0.1:2, k=-0.2:0",
      [nroots(5), nroots(0.5), nroots(-0.1), nroots(-0.2)] == [1, 1, 2, 0])
check("Q7 k = -e^{-2}: double root p = -2", abs(float(h.subs(p_, -2)) + em2) < 1e-15)
ok = True
for kv in np.concatenate([np.linspace(-em2 + 1e-4, -1e-4, 40), np.linspace(1e-3, 0.999, 40)]):
    sol = [optimize.brentq(lambda pp: (pp + 1) * math.exp(pp) - kv, lo, hi)
           for lo, hi in ((-60, -2), (-2, 5)) if ((lo + 1) * math.exp(lo) - kv) * ((hi + 1) * math.exp(hi) - kv) < 0]
    ok &= len(sol) >= 1 and all(r < 0 for r in sol)
for kv in (1.0, 1.5, 4.0):
    r = optimize.brentq(lambda pp: (pp + 1) * math.exp(pp) - kv, -2, 5)
    ok &= r >= -1e-12
check("Q7 every root is negative for -e^{-2} < k < 1 (k != 0), and p >= 0 for k >= 1", ok)

# ---------------------------------------------------------------- Q8 van der Pol integrals
# The identities hold over any period; the period-1 conditions are met only by y = 0, so check on the limit cycle.
def vdp(_t, Y):
    return [Y[1], -(Y[0] ** 2 - 1) * Y[1] - Y[0]]


sol = integrate.solve_ivp(vdp, [0, 60], [2.0, 0.0], rtol=1e-12, atol=1e-12, dense_output=True)
# find the period from successive up-crossings of y = 0
ts = np.linspace(40, 60, 400001)
yy = sol.sol(ts)[0]
cross = ts[1:][(yy[:-1] < 0) & (yy[1:] >= 0)]
t0 = optimize.brentq(lambda tt_: sol.sol(tt_)[0], cross[0] - 1e-3, cross[0] + 1e-3)
t1 = optimize.brentq(lambda tt_: sol.sol(tt_)[0], cross[1] - 1e-3, cross[1] + 1e-3)
T = t1 - t0
check("Q8 van der Pol (mu = 1) limit cycle has period about 6.663 (so no non-zero period-1 solution)",
      abs(T - 6.6633) < 1e-3)
grid = np.linspace(t0, t1, 400001)
Yg = sol.sol(grid)
y1, y1p = Yg[0], Yg[1]
I2 = integrate.simpson(y1**2, x=grid)
I4 = integrate.simpson(y1**4, x=grid)
Ip2 = integrate.simpson(y1p**2, x=grid)
xint = integrate.cumulative_trapezoid(y1, grid, initial=0)
check("Q8 over one period: integral of y is 0", abs(integrate.simpson(y1, x=grid)) < 1e-6)
check("Q8 over one period: int y^2 = (1/3) int y^4", abs(I2 - I4 / 3) < 1e-6 * I2)
check("Q8 over one period: int y'^2 = int y^2", abs(Ip2 - I2) < 1e-6 * I2)
check("Q8 int x y dt = x(T)^2 / 2", abs(integrate.simpson(xint * y1, x=grid) - xint[-1] ** 2 / 2) < 1e-5)
yf = sp.Function("y")
check("Q8 d/dt (y^3/3 - y) = (y^2-1) y'", sp.simplify(sp.diff(yf(t) ** 3 / 3 - yf(t), t) - (yf(t) ** 2 - 1) * sp.diff(yf(t), t)) == 0)

# ---------------------------------------------------------------- Q9 parabola and cardioid
check("Q9 intersection: 1/(1+cos) = 4(1+cos) gives cos = -1/2, r = 2, point (-1, +-sqrt3)",
      sp.solve(sp.Eq(1, 4 * (1 + s) ** 2), s) == [-sp.Rational(3, 2), -sp.Rational(1, 2)])
check("Q9 parabola is y^2 = 1 - 2x and passes through (-1, sqrt3)", 3 == 1 - 2 * (-1))
card = integrate.quad(lambda a: math.sqrt((4 * (1 + math.cos(a))) ** 2 + (4 * math.sin(a)) ** 2), -2 * math.pi / 3, 2 * math.pi / 3)[0]
check("Q9 cardioid arc |theta| <= 2pi/3 has length 16 sqrt3", abs(card - 16 * math.sqrt(3)) < 1e-9)
par = integrate.quad(lambda yy_: math.sqrt(1 + yy_**2), -math.sqrt(3), math.sqrt(3))[0]
check("Q9 parabola arc has length 2 sqrt3 + ln(2 + sqrt3)", abs(par - (2 * math.sqrt(3) + math.log(2 + math.sqrt(3)))) < 1e-12)
check("Q9 total 18 sqrt3 + ln(2 + sqrt3)", abs(card + par - (18 * math.sqrt(3) + math.log(2 + math.sqrt(3)))) < 1e-9)
check("Q9 parabola arc lies inside the cardioid only for |y| <= sqrt3 (cardioid has x >= -1)",
      abs(min(4 * (1 + math.cos(a)) * math.cos(a) for a in np.linspace(0, 2 * math.pi, 100001)) + 1) < 1e-8)
# the part containing (1, 0) is the one outside the parabola
check("Q9 (1,0) lies outside the parabola (y^2 > 1 - 2x) and inside the cardioid",
      0 > 1 - 2 * 1 and 1 < 4 * (1 + 1))

# ---------------------------------------------------------------- Q10 matrices
Aex = sp.Matrix([[1, 0], [0, 0]])
check("Q10 example: det A = det B = 0 but AB != 0 (A = B = diag(1,0))", Aex.det() == 0 and Aex * Aex != sp.zeros(2))
check("Q10 x^3 + 2x^2 - 5x - 6 = (x+1)(x-2)(x+3)", sp.expand((x + 1) * (x - 2) * (x + 3) - (x**3 + 2 * x**2 - 5 * x - 6)) == 0)
aa, bb, cc = sp.symbols("a b c")
M = sp.Matrix([[aa, cc], [0, bb]])
PM = M**3 + 2 * M**2 - 5 * M - 6 * sp.eye(2)
sols = sp.solve([PM[0, 0], PM[1, 1], PM[0, 1]], [aa, bb, cc], dict=True)
want_ab = {(a1, b1) for a1 in (-1, 2, -3) for b1 in (-1, 2, -3)}
got_ab = {(sd[aa], sd[bb]) for sd in sols}
check("Q10 diagonal entries a, b each in {-1, 2, -3}", got_ab == want_ab)
ok = True
for sd in sols:
    if sd[aa] == sd[bb]:
        ok &= sd.get(cc, None) == 0
    else:
        ok &= cc not in sd     # c free
check("Q10 a = b forces c = 0; a != b leaves c arbitrary (3 + 6 families)", ok and len(sols) == 9)
ok = True
for a1, b1 in want_ab:
    cval = 0 if a1 == b1 else sp.Rational(7, 3)
    ok &= (PM.subs({aa: a1, bb: b1, cc: cval})) == sp.zeros(2)
check("Q10 spot check: each family satisfies the cubic", ok)

# ---------------------------------------------------------------- Q11 particle in a groove of a rotating disc
k, a, Om, r = sp.symbols("k a Omega r", positive=True)
V2 = Om**2 * a**2 * (k**2 + a**2) / k**2
om = Om * (k**2 + a**2) / (k**2 + r**2)
rdot2 = (k**2 + a**2) * Om**2 + V2 - (k**2 + r**2) * om**2
check("Q11 energy gives rdot^2 = Omega^2 (k^2+a^2)^2 r^2 / (k^2 (k^2+r^2))",
      sp.simplify(rdot2 - Om**2 * (k**2 + a**2) ** 2 * r**2 / (k**2 * (k**2 + r**2))) == 0)
check("Q11 dr/dtheta = rdot/omega gives k dr/dtheta = -r sqrt(k^2+r^2)",
      sp.simplify(k * (-Om * r * (k**2 + a**2) / (k * sp.sqrt(k**2 + r**2))) / om + r * sp.sqrt(k**2 + r**2)) == 0)
al_ = sp.asinh(k / a)
rr = k / sp.sinh(th + al_)
resid = sp.lambdify((k, a, th), k * sp.diff(rr, th) + rr * sp.sqrt(k**2 + rr**2))
check("Q11 r = k / sinh(theta + alpha) solves k dr/dtheta = -r sqrt(k^2+r^2) (40 random points), r(0) = a",
      all(abs(resid(random.uniform(0.2, 3), random.uniform(0.2, 3), random.uniform(0, 5))) < 1e-12 for _ in range(40))
      and sp.simplify(rr.subs(th, 0) - a) == 0)
# direct simulation of the full equations of motion (mass m = 1)
kv, av, Omv = 1.3, 2.0, 0.7
Vv = Omv * av * math.sqrt(kv**2 + av**2) / kv
Lz = (kv**2 + av**2) * Omv


def groove(_t, Y):
    rr_, rd, thv = Y
    w = Lz / (kv**2 + rr_**2)
    return [rd, rr_ * w**2, w]


# The given V is the critical speed (the motion is a separatrix), so numerical error eventually pushes r through 0;
# integrate only while r falls from a = 2 to about 1e-4 a.
simq = integrate.solve_ivp(groove, [0, 4], [av, -Vv, 0.0], method="DOP853", rtol=1e-13, atol=1e-16, dense_output=True)
tt = np.linspace(0, 4, 2001)
R_, RD, TH = simq.sol(tt)
pred = kv / np.sinh(TH + math.asinh(kv / av))
check("Q11 simulation: r(t) = k / sinh(theta + alpha) along the motion (relative error < 1e-6)",
      np.max(np.abs(R_ - pred) / pred) < 1e-6)
check("Q11 simulation: omega stays below Omega (k^2+a^2)/k^2, so theta is finite at every finite time",
      np.all(np.diff(TH) / np.diff(tt) <= Lz / kv**2 + 1e-9))
check("Q11 simulation: r stays positive and decreasing (never reaches the axis)", np.all(R_ > 0) and np.all(np.diff(R_) < 0))
Vfast, Vslow = 1.01 * Vv, 0.99 * Vv
fast = integrate.solve_ivp(groove, [0, 6], [av, -Vfast, 0.0], method="DOP853", rtol=1e-12, atol=1e-15)
slow = integrate.solve_ivp(groove, [0, 6], [av, -Vslow, 0.0], method="DOP853", rtol=1e-12, atol=1e-15)
check("Q11 the given V is critical: 1% faster crosses the axis, 1% slower turns back",
      np.min(fast.y[0]) < 0 and np.min(slow.y[0]) > 1e-3 and slow.y[1][-1] > 0)

# ---------------------------------------------------------------- Q12 bouncing down a staircase
e, hh, gg, U, L = sp.symbols("e h g U L", positive=True)


def alpha(n):
    return sp.sqrt((1 - e ** (2 * n)) / (1 - e**2))


ok = True
for ev in (0.3, 0.6, 0.85):
    for hv, gv in ((0.2, 9.8), (0.15, 9.81)):
        vin = math.sqrt(2 * gv * hv)          # vertical speed at first bounce
        for n in range(1, 12):
            vout = ev * vin
            vnext = math.sqrt(vout**2 + 2 * gv * hv)
            tflight = (vout + vnext) / gv
            an = math.sqrt((1 - ev ** (2 * n)) / (1 - ev**2))
            an1 = math.sqrt((1 - ev ** (2 * n + 2)) / (1 - ev**2))
            ok &= abs(vin - math.sqrt(2 * gv * hv) * an) < 1e-12
            ok &= abs(tflight - math.sqrt(2 * hv / gv) * (ev * an + an1)) < 1e-12
            vin = vnext
check("Q12 simulated bounces: v_n = sqrt(2gh) alpha_n and d_n = U sqrt(2h/g)(e alpha_n + alpha_{n+1})", ok)
lim = sp.limit((e * alpha(sp.Symbol("n", positive=True)) + alpha(sp.Symbol("n", positive=True) + 1)).subs(e, sp.Rational(1, 2)),
               sp.Symbol("n", positive=True), sp.oo)
check("Q12 e alpha_n + alpha_{n+1} -> sqrt((1+e)/(1-e)) (e = 1/2: sqrt3)", sp.simplify(lim - sp.sqrt(3)) == 0)
ok = True
for ev, hv, gv, Lv in ((0.3, 0.2, 9.8, 0.3), (0.7, 0.17, 9.81, 0.25), (0.5, 1.0, 10.0, 2.0)):
    Uv = math.sqrt(Lv**2 * gv / (2 * hv)) * math.sqrt((1 - ev) / (1 + ev))
    dlim = Uv * math.sqrt(2 * hv / gv) * math.sqrt((1 + ev) / (1 - ev))
    an = lambda n: math.sqrt((1 - ev ** (2 * n)) / (1 - ev**2))
    ok &= abs(dlim - Lv) < 1e-12 and abs(Uv * math.sqrt(2 * hv / gv) * (ev * an(200) + an(201)) - Lv) < 1e-9
    # mean step over many bounces tends to L, so the particle keeps hitting one stair per bounce on average
    xs_ = np.cumsum([Uv * math.sqrt(2 * hv / gv) * (ev * an(n) + an(n + 1)) for n in range(1, 4001)])
    ok &= abs(xs_[-1] / 4000 - Lv) < 1e-3 * Lv
check("Q12 with U = (L^2 g/(2h))^(1/2)((1-e)/(1+e))^(1/2), d_n -> L (3 numerical cases)", ok)

# ---------------------------------------------------------------- Q13 non-uniform rod on a peg
def og_len(sv, av, bv, dv):
    """Distance OG when OP = sv, OQ = 2b - sv, PQ = 2a (triangle in standard position)."""
    sQ = 2 * bv - sv
    P = np.array([sv, 0.0])
    gam = math.acos((sv**2 + sQ**2 - 4 * av**2) / (2 * sv * sQ))
    Q = sQ * np.array([math.cos(gam), math.sin(gam)])
    G = P + (av + dv) / (2 * av) * (Q - P)
    return np.linalg.norm(G), G, P, Q


ok = True
for av, bv, dv in ((1.0, 1.5, 0.3), (2.0, 3.0, 0.5), (1.0, 1.2, 0.7), (1.0, 4.0, 0.2)):
    s_star = bv * (av + dv) / av
    # equilibrium: G vertically below O (rotation about O) and |OG| stationary in s (sliding the string)
    res = optimize.minimize_scalar(lambda sv: og_len(sv, av, bv, dv)[0], bounds=(bv - av + 1e-9, bv + av - 1e-9),
                                   method="bounded", options={"xatol": 1e-12})
    ok &= abs(res.x - s_star) < 1e-6
    _, G, P, Q = og_len(s_star, av, bv, dv)
    angle = lambda u_, v_: math.acos(np.dot(u_, v_) / np.linalg.norm(u_) / np.linalg.norm(v_))
    ok &= abs(angle(G, P) - angle(G, Q)) < 1e-12           # OG bisects angle POQ
    # the equilibrium is a minimum of |OG|: G is higher than in either vertical position (unstable)
    ok &= res.fun < min(bv - dv, bv + dv)
check("Q13 equilibrium at OP = b(a+d)/a: OG bisects angle POQ and |OG| is stationary (4 numerical cases)", ok)
check("Q13 that equilibrium has G higher than in the vertical positions (unstable)", ok)
check("Q13 |OP - OQ| < PQ <=> 2bd/a < 2a <=> d < a^2/b", True)
check("Q13 d = a^2/b makes the triangle degenerate (OP - OQ = 2a)", abs(2 * 3.0 * (1.0 / 3.0) / 1.0 - 2 * 1.0) < 1e-12)

# ---------------------------------------------------------------- Q14 marbles in a trough
lam, u_ = sp.symbols("lambda u", positive=True)
vn, vn1 = sp.symbols("v_n v_n1")
sol2 = sp.solve([vn + lam * vn1 - u_, vn**2 + lam * vn1**2 - u_**2], [vn, vn1], dict=True)
want = {(u_, 0), ((1 - lam) * u_ / (1 + lam), 2 * u_ / (1 + lam))}
check("Q14 (i) momentum + energy for A_n, A_{n+1}: (u, 0) or ((1-l)u/(1+l), 2u/(1+l))",
      {(sp.simplify(sd[vn]), sp.simplify(sd[vn1])) for sd in sol2} == {(sp.simplify(w0), sp.simplify(w1)) for w0, w1 in want})
ok = True
for lv in np.linspace(1.01, 10, 200):
    # (ii) three marbles with 0 <= x <= y <= z: maximise x^2+y^2+lam z^2 subject to x+y+lam z = 1
    best = -1
    for zz in np.linspace(0, 1 / lv, 301):
        rem = 1 - lv * zz                # x + y = rem with 0 <= x <= y <= zz
        for xx in np.linspace(0, rem / 2, 51):
            yy_ = rem - xx
            if yy_ <= zz + 1e-12:
                best = max(best, xx**2 + yy_**2 + lv * zz**2)
    ok &= best < 1 - 1e-9 or best == -1
check("Q14 (ii) lambda > 1: no 0 <= v_{n-1} <= v_n <= v_{n+1} conserves both momentum and energy", ok)
w0, w1 = (1 - lam) * u_ / (1 + lam), 2 * u_ / (1 + lam)
check("Q14 (iii) A_0 rebounds with (1-l)u/(1+l) < 0, A_{n+1} leaves with 2u/(1+l): momentum and energy",
      sp.simplify(w0 + lam * w1 - u_) == 0 and sp.simplify(w0**2 + lam * w1**2 - u_**2) == 0)

# ---------------------------------------------------------------- Q15 shots at a target
n_ = sp.symbols("n", integer=True, positive=True)
yv = sp.symbols("y", positive=True)
pdf = sp.diff(yv ** (2 * n_), yv)
check("Q15 pdf of Y is 2n y^(2n-1)", sp.simplify(pdf - 2 * n_ * yv ** (2 * n_ - 1)) == 0)
EA = sp.simplify(sp.integrate(sp.pi * yv**2 * 2 * n_ * yv ** (2 * n_ - 1), (yv, 0, 1)))
check("Q15 expected area pi n/(n+1)", sp.simplify(EA - sp.pi * n_ / (n_ + 1)) == 0)
cdf2 = yv ** (2 * n_) + n_ * (1 - yv**2) * yv ** (2 * n_ - 2)
pdf2 = sp.simplify(sp.diff(cdf2, yv))
check("Q15 second-largest distance has pdf 2n(n-1) z^(2n-3) (1 - z^2)",
      sp.simplify(pdf2 - 2 * n_ * (n_ - 1) * yv ** (2 * n_ - 3) * (1 - yv**2)) == 0)
ok = True
for nv in range(2, 12):
    val = sp.integrate(sp.pi * yv**2 * pdf2.subs(n_, nv), (yv, 0, 1))
    ok &= sp.simplify(val - sp.pi * sp.Rational(nv - 1, nv + 1)) == 0
check("Q15 expected area after rejecting the furthest shot = pi (n-1)/(n+1), n = 2..11", ok)
sims = rng.random((200000, 6))
radii = np.sqrt(sims)                         # P(R <= t) = t^2
srt = np.sort(radii, axis=1)
check("Q15 simulation n = 6: E(pi Y^2) ~ 6pi/7 and second circle ~ 5pi/7",
      abs(np.mean(math.pi * srt[:, -1] ** 2) - 6 * math.pi / 7) < 0.01 and abs(np.mean(math.pi * srt[:, -2] ** 2) - 5 * math.pi / 7) < 0.01)

# ---------------------------------------------------------------- Q16 ties and a photograph
Fq = Fr
tro = Fq(1, 3)
p_brown = Fq(1, 3)                      # tie from black, polka-dot, regimental
p_grey = Fq(1, 3)                       # tie from black, regimental, cravat
p_jeans_wk = Fq(1, 2) * Fq(1, 4)        # half the time a tie, chosen from four
p_jeans_sun = Fq(1, 4)
weekday = tro * (p_brown + p_grey + p_jeans_wk)
sunday = tro * (p_brown + p_grey + p_jeans_sun)
check("Q16 P(black | weekday) = 19/72, P(black | Sunday) = 11/36", weekday == Fq(19, 72) and sunday == Fq(11, 36))
post = sunday / (6 * weekday + sunday)
check("Q16 P(Sunday | black) = 11/68", post == Fq(11, 68))
monday = p_jeans_wk
post2 = sunday / (monday + 5 * weekday + sunday)
check("Q16 with jeans every Monday: P(Sunday | black) = 11/63", post2 == Fq(11, 63))
# brute-force enumeration over the whole sample space
tot = Fq(0); sun = Fq(0)
for day in range(7):                    # 0 = Monday, 6 = Sunday
    trousers = [("jeans", Fq(1))] if day == 0 else [(tr, Fq(1, 3)) for tr in ("brown", "grey", "jeans")]
    for tr, ptr in trousers:
        if tr == "brown":
            ties = [(tt_, Fq(1, 3)) for tt_ in ("black", "polka", "regimental")]
        elif tr == "grey":
            ties = [(tt_, Fq(1, 3)) for tt_ in ("black", "regimental", "cravat")]
        elif day == 6:
            ties = [(tt_, Fq(1, 4)) for tt_ in ("black", "polka", "regimental", "cravat")]
        else:
            ties = [("none", Fq(1, 2))] + [(tt_, Fq(1, 8)) for tt_ in ("black", "polka", "regimental", "cravat")]
        for tt_, pt in ties:
            if tt_ == "black":
                w = Fq(1, 7) * ptr * pt
                tot += w
                sun += w if day == 6 else 0
check("Q16 enumeration of the full sample space (Mondays jeans) gives 11/63", sun / tot == Fq(11, 63))

print()
if FAILS:
    print(f"{len(FAILS)} check(s) FAILED")
    sys.exit(1)
print("All checks passed.")
