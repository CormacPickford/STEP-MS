"""Independent checks of every numerical/algebraic answer in the 2006 STEP III mark scheme.

Run:  python3 2006/verify/verify_2006_S3.py
Each check prints PASS/FAIL; the script exits non-zero if any check fails.
"""
import math
import sys
from fractions import Fraction as Fr
from itertools import product

import mpmath as mp
import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp
from scipy.stats import binom

FAILS = []
rng = np.random.default_rng(2006)


def check(name, cond):
    print(("PASS  " if cond else "FAIL  ") + name)
    if not cond:
        FAILS.append(name)


mp.mp.dps = 30
x, y, t, z = sp.symbols("x y t z", real=True)
pi = sp.pi

# ---------------------------------------------------------------- Q1
f1 = 2 * x * (x**2 - 5) / (x**2 - 4)
check("Q1 y = 2x - 2x/(x^2-4)", sp.simplify(f1 - (2 * x - 2 * x / (x**2 - 4))) == 0)
check("Q1 y' = 2 + 2(x^2+4)/(x^2-4)^2 > 0 and y'(0) = 5/2",
      sp.simplify(sp.diff(f1, x) - 2 - 2 * (x**2 + 4) / (x**2 - 4)**2) == 0 and sp.diff(f1, x).subs(x, 0) == sp.Rational(5, 2))
p1 = sp.Poly(3 * x * (x**2 - 5) - (x**2 - 4) * (x + 3), x)
p2 = sp.Poly(4 * x * (x**2 - 5) - (x**2 - 4) * (5 * x - 2), x)
p3 = sp.Poly(4 * x**2 * (x**2 - 5)**2 - (x**2 - 4)**2 * (x**2 + 1), x)
nroots = [len(set(sp.real_roots(p))) for p in (p1, p2, p3)]
check(f"Q1 real root counts {nroots} = [3, 1, 6]", nroots == [3, 1, 6])
check("Q1(ii) reduces to x^3 - 2x^2 + 8 = 0 (up to sign)", p2.as_expr() in (sp.expand(-(x**3 - 2 * x**2 + 8)), x**3 - 2 * x**2 + 8))
check("Q1(iii) = 3t^3 - 33t^2 + 92t - 16, t = x^2",
      sp.expand(p3.as_expr() - (3 * x**6 - 33 * x**4 + 92 * x**2 - 16)) == 0)

# ---------------------------------------------------------------- Q2
h = mp.pi / 2
for al in (0.1, 0.4, 0.7, 0.9, 1.2, 1.5):
    al = mp.mpf(al)
    s2, c2 = mp.sin(2 * al), mp.cos(2 * al)
    I = mp.quad(lambda q: mp.cos(q)**2 / (1 - mp.sin(q) * s2), [-h, 0, h])
    I2 = mp.quad(lambda q: 1 / (1 + mp.tan(q)**2 * c2**2), [-h, 0, h])
    w = abs(c2)
    # J by the same substitution u = tan(theta) on the real line
    J = mp.quad(lambda u: 1 / (1 + u**2 * c2**2), [-mp.inf, -1 / w, 0, 1 / w, mp.inf])
    want = mp.pi / 2 * (1 / mp.cos(al)**2 if al < mp.pi / 4 else 1 / mp.sin(al)**2)
    wantJ = mp.pi / c2 if al < mp.pi / 4 else -mp.pi / c2
    check(f"Q2 alpha = {float(al)}: I, second form of I, J",
          abs(I - want) < 1e-12 and abs(I2 - want) < 1e-12 and abs(J - wantJ) < 1e-12)

# ---------------------------------------------------------------- Q3
N = 11
tan_s = sp.series(sp.tan(x), x, 0, N).removeO()
cot_s = sp.series(sp.cot(x) - 1 / x, x, 0, N).removeO()
csc_s = sp.series(1 / sp.sin(x) - 1 / x, x, 0, N).removeO()
a = [tan_s.coeff(x, n) for n in range(10)]
b = [cot_s.coeff(x, n) for n in range(10)]
c = [csc_s.coeff(x, n) for n in range(10)]
check("Q3 a_n = (1 - 2^(n+1)) b_n for n <= 9", all(a[n] == (1 - 2**(n + 1)) * b[n] for n in range(10)))
check("Q3 c_n = (2^-n - 1) b_n for n <= 9", all(c[n] == (sp.Rational(1, 2**n) - 1) * b[n] for n in range(10)))
check("Q3 a1 = 1, a3 = 1/3, b1 = -1/3, b3 = -1/45, c1 = 1/6", (a[1], a[3], b[1], b[3], c[1]) ==
      (1, sp.Rational(1, 3), -sp.Rational(1, 3), -sp.Rational(1, 45), sp.Rational(1, 6)))
check("Q3 cot - tan = 2 cot 2x and cot + tan = 2 cosec 2x",
      all(abs(mp.cot(v) - mp.tan(v) - 2 * mp.cot(2 * v)) < 1e-20 and abs(mp.cot(v) + mp.tan(v) - 2 / mp.sin(2 * v)) < 1e-20
          for v in (0.2, 0.5, 0.7)))

# ---------------------------------------------------------------- Q4
pts = rng.uniform(-2, 2, (200, 2))
cc = 1.7
check("Q4 cx, e^{cx}, c ln x satisfy their identities", all(
    abs(cc * u + cc * v - cc * (u + v)) < 1e-9 and abs(math.exp(cc * u) * math.exp(cc * v) - math.exp(cc * (u + v))) < 1e-6
    and abs(cc * math.log(abs(u)) + cc * math.log(abs(v)) - cc * math.log(abs(u * v))) < 1e-9 for u, v in pts))
ok_in = all(abs(math.atan(u) + math.atan(v) - math.atan((u + v) / (1 - u * v))) < 1e-9 for u, v in pts if u * v < 0.99)
ok_out = all(abs(abs(math.atan(u) + math.atan(v) - math.atan((u + v) / (1 - u * v))) - math.pi) < 1e-9
             for u, v in pts if u * v > 1.01)
check("Q4(iii) arctan identity holds for xy < 1 and is out by pi for xy > 1", ok_in and ok_out)
r3 = math.sqrt(3)
check("Q4(iii) counterexample x = y = sqrt3: 2pi/3 vs -pi/3",
      abs(2 * math.atan(r3) - 2 * math.pi / 3) < 1e-12 and abs(math.atan(2 * r3 / (1 - 3)) + math.pi / 3) < 1e-12)

# ---------------------------------------------------------------- Q5
al_, be, ga = sp.symbols("alpha beta gamma")
w = sp.Rational(-1, 2) + sp.sqrt(3) * sp.I / 2
prod_ = sp.expand((be - ga - w * (ga - al_)) * (be - ga - w**2 * (ga - al_)))
check("Q5 factorisation", sp.simplify(prod_ - (al_**2 + be**2 + ga**2 - be * ga - ga * al_ - al_ * be)) == 0)
ok = True
for _ in range(100):
    cen, rad = complex(*rng.normal(size=2)), complex(*rng.normal(size=2))
    r = [cen + rad * np.exp(2j * np.pi * k / 3) for k in range(3)]
    co = np.poly(r)
    ok = ok and abs(co[1]**2 - 3 * co[2]) < 1e-8
    r2 = [complex(*rng.normal(size=2)) for _ in range(3)]
    co2 = np.poly(r2)
    sides = sorted(abs(r2[i] - r2[(i + 1) % 3]) for i in range(3))
    ok = ok and (abs(co2[1]**2 - 3 * co2[2]) > 1e-8 or sides[2] - sides[0] < 1e-6)
check("Q5 a^2 = 3b on random equilateral triangles, not on random others", ok)
pp, qq, aa, bb, cc_, ww = sp.symbols("p q a b c w")
poly = sp.Poly(sp.expand((pp * ww + qq)**3 + aa * (pp * ww + qq)**2 + bb * (pp * ww + qq) + cc_), ww)
co = [sp.cancel(v / pp**3) for v in poly.all_coeffs()]
check("Q5 A = (3q+a)/p, B = (3q^2+2aq+b)/p^2, A^2 - 3B = (a^2-3b)/p^2",
      sp.simplify(co[1] - (3 * qq + aa) / pp) == 0 and sp.simplify(co[2] - (3 * qq**2 + 2 * aa * qq + bb) / pp**2) == 0
      and sp.simplify(co[1]**2 - 3 * co[2] - (aa**2 - 3 * bb) / pp**2) == 0)

# ---------------------------------------------------------------- Q6
th, k = sp.symbols("theta k", positive=True)
R = sp.Function("R")(th)
gr = sp.diff(R * sp.sin(th), th) / sp.diff(R * sp.cos(th), th)
check("Q6 polar gradient", sp.simplify(gr - (R.diff(th) * sp.tan(th) + R) / (R.diff(th) - R * sp.tan(th))) == 0)
tt = sp.tan(th / 2)
eq = ((R * tt) * sp.tan(th) + R) / (R * tt - R * sp.tan(th)) + 1 / tt
check("Q6 r' = r tan(theta/2) satisfies gradient = -cot(theta/2)",
      all(abs(sp.N(eq.subs(R, 1).subs(th, v))) < 1e-12 for v in (0.3, 0.9, 2.0, 2.8)))
rsol = 2 * k / (1 + sp.cos(th))
check("Q6 r = 2k/(1+cos) solves r' = r tan(theta/2) and gives y^2 = 4k(k-x)",
      all(abs(sp.N((rsol.diff(th) - rsol * tt).subs({th: v, k: 1.3}))) < 1e-12 for v in (0.3, 0.9, 2.0, 2.8))
      and all(abs(sp.N(((rsol * sp.sin(th))**2 - 4 * k * (k - rsol * sp.cos(th))).subs({th: v, k: 1.3}))) < 1e-12
              for v in (0.3, 0.9, 2.0, 2.8)))
ok = True
kv = 1.3
for yv in (-3.0, -1.0, 0.4, 2.0, 5.0):
    P = np.array([kv - yv**2 / (4 * kv), yv])
    nrm = np.array([4 * kv, 2 * yv])  # gradient of y^2 + 4k x - 4k^2
    nrm /= np.linalg.norm(nrm)
    d = np.array([1.0, 0.0])
    ref = d - 2 * (d @ nrm) * nrm
    ok = ok and abs(ref[0] * (-P[1]) - ref[1] * (-P[0])) < 1e-12 and ref @ (-P) > 0
check("Q6 rays along +x reflect off the parabola through O", ok)

# ---------------------------------------------------------------- Q7
u = sp.symbols("u")
check("Q7(i) roots e^-x and -e^x", all(sp.simplify((v**2 + 2 * v * sp.sinh(x) - 1).rewrite(sp.exp)) == 0
                                       for v in (sp.exp(-x), -sp.exp(x))))
y1 = 1 - sp.exp(-x)
check("Q7(i) y = 1 - e^-x, y(0) = 0, y'(0) = 1 > 0", y1.subs(x, 0) == 0 and y1.diff(x).subs(x, 0) == 1)
ok = True
for xv in (-0.05, -0.5, -2.0, -6.0):
    yf = lambda s: mp.acosh(2 * mp.exp(-s) - 1)
    for sg in (1, -1):
        yy, dy = sg * yf(xv), sg * mp.diff(yf, xv)
        ok = ok and abs(mp.sinh(yy) * dy**2 + 2 * dy - mp.sinh(yy)) < 1e-15
check("Q7(ii) both branches of cosh y = 2e^-x - 1 satisfy the equation", ok)
check("Q7(ii) asymptote: acosh(2e^-x - 1) - (-x + ln 4) -> 0",
      abs(mp.acosh(2 * mp.exp(40) - 1) - (40 + mp.log(4))) < 1e-15)


# ---------------------------------------------------------------- Q8
def delta_mono(n):
    """Delta x^n built only from rules (i) and (iv)."""
    X = sp.Symbol("X")
    if n == 0:
        return sp.Integer(0)
    if n == 1:
        return sp.Integer(1)
    return sp.expand(X * delta_mono(n - 1) + X**(n - 1) * delta_mono(1))


X = sp.Symbol("X")
ok = True
for _ in range(20):
    cs = [int(v) for v in rng.integers(-9, 10, 8)]
    hh = sum(v * X**n for n, v in enumerate(cs))
    ok = ok and sp.expand(sum(v * delta_mono(n) for n, v in enumerate(cs)) - sp.diff(hh, X)) == 0
check("Q8 rules (i)-(iv) reproduce differentiation on random polynomials", ok)

# ---------------------------------------------------------------- Q9
r, hq, V = sp.symbols("r h V", positive=True)
sn = (2 * hq - r) / r
cs_ = 2 * sp.sqrt(r * hq - hq**2) / r
check("Q9 cos^2 = 1 - sin^2", sp.simplify(cs_**2 + sn**2 - 1) == 0)
thdot_per_rdot = -(1 + sn) / (r * cs_)
check("Q9 theta' = -h r'/(r sqrt(rh-h^2))", sp.simplify(thdot_per_rdot + hq / (r * sp.sqrt(r * hq - hq**2))) == 0)
rd2 = V**2 * (r - hq) / (2 * r - hq)
check("Q9 energy: r'^2 + r^2 theta'^2 + r'^2 = V^2",
      sp.simplify(rd2 * (2 + r**2 * thdot_per_rdot**2) - V**2) == 0)


def bead(s, st, hv=1.0):
    q, qd = st
    rr = 2 * hv / (1 + math.sin(q))
    dr = -2 * hv * math.cos(q) / (1 + math.sin(q))**2
    d2r = 2 * hv * (math.sin(q) * (1 + math.sin(q)) + 2 * math.cos(q)**2) / (1 + math.sin(q))**3
    # L = (1/2)(2 r'^2 + r^2 q'^2), potential constant
    M_ = 2 * dr**2 + rr**2
    dM = 4 * dr * d2r + 2 * rr * dr
    return [qd, -0.5 * dM * qd**2 / M_]


sol = solve_ivp(bead, (0, 2), [math.pi / 2, -1.0], rtol=1e-11, atol=1e-12)
ok = True
for q, qd in sol.y.T:
    rr = 2 / (1 + math.sin(q))
    rdot = -2 * math.cos(q) / (1 + math.sin(q))**2 * qd
    ok = ok and abs(abs(rdot) - math.sqrt((rr - 1) / (2 * rr - 1))) < 1e-7  # V = 1 * h
check("Q9 Lagrangian simulation: |r'| = V sqrt((r-h)/(2r-h))", ok)

# ---------------------------------------------------------------- Q10
a10, k10, Om = 1.4, 0.8, 1.1
V10 = Om * a10 * math.sqrt(k10**2 + a10**2) / k10


def disc(s, st):
    rr, rd, q = st
    om = Om * (k10**2 + a10**2) / (k10**2 + rr**2)
    return [rd, rr * om**2, om]


sol = solve_ivp(disc, (0, 1.5), [a10, -V10, 0.0], rtol=1e-11, atol=1e-13)
al10 = math.asinh(k10 / a10)
check("Q10 time integration: r sinh(theta + alpha) = k, r > 0",
      all(rr > 0 and abs(rr * math.sinh(q + al10) - k10) < 1e-7 for rr, rd, q in sol.y.T))
rs, ks, as_, Os = sp.symbols("r k a Omega", positive=True)
om = Os * (ks**2 + as_**2) / (ks**2 + rs**2)
V2 = Os**2 * as_**2 * (ks**2 + as_**2) / ks**2
rdot2 = ks**2 * Os**2 + V2 + as_**2 * Os**2 - (ks**2 + rs**2) * om**2
check("Q10 r'^2 = Om^2 r^2 (k^2+a^2)^2 / (k^2 (k^2+r^2))",
      sp.simplify(rdot2 - Os**2 * rs**2 * (ks**2 + as_**2)**2 / (ks**2 * (ks**2 + rs**2))) == 0)

# ---------------------------------------------------------------- Q11
M, m, g, hh, e = sp.symbols("M m g h e", positive=True)
T, f = sp.symbols("T f")
s = sp.solve([T - (M - m) * g - (M - m) * f, M * g - T - M * f], [T, f], dict=True)[0]
check("Q11 lift acceleration mg/(2M-m)", sp.simplify(s[f] - m * g / (2 * M - m)) == 0)
tau = sp.sqrt(2 * hh / (g + s[f]))
v1, v2 = sp.simplify(g * tau), sp.simplify(s[f] * tau)
check("Q11 impact speed^2 = (2M-m) g h / M", sp.simplify(v1**2 - (2 * M - m) * g * hh / M) == 0)
w1, w2, Ii, J = sp.symbols("w1 w2 I J")
V1, V2_ = sp.symbols("V1 V2")
V2_ = V1 * m / (2 * M - m)
s = sp.solve([J - m * (V1 + w1), Ii - M * (V2_ + w2), J - Ii - (M - m) * (V2_ + w2), w1 + w2 - e * (V1 + V2_)],
             [w1, w2, Ii, J], dict=True)[0]
check("Q11 w1 = e v1, w2 = e v2", sp.simplify(s[w1] - e * V1) == 0 and sp.simplify(s[w2] - e * V2_) == 0)
loss = m * (V1**2 - s[w1]**2) / 2 + (2 * M - m) * (V2_**2 - s[w2]**2) / 2
check("Q11 energy loss = m g h (1 - e^2)", sp.simplify(loss.subs(V1, v1) - m * g * hh * (1 - e**2)) == 0)

# ---------------------------------------------------------------- Q12
phi = lambda q: mp.npdf(q)
per_trip = mp.quad(lambda q: (q - 480) * mp.npdf(q, 512, 16), [480, 496, 512]) + 32 * (1 - mp.ncdf(0))
closed = 1600 * mp.ncdf(2) - 800 / mp.sqrt(2 * mp.pi) * (1 - mp.exp(-2))
check(f"Q12 50 x integral = closed form = {float(closed):.2f}", abs(50 * per_trip - closed) < 1e-15 and 1287 < closed < 1289)
kk = np.arange(1025)
exact = 50 * float(np.sum(np.clip(kk - 480, 0, 32) * binom.pmf(kk, 1024, 0.5)))
check(f"Q12 exact binomial value {exact:.1f} is close to the Normal value", 1287 < exact < 1289)

# ---------------------------------------------------------------- Q13
arc = mp.quad(lambda a_: mp.quad(lambda q: mp.sin(abs(q - a_)) / 2, [0, a_, mp.pi]), [0, mp.pi])
mix = mp.quad(lambda q: mp.sin(q) / 2, [0, mp.pi]) * 1  # int |r| dr over [-1,1] = 1
check("Q13 arc-arc integral = pi, arc-diameter integral = 1", abs(arc - mp.pi) < 1e-12 and abs(mix - 1) < 1e-12)
n = 4_000_000


def pts13(n):
    s_ = rng.uniform(0, math.pi + 2, n)
    on = s_ < math.pi
    return (np.where(on, np.cos(np.minimum(s_, math.pi)), s_ - math.pi - 1),
            np.where(on, np.sin(np.minimum(s_, math.pi)), 0.0))


ax, ay = pts13(n)
bx, by = pts13(n)
mc = float(np.mean(np.abs(ax * by - ay * bx)) / 2)
check(f"Q13 Monte Carlo E(A) = {mc:.5f} ~ 1/(pi+2)", abs(mc - 1 / (math.pi + 2)) < 6e-4)

# ---------------------------------------------------------------- Q14
ok = True
for _ in range(100):
    d = [[int(v) for v in rng.choice(range(1, 20), 2, replace=False)] for _ in range(2)]
    vals = list(product(*d))
    E = lambda fn: sum(Fr(fn(p, q)) for p, q in vals) / 4
    mu = [Fr(sum(d[i]), 2) for i in range(2)]
    va = [Fr((d[i][0] - d[i][1])**2, 4) for i in range(2)]
    P_ = lambda p, q: 2 * p + 2 * q
    A_ = lambda p, q: p * q
    EP, EA = E(P_), E(A_)
    varA = mu[0]**2 * va[1] + mu[1]**2 * va[0] + va[0] * va[1]
    ok = ok and EP == 2 * sum(mu) and EA == mu[0] * mu[1] and E(lambda p, q: P_(p, q)**2) - EP**2 == 4 * sum(va) \
        and E(lambda p, q: A_(p, q)**2) - EA**2 == varA \
        and E(lambda p, q: P_(p, q) * A_(p, q)) - EP * EA == 2 * (mu[1] * va[0] + mu[0] * va[1])
check("Q14 means, variances and cov(P, A) on random two-point distributions", ok)
Z = {(p, q): 2 * p + 2 * q - Fr(8, 9) * p * q for p, q in product((1, 3), repeat=2)}
check("Q14 alpha0 = 8/9; Z = 28/9, 16/3, 16/3, 4; Z = 28/9 only when A = 1",
      Fr(2 * (2 + 2), 4 + 4 + 1) == Fr(8, 9) and sorted(Z.values()) == [Fr(28, 9), 4, Fr(16, 3), Fr(16, 3)]
      and [pq for pq, v in Z.items() if v == Fr(28, 9)] == [(1, 1)])

if FAILS:
    print(f"\n{len(FAILS)} FAILED")
    sys.exit(1)
print("\nAll checks passed.")
