"""Independent checks of every answer in the 2014 STEP III mark scheme.

Run:  python3 2014/verify/verify_2014_S3.py
Each check prints PASS/FAIL; the script exits non-zero if any check fails.
"""
import cmath
import math
import sys
from fractions import Fraction as Fr

import mpmath as mp
import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp
from scipy.optimize import brentq, minimize_scalar

FAILS = []
rng = np.random.default_rng(2014)
mp.mp.dps = 30


def check(name, cond):
    print(("PASS  " if cond else "FAIL  ") + name)
    if not cond:
        FAILS.append(name)


x, t = sp.symbols("x t", real=True)

# ---------------------------------------------------------------- Q1
q, r = sp.symbols("q r")
ser = sp.expand(sp.series(sp.log(1 + q * x**2 + r * x**3), x, 0, 10).removeO())
want = {2: q, 3: r, 4: -q**2 / 2, 5: -q * r, 6: q**3 / 3 - r**2 / 2, 7: q**2 * r,
        8: q * r**2 - q**4 / 4, 9: r**3 / 3 - q**3 * r}
check("Q1 series coefficients up to x^9", all(sp.expand(ser.coeff(x, k) - v) == 0 for k, v in want.items()))
a, b = sp.symbols("a b")
c = -a - b


def S(n):
    return (a**n + b**n + c**n) / n


check("Q1 S2 S3 = S5", sp.expand(S(2) * S(3) - S(5)) == 0)
check("Q1 S2 S5 = S7", sp.expand(S(2) * S(5) - S(7)) == 0)
vals = {a: 2, b: -1}
check("Q1 counterexample", S(2).subs(vals) * S(7).subs(vals) == 54 and S(9).subs(vals) == sp.Rational(170, 3))

# ---------------------------------------------------------------- Q2
F1 = sp.log((sp.sqrt(2) * sp.cosh(x) - 1) / (sp.sqrt(2) * sp.cosh(x) + 1)) / (2 * sp.sqrt(2))
F2 = sp.atan(sp.sqrt(2) * sp.sinh(x)) / sp.sqrt(2)
pts = (sp.Rational(3, 10), sp.Rational(11, 10), sp.Rational(-7, 10), sp.Rational(12, 5))
check("Q2(i) antiderivative",
      all(abs(sp.N((F1.diff(x) - sp.sinh(x) / sp.cosh(2 * x)).subs(x, v), 30)) < 1e-20 for v in pts))
check("Q2(ii) antiderivative",
      all(abs(sp.N((F2.diff(x) - sp.cosh(x) / sp.cosh(2 * x)).subs(x, v), 30)) < 1e-20 for v in pts))
val = mp.quad(lambda s: 1 / (1 + s**4), [0, 1])
check("Q2(iii) definite integral",
      abs(val - (mp.pi + 2 * mp.log(mp.sqrt(2) + 1)) / (4 * mp.sqrt(2))) < 1e-25)

# ---------------------------------------------------------------- Q3


def min_to_parabola(dist, aa):
    s = np.linspace(-60, 60, 2401)
    values = [dist(aa * v * v, 2 * aa * v) for v in s]
    i = int(np.argmin(values))
    res = minimize_scalar(lambda v: dist(aa * v * v, 2 * aa * v), bounds=(s[max(i - 2, 0)], s[min(i + 2, len(s) - 1)]),
                          method="bounded", options={"xatol": 1e-12})
    return min(values[i], res.fun)


ok_line, met = True, 0
for _ in range(150):
    aa, mm, cc = rng.uniform(.2, 3), rng.uniform(.3, 3), rng.uniform(.1, 6)
    got = min_to_parabola(lambda X, Y: abs(mm * X - Y + cc) / math.hypot(mm, 1), aa)
    want_ = (mm * cc - aa) / (mm * math.hypot(mm, 1)) if mm * cc > aa else 0.0
    met += mm * cc <= aa
    ok_line &= abs(got - want_) < (1e-6 if mm * cc > aa else 2e-2)
check("Q3(i) distance from line, both cases", ok_line and met > 5)
ok_pt, ok_circ = True, True
for _ in range(150):
    aa, p, bb = rng.uniform(.2, 3), rng.uniform(.1, 12), rng.uniform(.1, 6)
    d = min_to_parabola(lambda X, Y: math.hypot(X - p, Y), aa)
    want_d = p if p <= 2 * aa else 2 * math.sqrt(aa * (p - aa))
    ok_pt &= abs(d - want_d) < 1e-6
    dc = min_to_parabola(lambda X, Y: abs(math.hypot(X - p, Y) - bb), aa)
    ok_circ &= abs(dc - max(want_d - bb, 0.0)) < 2e-2
check("Q3(ii) distance from point", ok_pt)
check("Q3(ii) distance from circle", ok_circ)

# ---------------------------------------------------------------- Q4
ok = True
for f in ((1 - x) * sp.exp(x), sp.sin(sp.pi * x), 1 - x**3):
    I = sp.lambdify(x, f.diff(x)**2 - f**2, "mpmath")
    I1 = sp.lambdify(x, (f.diff(x) + f * sp.tan(x))**2, "mpmath")
    vI, vI1 = mp.quad(I, [0, 1]), mp.quad(I1, [0, 1])
    ok &= abs(vI - vI1) < 1e-20 and vI >= 0
    for aa in (0.4, 1.0, 1.5):
        J = mp.quad(sp.lambdify(x, f.diff(x)**2 - sp.Float(aa, 30)**2 * f**2, "mpmath"), [0, 1])
        sq = mp.quad(sp.lambdify(x, (f.diff(x) + aa * f * sp.tan(sp.Float(aa, 30) * x))**2, "mpmath"), [0, 1])
        ok &= abs(J - sq) < 1e-12 and J >= 0
check("Q4 I = I1 and J = integral of a square", ok)
ye = sp.cos(sp.pi * x / 2)
check("Q4 J = 0 for cos(pi x / 2)", sp.simplify(sp.integrate(ye.diff(x)**2 - (sp.pi / 2)**2 * ye**2, (x, 0, 1))) == 0)

# ---------------------------------------------------------------- Q5
p, qq, rr, s = sp.symbols("p q r s")
I_ = sp.I


def centre(u, v):
    return (u + v) / 2 - I_ * (v - u) / 2


X_, Y_, Z_, T_ = centre(p, qq), centre(qq, rr), centre(rr, s), centre(s, p)
check("Q5(i) centre formula", sp.expand(X_ - (p * (1 + I_) + qq * (1 - I_)) / 2) == 0)
check("Q5(ii) i(x-z) = y-t identically", sp.expand(I_ * (X_ - Z_) - (Y_ - T_)) == 0)
check("Q5(ii) x+z-y-t = i(p-q+r-s)", sp.expand(X_ + Z_ - Y_ - T_ - I_ * (p - qq + rr - s)) == 0)
# square on the unit square points outwards
check("Q5 orientation: centre is outside", abs(complex(centre(0, 1)) - (0.5 - 0.5j)) < 1e-12)

# ---------------------------------------------------------------- Q6
f = 1 - sp.cos(x) * sp.cosh(x)
g = x**2 - sp.sin(x) * sp.sinh(x)
h = sp.sin(x) * sp.cosh(x) - x
check("Q6 f'' = 2 sin x sinh x", sp.simplify(f.diff(x, 2) - 2 * sp.sin(x) * sp.sinh(x)) == 0)
check("Q6 g'' = 2f", sp.simplify(g.diff(x, 2) - 2 * f) == 0)
check("Q6 h'' = 2 cos x sinh x", sp.simplify(h.diff(x, 2) - 2 * sp.cos(x) * sp.sinh(x)) == 0)
check("Q6 values at 0", all(e.subs(x, 0) == 0 and e.diff(x).subs(x, 0) == 0 for e in (f, g, h)))
grid = [mp.mpf(k) / 2000 * mp.pi / 2 for k in range(1, 2000)]
check("Q6 inequalities on a grid",
      all(mp.cos(v) * mp.cosh(v) < 1 and 1 / mp.cosh(v) < mp.sin(v) / v < v / mp.sinh(v) for v in grid))

# ---------------------------------------------------------------- Q7


def cross(u, v):
    return (u.conjugate() * v).imag


ok = True
for _ in range(500):
    angs = np.sort(rng.uniform(0, 2 * math.pi, 4))
    if min(np.diff(angs)) < 0.05 or angs[0] + 2 * math.pi - angs[3] < 0.05:
        continue
    P = [cmath.exp(1j * v) * 1.7 for v in angs]
    d13, d24 = P[2] - P[0], P[3] - P[1]
    lam = cross(P[1] - P[0], d24) / cross(d13, d24)
    Q = P[0] + lam * d13
    ok &= abs(abs(Q - P[0]) * abs(P[2] - Q) - abs(Q - P[1]) * abs(P[3] - Q)) < 1e-9
    M = np.array([[1, 1, 1, 1], [z.real for z in P], [z.imag for z in P]])
    av = np.linalg.svd(M)[2][-1] * rng.uniform(.5, 2)
    ok &= np.allclose(M @ av, 0, atol=1e-9) and abs(av[0] + av[2]) > 1e-9
    ok &= abs((av[0] * P[0] + av[2] * P[2]) / (av[0] + av[2]) - Q) < 1e-8
    ok &= abs(av[0] * av[2] * abs(d13)**2 - av[1] * av[3] * abs(d24)**2) < 1e-8
check("Q7 (i)-(iii) on random cyclic quadrilaterals", ok)

# ---------------------------------------------------------------- Q8
ok = True
for N in range(0, 16):
    tot = sum(1 / k for k in range(1, 2**(N + 1)))
    ok &= (N + 1) / 2 <= tot <= N + 1 + 1e-12
check("Q8(i) harmonic block bounds", ok)
check("Q8(ii) zeta(3) <= 4/3", mp.zeta(3) <= mp.mpf(4) / 3)
check("Q8(iii) |S(1000)| = 9^3 - 1", sum("2" not in str(k) for k in range(1, 1000)) == 9**3 - 1)
ok = all(sum("2" not in str(k) for k in range(10**n, 10**(n + 1))) == 8 * 9**n for n in range(0, 5))
check("Q8(iii) block counts 8*9^n", ok)
sig = sum(1 / k for k in range(1, 10**6) if "2" not in str(k))
check("Q8(iii) sigma(10^6) < 80", sig < 80)

# ---------------------------------------------------------------- Q9
k, gg, u, al = sp.symbols("k g u alpha", positive=True)
G, U = sp.symbols("G U")
rvec = (k * t - 1 + sp.exp(-k * t)) / k**2 * G + (1 - sp.exp(-k * t)) / k * U
v = rvec.diff(t)
check("Q9 velocity", sp.simplify(v - ((1 - sp.exp(-k * t)) / k * G + sp.exp(-k * t) * U)) == 0)
check("Q9 equation of motion", sp.simplify(v.diff(t) - (G - k * v)) == 0)
check("Q9 initial conditions", sp.simplify(rvec.subs(t, 0)) == 0 and sp.simplify(v.subs(t, 0) - U) == 0)
ok = True
for _ in range(200):
    kk, uu, aa, gv = rng.uniform(.05, 2), rng.uniform(1, 30), rng.uniform(.05, 1.5), 9.8

    def height(s, kk=kk, uu=uu, aa=aa, gv=gv):
        return -gv * (kk * s - 1 + math.exp(-kk * s)) / kk**2 + uu * math.sin(aa) * (1 - math.exp(-kk * s)) / kk

    hi = 1.0
    while height(hi) > 0:
        hi *= 2
    T = brentq(height, 1e-6, hi, xtol=1e-13)
    ok &= abs(uu * kk * math.sin(aa) - (kk * T / (1 - math.exp(-kk * T)) - 1) * gv) < 1e-6
    vy = -gv * (1 - math.exp(-kk * T)) / kk + uu * math.sin(aa) * math.exp(-kk * T)
    vx = uu * math.cos(aa) * math.exp(-kk * T)
    tb = -vy / vx
    formula = (math.exp(kk * T) - 1) * gv / (uu * kk * math.cos(aa)) - math.tan(aa)
    ok &= abs(tb - formula) < 1e-6 * max(1, abs(tb)) and math.atan(tb) > aa
check("Q9 time of flight, tan(beta) and beta > alpha", ok)

# ---------------------------------------------------------------- Q10
w, A = 1.3, 2.0     # omega and a


def rhs(s, z):
    xx, yy, vx, vy = z
    return [vx, vy, -w**2 * (2 * xx + yy), -w**2 * (xx + 2 * yy)]


ts = np.linspace(0, 40, 801)
sol = solve_ivp(rhs, (0, 40), [0, -A / 2, 0, 0], t_eval=ts, rtol=1e-11, atol=1e-12)
dif = A / 2 * np.cos(w * ts)
tot = -A / 2 * np.cos(math.sqrt(3) * w * ts)
check("Q10 x-y and x+y", np.allclose(sol.y[0] - sol.y[1], dif, atol=1e-7)
      and np.allclose(sol.y[0] + sol.y[1], tot, atol=1e-7))
long_t = np.linspace(0.05, 3000, 2_000_000)
yv = -A / 4 * (np.cos(math.sqrt(3) * w * long_t) + np.cos(w * long_t))
check("Q10 y never returns to -a/2 (long sample)", float((yv + A / 2).min()) > 0)

# ---------------------------------------------------------------- Q11
TA, TB, be, m, om, X, ga = sp.symbols("T_A T_B beta m omega x g_", positive=True)
s11 = sp.solve([TA * sp.cos(al) - TB * sp.cos(be) - m * ga, TA * sp.sin(al) + TB * sp.sin(be) - m * om**2 * X * sp.sin(al)],
               [TA, TB], dict=True)[0]
wantA = m * (ga * sp.sin(be) + om**2 * X * sp.sin(al) * sp.cos(be)) / sp.sin(al + be)
wantB = m * sp.sin(al) * (om**2 * X * sp.cos(al) - ga) / sp.sin(al + be)
num = {al: 0.7, be: 1.1, m: 1.3, om: 2.1, X: 0.9, ga: 9.8}
check("Q11 tensions", abs(float((s11[TA] - wantA).subs(num))) < 1e-10 and abs(float((s11[TB] - wantB).subs(num))) < 1e-10)
check("Q11 T_A = mg/cos(alpha)",
      sp.simplify(sp.expand_trig(wantA.subs(om, sp.sqrt(ga / (X * sp.cos(al)))) - m * ga / sp.cos(al))) == 0)
ok, seen = True, 0
for _ in range(3000):
    hh = rng.uniform(1, 5)
    dd = rng.uniform(0.1, hh * 0.999)
    bet = rng.uniform(0.01, math.pi - 0.01)
    Px, Py = dd * math.sin(bet), dd * math.cos(bet)      # B at origin, A at (0, h)
    alp = math.atan2(Px, hh - Py)
    seen += 1
    ok &= hh * math.cos(alp) >= math.sqrt(hh**2 - dd**2) - 1e-12
    ok &= 1 < 1 / math.cos(alp) <= hh / math.sqrt(hh**2 - dd**2) + 1e-12
alp = math.asin(0.6)        # perpendicular case h=5, d=3
check("Q11 bounds on random triangles, equality when AP is perpendicular to BP",
      ok and seen > 0 and abs(1 / math.cos(alp) - 5 / 4) < 1e-12)

# ---------------------------------------------------------------- Q12
ok = True
for mu, sg in ((0.0, 1.0), (0.7, 0.5), (-0.4, 0.8)):
    dens = lambda y, mu=mu, sg=sg: mp.exp(-(mp.log(y) - mu)**2 / (2 * sg**2)) / (y * sg * mp.sqrt(2 * mp.pi))
    cut = [0, mp.exp(mu - sg**2), mp.exp(mu), mp.exp(mu + 3 * sg), mp.inf]
    ok &= abs(mp.quad(dens, cut) - 1) < 1e-10
    ok &= abs(mp.quad(lambda y: y * dens(y), cut) - mp.exp(mu + mp.mpf(sg)**2 / 2)) < 1e-8
    ok &= abs(mp.quad(dens, [0, mp.exp(mu - sg**2), mp.exp(mu)]) - 0.5) < 1e-10
    mode = mp.findroot(lambda y: mp.diff(dens, y), mp.exp(mu - sg**2) * mp.mpf("1.05"))
    ok &= abs(mode - mp.exp(mu - sg**2)) < 1e-10
check("Q12 density, mean, median, mode", ok)

# ---------------------------------------------------------------- Q13
ok = True
for pa, pb, pc in ((Fr(1, 5), Fr(3, 10), Fr(1, 2)), (Fr(1, 3), Fr(1, 3), Fr(1, 3)), (Fr(3, 5), Fr(1, 10), Fr(3, 10))):
    P = []
    for n in range(12):
        # P(N=n) = (a [n=0] + c P(N=n-1)) / (1-b) from the first-step equation
        P.append(((pa if n == 0 else 0) + (pc * P[n - 1] if n else 0)) / (1 - pb))
    mu = pc / pa
    ok &= all(P[n] == pa * pc**n / (1 - pb)**(n + 1) == mu**n / (1 + mu)**(n + 1) for n in range(12))
    # direct simulation of the rounds as a probability recursion
    state, out = {0: Fr(1)}, {}
    for _ in range(60):
        new = {}
        for sc, pr_ in state.items():
            out[sc] = out.get(sc, 0) + pr_ * pa
            new[sc] = new.get(sc, 0) + pr_ * pb
            new[sc + 1] = new.get(sc + 1, 0) + pr_ * pc
        state = new
    ok &= all(abs(float(out[n] - P[n])) < 1e-5 for n in range(4))
    ok &= abs(sum(n * float(mu**n / (1 + mu)**(n + 1)) for n in range(400)) - float(mu)) < 1e-9
check("Q13 distribution and mean", ok)

print(f"\n{len(FAILS)} failures")
sys.exit(1 if FAILS else 0)
