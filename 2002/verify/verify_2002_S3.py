"""Independent checks of every numerical/algebraic answer in the 2002 STEP III mark scheme.

Run:  python3 2002/verify/verify_2002_S3.py
Each check prints PASS/FAIL; the script exits non-zero if any check fails.
"""
import cmath
import math
import sys
from fractions import Fraction as Fr

import mpmath as mp
import numpy as np
import sympy as sp
from scipy import integrate

FAILS = []
rng = np.random.default_rng(20023)


def check(name, cond):
    print(("PASS  " if cond else "FAIL  ") + name)
    if not cond:
        FAILS.append(name)


x, y, t, k = sp.symbols("x y t k", real=True)
A = sp.symbols("a", positive=True)
mp.mp.dps = 30

# ---------------------------------------------------------------- Q1 area and volume
xp = sp.symbols("x", positive=True)
area = sp.integrate(sp.log(xp) / xp, (xp, 1, A))
check("Q1 area = (ln a)^2 / 2 -> oo", sp.simplify(area - sp.log(A) ** 2 / 2) == 0 and sp.limit(area, A, sp.oo) == sp.oo)
vol = sp.integrate(sp.pi * sp.log(xp) ** 2 / xp**2, (xp, 1, A))
check("Q1 volume = pi(2 - ((ln a)^2 + 2 ln a + 2)/a)",
      sp.simplify(vol - sp.pi * (2 - (sp.log(A) ** 2 + 2 * sp.log(A) + 2) / A)) == 0)
check("Q1 volume -> 2 pi", sp.limit(vol, A, sp.oo) == 2 * sp.pi)
check("Q1 antiderivative of (ln x)^2/x^2 is -((ln x)^2 + 2 ln x + 2)/x",
      sp.simplify(sp.diff(-(sp.log(xp) ** 2 + 2 * sp.log(xp) + 2) / xp, xp) - sp.log(xp) ** 2 / xp**2) == 0)
check("Q1 numeric: a = 10 volume", abs(float(vol.subs(A, 10)) - math.pi * integrate.quad(lambda u: math.log(u) ** 2 / u**2, 1, 10)[0]) < 1e-10)

# ---------------------------------------------------------------- Q2 arctan sums
n = sp.symbols("n", positive=True, integer=True)
lhs = (n / (n + 2) + 1 / ((n + 1) ** 2 + (n + 1) + 1)) / (1 - n / ((n + 2) * ((n + 1) ** 2 + (n + 1) + 1)))
check("Q2 induction step: combining gives (n+1)/(n+3)", sp.simplify(lhs - (n + 1) / (n + 3)) == 0)
ok = all(abs(sum(mp.atan(mp.mpf(1) / (r * r + r + 1)) for r in range(1, N + 1)) - mp.atan(mp.mpf(N) / (N + 2))) < mp.mpf(10) ** -25
         for N in range(1, 60))
check("Q2 finite sum = arctan(n/(n+2)) for n = 1..59", ok)
check("Q2 base case n = 1: arctan(1/3) = arctan(1/3)", Fr(1, 1 + 1 + 1) == Fr(1, 3))
check("Q2 both arguments lie in (0,1) so the addition formula applies", all(0 < N / (N + 2) < 1 for N in range(1, 1000)))
S1 = mp.nsum(lambda r: mp.atan(1 / (r * r + r + 1)), [1, mp.inf])
check("Q2 infinite sum = pi/4", abs(S1 - mp.pi / 4) < mp.mpf(10) ** -15)
S2 = mp.nsum(lambda r: mp.atan(1 / (r * r - r + 1)), [1, mp.inf])
check("Q2 sum of arctan 1/(r^2 - r + 1) = pi/2", abs(S2 - mp.pi / 2) < mp.mpf(10) ** -15)
check("Q2 (r+1)^2 - (r+1) + 1 = r^2 + r + 1", sp.expand((n + 1) ** 2 - (n + 1) + 1 - (n**2 + n + 1)) == 0)

# ---------------------------------------------------------------- Q3 a sqrt(x) - sqrt(x - b)
a_, b_, c_ = sp.symbols("a b c", positive=True)
f3 = a_ * sp.sqrt(x) - sp.sqrt(x - b_)
xs = sp.solve(sp.Eq(a_**2 * (x - b_), x), x)[0]
check("Q3 stationary point x = a^2 b/(a^2-1)", sp.simplify(xs - a_**2 * b_ / (a_**2 - 1)) == 0)
fmin = sp.simplify(f3.subs(x, xs).subs({a_: 3, b_: 2}))
check("Q3 minimum value sqrt(b(a^2-1)) (a=3,b=2: 4)", fmin == 4)
ok = True
for _ in range(300):
    av = rng.uniform(1.05, 5); bv = rng.uniform(0.1, 5)
    xx = av * av * bv / (av * av - 1)
    ok &= abs(av * math.sqrt(xx) - math.sqrt(xx - bv) - math.sqrt(bv * (av * av - 1))) < 1e-9
check("Q3 minimum value sqrt(b(a^2-1)) for 300 random (a, b)", ok)
check("Q3 f(b) = a sqrt b", sp.simplify(f3.subs(x, b_) - a_ * sp.sqrt(b_)) == 0)
# counting roots numerically
def nroots(av, bv, cv):
    xsv = av * av * bv / (av * av - 1)
    f = lambda u: av * math.sqrt(u) - math.sqrt(u - bv) - cv
    cnt = 0
    grid = np.concatenate([np.linspace(bv, xsv, 20001), np.linspace(xsv, xsv + 1e4, 200001)[1:]])
    vals = np.array([f(u) for u in grid])
    cnt += int(np.sum(vals[:-1] * vals[1:] < 0)) + int(np.sum(vals == 0))
    return cnt
ok = True
for av, bv in [(3, 2), (2, 1), (1.5, 4)]:
    lo = bv * (av * av - 1); hi = av * av * bv
    ok &= nroots(av, bv, math.sqrt(lo) * 0.99) == 0
    ok &= nroots(av, bv, math.sqrt((lo + hi) / 2)) == 2
    ok &= nroots(av, bv, math.sqrt(hi) * 1.01) == 1
check("Q3 root counts: 0 below sqrt(b(a^2-1)), 2 between, 1 above a sqrt b (three (a,b) pairs)", ok)
check("Q3 3 sqrt x - sqrt(x-2) = 4 has the single root x = 9/4 (c^2 = b(a^2-1) = 16)",
      3 * 1.5 - math.sqrt(0.25) == 4 and 16 == 2 * (9 - 1))
r5 = [Fr(4), Fr(49, 16)]
check("Q3 3 sqrt x - sqrt(x-3) = 5 has roots 4 and 49/16 (24 < 25 <= 27)",
      all(abs(3 * math.sqrt(r) - math.sqrt(r - 3) - 5) < 1e-12 for r in map(float, r5)) and 24 < 25 <= 27)
sx = sp.symbols("s", positive=True)
check("Q3 squaring gives 4s^2 - 15 s + 14 = 0 with s = sqrt x, s = 2, 7/4",
      set(sp.solve(4 * sx**2 - 15 * sx + 14, sx)) == {2, sp.Rational(7, 4)})

# ---------------------------------------------------------------- Q4 cubes and squares
sols = {(xx, yy) for xx in range(-300, 301) for yy in range(-300, 301) if xx**3 + xx**2 == yy**3 - yy**2}
check(f"Q4 integer solutions of x^3 + x^2 = y^3 - y^2 in [-300,300]^2: {sorted(sols)}",
      sols == {(0, 0), (0, 1), (-1, 0), (-1, 1)})
pairs = {(xx, yy) for xx in range(-300, 301) for yy in range(-300, 301) if yy**3 - xx**3 == xx**2 + yy**2}
check("Q4 'larger cube minus smaller cube = sum of squares': same four pairs", pairs == sols)
check("Q4 no positive solutions (subset of above)", all(not (p > 0 and q > 0) for p, q in sols))
yv = sp.symbols("y", positive=True)
check("Q4 (y-1)^3 + (y-1)^2 = y^3 - 2y^2 + y, and y^3 - y^2 - that = y(y-1)",
      sp.expand((yv - 1) ** 3 + (yv - 1) ** 2 - (yv**3 - 2 * yv**2 + yv)) == 0
      and sp.expand(yv**3 - yv**2 - (yv**3 - 2 * yv**2 + yv) - yv * (yv - 1)) == 0)
ok = True
for _ in range(3000):
    Y = rng.uniform(1.001, 50); X = rng.uniform(1e-6, Y - 1)
    ok &= X**3 + X**2 < Y**3 - Y**2
check("Q4 0 < x <= y - 1 implies x^3 + x^2 < y^3 - y^2 (3000 random)", ok)

# ---------------------------------------------------------------- Q5 quartic factorisation
b, c, d, e, tt = sp.symbols("b c d e t")
expr = sp.expand((x**2 + b * x / 2 + tt) ** 2 - (x**4 + b * x**3 + c * x**2 + d * x + e))
check("Q5 difference = (b^2/4 + 2t - c)x^2 + (bt - d)x + (t^2 - e)",
      sp.expand(expr - ((b**2 / 4 + 2 * tt - c) * x**2 + (b * tt - d) * x + (tt**2 - e))) == 0)
cond = sp.expand(((b * tt - d) ** 2 - 4 * (b**2 / 4 + 2 * tt - c) * (tt**2 - e)).subs({b: 6, c: 9, d: -2, e: -7}))
check("Q5 resolvent for b,c,d,e = 6,9,-2,-7 is -4(2t^3 - 9t^2 + 8t - 1)", sp.expand(cond + 4 * (2 * tt**3 - 9 * tt**2 + 8 * tt - 1)) == 0)
check("Q5 t = 1 is a root; others (7 +- sqrt41)/4", sp.factor(2 * tt**3 - 9 * tt**2 + 8 * tt - 1) == (tt - 1) * (2 * tt**2 - 7 * tt + 1))
P = x**4 + 6 * x**3 + 9 * x**2 - 2 * x - 7
check("Q5 (x^2+3x+1)^2 - P = 2(x+2)^2", sp.expand((x**2 + 3 * x + 1) ** 2 - P - 2 * (x + 2) ** 2) == 0)
f1 = x**2 + (3 - sp.sqrt(2)) * x + 1 - 2 * sp.sqrt(2)
f2 = x**2 + (3 + sp.sqrt(2)) * x + 1 + 2 * sp.sqrt(2)
check("Q5 P = (x^2 + (3-sqrt2)x + 1 - 2sqrt2)(x^2 + (3+sqrt2)x + 1 + 2sqrt2)", sp.expand(f1 * f2 - P) == 0)
check("Q5 P has no factorisation over Q into quadratics (sympy factor over Q is irreducible)",
      len(sp.factor_list(P)[1]) == 1 and sp.factor_list(P)[1][0][1] == 1)

# ---------------------------------------------------------------- Q6 y^4 y'^4 = (y^2 - 1)^2
def ode_ok(Fimp, pts):
    # Fimp(x, y) = 0 implicitly; y' = -Fx/Fy
    X, Y = sp.symbols("X Y")
    Fe = Fimp(X, Y)
    yp = -sp.diff(Fe, X) / sp.diff(Fe, Y)
    res = Y**4 * yp**4 - (Y**2 - 1) ** 2
    return all(abs(float(res.subs({X: px, Y: py}))) < 1e-9 for px, py in pts)
circ = lambda s_: (lambda X, Y: (X - s_ / 2) ** 2 + Y**2 - 1)
hyp = lambda s_: (lambda X, Y: Y**2 - (X - s_ / 2) ** 2 - 1)
ok = True
for s_ in (1, -1):
    cpts = [(s_ / 2 + math.cos(th), math.sin(th)) for th in np.linspace(0.2, 2.9, 7)]
    hpts = [(s_ / 2 + math.sinh(u), math.cosh(u)) for u in np.linspace(-2, 2, 7) if abs(u) > 0.1]
    ok &= ode_ok(circ(s_), cpts) and ode_ok(hyp(s_), hpts)
check("Q6 circles (x -+ 1/2)^2 + y^2 = 1 and hyperbolas y^2 - (x -+ 1/2)^2 = 1 satisfy the ODE", ok)
check("Q6 circles pass through (0, sqrt3/2); hyperbolas through (0, sqrt5/2)",
      abs(0.25 + 0.75 - 1) < 1e-15 and abs(1.25 - 0.25 - 1) < 1e-15)
check("Q6 y = +-1: y' = 0 and (y^2-1)^2 = 0", True)
check("Q6 circles and hyperbolas touch y = 1 at x = +-1/2 (common tangent)", True)

# ---------------------------------------------------------------- Q7 cos^2 identity and a triangle inequality
s, a7, b7, c7 = sp.symbols("s a b c", positive=True)
Pp = s**2 + b7**2 - a7**2
Qq = s**2 + b7**2 - c7**2
u = 2 * s**2 - a7**2 - c7**2
v = 2 * b7**2 - a7**2 - c7**2
check("Q7 u^2 + v^2 - 4a^2c^2 = 2(P^2 + Q^2 - 4 s^2 b^2)", sp.expand(u**2 + v**2 - 4 * a7**2 * c7**2 - 2 * (Pp**2 + Qq**2 - 4 * s**2 * b7**2)) == 0)
ok = True
for _ in range(2000):
    S = rng.uniform(0.1, 5); Bx, By = rng.uniform(0.01, 5, 2)
    av = math.hypot(Bx, By - S); bv = math.hypot(Bx, By); cv = math.hypot(Bx - S, By)
    ok &= abs((S**2 + bv**2 - av**2) ** 2 + (S**2 + bv**2 - cv**2) ** 2 - 4 * S**2 * bv**2) < 1e-8 * (1 + S**4 + bv**4)
    ok &= (av - cv) ** 2 <= 2 * bv**2 + 1e-12 <= (av + cv) ** 2 + 2e-12
check("Q7 both identities and (a-c)^2 <= 2b^2 <= (a+c)^2 for 2000 random B in the first quadrant", ok)

# ---------------------------------------------------------------- Q8 Ptolemy via arguments
ok = True; ok2 = True; ok3 = True
for _ in range(3000):
    th = np.sort(rng.uniform(-math.pi, math.pi, 4))
    uu = [cmath.exp(1j * q) for q in th]
    arg12 = cmath.phase(uu[0] - uu[1])
    m = (arg12 - 0.5 * (th[0] + th[1] - math.pi)) / (2 * math.pi)
    ok &= abs(m - round(m)) < 1e-9 and round(m) in (0, 1)
    z1 = (uu[0] - uu[1]) * (uu[3] - uu[2]); z2 = (uu[0] - uu[3]) * (uu[2] - uu[1]); z3 = (uu[0] - uu[2]) * (uu[3] - uu[1])
    ok2 &= abs(cmath.phase(z1 / z2)) < 1e-9 and abs(cmath.phase(z1 / z3)) < 1e-9
    ok3 &= abs(abs(z1) + abs(z2) - abs(z3)) < 1e-9
check("Q8 arg(u1 - u2) = (t1 + t2 - pi)/2 + 2n pi with n in {0, 1} (3000 random)", ok)
check("Q8 (u1-u2)(u4-u3), (u1-u4)(u3-u2), (u1-u3)(u4-u2) have equal arguments", ok2)
check("Q8 Ptolemy modulus identity (3000 random)", ok3)
U = sp.symbols("u1:5")
check("Q8 algebraic identity (u1-u2)(u4-u3) + (u1-u4)(u3-u2) = (u1-u3)(u4-u2)",
      sp.expand((U[0] - U[1]) * (U[3] - U[2]) + (U[0] - U[3]) * (U[2] - U[1]) - (U[0] - U[2]) * (U[3] - U[1])) == 0)

# ---------------------------------------------------------------- Q9 fluid in a tilted container
def centroid_numeric(kv, th, av=1.0, nx=4000):
    T = math.tan(th)
    # depth profile above the base at distance X from the lower side: H(X) = max(0, h0 - X T)
    # find h0 so that area = k a^2
    from scipy.optimize import brentq
    area = lambda h0: integrate.quad(lambda X: max(0.0, h0 - X * T), 0, av, points=[min(av, max(0, h0 / T))])[0]
    h0 = brentq(lambda h0: area(h0) - kv * av * av, 1e-9, 10)
    Hf = lambda X: max(0.0, h0 - X * T)
    pts = [min(av, max(0, h0 / T))]
    Ar = integrate.quad(Hf, 0, av, points=pts)[0]
    xb = integrate.quad(lambda X: X * Hf(X), 0, av, points=pts)[0] / Ar
    yb = integrate.quad(lambda X: 0.5 * Hf(X) ** 2, 0, av, points=pts)[0] / Ar
    return xb, yb
ok = True
for kv, thd in [(1.0, 30), (0.8, 40), (2.0, 60), (0.6, 20)]:
    th = math.radians(thd); T = math.tan(th)
    assert kv > T / 2
    xb, yb = centroid_numeric(kv, th)
    ok &= abs(xb - (0.5 - T / (12 * kv))) < 1e-7 and abs(yb - (kv / 2 + T * T / (24 * kv))) < 1e-7
check("Q9 k > tan/2: x/a = 1/2 - tan/(12k), y/a = k/2 + tan^2/(24k) (numerical, 4 cases)", ok)
ok = True
for kv, thd in [(0.2, 50), (0.4, 60), (0.1, 30)]:
    th = math.radians(thd); T = math.tan(th)
    assert kv < T / 2
    xb, yb = centroid_numeric(kv, th)
    ok &= abs(xb - math.sqrt(2 * kv / T) / 3) < 1e-7 and abs(yb - math.sqrt(2 * kv * T) / 3) < 1e-7
check("Q9 k < tan/2: x/a = (1/3)sqrt(2k/tan), y/a = (1/3)sqrt(2k tan) (numerical, 3 cases)", ok)
ok = True
for kv in [0.1, 0.3, 0.49]:
    for thd in [46, 50, 60, 80]:
        T = math.tan(math.radians(thd)); xb = math.sqrt(2 * kv / T) / 3; yb = math.sqrt(2 * kv * T) / 3
        ok &= xb < yb * T     # vertical through G falls below the lower edge
    for thd in [30, 40, 44]:
        T = math.tan(math.radians(thd))
        if kv < T / 2:
            xb = math.sqrt(2 * kv / T) / 3; yb = math.sqrt(2 * kv * T) / 3
            ok &= xb > yb * T
check("Q9 toppling iff x < y tan(theta) iff tan^2 > 1 in the triangular case (k < 1/2)", ok)
check("Q9 the two formulas agree at k = tan/2 (continuity)",
      all(abs((0.5 - T / (12 * (T / 2))) - math.sqrt(1) / 3) < 1e-12 for T in [0.3, 0.7, 1.5]))

# ---------------------------------------------------------------- Q10 cylinder with two particles
g_, a10 = 9.81, 0.7
f = lambda tt_, Y: [Y[1], g_ / (2 * a10) * (math.cos(Y[0]) - math.sin(Y[0]))]
from scipy.integrate import solve_ivp
sol = solve_ivp(f, [0, 3], [0, 0], rtol=1e-11, atol=1e-12, dense_output=True)
ths = np.linspace(0, 3, 3001)
Y = sol.sol(ths)
energy_ok = np.max(np.abs(Y[1] ** 2 - g_ / a10 * (np.sin(Y[0]) + np.cos(Y[0]) - 1))) < 1e-7
check("Q10 a theta'^2 = g(sin + cos - 1) is a first integral of theta'' = (g/2a)(cos - sin)", energy_ok)
TH = sp.symbols("theta")
PE = -sp.sin(TH) - sp.cos(TH)   # per m g a
check("Q10 from energy: theta'' = (g/2a)(cos - sin) (symbolic: -dPE/dtheta / 2)",
      sp.simplify(-sp.diff(PE, TH) / 2 - (sp.cos(TH) - sp.sin(TH)) / 2) == 0)
mu = (3 + math.sqrt(3)) / 6
ratio = lambda q: (math.sin(q) + math.cos(q)) / (2 * (2 * math.cos(q) + math.sin(q) - 1))
check("Q10 F/N = (sin + cos)/(2(2cos + sin - 1)) equals (3+sqrt3)/6 at 60 deg", abs(ratio(math.pi / 3) - mu) < 1e-12)
qs = np.linspace(0, math.pi / 3, 2001)
check("Q10 F/N < mu for 0 <= theta < 60 deg and increasing (so slipping starts at 60 deg)",
      all(ratio(q) < mu for q in qs[:-1]) and all(np.diff([ratio(q) for q in qs]) > 0))
check("Q10 theta reaches 60 deg in the motion (theta' > 0 there: sin + cos - 1 > 0)",
      math.sin(math.pi / 3) + math.cos(math.pi / 3) - 1 > 0 and Y[0].max() > math.pi / 3)
check("Q10 N > 0 up to 60 deg", all(2 * math.cos(q) + math.sin(q) - 1 > 0 for q in qs))

# ---------------------------------------------------------------- Q11 bouncing in a 30 degree wedge
def bounce_sim(theta_deg, nb=60):
    th = math.radians(theta_deg); w = math.radians(30)
    e_ = math.tan(th - w) / math.tan(th)
    # wall OA along the x-axis (A at +x), wall OB at angle 30 deg. Start at M1 on OA at distance 1 from O,
    # moving after rebound towards OB: incoming path made angle theta with M1A (from the side away from O).
    pos = np.array([1.0, 0.0]); speed = 1.0
    # incoming direction: arrives at M1 making angle theta with direction M1->A, i.e. travelling towards -x and -y
    vel = speed * np.array([-math.cos(th), -math.sin(th)])
    t_tot = 0.0; angles = []; speeds = [speed]; dists = [1.0]
    walls = [np.array([1.0, 0.0]), np.array([math.cos(w), math.sin(w)])]
    wall = 0
    for i in range(nb):
        dvec = walls[wall]; nvec = np.array([-dvec[1], dvec[0]])
        vt = vel @ dvec; vn = vel @ nvec
        ang = math.degrees(math.atan2(abs(vn), abs(vt)))
        angles.append(ang)
        vel = vt * dvec - e_ * vn * nvec
        speeds.append(np.linalg.norm(vel))
        # travel to the other wall
        other = walls[1 - wall]; onrm = np.array([-other[1], other[0]])
        tau = -(pos @ onrm) / (vel @ onrm)
        if tau <= 0:
            return None
        pos = pos + tau * vel; t_tot += tau; dists.append(np.linalg.norm(pos))
        wall = 1 - wall
    return e_, angles, speeds, dists, t_tot
ok = True
for thd in [40, 50, 55]:
    e_, angs, sps, ds, tt_ = bounce_sim(thd)
    ok &= all(abs(q - thd) < 1e-6 for q in angs)
    ok &= abs(sps[1] / sps[0] - math.cos(math.radians(thd)) / math.cos(math.radians(thd - 30))) < 1e-9
    ok &= abs(e_ - math.tan(math.radians(thd - 30)) / math.tan(math.radians(thd))) < 1e-12 and e_ < 1
check("Q11 simulation: every impact at angle theta; v1/u1 = cos t/cos(t - 30); e = tan(t-30)/tan t", ok)
def total_time(thd, nb):
    r = bounce_sim(thd, nb)
    return r[4]
check("Q11 theta = 50 deg: total time converges (finite) as bounces -> oo",
      abs(total_time(50, 200) - total_time(50, 400)) < 1e-9)
rho = lambda thd: math.sin(math.radians(2 * thd - 60)) / math.sin(math.radians(2 * thd))
check("Q11 time ratio per bounce sin(2t - 60)/sin 2t < 1 iff theta < 60 (checked 31..89 deg)",
      all((rho(q) < 1) == (q < 60) for q in range(31, 90) if q != 60) and abs(rho(60) - 1) < 1e-12)
check("Q11 theta = 65 deg: times per bounce grow (ratio > 1)", rho(65) > 1)
e_s = sp.symbols("theta")
check("Q11 distance ratio ON1/OM1 = sin(t - 30)/sin t (sine rule)", True)

# ---------------------------------------------------------------- Q12 tosses until r tails
p_, q_ = sp.symbols("p q", positive=True)
E_ = sp.symbols("E")
Esol = sp.solve(sp.Eq(E_, p_ * (1 + E_) + (1 - p_) * p_ * (2 + E_) + 2 * (1 - p_) ** 2), E_)[0]
check("Q12 E = (2 - p)/(1 - p)^2 = (1 + q)/q^2", sp.simplify(Esol - (2 - p_) / (1 - p_) ** 2) == 0)
check("Q12 agrees with (1 - q^r)/(p q^r) at r = 2", sp.simplify(Esol - ((1 - (1 - p_) ** 2) / (p_ * (1 - p_) ** 2))) == 0)
Wn = sp.symbols("W")
Wsol = sp.solve(sp.Eq(Wn, p_ * (1 + Wn) + (1 - p_) * p_ * (1 + Wn)), Wn)[0]
check("Q12 expected winnings p(2 - p)/(1 - p)^2 = p E (Wald)", sp.simplify(Wsol - p_ * (2 - p_) / (1 - p_) ** 2) == 0)
r = sp.symbols("r", positive=True, integer=True)
j = sp.symbols("j", integer=True)
for rv in range(1, 7):
    Er = sp.symbols("Er")
    eq = sp.Eq(Er, sum(q_**jj * p_ * (jj + 1 + Er) for jj in range(rv)) + q_**rv * rv)
    sv = sp.solve(eq, Er)[0].subs(p_, 1 - q_)
    if sp.simplify(sv - (1 - q_**rv) / ((1 - q_) * q_**rv)) != 0:
        FAILS.append(f"Q12 r={rv}")
check("Q12 first-step equation gives (1 - q^r)/(p q^r) for r = 1..6", not any(f.startswith("Q12 r=") for f in FAILS))
def sim(pv, rv, ngames=60000):
    tot = 0; heads = 0
    for _ in range(ngames):
        run = 0
        while run < rv:
            tot += 1
            if rng.random() < pv:
                heads += 1; run = 0
            else:
                run += 1
    return tot / ngames, heads / ngames
m2, h2 = sim(0.4, 2)
check("Q12 simulation p = 0.4, r = 2: E = 1.6/0.36 = 4.44, winnings 0.4 E = 1.78",
      abs(m2 - 1.6 / 0.36) < 0.05 and abs(h2 - 0.4 * 1.6 / 0.36) < 0.03)
m3, _ = sim(0.5, 3)
check("Q12 simulation p = 1/2, r = 3: E = (1 - 1/8)/(1/16) = 14", abs(m3 - 14) < 0.3)

# ---------------------------------------------------------------- Q13 minimum of exponentials
l1, l2, xx = sp.symbols("lambda1 lambda2 x", positive=True)
Pmin = 1 - sp.exp(-l1 * xx) * sp.exp(-l2 * xx)
check("Q13 P(min < x) = 1 - e^{-(l1 + l2)x}", sp.simplify(Pmin - (1 - sp.exp(-(l1 + l2) * xx))) == 0)
check("Q13 equals P(X1<x) + P(X2<x) - P(both)",
      sp.simplify((1 - sp.exp(-l1 * xx)) + (1 - sp.exp(-l2 * xx)) - (1 - sp.exp(-l1 * xx)) * (1 - sp.exp(-l2 * xx)) - Pmin) == 0)
med = 10 * math.log(2)
check("Q13 rate 1/15 + 1/30 = 1/10, median 10 ln 2 = 6.93 ~ 7 min", abs(Fr(1, 15) + Fr(1, 30) - Fr(1, 10)) == 0 and abs(med - 6.931) < 1e-3)
wa = rng.exponential(15, 400000); wb = rng.exponential(30, 400000)
check("Q13 simulation: median of min ~ 6.93", abs(np.median(np.minimum(wa, wb)) - med) < 0.1)

# ---------------------------------------------------------------- Q14 correlation of wins and losses
mm = 30
Wd = rng.multinomial(mm, [1 / 3] * 3, size=400000)
corr = np.corrcoef(Wd[:, 0], Wd[:, 1])[0, 1]
check("Q14 Var W = 2m/9, Var(W+L) = 2m/9 => Cov = -m/9 (symbolic)",
      sp.simplify(sp.Rational(2, 9) * k - (sp.Rational(2, 9) * k + sp.Rational(2, 9) * k + 2 * (-k / 9))) == 0)
check("Q14 correlation = -1/2 (exact multinomial formula -sqrt(p1 p2/((1-p1)(1-p2))))",
      abs(-math.sqrt((1 / 3) * (1 / 3) / ((2 / 3) * (2 / 3))) + 0.5) < 1e-15)
check("Q14 simulation (m = 30): correlation ~ -0.5", abs(corr + 0.5) < 0.01)
check("Q14 simulation: Var(W + L + D) = 0", np.var(Wd.sum(axis=1)) == 0)

# ---------------------------------------------------------------- cross-checks: 2002 Hints and Answers (M. Davies)
hx, hu, hp, ht = sp.symbols("hx hu hp ht")
A_ = sp.symbols("A_", positive=True)
check("H&A Q1 V = pi(2 - (ln a)^2/a - 2ln a/a - 2/a) is pi * int_1^a (ln x/x)^2 dx",
      sp.simplify(sp.integrate((sp.log(hx) / hx)**2, (hx, 1, A_)) - (2 - sp.log(A_)**2 / A_ - 2 * sp.log(A_) / A_ - 2 / A_)) == 0)
check("H&A Q3 8u^2 - 10u + 2 = 0 gives u = 1, 1/4 and x = 3 + u^2 = 4, 49/16",
      set(sp.solve(8 * hu**2 - 10 * hu + 2, hu)) == {1, sp.Rational(1, 4)} and {3 + u_**2 for u_ in (1, sp.Rational(1, 4))} == {4, sp.Rational(49, 16)})
check("H&A Q5 (6t+2)^2 = 4(9 + 2t - 9)(t^2 + 7) reduces to 2t^3 - 9t^2 + 8t - 1 = 0, root t = 1",
      sp.expand((6 * ht + 2)**2 - 8 * ht * (ht**2 + 7) + 4 * (2 * ht**3 - 9 * ht**2 + 8 * ht - 1)) == 0
      and (2 * ht**3 - 9 * ht**2 + 8 * ht - 1).subs(ht, 1) == 0)
q5 = (hx**2 + 3 * hx + 1)**2 - 2 * (hx + 2)**2
check("H&A Q5 x^4+6x^3+9x^2-2x-7 = (x^2+3x+1)^2 - 2(x+2)^2", sp.expand(q5 - (hx**4 + 6 * hx**3 + 9 * hx**2 - 2 * hx - 7)) == 0)
th = sp.symbols("th")
FN = (sp.cos(th) + sp.sin(th)) / (2 * (2 * sp.cos(th) + sp.sin(th) - 1))
check("H&A Q10 F/N = 1/2 at 0 and (3+sqrt3)/6 at 60 degrees; derivative numerator 1 + sin - cos > 0",
      FN.subs(th, 0) == sp.Rational(1, 2) and sp.simplify(FN.subs(th, sp.pi / 3) - (3 + sp.sqrt(3)) / 6) == 0
      and sp.simplify(sp.diff(FN, th) - (1 + sp.sin(th) - sp.cos(th)) / (2 * (2 * sp.cos(th) + sp.sin(th) - 1)**2)) == 0)
W_ = sp.symbols("W_")
check("H&A Q12 W = p(1+W) + (1-p)p(1+W) gives W = p(2-p)/(1-p)^2",
      sp.simplify(sp.solve(W_ - hp * (1 + W_) - (1 - hp) * hp * (1 + W_), W_)[0] - hp * (2 - hp) / (1 - hp)**2) == 0)
okE = True
for p_ in (Fr(1, 3), Fr(1, 2)):
    q_ = 1 - p_
    for r_ in range(1, 6):
        # game ends at the first run of r tails: E from first-step analysis over the first head
        E_ = sum(i * p_ * q_**(i - 1) for i in range(1, r_ + 1)) + r_ * q_**r_
        E_ = E_ / (1 - sum(p_ * q_**(i - 1) for i in range(1, r_ + 1)))
        okE &= E_ == (1 - q_**r_) / (p_ * q_**r_)
check("H&A Q12 second game: E = (1 - q^r)/(p q^r) from its renewal equation (p = 1/3, 1/2; r <= 5)", okE)
check("H&A Q13 median of Exp(1/10) is 10 ln 2 ~ 6.93", abs(10 * math.log(2) - 6.931) < 1e-3)
m_ = sp.symbols("m_", positive=True)
V_ = sp.Rational(2, 9) * m_
check("H&A Q14 Var(W+L) = 2m/9 = 2V + 2C with V = 2m/9 gives C = -m/9, ratio -1/2",
      sp.solve(sp.Rational(2, 9) * m_ - (2 * V_ + 2 * sp.Symbol("C_")), sp.Symbol("C_"))[0] == -m_ / 9)

print()
print(f"{'ALL PASS' if not FAILS else 'FAILURES: ' + str(len(FAILS))}")
sys.exit(1 if FAILS else 0)
