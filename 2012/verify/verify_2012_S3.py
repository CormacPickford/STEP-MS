"""Independent checks of every answer in the 2012 STEP III mark scheme.

Run:  python3 2012/verify/verify_2012_S3.py
Each check prints PASS/FAIL; the script exits non-zero if any check fails.
"""
import math
import sys

import mpmath as mp
import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp

FAILS = []
rng = np.random.default_rng(2012)
mp.mp.dps = 30
sqrt13 = sp.sqrt(13)


def check(name, cond):
    print(("PASS  " if cond else "FAIL  ") + name)
    if not cond:
        FAILS.append(name)


x, t, a, k, m, c = sp.symbols("x t a k m c", real=True)

# ---------------------------------------------------------------- Q1
y = sp.Function("y")(x)
n = sp.symbols("n")
z = y**n * y.diff(x) ** 2
rhs = y ** (n - 1) * y.diff(x) * (n * y.diff(x) ** 2 + 2 * y * y.diff(x, 2))
check("Q1 stem: dz/dx", sp.simplify(sp.powsimp(sp.expand(z.diff(x) - rhs), force=True)) == 0)
Y = (sp.Rational(3, 8) * x**2 + 1) ** sp.Rational(2, 3)
res = Y.diff(x) ** 2 + 2 * Y * Y.diff(x, 2) - sp.sqrt(Y)
check("Q1(i) solution satisfies the ODE and initial conditions",
      all(abs(sp.N(res.subs(x, v), 30)) < 1e-25 for v in (0, sp.Rational(1, 3), 2, -5))
      and Y.subs(x, 0) == 1 and Y.diff(x).subs(x, 0) == 0)
Y2 = sp.exp(x**2 / 2)
check("Q1(ii) y = exp(x^2/2)", sp.simplify(Y2.diff(x) ** 2 - Y2 * Y2.diff(x, 2) + Y2**2) == 0
      and Y2.subs(x, 0) == 1 and Y2.diff(x).subs(x, 0) == 0)

# ---------------------------------------------------------------- Q2
ok = True
for nn in range(1, 7):
    prod = (1 - x)
    for r in range(nn + 1):
        prod *= (1 + x ** (2**r))
    ok &= sp.expand(prod - (1 - x ** (2 ** (nn + 1)))) == 0
check("Q2(i) product telescopes to 1 - x^(2^(n+1)), n = 1..6", ok)
for v in (mp.mpf("0.7"), mp.mpf("-0.8"), mp.mpf("0.3")):
    s1 = mp.log(1 - v) + mp.fsum(mp.log(1 + v ** (2**r)) for r in range(14))
    s2 = mp.fsum(2**r * v ** (2**r - 1) / (1 + v ** (2**r)) for r in range(14)) - 1 / (1 - v)
    s3 = mp.fsum((-2**r * v ** (2**r - 1) + 2 ** (r + 1) * v ** (2 ** (r + 1) - 1)) / (1 - v ** (2**r) + v ** (2 ** (r + 1)))
                 for r in range(14))
    s4 = mp.log(1 + v + v * v) + mp.fsum(mp.log(1 - v ** (2**r) + v ** (2 ** (r + 1))) for r in range(14))
    check(f"Q2 both series and both log identities at x = {v}",
          max(abs(s1), abs(s2), abs(s4), abs(-s3 - (1 + 2 * v) / (1 + v + v * v))) < 1e-25)
ok = True
for nn in range(0, 5):
    prod = 1 + x + x**2
    for r in range(nn + 1):
        prod *= (1 - x ** (2**r) + x ** (2 ** (r + 1)))
    ok &= sp.expand(prod - (1 + x ** (2 ** (nn + 1)) + x ** (2 ** (nn + 2)))) == 0
check("Q2(ii) alternative: finite product = 1 + x^(2^(n+1)) + x^(2^(n+2))", ok)

# ---------------------------------------------------------------- Q3
check("Q3 elimination gives x^4 - 8x^2 + 12x + 16 - k",
      sp.expand((k - (4 - x**2) ** 2) - 12 * x + (x**4 - 8 * x**2 + 12 * x + 16 - k)) == 0)
roots = [sp.Integer(1), (-1 + sqrt13) / 2, (-1 - sqrt13) / 2]
check("Q3 roots of a^3 - 4a + 3", all(sp.expand(r**3 - 4 * r + 3) == 0 for r in roots))
ks = [sp.expand(-4 * r**2 + 9 * r + 16) for r in roots]
check("Q3 values of k: 21, 13 sqrt13/2 - 5/2, -13 sqrt13/2 - 5/2",
      ks == [21, sp.expand(13 * sqrt13 / 2 - sp.Rational(5, 2)), sp.expand(-13 * sqrt13 / 2 - sp.Rational(5, 2))])
ok = all(sp.expand((x - r) ** 2 * (x**2 + 2 * r * x + 3 * r**2 - 8) - (x**4 - 8 * x**2 + 12 * x + 16 - kk)) == 0
         for r, kk in zip(roots, ks))
check("Q3 double-root factorisation for each a", ok)


def case(kk, mm):
    if kk < 0:
        return "a"
    if 0 < kk < 16 and kk / mm < 2:
        return "b"
    if kk > 16 and kk / mm > 2:
        return "c"
    if kk > 16 and kk / mm < 2:
        return "d"
    return "?"


check("Q3 cases for m = 12 are d, d, a", [case(float(v), 12) for v in ks] == ["d", "d", "a"])


def meet(av):
    mm = 4 * av * (4 - av * av)
    kk = mm * av + (4 - av * av) ** 2
    disc = 8 - 2 * av * av
    other = [] if disc < 0 else [-av - math.sqrt(disc), -av + math.sqrt(disc)]
    quad = lambda s: (1 if 4 - s * s > 0 else 4) if s > 0 else (2 if 4 - s * s > 0 else 3)
    return mm, kk, quad(av), [quad(s) for s in other]


for av, name, tq, oq in [(-2.3, "a", 3, []), (1.8, "b", 1, [3, 2]), (0.4, "c", 1, [3, 4]), (1.0, "d", 1, [3, 1])]:
    mm, kk, q0, qs = meet(av)
    check(f"Q3 sketch ({name}): sample touch point x = {av} realises the case, with the stated quadrants",
          mm > 0 and case(kk, mm) == name and q0 == tq and qs == oq)

# ---------------------------------------------------------------- Q4
S = lambda f: mp.nsum(f, [1, mp.inf])
check("Q4(i) 2e-1, 5e-1, 21e+1",
      abs(S(lambda j: (j + 1) / mp.factorial(j)) - (2 * mp.e - 1)) < 1e-20
      and abs(S(lambda j: (j + 1) ** 2 / mp.factorial(j)) - (5 * mp.e - 1)) < 1e-20
      and abs(S(lambda j: (2 * j - 1) ** 3 / mp.factorial(j)) - (21 * mp.e + 1)) < 1e-20)
s = mp.fsum(mp.mpf(j * j + 1) / (2**j * (j + 1) * (j + 2)) for j in range(200))
check("Q4(ii) sum = 12 - 16 ln 2", abs(s - (12 - 16 * mp.log(2))) < 1e-25)

# ---------------------------------------------------------------- Q5
r2 = sp.sqrt(2)
R = sp.Rational
pts = [
    (R(3, 5), R(4, 5), 1, "c"), (R(7, 5), R(1, 5), 2, "c"), (R(17, 13), R(7, 13), 2, "c"),
    (1, -r2, 3, "c"), (R(3, 5) + R(4, 5) * r2, R(4, 5) - R(3, 5) * r2, 3, "c"),
    (R(9, 5) + R(4, 5) * r2, R(12, 5) - R(3, 5) * r2, 11, "c"),
    (R(39, 5) + R(12, 5) * r2, R(36, 5) + R(13, 5) * r2, 7, "h"),
]
ok = all(sp.expand(px**2 + (py**2 if kind == "c" else -py**2) - val) == 0 for px, py, val, kind in pts)
check("Q5 every quoted point lies on its curve", ok)
th, mm_ = sp.symbols("theta m", positive=True)
check("Q5(i)(b) the expression simplifies to 1 + m",
      sp.simplify((sp.cos(th) + sp.sqrt(mm_) * sp.sin(th)) ** 2 + (sp.sin(th) - sp.sqrt(mm_) * sp.cos(th)) ** 2 - 1 - mm_) == 0)

# ---------------------------------------------------------------- Q6
ok = True
for p in np.r_[np.linspace(-6, 6, 1201)]:
    for r in np.roots([1, p, 1]):
        ok &= abs(r.imag) < 1e-7 and abs(r.real) > 0 or abs(abs(r) - 1) < 1e-7
    for r in np.roots([p, 1, 1]) if abs(p) > 1e-9 else [-1 + 0j]:
        ok &= (abs(r.imag) < 1e-7 and abs(r.real) > 1e-9) or (abs(abs(r + 1) - 1) < 1e-6 and abs(r) > 1e-9)
    if abs(p) > 1e-9:
        for r in np.roots([p, p * p, 2]):
            onaxis = abs(r.imag) < 1e-7 and (r.real < 0 or r.real >= 2 - 1e-6)
            oncurve = abs(r.real**3 + r.real * r.imag**2 + 1) < 1e-6
            ok &= onaxis or oncurve
check("Q6 every root for 1201 values of p lies on the stated loci", bool(ok))
ok = True
for xv in (-7.0, -0.4, 0.3, 5.0):
    p = -(xv + 1) / xv**2
    ok &= abs(p * xv**2 + xv + 1) < 1e-10
for ang in np.linspace(0.05, 2 * np.pi - 0.05, 50):
    zz = -1 + np.exp(1j * ang)
    if abs(zz) < 1e-3:
        continue
    p = -1 / (2 * zz.real) if abs(zz.imag) > 1e-9 else -(zz.real + 1) / zz.real**2
    ok &= abs(p * zz**2 + zz + 1) < 1e-8
for xv in (-5.0, -0.3, 2.0, 7.0):
    disc = xv**4 - 8 * xv
    ok &= disc >= 0
    p = (-xv**2 + math.sqrt(disc)) / (2 * xv)
    ok &= abs(p * xv**2 + p**2 * xv + 2) < 1e-8
for xv in (-0.999, -0.7, -0.3, -0.05):
    zz = complex(xv, math.sqrt(-(xv**3 + 1) / xv))
    p = -2 * xv
    ok &= abs(p * zz**2 + p**2 * zz + 2) < 1e-8
ok &= all(v**4 - 8 * v < 0 for v in (0.1, 1.0, 1.99))
check("Q6 every point of each locus is a root for some real p; origin and (0,2) excluded", bool(ok))

# ---------------------------------------------------------------- Q7
Af, Bf = sp.symbols("A B")
yy = Af * sp.exp(-t) + Bf * sp.exp(-6 * t)
zz = Af / 2 * sp.exp(-t) - 2 * Bf * sp.exp(-6 * t)
check("Q7 general solution satisfies both equations",
      sp.simplify(yy.diff(t) + 2 * (yy - zz)) == 0 and sp.simplify(zz.diff(t) + yy.diff(t) + 3 * zz) == 0
      and sp.simplify(yy.diff(t, 2) + 7 * yy.diff(t) + 6 * yy) == 0)
s1 = sp.solve([zz.subs(t, 0), yy.subs(t, 0) - 5], [Af, Bf])
check("Q7(i) A = 4, B = 1", s1 == {Af: 4, Bf: 1})
E = sp.E
s2 = sp.solve([zz.subs(t, 0) - c, zz.subs(t, 1) - c], [Af, Bf])
z2 = c * (E**6 - 1) / (E**5 - 1) * sp.exp(-t) - c * E**5 * (E - 1) / (E**5 - 1) * sp.exp(-6 * t)
check("Q7(ii) z2", all(abs(sp.N((zz.subs(s2) - z2).subs({c: 3, t: v}), 30)) < 1e-25 for v in (0, 0.5, 1, 2)))
cv = 2 * mp.e * (mp.e**5 - 1) / ((mp.e - 1) * (mp.e**6 - 1))
ok = abs(cv - (2 / (1 - mp.exp(-1)) - 2 / (1 - mp.exp(-6)))) < 1e-25
for tv in (mp.mpf(0), mp.mpf("0.4"), mp.mpf(1)):
    total = mp.fsum(2 * mp.exp(-(tv + j)) - 2 * mp.exp(-6 * (tv + j)) for j in range(90))
    value = cv * (mp.e**6 - 1) / (mp.e**5 - 1) * mp.exp(-tv) - cv * mp.e**5 * (mp.e - 1) / (mp.e**5 - 1) * mp.exp(-6 * tv)
    ok &= abs(total - value) < 1e-25
check("Q7(iii) value of c and the series identity on [0, 1]", bool(ok))

# ---------------------------------------------------------------- Q8
F = [0, 1]
for _ in range(80):
    F.append(F[-1] + F[-2])
check("Q8(i) both sides are -1", F[0] * F[3] - F[1] * F[2] == -1 == F[2] * F[5] - F[3] * F[4])
check("Q8(ii) value is (-1)^(n+1)", all(F[j] * F[j + 3] - F[j + 1] * F[j + 2] == (-1) ** (j + 1) for j in range(70)))
check("Q8(iii) arctan identity",
      all(abs(mp.atan(mp.mpf(1) / F[2 * r]) - mp.atan(mp.mpf(1) / F[2 * r + 1]) - mp.atan(mp.mpf(1) / F[2 * r + 2])) < 1e-25
          for r in range(1, 30)))
check("Q8(iii) sum = pi/4", abs(mp.fsum(mp.atan(mp.mpf(1) / F[2 * r + 1]) for r in range(1, 39)) - mp.pi / 4) < 1e-14)

# ---------------------------------------------------------------- Q9
m1, m2, g, r, I, P, C, acc, T1, T2 = sp.symbols("m1 m2 g r I P C a T1 T2")
for couple in (0, C):
    sol = sp.solve([m1 * g - T1 - m1 * acc, T2 - m2 * g - m2 * acc, (T1 - T2) * r - couple - I * acc / r, P - T1 - T2],
                   [T1, T2, acc, I], dict=True)
    want = ((((m1 + m2) * P - 4 * m1 * m2 * g) * r**2 - (m1 - m2) * couple * r) / ((m1 + m2) * g - P))
    check(f"Q9 moment of inertia with couple {couple}", any(sp.simplify(sl[I] - want) == 0 for sl in sol))

# ---------------------------------------------------------------- Q10
ph = sp.symbols("phi")
M, G, A = sp.symbols("m g a", positive=True)
lam = sp.symbols("lambda")
energy_stop = sp.Eq(-M * G * A + lam * A**2 / (2 * A),
                    lam * (2 * A * sp.cos(sp.pi / 3) - A) ** 2 / (2 * A) - M * G * A * sp.cos(2 * sp.pi / 3))
check("Q10 lambda = 3mg", sp.solve(energy_stop, lam) == [3 * M * G])
L = 3 * M * G
v2 = sp.solve(sp.Eq(-M * G * A + L * A / 2,
                    L * (2 * A * sp.cos(ph) - A) ** 2 / (2 * A) - M * G * A * sp.cos(2 * ph) + M * sp.Symbol("v2") / 2),
              sp.Symbol("v2"))[0]
check("Q10 m v^2/a = mg(-8cos^2 + 12cos - 4)",
      sp.simplify(sp.expand_trig(M * v2 / A - M * G * (-8 * sp.cos(ph) ** 2 + 12 * sp.cos(ph) - 4))) == 0)
Tn = L * (2 * A * sp.cos(ph) - A) / A
Rn = Tn * sp.cos(ph) - M * G * sp.cos(2 * ph) - M * v2 / A
check("Q10 R = mg(12cos^2 - 15cos + 5)",
      sp.simplify(sp.expand_trig(Rn - M * G * (12 * sp.cos(ph) ** 2 - 15 * sp.cos(ph) + 5))) == 0)
check("Q10 discriminant -15 and completed square", 15**2 - 4 * 12 * 5 == -15
      and sp.expand(12 * ((x - R(5, 8)) ** 2 + R(5, 192)) - (12 * x**2 - 15 * x + 5)) == 0)


def rhs_(tt, s):     # m = a = g = 1, position angle at the centre is 2 phi: 2 phi'' = tangential force
    f, w = s
    T = 3 * (2 * math.cos(f) - 1)
    return [w, (T * math.sin(f) - math.sin(2 * f)) / 2]


sol = solve_ivp(rhs_, (0, 30), [1e-4, 0.0], rtol=1e-11, atol=1e-13, max_step=0.01)
f_, w_ = sol.y
mask = np.abs(f_) < math.pi / 3 - 1e-3
Rnum = 3 * (2 * np.cos(f_) - 1) * np.cos(f_) - np.cos(2 * f_) - (2 * w_) ** 2
check("Q10 numerical integration of the motion reproduces R and comes to rest at phi = pi/3",
      np.max(np.abs(Rnum - (12 * np.cos(f_) ** 2 - 15 * np.cos(f_) + 5))[mask]) < 1e-6
      and abs(np.max(f_) - math.pi / 3) < 1e-3)

# ---------------------------------------------------------------- Q11
mv, Mv, Lv, gv, X, v2s = sp.symbols("m M L g x v2", positive=True)
len_mov = Lv - X / 2
pe = (-mv * gv * X - (2 * Mv * X / (2 * Lv)) * gv * X / 2
      - 2 * Mv * (1 - X / (2 * Lv)) * gv * (X + len_mov / 2))
ke = mv * v2s / 2 + (2 * Mv * len_mov / (2 * Lv)) * v2s / 2
V2 = sp.solve(sp.Eq(ke + pe, -2 * Mv * gv * Lv / 2), v2s)[0]
D = mv * Lv + Mv * Lv - Mv * X / 2
Nn = mv * Lv + Mv * Lv - Mv * X / 4
check("Q11 v^2", sp.simplify(V2 - 2 * gv * X * Nn / D) == 0)
accel = gv + Mv * gv * X * Nn / (2 * D**2)
check("Q11 acceleration = (1/2) d(v^2)/dx", sp.simplify(sp.diff(2 * gv * X * Nn / D, X) / 2 - accel) == 0)

# ---------------------------------------------------------------- Q12
for dim, exact in ((2, 1 / 9), (3, 1 / 16)):
    pts_ = rng.dirichlet(np.ones(dim + 1), 2_000_000)      # barycentric = distances to faces (height 1)
    mins = pts_.min(axis=1)
    check(f"Q12 E(min distance) in {dim}-D = {exact:.6f} (Monte Carlo, 2e6 points)", abs(mins.mean() - exact) < 3e-4)
    if dim == 2:
        hist, edges = np.histogram(mins, bins=20, range=(0, 1 / 3), density=True)
        mid = (edges[:-1] + edges[1:]) / 2
        check("Q12(i) density 6(1-3x)", np.max(np.abs(hist - 6 * (1 - 3 * mid))) < 0.05)
check("Q12 densities integrate to 1",
      sp.integrate(6 * (1 - 3 * x), (x, 0, R(1, 3))) == 1 and sp.integrate(12 * (1 - 4 * x) ** 2, (x, 0, R(1, 4))) == 1)

# ---------------------------------------------------------------- Q13
phi_ = lambda z_: mp.exp(-z_ * z_ / 2) / mp.sqrt(2 * mp.pi)
for lo, hi in ((-1, 2), (0.5, 3), (-2.5, -0.2)):
    num = mp.quad(lambda z_: z_ * phi_(z_), [lo, hi]) / (mp.ncdf(hi) - mp.ncdf(lo))
    f = (mp.exp(-mp.mpf(lo) ** 2 / 2) - mp.exp(-mp.mpf(hi) ** 2 / 2)) / (mp.sqrt(2 * mp.pi) * (mp.ncdf(hi) - mp.ncdf(lo)))
    check(f"Q13(i) truncated mean on ({lo}, {hi})", abs(num - f) < 1e-20)
for mu, sg in ((0, 1), (1.5, 2), (-3, 0.7)):
    mu, sg = mp.mpf(mu), mp.mpf(sg)
    dens = lambda v: phi_((v - mu) / sg) / sg
    mnum = mp.quad(lambda v: abs(v) * dens(v), [-mp.inf, 0, mu, mp.inf] if mu > 0 else [-mp.inf, mu, 0, mp.inf])
    m2 = mp.quad(lambda v: v * v * dens(v), [-mp.inf, mu, mp.inf])
    mf = mu * (1 - 2 * mp.ncdf(-mu / sg)) + sg * mp.sqrt(2 / mp.pi) * mp.exp(-mu**2 / (2 * sg**2))
    check(f"Q13(ii) E|X| and Var|X| (mu = {mu}, sigma = {sg})",
          abs(mnum - mf) < 1e-18 and abs((m2 - mnum**2) - (mu**2 + sg**2 - mf**2)) < 1e-18)

print()
print("All checks passed." if not FAILS else f"{len(FAILS)} FAILED: {FAILS}")
sys.exit(1 if FAILS else 0)
