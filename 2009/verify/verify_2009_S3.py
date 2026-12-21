"""Independent checks of the answers in the 2009 STEP III mark scheme.

Run:  python3 2009/verify/verify_2009_S3.py
Each check prints PASS/FAIL; the script exits non-zero if any check fails.
"""
import cmath
import math
import sys

import mpmath as mp
import numpy as np
import sympy as sp
from scipy import integrate

FAILS = []
rng = np.random.default_rng(2009)


def check(name, cond):
    print(("PASS  " if cond else "FAIL  ") + name)
    if not cond:
        FAILS.append(name)


# ---------------- Q1 ----------------
s, t, u, v, m, n, c, r, lam = sp.symbols("s t u v m n c r lambda")


def x_cross(x1, y1, x2, y2):
    return sp.together(x1 - y1 * (x2 - x1) / (y2 - y1))


p = (m - n) * s * v / (m * s - n * v)
q = (m - n) * t * u / (m * t - n * u)
check("Q1 p from line SV", sp.simplify(x_cross(s, m * s, v, n * v) - p) == 0)
check("Q1 q from line UT", sp.simplify(x_cross(u, n * u, t, m * t) - q) == 0)
check("Q1 quadratic", sp.expand(lam**2 + (m * lam - c) ** 2 - r**2 - ((1 + m**2) * lam**2 - 2 * m * c * lam + c**2 - r**2)) == 0)
ok = True
for _ in range(200):
    mv, nv, cv = rng.uniform(-3, 3, 3)
    rv = abs(cv) + rng.uniform(0.2, 3)  # origin inside the circle, so both lines meet it twice
    sv, tv = np.roots([1 + mv**2, -2 * mv * cv, cv**2 - rv**2])
    uv_, vv_ = np.roots([1 + nv**2, -2 * nv * cv, cv**2 - rv**2])
    pv = (mv - nv) * sv * vv_ / (mv * sv - nv * vv_)
    qv = (mv - nv) * tv * uv_ / (mv * tv - nv * uv_)
    ok &= abs(pv + qv) < 1e-7 * (1 + abs(pv))
    ok &= abs(sv * tv - (cv**2 - rv**2) / (1 + mv**2)) < 1e-9 and abs(sv + tv - 2 * mv * cv / (1 + mv**2)) < 1e-9
check("Q1 st, s+t and p+q=0 for 200 random circles", ok)

# ---------------- Q2 ----------------
x = sp.symbols("x")
a = sp.symbols("a0:8")
y = sum(a[i] * x**i for i in range(8))
ode = sp.Poly(sp.expand(x * sp.diff(y, x, 2) - sp.diff(y, x) + 4 * x**3 * y), x)
check("Q2 coefficients of x^0..x^3", [ode.coeff_monomial(x**k) for k in range(4)] == [-a[1], 0, 3 * a[3], 8 * a[4] + 4 * a[0]])
for name, fn, a0, a2 in (("cos", sp.cos(x**2), 1, 0), ("sin", sp.sin(x**2), 0, 1)):
    co = [a0, 0, a2, 0] + [0] * 37
    for k in range(4, 41):
        co[k] = -sp.Rational(4, k * (k - 2)) * co[k - 4]
    ser = sp.Poly(sp.series(fn, x, 0, 41).removeO(), x)
    check(f"Q2 recurrence gives {name}(x^2) to x^40", all(ser.coeff_monomial(x**k) == co[k] for k in range(41)))
    check(f"Q2 {name}(x^2) satisfies the ODE", sp.simplify(x * sp.diff(fn, x, 2) - sp.diff(fn, x) + 4 * x**3 * fn) == 0)

# ---------------- Q3 ----------------
tt = sp.symbols("t")
f = tt / (sp.exp(tt) - 1)
fp = ((1 - tt) * sp.exp(tt) - 1) / (sp.exp(tt) - 1) ** 2
check("Q3 f' formula", sp.simplify(sp.diff(f, tt) - fp) == 0)
check("Q3 limits 1 and -1/2", sp.limit(f, tt, 0) == 1 and sp.limit(fp, tt, 0) == -sp.Rational(1, 2))
g = f + tt / 2
check("Q3 g even", sp.simplify((g - g.subs(tt, -tt)).rewrite(sp.exp)) == 0)
grid = [z for z in np.linspace(-20, 20, 4001) if abs(z) > 1e-3]
check("Q3 e^t(1-t) <= 1 and f' < 0 on grid", all(math.exp(z) * (1 - z) <= 1 for z in grid) and all((1 - z) * math.exp(z) - 1 < 0 for z in grid))
check("Q3 asymptotes y=0, y=-t", abs(float(f.subs(tt, 40))) < 1e-12 and abs(float(f.subs(tt, -40)) - 40) < 1e-12)

# ---------------- Q4 ----------------
S, T, pp, qq, aa, bb = sp.symbols("s t p q a b", positive=True)


def L(expr):
    return sp.laplace_transform(expr, T, S, noconds=True)


F = L(sp.sin(T))
check("Q4 (iv) L[sin] = 1/(s^2+1)", sp.simplify(F - 1 / (S**2 + 1)) == 0)
h = T**2 + sp.sin(3 * T)
H = L(h)
check("Q4 (i) shift", sp.simplify(L(sp.exp(-2 * T) * h) - H.subs(S, S + 2)) == 0)
check("Q4 (ii) scale", sp.simplify(L(h.subs(T, 5 * T)) - H.subs(S, S / 5) / 5) == 0)
check("Q4 (iii) derivative", sp.simplify(L(sp.diff(h + sp.cos(T), T)) - (S * L(h + sp.cos(T)) - 1)) == 0)
ok = True
for sv, pv, qv in rng.uniform(0.3, 3, (25, 3)):
    num = integrate.quad(lambda z: math.exp(-(sv + pv) * z) * math.cos(qv * z), 0, 80 / (sv + pv), limit=500)[0]
    ok &= abs(num - (sv + pv) / ((sv + pv) ** 2 + qv**2)) < 1e-8
check("Q4 L[e^-pt cos qt] = (s+p)/((s+p)^2+q^2), 25 random cases", ok)

# ---------------- Q5 ----------------
roots = np.roots([1, -1, -0.5, -1 / 6])
X, Y, Z = roots
Sn = lambda k: X**k + Y**k + Z**k
check("Q5 S1,S2,S3 = 1,2,3", all(abs(Sn(k) - k) < 1e-10 for k in (1, 2, 3)))
check("Q5 e2 = -1/2, xyz = 1/6", abs(Y * Z + Z * X + X * Y + 0.5) < 1e-12 and abs(X * Y * Z - 1 / 6) < 1e-12)
check("Q5 mixed terms = -1", abs(X * X * (Y + Z) + Y * Y * (X + Z) + Z * Z * (X + Y) + 1) < 1e-10)
check("Q5 recurrence n<=25", all(abs(Sn(k + 1) - Sn(k) - Sn(k - 1) / 2 - Sn(k - 2) / 6) < 1e-9 * (1 + abs(Sn(k))) for k in range(2, 26)))
xs = sp.symbols("x")
yz = 1 / (6 * xs)
ypz = -1 / (2 * xs) - 1 / (6 * xs**2)
alt = xs**2 * ypz + yz * ypz + xs * (ypz**2 - 2 * yz) + 1
check("Q5 alternative gives 6x^3-6x^2-3x-1", sp.rem(sp.together(alt).as_numer_denom()[0], 6 * xs**3 - 6 * xs**2 - 3 * xs - 1, xs) == 0)

# ---------------- Q6 ----------------
ok = True
for _ in range(1000):
    al, be, ga, de = np.sort(rng.uniform(0, 2 * math.pi, 4))
    d = lambda a1, a2: abs(cmath.exp(1j * a1) - cmath.exp(1j * a2))
    ok &= abs(d(be, al) - 2 * math.sin((be - al) / 2)) < 1e-12
    ok &= abs(d(al, be) * d(ga, de) + d(be, ga) * d(al, de) - d(al, ga) * d(be, de)) < 1e-12
check("Q6 chord formula and Ptolemy for 1000 random quadruples", ok)
al, be, ga, de = sp.symbols("alpha beta gamma delta")
sn = lambda z: sp.sin(z / 2)
ident = sn(be - al) * sn(de - ga) + sn(ga - be) * sn(de - al) - sn(ga - al) * sn(de - be)
check("Q6 identity symbolically", sp.simplify(ident.rewrite(sp.exp).expand()) == 0)

if FAILS:
    print(f"\n{len(FAILS)} FAILED")
    sys.exit(1)
print("\nall checks pass")
