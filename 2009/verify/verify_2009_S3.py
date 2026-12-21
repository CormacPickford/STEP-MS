"""Independent checks of the answers in the 2009 STEP III mark scheme.

Run:  python3 2009/verify/verify_2009_S3.py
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

# ---------------- Q7 ----------------
X7 = sp.symbols("x")
fs = [1 / (1 + X7**2)]
for _ in range(10):
    fs.append(sp.factor(sp.diff(fs[-1], X7)))
check("Q7 f1, f2", sp.simplify(fs[1] + 2 * X7 / (1 + X7**2) ** 2) == 0 and sp.simplify(fs[2] - (6 * X7**2 - 2) / (1 + X7**2) ** 3) == 0)
check("Q7 (i) n = 1..8", all(sp.cancel((1 + X7**2) * fs[k + 1] + 2 * (k + 1) * X7 * fs[k] + k * (k + 1) * fs[k - 1]) == 0 for k in range(1, 9)))
Ps = [sp.expand(sp.cancel((1 + X7**2) ** (k + 1) * fs[k])) for k in range(10)]
check("Q7 P0, P1, P2", Ps[0] == 1 and Ps[1] == -2 * X7 and sp.expand(Ps[2] - (6 * X7**2 - 2)) == 0)
check("Q7 degree n, leading (-1)^n (n+1)!", all(sp.Poly(Ps[k], X7).degree() == k and sp.Poly(Ps[k], X7).LC() == (-1) ** k * math.factorial(k + 1) for k in range(9)))
check("Q7 recurrence n <= 8", all(sp.expand(Ps[k + 1] - (1 + X7**2) * sp.diff(Ps[k], X7) + 2 * (k + 1) * X7 * Ps[k]) == 0 for k in range(9)))

# ---------------- Q8 ----------------
mp.mp.dps = 30
check("Q8 x^m (ln x)^n -> 0", all(abs(mp.mpf("1e-40") ** mm * mp.log(mp.mpf("1e-40")) ** nn) < mp.mpf("1e-25") for mm in (1, 3) for nn in (0, 2, 5)))
check("Q8 I_n closed form, m<=5, n<=6", all(
    abs(mp.quad(lambda z: z**mm * mp.log(z) ** nn, [0, 1]) - mp.mpf(-1) ** nn * mp.factorial(nn) / mp.mpf(mm + 1) ** (nn + 1)) < 1e-12
    for mm in range(1, 6) for nn in range(0, 7)))
check("Q8 int x^x = series", abs(mp.quad(lambda z: z**z, [0, 1]) - mp.nsum(lambda r_: (-1) ** (int(r_) - 1) * mp.mpf(r_) ** (-r_), [1, 40])) < 1e-12)

# ---------------- Q9 ----------------
ok = True
count = 0
while count < 500:
    V, al = rng.uniform(5, 40), rng.uniform(0.05, 1.3)
    xq = rng.uniform(0.5, V * V / 9.81)
    yq = xq * math.tan(al)
    k9 = 9.81 * xq**2 / (2 * V * V)
    disc = xq**2 - 4 * k9 * (k9 + yq)
    if disc <= 1e-6 * xq**2:
        continue
    count += 1
    th = [math.atan((xq + sgn * math.sqrt(disc)) / (2 * k9)) for sgn in (1, -1)]
    ph = []
    for a_ in th:
        T_ = xq / (V * math.cos(a_))
        ok &= abs(V * math.sin(a_) * T_ - 4.905 * T_**2 - yq) < 1e-7 * (1 + yq)
        ph.append(math.atan((V * math.sin(a_) - 9.81 * T_) / (V * math.cos(a_))))
        ok &= abs(math.tan(a_) + math.tan(ph[-1]) - 2 * math.tan(al)) < 1e-7 * (1 + abs(math.tan(a_)))
    ok &= abs(th[0] + th[1] - (math.pi / 2 + al)) < 1e-8
    ok &= abs(th[0] + th[1] - math.pi - ph[0] - ph[1]) < 1e-8
check("Q9 (i), theta+theta' = pi/2+alpha = pi+phi+phi' for 500 random targets", ok)

# ---------------- Q10 ----------------
tt, dd, hh, gg = sp.symbols("t d h g", positive=True)
w = sp.sqrt(gg / dd)
x10 = dd - dd * sp.cos(w * tt) + sp.sqrt(2 * dd * hh) * sp.sin(w * tt)
check("Q10 ODE and initial conditions", sp.simplify(sp.diff(x10, tt, 2) - gg + gg * x10 / dd) == 0 and x10.subs(tt, 0) == 0
      and sp.simplify(sp.diff(x10, tt).subs(tt, 0) - sp.sqrt(2 * gg * hh)) == 0)
ok = True
for d_, h_ in rng.uniform(0.01, 3, (200, 2)):
    om = math.sqrt(9.81 / d_)
    T_ = math.sqrt(d_ / 9.81) * (2 * math.pi - 2 * math.atan(math.sqrt(2 * h_ / d_)))
    xf = lambda z: d_ - d_ * np.cos(om * z) + math.sqrt(2 * d_ * h_) * np.sin(om * z)
    ok &= abs(xf(T_)) < 1e-9 and bool(np.all(xf(np.linspace(0, T_, 500)[1:-1]) > 0))
check("Q10 T is the first return to x = 0 (200 random d, h)", ok)


hit = lambda t_, s_: s_[0]
hit.terminal, hit.direction = True, -1
sol = integrate.solve_ivp(lambda t_, s_: [s_[1], 9.81 - 9.81 * s_[0] / 0.2], [0, 5], [0, math.sqrt(2 * 9.81 * 0.5)], events=hit, rtol=1e-11, atol=1e-13)
check("Q10 ODE integration reproduces T", abs(sol.t_events[0][0] - math.sqrt(0.2 / 9.81) * (2 * math.pi - 2 * math.atan(math.sqrt(5)))) < 1e-7)

# ---------------- Q11 ----------------
for f_, b_, V_ in ((0.0, 0.3, 4.0), (2.0, 0.3, 4.0), (0.3 * 16, 0.3, 4.0), (9.0, 1.5, 1.0)):
    sol = integrate.solve_ivp(lambda t_, s_: [(f_ * t_ + V_) / (1 + b_ * s_[0])], [0, 10], [0.0], rtol=1e-11, atol=1e-13)
    closed = (-1 + math.sqrt(1 + f_ * b_ * 100 + 2 * b_ * V_ * 10)) / b_
    check(f"Q11 x(10) closed form, f={f_:g}", abs(sol.y[0, -1] - closed) < 1e-7)
    vel = lambda z: (f_ * z + V_) / math.sqrt(1 + f_ * b_ * z * z + 2 * b_ * V_ * z)
    if abs(f_ - b_ * V_**2) < 1e-12:
        check("Q11 constant speed when f = bV^2", all(abs(vel(z) - V_) < 1e-9 for z in (0, 1, 7, 100)))
    elif f_ > 0:
        check(f"Q11 v -> sqrt(f/b), f={f_:g}", abs(vel(1e8) - math.sqrt(f_ / b_)) < 1e-6)
# momentum form of N2L: d/dt[(1+bx)v] = f
tt = sp.symbols("t")
fsym, bsym, Vsym = sp.symbols("f b V", positive=True)
xsym = (-1 + sp.sqrt(1 + fsym * bsym * tt**2 + 2 * bsym * Vsym * tt)) / bsym
check("Q11 d/dt[(1+bx) x'] = f", sp.simplify(sp.diff((1 + bsym * xsym) * sp.diff(xsym, tt), tt) - fsym) == 0)

# ---------------- Q12 ----------------
ok = True
for k_ in range(1, 9):
    dist = {k_: Fr(1)}
    for i_ in range(1, 7):
        new = {}
        for n_, pr_ in dist.items():
            for h_ in range(n_ + 1):
                new[h_] = new.get(h_, 0) + pr_ * Fr(math.comb(n_, h_), 2**n_)
        dist = new
        ok &= sum(h_ * pr_ for h_, pr_ in dist.items()) == Fr(k_, 2**i_)
check("Q12 E(X_i) = k/2^i exactly", ok)
ok = True
N = 40
for k_ in range(1, 7):
    pm = [Fr(1)] + [Fr(0)] * N
    geo = [Fr(1, 2 ** (r_ + 1)) for r_ in range(N + 1)]
    for _ in range(k_):
        pm = [sum(pm[j] * geo[r_ - j] for j in range(r_ + 1)) for r_ in range(N + 1)]
    ok &= all(pm[r_] == math.comb(k_ + r_ - 1, r_) * Fr(1, 2 ** (k_ + r_)) for r_ in range(N + 1))
check("Q12 P(Y=r) by exact convolution", ok)
t12, = sp.symbols("t,")
ok = True
for k_ in range(1, 7):
    G = (2 - t12) ** (-k_)
    m1_ = sp.diff(G, t12).subs(t12, 1)
    ok &= m1_ == k_ and sp.diff(G, t12, 2).subs(t12, 1) + m1_ - m1_**2 == 2 * k_
check("Q12 E(Y) = k, Var(Y) = 2k", ok)

# ---------------- Q13 ----------------
check("Q13 density integrates to 1, E(X^2) = 1/2", abs(mp.quad(lambda z: 1 / (mp.pi * mp.sqrt(1 - z * z)), [-1, 1]) - 1) < 1e-10
      and abs(mp.quad(lambda u_: mp.sin(u_) ** 2 / mp.pi, [-mp.pi / 2, mp.pi / 2]) - mp.mpf(1) / 2) < 1e-20)
th = rng.uniform(0, 2 * math.pi, 2_000_000)
ok = all(abs(np.mean(np.cos(th) < z) - (2 * math.pi - 2 * math.acos(z)) / (2 * math.pi)) < 2e-3 for z in (-0.9, -0.3, 0.2, 0.8))
check("Q13 cdf of X by simulation", ok)
check("Q13 E(XY) = 0 (simulation)", abs(np.mean(np.cos(th) * np.sin(th))) < 2e-3)
nsim, reps = 200, 20000
th = rng.uniform(0, 2 * math.pi, (reps, nsim))
xb, yb = np.cos(th).mean(axis=1), np.sin(th).mean(axis=1)
check("Q13 Var(Xbar) = 1/(2n), Cov = 0", abs(xb.var() * 2 * nsim - 1) < 0.05 and abs(np.mean(xb * yb)) * 2 * nsim < 0.05)
check("Q13 P(|Xbar| <= sqrt(2/n)) ~ 0.954", abs(np.mean(np.abs(xb) <= math.sqrt(2 / nsim)) - 0.9545) < 0.006)

if FAILS:
    print(f"\n{len(FAILS)} FAILED")
    sys.exit(1)
print("\nall checks pass")
