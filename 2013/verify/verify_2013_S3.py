"""Independent checks of every answer in the 2013 STEP III mark scheme.

Run:  python3 2013/verify/verify_2013_S3.py
Each check prints PASS/FAIL; the script exits non-zero if any check fails.
"""
import itertools
import math
import sys
from fractions import Fraction as Fr

import mpmath as mp
import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp

FAILS = []
rng = np.random.default_rng(2013)
mp.mp.dps = 30


def check(name, cond):
    print(("PASS  " if cond else "FAIL  ") + name)
    if not cond:
        FAILS.append(name)


x = sp.symbols("x", real=True)

# ---------------------------------------------------------------- Q1
ok = True
for a in (0.05, 0.3, 0.5, 0.8, 0.99):
    lhs = mp.quad(lambda s: 1 / (1 + a * mp.sin(s)), [0, mp.pi / 2])
    a_ = mp.mpf(a)
    ok &= abs(lhs - 2 / mp.sqrt(1 - a_ ** 2) * mp.atan(mp.sqrt(1 - a_) / mp.sqrt(1 + a_))) < 1e-20
check("Q1 integral formula", ok)
I = [mp.quad(lambda s, n=n: mp.sin(s) ** n / (2 + mp.sin(s)), [0, mp.pi / 2]) for n in range(4)]
check("Q1 I_0 = pi/(3 sqrt 3)", abs(I[0] - mp.pi / (3 * mp.sqrt(3))) < 1e-20)
check("Q1 I_3", abs(I[3] - ((mp.mpf(9) / 4 - 8 / (3 * mp.sqrt(3))) * mp.pi - 2)) < 1e-20)

# ---------------------------------------------------------------- Q2
y = sp.asin(x) / sp.sqrt(1 - x ** 2)
check("Q2 first-order equation", sp.simplify((1 - x ** 2) * sp.diff(y, x) - x * y - 1) == 0)
ok = True
ser = sp.series(y, x, 0, 14).removeO()
coef = [ser.coeff(x, k) for k in range(14)]
for r in range(7):
    ok &= coef[2 * r] == 0 and coef[2 * r + 1] == sp.Rational(4 ** r * math.factorial(r) ** 2, math.factorial(2 * r + 1))
check("Q2 Maclaurin coefficients up to x^13", ok)
ok = True
d = [coef[k] * math.factorial(k) for k in range(14)]
for n in range(0, 11):
    # evaluate the relation and its x-derivatives at 0 from the coefficients
    ok &= d[n + 2] - (n + 1) ** 2 * d[n] == 0
ds = [y]
for _ in range(8):
    ds.append(sp.diff(ds[-1], x))
for n in range(1, 7):
    expr = (1 - x ** 2) * ds[n + 2] - (2 * n + 3) * x * ds[n + 1] - (n + 1) ** 2 * ds[n]
    ok &= all(abs(sp.N(expr.subs(x, v), 30)) < 1e-18 for v in (sp.Rational(1, 7), sp.Rational(-2, 5), sp.Rational(3, 5)))
check("Q2 three-term relation", ok)
S = mp.nsum(lambda r: mp.factorial(r) ** 2 / mp.factorial(2 * r + 1), [0, mp.inf])
check("Q2 sum = 2pi/(3 sqrt 3)", abs(S - 2 * mp.pi / (3 * mp.sqrt(3))) < 1e-20)

# ---------------------------------------------------------------- Q3
r2, r23 = math.sqrt(2), math.sqrt(2 / 3)
P = np.array([[0, 0, 1], [2 * r2 / 3, 0, -1 / 3], [-r2 / 3, r23, -1 / 3], [-r2 / 3, -r23, -1 / 3]])
G = P @ P.T
check("Q3 unit vectors, dot products -1/3, sum zero",
      np.allclose(G, np.eye(4) * 4 / 3 - 1 / 3) and np.allclose(P.sum(0), 0))
X = rng.normal(size=(500, 3))
X /= np.linalg.norm(X, axis=1)[:, None]
D2 = ((X[:, None, :] - P[None]) ** 2).sum(-1)
check("Q3(i) sum XP^2 = 8", np.allclose(D2.sum(1), 8))
check("Q3(iii) sum XP^4 = 64/3", np.allclose((D2 ** 2).sum(1), 64 / 3))

# ---------------------------------------------------------------- Q4
ok = ok1 = ok2 = True
for n in range(1, 15):
    for z in (0.3 + 0.7j, -1.2 + 0.1j):
        pr = np.prod([z * z - 2 * z * math.cos((2 * k - 1) * math.pi / (2 * n)) + 1 for k in range(1, n + 1)])
        ok &= abs(pr - (z ** (2 * n) + 1)) < 1e-9 * max(1, abs(z) ** (2 * n))
    cs = [math.cos((2 * k - 1) * math.pi / (2 * n)) for k in range(1, n + 1)]
    if n % 2 == 0:
        ok1 &= math.isclose(float(np.prod(cs)), (-1) ** (n // 2) * 2.0 ** (1 - n), rel_tol=1e-9)
    else:
        ok2 &= math.isclose(float(np.prod([c * c for c in cs[: (n - 1) // 2]])), n * 2.0 ** (1 - n), rel_tol=1e-9)
check("Q4 factorisation", ok)
check("Q4(i) product of cosines, n even", ok1)
check("Q4(ii) product of squares, n odd", ok2)

# ---------------------------------------------------------------- Q5
ok = True
for n in (2, 3, 4):
    for N in range(1, 400):
        for q in range(2, 13):
            p = round(q * N ** (1 / n))
            for pp in (p - 1, p, p + 1):
                if pp > 0 and math.gcd(pp, q) == 1:
                    ok &= pp ** n != N * q ** n
check("Q5(i) no non-integer rational nth roots (search)", ok)
sols = []
for a in range(1, 13):
    for b in range(1, 13):
        if math.gcd(a, b) != 1:
            continue
        lhs = Fr(a, b) ** a  # = (c/d)^b
        num, den = lhs.numerator, lhs.denominator
        cn, cd = sp.integer_nthroot(num, b), sp.integer_nthroot(den, b)
        if cn[1] and cd[1]:
            sols.append((a, b))
check("Q5(ii) a^a/b^a is a perfect b-th power only when b = 1", all(b == 1 for _, b in sols) and len(sols) == 12)

# ---------------------------------------------------------------- Q6
z = rng.normal(size=20000) * 3 + 1j * rng.normal(size=20000) * 3
w = rng.normal(size=20000) * 3 + 1j * rng.normal(size=20000) * 3
E = (z * w.conj() + z.conj() * w).real + 2 * abs(z * w)
check("Q6(i) identity and E >= 0", np.allclose(abs(z - w) ** 2, (abs(z) + abs(w)) ** 2 - E) and E.min() > -1e-9)
check("Q6(ii) identity", np.allclose(abs(1 - z * w.conj()) ** 2, (1 + abs(z * w)) ** 2 - E))


def holds(mask):
    zz, ww = z[mask], w[mask]
    return mask.sum() > 100 and np.all(abs(zz - ww) * (1 + abs(zz * ww)) <= (abs(zz) + abs(ww)) * abs(1 - zz * ww.conj()) * (1 + 1e-12))


check("Q6 inequality for |z|,|w| > 1", holds((abs(z) > 1) & (abs(w) > 1)))
z, w = z / 6, w / 6
check("Q6 inequality for |z|,|w| < 1", holds((abs(z) < 1) & (abs(w) < 1)))

# ---------------------------------------------------------------- Q7
yf, v, wf = (sp.Function(n)(x) for n in "yvw")
E1 = sp.diff(yf, x) ** 2 + yf ** 4 / 2
check("Q7(i) E' = 0", sp.simplify(sp.diff(E1, x).subs(sp.diff(yf, x, 2), -yf ** 3)) == 0)
E2 = sp.diff(v, x) ** 2 + 2 * sp.cosh(v)
check("Q7(ii) E' = -2x v'^2",
      sp.simplify(sp.diff(E2, x).subs(sp.diff(v, x, 2), -x * sp.diff(v, x) - sp.sinh(v)) + 2 * x * sp.diff(v, x) ** 2) == 0)
k = 5 * sp.cosh(x) - 4 * sp.sinh(x) - 3
E3 = sp.diff(wf, x) ** 2 + 2 * (wf * sp.sinh(wf) + sp.cosh(wf))
check("Q7(iii) E' = -2k w'^2", sp.simplify(sp.diff(E3, x).subs(
    sp.diff(wf, x, 2), -k * sp.diff(wf, x) - (wf * sp.cosh(wf) + 2 * sp.sinh(wf))) + 2 * k * sp.diff(wf, x) ** 2) == 0)
check("Q7(iii) k = e^-x (e^x-3)^2/2", sp.simplify((k - sp.exp(-x) * (sp.exp(x) - 3) ** 2 / 2).rewrite(sp.exp)) == 0)
opts = dict(rtol=1e-10, atol=1e-12, dense_output=True)
s = solve_ivp(lambda t, Y: [Y[1], -Y[0] ** 3], (0, 30), [1, 0], **opts)
check("Q7(i) |y| <= 1 numerically", np.abs(s.sol(np.linspace(0, 30, 3000))[0]).max() <= 1 + 1e-7)
s = solve_ivp(lambda t, Y: [Y[1], -t * Y[1] - math.sinh(Y[0])], (0, 10), [math.log(3), 0], **opts)
check("Q7(ii) cosh v <= 5/3 numerically", np.cosh(s.sol(np.linspace(0, 10, 3000))[0]).max() <= 5 / 3 + 1e-7)
s = solve_ivp(lambda t, Y: [Y[1], -(5 * math.cosh(t) - 4 * math.sinh(t) - 3) * Y[1] - (Y[0] * math.cosh(Y[0]) + 2 * math.sinh(Y[0]))],
              (0, 8), [0, 1 / math.sqrt(2)], method="Radau", **opts)
check("Q7(iii) cosh w <= 5/4 numerically", np.cosh(s.sol(np.linspace(0, 8, 3000))[0]).max() <= 5 / 4 + 1e-7)

# ---------------------------------------------------------------- Q8
ok = ok2 = True
for _ in range(300):
    n = int(rng.integers(2, 15))
    al, kk, dd = rng.uniform(0, 7), rng.uniform(0.01, 0.99), rng.uniform(0.1, 5)
    ok &= abs(sum(np.exp(2j * (al + r * math.pi / n)) for r in range(n))) < 1e-9
    r = lambda th: kk * dd / (1 + kk * math.cos(th))
    tot = sum(1 / (r(al + j * math.pi / n) + r(al + j * math.pi / n + math.pi)) for j in range(n))
    ok2 &= math.isclose(tot, (2 - kk * kk) * n / (4 * kk * dd), rel_tol=1e-9)
check("Q8 complex sum is zero", ok)
check("Q8 sum of reciprocal chord lengths", ok2)

# ---------------------------------------------------------------- Q9
R, xs, t = sp.symbols("R x t", positive=True)
V = sp.integrate(sp.pi * (R ** 2 - t ** 2), (t, xs, R))
check("Q9 displaced volume", sp.expand(V - sp.pi / 3 * (2 * R ** 3 - 3 * R ** 2 * xs + xs ** 3)) == 0)
rs = sp.solve(4 * R ** 3 * sp.Symbol("rs") - (2 * R ** 3 - 3 * R ** 2 * (R / 2) + (R / 2) ** 3), sp.Symbol("rs"))[0]
check("Q9 rho_s = 5 rho/32", rs == sp.Rational(5, 32))
Rn, g = 1.7, 9.81
acc = lambda h: (2 * Rn ** 3 - 3 * Rn ** 2 * h + h ** 3) * g / (4 * Rn ** 3 * 5 / 32) - g
T = math.pi / 3 * math.sqrt(10 * Rn / g)
ev = lambda tt, Y: Y[1]
ev.direction = -1
s = solve_ivp(lambda tt, Y: [Y[1], acc(Y[0])], (0, 3 * T), [Rn / 2 + 1e-4, 0], events=ev, rtol=1e-12, atol=1e-14)
tz = s.t_events[0]
tz = tz[tz > 0.5 * T]
check("Q9 period (pi/3) sqrt(10R/g)", math.isclose(tz[0], T, rel_tol=1e-5))

# ---------------------------------------------------------------- Q10
M, m, a, xx, u, e, om, vv = sp.symbols("M m a x u e omega v")
s_ = sp.symbols("s")
In = sp.integrate(M / (2 * a) * (s_ - xx) ** 2, (s_, -a, a))
check("Q10 moment of inertia", sp.simplify(In - M * (a ** 2 + 3 * xx ** 2) / 3) == 0)
sol = sp.solve([m * u * (a + xx) - m * vv * (a + xx) - In * om, (a + xx) * om - vv - e * u], [om, vv], dict=True)[0]
target = 3 * m * u * (1 + e) * (a + xx) / (M * (a ** 2 + 3 * xx ** 2) + 3 * m * (a + xx) ** 2)
check("Q10 angular velocity", sp.simplify(sol[om] - target) == 0)
om2 = target.subs(m, 2 * M)
check("Q10 value at x=-a/3 is u(1+e)/a", sp.simplify(om2.subs(xx, -a / 3) - u * (1 + e) / a) == 0)
f = sp.lambdify(xx, om2.subs({a: 1, u: 1, e: 0, M: 1}), "numpy")
grid = np.linspace(-1, 1, 200001)
check("Q10 maximum at x=-a/3", math.isclose(grid[np.argmax(f(grid))], -1 / 3, abs_tol=2e-5))

# ---------------------------------------------------------------- Q11
th = sp.symbols("theta")
kk = sp.cos(th) / ((1 - sp.cos(th)) * sp.sin(th))
k0 = 4 * sp.sqrt(3) + 6
check("Q11 k = 4 sqrt3 + 6", abs(sp.N(kk.subs(th, sp.pi / 6) - k0, 40)) < 1e-35)
U = lambda t_: -3 * sp.tan(t_) + sp.Rational(3, 2) * k0 * (1 / sp.cos(t_) - 1) ** 2  # per mga
V2 = 2 * (U(sp.pi / 3) - U(sp.pi / 6)) / 3
check("Q11 V^2 = 4ag(6+sqrt3)/3", abs(sp.N(V2 - 4 * (6 + sp.sqrt(3)) / 3, 40)) < 1e-35)
check("Q11 equilibrium is a stationary point of the potential",
      abs(sp.N(sp.diff(U(th), th).subs(th, sp.pi / 6), 40)) < 1e-35)

# ---------------------------------------------------------------- Q12
ok = ok1 = ok2 = ok3 = True
for a_ in range(2, 8):
    for b_ in range(2, 8):
        n = a_ + b_
        arr = list(itertools.combinations(range(n), a_))
        N = len(arr)
        Sm = S2 = 0
        e1 = [0] * n
        e1j = [0] * n
        dbl = 0
        for As in arr:
            A = set(As)
            X = [1 if 0 in A else 0] + [1 if (i in A and i - 1 not in A) else 0 for i in range(1, n)]
            tot = sum(X)
            Sm += tot
            S2 += tot * tot
            for i in range(n):
                e1[i] += X[i]
                e1j[i] += X[0] * X[i]
            dbl += sum(X[i] * X[j] for i in range(1, n - 2) for j in range(i + 2, n))
        ok &= Fr(e1[0], N) == Fr(a_, n) and all(Fr(e1[i], N) == Fr(a_ * b_, n * (n - 1)) for i in range(1, n))
        ok &= Fr(Sm, N) == Fr(a_ * (b_ + 1), n)
        ok1 &= all(Fr(e1j[j], N) == Fr(a_ * (a_ - 1) * b_, n * (n - 1) * (n - 2)) for j in range(2, n))
        ok2 &= Fr(dbl, N) == Fr(a_ * (a_ - 1) * b_ * (b_ - 1), 2 * n * (n - 1))
        ok3 &= Fr(S2, N) - Fr(Sm, N) ** 2 == Fr(a_ * (a_ - 1) * b_ * (b_ + 1), n * n * (n - 1))
check("Q12(i) E(X_i), E(S)", ok)
check("Q12(ii)(a)", ok1)
check("Q12(ii)(b)", ok2)
check("Q12(ii)(c) Var(S)", ok3)

# ---------------------------------------------------------------- Q13
dens = {
    "uniform": (lambda s: mp.mpf(1), lambda s: s, 1),
    "2x": (lambda s: 2 * s, lambda s: s * s, 2),
    "2(1-x)": (lambda s: 2 * (1 - s), lambda s: 2 * s - s * s, 2),
    "6x(1-x)": (lambda s: 6 * s * (1 - s), lambda s: 3 * s ** 2 - 2 * s ** 3, mp.mpf(3) / 2),
    "1.5 sqrt": (lambda s: mp.mpf(3) / 2 * mp.sqrt(s), lambda s: s ** 1.5, mp.mpf(3) / 2),
}
ok = ok1 = ok2 = ok3 = True
for name, (fd, F, Mx) in dens.items():
    q = lambda h: mp.quad(h, [0, 0.5, 1])
    ok &= all(0 <= F(mp.mpf(i) / 50) <= Mx * mp.mpf(i) / 50 + 1e-25 for i in range(51))
    lhs = q(lambda s: 2 * mp.exp(s) * F(s) * fd(s))
    ok1 &= abs(lhs - (mp.e - q(lambda s: mp.exp(s) * F(s) ** 2))) < 1e-10
    ok2 &= abs(q(lambda s: 2 * F(s) * fd(s)) - 1) < 1e-10
    for n in (0, 1, 2, 3, 2.5, 7):
        mu1 = q(lambda s: s ** (n + 1) * fd(s))
        EY = q(lambda s: s ** n * 2 * F(s) * fd(s))
        ok3 &= 1 + n * Mx * mu1 / (n + 1) - n * Mx / (n + 1) <= EY + 1e-9 and EY <= 2 * Mx * mu1 + 1e-9
        if n >= 1:
            ok3 &= q(lambda s: s ** n * fd(s)) >= n / ((n + 1) * Mx) - mp.mpf(n - 1) / (n + 1) - 1e-9
check("Q13(a)(i) 0 <= F <= Mx", ok)
check("Q13(a)(ii) identity", ok1)
check("Q13(b)(i) k = 2", ok2)
check("Q13(b) bounds on E(Y^n) and mu_n", ok3)

print()
print("All checks passed." if not FAILS else f"{len(FAILS)} FAILED: {FAILS}")
sys.exit(1 if FAILS else 0)
