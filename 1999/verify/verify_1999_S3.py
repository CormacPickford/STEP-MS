"""Independent checks of every numerical/algebraic answer in the 1999 STEP III mark scheme.

Run:  python3 1999/verify/verify_1999_S3.py
Each check prints PASS/FAIL; the script exits non-zero if any check fails.
"""
import math
import sys
from fractions import Fraction as Fr

import mpmath as mp
import numpy as np
import sympy as sp
from scipy.integrate import quad, solve_ivp

FAILS = []
rng = np.random.default_rng(31999)


def check(name, cond):
    print(("PASS  " if cond else "FAIL  ") + name)
    if not cond:
        FAILS.append(name)


x, y, z, t, a, k, d, p, q = sp.symbols("x y z t a k d p q")

# ---------------------------------------------------------------- Q1
al = [a / k, a, a * k]
P = sum(al)
Q = al[0] * al[1] + al[0] * al[2] + al[1] * al[2]
R = al[0] * al[1] * al[2]
check("Q1(i) q = a p and q^3 = r p^3", sp.simplify(Q - a * P) == 0 and sp.simplify(Q**3 - R * P**3) == 0)
rr = q**3 / p**3
check("Q1(ii) q/p is a root when r=q^3/p^3", sp.simplify((q / p)**3 - p * (q / p)**2 + q * (q / p) - rr) == 0)
al = [a - d, a, a + d]
P = sum(al)
Q = al[0] * al[1] + al[0] * al[2] + al[1] * al[2]
R = al[0] * al[1] * al[2]
check("Q1(iii) AP gives 2p^3-9pq+27r=0", sp.expand(2 * P**3 - 9 * P * Q + 27 * R) == 0)
ok = True
for _ in range(200):
    p_, q_ = rng.normal(size=2) + 1j * rng.normal(size=2)
    r_ = p_ * q_ / 3 - 2 * p_**3 / 27
    roots = np.roots([1, -p_, q_, -r_])
    mid = min(roots, key=lambda v: abs(v - p_ / 3))
    others = sorted(roots, key=lambda v: abs(v - mid))[1:]
    ok &= abs(mid - p_ / 3) < 1e-5 and abs(sum(others) - 2 * mid) < 1e-5
    r_ = q_**3 / p_**3
    roots = list(np.roots([1, -p_, q_, -r_]))
    m = min(roots, key=lambda v: abs(v - q_ / p_))
    roots.remove(m)
    ok &= abs(m - q_ / p_) < 1e-5 and abs(roots[0] * roots[1] - m * m) < 1e-4 * (1 + abs(m * m))
check("Q1 random complex cases: condition gives AP; r=q^3/p^3 gives GP", bool(ok))

# ---------------------------------------------------------------- Q2
f = (1 + x**2) * sp.exp(x)
check("Q2 f' = (x+1)^2 e^x", sp.simplify(sp.diff(f, x) - (x + 1)**2 * sp.exp(x)) == 0)
check("Q2 f(-1)=2/e, f(0)=1", f.subs(x, -1) == 2 / sp.E and f.subs(x, 0) == 1)


def nroots(kk):
    xs = np.concatenate([-np.logspace(8, -4, 200000), [0.0], np.logspace(-4, 1.5, 100000)])
    g = np.expm1(xs) - kk * np.arctan(xs)
    g = g[xs != 0]
    return 1 + int(np.sum(np.sign(g[1:]) != np.sign(g[:-1]))) - (1 if np.sign(g[199999]) != np.sign(g[200000]) else 0)


check("Q2(a) one root for 0<k<=2/pi", all(nroots(v) == 1 for v in [0.01, 0.2, 0.4, 0.6, 2 / math.pi]))
check("Q2(b) two roots for 2/pi<k<1", all(nroots(v) == 2 for v in [0.638, 0.7, 0.8, 0.9, 0.99]))

# ---------------------------------------------------------------- Q3
errs = []
for n in (10**4, 10**6):
    m = np.arange(1, n + 1, dtype=float)
    errs.append((abs(np.sum(1 / (n + m)) - math.log(2)), abs(np.sum(n / (n * n + m * m)) - math.pi / 4)))
check("Q3 first limit ln 2", errs[1][0] < 1e-6 and errs[1][0] < errs[0][0] / 50)
check("Q3 second limit pi/4", errs[1][1] < 1e-6 and errs[1][1] < errs[0][1] / 50)

# ---------------------------------------------------------------- Q4
sols = []
for m in range(3, 201):
    for n in range(3, 201):
        h = 4 - (m - 2) * (n - 2)
        if h > 0 and (4 * n) % h == 0:
            F = 4 * n // h
            E = Fr(m * F, 2)
            V = Fr(2) * E / n
            if E.denominator == 1 and V.denominator == 1 and V - E + F == 2:
                sols.append((m, n, F, int(V), int(E)))
check("Q4 exactly the five solids", sorted(sols) == sorted([(3, 3, 4, 4, 6), (4, 3, 6, 8, 12), (3, 4, 8, 6, 12), (5, 3, 12, 20, 30), (3, 5, 20, 12, 30)]))

# ---------------------------------------------------------------- Q5
u = [1, 1]
for _ in range(1100):
    u.append(u[-1] + u[-2])
check("Q5 square identity", all(u[n + 2]**2 + u[n - 1]**2 == 2 * (u[n + 1]**2 + u[n]**2) for n in range(1, 501)))
check("Q5 u_2n", all(u[2 * n] == u[n]**2 + u[n - 1]**2 for n in range(1, 501)))
check("Q5 u_2n+1", all(u[2 * n + 1] == u[n + 1]**2 - u[n - 1]**2 for n in range(1, 501)))

# ---------------------------------------------------------------- Q6
X, Y = a * sp.cos(t)**3, a * sp.sin(t)**3
integrand = sp.simplify(X * sp.diff(Y, t) - Y * sp.diff(X, t))
check("Q6 x y' - y x' = 3a^2 sin^2 cos^2", sp.simplify(integrand - 3 * a**2 * sp.sin(t)**2 * sp.cos(t)**2) == 0)
check("Q6 gradient -tan t", sp.simplify(sp.diff(Y, t) / sp.diff(X, t) + sp.tan(t)) == 0)
area = quad(lambda s: 0.5 * 3 * math.sin(s)**2 * math.cos(s)**2, 0, 2 * math.pi)[0]
check("Q6 area 3 pi a^2/8", abs(area - 3 * math.pi / 8) < 1e-10)
check("Q6 parametrisation satisfies the equation (n=3,5,7)", all(abs(np.cbrt(math.cos(s)**3)**2 + np.cbrt(math.sin(s)**3)**2 - 1) < 1e-12 for s in rng.uniform(0, 2 * math.pi, 100))
      and all(abs((abs(math.cos(s))**m)**(2 / m) + (abs(math.sin(s))**m)**(2 / m) - 1) < 1e-12 for m in (5, 7) for s in rng.uniform(0, 2 * math.pi, 100)))

# ---------------------------------------------------------------- Q7
op = lambda s, v: s + v + a * s * v
check("Q7 associative", sp.expand(op(op(x, y), z) - op(x, op(y, z))) == 0)
check("Q7 1+a(x*y) = (1+ax)(1+ay)", sp.expand(1 + a * op(x, y) - (1 + a * x) * (1 + a * y)) == 0)
inv = -x / (1 + a * x)
check("Q7 identity 0 and inverse", op(x, 0) == x and sp.simplify(op(x, inv)) == 0 and sp.simplify(1 + a * inv - 1 / (1 + a * x)) == 0)
check("Q7 b*b=0 gives b=0 or -2/a", set(sp.solve(op(y, y), y)) == {0, -2 / a})

# ---------------------------------------------------------------- Q8
state, ok, total = [0.0, 1.0], True, 0.0
for n in range(1, 6):
    t0, t1 = 2 * (n - 1) * math.pi, 2 * n * math.pi
    sol = solve_ivp(lambda s, w: [w[1], -n * n * w[0], w[0]**2], [t0, t1], [state[0], state[1], 0], rtol=1e-11, atol=1e-12, dense_output=True)
    ss = np.linspace(t0, t1, 400)
    ok &= np.max(np.abs(sol.sol(ss)[0] - np.sin(n * ss) / n)) < 1e-7
    ok &= abs(sol.y[2, -1] - math.pi / n**2) < 1e-7
    state = [sol.y[0, -1], sol.y[1, -1]]
check("Q8 y = sin(nx)/n on each interval and each integral pi/n^2", bool(ok))

# ---------------------------------------------------------------- Q9
ok = True
for _ in range(100):
    A = rng.uniform(0.5, 4)
    b = rng.uniform(0.02, 0.95) * A
    val = quad(lambda th: (A * math.cos(th) - b) * math.sin(th) / (A * A + b * b - 2 * A * b * math.cos(th))**1.5, 0, math.pi, epsabs=1e-13)[0]
    ok &= abs(val) < 1e-8
check("Q9 shell integral is zero inside", bool(ok))
m_, r_, x_ = 2.0, 1.3, 0.7
val = quad(lambda ph: m_ / (2 * math.pi) / (x_**2 + r_**2) * x_ / math.hypot(x_, r_), 0, 2 * math.pi)[0]
check("Q9 ring force G m x/(x^2+r^2)^(3/2)", abs(val - m_ * x_ / (x_**2 + r_**2)**1.5) < 1e-12)

# ---------------------------------------------------------------- Q10
vals = [np.sum(np.sqrt(np.arange(n) / n)) / n for n in (10, 100, 10**4, 10**6)]
check("Q10 sum tends to 2/3 from below", all(v < 2 / 3 for v in vals) and all(vals[i] < vals[i + 1] for i in range(3)) and abs(vals[-1] - 2 / 3) < 1e-6)

# ---------------------------------------------------------------- Q11
ok = True
for _ in range(40):
    A, g = rng.uniform(0.2, 3), rng.uniform(1, 10)
    v = math.sqrt(A * g) * rng.uniform(0.05, 0.95)
    lose = lambda s, w: g * math.cos(w[0]) - A * w[1]**2
    lose.terminal = True
    sol = solve_ivp(lambda s, w: [w[1], g * math.sin(w[0]) / (2 * A)], [0, 100], [0, v / A], events=lose, rtol=1e-11, atol=1e-12)
    ok &= abs(math.cos(sol.y_events[0][0][0]) - (0.5 + v * v / (2 * A * g))) < 1e-7
check("Q11 hoop leaves at cos(theta) = 1/2 + v^2/(2ag)", bool(ok))

# ---------------------------------------------------------------- Q12
lam = 0.5
joint = lambda j, kk: math.exp(-1) * (j + kk) * lam**(j + kk) / (math.factorial(j) * math.factorial(kk))
dist = [sum(joint(j, n - j) for j in range(n + 1)) for n in range(40)]
check("Q12 P(X+Y=n) = e^-1/(n-1)!", all(abs(dist[n] - math.exp(-1) / math.factorial(n - 1)) < 1e-15 for n in range(1, 30)) and dist[0] == 0)
check("Q12 total probability 1 at lambda=1/2", abs(sum(dist) - 1) < 1e-12)
check("Q12 E(2^(X+Y)) = 2e", abs(sum(2**n * dist[n] for n in range(40)) - 2 * math.e) < 1e-10)
check("Q12 2x e^(2x-1) increasing and equals 1 at 1/2", sp.factor(sp.diff(2 * x * sp.exp(2 * x - 1), x) - 2 * (1 + 2 * x) * sp.exp(2 * x - 1)) == 0 and (2 * x * sp.exp(2 * x - 1)).subs(x, sp.Rational(1, 2)) == 1)

# ---------------------------------------------------------------- Q13
s = sp.symbols("s")
EN = sp.integrate(4 * s * 2 * s, (s, 0, 1))
num = sp.integrate(2 * s**5, (s, sp.Rational(1, 2), 1))
den = sp.integrate(2 * s**5, (s, 0, 1))
check("Q13 E(N)=8/3, P=63/64 via 21/64 over 1/3", EN == sp.Rational(8, 3) and num == sp.Rational(21, 64) and den == sp.Rational(1, 3) and num / den == sp.Rational(63, 64))
N = 2_000_000
X_ = np.sqrt(rng.random(N))
C = rng.binomial(4, X_)
check("Q13 simulation", abs(C.mean() - 8 / 3) < 5e-3 and abs(np.mean(X_[C == 4] > 0.5) - 63 / 64) < 2e-3)

# ---------------------------------------------------------------- Q14
ok = True
for pp in (Fr(1, 7), Fr(1, 2), Fr(9, 10)):
    qq = 1 - pp
    for n in range(1, 41):
        ok &= sum(r * pp * qq**(r - 1) for r in range(1, n + 1)) == (1 + n * qq**(n + 1) - (n + 1) * qq**n) / pp
check("Q14 H1 formula exact", bool(ok))
ok = True
for _ in range(100):
    pp, lm = rng.uniform(0.05, 0.95), rng.uniform(0.1, 8)
    qq = 1 - pp
    w, tot = math.exp(-lm), 0.0
    for n in range(0, 120):
        tot += w * (1 + n * qq**(n + 1) - (n + 1) * qq**n) / pp
        w *= lm / (n + 1)
    ok &= abs(tot - ((1 - math.exp(-lm * pp)) / pp - lm * qq * math.exp(-lm * pp))) < 1e-9
check("Q14 H2 formula against the Poisson series", bool(ok))

print(f"\n{len(FAILS)} failure(s)" if FAILS else "\nAll checks passed.")
sys.exit(1 if FAILS else 0)
