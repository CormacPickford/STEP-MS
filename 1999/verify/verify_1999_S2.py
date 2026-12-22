"""Independent checks of every numerical/algebraic answer in the 1999 STEP II mark scheme.

Run:  python3 1999/verify/verify_1999_S2.py
Each check prints PASS/FAIL; the script exits non-zero if any check fails.
"""
import math
import sys
from fractions import Fraction as Fr
from itertools import combinations

import mpmath as mp
import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp

FAILS = []
rng = np.random.default_rng(1999)


def check(name, cond):
    print(("PASS  " if cond else "FAIL  ") + name)
    if not cond:
        FAILS.append(name)


mp.mp.dps = 250
x = sp.symbols("x", real=True)

# ---------------------------------------------------------------- Q1
X = mp.mpf(10)**100
lla1 = mp.log10(mp.loggamma(X + 1) / mp.log(10))
check("Q1 log10 log10 (10^100)! = 101.998...", abs(lla1 - mp.mpf("101.998")) < 0.001)
# log10 log10 of each a_i; y = 10^X is too large to hold, so compare with log10 y = X
loglog = {6: 0, 1: lla1, 3: 200, 2: X + 2, 4: X + 100}
check("Q1 a6<a1<a3<a2<a4", loglog[6] < loglog[1] < loglog[3] < loglog[2] < loglog[4])
check("Q1 a4<a7: X+100 < 10^X  (compare logs)", mp.log10(X + 100) < X)
check("Q1 a7<a5: loglog a5 - loglog a7 = X+100+loglog e > 0", X + 100 + mp.log10(mp.log10(mp.e)) > 0)
mp.mp.dps = 40

# ---------------------------------------------------------------- Q2
def has_real(n, p, q, r, s):
    return 4 * (p * n * n + q) - 4 * n * (r * n + s) >= 0


check("Q2(i) no real roots exactly for n=6..9", [n for n in range(1, 2000) if not has_real(n, 3, 50, 2, 15)] == [6, 7, 8, 9])
ok = True
tested = 0
while tested < 3000:
    p = rng.uniform(0.01, 5)
    r = p + rng.uniform(0.01, 5)
    s = rng.uniform(-10, 10)
    q = -(s * s) / (4 * (r - p)) - rng.uniform(0.001, 5)
    n = int(rng.integers(1, 60))
    if p * n * n + q >= 0:
        tested += 1
        roots = np.roots([n, 2 * math.sqrt(p * n * n + q), r * n + s])
        ok &= np.all(np.abs(roots.imag) > 0)
check("Q2(ii) random parameters with real coefficients give no real roots", bool(ok))
check("Q2(ii) counterexample when pn^2+q<0: x=0 solves x^2+2ix=0", np.min(np.abs(np.roots([1, 2j, 1 * 2 - 2]))) < 1e-12 and 4 * -2 * (1 - 2) > 4)
s = sp.symbols("s", real=True)
check("Q2(iii) discriminant condition is s^2-8s+8>=0", sp.expand(8 * (1 + s**2 / 8 - s) - (s**2 - 8 * s + 8)) == 0)
check("Q2(iii) roots 4 +- 2 sqrt 2", set(sp.solve(s**2 - 8 * s + 8, s)) == {4 - 2 * sp.sqrt(2), 4 + 2 * sp.sqrt(2)})
check("Q2(iii) sample values", all(((v * v - 8 * v + 8) >= 0) == (v <= 4 - 2 * math.sqrt(2) or v >= 4 + 2 * math.sqrt(2)) for v in np.linspace(-3, 11, 1401)))

# ---------------------------------------------------------------- Q3
e = sp.exp(-x**3)
S = [sp.Integer(1)]
d = e
for n in range(1, 9):
    d = sp.diff(d, x)
    S.append(sp.expand(sp.simplify(d / e)))
check("Q3 S1, S2, S3", S[1] == -3 * x**2 and S[2] == sp.expand(9 * x**4 - 6 * x) and S[3] == sp.expand(-27 * x**6 + 54 * x**3 - 6))
check("Q3 recurrence S_{n+1} = S_n' - 3x^2 S_n", all(sp.expand(sp.diff(S[n], x) - 3 * x**2 * S[n] - S[n + 1]) == 0 for n in range(8)))
check("Q3 degree 2n, leading coefficient (-3)^n", all(sp.degree(S[n], x) == 2 * n and sp.Poly(S[n], x).LC() == (-3)**n for n in range(1, 9)))
ok = True
count = 0
for n in range(1, 8):
    for a in sp.Poly(sp.diff(S[n], x), x).real_roots():
        a_ = a.evalf(60)
        val = (S[n] * S[n + 1]).evalf(60, subs={x: a_})
        ok &= val <= sp.Float("1e-25")
        count += 1
check(f"Q3 S_n(a) S_(n+1)(a) <= 0 at all {count} real stationary points, n<=7", bool(ok))

# ---------------------------------------------------------------- Q4
C = math.comb
check("Q4 sum C(n,s)^2 = C(2n,n)", all(sum(C(n, k)**2 for k in range(n + 1)) == C(2 * n, n) for n in range(61)))
check("Q4(i) alternating sum, n even", all(sum((-1)**k * C(n, k)**2 for k in range(n + 1)) == (-1)**(n // 2) * C(n, n // 2) for n in range(0, 61, 2)))
check("Q4(ii) sum 2t C(n,t)^2 = n C(2n,n)", all(sum(2 * t * C(n, t)**2 for t in range(1, n + 1)) == n * C(2 * n, n) for n in range(1, 61)))

# ---------------------------------------------------------------- Q5
c = sp.symbols("c")
r5 = [(35 - 12 * sp.sqrt(120)) / 169, (35 + 12 * sp.sqrt(120)) / 169]
check("Q5 both values satisfy 169c^2-70c-95=0", all(sp.expand(169 * v**2 - 70 * v - 95) == 0 for v in r5))
beta, gam = math.acos(5 / 13), math.acos(7 / 13)
check("Q5 x = beta +- gamma solve the equation", all(abs(5 * math.cos(t) + 12 * math.sin(t) - 7) < 1e-12 for t in (beta + gam, beta - gam)))
check("Q5 cos values match", abs(math.cos(beta + gam) - float(r5[0])) < 1e-12 and abs(math.cos(beta - gam) - float(r5[1])) < 1e-12)
al = beta + gam
check("Q5 alpha = 124.8 deg in (pi/2, 3pi/4)", math.pi / 2 < al < 3 * math.pi / 4 and abs(math.degrees(al) - 124.8) < 0.05)
check("Q5 bounds: sqrt120<11, 12*10>35, 169/1.5>112, 35+112>132", math.sqrt(120) < 11 and 120 > 35 and 169 / 1.5 > 112 and 147 > 132)

# ---------------------------------------------------------------- Q6
q = lambda f: mp.quad(lambda t: f(t) / (t + 3)**2, [0, 1])
L2, L3 = mp.log(2), mp.log(3)
I1 = L3 / 6 - L2 / 4 - mp.mpf(1) / 12
I2 = mp.mpf(19) / 12 * L3 - mp.mpf(29) / 12 * L2 - mp.mpf(1) / 6
I3 = -mp.mpf(5) / 4 * L3 + mp.mpf(23) / 12 * L2
J = mp.mpf(17) / 12 * L3 - mp.mpf(13) / 6 * L2 - mp.mpf(1) / 12
check("Q6 first integral (given)", abs(q(lambda t: mp.log((t + 1) / (t + 3))) - I1) < 1e-30)
check("Q6 J integral", abs(q(lambda t: mp.log((t + 2) / (t + 3))) - J) < 1e-30)
check("Q6 second integral", abs(q(lambda t: mp.log((t * t + 3 * t + 2) / (t + 3)**2)) - I2) < 1e-30)
check("Q6 third integral", abs(q(lambda t: mp.log((t + 1) / (t + 2))) - I3) < 1e-30)
check("Q6 quoted decimals", abs(I1 + 0.07352) < 1e-5 and abs(I2 + 0.10230) < 1e-5 and abs(I3 + 0.04473) < 1e-5)

# ---------------------------------------------------------------- Q7
a = sp.symbols("a", positive=True)
y = x / sp.sqrt(x**2 - 2 * x + a)
check("Q7 derivative", sp.simplify(sp.diff(y, x) - (a - x) / (x**2 - 2 * x + a)**sp.Rational(3, 2)) == 0)
y2 = y.subs(a, 2)
check("Q7 a=2: maximum (2, sqrt2), through origin, (1,1)", y2.subs(x, 2) == sp.sqrt(2) and y2.subs(x, 0) == 0 and y2.subs(x, 1) == 1 and sp.diff(y2, x, 2).subs(x, 2) < 0)
check("Q7 a=2 limits +1, -1 from above", sp.limit(y2, x, sp.oo) == 1 and sp.limit(y2, x, -sp.oo) == -1 and y2.subs(x, 1000) > 1 and y2.subs(x, -1000) > -1)
f1 = lambda t: t / abs(t - 1)
check("Q7 a=1 monotonic and limits", all(f1(u) < f1(v) for u, v in zip(np.linspace(-50, 0.9, 500)[:-1], np.linspace(-50, 0.9, 500)[1:]))
      and all(f1(u) > f1(v) for u, v in zip(np.linspace(1.1, 50, 500)[:-1], np.linspace(1.1, 50, 500)[1:]))
      and f1(1 - 1e-9) > 1e8 and f1(1 + 1e-9) > 1e8 and abs(f1(1e9) - 1) < 1e-8 and abs(f1(-1e9) + 1) < 1e-8)

# ---------------------------------------------------------------- Q8
ok = True
for _ in range(300):
    n, th = int(rng.integers(0, 60)), rng.uniform(0.05, 6.2)
    ok &= abs(sum(math.sin(k * th) for k in range(n + 1)) - (math.cos(th / 2) - math.cos((n + 0.5) * th)) / (2 * math.sin(th / 2))) < 1e-9
check("Q8 identity (*)", bool(ok))
cot = lambda t: 1 / math.tan(t)
check("Q8(i) sum = cot(pi/2n)", all(abs(sum(math.sin(k * math.pi / n) for k in range(n + 1)) - cot(math.pi / (2 * n))) < 1e-9 for n in range(1, 201)))
check("Q8(ii) sum k cos(k pi/n)", all(abs(sum(k * math.cos(k * math.pi / n) for k in range(n + 1)) + (n + 1) / 2 + cot(math.pi / (2 * n))**2 / 2) < 1e-6 for n in range(2, 201)))
check("Q8(ii) sum k sin^2 = (n+1)^2/4 + cot^2/4", all(abs(sum(k * math.sin(k * math.pi / (2 * n))**2 for k in range(n + 1)) - (n + 1)**2 / 4 - cot(math.pi / (2 * n))**2 / 4) < 1e-6 for n in range(1, 201)))
n = 100000
k = np.arange(n + 1)
check("Q8 large-n forms", abs(np.sin(k * np.pi / n).sum() / (2 * n / np.pi) - 1) < 1e-6 and abs((k * np.sin(k * np.pi / (2 * n))**2).sum() / ((0.25 + 1 / np.pi**2) * n * n) - 1) < 1e-4)

# ---------------------------------------------------------------- Q9
ok = True
for _ in range(25):
    k1, k2, R = rng.uniform(0.3, 3, size=3)
    a_ = math.sqrt(k1 * R**4 / 2)
    b_ = math.sqrt((3 * k1 * R**4 + 4 * k2 / R**3) / 6)
    u = a_ + rng.uniform(0.05, 0.9) * (b_ - a_)
    acc = lambda t, z, k1=k1, k2=k2, R=R: [z[1], -(k1 * z[0]**3 if z[0] < R else k2 / z[0]**4)]
    stop = lambda t, z: z[1]
    stop.terminal = True
    stop.direction = -1
    sol = solve_ivp(acc, [0, 1e5], [0, u], events=stop, rtol=1e-11, atol=1e-12)
    xmax = (2 * k2 / (3 * (b_**2 - u**2)))**(1 / 3)
    ok &= abs(sol.y_events[0][0][0] / xmax - 1) < 1e-5 and xmax > R
    u2 = 0.9 * a_
    sol = solve_ivp(acc, [0, 1e4], [0, u2], events=stop, rtol=1e-11, atol=1e-12)
    ok &= abs(sol.y_events[0][0][0] / (2 * u2**2 / k1)**0.25 - 1) < 1e-6 and sol.y_events[0][0][0] < R
    ok &= abs(b_**2 - a_**2 - 2 * k2 / (3 * R**3)) < 1e-9
check("Q9 turning distances from numerical integration; b^2-a^2", bool(ok))

# ---------------------------------------------------------------- Q10
def simulate(N, e, q, V=1.0):
    m = [q**i for i in range(N)]
    pos = [float(i) for i in range(N)]
    v = [V] + [0.0] * (N - 1)
    hits = 0
    while hits < 10 * N:
        times = [((pos[i + 1] - pos[i]) / (v[i] - v[i + 1]), i) for i in range(N - 1) if v[i] - v[i + 1] > 1e-12]
        if not times:
            break
        t, i = min(times)
        pos = [p_ + w * t for p_, w in zip(pos, v)]
        u1, u2 = v[i], v[i + 1]
        M = m[i] + m[i + 1]
        v[i] = (m[i] * u1 + m[i + 1] * u2 - m[i + 1] * e * (u1 - u2)) / M
        v[i + 1] = (m[i] * u1 + m[i + 1] * u2 + m[i] * e * (u1 - u2)) / M
        hits += 1
    ke = 0.5 * sum(mm * w * w for mm, w in zip(m, v))
    return hits, ke, v


ok = True
for _ in range(200):
    N, e = int(rng.integers(2, 9)), rng.uniform(0.2, 0.95)
    q_ = rng.uniform(0.15, 1) * e
    ok &= simulate(N, e, q_)[0] == N - 1
    hits, ke, v = simulate(N, e, e)
    ok &= hits == N - 1 and abs((0.5 - ke) - 0.5 * e * (1 - e**(N - 1))) < 1e-9
    ok &= all(abs(w - (1 - e)) < 1e-9 for w in v[:-1]) and abs(v[-1] - 1) < 1e-9
check("Q10 simulation: N-1 impacts when q<=e, speeds and energy loss when q=e", bool(ok))

# ---------------------------------------------------------------- Q11
ok = True
for _ in range(500):
    R, w, g = rng.uniform(0.5, 5, size=3)
    V = math.sqrt(g * R) * rng.uniform(1.001, 3)
    pts = []
    for sgn in (-1, 1):
        b = w * math.sqrt(2 * (V * V + sgn * math.sqrt(V**4 - g * g * R * R))) / g
        ca, sa = R * w / (b * V), g * b / (2 * V * w)
        T = b / w
        ok &= abs(ca * ca + sa * sa - 1) < 1e-9 and abs(V * ca * T - R) < 1e-9 and abs(V * sa * T - g * T * T / 2) < 1e-7
        ok &= abs(g * g * b**4 - 4 * w * w * V * V * b * b + 4 * R * R * w**4) < 1e-6 * (1 + w**4 * V**4)
        pts.append(R * np.exp(1j * b))
    ok &= abs(abs(pts[0] - pts[1]) - 2 * R * abs(math.sin(w * math.sqrt(V * V - R * g) / g))) < 1e-7
check("Q11 quartic, both trajectories hit, chord length", bool(ok))
check("Q11 V^2<gR: maximum range V^2/g < R", all((0.99 * 9.8 * 7) * math.sin(2 * t) / 9.8 < 7 for t in np.linspace(0, math.pi / 2, 1000)))

# ---------------------------------------------------------------- Q12
p = sp.symbols("p")
PS = sp.Rational(7, 10) * 2 * p + sp.Rational(8, 10) * p + sp.Rational(9, 10) * (1 - 3 * p)
A_ = sp.simplify(sp.Rational(7, 10) * 2 * p / PS)
C_ = sp.simplify(sp.Rational(9, 10) * (1 - 3 * p) / PS)
check("Q12 P(S), P(A|S), P(C|S)", sp.expand(PS - (sp.Rational(9, 10) - p / 2)) == 0 and sp.simplify(A_ - 14 * p / (9 - 5 * p)) == 0 and sp.simplify(C_ - (9 - 27 * p) / (9 - 5 * p)) == 0)
check("Q12 derivatives 126 and -198 over (9-5p)^2", sp.simplify(sp.diff(A_, p) - 126 / (9 - 5 * p)**2) == 0 and sp.simplify(sp.diff(C_, p) + 198 / (9 - 5 * p)**2) == 0)
pp = 0.2
N = 2_000_000
who = rng.choice(3, size=N, p=[2 * pp, pp, 1 - 3 * pp])
sound = rng.random(N) < np.array([0.7, 0.8, 0.9])[who]
check("Q12 simulation at p=0.2", abs(np.mean(who[sound] == 0) - float(A_.subs(p, sp.Rational(1, 5)))) < 2e-3 and abs(np.mean(who[sound] == 2) - float(C_.subs(p, sp.Rational(1, 5)))) < 2e-3)

# ---------------------------------------------------------------- Q13
U = rng.random(2_000_000)
Rv = np.minimum(U, 1 - U) / np.maximum(U, 1 - U)
check("Q13 P(R<r)=2r/(1+r) by simulation", all(abs(np.mean(Rv < r) - 2 * r / (1 + r)) < 2e-3 for r in (0.1, 0.3, 0.5, 0.8)))
r = sp.symbols("r", positive=True)
f = 2 / (1 + r)**2
m1 = sp.integrate(r * f, (r, 0, 1))
m2 = sp.integrate(r**2 * f, (r, 0, 1))
check("Q13 density integrates to 1", sp.simplify(sp.integrate(f, (r, 0, 1)) - 1) == 0)
check("Q13 mean 2ln2-1, E(R^2)=3-4ln2", sp.simplify(m1 - (2 * sp.log(2) - 1)) == 0 and sp.simplify(m2 - (3 - 4 * sp.log(2))) == 0)
check("Q13 variance 2-4ln^2 2", sp.simplify(sp.expand_log(m2 - m1**2 - (2 - 4 * sp.log(2)**2), force=True)) == 0)

# ---------------------------------------------------------------- Q14
def value(T):
    return Fr(1 + sum(T), 1 + len(T))


allT = [T for k in range(6) for T in combinations(range(2, 7), k)]
best = max(value(T) for T in allT)
check("Q14 best of all 32 stopping sets is 4", len(allT) == 32 and best == 4)
check("Q14 optimal sets are {5,6} and {4,5,6}", sorted(T for T in allT if value(T) == 4) == [(4, 5, 6), (5, 6)])
check("Q14 listed values", [value(tuple(range(t, 7))) for t in (2, 3, 4, 5, 6, 7)] == [Fr(7, 2), Fr(19, 5), 4, 4, Fr(7, 2), 1])
V = 0.0
for _ in range(500):
    V = (1 + sum(max(k, V) for k in range(2, 7))) / 6
check("Q14 value iteration gives 4", abs(V - 4) < 1e-12)

print(f"\n{len(FAILS)} failure(s)" if FAILS else "\nAll checks passed.")
sys.exit(1 if FAILS else 0)
