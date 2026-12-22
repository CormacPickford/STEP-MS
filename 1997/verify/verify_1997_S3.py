"""Independent checks of every numerical/algebraic answer in the 1997 STEP III mark scheme.

Run:  python3 1997/verify/verify_1997_S3.py
Each check prints PASS/FAIL; the script exits non-zero if any check fails.
"""
import math
import sys
from itertools import combinations

import mpmath as mp
import numpy as np
import sympy as sp
from scipy import integrate, optimize

FAILS = []
rng = np.random.default_rng(1997)
mp.mp.dps = 40


def check(name, cond):
    print(("PASS  " if cond else "FAIL  ") + name)
    if not cond:
        FAILS.append(name)


x, y, a, b, c, th, al, s, mu, sig = sp.symbols("x y a b c theta alpha s mu sigma", real=True)
N = 80

# ---------------------------------------------------------------- Q1 exponential series
S = lambda f: mp.fsum(mp.mpf(f(n)) / mp.factorial(n) for n in range(N))
check("Q1(i) sum (n+2)^2/n! = 10e", mp.almosteq(S(lambda n: (n + 2) ** 2), 10 * mp.e, 1e-35))
check("Q1(ii) sum (n+1)^2/n! = 5e", mp.almosteq(S(lambda n: (n + 1) ** 2), 5 * mp.e, 1e-35))
check("Q1(iii) sum (n+1)^3/n! = 15e", mp.almosteq(S(lambda n: (n + 1) ** 3), 15 * mp.e, 1e-35))
ser = sp.series((x**2 + 5 * x + 4) * sp.exp(x), x, 0, 9).removeO()
check("Q1 coefficient of x^n in (x^2+5x+4)e^x is (n+2)^2/n!",
      all(ser.coeff(x, n) == sp.Rational((n + 2) ** 2, math.factorial(n)) for n in range(9)))
n = sp.symbols("n")
ff = lambda k: sp.ff(n, k)
check("Q1(iii) (n+1)^3 = [n]_3 + 6[n]_2 + 7n + 1", sp.expand(ff(3) + 6 * ff(2) + 7 * n + 1 - (n + 1) ** 3) == 0)

# ---------------------------------------------------------------- Q2 ln t / t and x^y = y^x
f = lambda t: math.log(t) / t
check("Q2 maximum at t = e, value 1/e",
      sp.solve(sp.diff(sp.log(x) / x, x), x) == [sp.E] and abs(f(math.e) - 1 / math.e) < 1e-15)
check("Q2 inflection at t = e^(3/2)", sp.solve(sp.diff(sp.log(x) / x, x, 2), x) == [sp.exp(sp.Rational(3, 2))])
grid = np.concatenate([np.geomspace(1e-3, 1e8, 200001)])


def roots_of(k):
    v = np.log(grid) / grid - k
    return int(np.count_nonzero(np.sign(v[:-1]) != np.sign(v[1:])))


check("Q2 number of t: k=-2:1, k=0.2:2, k=0.36:2, k=0.4:0",
      [roots_of(k) for k in (-2, 0.2, 0.36, 0.4)] == [1, 2, 2, 0])


def count_y(xv):
    g = lambda yv: math.log(yv) / yv - f(xv)
    found = {round(xv, 9)}
    pts = np.concatenate([np.linspace(0.05, math.e, 40001), np.linspace(math.e, 200, 400001)])
    v = np.log(pts) / pts - f(xv)
    for i in np.nonzero(np.sign(v[:-1]) * np.sign(v[1:]) < 0)[0]:
        found.add(round(optimize.brentq(g, pts[i], pts[i + 1]), 9))
    vals = sorted(found)
    merged = [vals[0]]
    for w in vals[1:]:
        if w - merged[-1] > 1e-5:
            merged.append(w)
    return len(merged)


check("Q2 number of y: x=0.5:1, x=1:1, x=2:2, x=e:1, x=5:2",
      [count_y(v) for v in (0.5, 1, 2, math.e, 5)] == [1, 1, 2, 1, 2])
for u in (0.5, 1.0, 3.0):
    X = (1 + 1 / u) ** u
    Y = (1 + 1 / u) ** (u + 1)
    check(f"Q2 parametrisation u={u}: x^y = y^x", math.isclose(X**Y, Y**X, rel_tol=1e-12))
check("Q2 curve passes through (2,4)", 2**4 == 4**2)
# slope of the non-trivial branch at (e, e) is -1 (parametric, u large)
P = lambda u: mp.matrix([(1 + 1 / u) ** u, (1 + 1 / u) ** (u + 1)])
u0 = mp.mpf(10) ** 8
dP = P(u0 + 1) - P(u0)
check("Q2 slope of the second branch at (e,e) tends to -1", abs(dP[1] / dP[0] + 1) < 1e-6)

# ---------------------------------------------------------------- Q3 roots of unity
z = sp.symbols("z")
for k in range(3, 9):
    w = np.exp(2j * math.pi / k)
    poly = np.poly([w**j for j in range(1, k)])
    check(f"Q3 product = 1 + z + ... + z^(n-1), n={k}", np.allclose(poly, np.ones(k)))
for k in (3, 4, 7, 12, 25):
    r, phi = rng.uniform(0.5, 3), rng.uniform(0, 6.28)
    A = r * np.exp(1j * (phi + 2 * math.pi * np.arange(k) / k))
    check(f"Q3 vector sum zero and sum |A1Ak|^2 = 2 r^2 n, n={k}",
          abs(A.sum()) < 1e-10 and math.isclose(float(np.sum(np.abs(A - A[0]) ** 2)), 2 * r**2 * k))

# ---------------------------------------------------------------- Q4 quartic with four positive roots
ok1 = ok2 = ok3 = True
for _ in range(20000):
    roots = np.sort(rng.uniform(0.01, 10, 4))
    if np.min(np.diff(roots)) < 1e-2:
        continue
    e = [sum(math.prod(c_) for c_ in combinations(roots, k)) for k in range(1, 5)]
    av, bv, cv, dv = e[0] / 4, math.sqrt(e[1] / 6), (e[2] / 4) ** (1 / 3), e[3] ** 0.25
    ok1 &= av > bv > cv > dv
    trip = [math.prod(c_) for c_ in combinations(roots, 3)]
    ok2 &= len(set(np.round(trip, 9))) == 4
    der = np.roots([4, -12 * av, 12 * bv**2, -4 * cv**3])
    ok3 &= np.all(np.abs(der.imag) < 1e-7) and np.all(der.real > 0)
check("Q4 a > b > c > d for random distinct positive roots", ok1)
check("Q4(i) the four triple products are distinct", ok2)
check("Q4(iii) f' has three real positive roots", ok3)
a_, b_, c_ = sp.symbols("a_ b_ c_")
f4 = x**4 - 4 * a_ * x**3 + 6 * b_**2 * x**2 - 4 * c_**3 * x
check("Q4 f'/4 and f''/12",
      sp.expand(sp.diff(f4, x) / 4 - (x**3 - 3 * a_ * x**2 + 3 * b_**2 * x - c_**3)) == 0
      and sp.expand(sp.diff(f4, x, 2) / 12 - (x**2 - 2 * a_ * x + b_**2)) == 0)
# the database's printed cubic cannot have four roots
check("Q4 erratum: database's f is a cubic (degree 3)", sp.degree(x**3 - 4 * a_ * x**2 + 6 * b_**2 * x**2 - 4 * c_**3 * x, x) == 3)

# ---------------------------------------------------------------- Q5 cycloid
for start in (0.0, 0.7, 2.5):
    L = integrate.quad(lambda t: math.hypot(1 - math.cos(t + start), math.sin(t + start)), 0, 2 * math.pi,
                       points=[(2 * math.pi - start) % (2 * math.pi)])[0]
    check(f"Q5 arc length = 8a (start angle {start})", abs(L - 8) < 1e-9)
check("Q5 ratio 2 pi a : 8a = pi/4", math.isclose(2 * math.pi / 8, math.pi / 4))

# ---------------------------------------------------------------- Q6 Chebyshev
for k in range(0, 9):
    Tn = sp.chebyshevt(k, x)
    ode = sp.expand((1 - x**2) * sp.diff(Tn, x, 2) - x * sp.diff(Tn, x) + k**2 * Tn)
    check(f"Q6 cos(n arccos x), n={k}: ODE, y(1)=1, parity",
          ode == 0 and Tn.subs(x, 1) == 1 and sp.expand(Tn.subs(x, -x) - (-1) ** k * Tn) == 0)
check("Q6 recurrence y_{n+1} - 2x y_n + y_{n-1} = 0, n <= 8",
      all(sp.expand(sp.chebyshevt(k + 1, x) - 2 * x * sp.chebyshevt(k, x) + sp.chebyshevt(k - 1, x)) == 0
          for k in range(1, 9)))

# ---------------------------------------------------------------- Q7 irrationality of e
for k in (1, 2, 3, 5, 10, 20):
    an = mp.fsum(mp.factorial(k) / mp.factorial(k + j) for j in range(1, 60))
    bn = mp.fsum(mp.mpf(1) / (k + 1) ** j for j in range(1, 200))
    val = mp.factorial(k) * mp.e
    check(f"Q7 n={k}: b_n = 1/n, 0 < a_n < 1/n, a_n = n!e - [n!e]",
          mp.almosteq(bn, mp.mpf(1) / k, 1e-30) and 0 < an < mp.mpf(1) / k
          and abs(an - (val - mp.floor(val))) < mp.mpf("1e-18"))

# ---------------------------------------------------------------- Q8 rotation and ellipse
R = lambda t: sp.Matrix([[sp.cos(t), -sp.sin(t)], [sp.sin(t), sp.cos(t)]])
M = sp.Matrix([[a, b], [b, c]])
D = R(-al) * M * R(al)
check("Q8(i) off-diagonal = b cos 2al + (c-a)/2 sin 2al",
      sp.simplify(sp.expand_trig(D[0, 1] - (b * sp.cos(2 * al) + (c - a) / 2 * sp.sin(2 * al)))) == 0
      and sp.simplify(D[0, 1] - D[1, 0]) == 0)
ct = sp.cot(2 * th)
check("Q8(ii) a = 1+4cot^2 2th, b = 2cot 2th, c = 1",
      sp.expand(x**2 + (y + 2 * x * ct) ** 2 - ((1 + 4 * ct**2) * x**2 + 4 * ct * x * y + y**2)) == 0)
for tv in (0.05, 0.3, 0.6, 0.75):
    cv = 1 / math.tan(2 * tv)
    Mn = np.array([[1 + 4 * cv**2, 2 * cv], [2 * cv, 1]])
    Rn = np.array([[math.cos(tv), -math.sin(tv)], [math.sin(tv), math.cos(tv)]])
    Dn = Rn.T @ Mn @ Rn
    check(f"Q8(ii) theta={tv}: R^T A R = diag(cot^2, tan^2)",
          np.allclose(Dn, np.diag([1 / math.tan(tv) ** 2, math.tan(tv) ** 2])))
    ang = np.linspace(0, 2 * math.pi, 400001)
    U = np.vstack([np.cos(ang), np.sin(ang)])
    rad = 1 / np.sqrt(np.sum(U * (Mn @ U), axis=0))
    check(f"Q8(iii) theta={tv}: min/max distance tan, cot",
          math.isclose(rad.min(), math.tan(tv), rel_tol=1e-6) and math.isclose(rad.max(), 1 / math.tan(tv), rel_tol=1e-6))
for av, bv, cv in ((3, 1, 1), (1, 2, 5), (-2, 0.5, 4), (2, 3, 2)):
    t_ = 0.5 * math.atan2(2 * bv, av - cv)
    Rn = np.array([[math.cos(t_), -math.sin(t_)], [math.sin(t_), math.cos(t_)]])
    check(f"Q8(i) alpha = atan2(2b, a-c)/2 diagonalises {(av, bv, cv)}",
          abs((Rn.T @ np.array([[av, bv], [bv, cv]]) @ Rn)[0, 1]) < 1e-12)

# ---------------------------------------------------------------- Q9 rod on two springs (find equilibria numerically)
done = 0
while done < 5:
    n1, n2 = rng.uniform(0.5, 1.5, 2)
    if abs(n1 - n2) < 0.2:
        continue
    half, m, kap = rng.uniform(0.3, 0.8), rng.uniform(0.3, 1.0), rng.uniform(5, 20)

    def forces(p):
        gx, gy, ang = p
        d = half * np.array([math.cos(ang), math.sin(ang)])
        G = np.array([gx, gy])
        B_, C_ = G - d, G + d
        l1, l2 = np.linalg.norm(B_), np.linalg.norm(C_)
        TB, TC = -kap * (l1 - n1) * B_ / l1, -kap * (l2 - n2) * C_ / l2
        Fnet = TB + TC + np.array([0, -m * 9.8])
        mom = (-d[0] * TB[1] + d[1] * TB[0]) + (d[0] * TC[1] - d[1] * TC[0])
        return [Fnet[0], Fnet[1], mom]

    sol = optimize.root(forces, [0.0, -2.0, rng.uniform(-0.8, 0.8)], tol=1e-13)
    gx, gy, ang = sol.x
    d = half * np.array([math.cos(ang), math.sin(ang)])
    l1, l2 = np.linalg.norm(np.array([gx, gy]) - d), np.linalg.norm(np.array([gx, gy]) + d)
    if not sol.success or abs(math.cos(ang)) < 0.05 or l1 <= n1 or l2 <= n2:
        continue
    done += 1
    check(f"Q9 equilibrium {done}: tilted rod, G below A and l1/l2 = n1/n2",
          abs(gx) < 1e-8 and math.isclose(l1 / l2, n1 / n2, rel_tol=1e-8))

# ---------------------------------------------------------------- Q10 marble with backspin (a = w0 = f = 1)
def marble(ratio, T=10.0, dt=1e-5):
    v, w = ratio, 1.0          # v forward, w backward spin; contact velocity v + w
    t = 0.0
    while t < T:
        slip = v + w
        if slip <= 0:
            return v, w, t
        if abs(v) < 2e-5 and abs(w) < 5e-5:
            return v, w, t
        v -= dt
        w -= 2.5 * dt
        t += dt
    return v, w, t


v_, w_, t_ = marble(0.4)
check("Q10(i) v0/(a w0) = 2/5: v and w vanish together", abs(v_) < 5e-5 and abs(w_) < 1e-4)
v_, w_, t_ = marble(1 / 3)
check("Q10(ii) v0/(a w0) = 1/3: rolls back at v0/7", abs(v_ + (1 / 3) / 7) < 1e-4)

# ---------------------------------------------------------------- Q11 bell and clapper (integrate the coupled motion)
M_, k_, h_, m_, l_, g = 100.0, 1.1, 0.6, 2.0, 1.3, 9.81
for beta in (0.3, 0.6):
    def rhs(t, st):
        ph, w = st                      # bell axis angle from upward vertical; clapper is at ph + beta
        acc = g * (M_ * h_ * math.sin(ph) + m_ * l_ * math.sin(ph + beta)) / (M_ * k_**2 + m_ * l_**2)
        return [w, acc]

    def contact(t, st):                 # normal force on the clapper changes sign
        ph, w = st
        return g * math.sin(ph + beta) / l_ - rhs(t, st)[1]

    contact.terminal = True
    sol = integrate.solve_ivp(rhs, (0, 50), [0.0, 0.0], events=contact, rtol=1e-11, atol=1e-13)
    alpha = sol.y_events[0][0][0] + beta
    check(f"Q11 beta={beta}: separation at cot a = cot b - k^2/(h l) cosec b",
          math.isclose(1 / math.tan(alpha), 1 / math.tan(beta) - k_**2 / (h_ * l_ * math.sin(beta)), rel_tol=1e-7)
          and alpha > beta)

# ---------------------------------------------------------------- Q12 geometric distribution and collector
for p in (0.2, 0.5, 0.85):
    q = 1 - p
    pk = [q ** (k - 1) * p for k in range(1, 3000)]
    E = sum(k * v for k, v in enumerate(pk, 1))
    V = sum(k * k * v for k, v in enumerate(pk, 1)) - E * E
    check(f"Q12(i) p={p}: E = 1/p, Var = q/p^2", math.isclose(E, 1 / p) and math.isclose(V, q / p**2))
H52 = sum(1 / j for j in range(1, 53))
check(f"Q12(ii) 52 H_52 = {52 * H52:.3f} (exact value about 236)", abs(52 * H52 - 235.978) < 1e-2)
check("Q12(ii) 2.7^4 = 53.14, estimate 52*4.5 = 234", abs(2.7**4 - 53.1441) < 1e-9 and 52 * 4.5 == 234)
draws = rng.integers(0, 52, (20000, 900))
first = np.array([max(np.unique(r, return_index=True)[1]) + 1 if len(np.unique(r)) == 52 else 900 for r in draws])
check(f"Q12(ii) simulation mean {first.mean():.1f}", abs(first.mean() - 52 * H52) < 2.5)

# ---------------------------------------------------------------- Q13 MGF and lognormal
pdf = lambda t: math.exp(-t * t / 2) / math.sqrt(2 * math.pi)
for tv in (-1.5, 0.3, 2.0):
    val = integrate.quad(lambda t: math.exp(tv * t - t * t / 2) / math.sqrt(2 * math.pi), -40, 40, limit=200)[0]
    check(f"Q13(i) MGF at {tv}", math.isclose(val, math.exp(tv * tv / 2), rel_tol=1e-9))
for muv, sv in ((0.2, 0.5), (-1.0, 1.2)):
    E1 = integrate.quad(lambda t: math.exp(muv + sv * t) * pdf(t), -30, 30, epsabs=0, epsrel=1e-12, limit=200)[0]
    E2 = integrate.quad(lambda t: math.exp(2 * (muv + sv * t)) * pdf(t), -30, 30, epsabs=0, epsrel=1e-12, limit=200)[0]
    check(f"Q13(iii) lognormal mean and variance, mu={muv}, sigma={sv}",
          math.isclose(E1, math.exp(muv + sv * sv / 2), rel_tol=1e-8)
          and math.isclose(E2 - E1**2, math.exp(2 * muv + sv * sv) * (math.exp(sv * sv) - 1), rel_tol=1e-8))

# ---------------------------------------------------------------- Q14 plates (exact on a discrete two-point model)
m1, m2, s1, s2 = sp.symbols("m1 m2 s1 s2", positive=True)
pts = [(m1 + e1 * s1, m2 + e2 * s2) for e1 in (-1, 1) for e2 in (-1, 1)]
Ex = lambda f: sp.expand(sum(f(L, B) for L, B in pts) / 4)
EP, EA = Ex(lambda L, B: 2 * (L + B)), Ex(lambda L, B: L * B)
check("Q14 means 2(mu1+mu2) and mu1 mu2", EP == sp.expand(2 * m1 + 2 * m2) and EA == m1 * m2)
check("Q14 Var P = 4(s1^2+s2^2)", sp.expand(Ex(lambda L, B: 4 * (L + B) ** 2) - EP**2 - 4 * (s1**2 + s2**2)) == 0)
check("Q14 Var A = m1^2 s2^2 + m2^2 s1^2 + s1^2 s2^2",
      sp.expand(Ex(lambda L, B: (L * B) ** 2) - EA**2 - (m1**2 * s2**2 + m2**2 * s1**2 + s1**2 * s2**2)) == 0)
check("Q14 Cov(P, A) = 2(mu2 s1^2 + mu1 s2^2)",
      sp.expand(Ex(lambda L, B: 2 * (L + B) * L * B) - EP * EA - 2 * (m2 * s1**2 + m1 * s2**2)) == 0)

print()
if FAILS:
    print(f"{len(FAILS)} CHECK(S) FAILED:", *FAILS, sep="\n  ")
    sys.exit(1)
print("All STEP III 1997 checks passed.")
