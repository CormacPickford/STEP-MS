"""Independent checks of every answer in 2018-S3-MS.tex.  Exits non-zero on any failure."""
import cmath
import math
import random
import sys
from fractions import Fraction
from itertools import combinations

import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp

RESULTS = []
random.seed(2018)


def check(name, ok):
    RESULTS.append(bool(ok))
    print(("PASS " if ok else "FAIL ") + name)


def close(a, b, tol=1e-9):
    return abs(a - b) <= tol * max(1.0, abs(b))


x, b, u, v, p, q, n, y = sp.symbols('x b u v p q n y')

# ---------------- Q1
f = b - 1 / b - 1 / b**2
g = b + 3 / b - 1 / b**2
check("Q1 (i) derivative of f", sp.simplify(sp.diff(f, b) - (b + 1) * (b**2 - b + 2) / b**3) == 0 and f.subs(b, -1) == -1)
check("Q1 (i) derivative of g", sp.simplify(sp.diff(g, b) - (b - 1)**2 * (b + 2) / b**3) == 0
      and g.subs(b, -2) == sp.Rational(-15, 4) and g.subs(b, 1) == 3)
check("Q1 (iii) factorisation", sp.expand((b - 1) * (4 * b**2 + 3 * b + 1) - (4 * b**3 - b**2 - 2 * b - 1)) == 0)
check("Q1 (iv) factorisation", sp.expand((b - 1)**2 * (4 * b - 1) - (4 * b**3 - 9 * b**2 + 6 * b - 1)) == 0)
for target, bound in ((-1, -1), (3, 3)):
    worst = -1e18
    ident = True
    for i in range(-200000, 200001):
        bb = i / 20000
        if bb == 0:
            continue
        alpha = 1 / bb - target
        if alpha * alpha - 4 * bb < -1e-12:
            continue
        r = cmath.sqrt(alpha * alpha - 4 * bb)
        r1, r2 = ((-alpha + r) / 2).real, ((-alpha - r) / 2).real
        if abs(bb) > 0.05:
            ident = ident and close(r1 + r2 + 1 / (r1 * r2), target, 1e-6)
        worst = max(worst, -alpha / bb + bb)
    check(f"Q1 greatest value when first expression is {target}", ident and close(worst, bound, 1e-6))

# ---------------- Q2
z = sp.exp(-x**2)
ys = [sp.expand(sp.simplify((-1)**m * sp.diff(z, x, m) / z)) for m in range(12)]
check("Q2 (i)", all(sp.expand(sp.diff(ys[m], x) - 2 * x * ys[m] + ys[m + 1]) == 0 for m in range(0, 11)))
check("Q2 (ii) recurrence", all(sp.expand(ys[m + 1] - 2 * x * ys[m] + 2 * m * ys[m - 1]) == 0 for m in range(1, 11)))
check("Q2 deduction", all(sp.expand(ys[m + 1]**2 - ys[m] * ys[m + 2] - 2 * m * (ys[m]**2 - ys[m - 1] * ys[m + 1]) - 2 * ys[m]**2) == 0 for m in range(1, 10)))
turan = [sp.lambdify(x, ys[m]**2 - ys[m - 1] * ys[m + 1], 'mpmath') for m in range(1, 9)]
check("Q2 (iii) positivity", all(F(sp.Float(i / 20, 30)) > 0 for F in turan for i in range(-100, 101)))

# ---------------- Q3
X = sp.symbols('X', positive=True)
P, Q, N = sp.symbols('p q n')
Y = sp.Function('Y')(X)
L = X**2 * Y.diff(X, 2) + (1 - 2 * P) * X * Y.diff(X) + (P**2 - Q**2) * Y
for sign in (1, -1):
    c, bb, a = sign * Q - P, 1 - 2 * sign * Q, 1 + P + sign * Q
    form = X**a * sp.diff(X**bb * sp.diff(X**c * Y, X), X)
    check(f"Q3 factorised form, sign {sign}", sp.simplify(sp.expand(form - L)) == 0)


def op(expr, qq):
    return X**2 * sp.diff(expr, X, 2) + (1 - 2 * P) * X * sp.diff(expr, X) + (P**2 - qq**2) * expr


A, B = sp.symbols('A B')
check("Q3 (i) general solutions", sp.simplify(op(A * X**(P + Q) + B * X**(P - Q), Q)) == 0 and sp.simplify(op(X**P * (A * sp.log(X) + B), 0)) == 0)
check("Q3 (ii) n != p", sp.simplify(op(X**N / (N - P)**2 + X**P * (A * sp.log(X) + B), 0) - X**N) == 0)
check("Q3 (ii) n = p", sp.simplify(op(X**P * (sp.log(X)**2 / 2 + A * sp.log(X) + B), 0) - X**P) == 0)

# ---------------- Q4
ok1 = ok2 = True
for _ in range(2000):
    a_ = random.uniform(1, 5)
    b_ = random.uniform(.1, .99) * a_
    th = random.uniform(-math.pi, math.pi)
    if abs(math.cos(th)) < .05 or abs(math.sin(th)) < .05:
        continue
    s = math.sin(th)
    Px, Py = a_ / math.cos(th), b_ * math.tan(th)
    ok1 = ok1 and close(b_ * Px - a_ * Py * s, a_ * b_ * math.cos(th), 1e-8)
    S = (a_ * math.cos(th) / (1 - s), b_ * math.cos(th) / (1 - s))
    T = (a_ * math.cos(th) / (1 + s), -b_ * math.cos(th) / (1 + s))
    ok1 = ok1 and close((S[0] + T[0]) / 2, Px, 1e-7) and close((S[1] + T[1]) / 2, Py, 1e-7)
    t = -b_**2 / (a_**2 * s)
    if abs(t) <= 1:
        ph = random.choice([math.asin(t), math.pi - math.asin(t)])
        xi, yi = np.linalg.solve([[b_, -a_ * s], [b_, -a_ * t]], [a_ * b_ * math.cos(th), a_ * b_ * math.cos(ph)])
        ok2 = ok2 and close(xi**2 + yi**2, a_**2 - b_**2, 1e-7)
        ok2 = ok2 and close(xi**2, a_**2 * math.sin(ph - th)**2 / (t - s)**2, 1e-7)
        ok2 = ok2 and close(yi**2, -a_**2 * s * t * (math.cos(th) - math.cos(ph))**2 / (t - s)**2, 1e-7)
check("Q4 tangent and midpoint", ok1)
check("Q4 (ii) intersection of perpendicular tangents", ok2)

# ---------------- Q5
ok1 = ok2 = True
for _ in range(5000):
    K = random.randint(1, 7)
    a = [random.uniform(.1, 10) for _ in range(K + 1)]
    A_ = lambda m: sum(a[:m]) / m
    G_ = lambda m: math.prod(a[:m])**(1 / m)
    lam = (a[K] / G_(K))**(1 / (K + 1))
    lhs = (K + 1) * (A_(K + 1) - G_(K + 1)) - K * (A_(K) - G_(K))
    ok1 = ok1 and close(lhs, G_(K) * (lam**(K + 1) - (K + 1) * lam + K), 1e-8)
    ok2 = ok2 and A_(K + 1) >= G_(K + 1) - 1e-12 and lhs >= -1e-9
check("Q5 (i) identity", ok1)
check("Q5 (ii),(iii) inequalities", ok2)

# ---------------- Q6
ok1 = ok2 = True
for _ in range(2000):
    a, b_, c, d = [cmath.exp(1j * t) for t in sorted(random.uniform(0, 2 * math.pi) for _ in range(4))]
    if abs(a * c - b_ * d) < 0.05:
        continue
    s, t = np.linalg.solve(np.array([[(c - a).real, -(d - b_).real], [(c - a).imag, -(d - b_).imag]]), [(b_ - a).real, (b_ - a).imag])
    qq = a + s * (c - a)
    ok1 = ok1 and abs(qq + a * c * qq.conjugate() - a - c) < 1e-8
    ok1 = ok1 and abs((a * c - b_ * d) * (qq + qq.conjugate()) - ((a - b_) * (1 + c * d) + (c - d) * (1 + a * b_))) < 1e-8
for _ in range(2000):
    pr = random.uniform(1.2, 4) * random.choice([1, -1])
    pts = []
    for _j in range(2):
        a = cmath.exp(1j * random.uniform(0, 2 * math.pi))
        # second intersection of the line through pr and a with the unit circle
        b_ = (a - pr) / (pr * a - 1)
        pts += [a, b_]
    a, b_, c, d = pts
    if abs(a * c - b_ * d) < 0.05 or min(abs(a - b_), abs(c - d), abs(a - c), abs(b_ - d)) < 0.05:
        continue
    qc = ((a + c) - (b_ + d)) / (a * c - b_ * d)
    qq = qc.conjugate()
    ok2 = ok2 and abs(abs(b_) - 1) < 1e-9 and abs(pr * (1 + a * b_) - a - b_) < 1e-8 and abs(pr * (qq + qc) - 2) < 1e-7
check("Q6 (i),(ii)", ok1)
check("Q6 (iii) p(q+q*) = 2", ok2)

# ---------------- Q7
ok = True
for m_ in range(1, 9):
    poly = [(-1)**j * math.comb(2 * m_ + 1, 2 * j + 1) for j in range(m_ + 1)]
    want = sorted(1 / math.tan(m * math.pi / (2 * m_ + 1))**2 for m in range(1, m_ + 1))
    got = sorted(np.roots(poly).real)
    ok = ok and all(close(g_, w, 1e-6) for g_, w in zip(got, want)) and close(sum(want), m_ * (2 * m_ - 1) / 3)
check("Q7 roots and sum for n<=8", ok)
th = 0.37
check("Q7 (i) identity", all(close((((1 / math.tan(th) + 1j)**(2 * m + 1) - (1 / math.tan(th) - 1j)**(2 * m + 1)) / 2j).real,
                                   math.sin((2 * m + 1) * th) / math.sin(th)**(2 * m + 1), 1e-8) for m in range(1, 8)))
M = 10**6
s2 = sum(1 / m**2 for m in range(1, M + 1))
lo, hi = M * (2 * M - 1) * math.pi**2 / (3 * (2 * M + 1)**2), M * (2 * M + 2) * math.pi**2 / (3 * (2 * M + 1)**2)
check("Q7 (iii) bounds and limit", lo < s2 < hi and abs(lo - math.pi**2 / 6) < 1e-5 and abs(hi - math.pi**2 / 6) < 1e-5)


# ---------------- Q8
def frac_integral(m, K=200000):
    # integral of {m/x}/(1+x) over (0,1): substitute y=m/x, sum exactly over y in [j, j+1]
    total = 0.0
    for j in range(m, K):
        # integrand in y: (y-j) * m / (y (y+m))
        total += (j + m) * math.log((j + 1 + m) / (j + m)) - j * math.log((j + 1) / j)
    return total + 0.5 * m / K   # tail: average fractional part 1/2


check("Q8 (ii) {1/x}", close(frac_integral(1), 1 - math.log(2), 1e-6))
check("Q8 (ii) {2/x}", close(frac_integral(2), 2 - math.log(16 / 3), 1e-6))

# ---------------- Q9
k_, e_ = 1 / 34, 0.5
ok1 = ok2 = True
for u0, v0 in ((1.0, 7.0), (0.5, 4.0), (1.0, 6.5), (1.0, 2.0)):
    us, uu, vv = [u0], u0, -v0       # velocities towards the wall
    for m in range(1, 60):
        mom = uu + k_ * vv
        rel = e_ * (uu - vv)
        unew = (mom - k_ * rel) / (1 + k_)
        uu, vv = unew, -(unew + rel)   # wall reverses Q
        us.append(unew)
    A_, B_ = 3 * v0 - 17 * u0, 18 * u0 - 3 * v0
    ok1 = ok1 and all(close(us[m], A_ * 0.7**m + B_ * (5 / 7)**m) for m in range(60))
    ok1 = ok1 and all(abs((1 + k_) * us[m] - (1 - k_) * (1 + e_) * us[m - 1] + e_ * (1 + k_) * us[m - 2]) < 1e-9 for m in range(2, 60))
    if 0 < 6 * u0 < v0:
        big = A_ * 0.7**500 + B_ * (5 / 7)**500
        ok2 = ok2 and big < 0
check("Q9 recurrence and closed form against collision simulation", ok1)
check("Q9 u_n negative for large n", ok2)

# ---------------- Q10
ok = True
for M_, m_, a_ in ((1.0, 1.5, 1.0), (2.0, 0.7, 0.5), (1.0, 4.0, 2.0)):
    beta = math.asin(m_ / (M_ + m_))
    A_ = np.array([0.0, 0.0])
    O = np.array([-a_ * math.sin(beta), -a_ * math.cos(beta)])
    Pp = O + np.array([a_, 0])
    G = (M_ * O + m_ * Pp) / (M_ + m_)
    ok = ok and close(G[0], 0) and close(np.linalg.norm(Pp - A_) / a_, math.sqrt(2 * M_ / (M_ + m_))) and close(np.linalg.norm(G), a_ * math.cos(beta))
check("Q10 equilibrium, AP and AG", ok)
# energy: rotate the whole body about A and compare the true height of G with a cos(beta) (1 - cos theta)
ok = True
for M_, m_, a_ in ((1.0, 1.5, 1.0), (2.0, 0.7, 0.5)):
    beta = math.asin(m_ / (M_ + m_))
    for th in (0.1, 0.9, -1.4):
        R = np.array([[math.cos(th), -math.sin(th)], [math.sin(th), math.cos(th)]])
        G = np.array([0.0, -a_ * math.cos(beta)])
        ok = ok and close((R @ G - G)[1], a_ * math.cos(beta) * (1 - math.cos(th)))
    AP2 = 2 * a_**2 * (1 - math.sin(beta))
    ok = ok and close(0.5 * m_ * AP2, (1 - math.sin(beta)) * m_ * a_**2)
check("Q10 potential and particle kinetic energy", ok)
g_ = 9.8
a_ = 0.8
rhs = lambda t, s: [s[1], -20 * g_ / (27 * a_) * math.sin(s[0])]


def cross(t, s):
    return s[1]


cross.direction = -1
sol = solve_ivp(rhs, (0, 10), [-0.001, 0.0], events=cross, rtol=1e-11, atol=1e-14)
period = sol.t_events[0][1] - sol.t_events[0][0] if len(sol.t_events[0]) > 1 else sol.t_events[0][0]
check("Q10 period", close(period, 3 * math.pi * math.sqrt(3 * a_ / (5 * g_)), 1e-5))
check("Q10 coefficient 27/10", Fraction(3, 2) + 2 * Fraction(2, 5) * Fraction(3, 2) == Fraction(27, 10))

# ---------------- Q11
bl, gr = 1.3, 9.8
ok = True
for al in (0.2, 0.7, 1.1, 1.4):
    V = math.sqrt(bl * gr * math.cos(al))
    T = 4 * V * math.sin(al) / gr
    pos = lambda t: (bl * math.sin(al) - V * t * math.cos(al), bl * math.cos(al) + V * t * math.sin(al) - gr * t * t / 2)
    ok = ok and close(math.hypot(*pos(T)), bl) and all(math.hypot(*pos(T * j / 100)) < bl + 1e-12 for j in range(1, 100))
    ok = ok and close((V * math.sin(al) - gr * T) / (-V * math.cos(al)), 3 * math.tan(al))
check("Q11 flight returns to the circle at T with tan(beta)=3 tan(alpha)", ok)
al = math.asin(math.sqrt((1 + math.sqrt(3)) / 4))
V = math.sqrt(bl * gr * math.cos(al))
T = 4 * V * math.sin(al) / gr
px, py = bl * math.sin(al) - V * T * math.cos(al), bl * math.cos(al) + V * T * math.sin(al) - gr * T * T / 2
vx, vy = -V * math.cos(al), V * math.sin(al) - gr * T
check("Q11 velocity radial at the stated angle", abs(px * vy - py * vx) < 1e-9)

# ---------------- Q12
check("Q12 binomial identities", all(m * math.comb(nn, m) == nn * math.comb(nn - 1, m - 1) and (nn - m) * math.comb(nn, m) == nn * math.comb(nn - 1, m)
                                    for nn in range(1, 20) for m in range(1, nn + 1)))
ok = True
for nn in range(1, 9):
    for kk in range(1, nn + 1):
        cdf = sum(math.comb(nn, m) * y**m * (1 - y)**(nn - m) for m in range(kk, nn + 1))
        pdf = nn * math.comb(nn - 1, kk - 1) * y**(kk - 1) * (1 - y)**(nn - kk)
        ok = ok and sp.expand(sp.diff(cdf, y) - pdf) == 0
        ok = ok and sp.integrate(sp.expand(y**(kk - 1) * (1 - y)**(nn - kk)), (y, 0, 1)) == sp.Rational(1, nn * math.comb(nn - 1, kk - 1))
        ok = ok and sp.integrate(sp.expand(y * pdf), (y, 0, 1)) == sp.Rational(kk, nn + 1)
check("Q12 density, integral and mean for n<=8", ok)
trials, hits = 200000, 0
for _ in range(trials):
    hits += sorted(random.random() for _ in range(5))[2] <= 0.4
want = sum(math.comb(5, m) * 0.4**m * 0.6**(5 - m) for m in range(3, 6))
check("Q12 distribution by simulation", abs(hits / trials - want) < 0.005)


# ---------------- Q13
def stats(lam, step):
    pr, tot, mean, gen = math.exp(-lam), 0.0, 0.0, 0.0
    t = 0.6
    for r in range(0, 200):
        if r % step == 0:
            tot += pr
            mean += r * pr
            gen += pr * t**r
        pr *= lam / (r + 1)
    return tot, mean / tot, gen / tot


ok1 = ok2 = True
for lam in (0.3, 1, 2.5, 3 * math.pi / 2, 7):
    tot, mean, gen = stats(lam, 2)
    ok1 = ok1 and close(tot, (1 + math.exp(-2 * lam)) / 2) and close(mean, lam * math.tanh(lam)) and mean < lam
    ok1 = ok1 and close(gen, math.cosh(0.6 * lam) / math.cosh(lam))
    tot, mean, gen = stats(lam, 4)
    ch, cs = math.cosh(lam), math.cos(lam)
    ok2 = ok2 and close(tot, (ch + cs) / (2 * math.exp(lam))) and close(mean, lam * (math.sinh(lam) - math.sin(lam)) / (ch + cs))
    ok2 = ok2 and close(gen, (math.cosh(0.6 * lam) + math.cos(0.6 * lam)) / (ch + cs))
check("Q13 (i) Y", ok1)
check("Q13 (ii) Z", ok2)
check("Q13 (ii) counterexample", stats(3 * math.pi / 2, 4)[1] > 3 * math.pi / 2)

print(f"\n{sum(RESULTS)}/{len(RESULTS)} checks passed")
sys.exit(0 if all(RESULTS) else 1)
