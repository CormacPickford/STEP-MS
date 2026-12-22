"""Independent checks of every answer in 2017-S2-MS.tex.  Exits non-zero on any failure."""
import math
import random
import sys
from fractions import Fraction

import numpy as np
import sympy as sp
from mpmath import mp, mpf, quad, atan, exp as mexp, sin as msin, sqrt as msqrt, pi as mpi, log as mlog

mp.dps = 30
RESULTS = []
random.seed(2017)


def check(name, ok):
    RESULTS.append(bool(ok))
    print(("PASS " if ok else "FAIL ") + name)


def close(a, b, tol=1e-9):
    return abs(float(a) - float(b)) <= tol * max(1.0, abs(float(b)))


x, a, b, p, q, n, k = sp.symbols('x a b p q n k', real=True)

# ---------------- Q1
I = lambda m: quad(lambda t: t**m * atan(t), [0, 1])
A = mpi / 4 - mlog(2) / 2
check("Q1 (i) identity and I0", all(close((m + 1) * I(m), mpi / 4 - quad(lambda t: t**(m + 1) / (1 + t * t), [0, 1]))
                                    for m in range(9)) and close(I(0), A))
check("Q1 (ii) recurrence and I4", all(close((m + 3) * I(m + 2) + (m + 1) * I(m), mpi / 2 - mpf(1) / (m + 2))
                                       for m in range(9)) and close(I(4), (1 + mpi - 2 * mlog(2)) / 20))
check("Q1 (iii) formula with A = pi/4 - ln2/2",
      all(close((4 * m + 1) * I(4 * m), A - sum(mpf((-1)**r) / r for r in range(1, 2 * m + 1)) / 2) for m in range(1, 7)))

# ---------------- Q2
T = lambda z: (a * z - 1) / (z + b)
x2 = ((a**2 - 1) * x - (a + b)) / ((a + b) * x + (b**2 - 1))
check("Q2 x_{n+2}", sp.cancel(T(T(x)) - x2) == 0)
fix = x**2 - (a - b) * x + 1
num2 = sp.factor(sp.numer(sp.together(x2 - x)))
check("Q2 (i) factorisation", sp.expand(num2**2 - ((a + b) * fix)**2) == 0)
x4 = x2.subs(x, x2)
num4 = sp.numer(sp.cancel(sp.together(x4 - x)))
target = (a + b) * (a**2 + b**2 - 2) * fix
check("Q2 (ii) factorisation", sp.cancel(num4 / target).free_symbols == set())
x3 = ((a**3 - 2 * a - b) * x - (a**2 + a * b + b**2 - 1)) / ((a**2 + a * b + b**2 - 1) * x - (a + 2 * b - b**3))
check("Q2 x_{n+3} (sign of b^3)", sp.cancel(T(x2) - x3) == 0)
ok = True
for _ in range(40):
    th = random.uniform(0, 2 * math.pi)
    A_, B_ = math.sqrt(2) * math.cos(th), math.sqrt(2) * math.sin(th)
    if abs(A_ + B_) < 0.2:
        continue
    X = random.uniform(-2, 2)
    seq = [X]
    for _i in range(4):
        seq.append((A_ * seq[-1] - 1) / (seq[-1] + B_))
    if abs(X * X - (A_ - B_) * X + 1) > 0.05 and max(map(abs, seq)) < 1e3:
        ok &= close(seq[4], X, 1e-6) and abs(seq[2] - X) > 1e-6 and abs(seq[1] - X) > 1e-6
check("Q2 period exactly 4 on a^2+b^2=2", ok)

# ---------------- Q3
P = math.pi
grid = [i * P / 60 for i in range(-60, 61)]
check("Q3 (i) three lines lie in the set",
      all(abs(math.sin(y) - math.sin(u)) < 1e-12 for u in grid for y in (u, P - u, -P - u) if abs(y) <= P + 1e-12))
ok = True
for u in grid:
    for y in grid:
        if abs(math.sin(y) - math.sin(u)) < 1e-12:
            on_line = any(abs(y - v) < 1e-9 for v in (u, P - u, -P - u))
            corner = abs(abs(u) - P) < 1e-9 and abs(abs(y) - P) < 1e-9
            ok &= on_line or corner
check("Q3 (i) nothing else except the corner points", ok)
check("Q3 corner points (-pi,pi), (pi,-pi) satisfy (i) and (ii)",
      all(abs(math.sin(v) - k_ * math.sin(u)) < 1e-12 for u, v in [(-P, P), (P, -P)] for k_ in (1, 0.5)))
yx = sp.asin(sp.sin(x) / 2)
pts = [0.1, 0.4, 0.9, 1.3]
check("Q3 (ii) y' and y''",
      all(close(sp.diff(yx, x).subs(x, u).evalf(), math.cos(u) / math.sqrt(4 - math.sin(u)**2)) and
          close(sp.diff(yx, x, 2).subs(x, u).evalf(), -3 * math.sin(u) / (4 - math.sin(u)**2)**1.5) for u in pts))
ok = True
for u in grid:
    y1 = math.asin(math.sin(u) / 2)
    ys = [y1] + ([P - y1] if u >= 0 else []) + ([-P - y1] if u <= 0 else [])
    ok &= all(abs(math.sin(v) - math.sin(u) / 2) < 1e-12 and abs(v) <= P + 1e-9 for v in ys)
    ok &= all(abs(math.cos(s * math.acos(math.sin(u) / 2)) - math.sin(u) / 2) < 1e-12 for s in (1, -1))
check("Q3 (ii), (iii) plotted branches", ok)
check("Q3 end point (pi/2, pi/6)", close(math.asin(0.5), P / 6))

# ---------------- Q4
check("Q4 (i)", all((math.exp(t) - 1) / (math.exp(t) + 1) <= t / 2 for t in [i / 100 for i in range(1, 2000)]))
check("Q4 (ii)", quad(lambda t: mexp(-t * t / 2), [0, 1]) >= 12 * (1 - mexp(-mpf(1) / 4))**2)
J = quad(lambda t: msqrt(msin(t)), [0, mpi / 2])
check("Q4 (iii) bounds", 64 / (25 * mpi) <= J <= msqrt(mpi / 2))
check("Q4 (iii) integrals 4/5 and pi/4",
      close(quad(lambda t: mp.cos(t) * msin(t)**0.25, [0, mpi / 2]), 0.8, 1e-8) and
      close(quad(lambda t: mp.cos(t)**2, [0, mpi / 2]), mpi / 4))

# ---------------- Q5
nn = -(p + 2 / p)
check("Q5 (i) N on normal", sp.simplify(2 * nn - (-p * (nn**2 - p**2) + 2 * p)) == 0)
PN2 = ((p**2 - nn**2))**2 + (2 * p - 2 * nn)**2
check("Q5 (ii) PN^2", sp.simplify(PN2 - 16 * (p**2 + 1)**3 / p**4) == 0)
f = 16 * (p**2 + 1)**3 / p**4
check("Q5 (ii) derivative", sp.simplify(sp.diff(f, p) - 16 * 2 * (p**2 + 1)**2 * (p**2 - 2) / p**5) == 0)
grid5 = np.linspace(0.3, 6, 100001)
check("Q5 (ii) minimum at sqrt 2", abs(grid5[np.argmin(16 * (grid5**2 + 1)**3 / grid5**4)] - math.sqrt(2)) < 1e-3)
ok = True
for pv in [0.3, 0.7, 2.5, -1.9, math.sqrt(2)]:
    nv = -(pv + 2 / pv)
    # circle on PN as diameter: (x-xP)(x-xN)+(y-yP)(y-yN)=0 with x=t^2, y=2t
    roots = np.roots(np.polymul([1, 0, -pv**2], [1, 0, -nv**2]) + np.concatenate([[0, 0], np.polymul([2, -2 * pv], [2, -2 * nv])]))
    others = [r.real for r in roots if abs(r.imag) < 1e-7 and abs(r - pv) > 1e-4 and abs(r - nv) > 1e-4]
    ok &= any(abs(2 - (pv**2 - qv**2 + 2 * qv / pv)) < 1e-6 for qv in others)
    if close(pv, math.sqrt(2)):
        ok &= any(abs(r) < 1e-6 for r in others)
check("Q5 (iii) relation, and Q = O at the minimum", ok)

# ---------------- Q6
s, ok1, ok2 = 0.0, True, True
for m in range(1, 100001):
    s += 1 / math.sqrt(m)
    ok1 &= s <= 2 * math.sqrt(m) - 1 + 1e-9
    ok2 &= s >= 2 * math.sqrt(m) + 0.5 / math.sqrt(m) - 1.5 - 1e-9
check("Q6 upper bound", ok1)
check("Q6 lower bound with C = 3/2", ok2)
check("Q6 equality at n = 1, so C cannot be smaller", close(2 + 0.5 - 1.5, 1))
check("Q6 squared inequality", sp.expand((4 * k + 1)**2 * (k + 1) - (4 * k + 3)**2 * k) == 1)

# ---------------- Q7
F = lambda t: t**t
G = lambda t: t**(t**t)
check("Q7 (i) ordering", all(t < G(t) < F(t) for t in np.linspace(0.01, 0.98, 500)) and
      all(t < F(t) < G(t) for t in np.linspace(1.02, 2.5, 500)))
fx = x**x
check("Q7 (ii) stationary point", sp.simplify(sp.diff(fx, x).subs(x, sp.exp(-1))) == 0)
check("Q7 (iii) limits", close(F(1e-12), 1, 1e-9) and G(1e-12) < 1e-10)
check("Q7 (iv) 1/x + ln x >= 1", all(1 / t + math.log(t) >= 1 for t in np.linspace(0.01, 50, 5000)))
gx = x**(x**x)
gform = gx * fx * (1 / x + sp.log(x) + sp.log(x)**2)
check("Q7 (iv) g' formula and sign",
      all(close(sp.diff(gx, x).subs(x, sp.Rational(u, 10)).evalf(30), gform.subs(x, sp.Rational(u, 10)).evalf(30))
          and gform.subs(x, sp.Rational(u, 10)).evalf() > 0 for u in (1, 3, 7, 10, 13, 20)))
check("Q7 unit gradients at (1,1)", close(sp.diff(fx, x).subs(x, 1), 1) and close(sp.diff(gx, x).subs(x, 1).evalf(), 1))

# ---------------- Q8
ok = True
rot = lambda w: np.array([-w[1], w[0]])
for _ in range(200):
    A_, B_, C_ = (np.array([random.uniform(-3, 3), random.uniform(-3, 3)]) for _i in range(3))
    u = rot(C_ - B_) * random.choice([-2.0, 0.5, 3.0])
    if abs(np.dot(u, A_ - C_)) < 0.3:
        continue
    lam = np.dot(B_ - A_, A_ - C_) / np.dot(u, A_ - C_)
    Pp = A_ + lam * u
    scale = 1 + np.linalg.norm(Pp)**2
    ok &= abs(np.dot(Pp - B_, C_ - A_)) < 1e-8 * scale and abs(np.dot(Pp - C_, B_ - A_)) < 1e-8 * scale
    lhs = np.dot(Pp - C_, B_ - A_)
    rhs = -np.dot(A_ - C_, A_ - B_ + lam * u)
    ok &= abs(lhs - rhs) < 1e-8 * scale
check("Q8 P, CP perpendicular to AB, factorised identity", ok)

# ---------------- Q9
th, F_, F1, R, N, W, kk = sp.symbols('theta F F1 R N W k', positive=True)
sol = sp.solve([F_ - F1, R * sp.sin(th) - F_ - F1 * sp.cos(th), N - W - R * sp.cos(th) - F1 * sp.sin(th),
                kk * W - 2 * R * sp.cos(th) - 2 * F1 * sp.sin(th)], [F1, R, N, W], dict=True)[0]
check("Q9 R and N", sp.simplify(sol[R] - F_ * (1 + sp.cos(th)) / sp.sin(th)) == 0 and
      sp.simplify(sol[N] - (1 + 2 / kk) * (1 + sp.cos(th)) / sp.sin(th) * F_) == 0)
check("Q9 (iii) 2 sin <= 1 + cos iff sin <= 4/5 (acute)",
      all((2 * math.sin(t) <= 1 + math.cos(t) + 1e-12) == (math.sin(t) <= 0.8 + 1e-12)
          for t in np.linspace(0.001, math.pi / 2, 5000)))
check("Q9 r = 5a is the limit", close((5 - 1) / 5, 0.8))

# ---------------- Q10
ok = True
for regime in ("i", "ii"):
    for _ in range(20):
        m, acc, d, Ac = (random.uniform(0.5, 3) for _i in range(4))
        if regime == "i":
            Rr = m * acc * random.uniform(1.05, 2)
        else:
            lo = max(m * acc - 2 * Ac * acc * d, 0)
            Rr = random.uniform(lo, m * acc)
            if not (m * acc - 2 * Ac * acc * d < Rr < m * acc):
                continue
        first = quad(lambda s_: m * acc + Rr + Ac * 2 * acc * s_, [0, d])
        F2 = lambda s_: -m * acc + Rr + Ac * 2 * acc * (d - s_)
        cut = d - (m * acc - Rr) / (2 * acc * Ac) if regime == "ii" else d
        second = quad(F2, [0, cut])
        want = 2 * Ac * acc * d**2 + 2 * Rr * d + (0 if regime == "i" else (m * acc - Rr)**2 / (4 * Ac * acc))
        ok &= close(first + second, want, 1e-8)
check("Q10 total work in both regimes", ok)

# ---------------- Q11  (units a = g = 1)
u0 = math.sqrt(5)
al = math.atan(3)
y = lambda X, alpha, sp_=u0: X * math.tan(alpha) - X**2 / (2 * sp_**2 * math.cos(alpha)**2)
check("Q11 (i) clears both walls", close(y(1, al), 2) and close(y(2, al), 2))
vx, vy = u0 * math.cos(al), u0 * math.sin(al)
t1 = 1 / vx
check("Q11 (i) speed 1 and 45 degrees at first wall", close(math.hypot(vx, vy - t1), 1) and close((vy - t1) / vx, 1))
ok = True
for h in np.linspace(0.001, 0.499, 60):
    v2 = 1 - 2 * h
    disc = 4 * v2**2 + 4 * (2 * h * v2 - 1)
    ok &= close(disc, -8 * h, 1e-8)
    for beta in np.linspace(-1.55, 1.55, 400):
        ok &= h + math.tan(beta) - (1 + math.tan(beta)**2) / (2 * v2) < 0
check("Q11 (ii) discriminant and never clears the second wall", ok)

# ---------------- Q12
lam, mu, Tt = 1.3, 0.7, 2.0
pois = lambda m, r: math.exp(-m) * m**r / math.factorial(r)
check("Q12 (i) total is Po((lambda+mu)T)",
      all(close(sum(pois(lam * Tt, r) * pois(mu * Tt, m - r) for r in range(m + 1)), pois((lam + mu) * Tt, m)) for m in range(15)))
check("Q12 (ii) binomial", all(close(pois(lam * Tt, r) * pois(mu * Tt, 6 - r) / pois((lam + mu) * Tt, 6),
      math.comb(6, r) * (lam / (lam + mu))**r * (mu / (lam + mu))**(6 - r)) for r in range(7)))
check("Q12 (iii) P(Adam first)", close(quad(lambda t: lam * mexp(-lam * t) * mexp(-mu * t), [0, mp.inf]), lam / (lam + mu)))
E4 = 1 / lam + 1 / mu - 1 / (lam + mu)
check("Q12 (iv) exact integral", close(quad(lambda t: 1 - (1 - mexp(-lam * t)) * (1 - mexp(-mu * t)), [0, mp.inf]), E4))
rng = np.random.default_rng(2017)
sim = np.maximum(rng.exponential(1 / lam, 10**6), rng.exponential(1 / mu, 10**6)).mean()
check("Q12 (iv) simulation", abs(sim - E4) < 0.01)

# ---------------- Q13
for m in (2, 5, 11):
    pa = [Fraction(1, m) for _ in range(m)]
    check(f"Q13 (ii) mean, n={m}", sum((i + 1) * v for i, v in enumerate(pa)) == Fraction(m + 1, 2))
    check(f"Q13 (i) mean, n={m}", close(sum(i * (1 / m) * (1 - 1 / m)**(i - 1) for i in range(1, 5000)), m))
    surv, ok = Fraction(1), True
    partial = Fraction(0)
    for i in range(1, 200):
        hit = Fraction(1, m + i - 1)
        pk = surv * hit
        surv *= 1 - hit
        ok &= pk == Fraction(m - 1, (m + i - 1) * (m + i - 2))
        partial += i * pk
    ident = (m - 1) * (sum(Fraction(1, m + i - 2) for i in range(1, 200)) - Fraction(199, m + 198))
    check(f"Q13 (iii) probabilities and partial-sum identity, n={m}", ok and partial == ident)

print(f"\n{sum(RESULTS)}/{len(RESULTS)} checks passed")
sys.exit(0 if all(RESULTS) else 1)
