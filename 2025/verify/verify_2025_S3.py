#!/usr/bin/env python3
"""Independent checks of every answer and key intermediate result in 2025-S3-MS.tex."""
import cmath
import math
import random
from fractions import Fraction

import mpmath as mp
import numpy as np
import sympy as sp

results = []


def check(name, cond):
    ok = bool(cond)
    results.append(ok)
    print(("PASS " if ok else "FAIL ") + name)


def close(a, b, tol=1e-9):
    return abs(a - b) <= tol * max(1.0, abs(a), abs(b))


rnd = random.Random(2025)
mp.mp.dps = 30
pi = math.pi

# ---------------- Q1
b = lambda p, q: mp.quad(lambda x: x ** (p - 1) * (1 - x) ** (q - 1), [0, mp.mpf(1) / 2, 1])
ok = True
for p, q in [(1.5, 2.5), (2, 3.25), (3, 3)]:
    p, q = mp.mpf(p), mp.mpf(q)
    ok &= close(b(p, q), b(q, p)) and close(b(p + 1, q), b(p, q) - b(p, q + 1))
    ok &= close(b(p + 1, p), b(p, p) / 2) and close(b(p, p), b(p, 0.5) / 2 ** (2 * p - 1), 1e-7)
    ok &= close(b(p, q), 2 * mp.quad(lambda t: mp.sin(t) ** (2 * p - 1) * mp.cos(t) ** (2 * q - 1), [0, mp.pi / 2]))
    ok &= close(b(p, q), mp.quad(lambda t: t ** (p - 1) / (1 + t) ** (p + q), [0, 1, mp.inf]), 1e-8)
check("Q1(i)-(iv) identities", ok)
check("Q1(v)", close(mp.quad(lambda t: t**1.5 / (1 + t) ** 6, [0, 1, mp.inf]), 3 * mp.pi / 256))
th = 0.7
check("Q1(v) alternative integrand", close(
    2 * math.sin(th) ** 4 * math.cos(th) ** 6,
    (math.cos(10 * th) + 2 * math.cos(8 * th) - 3 * math.cos(6 * th) - 8 * math.cos(4 * th)
     + 2 * math.cos(2 * th) + 6) / 256))

# ---------------- Q2
F = Fraction
f = lambda x: 7 - 2 * abs(x)


def it(x, n):
    for _ in range(n):
        x = f(x)
    return x


def solve_iter(n, target=None):
    """All x with f^n(x) = x (target None) or f^n(x) = target, over every sign pattern."""
    out = set()
    for mask in range(2**n):
        signs = [1 if mask >> i & 1 else -1 for i in range(n)]
        A, B = F(1), F(0)  # value = A x + B
        for s in signs:
            A, B = -2 * s * A, 7 - 2 * s * B
        x = B / (1 - A) if target is None else (target - B) / A
        if it(x, n) == (x if target is None else target):
            out.add(x)
    return out


check("Q2(i)(b)", solve_iter(2) == {F(7, 3), F(-7), F(-7, 5), F(21, 5)})
check("Q2(i)(c)", {x for x in solve_iter(2) if f(x) != x} == {F(-7, 5), F(21, 5)})
seq = [F(28, 5)]
for _ in range(7):
    seq.append(f(seq[-1]))
check("Q2(i)(d)", seq[2:6] == [F(-7, 5), F(21, 5)] * 2 and not {seq[0], seq[1]} & {seq[2], seq[3]})
sol3 = {F(7, 3), F(-7), F(1), F(5), F(-3), F(-7, 9), F(49, 9), F(-35, 9)}
check("Q2(ii)(b)", solve_iter(3) == sol3)


def starts(cycle):
    out = set()
    for tgt in cycle:
        for a in solve_iter(3, tgt):
            if not {it(a, 0), it(a, 1), it(a, 2)} & {it(a, 3), it(a, 4), it(a, 5)}:
                out.add(a)
    return out


pm = lambda *l: {s * F(x) for x in l for s in (1, -1)}
main = pm("1/2", "3/2", "5/2", "9/2", "11/2", "13/2", "7/18", "35/18", "49/18", "77/18", "91/18", "119/18")
check("Q2(ii)(c) list of starting values", starts(sol3 - {F(7, 3), F(-7)}) == main)
check("Q2(ii)(c) extra values when a fixed point counts", starts(sol3) - main == pm("7/2", "7/6", "35/6"))
check("Q2 graph features", f(f(F(7, 2))) == 7 and f(f(0)) == -7 and f(f(7)) == f(7) == -7
      and all(it(F(x, 4), 3) == 7 for x in (7, 21, -7, -21)) and all(it(F(x, 2), 3) == -7 for x in (0, 7, -7, 14, -14)))

# ---------------- Q3
ok3 = ok4 = True
for _ in range(2000):
    a = rnd.uniform(0.1, 5)
    bb = a + rnd.uniform(0.1, 5)
    fa = rnd.uniform(0.2, 9)
    fb = rnd.uniform(0.05, 0.999) * fa  # decreasing
    m = (bb * fa + a * fb) / (fa + fb)
    ok3 &= abs(fa + (-fb - fa) / (bb - a) * (m - a)) < 1e-9
    c = (bb * fa ** (1 / 3) + a * fb ** (1 / 3)) / (fa ** (1 / 3) + fb ** (1 / 3))
    pco = fa / (c - a) ** 3
    ok4 &= close(pco * (c - bb) ** 3, -fb) and close((c - a) / (bb - c), (fa / fb) ** (1 / 3)) and c < m
    mf = lambda g: (bb * g(a) + a * g(bb)) / (g(a) + g(bb))
    ok3 &= close(mf(math.sqrt), math.sqrt(a * bb))
    ok3 &= all(close(mf(lambda x: x**-n), (a ** (n + 1) + bb ** (n + 1)) / (a**n + bb**n)) for n in range(1, 6))
    ok3 &= (a + bb) / 2 > math.sqrt(a * bb) > 2 * a * bb / (a + bb)
    ok3 &= close(mf(lambda x: 1), (a + bb) / 2) and close(mf(lambda x: x), 2 * a * bb / (a + bb))
check("Q3(i)-(iii)", ok3)
check("Q3(iv)", ok4)

# ---------------- Q4
x1, y1 = sp.symbols("x1 y1")
x2, y2 = (x1 - y1) / sp.sqrt(2), (x1 + y1) / sp.sqrt(2)
G2 = (x2 / sp.sqrt(2) + y2 / sp.sqrt(2)) ** 2 / 9 + (-x2 / sp.sqrt(2) + y2 / sp.sqrt(2)) ** 2 / 4
check("Q4(i)", sp.simplify(G2 - x1**2 / 9 - y1**2 / 4) == 0)
M = np.array([[-0.6, 0.8], [0.8, 0.6]])
check("Q4(ii)(a)", np.allclose(M @ [1, 2], [1, 2]) and np.allclose(M @ [2, -1], [-2, 1]))
# intersections of y=2^x with its reflection: points P on y=2^x whose image is also on it
res = lambda t: (lambda q: q[1] - 2 ** q[0])(M @ [t, 2**t])
ts = np.linspace(-30, 10, 400001)
vals = np.array([res(t) for t in ts])
pts = [(t, 2**t) for t, u, w in zip(ts, vals, vals[1:]) if u == 0 or np.sign(u) * np.sign(w) < 0]
# P lies on both curves exactly when its mirror image lies on y=2^x
check("Q4(ii)(b) exactly two intersections", len(pts) == 2 and abs(pts[0][0] - 1) < 1e-3 and abs(pts[1][0] - 2) < 1e-3)
check("Q4(ii)(b) asymptote y=-4x/3", np.allclose(M @ [-1, 0], [0.6, -0.8]))
ok = all(abs(math.sin(t) - math.sin((t + 2 * math.sin(t)) - 2 * math.sin(t))) < 1e-12 for t in np.linspace(0, 2 * pi, 50))
check("Q4(iii) shear", ok)
for X, Y, kind in [(pi / 2 + 2, 1, "h"), (3 * pi / 2 - 2, -1, "h"), (2 * pi / 3 + 3**0.5, 3**0.5 / 2, "v"),
                   (4 * pi / 3 - 3**0.5, -(3**0.5) / 2, "v")]:
    cs = math.cos(X - 2 * Y)
    check(f"Q4(iii) tangent point ({X:.3f},{Y:.3f})", abs(math.sin(X - 2 * Y) - Y) < 1e-12 and
          (abs(cs) < 1e-12 if kind == "h" else abs(1 + 2 * cs) < 1e-12) and 0 <= X <= 2 * pi)

# ---------------- Q5
ok = True
for _ in range(200):
    A, B, C = (np.array([rnd.uniform(-3, 3), rnd.uniform(-3, 3), -2.0]) for _ in range(3))
    al, be, ga = (rnd.uniform(0.05, 0.3) for _ in range(3))
    k = 1 - al - be - ga
    P = al * A + be * B + ga * C
    X = (be * B + ga * C) / (be + ga)
    L = al / (k + al) * A
    ok &= np.linalg.norm(np.cross(X - L, P - L)) < 1e-8
    heights = [al / (k + al) * A[2], be / (k + be) * B[2], ga / (k + ga) * C[2]]
    ok &= not np.allclose(heights, heights[0]) or close(al, be) and close(be, ga)
    s = rnd.uniform(0.05, 0.3)
    eq = [s / (1 - 2 * s) * V[2] for V in (A, B, C)]
    ok &= np.allclose(eq, eq[0])
check("Q5 points, lines and horizontality", ok)

# ---------------- Q6
a, b_, c = sp.symbols("a b c")
check("Q6(ii) identity", sp.expand((a**3 + b_**3 + c**3).subs(c, -a - b_) - 3 * a * b_ * (-a - b_)) == 0)
w = cmath.exp(2j * pi / 3)
z = complex(1.3, -0.4)
trip = [z, z * w, z * w**2]
check("Q6(i) equal moduli example", abs(sum(trip)) < 1e-12 and abs(sum(t * t for t in trip)) < 1e-12
      and close(abs(trip[0]), abs(trip[1])))
ok = True
for _ in range(300):
    s = complex(rnd.uniform(-3, 3), rnd.uniform(-3, 3))
    p = complex(rnd.uniform(-3, 3), rnd.uniform(-3, 3))
    ab = np.roots([1, -s, p])
    cd = np.roots([1, s, p])  # a+b = -(c+d), ab = cd
    quad_ = list(ab) + list(cd)
    ok &= abs(sum(quad_)) < 1e-8 and abs(sum(t**3 for t in quad_)) < 1e-6
    ok &= any(close(abs(quad_[i]), abs(quad_[j]), 1e-7) for i in range(4) for j in range(i + 1, 4))
check("Q6(iii) construction", ok)
five = [-1 + 3**0.5, -1 - 3**0.5, 1, -2, 3]
check("Q6(iv)", abs(sum(five)) < 1e-12 and abs(sum(t**3 for t in five)) < 1e-9 and
      len({round(abs(t), 6) for t in five}) == 5)

# ---------------- Q7
g = lambda x: math.atan(math.sqrt(x * x + 1) - x)
k7 = lambda x: 0.5 * math.atan(1 / x)
check("Q7(i) approximation", all(abs(math.sqrt(x * x + 1) - abs(x) - 1 / (2 * abs(x))) < 1 / abs(x) ** 3
                                  for x in (-50, -10, 10, 50)))
xs = [i / 37 for i in range(1, 200)]
check("Q7(ii)(a)", all(close(g(x) + g(-x), pi / 2) for x in xs))
check("Q7(ii)(b),(c)", all(close(k7(x), -k7(-x)) and close(g(x), k7(x)) and close(g(-x) - pi / 2, k7(-x)) for x in xs))
I1 = mp.quad(lambda x: mp.atan(1 / x) / 2, [0, 1])
I2 = mp.quad(lambda x: mp.atan(mp.sqrt(x * x + 1) - x), [-1, 0])
check("Q7(ii)(e) k integral", close(I1, (mp.pi + 2 * mp.log(2)) / 8))
check("Q7(ii)(e) g integral", close(I2, (3 * mp.pi - 2 * mp.log(2)) / 8))

# ---------------- Q8
z = sp.Symbol("z")
for n in range(1, 9):
    lhs = z ** (2 * n) - z ** (-2 * n)
    one = (z - 1 / z) * sum(z ** (2 * r - 1) + z ** (1 - 2 * r) for r in range(1, n + 1))
    two = (z + 1 / z) * sum((-1) ** (n + r) * (z ** (2 * r - 1) - z ** (1 - 2 * r)) for r in range(1, n + 1))
    check(f"Q8(i) both factorisations n={n}", sp.expand(lhs - one) == 0 and sp.expand(lhs - two) == 0)
cos, sin = mp.cos, mp.sin
P = mp.pi
check("Q8(ii)(b)", close(cos(2 * P / 5), cos(P / 5) - mp.mpf(1) / 2, 1e-25))
check("Q8(ii)(c)", close(sum(cos(m * P / 15) for m in (2, 4, 8, 16)), mp.mpf(1) / 2, 1e-25))
check("Q8(ii)(c) intermediate", close(sum(cos(m * P / 15) for m in (1, 7, 11, 13)), -mp.mpf(1) / 2, 1e-25))
check("Q8(iii)", close(sin(P / 14) - sin(3 * P / 14) + sin(5 * P / 14), mp.mpf(1) / 2, 1e-25))
check("Q8(iii) route through (ii)(a)", close(sum(cos(m * P / 7) for m in (1, 3, 5)), mp.mpf(1) / 2, 1e-25))

# ---------------- Q9
for n in (2, 3, 4, 7):
    r = mp.mpf("1.7")
    x2f = lambda y: (r ** (n - 1) * (r - y)) ** (mp.mpf(2) / n)
    ybar = mp.quad(lambda y: x2f(y) * y, [0, r]) / mp.quad(x2f, [0, r])
    check(f"Q9(i) n={n}", close(ybar, n * r / (2 * (n + 1)), 1e-8))
vol4, vol2 = mp.quad(lambda x: 2 * mp.pi * x * (1 - x**4), [0, 1]), mp.quad(lambda x: 2 * mp.pi * x * (1 - x**2), [0, 1])
mom = mp.quad(lambda x: mp.pi * x * (1 - x**4) ** 2, [0, 1]) - mp.quad(lambda x: mp.pi * x * (1 - x**2) ** 2, [0, 1])
G = mom / (vol4 + vol2)
check("Q9(iii) volumes and centre", close(vol4, 2 * mp.pi / 3) and close(vol2, mp.pi / 2) and close(G, mp.mpf(3) / 35))
Yf = lambda p: 1 - p**4 - 1 / (4 * p * p)
grid = [i / 10000 for i in range(1, 10001)]
check("Q9(ii) greatest Y for n=4", close(max(map(Yf, grid)), 0.25, 1e-7) and close(Yf(0.5**0.5), 0.25))
roots = [q.real for q in np.roots([140, 0, -128, 35]) if abs(q.imag) < 1e-12 and 0 < q.real < 1]
ps = sorted(math.sqrt(q) for q in roots)
pl = math.sqrt(41 / 70)
angles = [pi - math.atan(4 * p**3) for p in ps] + [math.atan(2 * pl)]
check("Q9(iii) three distinct non-zero angles", len(ps) == 2 and len({round(t, 6) for t in angles}) == 3
      and all(t > 0.1 for t in angles))
# normals through G
ok = all(abs(Yf(p) - 3 / 35) < 1e-12 for p in ps) and abs(-(1 - pl**2 - 0.5) - 3 / 35) < 1e-12
check("Q9(iii) normals pass through G", ok)
# rim point (1,0): direction towards G from the rim lies between the two outward normals, reversed
ang = math.atan2(-3 / 35, 1)  # outward direction (from G to the rim point)
check("Q9 project note: rim equilibrium", math.atan2(-1, 2) < ang < math.atan2(1, 4)
      and abs(math.degrees(math.acos((3 / 35) / math.hypot(1, 3 / 35))) - 85) < 1)

# ---------------- Q10
t, s, L, om, gg, m = sp.symbols("t s L omega g m", positive=True)
h = L * sp.sin(om * t)
x = s * L * sp.cos(om * t)
y = (1 - s) * h
k = L * om**2 / gg
N = m * gg * (1 - k * sp.sin(om * t)) * sp.cos(om * t)
Fr = m * gg * s * k + N * sp.tan(om * t)
eqx = N * sp.sin(om * t) - Fr * sp.cos(om * t) - m * sp.diff(x, t, 2)
eqy = N * sp.cos(om * t) + Fr * sp.sin(om * t) - m * gg - m * sp.diff(y, t, 2)
check("Q10(iii) N and F satisfy Newton's law", sp.simplify(eqx) == 0 and sp.simplify(eqy) == 0)
ok = True
for _ in range(300):
    sv, al = rnd.uniform(0.05, 0.95), rnd.uniform(0.1, 1.4)
    kv = rnd.uniform(0.01, 0.999) * math.tan(al) / sv
    Nf = lambda u: (1 - kv * math.sin(u)) * math.cos(u)
    D = lambda u: sv * kv + Nf(u) * (math.tan(u) - math.tan(al))
    us = np.linspace(0, al, 4001)
    first = next(u for u in us if D(u) >= 0)
    ok &= D(0) < 0 < D(al) and first < al and Nf(first) > 0
check("Q10(iv) slips before angle alpha with N>0", ok)

# ---------------- Q11
lam, al = 1.7, 0.2
for n in (3, 10):
    Gy = lambda y, n=n: (1 - math.exp(-lam * y)) ** n
    Lq = -math.log(1 - al ** (1 / n)) / lam
    Uq = -math.log(1 - (1 - al) ** (1 / n)) / lam
    check(f"Q11(ii) n={n}", close(Gy(Lq), al) and close(1 - Gy(Uq), al))
n = mp.mpf(10) ** 8
for al in (0.05, 0.3, 0.5):
    Lq = -mp.log(1 - mp.mpf(al) ** (1 / n))
    check(f"Q11(iii) alpha={al}", abs(Lq - (mp.log(n) - mp.log(mp.log(1 / mp.mpf(al))))) < 1e-6)
width = mp.log(mp.log(20)) - mp.log(mp.log(mp.mpf(20) / 19))
check("Q11(v) limiting width is about 4", abs(width - 4) < 0.1 and abs(mp.e**3 - 20) < 0.1)

# ---------------- Q12
for mm in (0, 1, 4, 9):
    fv = [rnd.randint(-9, 9) for _ in range(mm + 3)]
    gv = [rnd.randint(-9, 9) for _ in range(mm + 3)]
    L_ = sum(fv[r] * sum(gv[s] for s in range(r - 1, mm + 1)) for r in range(1, mm + 2))
    R_ = sum(gv[s] * sum(fv[r] for r in range(1, s + 2)) for s in range(mm + 1))
    check(f"Q12(i) m={mm}", L_ == R_)
dist = [F(1)]
ok_b = ok_c = True
for n in range(1, 13):
    new = [F(0)] * (n + 1)
    for s_, p in enumerate(dist):
        for r in range(s_ + 2):
            new[r] += p / (s_ + 2)
    ok_b &= all(new[r] == sum(dist[s_] / (s_ + 2) for s_ in range(max(r - 1, 0), n)) for r in range(n + 1))
    ok_c &= sum(r * p for r, p in enumerate(new)) == 1 - F(1, 2**n)
    dist = new
    if n == 2:
        check("Q12(ii)(a)", new == [F(5, 12), F(5, 12), F(1, 6)])
check("Q12(ii)(b)", ok_b)
check("Q12(ii)(c)", ok_c)
trials, total = 100000, 0
for _ in range(trials):
    X = 0
    for _ in range(5):
        X = rnd.randint(0, X + 1)
    total += X
check("Q12(ii)(c) simulation n=5", abs(total / trials - (1 - 1 / 32)) < 0.02)

print(f"\n{sum(results)}/{len(results)} checks passed")
raise SystemExit(0 if all(results) else 1)
