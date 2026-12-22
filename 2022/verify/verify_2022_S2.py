#!/usr/bin/env python3
"""Independent checks of every answer and key intermediate result in 2022-S2-MS.tex."""
import itertools
import math
import random
from fractions import Fraction

import numpy as np
import sympy as sp
from scipy.integrate import quad
from scipy.optimize import brentq, minimize

results = []


def check(name, cond):
    ok = bool(cond)
    results.append(ok)
    print(("PASS " if ok else "FAIL ") + name)


def close(a, b, tol=1e-9):
    return abs(a - b) <= tol * max(1.0, abs(a), abs(b))


rnd = random.Random(2022)
x, y, a, b, c, p, n = sp.symbols("x y a b c p n")

# ---------------- Q1
F = 2 * x * sp.sqrt(1 + x**3)
check("Q1(i) antiderivative", sp.simplify(sp.diff(F, x) - 2 * sp.sqrt(1 + x**3) - 3 * x**3 / sp.sqrt(1 + x**3)) == 0)
F = -(sp.sin(x) + x * sp.cos(x)) / x**2
check("Q1(ii) antiderivative", sp.simplify(sp.diff(F, x) - (x**2 + 2) * sp.sin(x) / x**3) == 0)
d = sp.diff(sp.exp(x) / x, x)
check("Q1(iii)(a) stationary point (1, e)", sp.solve(sp.numer(sp.together(d)), x) == [1])
L = math.log(2)
i1 = quad(lambda t: math.exp(t) / t, L, 2 * L)[0]
i2 = quad(lambda t: math.exp(t) / t**2, L, 2 * L)[0]
check("Q1(iii)(b) a = ln 2", close(i1, i2))
vals = [(math.exp(k) / k, k) for k in range(-40, 41) if k]
check("Q1(iii)(c) e^x/x distinct at distinct integers",
      all(abs(u - v) > 1e-9 * max(abs(u), abs(v)) for (u, i), (v, j) in itertools.combinations(vals, 2)))

# ---------------- Q2
for trial in range(6):
    pp = Fraction(rnd.randint(1, 9), rnd.randint(1, 5))
    aa = Fraction(rnd.randint(1, 9), rnd.randint(1, 5))
    bb = aa if trial < 2 else Fraction(rnd.randint(-9, 9), rnd.randint(1, 5))
    v, w = [Fraction(0), Fraction(0)], [Fraction(0), Fraction(0)]
    for k in range(1, 15):
        v.append(2 * (v[-1] + pp) - v[-2])
        w.append(2 * (w[-1] + aa * k + bb) - w[-2])
    check(f"Q2(ii) v_n trial {trial}", all(v[k - 1] == pp * (k - 1) * (k - 2) for k in range(1, 16)))
    check(f"Q2(iii) w_n trial {trial}", all(
        w[k - 1] == aa * k**3 / 3 + (bb - aa) * k**2 + (Fraction(2, 3) * aa - 3 * bb) * k + 2 * bb
        and w[k - 1] == Fraction(1, 3) * (k - 1) * (k - 2) * (aa * k + 3 * bb) for k in range(1, 16)))

# ---------------- Q3
fib = [0, 1]
while len(fib) < 130:
    fib.append(fib[-1] + fib[-2])
check("Q3(i) F_r <= 2^(r-n) F_n", all(fib[r] <= 2**(r - m) * fib[m] for m in range(1, 31) for r in range(m, 61)))
ok = True
for m in range(1, 31):
    S = sum(Fraction(fib[r], 10**r) for r in range(1, m + 1))
    lhs = sum(Fraction(fib[r + 1] - fib[r] - fib[r - 1], 10**(r - 1)) for r in range(1, m + 1))
    rhs = 89 * S - 10 * fib[1] - fib[0] + Fraction(fib[m], 10**m) + Fraction(fib[m + 1], 10**(m - 1))
    lhs2 = sum(Fraction(fib[r + 1], 10**(r - 1)) - Fraction(fib[r], 10**(r - 1)) - Fraction(fib[r - 1], 10**(r - 1))
               for r in range(1, m + 1))
    ok &= lhs == rhs == 0 and lhs2 == rhs
check("Q3(ii) identity, exact", ok)
S120 = sum(Fraction(fib[r], 10**r) for r in range(1, 121))
check("Q3(iii) sum 10/89", abs(S120 - Fraction(10, 89)) < Fraction(1, 10**80))
tail = Fraction(10, 89) - sum(Fraction(fib[r], 10**r) for r in range(1, 7))
check("Q3(iii) tail < 13/(8e6) < 2e-6", 0 < tail <= Fraction(13, 8 * 10**6) < Fraction(2, 10**6))
check("Q3(iii) digits of 1/89", str(10**6 // 89).zfill(6) == "011235")
check("Q3(iv) digits of 1/9899", str(10**22 // 9899).zfill(22) == "0001010203050813213455")
eps = Fraction(1, 9899) - Fraction(1010203050813213455, 10**22)
check("Q3(iv) error bound", 0 < eps <= Fraction(89, 10**24) / Fraction(98, 100) < Fraction(1, 10**22))

# ---------------- Q4
f = lambda t: abs(t) - abs(t - 5) + 1
g = lambda t: 2 * abs(t) - abs(t - 5) + 5
h = lambda t: t * t - t - 4 * abs(t) + abs(t * (t - 5))
k = lambda t: t * t - abs(t * (t - 5)) - 5 * abs(t - 5) + 25


def piece(t, lo, mid, hi):
    return lo(t) if t <= 0 else mid(t) if t <= 5 else hi(t)


grid = [i / 16 for i in range(-200, 281)]
check("Q4(i) f", all(close(f(t), piece(t, lambda s: -4, lambda s: 2 * s - 4, lambda s: 6)) for t in grid))
check("Q4(ii) g", all(close(g(t), piece(t, lambda s: -s, lambda s: 3 * s, lambda s: s + 10)) for t in grid))
check("Q4(iii) h pieces", all(close(h(t), piece(t, lambda s: 2 * s * (s - 1), lambda s: 0, lambda s: 2 * s * (s - 5)))
                              for t in grid))
e = 1e-7
check("Q4(iii) gradients -2 and 10", close((h(0) - h(-e)) / e, -2, 1e-5) and close((h(5 + e) - h(5)) / e, 10, 1e-5))
check("Q4(iv) k", all(close(k(t), piece(t, lambda s: 10 * s, lambda s: 2 * s * s, lambda s: 50)) for t in grid))

# ---------------- Q5
X, Y, Z = sp.symbols("X Y Z")
check("Q5(iii)(a) identity", sp.expand(
    (a**2 + b**2 + c**2) * (X**2 + Y**2 + Z**2) - (b * X - a * Y)**2 - (c * Y - b * Z)**2 - (a * Z - c * X)**2
    - (a * X + b * Y + c * Z)**2) == 0)
done = 0
while done < 6:
    s = sorted((rnd.uniform(1, 2) for _ in range(3)), reverse=True)
    A, B, C = s
    if not (B * B + C * C > A * A * 1.001 and A > B > C):
        continue
    done += 1
    sp_ = (A + B + C) / 2
    D = math.sqrt(sp_ * (sp_ - A) * (sp_ - B) * (sp_ - C))
    W = np.array([A, B, C])
    # feasible set: x,y,z >= 0 with Ax+By+Cz = 2D (the closed triangle)
    cons = [{"type": "eq", "fun": lambda v, W=W, D=D: W @ v - 2 * D}]
    bnds = [(0, None)] * 3

    def opt(fun):
        best = []
        for _ in range(12):
            w = np.array([rnd.random() for _ in range(3)])
            v0 = w / w.sum() * 2 * D / W
            r = minimize(fun, v0, bounds=bnds, constraints=cons, method="SLSQP", options={"ftol": 1e-13})
            if r.success:
                best.append(r.fun)
        return min(best)

    check(f"Q5(ii) least sum, triangle {done}", close(opt(lambda v: v.sum()), 2 * D / A, 1e-6))
    check(f"Q5(iii) least sum of squares, triangle {done}", close(opt(lambda v: v @ v), 4 * D * D / (W @ W), 1e-6))
    check(f"Q5(iv) greatest sum of squares, triangle {done}", close(-opt(lambda v: -(v @ v)), 4 * D * D / C**2, 1e-6))

# ---------------- Q6
t = sp.symbols("t")
yy = sp.sqrt(2 * a * x - x**2)
check("Q6(i)(a) first family", sp.simplify(2 * x * yy * sp.diff(yy, x) - (yy**2 - x**2)) == 0)
x1, y1 = sp.sqrt(b**2 - (y - b)**2), y  # x as a function of y on the second family
check("Q6(i)(a) second family", sp.simplify((x1**2 - y1**2) - 2 * x1 * y1 * sp.diff(x1, y)) == 0)
for name, F, want in (("first", (x - c)**2 + y**2 - c**2, "horizontal"), ("second", x**2 + (y - c)**2 - c**2, "vertical")):
    at = {x: c, y: c}
    fx, fy = sp.diff(F, x).subs(at), sp.diff(F, y).subs(at)
    check(f"Q6(i)(b) {name} circle: {want} tangent at (c,c)",
          F.subs(at) == 0 and ((fx == 0 and fy != 0) if want == "horizontal" else (fy == 0 and fx != 0)))
K = sp.symbols("K")
ys = sp.sqrt(x**2 / 2 - x**2 * sp.log(x) + K)
check("Q6(ii) solution family", sp.simplify(ys * sp.diff(ys, x) + x * sp.log(x)) == 0)
ok = True
for _ in range(50):
    k1, k2 = rnd.uniform(0.2, 3), -rnd.uniform(0.2, 3)
    if abs(k1 + k2) < 0.05 or -(k1 + k2) <= 0:
        k1 = min(k1, -k2 * 0.5)
    X0, Y0 = -(k1 + k2), math.sqrt(-4 * k1 * k2)
    ok &= close(Y0**2, 4 * k1 * (X0 + k1)) and close(Y0**2, 4 * k2 * (X0 + k2)) and close(2 * k1 / Y0 * 2 * k2 / Y0, -1)
check("Q6(iii) perpendicular", ok)

# ---------------- Q7
ok_mod = ok_fac = True
for m in range(2, 31):
    r = np.roots([m, 1, 0, 0, 0, 1, m])
    ok_mod &= np.allclose(np.abs(r), 1) and np.all(np.abs(r.imag) > 1e-6)
    ai = [2 * z.real for z in r if z.imag > 0]
    ok_fac &= len(ai) == 3 and close(sum(ai), -1 / m) and close(np.prod(ai), 2 / m) and sum(r.real < 0) == 4
check("Q7(i) all roots on unit circle, none real", ok_mod)
check("Q7(ii) sum, product, four negative real parts", ok_fac)

# ---------------- Q8
ok45 = oksym = True
for trial in range(200):
    m1 = rnd.uniform(-3, 3)
    l1, l2 = rnd.uniform(0.5, 3), -rnd.uniform(0.5, 3)
    kind = trial % 2
    for target in ("45", "sym"):
        if target == "45":
            ang = math.atan(m1) + math.pi / 4
        else:
            ang = math.pi / 2 - math.atan(m1)
        v1 = np.array([1.0, m1])
        v2 = np.array([math.cos(ang), math.sin(ang)])
        if kind:  # one line is the y-axis, so b = 0
            v1 = np.array([0.0, 1.0])
            v2 = np.array([1.0, 1.0]) if target == "45" else np.array([1.0, 0.0])
        P = np.column_stack([v1, v2])
        if abs(np.linalg.det(P)) < 1e-3:
            continue
        M = P @ np.diag([l1, l2]) @ np.linalg.inv(P)
        A, B, C, Dd = M.ravel()
        if target == "45":
            ok45 &= close((A - Dd)**2, (B - C)**2 - 4 * B * C, 1e-7)
        else:
            oksym &= close(B + C, 0, 1e-7)
check("Q8(ii) 45 degree condition", ok45)
check("Q8(iii) b + c = 0", oksym)
s2 = math.sqrt(2)
for M in ([[2 * s2, 1], [-1, 0]], [[s2, 1], [-1, -s2]], [[s2, -2], [2, 5 * s2]]):
    M = np.array(M, float)
    w, v = np.linalg.eig(M)
    ang = math.degrees(math.acos(abs(v[:, 0] @ v[:, 1])))
    mirrored = abs(abs(v[:, 0][::-1] @ v[:, 1]) - 1) < 1e-9
    check(f"Q8(iv) example {M.tolist()}", np.all(np.isreal(w)) and close(ang, 45, 1e-7) and mirrored and M[0, 0] != M[1, 1])

# ---------------- Q9
R, N, Fr, mg, X0, d, th = sp.symbols("R N F mg x d theta", positive=True)
Fr = sp.symbols("F", real=True)
# forces on plank, wall contact at origin, edge at (d, d tan th)
edge = (d, d * sp.tan(th))
mass = (X0 * sp.cos(th), X0 * sp.sin(th))
Rv = (-R * sp.sin(th), R * sp.cos(th))
moment = edge[0] * Rv[1] - edge[1] * Rv[0] - mass[0] * mg
sol = sp.solve([N + Rv[0], Fr + Rv[1] - mg, moment], [R, N, Fr], dict=True)[0]
check("Q9 reactions", sp.simplify(sol[R] - mg * X0 * sp.cos(th)**2 / d) == 0
      and sp.simplify(sol[N] - mg * X0 * sp.sin(th) * sp.cos(th)**2 / d) == 0
      and sp.simplify(sol[Fr] - mg * (1 - X0 * sp.cos(th)**3 / d)) == 0)
ok = True
for _ in range(20000):
    T, mu, xd = rnd.uniform(0.05, 1.5), rnd.uniform(0, 3), rnd.uniform(0.01, 30)
    F_ = 1 - xd * math.cos(T)**3
    N_ = xd * math.sin(T) * math.cos(T)**2
    S = 1 / math.cos(T)**3
    if abs(abs(F_) - mu * N_) < 1e-9:
        continue
    holds = abs(F_) <= mu * N_
    bounds = xd >= S / (1 + mu * math.tan(T)) and (mu >= 1 / math.tan(T) or xd <= S / (1 - mu * math.tan(T)))
    ok &= holds == bounds
    if holds and xd < 1 / math.cos(T):
        ok &= math.tan(T) < mu
check("Q9(ii)-(iv) friction inequalities", ok)

# ---------------- Q10
g_, u = 9.8, 13.0


def lands(X_, Y_, T, y0=0.0):
    """Can a shot from (0, y0 cos, y0 sin) reach the plane point (X_, Y_)? Search over elevation."""
    s = math.hypot(X_, Y_ - y0 * math.cos(T))
    hgt = Y_ * math.tan(T) - y0 * math.sin(T)
    al = np.linspace(-math.pi / 2 + 1e-4, math.pi / 2 - 1e-4, 200001)
    z = s * np.tan(al) - g_ * s * s / (2 * u * u * np.cos(al)**2)
    return z.max() >= hgt


ok = True
for _ in range(150):
    T = rnd.uniform(0.1, 1.0)
    X_, Y_ = rnd.uniform(-30, 30), rnd.uniform(-30, 30)
    gap = u**4 / (g_ * math.cos(T))**2 - X_**2 - (Y_ + u * u * math.tan(T) / g_)**2
    if abs(gap) < 1:
        continue
    ok &= lands(X_, Y_, T) == (gap > 0)
check("Q10(ii) reachable region", ok)
T = 0.4
up, down = u * u / (g_ * (1 + math.sin(T))), u * u / (g_ * (1 - math.sin(T)))
check("Q10(iii) furthest up and down", lands(0, 0.999 * up * math.cos(T), T) and not lands(0, 1.001 * up * math.cos(T), T)
      and lands(0, -0.999 * down * math.cos(T), T) and not lands(0, -1.001 * down * math.cos(T), T))


def road(r, T):
    q = u**4 / (g_ * math.cos(T))**2 - (u * u * math.tan(T) / g_ - r * math.cos(T))**2
    return 2 * math.sqrt(q) if q > 0 else 0


check("Q10(iv) road from origin", close(road(0, T), 2 * u * u / g_))
ropt = u * u * math.tan(T) / (g_ * math.cos(T))
check("Q10(iv) optimal r and length", close(road(ropt, T), 2 * u * u / (g_ * math.cos(T)))
      and all(road(ropt + d_, T) < road(ropt, T) for d_ in (-0.5, 0.5)))
half = road(ropt, T) / 2
check("Q10(iv) road confirmed by shooting", lands(0.998 * half, 0, T, ropt) and not lands(1.002 * half, 0, T, ropt))

# ---------------- Q11


def loss_enum(Nn, Tt, D, pv):
    tot = Fraction(0)
    for bits in itertools.product((0, 1), repeat=Nn):
        pr = Fraction(1)
        for bit in bits:
            pr *= pv if bit else 1 - pv
        tested, rest = bits[:Tt], bits[Tt:]
        if any(tested):
            continue
        tot += pr * (D if any(rest) else -(Nn - Tt))
    return tot


ok = True
for Nn in range(1, 8):
    for Tt in range(Nn):
        q = Fraction(3, 4)
        ok &= loss_enum(Nn, Tt, Fraction(7, 2), 1 - q) == Fraction(7, 2) * q**Tt - (Nn - Tt + Fraction(7, 2)) * q**Nn
check("Q11(i) expected loss by enumeration", ok)
ok = True
qs = np.linspace(0, 1, 200001)
for Nn, Tt, D in [(5, 1, 2.0), (10, 4, 7.0), (20, 19, 1.0), (30, 2, 100.0), (8, 0, 3.0)]:
    vals_ = D * qs**Tt - (Nn - Tt + D) * qs**Nn
    al = D * Tt / (Nn * (Nn - Tt + D))
    best = D * (Nn - Tt) * al**(Tt / (Nn - Tt)) / Nn
    ok &= 0 <= al < 1 and close(vals_.max(), best, 1e-7) and close(qs[vals_.argmax()], al**(1 / (Nn - Tt)), 1e-2)
check("Q11(ii) greatest loss", ok)
ok = True
for Nn, D in [(5, 2.0), (20, 50.0), (100, 1000.0)]:
    pv = 0.4 / (Nn + D)
    Lv = [D * (1 - pv)**Tt - (Nn - Tt + D) * (1 - pv)**Nn for Tt in range(Nn)]
    ok &= (1 - pv)**Nn > D * pv and all(v2 > v1 for v1, v2 in zip(Lv, Lv[1:]))
check("Q11(iii) increasing in T for small p", ok)

# ---------------- Q12
kk = (n + 1) * (n + 2)
ok = True
for m in range(2, 12):
    dens = (m + 1) * (m + 2) * x**m * (1 - x)
    ok &= sp.integrate(dens, (x, 0, 1)) == 1 and sp.integrate(x * dens, (x, 0, 1)) == sp.Rational(m + 1, m + 3)
check("Q12(i) k and mean", ok)
check("Q12(ii) inequality", all(6 - Fraction(8, m + 3) < (1 + Fraction(2, m + 1))**(m + 1) for m in range(2, 61)))
lhs = 3 + 2 * n / (n + 1) + 4 * n * (n - 1) / (3 * (n + 1)**2) - 6 + 8 / (n + 3)
check("Q12(ii) polynomial form", sp.factor(sp.together(lhs) * 3 * (n + 1)**2 * (n + 3) - (n - 1) * (n**2 + 12 * n + 3)) == 0)
ok = True
for m in range(2, 201):
    cdf = lambda t, m=m: (m + 2) * t**(m + 1) - (m + 1) * t**(m + 2)
    med = brentq(lambda t: cdf(t) - 0.5, 0, 1, xtol=1e-14)
    ok &= (m + 1) / (m + 3) < med < m / (m + 1)
check("Q12 mean < median < mode", ok)

print(f"\n{sum(results)}/{len(results)} checks passed")
raise SystemExit(0 if all(results) else 1)
