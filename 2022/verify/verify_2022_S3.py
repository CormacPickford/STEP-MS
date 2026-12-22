#!/usr/bin/env python3
"""Independent checks of every answer and key intermediate result in 2022-S3-MS.tex."""
import itertools
import math
import random
from fractions import Fraction

import mpmath as mp
import numpy as np
import sympy as sp
from scipy.integrate import quad

results = []


def check(name, cond):
    ok = bool(cond)
    results.append(ok)
    print(("PASS " if ok else "FAIL ") + name)


def close(a, b, tol=1e-9):
    return abs(a - b) <= tol * max(1.0, abs(a), abs(b))


rnd = random.Random(2022)
rng = np.random.default_rng(2022)
pi = math.pi
x, y, t, a, b, c, r = sp.symbols("x y t a b c r")

# ---------------- Q1
quartic = c**2 * t**4 - 2 * a * c * t**3 + (a**2 + b**2 - r**2) * t**2 - 2 * b * c * t + c**2
check("Q1(i) quartic", sp.expand(t**2 * ((c * t - a)**2 + (c / t - b)**2 - r**2) - quartic) == 0)
u = sp.symbols("u")
swapped = quartic.subs({a: b, b: a}, simultaneous=True).subs(t, u)
check("Q1(ii) reciprocal quartic", sp.expand(u**4 * quartic.subs(t, 1 / u) - swapped) == 0)
ok, found = True, 0
while found < 20:
    A, B, C, R = rng.uniform(-1, 1), rng.uniform(-1, 1), rng.uniform(0.2, 0.8), rng.uniform(2, 4)
    roots = np.roots([C * C, -2 * A * C, A * A + B * B - R * R, -2 * B * C, C * C])
    if not np.allclose(roots.imag, 0):
        continue
    found += 1
    T = roots.real
    ok &= close(sum(T**2), 2 / C**2 * (A * A - B * B + R * R), 1e-7)
    ok &= close(sum(1 / T**2), 2 / C**2 * (B * B - A * A + R * R), 1e-7)
    ok &= close(sum((C * T)**2 + (C / T)**2), 4 * R * R, 1e-7)
check("Q1(ii),(iii) sums on random intersections", ok)
ok = True
for t1 in (0.4, 1.7, 3.0):
    for sign in (1, -1):
        C, t2 = 1.3, sign / t1
        P1, P2 = np.array([C * t1, C / t1]), np.array([C * t2, C / t2])
        # circle tangent to the hyperbola at P1, centre on y = sign*x
        nrm = np.array([1 / t1**2, 1])  # normal of the hyperbola at parameter t1
        M = np.column_stack([nrm, -np.array([1, sign])])
        if abs(np.linalg.det(M)) < 1e-9:
            continue
        s, q = np.linalg.solve(M, -P1)
        centre = P1 + s * nrm
        R = np.linalg.norm(P1 - centre)
        A, B = centre
        poly = [C * C, -2 * A * C, A * A + B * B - R * R, -2 * B * C, C * C]
        want = np.poly([t1, t1, t2, t2]) * C * C
        ok &= close(np.linalg.norm(P2 - centre), R) and np.allclose(poly, want)
check("Q1(iv) double contact with centre on y = +-x", ok)

# ---------------- Q2
p, q, s = sp.symbols("p q s")
check("Q2(i) substitution", sp.expand((2 * p)**3 + 2 * (2 * q)**3 + 4 * (2 * s)**3 - 8 * (p**3 + 2 * q**3 + 4 * s**3)) == 0)
check("Q2(ii) substitution", sp.expand(9 * (3 * p)**3 + 10 * (3 * q)**3 + 6 * (3 * s)**3
                                       - 27 * (9 * p**3 + 10 * q**3 + 6 * s**3)) == 0)
check("Q2(iii) squares mod 3", {k * k % 3 for k in range(1, 3)} == {1}
      and all((i * i + j * j) % 3 != 0 for i in range(3) for j in range(3) if (i, j) != (0, 0)))
check("Q2(iv) squares mod 4",
      all(sum(v * v for v in w) % 4 == sum(v % 2 for v in w) for w in itertools.product(range(4), repeat=3)))
N = 60
rng_ = [k for k in range(-N, N + 1) if k]
cubes = {}
for k in rng_:
    cubes[k**3] = k
for name, (ka, kb, kc) in (("(i)", (1, 2, 4)), ("(ii)", (9, 10, 6))):
    check(f"Q2{name} no small solutions", not any(
        (-(ka * i**3 + kb * j**3)) % kc == 0 and (-(ka * i**3 + kb * j**3)) // kc in cubes for i in rng_ for j in rng_))
sq = {k * k for k in range(1, 200)}
pos = range(1, N + 1)
check("Q2(iii) no small solutions", not any((i * i + j * j) % 3 == 0 and (i * i + j * j) // 3 in sq for i in pos for j in pos))
ok = True
for i, j in itertools.product(rng_, repeat=2):
    disc = 16 * i * i * j * j - 4 * (i * i + j * j)  # c^2 - 4ab c + a^2 + b^2 = 0
    if disc >= 0 and math.isqrt(disc)**2 == disc:
        for root in ((4 * i * j + math.isqrt(disc)), (4 * i * j - math.isqrt(disc))):
            if root % 2 == 0 and root != 0 and abs(root // 2) <= N:
                ok = False
check("Q2(iv) no small solutions", ok)

# ---------------- Q3
check("Q3(i) elimination", sp.expand(b**2 * (a * x**2 + b * x * y + c * y**2).subs(y, -2 * a * x / b)
                                     - a * (4 * a * c - b**2) * x**2) == 0)
curve = a * y**3 + b * x**2 * y + c * x - 1
elim = sp.together(curve.subs(y, -c / (2 * b * x))) * (8 * b**3 * x**3)
check("Q3(ii) quartic", sp.expand(sp.cancel(elim) - (4 * b**3 * c * x**4 - 8 * b**3 * x**3 - a * c**3)) == 0)
ok_i = ok_ii = True
two_i = two_ii = 0
for _ in range(4000):
    A, B, C = rnd.uniform(0.1, 3), rnd.uniform(-3, 3), rnd.choice([-1, 1]) * rnd.uniform(0.1, 3)
    if abs(B) < 0.05:
        continue
    # (i): points with 2Ax+By=0 on the curve
    k = A * (4 * A * C - B * B)
    if k > 0:
        two_i += 1
        ok_i &= B * B < 4 * A * C
    Bp = abs(B)
    A2 = rnd.choice([-1, 1]) * A
    roots = np.roots([4 * Bp**3 * C, -8 * Bp**3, 0, 0, -A2 * C**3])
    real = [z.real for z in roots if abs(z.imag) < 1e-9 and abs(z.real) > 1e-9]
    stat = [z for z in real if abs(3 * A2 * (C / (2 * Bp * z))**2 + Bp * z * z) > 1e-7]
    if len(stat) == 2:
        two_ii += 1
        ok_ii &= 4 * A2 * C**6 + 27 * Bp**3 > 0
    elif abs(4 * A2 * C**6 + 27 * Bp**3) > 1e-6:
        ok_ii &= 4 * A2 * C**6 + 27 * Bp**3 < 0
check("Q3(i) b^2 < 4ac whenever two stationary points", ok_i and two_i > 100)
check("Q3(ii) 4ac^6+27b^3 > 0 whenever two stationary points", ok_ii and two_ii > 100)
B, C = 1.7, 0.9
A = -27 * B**3 / (4 * C**6)
Y = -C**2 / (3 * B)
X = -C / (2 * B * Y)
check("Q3(iii) solution on the locus", close(A * Y**3 + B * X * X * Y + C * X, 1) and close(2 * B * X * Y + C, 0)
      and close(3 * A * Y * Y + B * X * X, 0))

# ---------------- Q4
ok = True
for n in (1, 2, 5, 9):
    for v in (-2.3, 0.4, 3.0):
        prod = 2**n * math.prod(math.cosh(v / 2**k) for k in range(1, n + 1)) * math.sinh(v / 2**n)
        ok &= close(prod, math.sinh(v))
check("Q4(i) finite product", ok)
mp.mp.dps = 40
P = mp.fprod([(1 + mp.mpf(2)**(mp.mpf(1) / 2**k)) / 2 for k in range(1, 140)])
check("Q4(iii) 1/ln 2", abs(P - 1 / mp.log(2)) < mp.mpf(10)**-30)
check("Q4(iii) cosh values", abs(mp.cosh(mp.log(2) / 2) - 3 / (2 * mp.sqrt(2))) < 1e-30
      and abs(mp.cosh(mp.log(2) / 4) - (1 + mp.sqrt(2)) / (2 * mp.mpf(2)**0.25)) < 1e-30)
term, P = mp.mpf(0), mp.mpf(1)
for _ in range(80):
    term = mp.sqrt(2 + term)
    P *= term / 2
check("Q4(iv) 2/pi", abs(P - 2 / mp.pi) < mp.mpf(10)**-30)

# ---------------- Q5
for A in (0.3, 2.0, 7.0):
    check(f"Q5(i) a={A}", close(quad(lambda v: 1 / (1 + math.exp(v)), -A, A)[0], A))
f = lambda v: math.exp(v**3 + 2 * v)  # f(v) f(-v) = 1
h = lambda v: v**4 - math.cos(3 * v)
for A in (0.5, 1.4):
    check(f"Q5(ii),(iii) test function a={A}", close(quad(lambda v: 1 / (1 + f(v)), -A, A)[0], A, 1e-8)
          and close(quad(lambda v: h(v) / (1 + f(v)), -A, A)[0], quad(h, 0, A)[0], 1e-8))
val = quad(lambda v: math.exp(-v) * math.cos(v) / math.cosh(v), -pi / 2, pi / 2)[0]
check("Q5(iv) value 2", close(val, 2))

# ---------------- Q6
al = mp.mpf("1e-12")
for th in (0.7, 2.5, -1.1):
    ratio = (mp.sin(th + al) - mp.sin(th)) / (mp.cos(th + al) - mp.cos(th))
    check(f"Q6(i) limit at {th}", abs(ratio + mp.cot(th)) < 1e-9)
check("Q6(i) sin theta = 0 case", (mp.sin(al) - 0) / (mp.cos(al) - 1) < -1e11 and (mp.sin(-al)) / (mp.cos(al) - 1) > 1e11)
A = 1.0
for n in (3, 4, 7):
    X_ = lambda th: A * (n * mp.cos(th) + mp.cos(n * th))
    Y_ = lambda th: A * (n * mp.sin(th) + mp.sin(n * th))
    # rolling: velocity of P is zero exactly when P is the contact point
    th = 2 * mp.pi / (n - 1)  # P returns to contact
    check(f"Q6(ii) rolling parametrisation n={n}", abs(mp.sqrt(X_(mp.pi / (n - 1))**2 + Y_(mp.pi / (n - 1))**2) - (n - 1)) < 1e-25
          and abs(mp.sqrt(X_(th)**2 + Y_(th)**2) - (n + 1)) < 1e-25
          and abs(mp.diff(X_, mp.pi / (n - 1))) < 1e-20 and abs(mp.diff(Y_, mp.pi / (n - 1))) < 1e-20)
    ok = all(abs(mp.sqrt(X_(th_)**2 + Y_(th_)**2) - (n - 1)) < 1e-25
             for th_ in ((2 * m + 1) * mp.pi / (n - 1) for m in range(-3, 6)))
    check(f"Q6(ii)(b) OP=(n-1)a, n={n}", ok)
mp.mp.dps = 80
al = mp.mpf("1e-18")
for n in range(4, 10):
    th = mp.pi / (n - 1)
    ratio = (mp.sin(th + al) * n + mp.sin(n * (th + al)) - n * mp.sin(th) - mp.sin(n * th)) / \
            (mp.cos(th + al) * n + mp.cos(n * (th + al)) - n * mp.cos(th) - mp.cos(n * th))
    check(f"Q6(ii)(c) limit tan(theta0), n={n}", abs(ratio - mp.tan(th)) < 1e-12)
th = mp.pi / 2
ratio = (3 * mp.sin(th + al) + mp.sin(3 * (th + al)) - 3 * mp.sin(th) - mp.sin(3 * th)) / \
        (3 * mp.cos(th + al) + mp.cos(3 * (th + al)) - 3 * mp.cos(th) - mp.cos(3 * th))
check("Q6(ii)(c) n=3 has no finite limit (vertical tangent)", abs(ratio) > 1e15)

# ---------------- Q7
a1, b1, c1, X1, Y1, Z1 = sp.symbols("a1 b1 c1 X1 Y1 Z1")
nv, rv = sp.Matrix([a1, b1, c1]), sp.Matrix([X1, Y1, Z1])
ffr = nv.cross(nv.cross(rv))
check("Q7(i) x-component", sp.expand(ffr[0] - (-X1 * (b1**2 + c1**2) + a1 * b1 * Y1 + a1 * c1 * Z1)) == 0)
diff = ffr - (nv.dot(rv) * nv - rv)
check("Q7(i) ff(r) = (n.r)n - r for unit n",
      all(sp.expand(diff[i] - rv[i] * (1 - a1**2 - b1**2 - c1**2)) == 0 for i in range(3)))
ok = True
for _ in range(50):
    nn = rng.normal(size=3)
    nn /= np.linalg.norm(nn)
    th = rng.uniform(-pi, pi)
    v = rng.normal(size=3)
    f1 = np.cross(nn, v)
    f2 = np.cross(nn, f1)
    g = v + math.sin(th) * f1 + (1 - math.cos(th)) * f2
    # rotation through th about nn, built from an orthonormal frame
    e1 = np.cross(nn, [1, 0, 0])
    e1 /= np.linalg.norm(e1)
    e2 = np.cross(nn, e1)
    F = np.column_stack([e1, e2, nn])
    Rz = np.array([[math.cos(th), -math.sin(th), 0], [math.sin(th), math.cos(th), 0], [0, 0, 1]])
    ok &= np.allclose(g, F @ Rz @ F.T @ v)
    ok &= np.allclose(-v - 2 * f2, F @ np.diag([1, 1, -1]) @ F.T @ v)
check("Q7(ii),(iii) rotation and reflection", ok)

# ---------------- Q8
th = sp.symbols("theta")
ok = True
for k in range(2, 13):
    u2 = 1 / sp.cos(th)**2 - 1
    s_ = sp.sin(th) * sp.cos(th)**(k - 1) * sum((-1)**j * sp.binomial(k, 2 * j + 1) * u2**j for j in range((k + 1) // 2))
    c_ = sp.cos(th)**k * sum((-1)**j * sp.binomial(k, 2 * j) * u2**j for j in range(k // 2 + 1))
    for v in (0.3, 1.1, 2.4):
        ok &= close(float(s_.subs(th, v).evalf(30)), math.sin(k * v)) and close(float(c_.subs(th, v).evalf(30)), math.cos(k * v))
check("Q8(i) expansions", ok)
ok = True
for a_ in (3, 5, 7, 9, 101):
    for k in range(1, 40, 2):
        ok &= sum((-1)**j * math.comb(k, 2 * j + 1) * (a_**2 - 1)**j for j in range((k + 1) // 2)) % 2 == 1
        ok &= sum((-1)**j * math.comb(k, 2 * j) * (a_**2 - 1)**j for j in range(k // 2 + 1)) % 2 == 1
check("Q8(ii) brackets odd", ok)
ok = True
for b_ in (2, 4, 6, 100):
    for k in range(1, 40, 2):
        ok &= sum((-1)**j * math.comb(k, 2 * j + 1) * b_**(2 * j) for j in range((k + 1) // 2)) % 2 == 1
        ok &= sum((-1)**j * math.comb(k, 2 * j) * b_**(2 * j) for j in range(k // 2 + 1)) % 2 == 1
check("Q8(iii) brackets odd", ok)
ok = True
for a_ in (3, 5, 7):  # a^k sin(k theta)/sin(theta) obeys U_{k+1} = 2 U_k - a^2 U_{k-1}
    U = [0, a_]
    for k in range(1, 201):
        U.append(2 * U[-1] - a_**2 * U[-2])
    ok &= all(v != 0 for v in U[1:])
check("Q8(ii) sin(k theta) never zero", ok)
ok = True
for b_ in (2, 4, 6):  # Im (1 + i b)^k
    re, im = 1, 0
    for k in range(1, 201):
        re, im = re - b_ * im, im + b_ * re
        ok &= im != 0
check("Q8(iii) sin(k phi) never zero", ok)

# ---------------- Q9
k_, e, U0, v1, v2 = sp.symbols("k e U v1 v2")
sol = sp.solve([v1 + k_ * v2 - U0, v2 - v1 - e * U0], [v1, v2])
al_, be_ = (1 - k_ * e) / (k_ + 1), (1 + e) / (k_ + 1)
check("Q9(i) velocities", sp.simplify(sol[v1] - al_ * U0) == 0 and sp.simplify(sol[v2] - be_ * U0) == 0)
meet = sp.solve(sp.Eq(1 / (2 * al_), 1 / be_ + 1 / (2 * e * be_)), k_)
phys = [m for m in meet if m != -1]  # k = -1 is spurious (mass ratio must be positive)
check("Q9(i) k", len(phys) == 1 and sp.simplify(phys[0] - (1 + e - e**2) / (e * (1 + 2 * e))) == 0)
ev = sp.solve(sp.numer(sp.together((1 + e - e**2) / (e * (1 + 2 * e)) - 5 * e / (3 - 2 * e))), e)
check("Q9(ii) only positive root e = 1/2", [v for v in ev if v > 0] == [sp.Rational(1, 2)])
# event simulation: wall at 0, A at 5d, B at 4d, C at 3d, moving towards the wall (negative direction), d=1
E, K = Fraction(1, 2), Fraction(5, 4)
pos = [Fraction(5), Fraction(4), Fraction(3)]
vel = [Fraction(-1), Fraction(0), Fraction(0)]
mass = [Fraction(1), K, K * K]
now, triple = Fraction(0), False
for _ in range(6):
    events = []
    for i in (0, 1):
        closing = vel[i + 1] - vel[i]
        if closing > 0:
            events.append(((pos[i] - pos[i + 1]) / closing, i))
    if vel[2] < 0:
        events.append((pos[2] / -vel[2], 2))
    if not events:
        break
    dt = min(ev_[0] for ev_ in events)
    hits = [i for d_, i in events if d_ == dt]
    now += dt
    pos = [p_ + v_ * dt for p_, v_ in zip(pos, vel)]
    if pos[0] == pos[1] == pos[2]:
        triple = pos[0] == Fraction(3, 2)
        break
    i = hits[0]
    if i == 2:
        vel[2] = -E * vel[2]
    else:
        m1, m2, u1, u2_ = mass[i], mass[i + 1], vel[i], vel[i + 1]
        mom = m1 * u1 + m2 * u2_
        sep = E * (u1 - u2_)
        w1 = (mom - m2 * sep) / (m1 + m2)
        vel[i], vel[i + 1] = w1, w1 + sep
check("Q9(ii) simulated triple collision at 3d/2", triple)

# ---------------- Q10
T1, T2, W, th = sp.symbols("T1 T2 W theta")
sol = sp.solve([T1 * sp.sin(th) + T2 * sp.cos(th) - W, -T1 * sp.cos(th) + T2 * sp.sin(th)], [T1, T2])
check("Q10(i) tensions", sp.simplify(sol[T1] - W * sp.sin(th)) == 0 and sp.simplify(sol[T2] - W * sp.cos(th)) == 0)
s1 = sp.sin(th) / (2 * sp.cos(th) - 1)
s2 = sp.cos(th) / (2 * sp.sin(th) - 1)
energy = -2 * sp.sin(th) * sp.cos(th) + s1 * (2 * sp.cos(th) - 1)**2 / 2 + s2 * (2 * sp.sin(th) - 1)**2 / 2
check("Q10(ii) energy", sp.simplify(energy + (sp.sin(th) + sp.cos(th)) / 2) == 0)
ps = [(math.sin(v) + math.cos(v)) / 2 for v in np.linspace(pi / 6 + 1e-9, pi / 3 - 1e-9, 10001)]
check("Q10(ii) range of p", min(ps) > (1 + math.sqrt(3)) / 4 > 0.65 and max(ps) <= math.sqrt(2) / 2 < 0.75)

# ---------------- Q11
ok = True
for n in range(1, 41):
    half_ = Fraction(1, 2**(2 * n))
    d = sum(abs(k - n) * math.comb(2 * n, k) for k in range(2 * n + 1)) * half_
    ok &= sum(math.comb(2 * n, k) for k in range(n)) * half_ == (1 - math.comb(2 * n, n) * half_) / 2
    ok &= d == sum((n - k) * math.comb(2 * n, k) for k in range(n)) * 2 * half_
    ok &= d == n * math.comb(2 * n, n) * half_
    ok &= all(k * math.comb(2 * n, k) == 2 * n * math.comb(2 * n - 1, k - 1) for k in range(1, 2 * n + 1))
    d_odd = sum(abs(Fraction(2 * k - 2 * n - 1, 2)) * math.comb(2 * n + 1, k) for k in range(2 * n + 2)) / 2**(2 * n + 1)
    ok &= d_odd == Fraction((2 * n + 1) * math.comb(2 * n, n), 2**(2 * n + 1))
    ok &= d_odd == Fraction((n + 1) * math.comb(2 * n + 1, n), 2**(2 * n + 1))
check("Q11 identities and closed forms, n <= 40", ok)

# ---------------- Q12
A = 1.7
M = 1_000_000
check("Q12(i) 4a/pi", close(quad(lambda v: 2 * A * math.sin(v / 2) / (2 * pi), 0, 2 * pi)[0], 4 * A / pi)
      and close(np.mean(2 * A * np.sin(rng.uniform(0, 2 * pi, M) / 2)), 4 * A / pi, 3e-3))
ok = True
for tv in (0.2, 0.9, 1.5):
    Lq = quad(lambda v: 2 * math.sqrt(A * A - v * v * math.sin(tv)**2) * 2 * v / A**2, 0, A)[0]
    L1 = 4 * A * (1 - math.cos(tv)**3) / (3 * math.sin(tv)**2)
    L2 = 4 * A / 3 * (math.cos(tv) + 0.5 / math.cos(tv / 2)**2)
    R = A * np.sqrt(rng.uniform(0, 1, M))
    ok &= close(Lq, L1) and close(L1, L2) and close(np.mean(2 * np.sqrt(A * A - (R * math.sin(tv))**2)), L1, 3e-3)
check("Q12(ii) L(t)", ok)
E_ = quad(lambda v: 4 * A / 3 * (math.cos(v) + 0.5 / math.cos(v / 2)**2) * 2 / pi, 0, pi / 2)[0]
check("Q12(iii) 16a/(3 pi)", close(E_, 16 * A / (3 * pi)))

print(f"\n{sum(results)}/{len(results)} checks passed")
raise SystemExit(0 if all(results) else 1)
