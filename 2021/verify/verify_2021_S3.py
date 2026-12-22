#!/usr/bin/env python3
"""Independent checks of every answer and key intermediate result in 2021-S3-MS.tex."""
import itertools
import math
import random
from fractions import Fraction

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


rnd = random.Random(2021)
pi = math.pi
c, s, tn = math.cos, math.sin, math.tan
sec = lambda v: 1 / math.cos(v)
phis = [0.2, 0.7, 1.1, 1.45]

# ---------------- Q1
t = sp.symbols("t")
for X_, Y_, slope, nm in ((-4 * sp.cos(t)**3, 12 * sp.sin(t) - 4 * sp.sin(t)**3, sp.cot(t), "(i) curve"),
                          (8 * sp.cos(t)**3, 8 * sp.sin(t)**3, -sp.tan(t), "(i) astroid"),
                          (sp.cos(t) + t * sp.sin(t), sp.sin(t) - t * sp.cos(t), sp.tan(t), "(ii) curve")):
    g = Y_.diff(t) / X_.diff(t) - slope
    check(f"Q1{nm} gradient", all(abs(sp.N(g.subs(t, v))) < 1e-10 for v in phis))
ok = True
for p in phis:
    L = lambda X_, Y_: X_ * s(p) + Y_ * c(p) - 8 * s(p) * c(p)
    ok &= abs(L(-4 * c(p)**3, 12 * s(p) - 4 * s(p)**3)) < 1e-12 and abs(L(8 * c(p)**3, 8 * s(p)**3)) < 1e-12
    ok &= close((8 * c(p)**3)**(2 / 3) + (8 * s(p)**3)**(2 / 3), 4)
    ok &= close((c(p) + p * s(p)) * c(p) + (s(p) - p * c(p)) * s(p), 1)
check("Q1 both normal equations, the astroid point, and distance 1", ok)

# ---------------- Q2
a, b, cc, x, y, z = sp.symbols("a b c x y z")
M = sp.Matrix([[1, -x, x], [y, 1, -y], [-z, z, 1]])
sub = {x: a / (b - cc), y: b / (cc - a), z: cc / (a - b)}
check("Q2(i) M(a,b,c)=0", (M.subs(sub) * sp.Matrix([a, b, cc])).applyfunc(sp.simplify) == sp.zeros(3, 1))
check("Q2(i) det M = 1+yz+zx+xy", sp.expand(M.det() - (1 + y * z + z * x + x * y)) == 0)
check("Q2(i) yz+zx+xy=-1", sp.simplify((y * z + z * x + x * y + 1).subs(sub)) == 0)
N = sp.Matrix([[2, -x, -x], [-y, 2, -y], [-z, -z, 2]])
sub2 = {x: 2 * a / (b + cc), y: 2 * b / (cc + a), z: 2 * cc / (a + b)}
check("Q2(ii) N(a,b,c)=0", (N.subs(sub2) * sp.Matrix([a, b, cc])).applyfunc(sp.simplify) == sp.zeros(3, 1))
check("Q2(ii) det N = 8-2(xyz+yz+zx+xy)", sp.expand(N.det() - 2 * (4 - x * y * z - y * z - z * x - x * y)) == 0)
check("Q2(ii) xyz+yz+zx+xy=4", sp.simplify((x * y * z + y * z + z * x + x * y - 4).subs(sub2)) == 0)
ok1 = ok2 = True
for _ in range(20000):
    A, B, C = (10**rnd.uniform(-3, 3) for _ in range(3))
    prod = (2 * A + B + C) * (A + 2 * B + C) * (A + B + 2 * C)
    ok1 &= prod > 7 * (B + C) * (C + A) * (A + B)
    P, Q, R = (rnd.uniform(-9, 9) for _ in range(3))
    if min(abs(Q - R), abs(R - P), abs(P - Q)) > 1e-3:
        ok2 &= (P / (Q - R))**2 + (Q / (R - P))**2 + (R / (P - Q))**2 >= 2 - 1e-9
check("Q2(i) sum of squares >= 2 (random)", ok2)
check("Q2(ii) product > 7(...) (random)", ok1)
check("Q2(ii) (x+1)(y+1)(z+1) expansion includes yz",
      sp.expand((x + 1) * (y + 1) * (z + 1) - (x * y * z + y * z + z * x + x * y + x + y + z + 1)) == 0)

# ---------------- Q3
for beta in (0.3, 0.9, 1.4):
    u = lambda v: sec(v) + tn(v)
    w = lambda v: sec(v) * c(beta) + tn(v)
    I = [quad(lambda v: u(v)**n, 0, beta)[0] for n in range(8)]
    J = [quad(lambda v: w(v)**n, 0, beta)[0] for n in range(8)]
    ok = all(close((I[n + 1] + I[n - 1]) / 2, (u(beta)**n - 1) / n) and I[n] < (u(beta)**n - 1) / n
             for n in range(1, 7))
    check(f"Q3(i) identity and bound, beta={beta}", ok)
    ok = all(J[n] < (J[n + 1] + J[n - 1]) / 2 < ((1 + tn(beta))**n - c(beta)**n) / n for n in range(1, 7))
    check(f"Q3(ii) chain of bounds, beta={beta}", ok)
    n = 3
    exact = ((1 + tn(beta))**n - c(beta)**n) / n - s(beta)**2 / 2 * quad(lambda v: w(v)**(n - 1) * sec(v)**2, 0, beta)[0]
    check(f"Q3(ii) the correction term has a factor 1/2, beta={beta}", close((J[n + 1] + J[n - 1]) / 2, exact))


# ---------------- Q4
def unit(v):
    return v / np.linalg.norm(v)


rng = np.random.default_rng(2021)
ok = True
count = 0
while count < 400:
    A, B, C = (unit(rng.standard_normal(3)) for _ in range(3))
    if not (A @ C > 0 and B @ C > 0):
        continue
    count += 1
    al, be, th = math.acos(A @ C), math.acos(B @ C), math.acos(A @ B)
    m = (A + B) / 2
    A1, B1, m1 = (v - (v @ C) * C for v in (A, B, m))
    ok &= close(unit(m) @ A, unit(m) @ B)
    ok &= close(np.linalg.norm(A1), s(al)) and close(unit(A1) @ unit(B1), (c(th) - c(al) * c(be)) / (s(al) * s(be)), 1e-7)
    lhs = m1 @ A1 / np.linalg.norm(A1) - m1 @ B1 / np.linalg.norm(B1)
    factor = (s(al) * s(be) - A1 @ B1) * (s(al) - s(be))
    ok &= close(lhs * 2 * s(al) * s(be), factor, 1e-7)
check("Q4 (i), (ii) and the factorised bisector condition on 400 random triples", ok)
A, B, C = np.array([0.6, 0.8, 0]), np.array([-0.6, 0.8, 0]), np.array([0, 1.0, 0])
m = (A + B) / 2
check("Q4(iii) exceptional case: c along m gives alpha=beta but m1=0",
      close(A @ C, B @ C) and np.allclose(m - (m @ C) * C, 0))

# ---------------- Q5
u_, a_ = sp.symbols("u a")
check("Q5(i) double root iff a=1/2", sp.solve(sp.discriminant(2 * u_**2 - 2 * u_ + 1 - a_, u_), a_) == [sp.Rational(1, 2)])
check("Q5(i) u=+-1 give a=1 and a=5", [2 * v**2 - 2 * v + 1 for v in (1, -1)] == [1, 5])
r1 = lambda A_, th: A_ + 2 * c(th)
r2 = lambda th: 2 + c(2 * th)
for A_, pts in ((0.5, [(pi / 3, 1.5)]), (1, [(0, 3)]), (5, [(pi, 3)])):
    ok = all(close(r1(A_, th), R) and close(r2(th), R) and close(-2 * s(th), -2 * s(2 * th)) for th, R in pts)
    check(f"Q5 touching point for a={A_}", ok)
grid = np.linspace(-pi, pi, 2001)
check("Q5 a=1/2 limacon never outside; a=5 never inside",
      all(r1(0.5, v) <= r2(v) + 1e-12 for v in grid) and all(r1(5, v) >= r2(v) - 1e-12 for v in grid))
check("Q5 a=1 crosses at (1, pi/2)", close(r1(1, pi / 2), 1) and close(r2(pi / 2), 1)
      and r1(1, 1.5) > r2(1.5) and r1(1, 1.65) < r2(1.65))
check("Q5 pole directions", close(r1(0.5, math.acos(-0.25)), 0, 1e-12) and close(r1(1, 2 * pi / 3), 0, 1e-12))

# ---------------- Q6
al, be = 0.4, 1.2
f = lambda A_, v: math.atan((v * tn(A_) + 1) / (tn(A_) - v))
ok = all(close(f(al, v), math.atan(v) + pi / 2 - al if v < tn(al) else math.atan(v) - pi / 2 - al)
         for v in np.linspace(-20, 20, 4001) if abs(v - tn(al)) > 1e-6)
check("Q6(i) two branches of f", ok)
h = 1e-6
check("Q6(i) f' = 1/(1+x^2)", all(close((f(al, v + h) - f(al, v - h)) / (2 * h), 1 / (1 + v * v), 1e-6)
                                  for v in (-5, -1, 0, 0.2, 3)))
ok = True
for v in (-3, 0, tn(al) - 0.01, tn(al) + 0.01, 2, tn(be) - 0.01, tn(be) + 0.01, 30):
    want = be - al - (pi if tn(al) < v < tn(be) else 0)
    ok &= close(f(al, v) - f(be, v), want)
check("Q6(i) difference of the two functions", ok)
g = lambda v: math.atanh(s(v)) - math.asinh(tn(v))
check("Q6(ii) g=0 where cos x>0", all(abs(g(v)) < 1e-9 for v in (0, 0.5, 1.4, 4.9, 5.7, 2 * pi)))
check("Q6(ii) middle branch is 2 ln|sec x + tan x|",
      all(close(g(v), 2 * math.log(abs(sec(v) + tn(v)))) for v in (1.7, 2.4, pi, 3.9, 4.6)))
check("Q6(ii) behaviour at the ends of the middle branch", g(pi / 2 + 1e-4) > 15 and g(3 * pi / 2 - 1e-4) < -15)

# ---------------- Q7
ok = True
for _ in range(500):
    th, ph = rnd.uniform(-9, 9), rnd.uniform(-9, 9)
    if abs(s((th - ph) / 2)) < 1e-2:
        continue
    za, zb = complex(c(th), s(th)), complex(c(ph), s(ph))
    ok &= abs((za + zb) / (za - zb) - 1j / tn((ph - th) / 2)) < 1e-9
check("Q7(i) z = i cot((phi-theta)/2)", ok)
ok = True
for _ in range(200):
    A, B, C, D = (complex(c(v), s(v)) for v in sorted(rnd.uniform(0, 2 * pi) for _ in range(4)))
    ok &= abs(((A + B) * (B - A).conjugate()).real) < 1e-12
    H = A + B + C
    for V, W, Z in ((A, B, C), (B, C, A), (C, A, B)):
        ok &= abs(((H - V) * (Z - W).conjugate()).real) < 1e-12
    Pp, Q, R, S = A + B + C, B + C + D, C + D + A, D + A + B
    mid = (A + B + C + D) / 2
    ok &= all(abs((2 * mid - v) - w) < 1e-12 for v, w in ((A, Q), (B, R), (C, S), (D, Pp)))
check("Q7(ii)-(iv) perpendicularity, orthocentre and half-turn on random points", ok)


# ---------------- Q8
def seq(a0, n):
    out = [a0]
    for _ in range(n - 1):
        out.append(out[-1]**2 - 2)
    return out


check("Q8(i) bound", all(v >= 2 + 4**i * (a0 - 2) - 1e-9 for a0 in (2.001, 2.5, 4) for i, v in enumerate(seq(a0, 8))))
check("Q8(ii) |a|<=2 stays bounded (including |a|=2)",
      all(abs(v) <= 2 + 1e-9 for a0 in (-2, -1.3, 0.1, 1.9, 2) for v in seq(a0, 40)))
check("Q8(ii) |a|>2 diverges", all(seq(a0, 12)[-1] > 1e6 for a0 in (-2.01, 2.01, -3)))
for Aconst in (0.3, 1, 5):
    a0 = math.sqrt(Aconst**2 + 4)
    xs = seq(a0, 7)
    ys = [Aconst * math.prod(xs[:n]) / xs[n] for n in range(1, 7)]
    rhs = [math.sqrt(xs[n]**2 - 4) / xs[n] for n in range(1, 7)]
    check(f"Q8(iii) identity and limit 1, A={Aconst}",
          all(close(p, q, 1e-7) for p, q in zip(ys[:5], rhs[:5])) and abs(rhs[-1] - 1) < 1e-6)


# ---------------- Q9  (trace the ball with coordinates)
def trace(e, side=1.0):
    B_ = np.array([0.0, 0.0])
    C_ = np.array([side, 0.0])
    A_ = np.array([side / 2, side * math.sqrt(3) / 2])
    xv = side * e / (1 + e)
    P_ = np.array([xv, 0.0])
    ph = math.atan(e * math.sqrt(3))
    th = math.atan2(math.sqrt(3) * (1 + e), 3 - e)
    v = np.array([c(th), s(th)])  # leaving P at angle theta to PC

    def hit(p, d, q0, q1):
        M_ = np.array([d, q0 - q1]).T
        lam, mu = np.linalg.solve(M_, q0 - p)
        return p + lam * d, mu

    def bounce(d, q0, q1):
        tang = unit(q1 - q0)
        norm = np.array([-tang[1], tang[0]])
        return (d @ tang) * tang - e * (d @ norm) * norm

    Q_, mu1 = hit(P_, v, C_, A_)
    v2 = bounce(v, C_, A_)
    R_, mu2 = hit(Q_, v2, A_, B_)
    v3 = bounce(v2, A_, B_)
    P2, mu3 = hit(R_, v3, B_, C_)
    v4 = bounce(v3, B_, C_)
    return P_, Q_, R_, P2, v, v4, (mu1, mu2, mu3), th, ph


ok = True
for e in (0.2, 0.5, 0.8, 1.0):
    P_, Q_, R_, P2, v, v4, mus, th, ph = trace(e)
    ok &= np.allclose(P_, P2) and close(Q_[1], R_[1]) and all(0 < m_ < 1 for m_ in mus)
    xv = P_[0]
    ok &= close((math.sqrt(3) / tn(ph) + 1) * (math.sqrt(3) / tn(th) + 1) * xv, 4 * (1 - xv))
    same = np.allclose(unit(v), unit(v4))
    ok &= same == (e == 1.0)
check("Q9 x=ae/(1+e) closes the loop, QR parallel to CB, repeats only if e=1", ok)

# ---------------- Q10
a0, b0, u0 = 0.7, 3.0, 1.9
theta = lambda tm: (b0 - math.sqrt(b0**2 - 2 * a0 * u0 * tm)) / a0


def pos(tm):
    th = theta(tm)
    return np.array([a0 * c(th) - (b0 - a0 * th) * s(th), a0 * s(th) + (b0 - a0 * th) * c(th)])


ok = True
h = 1e-4
for tm in (0.1, 0.5, 1.0):
    vel = (pos(tm + h) - pos(tm - h)) / (2 * h)
    acc = (pos(tm + h) - 2 * pos(tm) + pos(tm - h)) / h**2
    ok &= close(np.linalg.norm(vel), u0, 1e-6)
    ok &= close(np.linalg.norm(acc), u0**2 / math.sqrt(b0**2 - 2 * a0 * u0 * tm), 1e-5)
    th = theta(tm)
    ok &= close(unit(acc) @ np.array([s(th), -c(th)]), 1, 1e-6)
check("Q10 speed u, tension mu^2/sqrt(b^2-2aut) along the string", ok)

# ---------------- Q11
for lam in (0.4, 1.0, 3.0):
    for zz in (0.2, 0.7, 1.0):
        total = sum(math.exp(-lam * r) - math.exp(-lam * (r + zz)) for r in range(400))
        check(f"Q11(ii) lambda={lam}, z={zz}", close(total, (1 - math.exp(-lam * zz)) / (1 - math.exp(-lam))))
    fz = lambda v: lam * math.exp(-lam * v) / (1 - math.exp(-lam))
    check(f"Q11(iii) E(Z), lambda={lam}",
          close(quad(lambda v: v * fz(v), 0, 1)[0], 1 / lam - math.exp(-lam) / (1 - math.exp(-lam))))
    n, z1, z2 = 2, 0.15, 0.6
    joint = math.exp(-lam * (n + z1)) - math.exp(-lam * (n + z2))
    pz = quad(fz, z1, z2)[0]
    check(f"Q11(iv) independence, lambda={lam}", close(joint, (1 - math.exp(-lam)) * math.exp(-lam * n) * pz))


# ---------------- Q12  exact enumeration
def moments(n, weight):
    pairs = list(itertools.combinations(range(n), 2))
    m1 = m2 = 0
    for roll in itertools.product(range(1, 7), repeat=n):
        tot = sum(weight(roll[i]) for i, j in pairs if roll[i] == roll[j])
        m1 += tot
        m2 += tot * tot
    N_ = 6**n
    return Fraction(m1, N_), Fraction(m2, N_) - Fraction(m1, N_)**2


for n in range(2, 8):
    E1, V1 = moments(n, lambda v: 1)
    E2, V2 = moments(n, lambda v: 1 if v % 2 == 0 else -1)
    check(f"Q12 n={n}: means and variances",
          E1 == Fraction(n * (n - 1), 12) and V1 == Fraction(5 * n * (n - 1), 72)
          and E2 == 0 and V2 == Fraction(n * (n * n - 1), 36))
rolls = list(itertools.product(range(1, 7), repeat=3))
ok = all(Fraction(sum((r[0] == r[1]) == i and (r[1] == r[2]) == j for r in rolls), 216)
         == Fraction(1 if i else 5, 6) * Fraction(1 if j else 5, 6) for i in (0, 1) for j in (0, 1))
check("Q12(i) X12 and X23 independent in all four cases", ok)
both = Fraction(sum(r[0] == r[1] == r[2] and r[0] % 2 == 0 for r in rolls), 216)
check("Q12(iii) Z12, Z23 dependent", both == Fraction(1, 72) != Fraction(1, 12)**2)

print(f"\n{sum(results)}/{len(results)} checks passed")
raise SystemExit(0 if all(results) else 1)
