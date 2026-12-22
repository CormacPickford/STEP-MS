#!/usr/bin/env python3
"""Independent checks of every answer and key intermediate result in 2021-S2-MS.tex."""
import itertools
import math
import random
from fractions import Fraction

import numpy as np
import sympy as sp
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq

results = []


def check(name, cond):
    ok = bool(cond)
    results.append(ok)
    print(("PASS " if ok else "FAIL ") + name)


def close(a, b, tol=1e-9):
    return abs(a - b) <= tol * max(1.0, abs(a), abs(b))


rnd = random.Random(2021)
pi = math.pi
c, s, sn = math.cos, math.sin, math.tan

# ---------------- Q1
for a in (0.3, 1.7, -2.2):
    check(f"Q1 product identities at a={a}",
          close(c(a) * c(3 * a), (c(4 * a) + c(2 * a)) / 2) and close(s(a) * c(3 * a), (s(4 * a) - s(2 * a)) / 2))


def roots(f, lo, hi, n=20000):
    xs = np.linspace(lo, hi, n + 1)
    out = []
    for u, v in zip(xs[:-1], xs[1:]):
        fu, fv = f(u), f(v)
        if fu == 0:
            out.append(u)
        elif fu * fv < 0:
            out.append(brentq(f, u, v, xtol=1e-14))
    if abs(f(hi)) < 1e-12:
        out.append(hi)
    return out


got = roots(lambda x: 4 * c(x) * c(2 * x) * c(3 * x) - 1, 0, pi)
want = [pi / 8, pi / 3, 3 * pi / 8, 5 * pi / 8, 2 * pi / 3, 7 * pi / 8]
check("Q1(i) solution set", len(got) == 6 and np.allclose(got, want))
# tan x = tan2x tan3x tan4x, cleared of denominators, with all tangents defined
F = lambda x: s(x) * c(2 * x) * c(3 * x) * c(4 * x) - c(x) * s(2 * x) * s(3 * x) * s(4 * x)
defined = lambda x: all(abs(c(k * x)) > 1e-7 for k in (1, 2, 3, 4))
cand = [k * pi / 72 for k in range(73)]
sols = [x for x in cand if abs(F(x)) < 1e-12 and defined(x)]
want = [k * pi / 18 for k in (0, 1, 5, 7, 11, 13, 17, 18)]
check("Q1(ii) solution set on the grid", len(sols) == 8 and np.allclose(sols, want))
num = [x for x in roots(F, 0.001, pi - 0.001) if defined(x)]
check("Q1(ii) no other roots", len(num) == 6 and np.allclose(num, want[1:-1]))
x = sp.symbols("x")
check("Q1(ii) cleared form equals sin4x(cos6x-1/2)*(-1) up to sign",
      all(close(F(t) * 2, -s(4 * t) * (c(6 * t) - 0.5) * (F(0.3) * 2 / (-s(1.2) * (c(1.8) - 0.5)))) for t in (0.7, 1.9, 2.6)))

# ---------------- Q2
a, b, cc, p, q, sS, t, u, X = sp.symbols("a b c p q s t u X")
check("Q2(i)", sp.expand(3 * (a + b) * (a**2 + b**2) - (a + b)**3 - 2 * (a**3 + b**3)) == 0)
r1, r2 = sp.solve(2 * X**2 - 2 * p * X + (p**2 - q), X)
check("Q2(ii) a+b=p, a^2+b^2=q, a^3+b^3=(3pq-p^3)/2",
      sp.simplify(r1 + r2 - p) == 0 and sp.simplify(r1**2 + r2**2 - q) == 0
      and sp.simplify(r1**3 + r2**3 - (3 * p * q - p**3) / 2) == 0)
S, T, U = a + b + cc, a**2 + b**2 + cc**2, a**3 + b**3 + cc**3
cubic = lambda z: 6 * z**3 - 6 * S * z**2 + 3 * (S**2 - T) * z + 3 * S * T - S**3 - 2 * U
check("Q2(iii) a, b, c are roots", all(sp.expand(cubic(z)) == 0 for z in (a, b, cc)))
check("Q2(iii) s^3-3st+2u=6abc", sp.expand(S**3 - 3 * S * T + 2 * U - 6 * a * b * cc) == 0)
trip = (1, 1 + sp.I, 1 - sp.I)
check("Q2(iv)", [sp.expand(sum(z**k for z in trip)) for k in (1, 2, 3)] == [3, 1, -3]
      and sp.expand(trip[0] * trip[1] * trip[2]) == 2)


# ---------------- Q3  (exact arithmetic in tenths)
def fl(v):
    return math.floor(v)


def fr(v):
    return v - fl(v)


def solve3(k, rhs):
    out = []
    for X_, Y_, Z_ in itertools.product(range(-60, 61), repeat=3):
        x_, y_, z_ = Fraction(X_, 10), Fraction(Y_, 10), Fraction(Z_, 10)
        if (x_ + k * fl(y_) + fr(z_) == rhs[0] and fr(x_) + k * y_ + fl(z_) == rhs[1]
                and fl(x_) + k * fr(y_) + z_ == rhs[2]):
            out.append((float(x_), float(y_), float(z_)))
    return out


sols = [(X_ / 10, Y_ / 10) for X_ in range(-100, 101) for Y_ in range(-100, 101)
        if fl(Fraction(X_, 10)) + fr(Fraction(Y_, 10)) == Fraction(49, 10)
        and fr(Fraction(X_, 10)) + fl(Fraction(Y_, 10)) == Fraction(-14, 10)]
check("Q3(i) unique solution (4.6,-1.1)", sols == [(4.6, -1.1)])
rhs = (Fraction(39, 10), Fraction(53, 10), Fraction(5))
check("Q3(ii) unique solution", solve3(1, rhs) == [(1.1, 2.2, 3.8)])
check("Q3(iii) two solutions", sorted(solve3(2, rhs)) == [(1.1, 1.1, 3.8), (1.1, 1.6, 2.8)])

# ---------------- Q4
f = lambda v: v * math.exp(v)
g = lambda w: brentq(lambda v: f(v) - w, -1, 10, xtol=1e-15)
check("Q4(i) stationary point", close(sp.solve(sp.diff(x * sp.exp(x), x), x)[0], -1) and close(f(-1), -1 / math.e))
r = g(0.2)
check("Q4(iii)(a)", close(math.exp(-r), 5 * r))
check("Q4(iii)(b) no root", min(2 * v * math.log(v) + 1 for v in np.linspace(1e-6, 5, 100000)) > 0)
rc = roots(lambda v: 3 * v * math.log(v) + 1, 1e-6, 3)
check("Q4(iii)(c) two roots, e^g(-1/3) the larger", len(rc) == 2 and close(rc[1], math.exp(g(-1 / 3))))
rd = roots(lambda v: v - 3 * math.log(v), 0.5, 10)
check("Q4(iii)(d) two roots, e^-g(-1/3) the smaller", len(rd) == 2 and close(rd[0], math.exp(-g(-1 / 3))))
r = math.exp(g(math.log(10)))
check("Q4(iv) x^x=10", close(r**r, 10))

# ---------------- Q5
A, C = sp.symbols("A C")
for sgn in (1, -1):
    y = -(x - A) * sp.log(sgn * (x - A)) + A + C * (x - A)
    check(f"Q5(i) general solution (branch {sgn:+d})", sp.simplify((x - A) * y.diff(x) - (y - x)) == 0)
yb = lambda v: -(v - 1) * math.log(abs(v - 1)) + v
check("Q5(ii) f(0)=0, f(2)=2", close(yb(0), 0) and close(yb(2), 2))
h = 1e-6
dy = lambda v: (yb(v + h) - yb(v - h)) / (2 * h)
check("Q5(ii) derivative -ln|x-1|", all(abs(dy(v) + math.log(abs(v - 1))) < 1e-6 for v in (-2, 0.5, 1.5, 3)))
check("Q5(ii) min (0,0), max (2,2)", yb(-0.01) > 0 < yb(0.01) and yb(1.99) < 2 > yb(2.01))
check("Q5(ii) tangent at t passes through (1,t)",
      all(abs(yb(v) + dy(v) * (1 - v) - v) < 1e-6 for v in (-1.5, 0.4, 1.6, 4.0)))
root = brentq(yb, 2.5, 10)
check("Q5(ii)(b) x-intercept near 4.59", 4.5 < root < 4.7)

# ---------------- Q6
for _ in range(20):
    R, al = rnd.uniform(1, 10), rnd.uniform(pi / 3, pi / 2)
    w = rnd.uniform(0.01, 0.99) * R
    ok = (R + w) * c(al) < R
    d = w * (2 * R + w) / (2 * (R - (R + w) * c(al)))
    Ax, Ay = (R + w) * s(al), (R + w) * c(al)
    ok &= close(math.hypot(Ax, Ay + d), R + d)
    th = math.asin(Ax / (R + d))
    if Ay + d < 0:
        th = pi - th
    ok &= close(s(al - th), d * s(al) / (R + d))
    ok &= close(2 * al * (R + w) - 2 * th * (R + d), 2 * (R + d) * (al - th) + 2 * al * (w - d))
    if not ok:
        break
check("Q6(i),(ii),(iv) exact relations on random data", ok)
for al in (pi / 3, 1.3, pi / 2):
    R, w = 1.0, 1e-6
    d = w * (2 * R + w) / (2 * (R - (R + w) * c(al)))
    th = math.atan2((R + w) * s(al), (R + w) * c(al) + d)
    S_ = 2 * al * (R + w) - 2 * th * (R + d)
    lead = (s(al) - al * c(al)) / (al * (1 - c(al))) * w / R
    check(f"Q6(iv) leading fraction, alpha={al:.3f}", close(S_ / (2 * al * (R + w)), lead, 1e-9)
          and abs(S_ / (2 * al * (R + w)) / lead - 1) < 1e-4)
    check(f"Q6(iv) d-w ~ w cos a/(1-cos a), alpha={al:.3f}", abs((d - w) - w * c(al) / (1 - c(al))) < 1e-10)

# ---------------- Q7
for phi in (2 * pi / 3, 4 * pi / 3):
    Rm = np.array([[c(phi), -s(phi)], [s(phi), c(phi)]])
    M = Rm + np.eye(2)
    check(f"Q7(i) R+I orthogonal, det 1 at phi={math.degrees(phi):.0f}",
          np.allclose(M.T @ M, np.eye(2)) and close(np.linalg.det(M), 1))
    check("Q7(i) R^3=I", np.allclose(np.linalg.matrix_power(Rm, 3), np.eye(2)))
p_, q_, r_, s_ = sp.symbols("p q r s")
M = sp.Matrix([[p_, q_], [r_, s_]])
check("Q7(ii) Cayley-Hamilton", (M * M - (p_ + s_) * M + (p_ * s_ - q_ * r_) * sp.eye(2)).expand() == sp.zeros(2))
# a non-rotation S with S^3=I shows S need not be a rotation in (ii)
Sm = sp.Matrix([[0, -2], [sp.Rational(1, 2), -1]])
check("Q7(ii) non-rotation example has trace -1, S^3=I", Sm**3 == sp.eye(2) and Sm.trace() == -1)
phi_solutions = [d_ for d_ in range(360) if abs((1 + c(math.radians(d_)))**2 + s(math.radians(d_))**2 - 1) < 1e-12]
check("Q7(i) only 120 and 240", phi_solutions == [120, 240])

# ---------------- Q8
tt, n = sp.symbols("t n")
for k in (2, 3, 6):
    lhs = sp.diff(tt**k * (1 - tt)**k, tt, 2)
    rhs_ = k * tt**(k - 2) * (1 - tt)**(k - 2) * ((k - 1) - 2 * (2 * k - 1) * tt * (1 - tt))
    check(f"Q8(i) n={k}", sp.expand(lhs - rhs_) == 0)
Tn = [sp.expand(sp.simplify(sp.integrate(tt**k * (1 - tt)**k * sp.exp(tt), (tt, 0, 1)) / sp.factorial(k)))
      for k in range(6)]
check("Q8(iii) T0=e-1, T1=3-e", Tn[0] == sp.E - 1 and Tn[1] == 3 - sp.E)
check("Q8(ii) recurrence", all(sp.expand(Tn[k] - Tn[k - 2] + 2 * (2 * k - 1) * Tn[k - 1]) == 0 for k in range(2, 6)))
check("Q8(iv) bounds", all(0 < sp.N(Tn[k], 40) < sp.E / sp.factorial(k) for k in range(6)))
an, bn = [-1, 3], [1, -1]
for k in range(2, 12):
    an.append(an[-2] - 2 * (2 * k - 1) * an[-1])
    bn.append(bn[-2] - 2 * (2 * k - 1) * bn[-1])
check("Q8(iv) -a_n/b_n -> e", abs(sp.N(sp.Rational(-an[-1], bn[-1]) - sp.E, 40)) < 1e-20)

# ---------------- Q9
ok = True
for _ in range(200):
    m2 = rnd.uniform(0.5, 3)
    m1 = m2 + rnd.uniform(0.01, 3)
    M_ = rnd.uniform(math.sqrt(m1**2 - m2**2) * 1.001, (m1 + m2) * 0.999)
    t1 = math.acos((m1**2 + M_**2 - m2**2) / (2 * m1 * M_))
    t2 = math.acos((m2**2 + M_**2 - m1**2) / (2 * m2 * M_))
    ok &= close(m1 * s(t1), m2 * s(t2)) and close(m1 * c(t1) + m2 * c(t2), M_) and t1 < pi / 2 and t2 < pi / 2
    ok &= close(sn(t1) / sn(t2), (M_**2 - m1**2 + m2**2) / (M_**2 - m2**2 + m1**2))
check("Q9(i) equilibrium angles acute and ratio r", ok)
m1, m2 = 2.0, 1.5
M_ = math.hypot(m1, m2)
t1 = math.acos((m1**2 + M_**2 - m2**2) / (2 * m1 * M_))
t2 = math.acos((m2**2 + M_**2 - m1**2) / (2 * m2 * M_))
check("Q9(ii) right angle and QR:SP", close(t1 + t2, pi / 2) and close(sn(t1) + sn(t2), (m1**2 + m2**2) / (m1 * m2)))

# ---------------- Q10  (simulate the bead in the accelerating frame)
for a_, k_, g_ in ((3.0, 2.0, 9.8), (7.0, 0.5, 9.8), (15.0, 1.0, 9.8)):
    def rhs_(t_, st):
        x_, v_ = st
        yp = 2 * x_ / k_
        # tangential equation: x''(1+y'^2) = a - y'(g + (2/k) x'^2)
        return [v_, (a_ - yp * (g_ + 2 * v_**2 / k_)) / (1 + yp**2)]

    sol = solve_ivp(rhs_, (0, 8), [0, 0], rtol=1e-11, atol=1e-13, max_step=0.005)
    xs, vs = sol.y
    ys = xs**2 / k_
    speed = np.hypot(vs, 2 * xs * vs / k_)
    check(f"Q10 energy constant (a={a_}, k={k_})", np.max(np.abs(speed**2 / 2 - a_ * xs + g_ * ys)) < 1e-6)
    check("Q10(iii) max height a^2 k/g^2", close(ys.max(), a_**2 * k_ / g_**2, 1e-4))
    check("Q10(iv) max speed a sqrt(k/2g) at x=ak/2g",
          close(speed.max(), a_ * math.sqrt(k_ / (2 * g_)), 1e-4)
          and abs(xs[np.argmax(speed)] - a_ * k_ / (2 * g_)) < 0.02 * a_ * k_ / g_)


# ---------------- Q11  exact enumeration of the seating process
def seat_probs(nn):
    res = [Fraction(0), Fraction(0)]

    def go(r, taken, pr, own_last, own_pen):
        if r > nn:
            res[0] += pr * own_last
            res[1] += pr * own_pen
            return
        if r > 1 and r not in taken:
            choices = [r]
        else:
            choices = [z for z in range(1, nn + 1) if z not in taken]
        for z in choices:
            go(r + 1, taken | {z}, pr / len(choices), own_last or (r == nn and z == nn),
               own_pen or (r == nn - 1 and z == nn - 1))

    go(1, frozenset(), Fraction(1), False, False)
    return res


for nn in range(2, 9):
    Pn, Qn = seat_probs(nn)
    check(f"Q11 n={nn}: P=1/2, Q={'1/2' if nn == 2 else '2/3'}",
          Pn == Fraction(1, 2) and Qn == (Fraction(1, 2) if nn == 2 else Fraction(2, 3)))

# ---------------- Q12
pA, pB, p = sp.symbols("pA pB p")
q = 1 - p
for va, vb in ((0.2, 0.3), (0.5, 0.1), (0.05, 0.9)):
    check(f"Q12(i) series ({va},{vb})", close(sum(va * (1 - va - vb)**k for k in range(4000)), va / (va + vb)))


def walk(pv, lo, hi, start):
    N = hi - lo - 1
    M = np.eye(N)
    bvec = np.zeros(N)
    for i in range(N):
        state = lo + 1 + i
        if state + 1 == hi:
            bvec[i] += pv
        else:
            M[i, i + 1] -= pv
        if state - 1 > lo:
            M[i, i - 1] -= 1 - pv
    return np.linalg.solve(M, bvec)[start - lo - 1]


for pv in (0.1, 0.35, 0.5, 0.8, 0.95):
    cautious = walk(pv, 0, 4, 1)
    two_ahead = walk(pv, -2, 2, 0)
    check(f"Q12 p={pv}: two-ahead and cautious formulae",
          close(two_ahead, pv**2 / (pv**2 + (1 - pv)**2)) and close(cautious, pv**3 / (pv**2 + (1 - pv)**2)))
check("Q12(iii) difference factorises",
      sp.simplify(p**2 - p**3 / (p**2 + q**2) - p**2 * (2 * p - 1) * (p - 1) / (p**2 + q**2)) == 0)

print(f"\n{sum(results)}/{len(results)} checks passed")
raise SystemExit(0 if all(results) else 1)
