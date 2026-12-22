"""Independent checks of every numerical/algebraic answer in the 1994 STEP III mark scheme.

Run:  python3 1994/verify/verify_1994_S3.py
Each check prints PASS/FAIL; the script exits non-zero if any check fails.
"""
import cmath
import itertools
import math
import sys
from fractions import Fraction as Fr

import mpmath as mp
import numpy as np
import sympy as sp
from scipy import integrate, optimize

FAILS = []
rng = np.random.default_rng(1994)
mp.mp.dps = 30


def check(name, cond):
    print(("PASS  " if cond else "FAIL  ") + name)
    if not cond:
        FAILS.append(name)


def close(a, b, tol=1e-8):
    return abs(a - b) <= tol * max(1.0, abs(a), abs(b))


x, y, t = sp.symbols("x y t", real=True)

# ---------------------------------------------------------------- Q1 sech integrals
S, T = 1 / sp.cosh(x), sp.tanh(x)


def is_zero(e):
    f = sp.lambdify(x, e, "mpmath")
    return all(abs(f(mp.mpf(v))) < mp.mpf("1e-22") for v in ("-2.3", "-0.4", "0.2", "1.1", "3.7"))


I1 = sp.atan(sp.sinh(x))
check("Q1 d/dx arctan(sinh x) = sech x", is_zero(sp.diff(I1, x) - S))
ok = True
for n in range(2, 10):
    In = lambda k, v: mp.quad(lambda u: mp.sech(u) ** k, [0, v])
    for v in (mp.mpf("0.7"), mp.mpf("2.5")):
        ok &= mp.almosteq((n - 1) * In(n, v), (n - 2) * In(n - 2, v) + mp.sech(v) ** (n - 2) * mp.tanh(v), 1e-22)
check("Q1 reduction formula, n = 2..9", ok)
I5 = sp.Rational(3, 8) * I1 + sp.Rational(3, 8) * S * T + sp.Rational(1, 4) * S**3 * T
I6 = sp.Rational(8, 15) * T + sp.Rational(4, 15) * S**2 * T + sp.Rational(1, 5) * S**4 * T
check("Q1 I5", I5.subs(x, 0) == 0 and is_zero(sp.diff(I5, x) - S**5))
check("Q1 I6", I6.subs(x, 0) == 0 and is_zero(sp.diff(I6, x) - S**6))
check("Q1 I6 alternative form", is_zero(I6 - (T - sp.Rational(2, 3) * T**3 + T**5 / 5)))

# ---------------------------------------------------------------- Q2 quartics
P1 = x**4 + 10 * x**3 + 26 * x**2 + 10 * x + 1
P2 = x**4 + x**3 - 10 * x**2 - 4 * x + 16
s = sp.sqrt
for r in [-2 + s(3), -2 - s(3), -3 + 2 * s(2), -3 - 2 * s(2)]:
    check(f"Q2(i) root {r}", sp.expand(P1.subs(x, r)) == 0)
for r in [(1 + s(17)) / 2, (1 - s(17)) / 2, -1 + s(5), -1 - s(5)]:
    check(f"Q2(ii) root {r}", sp.expand(P2.subs(x, r)) == 0)
check("Q2(i) factorisation", sp.expand((x**2 + 4 * x + 1) * (x**2 + 6 * x + 1) - P1) == 0)
check("Q2(ii) factorisation", sp.expand((x**2 - x - 4) * (x**2 + 2 * x - 4) - P2) == 0)

# ---------------------------------------------------------------- Q3 linked circles
S1 = lambda p: p[0] ** 2 + p[1] ** 2 + p[2] ** 2 - 7
S2 = lambda p: p[0] ** 2 + p[1] ** 2 + p[2] ** 2 - 6 * p[1] - 4 * p[2] + 10
on_planes = lambda p: 3 * p[0] - p[1] - 1 == 0 and p[0] - p[1] + 1 == 0
check("Q3 L = (1,2,z)", on_planes((1, 2, 17)) and on_planes((1, 2, -5)))
check("Q3 L meets S1 at z = +-sqrt2", all(sp.simplify(S1((1, 2, z))) == 0 for z in (s(2), -s(2))))
check("Q3 L meets S2 at z = 1, 3", all(S2((1, 2, z)) == 0 for z in (1, 3)))
check("Q3 (1,2,1) inside S1 and (1,2,3) outside", S1((1, 2, 1)) < 0 < S1((1, 2, 3)))


def circle(centre, R, nrm, offset):
    n = np.array(nrm, float)
    k = np.linalg.norm(n)
    n /= k
    c = np.array(centre, float)
    d = n @ c + offset / k
    foot = c - d * n
    rad = math.sqrt(R * R - d * d)
    e1 = np.cross(n, [0, 0, 1.0]); e1 /= np.linalg.norm(e1)
    e2 = np.cross(n, e1)
    th = np.linspace(0, 2 * math.pi, 1200, endpoint=False)
    pts = foot + rad * (np.outer(np.cos(th), e1) + np.outer(np.sin(th), e2))
    der = rad * (np.outer(-np.sin(th), e1) + np.outer(np.cos(th), e2)) * (2 * math.pi / 1200)
    return pts, der


c1, d1 = circle((0, 0, 0), math.sqrt(7), (3, -1, 0), -1)
c2, d2 = circle((0, 3, 2), math.sqrt(3), (1, -1, 0), 1)
diff = c1[:, None, :] - c2[None, :, :]
cross = np.cross(d1[:, None, :], d2[None, :, :])
link = np.sum(np.einsum("ijk,ijk->ij", diff, cross) / np.linalg.norm(diff, axis=2) ** 3) / (4 * math.pi)
check(f"Q3 Gauss linking number = +-1 (got {link:.4f})", abs(abs(link) - 1) < 1e-3)

# ---------------------------------------------------------------- Q4 (y')^2 = 4y
a, b, c = sp.symbols("a b c")
for sol in [(x - a + b) ** 2, (x - a - b) ** 2]:
    check(f"Q4 {sol} solves the DE and passes through (a,b^2)",
          sp.expand(sp.diff(sol, x) ** 2 - 4 * sol) == 0 and sp.expand(sol.subs(x, a) - b**2) == 0)
cands = set()
for av in range(-5, 6):
    for cv in (av - 1, av + 1):
        if cv == 0:
            cands.add(av)
check("Q4 a1, a2 = +-1 and both give y = x^2", cands == {1, -1})
check("Q4 other solutions (x-2)^2 and (x+2)^2 pass through (+-1,1)", (1 - 2) ** 2 == 1 and (-1 + 2) ** 2 == 1)
check("Q4 y = 0 solves the DE and touches every parabola", sp.diff(sp.Integer(0), x) ** 2 == 0
      and sp.solve((x - c) ** 2, x) == [c] and sp.diff((x - c) ** 2, x).subs(x, c) == 0)

# ---------------------------------------------------------------- Q5 arcsin series
f = sp.asin(x)
check("Q5 (1-x^2)f'' - x f' = 0", sp.simplify((1 - x**2) * f.diff(x, 2) - x * f.diff(x)) == 0)
ok = True
d = [f]
for k in range(10):
    d.append(sp.diff(d[-1], x))
for n in range(1, 9):
    g = sp.lambdify(x, (1 - x**2) * d[n + 2] - (2 * n + 1) * x * d[n + 1] - n**2 * d[n], "mpmath")
    ok &= all(abs(g(mp.mpf(v))) < mp.mpf("1e-15") for v in ("0.1", "-0.35", "0.6"))
check("Q5 recurrence, n = 1..8", ok)
ser = sp.series(f, x, 0, 23).removeO()
coef = lambda n: Fr(math.comb(2 * n, n), 4**n * (2 * n + 1))
check("Q5 series coefficients to x^21",
      all(ser.coeff(x, 2 * n + 1) == sp.Rational(coef(n).numerator, coef(n).denominator) for n in range(11))
      and all(ser.coeff(x, 2 * n) == 0 for n in range(11)))
g = sp.log(sp.sqrt((1 + x) / (1 - x)))
serg = sp.series(sp.atanh(x), x, 0, 16).removeO()
check("Q5 g = artanh x", all(close(float(g.subs(x, v)), math.atanh(v)) for v in (-0.8, 0.3, 0.9))
      and all(serg.coeff(x, 2 * n + 1) == sp.Rational(1, 2 * n + 1) for n in range(7)))
check("Q5 coefficient of g exceeds that of f, n = 1..500", all(coef(n) < Fr(1, 2 * n + 1) for n in range(1, 501)))

# ---------------------------------------------------------------- Q6 rotations
z1, A, B, C, D, w = sp.symbols("z1 A B C D w")
rot = lambda z, p, m: p + m * (z - p)
z = z1
for p in (A, B, C, D):
    z = rot(z, p, sp.I)
check("Q6 z5", sp.expand(z - (z1 + (1 + sp.I) * (C - A) + (1 - sp.I) * (D - B))) == 0)
sq = {A: 1, B: -sp.I, C: -1, D: sp.I}
check("Q6 clockwise square returns", sp.expand(z.subs(sq) - z1) == 0 and sp.expand(sq[A] - sq[C] - sp.I * (sq[B] - sq[D])) == 0)
check("Q6 anticlockwise square does not return", sp.expand(z.subs({A: 1, B: sp.I, C: -1, D: -sp.I}) - z1) != 0)
z = z1
for p in (A, B, C):
    z = rot(z, p, w)
check("Q6 z4 = w^3 z1 + (1-w)(w^2 A + w B + C)", sp.expand(z - (w**3 * z1 + (1 - w) * (w**2 * A + w * B + C))) == 0)
om = cmath.exp(2j * math.pi / 3)
for orient in (+1, -1):            # +1 anticlockwise ABC
    for sign in (+1, -1):          # theta = sign * 2 pi/3
        pa = cmath.exp(0.4j)
        pb, pc = pa * om**orient, pa * om ** (2 * orient)
        w_ = om**sign
        z_ = 0.3 - 1.7j
        for p in (pa, pb, pc):
            z_ = p + w_ * (z_ - p)
        returns = abs(z_ - (0.3 - 1.7j)) < 1e-12
        check(f"Q6 orientation {orient:+d}, angle {sign:+d}: returns iff angle opposes orientation", returns == (sign == -orient))
sols = 0
for _ in range(200000):
    ph = rng.uniform(0, 2 * math.pi, 3)
    p = np.exp(1j * ph)
    distinct = min(abs(p[i] - p[j]) for i, j in ((0, 1), (1, 2), (2, 0))) > 0.2
    if distinct and abs(om**2 * p[0] + om * p[1] + p[2]) < 0.02:
        sides = sorted(abs(p[i] - p[j]) for i, j in ((0, 1), (1, 2), (2, 0)))
        sols += 1
        if sides[2] - sides[0] > 0.1:
            sols = -10**9
check("Q6 solutions of w^2 A + w B + C = 0 on the unit circle are equilateral", sols > 0)

# ---------------------------------------------------------------- Q7 groups
S3 = list(itertools.permutations(range(3)))
comp = lambda p, q: tuple(p[q[i]] for i in range(3))


def order(g, op, e):
    k, h = 1, g
    while h != e:
        h, k = op(h, g), k + 1
    return k


check("Q7 orders in S3", sorted(order(g, comp, (0, 1, 2)) for g in S3) == [1, 2, 2, 2, 3, 3])
check("Q7 orders in Z6", [order(k, lambda u, v: (u + v) % 6, 0) for k in range(6)] == [1, 6, 3, 2, 3, 6])
al = cmath.exp(1j * math.pi / 3)
check("Q7 k -> alpha^k is a homomorphism (36 pairs)",
      all(abs(al ** ((j + k) % 6) - al**j * al**k) < 1e-12 for j in range(6) for k in range(6)))
check("Q7 alpha^0..5 distinct", len({complex(round((al**k).real, 9), round((al**k).imag, 9)) for k in range(6)}) == 6)
p12, p13 = (1, 0, 2), (2, 1, 0)
check("Q7 (12)(13) != (13)(12)", comp(p12, p13) != comp(p13, p12))

# ---------------------------------------------------------------- Q8 four squares
av, bv, cv, dv, p, q, r, s_ = sp.symbols("a b c d p q r s", real=True)
Z = lambda u, v: sp.Matrix([[u, v], [-sp.conjugate(v), sp.conjugate(u)]])
u1, u2, u3, u4 = av + sp.I * bv, cv + sp.I * dv, p + sp.I * q, r + sp.I * s_
M = (Z(u1, u2) * Z(u3, u4)).expand()
L1 = av * p - bv * q - cv * r - dv * s_
L2 = av * q + bv * p + cv * s_ - dv * r
L3 = av * r - bv * s_ + cv * p + dv * q
L4 = av * s_ + bv * r - cv * q + dv * p
check("Q8 w1 = L1 + i L2", sp.expand(M[0, 0] - L1 - sp.I * L2) == 0)
check("Q8 w2 = L3 + i L4", sp.expand(M[0, 1] - L3 - sp.I * L4) == 0)
check("Q8 bottom row is (-w2*, w1*)", sp.expand(M[1, 0] + sp.conjugate(M[0, 1])) == 0
      and sp.expand(M[1, 1] - sp.conjugate(M[0, 0])) == 0)
check("Q8 four-square identity", sp.expand((av**2 + bv**2 + cv**2 + dv**2) * (p**2 + q**2 + r**2 + s_**2)
                                           - L1**2 - L2**2 - L3**2 - L4**2) == 0)

# ---------------------------------------------------------------- Q9 bowl
k, g = 2.0, 9.8
for h in (0.1, 0.9, 1.9):
    s0 = 2 * math.sqrt(k * h)
    ev = lambda tt, yy: yy[0]
    ev.terminal, ev.direction = True, -1
    sol = integrate.solve_ivp(lambda tt, yy: [yy[1], -g * yy[0] / (2 * k)], (0, 50), [s0, 0], events=ev,
                              rtol=1e-11, atol=1e-13)
    T_, v_ = sol.t_events[0][0], sol.y_events[0][0][1]
    check(f"Q9 quarter period and speed at V, h={h}",
          close(T_, math.pi * math.sqrt(k / (2 * g))) and close(abs(v_), math.sqrt(2 * g * h)))
al_, h, = 0.7, 1.3
u = math.sqrt(2 * g * h)
v1, v2 = al_ * u, -u        # incoming velocities of m (positive direction) and alpha m
ok = True
for n in range(1, 11):
    P = v1 + al_ * v2
    sep = al_ * (v1 - v2)
    w1 = (P - al_ * sep) / (1 + al_)
    w2 = w1 + sep
    ok &= abs(P) < 1e-12 and close(w1, -al_ ** (n + 1) * u) and close(w2, al_**n * u)
    ok &= close(w1**2 / (2 * g), al_ ** (2 * n + 2) * h) and close(w2**2 / (2 * g), al_ ** (2 * n) * h)
    v1, v2 = -w1, -w2       # each comes back to V half a period later with reversed velocity
check("Q9 ten successive collisions", ok)

# ---------------------------------------------------------------- Q10 pilot
for v, w, d in [(100, 20, 300), (7, 6, 1), (50, 1, 10)]:
    beta = optimize.brentq(lambda z: v * math.sin(z) - (v * math.cos(z) + w), math.pi / 4, 3 * math.pi / 4)
    out = np.array([v * math.cos(beta) + w, v * math.sin(beta)])
    tt = d / np.linalg.norm(out)
    back = np.array([-v * math.cos(beta) + w, -v * math.sin(beta)])
    B_ = out * tt
    t_coast = B_[1] / -back[1]
    xc = B_[0] + back[0] * t_coast
    total = t_coast + xc / (v - w)
    check(f"Q10 mistaken return (v={v}, w={w})", xc > 0 and close(xc, 2 * w * tt) and close(total, (v + w) / (v - w) * tt))
    gam = optimize.brentq(lambda z: v * math.sin(z) - (v * math.cos(z) + w), -math.pi, -0.75 * math.pi + 0.01)
    gv = np.array([v * math.cos(gam) + w, v * math.sin(gam)])
    check(f"Q10 correct return (v={v}, w={w})",
          gv[0] < 0 and close(gv[0], gv[1]) and close(d / np.linalg.norm(gv), tt + math.sqrt(2) * w * d / (v * v - w * w)))


# ---------------------------------------------------------------- Q11 step-ladder
def ladder(beta, th0):
    a_, W = 1.0, 1.0

    def eqs(z):
        th, RB, RC, Hx, Hy, Tn = z
        Aq = np.array([0, 4 * a_ * math.cos(th)])
        Bq = np.array([-4 * a_ * math.sin(th), 0])
        Cq = np.array([4 * a_ * math.sin(th), 0])
        Dq, Eq = Aq + (Bq - Aq) / 4, Aq + (Cq - Aq) / 4
        man = Bq + (Aq - Bq) * beta / 4
        mid = (Aq + Bq) / 2
        mom = lambda pt, F: (pt - Aq)[0] * F[1] - (pt - Aq)[1] * F[0]
        onAB = [(Bq, (0, RB)), (mid, (0, -W)), (man, (0, -4 * W)), (Dq, (Tn, 0))]
        onAC = [(Cq, (0, RC)), (Eq, (-Tn, 0))]
        momAC = sum(mom(*q) for q in onAC)
        return [sum(F[0] for _, F in onAB) + Hx, sum(F[1] for _, F in onAB) + Hy, sum(mom(*q) for q in onAB),
                sum(F[0] for _, F in onAC) - Hx, sum(F[1] for _, F in onAC) - Hy, momAC,
                Tn - W * (2 * a_ * math.sin(th) - a_ / 4) / (a_ / 4)]

    res = optimize.least_squares(eqs, [th0, 3.7, 1.3, 3, 1, 3], xtol=1e-15, ftol=1e-15, gtol=1e-15)
    return res.x, max(abs(np.array(eqs(res.x))))


bm = (3 * math.sqrt(3) - 1) / 2
z, err = ladder(bm, 0.5)
check("Q11 equilibrium of both legs at beta_max (theta = 30 deg)", err < 1e-7 and abs(z[0] - math.pi / 6) < 1e-3)
z, err = ladder(bm - 0.2, 0.3)
check("Q11 equilibrium exists below beta_max", err < 1e-8 and z[1] > 0 and z[5] > 0)
z, err = ladder(bm + 0.02, 0.52)
check("Q11 no equilibrium above beta_max", err > 1e-4)
res = optimize.minimize_scalar(lambda th: -(8 * math.cos(th) - 1 / math.tan(th) - 1) / 2,
                               bounds=(0.13, 1.5), method="bounded", options={"xatol": 1e-12})
check("Q11 beta_max and rung height", close(-res.fun, bm) and close(res.x, math.pi / 6, 1e-6)
      and close(bm * math.cos(math.pi / 6), (9 - math.sqrt(3)) / 4))


# ---------------------------------------------------------------- Q12 tennis
def match(pA, pB, a_first, min_games):
    dist, won = {0: 1.0}, 0.0
    for n in range(1, 4000):
        p = pA if (n % 2 == 1) == a_first else pB
        new = {}
        for lead, pr in dist.items():
            for st, q in ((1, p), (-1, 1 - p)):
                new[lead + st] = new.get(lead + st, 0) + pr * q
        dist = {}
        decided4 = 0.0
        for lead, pr in new.items():
            if abs(lead) >= 2 and n >= min_games:
                won += pr if lead > 0 else 0
                decided4 += pr
            else:
                dist[lead] = pr
        if n == 4:
            match.at4 = decided4
        if sum(dist.values()) < 1e-16:
            break
    return won


for pA, pB in [(0.6, 0.45), (0.3, 0.8), (0.7, 0.7)]:
    short = pA * pB / (pA * pB + (1 - pA) * (1 - pB))
    check(f"Q12 P_short, either server ({pA},{pB})",
          close(match(pA, pB, True, 1), short) and close(match(pA, pB, False, 1), short))
    match(pA, pB, True, 4)
    qA, qB = 1 - pA, 1 - pB
    check(f"Q12 decided in 4 games ({pA},{pB})",
          close(match.at4, pA**2 * pB**2 + qA**2 * qB**2 + 2 * (pA * pB + qA * qB) * (pA * qB + qA * pB)))
for pv in (0.2, 0.5, 0.65, 0.9):
    qv = 1 - pv
    stan = pv**4 + 4 * pv**3 * qv + 6 * pv**4 * qv**2 / (pv**2 + qv**2)
    check(f"Q12 P_stan p={pv}", close(match(pv, pv, True, 4), stan))
ps = sp.symbols("p")
qs = 1 - ps
diff_ = ps**4 + 4 * ps**3 * qs + 6 * ps**4 * qs**2 / (ps**2 + qs**2) - ps**2 / (ps**2 + qs**2)
check("Q12 P_stan - P_short", sp.simplify(diff_ - ps**2 * qs**2 * (ps - qs) / (ps**2 + qs**2)) == 0)

# ---------------------------------------------------------------- Q13 ropes
lam, tv, t0, hv = sp.symbols("lambda t t0 h", positive=True)
surv = lambda u: sp.exp(-lam * u)
check("Q13 memorylessness", sp.simplify(surv(t0 + tv) / surv(t0) - surv(tv)) == 0)
check("Q13 density of the later failure",
      sp.simplify(sp.diff((1 - sp.exp(-lam * tv)) ** 2, tv) - 2 * lam * sp.exp(-lam * tv) * (1 - sp.exp(-lam * tv))) == 0)
for lv, h_ in [(1.0, 0.5), (0.3, 4.0), (2.0, 1.0)]:
    tot = sum(math.exp(-2 * lv * (n - 1) * h_) * (1 - math.exp(-lv * h_)) ** 2 for n in range(1, 2000))
    check(f"Q13 series = tanh(lambda h/2) ({lv},{h_})", close(tot, math.tanh(lv * h_ / 2)))
    ts = rng.exponential(1 / lv, (1_000_000, 2))
    n_ = np.floor(ts / h_)
    check(f"Q13 simulation, same performance ({lv},{h_})", abs(np.mean(n_[:, 0] == n_[:, 1]) - math.tanh(lv * h_ / 2)) < 0.003)
    check(f"Q13 simulation, both in performance 2 ({lv},{h_})",
          abs(np.mean((n_ == 1).all(1)) - math.exp(-2 * lv * h_) * (1 - math.exp(-lv * h_)) ** 2) < 0.002)


# ---------------------------------------------------------------- Q14 random triangles
def area_prob(k, N=1500):
    i, j = np.meshgrid(np.arange(N), np.arange(N), indexing="ij")
    X = (i + 0.5) / N
    Y = (j + 0.5) / N
    inside = X + Y < 1
    big = np.maximum(np.maximum(X, Y), 1 - X - Y) > k
    return np.sum(inside & big) / np.sum(inside)


ang = np.sort(rng.random((2_000_000, 3)), axis=1)
P = np.exp(2j * np.pi * ang)


def angle(i, j, l):
    u_, v_ = P[:, j] - P[:, i], P[:, l] - P[:, i]
    return np.abs(np.angle(u_ / v_))


biggest = np.maximum(np.maximum(angle(0, 1, 2), angle(1, 2, 0)), angle(2, 0, 1))
for kv in (0.34, 0.4, 0.45, 0.5, 0.6, 0.8, 0.95):
    expect = 3 * (1 - kv) ** 2 if kv >= 0.5 else 3 * kv * (2 - 3 * kv)
    check(f"Q14 area computation k={kv}", abs(area_prob(kv) - expect) < 2e-3)
    check(f"Q14 Monte Carlo with actual triangles k={kv}", abs(np.mean(biggest > kv * np.pi) - expect) < 0.002)
check("Q14 formulae agree at k=1/2 and give 1 at k=1/3",
      close(3 * 0.25, 3 * 0.5 * 0.5) and close(3 / 3 * (2 - 1), 1))

print(f"\n{len(FAILS)} failure(s)")
sys.exit(1 if FAILS else 0)
