"""Independent checks of every numerical/algebraic answer in the 1995 STEP II mark scheme.

Run:  python3 1995/verify/verify_1995_S2.py
Each check prints PASS/FAIL; the script exits non-zero if any check fails.
"""
import itertools
import math
import random
import sys
from fractions import Fraction as Fr

import mpmath as mp
import numpy as np
import sympy as sp
from scipy import integrate, optimize

FAILS = []
random.seed(1995)
rng = np.random.default_rng(1995)
mp.mp.dps = 50


def check(name, cond):
    print(("PASS  " if cond else "FAIL  ") + name)
    if not cond:
        FAILS.append(name)


x, t, k, lam = sp.symbols("x t k lambda")

# ---------------------------------------------------------------- Q1 alternating sums
ok = True
for n in range(1, 9):
    f = sum(x**i for i in range(n + 1))
    closed = (1 - (n + 1) * x**n + n * x ** (n + 1)) / (1 - x) ** 2
    ok &= sp.cancel(sp.diff(f, x) - closed) == 0
check("Q1 derivative of the geometric series", ok)
check("Q1(ii) -n/2 (even), (n+1)/2 (odd), n <= 200",
      all(sum((-1) ** (i - 1) * i for i in range(1, n + 1)) == (-Fr(n, 2) if n % 2 == 0 else Fr(n + 1, 2))
          for n in range(1, 201)))
check("Q1(iii) A = B = 1/2, n <= 200",
      all(sum((-1) ** (i - 1) * i * i for i in range(1, n + 1)) == (-1) ** (n - 1) * (Fr(n * n, 2) + Fr(n, 2))
          for n in range(1, 201)))

# ---------------------------------------------------------------- Q2 fence posts
ok_r = ok_s = ok_c = ok_rec = True
prev = None
rs = {}
for n in range(1, 13):
    rows = [c for c in itertools.product(range(3), repeat=n) if all(a != b for a, b in zip(c, c[1:]))]
    r = sum(1 for c in rows if c[0] == 0 and c[-1] == 0)
    s = sum(1 for c in rows if c[0] == 0 and c[-1] != 0)
    rs[n] = (r, s)
    ok_r &= r == Fr(2 ** (n - 1) + 2 * (-1) ** (n - 1), 3)
    ok_s &= r + s == 2 ** (n - 1)
    if n >= 3:
        ok_c &= sum(1 for c in rows if c[0] != c[-1]) == 2**n + 2 * (-1) ** n
check("Q2 r_n formula (enumeration, n <= 12)", ok_r)
check("Q2 r_n + s_n = 2^(n-1)", ok_s)
check("Q2 r_(n+1) = s_n", all(rs[n + 1][0] == rs[n][1] for n in range(1, 12)))
check("Q2 circle count 2^n + 2(-1)^n", ok_c)

# ---------------------------------------------------------------- Q3 the cycle tour
perms = list(itertools.permutations([5, 4, 3, 2, 1]))   # points of A,B,C,D,E in one stage
# state: (scores, how often C has each score, B's points in stage 5)
states = {((0,) * 5, (0,) * 5, 0)}
for stage in range(1, 6):
    allowed = [p for p in perms if (stage != 4 or p[4] == 3) and (stage != 5 or p[4] == 5)]
    new = set()
    for scores, cnt, b5 in states:
        for p in allowed:
            sc = tuple(a + b for a, b in zip(scores, p))
            c = list(cnt)
            c[p[2] - 1] += 1
            new.add((sc, tuple(c), p[1] if stage == 5 else 0))
    states = new
sols = [(sc, b5) for sc, c, b5 in states if sc[0] == 24 and sc[0] > sc[1] > sc[2] > sc[3] > sc[4] and max(c) == 4]
check("Q3 solutions exist", len(sols) > 0)
check("Q3 totals are always (24,15,13,12,11)", {s for s, _ in sols} == {(24, 15, 13, 12, 11)})
check("Q3 Barthes is always last in stage 5", {b for _, b in sols} == {1})
# totals also forced without Camus' consistency
forced = [(b, c, d) for b in range(12, 24) for c in range(12, b) for d in range(12, c) if b + c + d == 40]
check("Q3 totals forced by ordering alone", forced == [(15, 13, 12)])

# ---------------------------------------------------------------- Q4 Wallis integrals
mp.mp.dps = 30
u = [mp.quad(lambda s: mp.sin(s) ** n, [0, mp.pi / 2]) for n in range(62)]
check("Q4 n u_n = (n-1) u_(n-2)", all(abs(n * u[n] - (n - 1) * u[n - 2]) < 1e-20 for n in range(2, 62)))
check("Q4 n u_n u_(n-1) = pi/2", all(abs(n * u[n] * u[n - 1] - mp.pi / 2) < 1e-20 for n in range(1, 62)))
check("Q4 bounds n/(n+1) pi/2 < n u_n^2 < pi/2 < n u_(n-1)^2",
      all(n / mp.mpf(n + 1) * mp.pi / 2 < n * u[n] ** 2 < mp.pi / 2 < n * u[n - 1] ** 2 for n in range(1, 61)))
big = 10**6
ubig = mp.sqrt(mp.pi) / 2 * mp.gammaprod([mp.mpf(big + 1) / 2], [mp.mpf(big) / 2 + 1])
check("Q4 limit n u_n^2 -> pi/2", abs(big * ubig**2 - mp.pi / 2) < 1e-5)

# ---------------------------------------------------------------- Q5 swimming pool
th = sp.symbols("theta")
T = th / k + 2 * sp.cos(th / 2)
check("Q5 T' = 1/k - sin(theta/2)", sp.simplify(sp.diff(T, th) - (1 / k - sp.sin(th / 2))) == 0)
check("Q5 T'' = -cos(theta/2)/2", sp.simplify(sp.diff(T, th, 2) + sp.cos(th / 2) / 2) == 0)
ang = rng.uniform(0, math.pi, 50)
check("Q5 chord XB = 2cos(theta/2)",
      all(abs(math.hypot(math.cos(a) * -1 - 1, math.sin(a)) - 2 * math.cos(a / 2)) < 1e-12 for a in ang))
ok = True
grid = np.linspace(0, math.pi, 20001)
for kk in list(rng.uniform(0.1, 8, 200)) + [1.0, math.pi / 2]:
    vals = grid / kk + 2 * np.cos(grid / 2)
    best = min(2, math.pi / kk)
    ok &= abs(vals.min() - best) < 1e-9 and (vals[1:-1] > best).all()
    if abs(kk - math.pi / 2) > 1e-9:
        ok &= (vals.argmin() == 0) == (kk < math.pi / 2)
check("Q5 minimum at an end; swim iff k < pi/2; interior never best", ok)

# ---------------------------------------------------------------- Q6 seventh roots
mp.mp.dps = 50
al = mp.expj(2 * mp.pi / 7)
beta = al + al**2 + al**4
check("Q6 alpha^7 = 1 and alpha^6 != 1", abs(al**7 - 1) < 1e-45 and abs(al**6 - 1) > 0.5)
check("Q6 beta^2 + beta + 2 = 0", abs(beta**2 + beta + 2) < 1e-45)
check("Q6 other root alpha^3+alpha^5+alpha^6", abs(mp.conj(beta) - (al**3 + al**5 + al**6)) < 1e-45)
check("Q6 cosine sum -1/2", abs(sum(mp.cos(m * mp.pi / 7) for m in (2, 4, 8)) + mp.mpf(1) / 2) < 1e-45)
check("Q6 sine sum +sqrt(7)/2", abs(sum(mp.sin(m * mp.pi / 7) for m in (2, 4, 8)) - mp.sqrt(7) / 2) < 1e-45)

# ---------------------------------------------------------------- Q7 inradius, Heron, sphere
a, b, c = sp.symbols("a b c", positive=True)
lhs = 4 * b**2 * c**2 - (b**2 + c**2 - a**2) ** 2
check("Q7 factorisation", sp.expand(lhs - (a**2 - (b - c) ** 2) * ((b + c) ** 2 - a**2)) == 0)
check("Q7 four linear factors", sp.expand(lhs - (a - b + c) * (a + b - c) * (b + c - a) * (a + b + c)) == 0)
ok_rs = ok_h = ok_s = True
for _ in range(200):
    P = rng.uniform(-5, 5, (3, 2))
    A_, B_, C_ = P
    la, lb, lc = np.linalg.norm(B_ - C_), np.linalg.norm(C_ - A_), np.linalg.norm(A_ - B_)
    area = abs((B_ - A_)[0] * (C_ - A_)[1] - (B_ - A_)[1] * (C_ - A_)[0]) / 2
    if area < 0.5:
        continue
    s = (la + lb + lc) / 2
    I = (la * A_ + lb * B_ + lc * C_) / (2 * s)

    def dist(Q, U, V):
        d = V - U
        return abs(d[0] * (Q - U)[1] - d[1] * (Q - U)[0]) / np.linalg.norm(d)

    r = dist(I, B_, C_)
    ok_rs &= abs(area - r * s) < 1e-9
    ok_s &= abs(area - math.sqrt(s * (s - la) * (s - lb) * (s - lc))) < 1e-9
    R = r + rng.uniform(0.1, 3)
    h = math.sqrt(R**2 - (s - la) * (s - lb) * (s - lc) / s)
    for U, V in ((A_, B_), (B_, C_), (C_, A_)):
        ok_h &= abs(math.hypot(dist(I, U, V), h) - R) < 1e-9
check("Q7 area = r s", ok_rs)
check("Q7 Heron", ok_s)
check("Q7 sphere of radius R at height h touches all three edges", ok_h)

# ---------------------------------------------------------------- Q8 bacteria
K, al_ = sp.symbols("K alpha", positive=True)
xs = K + K * (1 - sp.exp(-2 * K * t)) / (1 + sp.exp(-2 * K * t))
check("Q8 solution satisfies ODE and x(0)=K",
      sp.simplify(sp.diff(xs, t) - (2 * K - xs) * xs) == 0 and xs.subs(t, 0) == K)
check("Q8 limit 2K", sp.limit(xs, t, sp.oo) == 2 * K)
L = K**2 - al_**2
xh = 2 * al_ / (1 + sp.exp(-2 * al_ * t)) + K - al_
check("Q8 harvested solution satisfies ODE and x(0)=K",
      sp.simplify(sp.diff(xh, t) - ((2 * K - xh) * xh - L)) == 0 and sp.simplify(xh.subs(t, 0) - K) == 0)
check("Q8 limit K + alpha", sp.limit(xh, t, sp.oo) == K + al_)
sol = integrate.solve_ivp(lambda _, v: (2 * 3 - v) * v - 5, (0, 10), [3.0], rtol=1e-10, atol=1e-12)
check("Q8 numerical harvested limit (K=3, L=5 -> 5)", abs(sol.y[0, -1] - 5) < 1e-7)

# ---------------------------------------------------------------- Q9 rod on bars
l, d, alp, mu = sp.symbols("l d alpha mu", positive=True)
N1, N2, W = sp.symbols("N1 N2 W")
# rod axis = x, normal = y; X at 0, Y at l-d, Z at l
eqs = [N1 - N2 - W * sp.cos(alp), N1 * (l - d) - N2 * l]
s9 = sp.solve(eqs, [N1, N2])
check("Q9 N1 = W cos(a) l/d, N2 = W cos(a)(l-d)/d",
      sp.simplify(s9[N1] - W * sp.cos(alp) * l / d) == 0 and sp.simplify(s9[N2] - W * sp.cos(alp) * (l - d) / d) == 0)
mumin = d * sp.tan(alp) / (2 * l - d)
check("Q9 mu (N1+N2) = W sin(a) at mu_min", sp.simplify(mumin * (s9[N1] + s9[N2]) - W * sp.sin(alp)) == 0)
check("Q9 l=2d gives tan(a)/3", sp.simplify(mumin.subs(l, 2 * d) - sp.tan(alp) / 3) == 0)

# ---------------------------------------------------------------- Q10 three spheres
m1, m2, m3, e, uu, vv = sp.symbols("m1 m2 m3 e u v")


def collide(ma, va, mb, vb, e_):
    V = (ma * va + mb * vb) / (ma + mb)
    return V - mb * e_ * (va - vb) / (ma + mb), V + ma * e_ * (va - vb) / (ma + mb)


M1 = m2 * (m2 + m3) / (e * m2 - (1 + e + e**2) * m3)
for v0, label in ((0, "first part: sphere 2 ends with u"), (vv, "moving case: sphere 2 ends with u")):
    w1, w2 = collide(M1, uu, m2, v0, e)
    V2, V3 = collide(m2, w2, m3, v0, e)
    check("Q10 " + label, sp.simplify(V2 - uu) == 0)

# ---------------------------------------------------------------- Q11 drag
g, uq, dq = sp.symbols("g u d", positive=True)
kk = sp.symbols("k", positive=True)
yA = -(g * t / kk - g / kk**2 * (1 - sp.exp(-kk * t)))
yB = dq + (uq + g / kk) * (1 - sp.exp(-kk * t)) / kk - g * t / kk
check("Q11 particle A: y'' = -g - k y', at rest at 0",
      sp.simplify(sp.diff(yA, t, 2) + g + kk * sp.diff(yA, t)) == 0 and yA.subs(t, 0) == 0
      and sp.diff(yA, t).subs(t, 0) == 0)
check("Q11 particle B: y'' = -g - k y', starts at d with speed u",
      sp.simplify(sp.diff(yB, t, 2) + g + kk * sp.diff(yB, t)) == 0 and sp.simplify(yB.subs(t, 0) - dq) == 0
      and sp.simplify(sp.diff(yB, t).subs(t, 0) - uq) == 0)
check("Q11 separation d + u(1-e^-kt)/k", sp.simplify(yB - yA - (dq + uq * (1 - sp.exp(-kk * t)) / kk)) == 0)
check("Q11 limit d + u/k", sp.simplify(sp.limit(yB - yA, t, sp.oo) - (dq + uq / kk)) == 0)

# ---------------------------------------------------------------- Q12 duels
p, r = sp.symbols("p r")
P = sp.symbols("P")
check("Q12 two-player formula", sp.simplify(sp.solve(P - p - (1 - p) * (1 - r) * P, P)[0] - p / (p + r - p * r)) == 0)
acc = {"A": Fr(2, 5), "B": Fr(3, 5), "C": Fr(1)}


def game(first_target):
    """Exact P(A wins) by value iteration on (alive set, turn)."""
    order = "ABC"

    def nxt(alive, who):
        i = order.index(who)
        for j in (1, 2, 3):
            if order[(i + j) % 3] in alive:
                return order[(i + j) % 3]

    val = {}
    states = [(al, w) for al in ("ABC", "AB", "AC", "BC") for w in al]
    for st in states:
        val[st] = 0.0

    def V(alive, who):
        if alive == "A":
            return 1.0
        if "A" not in alive:
            return 0.0
        return val[(alive, who)]

    def step(alive, who, target):
        miss = V(alive, nxt(alive, who))
        if target is None:
            return miss
        rest = "".join(ch for ch in alive if ch != target)
        h = float(acc[who])
        return h * V(rest, nxt(rest, who) if len(rest) > 1 else who) + (1 - h) * miss

    def target_of(alive, who):
        others = [ch for ch in alive if ch != who]
        if len(others) == 1:
            return others[0]
        return {"B": "C", "C": "B", "A": None}[who]

    for _ in range(400):
        for alive, who in states:
            val[(alive, who)] = step(alive, who, target_of(alive, who))
    return step("ABC", "A", first_target)


check("Q12 aim at C: 878/2375", abs(game("C") - 878 / 2375) < 1e-12)
check("Q12 aim at B: 678/2375", abs(game("B") - 678 / 2375) < 1e-12)
check("Q12 miss deliberately: 226/475", abs(game(None) - 226 / 475) < 1e-12)
check("Q12 conditional values 4/19, 0, 226/475",
      Fr(2, 5) * Fr(4, 19) + Fr(3, 5) * Fr(226, 475) == Fr(878, 2375)
      and 1 - Fr(3, 5) / (1 - Fr(2, 5) * Fr(3, 5)) == Fr(4, 19))


def sim():
    alive, i = ["A", "B", "C"], 0
    first = True
    while True:
        who = "ABC"[i % 3]
        i += 1
        if who not in alive:
            continue
        others = [o for o in alive if o != who]
        if len(others) == 1:
            tgt = others[0]
        elif who == "A":
            tgt = None
        else:
            tgt = "C" if who == "B" else "B"
        if tgt and random.random() < float(acc[who]):
            alive.remove(tgt)
        if len(alive) == 1:
            return alive[0] == "A"


nsim = 200000
check("Q12 simulation of the advised plan", abs(sum(sim() for _ in range(nsim)) / nsim - 226 / 475) < 0.005)

# ---------------------------------------------------------------- Q13 overbooking
A_, B_, lm = sp.symbols("A B lambda", positive=True)
N = sp.symbols("N")


def pr(rr, l_):
    return sp.exp(-l_) * l_**rr / sp.factorial(rr)


def uk(kk_):
    return A_ * (N + kk_) - B_ * sum((kk_ - rr) * pr(rr, lm) for rr in range(kk_ + 1))


want = [A_ * N, A_ * (N + 1) - B_ * sp.exp(-lm), A_ * (N + 2) - B_ * sp.exp(-lm) * (2 + lm),
        A_ * (N + 3) - B_ * sp.exp(-lm) * (3 + 2 * lm + lm**2 / 2)]
check("Q13 u_0..u_3", all(sp.simplify(uk(i) - want[i]) == 0 for i in range(4)))
check("Q13 v_k = A - B P(R<=k), k <= 8",
      all(sp.simplify(uk(i + 1) - uk(i) - (A_ - B_ * sum(pr(rr, lm) for rr in range(i + 1)))) == 0 for i in range(9)))
check("Q13 v_k - v_(k+1) = B p_(k+1)",
      all(sp.simplify((uk(i + 1) - uk(i)) - (uk(i + 2) - uk(i + 1)) - B_ * pr(i + 1, lm)) == 0 for i in range(6)))
ok = True
for _ in range(500):
    Av = random.uniform(1, 100)
    Bv = Av * random.uniform(1.001, 8)
    l_ = random.uniform(0.01, 20)
    pmf = [math.exp(-l_)]
    for rr in range(1, 200):
        pmf.append(pmf[-1] * l_ / rr)
    prof = [Av * kk_ - Bv * sum((kk_ - rr) * pmf[rr] for rr in range(kk_)) for kk_ in range(150)]
    cum = 0
    for kk_ in range(150):
        cum += pmf[kk_]
        if cum >= Av / Bv:
            break
    ok &= abs(prof[kk_] - max(prof)) < 1e-9
check("Q13 optimal k is least k with P(R<=k) >= A/B (brute force)", ok)

# ---------------------------------------------------------------- Q14 hypothesis
mp.mp.dps = 30
phi = lambda z: mp.exp(-z**2 / 2) / mp.sqrt(2 * mp.pi)
check("Q14 A = 1/sqrt(2 pi)", abs(mp.quad(lambda z: z**2 * phi(z), [-mp.inf, 0, mp.inf]) - 1) < 1e-20)
check("Q14 Var = 3", abs(mp.quad(lambda z: z**4 * phi(z), [-mp.inf, 0, mp.inf]) - 3) < 1e-20)
a0 = mp.mpf("87.3")
tail = 2 * (a0 * phi(a0) + mp.erfc(a0 / mp.sqrt(2)) / 2)
check("Q14 P(|X|>=87.3) is about 1e-1653", -1655 < mp.log10(tail) < -1650)
z = mp.mpf("0.23") / mp.sqrt(mp.mpf(3) / 1000)
check("Q14 z = 4.2, two-sided p about 3e-5", abs(z - 4.2) < 0.01 and 2e-5 < mp.erfc(z / mp.sqrt(2)) < 3.5e-5)
check("Q14 Chebyshev bound 0.057", abs(float(mp.mpf("0.003") / mp.mpf("0.23") ** 2) - 0.057) < 0.001)
# means of 1000 draws from x^2 phi(x): |X| is chi with 3 degrees of freedom, sign symmetric
means = []
for _ in range(100):
    mag = np.sqrt(rng.chisquare(3, (200, 1000)))
    means.extend((mag * rng.choice([-1, 1], (200, 1000))).mean(axis=1))
means = np.array(means)
check("Q14 simulated sd of the mean is 0.0548", abs(means.std() - math.sqrt(0.003)) < 0.001)

print(f"\n{len(FAILS)} failure(s)")
sys.exit(1 if FAILS else 0)
