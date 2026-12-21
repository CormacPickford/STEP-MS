"""Independent checks of every answer in the 2012 STEP II mark scheme.

Run:  python3 2012/verify/verify_2012_S2.py
Each check prints PASS/FAIL; the script exits non-zero if any check fails.
"""
import itertools
import math
import sys
from fractions import Fraction as Fr

import mpmath as mp
import numpy as np
import sympy as sp

FAILS = []
rng = np.random.default_rng(2012)
mp.mp.dps = 30


def check(name, cond):
    print(("PASS  " if cond else "FAIL  ") + name)
    if not cond:
        FAILS.append(name)


x, a, b, c, q, al, be, th, mu, ph = sp.symbols("x a b c q alpha beta theta mu phi", real=True)

# ---------------------------------------------------------------- Q1
N = 101


def series(*steps):
    """coefficients of prod 1/(1-x^s) up to x^(N-1)"""
    co = [1] + [0] * (N - 1)
    for s in steps:
        for i in range(s, N):
            co[i] += co[i - s]
    return co


A = series(6, 6, 3)
B = series(6, 6, 3, 1)
check("Q1(i) coefficient of x^24 is 15", A[24] == 15)


def formula(n):
    if n % 3:
        return 0
    k = n // 6
    return (k + 1) * (k + 2) // 2


check("Q1(i) general coefficient formula for n = 0..100", all(A[n] == formula(n) for n in range(N)))
check("Q1(ii) coefficients of x^24, x^25, x^66 are 55, 55, 650", (B[24], B[25], B[66]) == (55, 55, 650))
check("Q1(ii) coefficient of x^(6n) is (n+1)(n+2)(2n+3)/6",
      all(B[6 * n] == (n + 1) * (n + 2) * (2 * n + 3) // 6 for n in range(17)))
check("Q1(ii) 5x1+4x3+3x5+2x7+1x9 = 55", sum((5 - r) * (2 * r + 1) for r in range(5)) == 55)
terms = [12 * 1, 11 * 3, 10 * 5, 9 * 7, 8 * 9, 7 * 11, 6 * 13, 5 * 15, 4 * 17, 3 * 19, 2 * 21, 1 * 23]
check("Q1(ii) the listed products for x^66 sum to 650", sum(terms) == 650)

# ---------------------------------------------------------------- Q2
p1 = a * x + b
eq = sp.Poly(sp.expand(p1.subs(x, p1.subs(x, p1)) - 3 * p1 + 2 * x), x).coeffs()
sols = sp.solve(eq, [a, b], dict=True)
check("Q2(i) solutions are a = 1 or -2 with b arbitrary",
      {s[a] for s in sols} == {1, -2} and all(b not in s for s in sols))
check("Q2(i) constant p does not work", sp.solve(sp.Poly(b - 3 * b + 2 * x, x).coeffs(), b) == [])
p2 = a * x**2 + b * x + c
eq = sp.Poly(sp.expand(2 * p2.subs(x, p2) + 3 * p2**2 - 4 * p2 - x**4), x).coeffs()
sols = sp.solve(eq, [a, b, c], dict=True)
got = {(s[a], s[b], s[c]) for s in sols}
check("Q2(ii) quadratics are -x^2+2 and x^2/2+1/2", got == {(-1, 0, 2), (sp.Rational(1, 2), 0, sp.Rational(1, 2))})
check("Q2(ii) 2a^3+3a^2-1 = (a+1)^2(2a-1)", sp.expand((a + 1) ** 2 * (2 * a - 1) - (2 * a**3 + 3 * a**2 - 1)) == 0)

# ---------------------------------------------------------------- Q3
for name, f in [("t^-3", lambda t: t**-3), ("e^-t", lambda t: mp.e**-t)]:
    lhs = mp.quad(lambda s: f(s + mp.sqrt(1 + s * s)), [0, 1, 10, 100, mp.inf])
    rhs = mp.quad(lambda t: (1 + 1 / t**2) * f(t), [1, 10, 100, mp.inf]) / 2
    check(f"Q3 identity for f(t) = {name}", abs(lhs - rhs) < mp.mpf("1e-15"))
i1 = mp.quad(lambda s: 1 / (2 * s * s + 1 + 2 * s * mp.sqrt(s * s + 1)), [0, 1, 10, 100, mp.inf])
check("Q3 first integral = 2/3", abs(i1 - mp.mpf(2) / 3) < mp.mpf("1e-15"))
i2 = mp.quad(lambda s: (1 + mp.sin(s)) ** -3, [0, mp.pi / 2])
check("Q3 second integral = 7/15", abs(i2 - mp.mpf(7) / 15) < mp.mpf("1e-20"))

# ---------------------------------------------------------------- Q4
ns = [2, 3, 5, 10, 100, 10**4, 10**6]
check("Q4(i) 1/((k+1)n^(k+1)) < 1/(k n^k)",
      all(Fr(1, (k + 1) * n ** (k + 1)) < Fr(1, k * n**k) for n in ns[:5] for k in range(1, 12)))
check("Q4(i) ln(1+1/n) < 1/n (n = 1 included)", all(mp.log1p(mp.mpf(1) / n) < mp.mpf(1) / n for n in [1] + ns))
check("Q4(ii) ln((2y+1)/(2y-1)) > 1/y for y > 1/2",
      all(mp.log((2 * y + 1) / (2 * y - 1)) > 1 / y for y in map(mp.mpf, ["0.5001", "0.6", "1", "1.5", "10", "1000"])))
check("Q4 (1+1/n)^n < e < (1+1/n)^(n+1/2)",
      all((1 + mp.mpf(1) / n) ** n < mp.e < (1 + mp.mpf(1) / n) ** (n + mp.mpf("0.5")) for n in [1] + ns))
check("Q4(iii) e/sqrt(1+1/n) < (1+1/n)^n",
      all(mp.e / mp.sqrt(1 + mp.mpf(1) / n) < (1 + mp.mpf(1) / n) ** n for n in [1] + ns))

# ---------------------------------------------------------------- Q5
g = 1 / (((x - a) ** 2 - 1) * ((x - b) ** 2 - 1))
num = (x - b) * ((x - a) ** 2 - 1) + (x - a) * ((x - b) ** 2 - 1)
dg = -2 * num / (((x - a) ** 2 - 1) ** 2 * ((x - b) ** 2 - 1) ** 2)
pt = {a: sp.Rational(1, 3), b: sp.Rational(29, 7), x: sp.Rational(11, 13)}
check("Q5(ii) formula for g'(x)", sp.simplify((sp.diff(g, x) - dg).subs(pt)) == 0)
good = sp.expand((2 * x - a - b) * (x**2 - (a + b) * x + a * b - 1))
check("Q5(ii) numerator = (2x-a-b)(x^2-(a+b)x+ab-1)", sp.expand(num - good) == 0)
printed = sp.expand((x - a) * (x - b) * (x - a + x - b) + (x - a + x - b))
check("Q5 scheme slip: the printed '+' line is not the numerator (needs '-')",
      sp.expand(printed - num) != 0 and sp.expand(printed - 2 * (x - a + x - b) - num) == 0)
for av, bv in [(0, 3), (0, 5), (-1.5, 2.2)]:
    r = math.sqrt((bv - av) ** 2 + 4)
    lo, mid, hi = (av + bv - r) / 2, (av + bv) / 2, (av + bv + r) / 2
    check(f"Q5 b>a+2 (a={av}, b={bv}): stationary points lie one in each middle branch",
          av - 1 < lo < av + 1 < mid < bv - 1 < hi < bv + 1)
check("Q5 b=a+2: stationary points a+1 +- sqrt2 only (a+1 is an asymptote)",
      sp.expand(good.subs(b, a + 2) - 2 * (x - a - 1) * ((x - a - 1) ** 2 - 2)) == 0)
gg = lambda s, av, bv: 1 / (((s - av) ** 2 - 1) * ((s - bv) ** 2 - 1))
check("Q5 signs of the branches for b>a+2",
      [np.sign(gg(s, 0, 5)) for s in (-3, 0, 2.5, 5, 8)] == [1, -1, 1, -1, 1])
check("Q5 b=a+2: g -> -infinity on both sides of x = a+1", gg(1 - 1e-4, 0, 2) < -1e6 and gg(1 + 1e-4, 0, 2) < -1e6)

# ---------------------------------------------------------------- Q6
ok = True
for _ in range(200):
    ang = np.sort(rng.uniform(0, 2 * np.pi, 4))
    P = np.c_[np.cos(ang), np.sin(ang)]
    A_, B_, C_, D_ = P
    s1, s2, s3, s4 = (np.linalg.norm(A_ - B_), np.linalg.norm(B_ - C_), np.linalg.norm(C_ - D_),
                      np.linalg.norm(D_ - A_))
    Q = 0.5 * abs(sum(P[i][0] * P[(i + 1) % 4][1] - P[(i + 1) % 4][0] * P[i][1] for i in range(4)))
    cos_ = np.dot(B_ - A_, D_ - A_) / (s1 * s4)
    s = (s1 + s2 + s3 + s4) / 2
    ok &= abs(cos_ - (s1**2 + s4**2 - s2**2 - s3**2) / (2 * (s1 * s4 + s2 * s3))) < 1e-7
    ok &= abs(math.sqrt(max(0, 1 - cos_**2)) - 2 * Q / (s1 * s4 + s2 * s3)) < 1e-6
    ok &= abs(16 * Q**2 - (4 * (s1 * s4 + s2 * s3) ** 2 - (s1**2 + s4**2 - s2**2 - s3**2) ** 2)) < 1e-7
    ok &= abs(Q**2 - (s - s1) * (s - s2) * (s - s3) * (s - s4)) < 1e-7
check("Q6 cos, sin, 16Q^2 and Brahmagupta on 200 random cyclic quadrilaterals", bool(ok))

# ---------------------------------------------------------------- Q7
ok = True
for _ in range(300):
    ang = rng.uniform(0, 2 * np.pi, 3)
    X = np.c_[np.cos(ang), np.sin(ang)]
    G = X.mean(axis=0)
    al_, be_, ga_ = X[1] @ X[2], X[2] @ X[0], X[0] @ X[1]
    dots = [(al_, be_, ga_), (be_, al_, ga_), (ga_, al_, be_)]
    tot = 0
    for i in range(3):
        d = G - X[i]
        t = -2 * (X[i] @ d) / (d @ d)
        Y = X[i] + t * d
        lam = np.linalg.norm(Y - G) / np.linalg.norm(X[i] - G)
        own, o1, o2 = dots[i]
        S = al_ + be_ + ga_
        ok &= abs(lam - (3 - S) / (3 + own - 2 * o1 - 2 * o2)) < 1e-6 * max(1, lam)
        oy = ((1 - 2 * lam) * X[i] + (1 + lam) * (X.sum(axis=0) - X[i])) / 3
        ok &= np.allclose(oy, Y, atol=1e-7)
        tot += 1 / lam
    ok &= abs(tot - 3) < 1e-6
check("Q7 OY, lambda_i and sum GX/GY = 3 on 300 random triangles", bool(ok))

# ---------------------------------------------------------------- Q8
p = (al**2 + be**2 - q**2) / (al * be)
u = [al, be]
for n in range(1, 4):
    u.append(sp.factor((u[n] ** 2 - q**2) / u[n - 1]))
check("Q8 u_{n+1} - p u_n + u_{n-1} = 0 (n = 1, 2, 3, symbolic)",
      all(sp.simplify(u[n + 1] - p * u[n] + u[n - 1]) == 0 for n in (1, 2, 3)))
ok = True
for _ in range(100):
    a_, q_ = map(float, rng.uniform(0.1, 3, 2))
    b_ = a_ + q_ + float(rng.uniform(0.01, 2))
    seq = [mp.mpf(a_), mp.mpf(b_)]
    for n in range(1, 12):
        seq.append((seq[n] ** 2 - mp.mpf(q_) ** 2) / seq[n - 1])
    ok &= all(seq[i + 1] > seq[i] > 0 for i in range(len(seq) - 1))
    ok &= (a_**2 + b_**2 - q_**2) / (a_ * b_) > 2
check("Q8 strictly increasing (and p > 2) when beta > alpha + q", bool(ok))
check("Q8 beta = alpha + q gives p = 2", sp.simplify(p.subs(be, al + q) - 2) == 0)

# ---------------------------------------------------------------- Q9
G_ = 9.81
ok, count = True, 0
while count < 2000:
    h, aa = rng.uniform(0.5, 3), rng.uniform(1, 10)
    bb, alv, uu = aa * rng.uniform(1.01, 3), rng.uniform(-0.3, 1.2), rng.uniform(3, 80)
    ya = 2 * h - aa * math.tan(alv) - G_ * aa**2 / (2 * uu**2 * math.cos(alv) ** 2)
    T = (-uu * math.sin(alv) + math.sqrt((uu * math.sin(alv)) ** 2 + 4 * G_ * h)) / G_
    if not (ya > h and uu * math.cos(alv) * T < bb):
        continue
    count += 1
    ok &= 1 / uu**2 < 2 * (h - aa * math.tan(alv)) / (G_ * aa**2 / math.cos(alv) ** 2)
    ok &= math.sqrt((uu * math.sin(alv)) ** 2 + 4 * G_ * h) < bb * G_ / (uu * math.cos(alv)) + uu * math.sin(alv)
    ok &= math.tan(alv) < h * (bb**2 - 2 * aa**2) / (aa * bb * (bb - aa))
check("Q9 all three inequalities on 2000 random successful serves (alpha of either sign)", bool(ok))

# ---------------------------------------------------------------- Q10
R1, R2, W, t = sp.symbols("R1 R2 W t", positive=True)
ok = True
for r_, a_, m_ in [(1, 0.5, 0.3), (2, 1, 0.8), (1, 0.6, 0.2), (3, 1, 1.5)]:
    phv = math.acos(a_ / r_)
    tt = m_ * r_**2 / (r_**2 - a_**2 * (1 + m_**2))
    thv = math.atan(tt)
    cp, spn = math.cos(phv), math.sin(phv)
    M = np.array([[cp + m_ * spn, -cp + m_ * spn], [spn - m_ * cp, spn + m_ * cp]])
    r1, r2 = np.linalg.solve(M, [math.sin(thv), math.cos(thv)])
    ok &= r1 > 0 and r2 > 0
    ok &= abs(m_ * (r1 + r2) - (r1 - r2) * math.tan(phv)) < 1e-12
    ok &= abs(m_ * (r1 + r2) * r_ - r_ * spn * math.sin(thv)) < 1e-12
    ok &= math.atan(m_) < phv
    wrong = abs(m_ * (r1 - r2) * r_ - r_ * spn * math.sin(thv)) > 1e-6
    ok &= wrong
check("Q10 tan(theta), both resolutions, moments about M and O(with R1+R2), lambda < phi", bool(ok))
tanth = ((R1 - R2) * sp.cos(ph) + mu * (R1 + R2) * sp.sin(ph)) / ((R1 + R2) * sp.sin(ph) - mu * (R1 - R2) * sp.cos(ph))
sub = tanth.subs(R2, R1 * (sp.tan(ph) - mu) / (sp.tan(ph) + mu))
target = mu / (sp.sin(ph) ** 2 - mu**2 * sp.cos(ph) ** 2)
check("Q10 eliminating R1, R2 gives mu/(sin^2 phi - mu^2 cos^2 phi)",
      all(abs(float((sub - target).subs({R1: 1, mu: m_, ph: f_}))) < 1e-12 for m_, f_ in [(0.3, 1.0), (0.7, 1.2)]))

# ---------------------------------------------------------------- Q11
ok = True
for NN in range(1, 9):
    k = Fr(NN * (NN + 1), 2)
    V, M_, n, lost = Fr(0), k, 0, Fr(0)          # m = u = 1
    while True:
        i = n + 1
        vp = Fr(1, i)
        if vp <= V:
            break
        newV = (M_ * V + i * vp) / (M_ + i)
        lost += Fr(1, 2) * M_ * V**2 + Fr(1, 2) * i * vp**2 - Fr(1, 2) * (M_ + i) * newV**2
        V, M_, n = newV, M_ + i, i
        ok &= V == Fr(2 * n) / (2 * k + n * (n + 1))
    ok &= n == NN
    ok &= lost == Fr(1, 2) * sum(Fr(1, j) for j in range(2, NN + 2))
check("Q11 V_n, number of collisions = N and KE lost, exact, N = 1..8", bool(ok))

# ---------------------------------------------------------------- Q12
def lighting(pv):
    """exact enumeration over hall state, hall press, kitchen states, kitchen press"""
    on = both = Fr(0)
    for allon, ph_ in ((True, pv), (False, 1 - pv)):
        for hp in range(4):
            for ks in itertools.product((0, 1), repeat=4):
                for kp in range(4):
                    w = ph_ * Fr(1, 4) * Fr(1, 16) * Fr(1, 4)
                    hall = allon ^ (hp == 0)
                    kit = ks[0] ^ (kp == 0)
                    if hall and kit:
                        on += w
                        if hp == 0:
                            both += w
    return on, both / on


ok = all(lighting(Fr(i, 10)) == (Fr(10 + 2 * i, 80), Fr(10 - i, 10 + 2 * i)) for i in range(0, 11))
check("Q12(i) P(on) = (1+2p)/8 and conditional (1-p)/(1+2p), exact enumeration", ok)


def mode3(pv):
    p1_ = (1 - pv) / (1 + 2 * pv)
    probs = [math.comb(7, r) * p1_**r * (1 - p1_) ** (7 - r) for r in range(8)]
    m = max(probs)
    return [r for r in range(8) if probs[r] == m] == [3]


ok = all(mode3(Fr(i, 2800)) == (Fr(1, 4) < Fr(i, 2800) < Fr(5, 14)) for i in range(1, 2800))
check("Q12(ii) mode is uniquely 3 exactly when 1/4 < p < 5/14", ok)

# ---------------------------------------------------------------- Q13
for k in (mp.mpf("0.3"), mp.mpf(1), mp.mpf(4)):
    f = lambda y: 2 * mp.pi * y * k * mp.e ** (-mp.pi * k * y * y)
    m0 = mp.quad(f, [0, 1, 3, mp.inf])
    m1 = mp.quad(lambda y: y * f(y), [0, 1, 3, mp.inf])
    m2 = mp.quad(lambda y: y * y * f(y), [0, 1, 3, mp.inf])
    check(f"Q13 pdf, E(Y) = 1/(2 sqrt k), Var = (4-pi)/(4 pi k), k = {k}",
          abs(m0 - 1) < 1e-20 and abs(m1 - 1 / (2 * mp.sqrt(k))) < 1e-20
          and abs(m2 - m1**2 - (4 - mp.pi) / (4 * mp.pi * k)) < 1e-20 and abs(m2 - 1 / (k * mp.pi)) < 1e-20)

print()
print("All checks passed." if not FAILS else f"{len(FAILS)} FAILED: {FAILS}")
sys.exit(1 if FAILS else 0)
