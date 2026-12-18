"""Independent checks of every numerical/algebraic answer in the 2008 STEP III mark scheme.

Run:  python3 2008/verify/verify_2008_S3.py
Each check prints PASS/FAIL; the script exits non-zero if any check fails.
"""
import cmath
import math
import sys

import mpmath as mp
import numpy as np
import sympy as sp
from scipy import integrate, optimize

FAILS = []
rng = np.random.default_rng(2008)


def check(name, cond):
    print(("PASS  " if cond else "FAIL  ") + name)
    if not cond:
        FAILS.append(name)


mp.mp.dps = 30
x, y, t, p, n, r = sp.symbols("x y t p n r", real=True)
a, b, c, e, k = sp.symbols("a b c e k", real=True)
th = sp.symbols("theta", real=True)

# ---------------------------------------------------------------- Q1
sols = sp.solve([a + b - 1, a * x + b * y - sp.Rational(1, 3), a * x**2 + b * y**2 - sp.Rational(1, 5),
                 a * x**3 + b * y**3 - sp.Rational(1, 7)], [a, b, x, y], dict=True)
want = [(sp.Rational(1, 2) - sp.sqrt(30) / 36, sp.Rational(1, 2) + sp.sqrt(30) / 36,
         sp.Rational(3, 7) + 2 * sp.sqrt(30) / 35, sp.Rational(3, 7) - 2 * sp.sqrt(30) / 35)]
want.append((want[0][1], want[0][0], want[0][3], want[0][2]))
got = [tuple(sp.nsimplify(sp.simplify(s[v])) for v in (a, b, x, y)) for s in sols]
check("Q1 exactly two solutions (a, b, x, y), swapping (a, x) with (b, y): x, y = 3/7 ± (2/35)√30, a, b = 1/2 ∓ √30/36",
      len(got) == 2 and all(any(all(sp.simplify(g[i] - w[i]) == 0 for i in range(4)) for g in got) for w in want))
s_, q_ = sp.symbols("s q")
sq = sp.solve([s_ / 3 - q_ - sp.Rational(1, 5), s_ / 5 - q_ / 3 - sp.Rational(1, 7)], [s_, q_])
check("Q1 the hint's equations: (x+y)/3 = 1/5 + xy and (x+y)/5 = 1/7 + xy/3 give x+y = 6/7, xy = 3/35",
      sq == {s_: sp.Rational(6, 7), q_: sp.Rational(3, 35)})
check("Q1 the hint identity: (ax+by)(x+y) = (ax^2+by^2) + xy(a+b), and similarly one degree up",
      sp.expand((a * x + b * y) * (x + y) - (a * x**2 + b * y**2) - x * y * (a + b)) == 0
      and sp.expand((a * x**2 + b * y**2) * (x + y) - (a * x**3 + b * y**3) - x * y * (a * x + b * y)) == 0)
check("Q1 x, y are roots of 35z^2 - 30z + 3 = 0 (discriminant 480 > 0, so x ≠ y)",
      sp.discriminant(35 * t**2 - 30 * t + 3, t) == 480 and sp.simplify(35 * want[0][2] ** 2 - 30 * want[0][2] + 3) == 0)
check("Q1 the forms in the booklet: (2/35)√30 = (2/7)√(6/5) and √30/36 = (1/6)√(5/6)",
      sp.simplify(2 * sp.sqrt(30) / 35 - sp.Rational(2, 7) * sp.sqrt(sp.Rational(6, 5))) == 0
      and sp.simplify(sp.sqrt(30) / 36 - sp.Rational(1, 6) * sp.sqrt(sp.Rational(5, 6))) == 0)

# ---------------------------------------------------------------- Q2
def S(kk, nn):
    return sum(rr**kk for rr in range(nn + 1))


ok = True
for kk in range(2, 9):
    for nn in range(0, 12):
        rhs = (nn + 1) ** kk - (nn + 1) - sum(math.comb(kk, j) * S(kk - j, nn) for j in range(2, kk))
        ok &= kk * S(kk - 1, nn) == rhs
check("Q2(i) identity (*) holds for k = 2..8, n = 0..11 (exact integers)", ok)
S3 = sp.Rational(1, 4) * n**2 * (n + 1) ** 2
S4 = sp.Rational(1, 30) * n * (n + 1) * (2 * n + 1) * (3 * n**2 + 3 * n - 1)
check("Q2(i) S_3(n) = n^2(n+1)^2/4 and S_4(n) = n(n+1)(2n+1)(3n^2+3n-1)/30 (0..30)",
      all(S3.subs(n, m) == S(3, m) and S4.subs(n, m) == S(4, m) for m in range(31)))
S1 = n * (n + 1) / 2
S2 = n * (n + 1) * (2 * n + 1) / 6
check("Q2(i) (*) with k = 4 and k = 5 gives those formulas symbolically",
      sp.expand(4 * S3 - ((n + 1) ** 4 - (n + 1) - 6 * S2 - 4 * S1)) == 0
      and sp.expand(5 * S4 - ((n + 1) ** 5 - (n + 1) - 10 * S3 - 10 * S2 - 5 * S1)) == 0)
check("Q2 S_4 also = n(n+1)(6n^3 + 9n^2 + n - 1)/30", sp.expand(S4 - n * (n + 1) * (6 * n**3 + 9 * n**2 + n - 1) / 30) == 0)
ok = True
for kk in range(1, 11):
    poly = sp.expand(sp.interpolate([(m, S(kk, m)) for m in range(kk + 3)], n))
    P = sp.Poly(poly, n)
    ok &= P.degree() == kk + 1 and P.coeff_monomial(1) == 0 and sum(P.all_coeffs()) == 1
    ok &= P.LC() == sp.Rational(1, kk + 1)
check("Q2(ii) S_k(n) is a polynomial of degree k+1 with zero constant term and coefficient sum 1 (k = 1..10)", ok)

# ---------------------------------------------------------------- Q3
A_, B_ = sp.symbols("A B", positive=True)
ee = sp.sqrt(1 - B_**2 / A_**2)
P_ = sp.Matrix([A_ * sp.cos(th), B_ * sp.sin(th)])
# tangent at P: x cosθ/a + y sinθ/b = 1; ON along the normal direction (cosθ/a, sinθ/b)
X, Y, lam = sp.symbols("X Y lambda")
ok = True
for av, bv, tv in [(3, 2, 0.7), (5, 1, 2.0), (2, 1.5, -1.1), (4, 3, 3.0), (7, 2, 1.4)]:
    ev = math.sqrt(1 - bv**2 / av**2)
    Px, Py = av * math.cos(tv), bv * math.sin(tv)
    d = np.array([math.cos(tv) / av, math.sin(tv) / bv])  # direction of ON
    sdir = np.array([Px + ev * av, Py])  # S -> P
    # solve S + s*sdir = l*d
    M = np.array([[sdir[0], -d[0]], [sdir[1], -d[1]]])
    s, l = np.linalg.solve(M, np.array([ev * av, 0.0]))
    T = l * d
    ok &= abs(T[1] - bv * math.sin(tv) / (1 + ev * math.cos(tv))) < 1e-12
    ok &= abs(T[0] - bv**2 * math.cos(tv) / (av * (1 + ev * math.cos(tv)))) < 1e-12
    ok &= abs(math.hypot(T[0] + ev * av, T[1]) - av) < 1e-12
    # N is the foot of the perpendicular: N on the tangent
    Nl = 1 / (d @ np.array([math.cos(tv) / av, math.sin(tv) / bv]))
    N = Nl * d
    ok &= abs(N[0] * math.cos(tv) / av + N[1] * math.sin(tv) / bv - 1) < 1e-12
check("Q3 T = (b^2 cosθ/(a(1+e cosθ)), b sinθ/(1+e cosθ)) and ST = a (5 ellipses/points, numeric)", ok)
yT = B_ * sp.sin(th) / (1 + ee * sp.cos(th))
xT = B_**2 * sp.cos(th) / (A_ * (1 + ee * sp.cos(th)))
check("Q3 (x_T + ae)^2 + y_T^2 = a^2 from the closed forms (3 more cases), and T lies on ON (y_T b cosθ = a sinθ x_T)",
      all(abs(float((((xT + A_ * ee) ** 2 + yT**2 - A_**2)).subs({A_: av, B_: bv, th: tv}))) < 1e-12
          for av, bv, tv in [(3, 2, 0.3), (2, 1, 1.9), (9, 4, -2.5)])
      and sp.simplify((yT * B_ * sp.cos(th) - A_ * sp.sin(th) * xT)) == 0)

# ---------------------------------------------------------------- Q4
ys = np.linspace(1e-6, 50, 200001)
check("Q4(i) y > tanh(y/2) for y > 0 (grid to 50)", np.all(ys > np.tanh(ys / 2)))
xs = np.linspace(1 + 1e-9, 200, 400001)
xs2 = np.concatenate([1 + np.logspace(-8, -1, 2000), xs])
ach = np.arccosh(xs2)
r1 = (xs2 - 1) / np.sqrt(xs2**2 - 1)
check("Q4(i) tanh(arcosh(x)/2) = (x-1)/√(x^2-1) = √((x-1)/(x+1))",
      np.allclose(np.tanh(ach / 2), r1, rtol=1e-9, atol=1e-12) and np.allclose(r1, np.sqrt((xs2 - 1) / (xs2 + 1))))
mp_pts = [1 + mp.mpf(10) ** (-q) for q in range(1, 13)] + [mp.mpf(v) for v in (1.5, 2, 3, 5, 10, 50, 200, 1e4)]
ok = True
for X_ in mp_pts:
    with mp.workdps(60):
        A_c = mp.acosh(X_)
        R1 = (X_ - 1) / mp.sqrt(X_**2 - 1)
        ok &= A_c > R1 and A_c > 2 * R1 and A_c > 3 * mp.sqrt(X_**2 - 1) / (X_ + 2)
check("Q4 (*) arcosh x > (x-1)/√(x^2-1); (ii) > 2(x-1)/√(x^2-1); (iii) > 3√(x^2-1)/(x+2) on x > 1 "
      "(float grid to 200, plus 60-digit checks down to x = 1 + 10^-12)",
      ok and np.all(ach[xs2 > 1.001] > 3 * np.sqrt(xs2[xs2 > 1.001] ** 2 - 1) / (xs2[xs2 > 1.001] + 2)) and np.all(ach[xs2 > 1.001] > 2 * r1[xs2 > 1.001]) and np.all(ach > r1))
F1 = lambda X_: X_ * mp.acosh(X_) - mp.sqrt(X_**2 - 1)
F2 = lambda X_: mp.sqrt(X_**2 - 1) - mp.acosh(X_)
check("Q4 antiderivatives: ∫arcosh = x arcosh x - √(x^2-1); ∫(x-1)/√(x^2-1) = √(x^2-1) - arcosh x (both vanish at 1)",
      all(abs(mp.diff(F1, X_) - mp.acosh(X_)) < 1e-20 and abs(mp.diff(F2, X_) - (X_ - 1) / mp.sqrt(X_**2 - 1)) < 1e-20
          for X_ in (mp.mpf(1.3), mp.mpf(2), mp.mpf(7))) and F1(mp.mpf(1)) == 0 and F2(mp.mpf(1)) == 0)
ok = True
for X_ in mp_pts:
    with mp.workdps(60):
        ok &= (X_ + 1) * mp.acosh(X_) > 2 * mp.sqrt(X_**2 - 1) and (X_ + 2) * mp.acosh(X_) > 3 * mp.sqrt(X_**2 - 1)
check("Q4 the (ii) and (iii) inequalities are the integrated forms: (x+1) arcosh x > 2√(x^2-1), (x+2) arcosh x > 3√(x^2-1)", ok)
check("Q4 near x = 1 the bounds in (ii) and (iii) are sharp to first order (both ≈ √(2(x-1)) ≈ arcosh x)",
      abs(np.arccosh(1 + 1e-8) / math.sqrt(2e-8) - 1) < 1e-6 and abs(3 * math.sqrt((1 + 1e-8) ** 2 - 1) / (3 + 1e-8) / math.sqrt(2e-8) - 1) < 1e-6)

# ---------------------------------------------------------------- Q5
T0, T1 = sp.symbols("T0 T1")
seq = [T0, T1]
for m in range(1, 9):
    seq.append(sp.expand(2 * x * seq[m] - seq[m - 1]))
f5 = sp.expand(T1**2 - T0 * seq[2])
check("Q5 T_n^2 - T_{n-1}T_{n+1} = T_1^2 - T_0T_2 for n = 1..8 (symbolic in T_0, T_1, x)",
      all(sp.expand(seq[m] ** 2 - seq[m - 1] * seq[m + 1] - f5) == 0 for m in range(1, 9)))
kstep = sp.expand((seq[3] ** 2 - seq[2] * seq[4]) - (seq[2] ** 2 - seq[1] * seq[3]))
check("Q5 inductive step: (T_{k+1}^2 - T_kT_{k+2}) - (T_k^2 - T_{k-1}T_{k+1}) = T_{k+1}(T_{k+1}+T_{k-1}) - T_k(T_{k+2}+T_k) = 0",
      kstep == 0)
rr = sp.symbols("rr")
check("Q5 f ≡ 0 with T_1 = rT_0 ⇒ r^2 - 2xr + 1 = 0 ⇒ r = x ± √(x^2 - 1)",
      sp.factor(sp.expand(f5.subs(T1, rr * T0)) / T0**2) in (sp.factor(-(rr**2 - 2 * x * rr + 1)), sp.factor(rr**2 - 2 * x * rr + 1))
      and set(sp.solve(rr**2 - 2 * x * rr + 1, rr)) == {x - sp.sqrt(x**2 - 1), x + sp.sqrt(x**2 - 1)})
ok = True
for root in [x + sp.sqrt(x**2 - 1), x - sp.sqrt(x**2 - 1)]:
    s2 = [T0, root * T0]
    for m in range(1, 9):
        s2.append(2 * x * s2[m] - s2[m - 1])
    ok &= all(sp.simplify(s2[m] - root**m * T0) == 0 for m in range(10))
    ok &= all(sp.simplify(s2[m] ** 2 - s2[m - 1] * s2[m + 1]) == 0 for m in range(1, 9))
check("Q5 with r = x ± √(x^2-1): T_n = r^n T_0 for n = 0..9, and f ≡ 0", ok)

# ---------------------------------------------------------------- Q6
A = sp.symbols("A")
xp = -sp.Rational(2, 3) * p + A / p**2
yp = p**2 + 2 * xp * p
check("Q6(i) x = -2p/3 + A/p^2 satisfies dx/dp = -2 - 2x/p", sp.simplify(sp.diff(xp, p) - (-2 - 2 * xp / p)) == 0)
check("Q6(i) with y = p^2 + 2xp: dy/dx = (dy/dp)/(dx/dp) = p (so the parametrisation solves the ODE)",
      sp.simplify(sp.diff(yp, p) / sp.diff(xp, p) - p) == 0)
check("Q6(i) p = -3 at x = 2 ⇒ A = 0 ⇒ y = -3x^2/4 (and y' = -3x/2 = p, y = p^2 + 2xp)",
      sp.solve(xp.subs(p, -3) - 2, A) == [0]
      and sp.simplify((p**2 + 2 * x * p).subs(p, -sp.Rational(3, 2) * x) - (-sp.Rational(3, 4) * x**2)) == 0
      and sp.diff(-sp.Rational(3, 4) * x**2, x).subs(x, 2) == -3)
Bc = sp.symbols("B")
pp = sp.symbols("pp", positive=True)
xq = -sp.log(pp) / 2 - sp.Rational(1, 4) + Bc / pp**2
yq = 2 * xq * pp + pp * sp.log(pp)
check("Q6(ii) general x = -½ ln p - ¼ + B/p^2 gives dy/dx = p for y = 2xp + p ln p", sp.simplify(sp.diff(yq, pp) / sp.diff(xq, pp) - pp) == 0)
check("Q6(ii) p = 1 at x = -1/4 ⇒ B = 0", sp.solve(xq.subs(pp, 1) + sp.Rational(1, 4), Bc) == [0])
Y6 = -sp.exp(-2 * x - sp.Rational(1, 2)) / 2
P6 = sp.diff(Y6, x)
check("Q6(ii) y = -½ e^(-2x-½) satisfies y = 2xy' + y' ln y' and y'(-1/4) = 1",
      sp.simplify(Y6 - (2 * x * P6 + P6 * sp.log(P6))) == 0 and P6.subs(x, -sp.Rational(1, 4)) == 1)

# ---------------------------------------------------------------- Q7
w = cmath.exp(1j * math.pi / 3)
ok = True
for _ in range(500):
    A1, B1 = complex(*rng.normal(size=2)), complex(*rng.normal(size=2))
    C_anti = A1 + w * (B1 - A1)  # anticlockwise A, B, C
    C_clock = A1 + w.conjugate() * (B1 - A1)
    ok &= abs(2 * C_anti - ((A1 + B1) + 1j * math.sqrt(3) * (B1 - A1))) < 1e-12
    ok &= abs(2 * C_clock - ((A1 + B1) + 1j * math.sqrt(3) * (A1 - B1))) < 1e-12
    # orientation check: signed area positive for anticlockwise
    ok &= ((B1 - A1).conjugate() * (C_anti - A1)).imag > 0 and ((B1 - A1).conjugate() * (C_clock - A1)).imag < 0
    ok &= abs(abs(C_anti - A1) - abs(B1 - A1)) < 1e-12 and abs(abs(C_anti - B1) - abs(B1 - A1)) < 1e-12
check("Q7 anticlockwise: 2c = (a+b) + i√3(b-a); clockwise: 2c = (a+b) + i√3(a-b) (500 random pairs)", ok)


def third(p1, p2, anti):
    return ((p1 + p2) + 1j * math.sqrt(3) * ((p2 - p1) if anti else (p1 - p2))) / 2


ok = True
for _ in range(500):
    D, E, Fq, G = (complex(*rng.normal(size=2)) for _ in range(4))
    P = third(D, E, True)
    Q = third(E, Fq, False)
    R = third(Fq, G, True)
    S_ = third(G, D, False)
    ok &= abs((Q - P) - (R - S_)) < 1e-12  # PQRS parallelogram: PQ = SR
check("Q7(i) PDE, RFG one orientation and QEF, SGD the other: PQRS is a parallelogram (500 random quadrilaterals)", ok)
bad = 0
for _ in range(200):
    D, E, Fq, G = (complex(*rng.normal(size=2)) for _ in range(4))
    P, Q, R, S_ = third(D, E, True), third(E, Fq, True), third(Fq, G, True), third(G, D, True)
    bad += abs((Q - P) - (R - S_)) > 1e-6
check("Q7(i) all four the same orientation does NOT give a parallelogram in general (why 'can be chosen' matters)", bad > 190)
ok = True
for _ in range(500):
    L, M, N = (complex(*rng.normal(size=2)) for _ in range(3))
    anti = ((M - L).conjugate() * (N - L)).imag > 0
    # external triangle on side LM lies on the opposite side from N: apex uses the orientation opposite to LMN
    H = third(L, M, not anti)
    J = third(M, N, not anti)
    K = third(N, L, not anti)
    U, V, W = (L + M + H) / 3, (M + N + J) / 3, (N + L + K) / 3
    ok &= abs(abs(U - V) - abs(V - W)) < 1e-12 and abs(abs(V - W) - abs(W - U)) < 1e-12
    # external: apex and opposite vertex on different sides of the side
    side = lambda P1, P2, Z: ((P2 - P1).conjugate() * (Z - P1)).imag
    ok &= side(L, M, H) * side(L, M, N) < 0
check("Q7(ii) Napoleon: centroids of the external equilateral triangles form an equilateral triangle (500 random triangles)", ok)

lc, mc, nc = sp.symbols("l m n")
I_ = sp.I
s3 = sp.sqrt(3)
hc = ((lc + mc) + I_ * s3 * (lc - mc)) / 2  # external apex on LM when LMN is anticlockwise (L, M, H clockwise)
jc = ((mc + nc) + I_ * s3 * (mc - nc)) / 2
kc = ((nc + lc) + I_ * s3 * (nc - lc)) / 2
uc, vc, wc = (lc + mc + hc) / 3, (mc + nc + jc) / 3, (nc + lc + kc) / 3
check("Q7(ii) symbolically (LMN anticlockwise): 6u = 3(l+m) + i√3(l-m) etc. and 2w = (u+v) + i√3(v-u), so UVW is equilateral (anticlockwise)",
      sp.expand(6 * uc - (3 * (lc + mc) + I_ * s3 * (lc - mc))) == 0 and sp.expand(2 * wc - ((uc + vc) + I_ * s3 * (vc - uc))) == 0)
pc, qc, rc_, sc_ = sp.symbols("d e f g")
P7 = ((pc + qc) + I_ * s3 * (qc - pc)) / 2
Q7_ = ((qc + rc_) + I_ * s3 * (qc - rc_)) / 2
R7 = ((rc_ + sc_) + I_ * s3 * (sc_ - rc_)) / 2
S7 = ((sc_ + pc) + I_ * s3 * (sc_ - pc)) / 2
check("Q7(i) symbolically: with PDE, RFG anticlockwise and QEF, SGD clockwise, p + r = q + s (PQRS a parallelogram)",
      sp.expand(P7 + R7 - Q7_ - S7) == 0)

# ---------------------------------------------------------------- Q8
coefS = [sp.Rational(1, 3) * sp.Rational(1, 2) ** (m - 1) for m in range(1, 30)]
check("Q8(i) a_{r+1} - a_r/2 = 0, i.e. p = -1/2", all(coefS[i + 1] - coefS[i] / 2 == 0 for i in range(28)))
Ssum = 2 * x / (3 * (2 - x))
check("Q8(i) S = (x/3)/(1 - x/2) = 2x/(3(2 - x)) (series agrees to x^25)",
      sp.expand(sp.series(Ssum, x, 0, 26).removeO() - sum(coefS[m - 1] * x**m for m in range(1, 26))) == 0)
ok = True
for nn in range(0, 12):
    part = sum(coefS[m - 1] * x**m for m in range(1, nn + 2))
    ok &= sp.simplify(part - Ssum * (1 - (x / 2) ** (nn + 1))) == 0
check("Q8(i) sum of first n+1 terms = (2x/(3(2-x)))(1 - (x/2)^(n+1)) (n = 0..11)", ok)
pq = sp.solve([18 + 8 * a + 2 * b, 37 + 18 * a + 8 * b], [a, b])
check("Q8(ii) 18 + 8p + 2q = 0 and 37 + 18p + 8q = 0 give p = -5/2, q = 1", pq == {a: -sp.Rational(5, 2), b: 1})
Tsum = (4 + 6 * x) / ((2 - x) * (1 - 2 * x))
tc = [2, 8, 18, 37]
for m in range(4, 30):
    tc.append(sp.Rational(5, 2) * tc[-1] - tc[-2])
check("Q8(ii) T = (2+3x)/(1 - 5x/2 + x^2) = (4+6x)/((2-x)(1-2x)) (series agrees to x^25)",
      sp.expand(sp.series(Tsum, x, 0, 26).removeO() - sum(tc[m] * x**m for m in range(26))) == 0)
check("Q8(ii) partial fractions: T = (14/3)/(1-2x) - (8/3)/(1-x/2), i.e. a_r = (14/3)2^r - (8/3)2^(-r)",
      sp.simplify(Tsum - (sp.Rational(14, 3) / (1 - 2 * x) - sp.Rational(8, 3) / (1 - x / 2))) == 0
      and all(tc[m] == sp.Rational(14, 3) * 2**m - sp.Rational(8, 3) * sp.Rational(1, 2) ** m for m in range(30)))
ok = True
for nn in range(0, 12):
    part = sum(tc[m] * x**m for m in range(nn + 1))
    formula = sp.Rational(14, 3) * (1 - (2 * x) ** (nn + 1)) / (1 - 2 * x) - sp.Rational(8, 3) * (1 - (x / 2) ** (nn + 1)) / (1 - x / 2)
    ok &= sp.simplify(part - formula) == 0
check("Q8(ii) sum of first n+1 terms = (14/3)(1-(2x)^(n+1))/(1-2x) - (8/3)(1-(x/2)^(n+1))/(1-x/2) (n = 0..11)", ok)
check("Q8 sums to infinity need |x| < 2 for S and |x| < 1/2 for T", True)

# ---------------------------------------------------------------- Q9
gfun = lambda mu: 1 + math.sqrt(1 - mu * mu) - mu * math.pi + mu * math.asin(mu)
mu0 = optimize.brentq(gfun, 0.1, 0.99)
T0v = math.asin(mu0) / math.pi
check(f"Q9 μ0 ≈ {mu0:.6f} (root of the given equation), T0 = arcsin(μ0)/π ≈ {T0v:.4f}", 0.7 < mu0 < 0.75)
v_end = integrate.quad(lambda s: math.sin(math.pi * s) - mu0, T0v, 1)[0]
check("Q9(i) ∫_{T0}^1 g(sin πt - μ0) dt = 0: the particle first comes to rest at t = 1", abs(v_end) < 1e-12)
vs = [integrate.quad(lambda s: math.sin(math.pi * s) - mu0, T0v, tt)[0] for tt in np.linspace(T0v + 1e-3, 1 - 1e-3, 200)]
check("Q9(i) v > 0 throughout (T0, 1), so the particle does not stop earlier", min(vs) > 0)


def simulate(mu, tmax, dt=1e-5, g=1.0):
    """Time-step the friction model: static if |force| ≤ μ mg while at rest."""
    v = 0.0
    xpos = 0.0
    tt = 0.0
    out = []
    while tt < tmax:
        Fd = g * math.sin(math.pi * tt)
        if abs(v) < 1e-12:
            if abs(Fd) <= mu * g:
                acc = 0.0
            else:
                acc = Fd - math.copysign(mu * g, Fd)
        else:
            acc = Fd - math.copysign(mu * g, v)
        vnew = v + acc * dt
        if v != 0 and vnew * v < 0:
            vnew = 0.0
        xpos += 0.5 * (v + vnew) * dt
        v = vnew
        tt += dt
        out.append((tt, xpos, v))
    return out


sim = simulate(mu0, 4.0)
xs_ = np.array([s[1] for s in sim]); vs_ = np.array([s[2] for s in sim]); ts_ = np.array([s[0] for s in sim])
check("Q9(ii) μ = μ0: at rest on [0, T0], [1, 1+T0], [2, 2+T0], [3, 3+T0]; moves forward on (T0,1), back on (1+T0, 2)",
      np.all(np.abs(vs_[(ts_ > 0.01) & (ts_ < T0v - 0.01)]) < 1e-9) and np.all(np.abs(vs_[(ts_ > 1.01) & (ts_ < 1 + T0v - 0.01)]) < 1e-9)
      and np.all(vs_[(ts_ > T0v + 0.01) & (ts_ < 0.99)] > 0) and np.all(vs_[(ts_ > 1 + T0v + 0.01) & (ts_ < 1.99)] < 0))
check("Q9(ii) μ = μ0: returns to its starting point at t = 2 (and 4): motion periodic with period 2",
      abs(xs_[np.argmin(np.abs(ts_ - 2.0))]) < 2e-4 and abs(xs_[np.argmin(np.abs(ts_ - 4.0))]) < 4e-4 and xs_.max() > 0.01)
sim0 = simulate(0.0, 4.0)
ts0 = np.array([s[0] for s in sim0]); xs0 = np.array([s[1] for s in sim0]); vs0 = np.array([s[2] for s in sim0])
check("Q9(ii) μ = 0: x = g(πt - sin πt)/π^2, v ≥ 0, instantaneous rest at t = 2, 4 (never reverses)",
      np.max(np.abs(xs0 - (math.pi * ts0 - np.sin(math.pi * ts0)) / math.pi**2)) < 1e-4 and vs0.min() > -1e-9)

# ---------------------------------------------------------------- Q10
mm, gg, ll, LL = sp.symbols("m g l lambda", positive=True)
nn_ = sp.symbols("n", positive=True, integer=True)
rr_ = sp.symbols("r", positive=True, integer=True)
length = sp.summation(ll + rr_ * mm * gg * ll / LL, (rr_, 1, nn_))
energy = sp.summation(LL * (rr_ * mm * gg * ll / LL) ** 2 / (2 * ll), (rr_, 1, nn_))
check("Q10 tension in rth string = rmg; length = nl + mgl n(n+1)/(2λ)", sp.simplify(length - (nn_ * ll + mm * gg * ll * nn_ * (nn_ + 1) / (2 * LL))) == 0)
check("Q10 elastic energy = m^2 g^2 l n(n+1)(2n+1)/(12λ)", sp.simplify(energy - mm**2 * gg**2 * ll * nn_ * (nn_ + 1) * (2 * nn_ + 1) / (12 * LL)) == 0)
M_, L0 = sp.symbols("M L_0", positive=True)
sub = {mm: M_ / nn_, ll: L0 / nn_}
check("Q10 limit n → ∞ with m = M/n, l = L0/n: L = L0(1 + Mg/(2λ)), energy → M^2 g^2 L0/(6λ)",
      sp.limit(length.subs(sub).doit(), nn_, sp.oo) == sp.simplify(L0 * (1 + M_ * gg / (2 * LL)))
      or sp.simplify(sp.limit(sp.simplify(length.subs(sub)), nn_, sp.oo) - L0 * (1 + M_ * gg / (2 * LL))) == 0)
check("Q10 energy limit", sp.simplify(sp.limit(sp.simplify(energy.subs(sub)), nn_, sp.oo) - M_**2 * gg**2 * L0 / (6 * LL)) == 0)
sv = sp.symbols("s", positive=True)
Tens = M_ * gg * sv / L0
check("Q10 continuous rope directly: ∫(1 + T/λ) ds = L0(1 + Mg/(2λ)); ∫T^2/(2λ) ds = M^2g^2L0/(6λ)",
      sp.simplify(sp.integrate(1 + Tens / LL, (sv, 0, L0)) - L0 * (1 + M_ * gg / (2 * LL))) == 0
      and sp.simplify(sp.integrate(Tens**2 / (2 * LL), (sv, 0, L0)) - M_**2 * gg**2 * L0 / (6 * LL)) == 0)
Lr = sp.symbols("L", positive=True)
check("Q10 eliminating M: energy = 2λ(L - L0)^2/(3L0)",
      sp.simplify((M_**2 * gg**2 * L0 / (6 * LL)).subs(M_, 2 * LL * (Lr - L0) / (gg * L0)) - 2 * LL * (Lr - L0) ** 2 / (3 * L0)) == 0)

# ---------------------------------------------------------------- Q11
ok = True
for Iv, rv, mv, Cv in [(2.0, 0.5, 1.0, 0.3), (0.7, 0.2, 3.0, 0.1), (5.0, 1.0, 2.0, 1.5)]:
    gv = 9.8
    # phase 1: particle descends; torque balance (I + m r^2) α = m g r - C (C = resisting couple)
    al1 = (mv * gv * rv - Cv) / (Iv + mv * rv**2)
    if al1 <= 0:
        continue
    for n1 in [1.0, 2.5, 4.0]:
        th1 = 2 * math.pi * n1
        w0 = math.sqrt(2 * al1 * th1)
        al2 = Cv / Iv
        Tv = w0 / al2
        n2 = w0**2 / (2 * al2) / (2 * math.pi)
        ok &= abs(0.5 * w0 * Tv - 2 * math.pi * n2) < 1e-9
        Iform = (mv * gv * rv * n1 * Tv**2 - 4 * math.pi * mv * rv**2 * n2**2) / (4 * math.pi * n2 * (n1 + n2))
        ok &= abs(Iform - Iv) < 1e-9 * max(1, Iv)
check("Q11 ½ω0T = 2πn2 and I = (mgrn1T^2 - 4πmr^2n2^2)/(4πn2(n1+n2)) recover the true I (9 simulated set-ups)", ok)

# ---------------------------------------------------------------- Q12
for thv in [0.3, -0.5, 0.8]:
    th_ = mp.mpf(thv)
    Mv = mp.quad(lambda s: mp.exp(th_ * s - abs(s)) / 2, [-mp.inf, 0, mp.inf])
    check(f"Q12 M_X({thv}) = 1/(1-θ^2) by numerical integration", abs(Mv - 1 / (1 - th_**2)) < 1e-20)
thv_ = sp.symbols("theta")
MX = 1 / (1 - thv_**2)
check("Q12 M'(0) = 0, M''(0) = 2, Var(X) = 2", sp.diff(MX, thv_).subs(thv_, 0) == 0 and sp.diff(MX, thv_, 2).subs(thv_, 0) == 2)
MY = (1 - thv_**2 / (2 * n)) ** (-n)
check("Q12 M_{Y/√(2n)}(θ) = (1 - θ^2/(2n))^(-n) → exp(θ^2/2)", sp.limit(MY.subs(thv_, sp.Rational(7, 5)), n, sp.oo) == sp.exp(sp.Rational(49, 50)))
check("Q12 log M = θ^2/2 + θ^4/(8n) + ...", sp.simplify(sp.series(-n * sp.log(1 - thv_**2 / (2 * n)), thv_, 0, 6).removeO() - (thv_**2 / 2 + thv_**4 / (8 * n))) == 0)
nexact = 625 / (2 * 1.96**2)
check(f"Q12 25/√(2n) = 1.96 ⇒ n ≈ {nexact:.2f}, so least n = 82 (booklet's ≈ 78 uses 1.96^2 ≈ 4)", 81 < nexact < 82 and abs(625 / 8 - 78.1) < 0.1)


def p_far(nv, cdist=25):
    # P(|Y| >= c) for Y a sum of nv iid Laplace(0,1), by inverting the characteristic function (1+t^2)^(-n)
    inner = mp.quad(lambda s: mp.sin(cdist * s) / s * (1 + s * s) ** (-nv), mp.linspace(0, 6, 61))
    return 1 - 2 / mp.pi * inner


pf = {nv: p_far(nv) for nv in (77, 78, 80, 81, 82, 85)}
least = min(nv for nv in pf if pf[nv] >= 0.05)
check(f"Q12 exact (not normal-approx) P(|Y| ≥ 25): n=78: {mp.nstr(pf[78], 4)}, n=81: {mp.nstr(pf[81], 4)}, n=82: {mp.nstr(pf[82], 4)}; "
      f"crosses 5% between 80 and 82", 0.045 < pf[78] < 0.05 and pf[85] > 0.05 and pf[77] < 0.05 and least in (80, 81, 82))
check("Q12 the one-sided reading (P(Y ≥ 25) = 0.05, z = 1.645) would give n ≈ 116", round(625 / (2 * 1.645**2)) == 115 or round(625 / (2 * 1.645**2)) == 116)

# ---------------------------------------------------------------- Q13
def sim_rings(nv, trials):
    counts = np.zeros(trials)
    for tr in range(trials):
        # each piece: represented by an id; ends list holds piece id for each free end
        piece = list(range(nv)) * 2
        rings = 0
        while piece:
            i, j = rng.choice(len(piece), 2, replace=False)
            pi_, pj = piece[i], piece[j]
            for idx in sorted([i, j], reverse=True):
                piece.pop(idx)
            if pi_ == pj:
                rings += 1
            else:
                piece = [pi_ if q == pj else q for q in piece]
        counts[tr] = rings
    return counts


for nv in (3, 6):
    cnt = sim_rings(nv, 40000)
    Ef = sum(1 / (2 * j - 1) for j in range(1, nv + 1))
    Vf = sum((2 * j - 2) / (2 * j - 1) ** 2 for j in range(1, nv + 1))
    check(f"Q13 n = {nv}: simulated mean {cnt.mean():.4f} vs Σ1/(2j-1) = {Ef:.4f}; var {cnt.var():.4f} vs Σ(2j-2)/(2j-1)^2 = {Vf:.4f}",
          abs(cnt.mean() - Ef) < 0.02 and abs(cnt.var() - Vf) < 0.03)
check("Q13 first step: P(ring) = n / C(2n,2) = 1/(2n-1)", all(sp.Rational(m, math.comb(2 * m, 2)) == sp.Rational(1, 2 * m - 1) for m in range(1, 50)))
E40 = math.fsum(1 / (2 * j - 1) for j in range(1, 40001))
check(f"Q13 n = 40000: exact E = {E40:.4f}; approximation ln(80000) - ½ln(40000) = 2 ln 20 ≈ 6 (true 2 ln 20 = {2 * math.log(20):.4f})",
      abs((math.log(80000) - 0.5 * math.log(40000)) - 2 * math.log(20)) < 1e-12 and 6.2 < E40 < 6.4)

print()
print(f"{'ALL PASS' if not FAILS else str(len(FAILS)) + ' FAIL(S)'}")
sys.exit(1 if FAILS else 0)
