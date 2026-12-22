"""Independent checks of every answer in 2018-S2-MS.tex.  Exits non-zero on any failure."""
import math
import random
import sys
from fractions import Fraction
from functools import lru_cache
from itertools import product

import numpy as np
import sympy as sp
from mpmath import mp, mpf, quad, inf, exp as mexp, log as mlog, tan as mtan, pi as mpi, factorial as mfac
from scipy.integrate import solve_ivp

mp.dps = 30
RESULTS = []
random.seed(2018)


def check(name, ok):
    RESULTS.append(bool(ok))
    print(("PASS " if ok else "FAIL ") + name)


def close(a, b, tol=1e-9):
    return abs(float(a) - float(b)) <= tol * max(1.0, abs(float(b)))


x, a, b, k, p, h, N, t, u, v, g, m, d, mu = sp.symbols('x a b k p h N t u v g m d mu', real=True)
quartic = lambda aa, bb: x**4 + aa * x**3 + bb * x**2 + aa * x + 1

# ---------------- Q1
check("Q1 reciprocal identity", sp.simplify(quartic(a, b).subs(x, 1 / k) - quartic(a, b).subs(x, k) / k**4) == 0)
check("Q1 (i) single-root quartics", sp.expand(quartic(-4, 6) - (x - 1)**4) == 0 and sp.expand(quartic(4, 6) - (x + 1)**4) == 0)
check("Q1 factorisation b=2a-2", sp.expand(quartic(a, 2 * a - 2) - (x + 1)**2 * (x**2 + (a - 2) * x + 1)) == 0)
check("Q1 factorisation b=-2a-2", sp.expand(quartic(a, -2 * a - 2) - (x - 1)**2 * (x**2 + (a + 2) * x + 1)) == 0)


def three_real(aa, bb):
    poly = sp.Poly(quartic(aa, bb), x)
    roots = sp.real_roots(poly)
    return len(roots) == 4 and len(set(roots)) == 3


ok = True
grid = [sp.Rational(i, 2) for i in range(-16, 17)]
for aa in grid:
    cands = set(sp.Rational(i, 2) for i in range(-12, 13)) | {2 * aa - 2, -2 * aa - 2}
    for bb in cands:
        predicted = (bb + 2)**2 == 4 * aa**2 and aa**2 > 2 * bb + 4
        ok = ok and three_real(aa, bb) == predicted
check("Q1 necessary and sufficient condition on a grid", ok)

# ---------------- Q2
u1, v1, w1 = sp.symbols('u v w')
x1, x2 = (2 * u1 + v1) / 3, (v1 + 2 * w1) / 3
check("Q2 (i) point choices", sp.expand((x1 + x2) / 2 - (u1 + v1 + w1) / 3) == 0)
check("Q2 (i) combined weights", sp.expand((sp.Rational(2, 3) * u1 + v1 / 3 + v1 / 3 + sp.Rational(2, 3) * w1) / 2 - (u1 + v1 + w1) / 3) == 0)
check("Q2 second derivatives", sp.diff(sp.sin(x), x, 2) == -sp.sin(x) and sp.simplify(sp.diff(sp.log(sp.sin(x)), x, 2) + 1 / sp.sin(x)**2) == 0)
ok1 = ok2 = True
for _ in range(20000):
    A = random.uniform(0, math.pi)
    B = random.uniform(0, math.pi - A)
    C = math.pi - A - B
    ok1 = ok1 and math.sin(A) + math.sin(B) + math.sin(C) <= 3 * math.sqrt(3) / 2 + 1e-12
    ok2 = ok2 and math.sin(A) * math.sin(B) * math.sin(C) <= 3 * math.sqrt(3) / 8 + 1e-12
check("Q2 (ii) sum bound", ok1)
check("Q2 (iii) product bound", ok2)
s60 = math.sin(math.pi / 3)
check("Q2 equality for the equilateral triangle", close(3 * s60, 3 * math.sqrt(3) / 2) and close(s60**3, 3 * math.sqrt(3) / 8))

# ---------------- Q3
f = 1 / (1 + sp.tan(x))
check("Q3 (i) derivative", all(abs(float((sp.diff(f, x) + 1 / (1 + sp.sin(2 * x))).subs(x, z))) < 1e-12 for z in (0.1, 0.5, 0.9, 1.3)))
vals = [-1 / (1 + math.sin(2 * z)) for z in np.linspace(0, math.pi / 2 - 1e-9, 4001)]
check("Q3 (i) range is [-1, -1/2]", close(min(vals), -1) and close(max(vals), -0.5, 1e-6))
check("Q3 (i) inflection at pi/4", abs(float(sp.diff(f, x, 2).subs(x, sp.pi / 4))) < 1e-12)
for K in (mpf('0.5'), 1, 2, mpf('3.7'), 10):
    F = lambda z: 1 / (1 + mtan(z)**K)
    check(f"Q3 (iii) symmetry and integral, k={float(K)}",
          all(close(F(z) + F(mpi / 2 - z), 1) for z in (0.2, 0.7, 1.4)) and close(quad(F, [mpi / 6, mpi / 3]), mpi / 12))

# ---------------- Q4
F4 = lambda z: math.cos(z) + 3 * math.cos(2 * z) + 3 * math.cos(3 * z) + math.cos(4 * z)
claimed = [math.pi * j / 5 for j in (1, 3, 5, 7, 9)]
zs = np.linspace(0, 2 * math.pi, 4001)
check("Q4 (i) roots", all(abs(F4(r)) < 1e-9 for r in claimed))
# F4 = 8 cos(5x/2) cos^3(x/2), and the zeros of cos(x/2) on the range are x = pi, already in the list
check("Q4 (i) no other roots", all(abs(F4(z) - 8 * math.cos(2.5 * z) * math.cos(z / 2)**3) < 1e-9 for z in zs))
X, Y = sp.symbols('X Y')
check("Q4 (ii) factorisation", sp.simplify(sp.expand_trig(sp.cos(X + Y) + sp.cos(X - Y) - sp.cos(2 * X) - 1)
                                          - 2 * sp.cos(X) * (sp.cos(Y) - sp.cos(X))) == 0)
gx = np.linspace(0, math.pi, 1201)
XX, YY = np.meshgrid(gx, gx)
F = np.cos(XX) + np.cos(YY) - np.cos(XX + YY)
i, j = np.unravel_index(np.argmax(F), F.shape)
check("Q4 (iii) only solution is (pi/3, pi/3)", F.max() <= 1.5 + 1e-12 and abs(XX[i, j] - math.pi / 3) < 3e-3
      and abs(YY[i, j] - math.pi / 3) < 3e-3 and np.all(np.hypot(XX - math.pi / 3, YY - math.pi / 3)[F > 1.4999] < 0.05))

# ---------------- Q5
check("Q5 (i) series", all(close(mlog(1 + z), -sum((-z)**n / mpf(n) for n in range(1, 200))) for z in (mpf('0.5'), mpf('-0.6'), mpf('0.3'))))
check("Q5 (ii) I_n = n!", all(close(quad(lambda z: z**n * mexp(-z), [0, inf]), mfac(n)) for n in range(8)))
for A5 in (mpf('-0.8'), mpf('-0.3'), mpf('0.4'), mpf('0.9')):
    check(f"Q5 (ii) integral, a={float(A5)}", close(quad(lambda z: (1 - mexp(-A5 * z)) * mexp(-z) / z, [0, 1, 10, inf]), mlog(1 + A5), 1e-8))
for P, Q in ((0.5, 0), (0.9, -0.5), (-0.7, 0.2), (0.3, 0.8)):
    val = quad(lambda z: (z**mpf(P) - z**mpf(Q)) / mlog(z), [0, mpf('0.5'), 1])
    check(f"Q5 (iii) p={P}, q={Q}", close(val, math.log((1 + P) / (1 + Q)), 1e-6))

# ---------------- Q6
sols = [(n, math.factorial(n) + 5) for n in range(1, 41) if sp.isprime(math.factorial(n) + 5)]
check("Q6 (i) solutions", sols == [(2, 7), (3, 11), (4, 29)])
facts = {math.factorial(m_): m_ for m_ in range(1, 500)}
prod_, found = 1, []
for n in range(1, 21):
    prod_ *= math.factorial(2 * n - 1)
    if prod_ in facts:
        found.append((n, facts[prod_]))
check("Q6 (ii) solutions", found == [(1, 1), (2, 3), (3, 6), (4, 10)])
ok = True
prod_ = 1
for n in range(1, 61):
    prod_ *= math.factorial(2 * n - 1)
    if n >= 7:
        ok = ok and prod_ > math.factorial(4 * n)
check("Q6 quoted theorem 1, 7<=n<=60", ok)

# ---------------- Q7
mm, nn = sp.symbols('mu nu', positive=True)
kk, ll = sp.symbols('k l')
sol = sp.solve([kk / (1 + mm) - nn / (1 + nn), mm / (1 + mm) - ll / (1 + nn)], [kk, ll])
check("Q7 m and n", sp.simplify(sol[kk] - (1 + mm) * nn / (1 + nn)) == 0 and sp.simplify(sol[ll] - (1 + nn) * mm / (1 + mm)) == 0)
check("Q7 lambda = mu nu", sp.simplify(sol[kk] * sol[ll] - mm * nn) == 0)
ok = True
for _ in range(300):
    M_, N_ = random.uniform(.1, 3), random.uniform(.1, 3)
    if M_ * N_ >= 1:
        continue
    A_, B_ = np.array([-2.0, -3.0]), np.array([4.0, -3.0])
    mvec, nvec = (1 + M_) * N_ / (1 + N_) * A_, (1 + N_) * M_ / (1 + M_) * B_
    s, r = np.linalg.solve(np.array([nvec - A_, -(mvec - B_)]).T, B_ - A_)
    Qp = A_ + s * (nvec - A_)
    ok = ok and close(np.linalg.norm(mvec - Qp), M_ * np.linalg.norm(Qp - B_)) and close(np.linalg.norm(nvec - Qp), N_ * np.linalg.norm(Qp - A_))
    L_ = M_ * N_ * B_
    d1, d2 = L_ - mvec, nvec - A_
    ok = ok and abs(d1[0] * d2[1] - d1[1] * d2[0]) < 1e-9
check("Q7 ratios and ML parallel to AN in coordinates", ok)

# ---------------- Q8
al, be, X8 = sp.symbols('alpha beta x', positive=True)
y1 = (al / be)**2 * (1 - sp.exp(-be * X8 / 2))**2
y2 = (al / be)**3 * (1 - sp.exp(-be * X8 / 3))**3
sub = {al: sp.Rational(7, 3), be: sp.Rational(5, 4)}
check("Q8 (i) y1 solves the equation", all(abs(float((sp.diff(y1, X8) - al * sp.sqrt(y1) + be * y1).subs(sub).subs(X8, z))) < 1e-12 for z in (0.3, 1, 4)))
check("Q8 (ii) y2 solves the equation", all(abs(float((sp.diff(y2, X8) - al * y2**sp.Rational(2, 3) + be * y2).subs(sub).subs(X8, z))) < 1e-12 for z in (0.3, 1, 4)))
check("Q8 (iii) y1 above y2", all((1 - math.exp(-z / 2))**2 > (1 - math.exp(-z / 3))**3 for z in np.linspace(0.001, 60, 20000)))
Y1, Y2 = y1.subs({al: 1, be: 1}), y2.subs({al: 1, be: 1})
check("Q8 (iii) zero gradient at the origin", sp.diff(Y1, X8).subs(X8, 0) == 0 and sp.diff(Y2, X8).subs(X8, 0) == 0)
check("Q8 (iii) inflections, so the gradient is not always decreasing",
      sp.simplify(sp.diff(Y1, X8, 2).subs(X8, 2 * sp.log(2))) == 0 and sp.simplify(sp.diff(Y2, X8, 2).subs(X8, 3 * sp.log(3))) == 0
      and sp.diff(Y1, X8, 2).subs(X8, sp.Rational(1, 2)) > 0 and sp.diff(Y2, X8, 2).subs(X8, 1) > 0)

# ---------------- Q9
hh, gg = sp.symbols('h g', positive=True)
V = sp.sqrt(2 * gg * 8 * hh)
tc = 9 * hh / (V + V / 2)
H = V / 2 * tc - gg * tc**2 / 2
uA = V / 2 - gg * tc
uB = V + gg * tc
check("Q9 height and speeds", sp.simplify(H - 15 * hh / 8) == 0 and sp.simplify(uA - sp.sqrt(gg * hh) / 2) == 0 and sp.simplify(uB - 11 * sp.sqrt(gg * hh) / 2) == 0)
check("Q9 B is at H at the same time", sp.simplify(17 * hh - gg * (sp.sqrt(16 * hh / gg) + tc)**2 / 2 - H) == 0)
w = sp.sqrt(V**2 - 2 * gg * H)
z = -uA + uB - w
e = (w - z) / (uB + uA)
check("Q9 e = 1/3", sp.simplify(w - 7 * sp.sqrt(gg * hh) / 2) == 0 and sp.simplify(e - sp.Rational(1, 3)) == 0)

# ---------------- Q10
for A10, U, Vv in ((1.0, 0.5, 1.0), (2.0, 3.0, 2.0), (0.5, 1.0, 0.7)):
    K = U / Vv
    T = A10 * (math.exp(K) - 1) / U

    def end_out(tt, y):
        return y[0] - (A10 + U * tt)
    end_out.terminal, end_out.direction = True, 1
    out = solve_ivp(lambda tt, y: [y[0] * U / (A10 + U * tt) + Vv], (0, 10 * T), [0.0], events=end_out, rtol=1e-11, atol=1e-12)

    def home(tt, y):
        return y[0]
    home.terminal, home.direction = True, -1
    T0 = out.t_events[0][0]
    back = solve_ivp(lambda tt, y: [y[0] * U / (A10 + U * tt) - Vv], (T0, T0 + 10 * T * math.exp(K)), [A10 + U * T0], events=home, rtol=1e-11, atol=1e-12)
    check(f"Q10 times, a={A10} u={U} v={Vv}", close(T0, T, 1e-7) and close(back.t_events[0][0] - T0, T * math.exp(K), 1e-7))

# ---------------- Q11
RF, RR, F_, B_, D_, H_, MU, G_, M_ = sp.symbols('R_F R_R F b d h mu g m', positive=True)
s = sp.solve([RF * D_ + F_ * H_ - RR * (B_ - D_), RF + RR - M_ * G_, F_ - MU * RR], [RF, RR, F_], dict=True)[0]
check("Q11 slipping acceleration", sp.simplify(s[F_] / M_ - MU * D_ * G_ / (B_ - MU * H_)) == 0)
ok = True
for _ in range(3000):
    bb, gg_, mm_ = random.uniform(1, 3), 9.8, random.uniform(50, 300)
    dd, hv = random.uniform(.05, .95) * bb, random.uniform(.2, 2)
    mv = random.uniform(.01, .99) * bb / hv
    # largest acceleration with RF >= 0 and |F| <= mu RR
    acc = np.linspace(0, 40, 40001)
    Rr = (mm_ * gg_ * dd + mm_ * acc * hv) / bb
    Rf = mm_ * gg_ - Rr
    feas = acc[(Rf >= -1e-9) & (mm_ * acc <= mv * Rr + 1e-9)]
    pred = mv * dd * gg_ / (bb - mv * hv) if mv < (bb - dd) / hv else (bb - dd) * gg_ / hv
    if pred < 39:
        ok = ok and abs(feas.max() - pred) < 2e-3
check("Q11 maximum acceleration, both cases, random search", ok)


# ---------------- Q12
def expected(NN, H, two):
    q = Fraction(NN, NN + 1)

    @lru_cache(maxsize=None)
    def rec(heads, tail_last):
        if heads == H:
            return Fraction(H)
        head = rec(heads + 1, False)
        if not two or tail_last:
            return q * head
        # tail then survive: the next toss must be a head
        return q * head + (1 - q) * q * rec(heads + 1, False)
    return rec(0, False)


check("Q12 (i) h p^h and maximum at N", all(expected(n_, H_i, False) == H_i * Fraction(n_, n_ + 1)**H_i for n_ in (1, 2, 5) for H_i in range(1, 12))
      and all(max(range(1, 60), key=lambda j: expected(n_, j, False)) == n_ for n_ in (1, 2, 5, 9)))
check("Q12 (ii) formula", all(expected(n_, H_i, True) == Fraction(H_i * n_**H_i * (n_ + 2)**H_i, (n_ + 1)**(2 * H_i)) for n_ in (1, 2, 4) for H_i in range(1, 10)))
vals = [expected(2, j, True) for j in range(1, 40)]
check("Q12 N=2 maximum 8^9/9^8 at h=8,9", max(vals) == Fraction(8**9, 9**8) == vals[7] == vals[8] and close(float(max(vals)), 3.118, 1e-3))

# ---------------- Q13
h_, q_ = Fraction(1, 2), Fraction(1, 4)
state = [Fraction(1), Fraction(0), Fraction(0), Fraction(0)]
ok = True
for n in range(1, 41):
    state = [h_ * state[i] + q_ * (state[(i - 1) % 4] + state[(i + 1) % 4]) for i in range(4)]
    want = [q_ + Fraction(1, 2**(n + 1)), q_, q_ - Fraction(1, 2**(n + 1)), q_]
    ok = ok and state == want
check("Q13 distribution for n<=40", ok)

print(f"\n{sum(RESULTS)}/{len(RESULTS)} checks passed")
sys.exit(0 if all(RESULTS) else 1)
