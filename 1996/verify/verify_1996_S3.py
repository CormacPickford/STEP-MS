"""Independent checks of every numerical/algebraic answer in the 1996 STEP III mark scheme.

Run:  python3 1996/verify/verify_1996_S3.py
Each check prints PASS/FAIL; the script exits non-zero if any check fails.
"""
import itertools
import math
import sys
from fractions import Fraction as Fr

import mpmath as mp
import numpy as np
import sympy as sp
from scipy import integrate

FAILS = []
rng = np.random.default_rng(1996)
mp.mp.dps = 30


def check(name, cond):
    print(("PASS  " if cond else "FAIL  ") + name)
    if not cond:
        FAILS.append(name)


x, t = sp.symbols("x t")

# ---------------------------------------------------------------- Q1 hyperbolic identities
C = (sp.exp(x) + sp.exp(-x)) / 2
S = (sp.exp(x) - sp.exp(-x)) / 2


def E(expr):
    return sp.simplify(sp.expand(expr.rewrite(sp.exp)))


check("Q1 cosh^4 - sinh^4 = cosh 2x", E(C**4 - S**4 - sp.cosh(2 * x)) == 0)
check("Q1 cosh^4 + sinh^4 = cosh4x/4 + 3/4", E(C**4 + S**4 - sp.cosh(4 * x) / 4 - sp.Rational(3, 4)) == 0)
ok = True
for n in range(1, 11):
    series = sum((sp.Rational(math.comb(n, (n - k) // 2), 2 ** (n - 1 if k else n))) * sp.cosh(k * x)
                 for k in range(n + 1) if (n - k) % 2 == 0)
    ok &= all(abs(math.cosh(v) ** n - float(series.subs(x, v))) < 1e-8 * math.cosh(v) ** n for v in (0.0, 0.4, 1.3, -2.1))
check("Q1 coefficients a_k of cosh^n x, n<=10", ok)
ok = True
for m in range(1, 8):
    for sign in (1, -1):
        def rhs(v):
            tot = (1 + sign * (-1) ** m) * math.comb(2 * m, m)
            tot += 2 * sum((1 + sign * (-1) ** (m - j)) * math.comb(2 * m, m - j) * math.cosh(2 * j * v)
                           for j in range(1, m + 1))
            return tot / 4**m
        ok &= all(abs(math.cosh(v) ** (2 * m) + sign * math.sinh(v) ** (2 * m) - rhs(v)) < 1e-9 * math.cosh(v) ** (2 * m)
                  for v in (0.0, 0.3, 0.9, 1.7))
check("Q1 cosh^2m +- sinh^2m formulae, m<=7", ok)

# ---------------------------------------------------------------- Q2 linear equations
a, b, y, z, lam = sp.symbols("a b y z lambda")
M = sp.Matrix([[1, 1, a], [1, a, 1], [2, 1, 1]])
r = sp.Matrix([2, 2, 2 * b])
check("Q2 determinant 2a(1-a)", sp.expand(M.det() - 2 * a * (1 - a)) == 0)
sol = sp.Matrix([(a * b + b - 2) / a, (2 - b) / a, (2 - b) / a])
check("Q2 unique solution", all(sp.cancel(v) == 0 for v in M * sol - r))
check("Q2 a=1: x=2b-2, y=t, z=4-2b-t",
      all(sp.expand(v) == 0 for v in M.subs(a, 1) * sp.Matrix([2 * b - 2, t, 4 - 2 * b - t]) - r))
check("Q2 a=0,b=2: (t,2-t,2-t)", all(sp.expand(v) == 0 for v in M.subs(a, 0) * sp.Matrix([t, 2 - t, 2 - t]) - r.subs(b, 2)))
check("Q2 a=0,b!=2: inconsistent",
      all(M.subs(a, 0).rank() < M.subs(a, 0).row_join(r.subs(b, v)).rank() for v in (-1, 0, 1, 3, sp.Rational(7, 2))))

# ---------------------------------------------------------------- Q3 integrals
ok = True
for av in (-0.9, -0.3, 0.0, 0.5, 0.95):
    for th in (0.4, 1.5, 2.6, 3.1):
        num = mp.quad(lambda s: 1 / (1 - av * mp.cos(s)), [0, th])
        frm = 2 / mp.sqrt(1 - mp.mpf(av) ** 2) * mp.atan(mp.sqrt((1 + mp.mpf(av)) / (1 - mp.mpf(av))) * mp.tan(mp.mpf(th) / 2))
        ok &= abs(num - frm) < 1e-18
check("Q3 general integral", ok)
ok = True
for av in (mp.mpf("-1.5"), mp.mpf(0), mp.mpf("0.7"), mp.mpf("1.9")):
    num = mp.quad(lambda s: 1 / (2 - av * mp.cos(s)), [0, mp.pi / 2])
    ok &= abs(num - 2 / mp.sqrt(4 - av**2) * mp.atan(mp.sqrt((2 + av) / (2 - av)))) < 1e-20
check("Q3 first deduction", ok)
check("Q3 integral to 3pi/4 equals pi/2",
      abs(mp.quad(lambda s: 1 / (mp.sqrt(2) + mp.cos(s)), [0, 3 * mp.pi / 4]) - mp.pi / 2) < 1e-20)

# ---------------------------------------------------------------- Q4 largest product


def P(N):
    best = [1] * (N + 1)  # best[0]=1 (empty product)
    for m in range(1, N + 1):
        best[m] = max(k * best[m - k] for k in range(1, m + 1))
    return best


best = P(1000)
check("Q4 k <= 2(k-2) iff k >= 4", all((k <= 2 * (k - 2)) == (k >= 4) for k in range(-100, 100)))
check("Q4 P(5..9)", best[5:10] == [6, 9, 12, 18, 27])
check("Q4 P(1000) = 4*3^332", best[1000] == 4 * 3**332)
check("Q4 pattern 3q, 3q+1, 3q+2",
      all(best[N] == [3 ** (N // 3), 4 * 3 ** (N // 3 - 1), 2 * 3 ** (N // 3)][N % 3] for N in range(5, 1001)))

# ---------------------------------------------------------------- Q5 tan 7 theta
num = t * (t**6 - 21 * t**4 + 35 * t**2 - 7)
den = 7 * t**6 - 35 * t**4 + 21 * t**2 - 1
check("Q5 tan 7theta formula",
      all(abs(math.tan(7 * v) - float((num / den).subs(t, math.tan(v)))) < 1e-7 * max(1, abs(math.tan(7 * v)))
          for v in (0.05, 0.3, 0.9, 1.2, 2.0, -0.7)))
p7 = [mp.tan(k * mp.pi / 7) for k in (1, 2, 3)]
check("Q5 roots of u^3-21u^2+35u-7", all(abs(v**6 - 21 * v**4 + 35 * v**2 - 7) < 1e-22 for v in p7))
check("Q5 product tan = sqrt 7", abs(p7[0] * p7[1] * p7[2] - mp.sqrt(7)) < 1e-25)
q = [mp.tan(k * mp.pi / 14) ** 2 for k in (1, 3, 5)]
check("Q5 roots of 7u^3-35u^2+21u-1", all(abs(7 * v**3 - 35 * v**2 + 21 * v - 1) < 1e-22 for v in q))
check("Q5 sum of tan^2 = 5", abs(sum(q) - 5) < 1e-25)

# ---------------------------------------------------------------- Q6 matrix groups
p, s = sp.symbols("p s", nonzero=True)
J = sp.ones(2)
check("Q6(i) closure, identity, inverse",
      (p * J) * (s * J) == 2 * p * s * J and (p * J) * (J / 2) == p * J and (p * J) * (J / (4 * p)) == J / 2)
J3 = sp.ones(3)
check("Q6(ii) 3x3 example aJ: closure, identity J/3, inverse J/(9a), singular",
      (p * J3) * (s * J3) == 3 * p * s * J3 and (p * J3) * (J3 / 3) == p * J3
      and (p * J3) * (J3 / (9 * p)) == J3 / 3 and J3.det() == 0)

# ---------------------------------------------------------------- Q7 symmetric functions
X, Y, Z = sp.symbols("X Y Z")
al, be, ga = X + Y + Z, X * Y + Y * Z + Z * X, X * Y * Z
check("Q7 x^3+y^3+z^3 = al^3 - 3 al be + 3 ga", sp.expand(X**3 + Y**3 + Z**3 - al**3 + 3 * al * be - 3 * ga) == 0)
sols = sp.solve([al - 1, X**2 + Y**2 + Z**2 - 3, X**3 + Y**3 + Z**3 - 4], [X, Y, Z], dict=True)
golden = [0.0, (1 - math.sqrt(5)) / 2, (1 + math.sqrt(5)) / 2]
got = sorted(tuple(round(float(sp.N(sol_[v])), 9) for v in (X, Y, Z)) for sol_ in sols)
want = sorted(tuple(round(v, 9) for v in perm) for perm in itertools.permutations(golden))
check("Q7(i) six solutions: permutations of 0, golden roots", got == want)
poly = sp.Poly(x**3 - 16 * x**2 + 81 * x - 128, x)
rts = [float(sp.re(v)) for v in poly.nroots(n=30)]
check("Q7(ii) three real roots satisfying the triangle inequality",
      all(abs(sp.im(v)) < 1e-20 for v in poly.nroots(n=30)) and min(rts) > 0 and max(rts) < 8)
check("Q7(ii) area 8", poly.eval(8) == 8 and abs(math.sqrt(8 * math.prod(8 - v for v in rts)) - 8) < 1e-10)

# ---------------------------------------------------------------- Q8 Mobius transformations
a1, b1, c1, d1, a2, b2, c2, d2, c, d = sp.symbols("a1 b1 c1 d1 a2 b2 c2 d2 c d")
T = lambda s_, A, B, C_, D: (A * s_ - B) / (C_ * s_ - D)
check("Q8 inverse (dy-b)/(cy-a)", sp.cancel(T(T(x, a, b, c, d), d, b, c, a) - x) == 0)
a3, b3 = a1 * a2 - b2 * c1, a2 * b1 - b2 * d1
c3, d3 = a1 * c2 - c1 * d2, b1 * c2 - d1 * d2
check("Q8 composition coefficients", sp.cancel(T(T(x, a1, b1, c1, d1), a2, b2, c2, d2) - T(x, a3, b3, c3, d3)) == 0)
check("Q8 composition determinant factorises",
      sp.expand((a3 * d3 - b3 * c3) + (a1 * d1 - b1 * c1) * (a2 * d2 - b2 * c2)) == 0
      or sp.expand((a3 * d3 - b3 * c3) - (a1 * d1 - b1 * c1) * (a2 * d2 - b2 * c2)) == 0)
check("Q8 a=d gives an involution", sp.cancel(T(T(x, a, b, c, a), a, b, c, a) - x) == 0)
check("Q8 image excludes a/c", sp.cancel((a * x - b) / (c * x - d) - a / c - (a * d - b * c) / (c * (c * x - d))) == 0)
T1, T2 = (lambda s_: -s_), (lambda s_: 1 - s_)
T3 = lambda s_: T2(T1(s_))
check("Q8 example: T1,T2 involutions, T3 = 1+x is not",
      T1(T1(x)) == x and sp.expand(T2(T2(x))) == x and sp.expand(T3(T3(x))) == x + 2)

# ---------------------------------------------------------------- Q9 particle on a sphere
exact = (5 * math.sqrt(5) + 4 * math.sqrt(23)) / 27
g, aa = 9.81, 1.0
th = math.acos(2 / 3)
v0 = math.sqrt(2 * g * aa * (1 - math.cos(th)))
# projectile from the leaving point down to height 0
x0, y0 = aa * math.sin(th), aa * math.cos(th)
ux, uy = v0 * math.cos(th), -v0 * math.sin(th)
tl = (uy + math.sqrt(uy**2 + 2 * g * y0)) / g
check("Q9 leaves at cos theta = 2/3; lands at a(5rt5+4rt23)/27", abs(x0 + ux * tl - exact) < 1e-12)
# integrate the motion on the sphere from a small push and find where the reaction vanishes
ev = lambda s_, w: g * math.cos(w[0]) - aa * w[1] ** 2
ev.terminal = True
sol_ = integrate.solve_ivp(lambda s_, w: [w[1], g / aa * math.sin(w[0])], (0, 30), [1e-6, 0],
                           events=ev, rtol=1e-12, atol=1e-14)
check("Q9 numerical motion leaves at cos theta = 2/3", abs(math.cos(sol_.y_events[0][0][0]) - 2 / 3) < 1e-6)

# ---------------------------------------------------------------- Q10 two cylinders
W1, W2, al_, F1, F2, G, S_, N1, N2, R = sp.symbols("W1 W2 alpha F1 F2 G S N1 N2 R", positive=True)
eqs = [
    -W1 * sp.sin(al_) + F1 + S_, -W1 * sp.cos(al_) + N1 + G, R * F1 - R * G,
    -W2 * sp.sin(al_) + F2 - S_, -W2 * sp.cos(al_) + N2 - G, R * F2 - R * G,
]
so = sp.solve(eqs, [F1, F2, G, S_, N1, N2], dict=True)[0]
F = (W1 + W2) * sp.sin(al_) / 2
check("Q10 F1=F2=G=(W1+W2)sin a/2",
      all(sp.simplify(so[v] - F) == 0 for v in (F1, F2, G)))
check("Q10 S=(W1-W2) sin a/2", sp.simplify(so[S_] - (W1 - W2) * sp.sin(al_) / 2) == 0)
check("Q10 mu bound", sp.simplify(so[G] / so[S_] - (W1 + W2) / (W1 - W2)) == 0)
check("Q10 mu1 bound", sp.simplify(so[F1] / so[N1] - 1 / (2 * W1 * sp.cot(al_) / (W1 + W2) - 1)) == 0)
check("Q10 mu2 bound", sp.simplify(so[F2] / so[N2] - 1 / (2 * W2 * sp.cot(al_) / (W1 + W2) + 1)) == 0)

# ---------------------------------------------------------------- Q11 ring on a wire
th = sp.symbols("theta")
m, a_, g_ = sp.symbols("m a g", positive=True)
# potential energy: two strings (natural length a, lengths 2a cos th, 2a sin th) and height -a cos 2th
V = lam / (2 * a_) * ((2 * a_ * sp.cos(th) - a_) ** 2 + (2 * a_ * sp.sin(th) - a_) ** 2) - m * g_ * a_ * sp.cos(2 * th)
eom = -sp.diff(V, th) / (2 * a_)  # m (2a th'') 2a = -dV/dth  =>  2ma th'' = -V'/(2a)
check("Q11 equation of motion from the Lagrangian",
      sp.simplify(eom - (lam * (sp.cos(th) - sp.sin(th)) - m * g_ * sp.sin(2 * th))) == 0)
th0 = sp.asin(sp.Rational(3, 5))
rhs_ = lam * (sp.cos(th) - sp.sin(th)) - m * g_ * sp.sin(2 * th)
lv = sp.solve(rhs_.subs(th, th0), lam)[0]
check("Q11 lambda = 24mg/5", sp.simplify(lv - sp.Rational(24, 5) * m * g_) == 0)
k = sp.simplify(-sp.diff(rhs_, th).subs(th, th0).subs(lam, lv) / (2 * m * a_))
check("Q11 omega^2 = 91g/(25a)", sp.simplify(k - 91 * g_ / (25 * a_)) == 0)
ev = lambda s_, w: w[1]
ev.direction = -1
f11 = lambda s_, w: [w[1], (24 * 9.81 / 5 * (math.cos(w[0]) - math.sin(w[0])) - 9.81 * math.sin(2 * w[0])) / 2]
sol_ = integrate.solve_ivp(f11, (0, 12), [math.asin(0.6) - 1e-3, 0], events=ev, rtol=1e-12, atol=1e-14)
te = sol_.t_events[0]
period = float(np.mean(np.diff(te[te > 1e-6])))
check("Q11 numerical period 10 pi sqrt(a/91g)", abs(period / (10 * math.pi * math.sqrt(1 / (91 * 9.81))) - 1) < 1e-5)

# ---------------------------------------------------------------- Q12 Markov chain
Pm = sp.Matrix([[3, 3, 4], [2, 4, 4], [1, 3, 6]]) / 10
av_ = sp.Matrix([[sp.Rational(1, 6), sp.Rational(1, 3), sp.Rational(1, 2)]])
check("Q12(ii) stationary (1/6,1/3,1/2), unique",
      av_ * Pm == av_ and len((Pm.T - sp.eye(3)).nullspace()) == 1)
Q = sp.Matrix(3, 3, lambda i, j: av_[i] * Pm[i, j] / av_[j])
want = sp.Matrix([[sp.Rational(3, 10), sp.Rational(3, 20), sp.Rational(2, 15)],
                  [sp.Rational(2, 5), sp.Rational(2, 5), sp.Rational(4, 15)],
                  [sp.Rational(3, 10), sp.Rational(9, 20), sp.Rational(3, 5)]])
check("Q12(iii) reversed probabilities, columns sum to 1", Q == want and all(sum(Q[:, j]) == 1 for j in range(3)))

# ---------------------------------------------------------------- Q13 Chebyshev
ok_up = ok_low = True
for trial in range(20000):
    n = int(rng.integers(2, 8))
    xs = rng.normal(0, 2, n)
    ps = rng.dirichlet(np.ones(n))
    mu = xs @ ps
    var = ((xs - mu) ** 2) @ ps
    l = float(rng.uniform(0.1, 3))
    kk = float(max(np.abs(xs - mu).max(), l * (1 + 1e-9)))
    pr = ps[np.abs(xs - mu) >= l].sum()
    ok_up &= pr <= var / l**2 + 1e-12
    ok_low &= pr >= (var - l**2) / (kk**2 - l**2) - 1e-7
check("Q13 Chebyshev upper bound (random distributions)", ok_up)
check("Q13 lower bound (random distributions, k>lambda)", ok_low)

# ---------------------------------------------------------------- Q14 punctures
al_, be_, T_ = sp.symbols("alpha beta T", positive=True)
pt = al_ / (al_ + be_) * (1 - sp.exp(-(al_ + be_) * t))
check("Q14 p solves p' = alpha - (alpha+beta)p, p(0)=0",
      sp.simplify(sp.diff(pt, t) - al_ + (al_ + be_) * pt) == 0 and pt.subs(t, 0) == 0)
Em = sp.integrate(pt, (t, 0, T_))
frm = al_ / (al_ + be_) * (T_ - (1 - sp.exp(-(al_ + be_) * T_)) / (al_ + be_))
check("Q14 expected mending time", sp.simplify(Em - frm) == 0)
frac = frm / T_
check("Q14 small-T leading term alpha T/2",
      sp.simplify(frac.series(T_, 0, 3).removeO().coeff(T_, 1) - al_ / 2) == 0
      and sp.simplify(frac.series(T_, 0, 3).removeO().coeff(T_, 0)) == 0)
check("Q14 large-T limit alpha/(alpha+beta)", sp.limit(frac, T_, sp.oo) == al_ / (al_ + be_))


def simulate(alpha, beta, T, trials=100000):
    tot = 0.0
    for _ in range(trials):
        clock = mend = 0.0
        while True:
            clock += rng.exponential(1 / alpha)
            if clock >= T:
                break
            rep = rng.exponential(1 / beta)
            mend += min(rep, T - clock)
            clock += rep
            if clock >= T:
                break
        tot += mend
    return tot / trials


exact = 1.5 / 3.5 * (2 - (1 - math.exp(-7)) / 3.5)
check("Q14 simulation of mending time", abs(simulate(1.5, 2.0, 2.0) - exact) < 0.006)

print(f"\n{len(FAILS)} failure(s)")
sys.exit(1 if FAILS else 0)
