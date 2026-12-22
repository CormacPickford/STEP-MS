"""Independent checks of every numerical/algebraic answer in the 1992 STEP III mark scheme.

Run:  python3 1992/verify/verify_1992_S3.py
Each check prints PASS/FAIL; the script exits non-zero if any check fails.
"""
import math
import random
import sys
from fractions import Fraction as Fr
from math import comb

import mpmath as mp
import numpy as np
import sympy as sp
from scipy import integrate, optimize

FAILS = []
random.seed(19923)
rng = np.random.default_rng(19923)
mp.mp.dps = 30


def check(name, cond):
    print(("PASS  " if cond else "FAIL  ") + name)
    if not cond:
        FAILS.append(name)


x, y, t, a = sp.symbols("x y t a", real=True)

# ---------------------------------------------------------------- Q1 series
f = sp.log(1 + sp.exp(x))
f1 = sp.diff(f, x)
check("Q1 ln f' = x - f", all(abs(float((sp.log(f1) - (x - f)).subs(x, v))) < 1e-12 for v in (-2, 0, 0.7, 3)))
check("Q1 f'' = f' - f'^2", sp.simplify(sp.diff(f, x, 2) - (f1 - f1**2)) == 0)
ser = sp.series(f, x, 0, 6).removeO()
check("Q1 ln 2 + x/2 + x^2/8 + 0x^3 - x^4/192",
      [sp.simplify(ser.coeff(x, k)) for k in range(5)] == [sp.log(2), sp.Rational(1, 2), sp.Rational(1, 8), 0, -sp.Rational(1, 192)])
xg = sp.series(x / (sp.sinh(x) * sp.cosh(2 * x)), x, 0, 6).removeO()
check("Q1 x g(x) = 1 - 13x^2/6 + 1327x^4/360",
      sp.expand(xg - (1 - sp.Rational(13, 6) * x**2 + sp.Rational(1327, 360) * x**4)) == 0)

# ---------------------------------------------------------------- Q2 matrix powers
I2, J = sp.eye(2), sp.ones(2)
A = I2 + a * J
pk = lambda k: ((1 + 2 * a)**k - 1) / 2
check("Q2 J^2 = 2J", J * J == 2 * J)
check("Q2 A^k = I + p_k J for k = -4..10",
      all((A**k - I2 - pk(k) * J).applyfunc(sp.cancel) == sp.zeros(2) for k in range(-4, 11)))

# ---------------------------------------------------------------- Q3 circle and semicubical parabola
r, s = sp.symbols("r s", real=True)
quad = t**2 + (r + s) * t + (r**2 + r * s + s**2 + 1)
prod = sp.expand((t - r) * (t - s) * quad)
check("Q3 (t-r)(t-s)(quadratic) has no t^3 term and t^2 coefficient 1",
      prod.coeff(t, 3) == 0 and sp.expand(prod.coeff(t, 2) - 1) == 0)
check("Q3 discriminant = -2(r^2+s^2) - (r+s)^2 - 4 < 0",
      sp.expand(sp.discriminant(quad, t) - (-2 * (r**2 + s**2) - (r + s)**2 - 4)) == 0)
ok = True
for _ in range(200):
    rv, sv = random.uniform(-3, 3), random.uniform(-3, 3)
    a3, b2 = float(prod.coeff(t, 1).subs({r: rv, s: sv})), float(prod.coeff(t, 0).subs({r: rv, s: sv}))
    gg, ff = b2 / 2, a3 / 2
    on = lambda u: u**4 + u**6 + 2 * gg * u**2 + 2 * ff * u**3
    roots = np.roots([1, 0, 1, a3, b2])
    real = sorted(z.real for z in roots if abs(z.imag) < 1e-7)
    ok &= len(real) == 2 and max(abs(on(rv)), abs(on(sv))) < 1e-8 and ff**2 + gg**2 > 0
check("Q3 circle through O, R, S meets the curve nowhere else (200 random r, s)", ok)

# ---------------------------------------------------------------- Q4 orthogonal trajectories
Y = sp.Function("Y")
for av in (-2, -1, 1, 2):
    yc = x / (x - av)
    check(f"Q4 a = {av}: x y' = y(1 - y)", sp.simplify(x * sp.diff(yc, x) - yc * (1 - yc)) == 0)
F = 3 * x**2 - 2 * y**3 + 3 * y**2 - 8
dydx = -sp.diff(F, x) / sp.diff(F, y)
check("Q4 3x^2 = 2y^3 - 3y^2 + 8 satisfies x = y(y-1)y'", sp.simplify(y * (y - 1) * dydx - x) == 0)
check("Q4 passes through (1,-1)", F.subs({x: 1, y: -1}) == 0)
roots = [z for z in sp.Poly(2 * y**3 - 3 * y**2 + 8, y).nroots() if abs(sp.im(z)) < 1e-12]
check("Q4 one real root y = -1.214 (lowest point)", len(roots) == 1 and abs(float(sp.re(roots[0])) + 1.214) < 1e-3)
check("Q4 turning values h(0) = 8, h(1) = 7", [2 * v**3 - 3 * v**2 + 8 for v in (0, 1)] == [8, 7])

# ---------------------------------------------------------------- Q5 tetrahedron
Av, Yv = sp.Matrix([0, 4, -2]), sp.Matrix([3, -2, 4])
N = Yv + (Yv - Av) / 3
h = sp.Matrix([0, 1, 1]) / sp.sqrt(2)
B, C = N + 6 * sp.sqrt(2) * h, N - 6 * sp.sqrt(2) * h
check("Q5 N = (4,-4,6), R = 9", N == sp.Matrix([4, -4, 6]) and (Av - Yv).norm() == 9)
check("Q5 B, C = (4,2,12), (4,-10,0)",
      sp.simplify(B - sp.Matrix([4, 2, 12])) == sp.zeros(3, 1) and sp.simplify(C - sp.Matrix([4, -10, 0])) == sp.zeros(3, 1))
check("Q5 B, C on the sphere", all(sp.simplify((P - Yv).norm() - 9) == 0 for P in (B, C)))
u, v = sp.symbols("u v", real=True)
sols = sp.solve([(sp.Matrix([u, v, -v])).dot(Av - Yv) - 27, u**2 + 2 * v**2 - 81], [u, v], dict=True)
Ds = sorted(tuple(Yv + sp.Matrix([s_[u], s_[v], -s_[v]])) for s_ in sols)
check("Q5 D = (-6,-2,4) or (10,2,0)", Ds == [(-6, -2, 4), (10, 2, 0)])
check("Q5 both tetrahedra are non-degenerate (volume 288)",
      all(abs(sp.simplify(sp.Matrix.hstack(B - Av, C - Av, sp.Matrix(D) - Av).det())) == 6 * 288 for D in Ds))

# ---------------------------------------------------------------- Q6 integrals
ok_i = ok_j = True
for k in range(1, 9):
    Ik = mp.quad(lambda q: q * (mp.sin(k * q) / mp.sin(q))**2, mp.linspace(0, mp.pi, k + 2))
    Jk = mp.quad(lambda q: q * mp.sin((2 * k - 1) * q) / mp.sin(q), mp.linspace(0, mp.pi, k + 2))
    ok_i &= abs(Ik - k * mp.pi**2 / 2) < 1e-20
    ok_j &= abs(Jk - mp.pi**2 / 2) < 1e-20
check("Q6 I_n = n pi^2/2, n = 1..8", ok_i)
check("Q6 J_n = pi^2/2, n = 1..8", ok_j)

# ---------------------------------------------------------------- Q7 concurrency
al, be = sp.symbols("alpha beta")
X = sp.Matrix([al * (1 - be), be * (1 - al)]) / (1 - al * be)   # coordinates in basis (AB, AD)
B_, D_, C_ = sp.Matrix([1, 0]), sp.Matrix([0, 1]), sp.Matrix([1, 1])
P_, R_, Q_ = sp.Matrix([al, 0]), sp.Matrix([0, be]), sp.Matrix([al, be])
cross = lambda p, q: sp.simplify(p[0] * q[1] - p[1] * q[0])
for name, U, W in [("BR", B_, R_), ("DP", D_, P_), ("CQ", C_, Q_)]:
    check(f"Q7 common point lies on {name}", cross(X - U, W - U) == 0)

# ---------------------------------------------------------------- Q8 cotangent sums
ok_id = ok_sum = ok_root = True
for n in range(1, 11):
    for th in (0.3, 1.1, 2.0, 2.9):
        rhs = math.sin(th)**(2 * n + 1) * sum((-1)**(n - r_) * comb(2 * n + 1, 2 * r_) / math.tan(th)**(2 * r_) for r_ in range(n + 1))
        ok_id &= abs(rhs - math.sin((2 * n + 1) * th)) < 1e-8
    poly = [(-1)**r_ * comb(2 * n + 1, 2 * r_) for r_ in range(n + 1)]
    mpr = [1 / mp.tan(k * mp.pi / (2 * n + 1))**2 for k in range(1, n + 1)]
    ok_root &= all(abs(mp.polyval(poly[::-1], z)) < 1e-15 * sum(abs(c_) * z**i for i, c_ in enumerate(poly)) for z in mpr)
    ok_sum &= (abs(sum(mpr) - mp.mpf(n * (2 * n - 1)) / 3) < 1e-20 and abs(sum(1 / z for z in mpr) - n * (2 * n + 1)) < 1e-20
               and abs(sum(1 + z for z in mpr) - mp.mpf(2 * n * (n + 1)) / 3) < 1e-20)
check("Q8 sin(2n+1)theta identity, n <= 10", ok_id)
check("Q8 cot^2(k pi/(2n+1)) are the roots, n <= 10", ok_root)
check("Q8 the three sums, n <= 10", ok_sum)

# ---------------------------------------------------------------- Q9 ellipse
ok_g = ok_d = True
for _ in range(300):
    e, l = random.uniform(0.05, 0.95), random.uniform(0.5, 3)
    al_ = random.uniform(0.05, 2 * math.pi - 0.05)
    S = np.array([1.3, 1.3])

    def pt(th):
        rr = l / (1 + e * math.cos(th))
        return S + rr * np.array([math.cos(th + math.pi / 4), math.sin(th + math.pi / 4)])

    dP = (pt(al_ + 1e-6) - pt(al_ - 1e-6)) / 2e-6
    num, den = math.sin(al_) - math.cos(al_) - e, math.sin(al_) + math.cos(al_) + e
    ok_g &= abs(dP[1] * den - dP[0] * num) < 1e-5 * np.linalg.norm(dP) * math.hypot(num, den)
    cen = S - (l * e / (1 - e * e)) * np.array([math.cos(math.pi / 4), math.sin(math.pi / 4)])
    Q = 2 * cen - pt(al_) - S
    be_ = math.atan2(Q[1], Q[0]) - math.pi / 4
    ok_d &= np.linalg.norm(pt(be_) - (2 * cen - pt(al_))) < 1e-9
    ok_d &= abs(math.tan(al_ / 2) * math.tan(be_ / 2) + (1 + e) / (1 - e)) < 1e-6 * (1 + e) / (1 - e)
check("Q9 gradient formula (numerical derivative, 300 cases)", ok_g)
check("Q9 tan(a/2) tan(b/2) = -(1+e)/(1-e) for ends of a diameter (300 cases)", ok_d)

# ---------------------------------------------------------------- Q10 rose loop and ellipse
av = 1.7
LC = integrate.quad(lambda q: math.hypot(4 * av * math.cos(2 * q), -8 * av * math.sin(2 * q)), -math.pi / 4, math.pi / 4)[0]
LE = integrate.quad(lambda q: math.hypot(2 * av * math.sin(q), av * math.cos(q)), 0, 2 * math.pi)[0]
check("Q10 perimeters equal", abs(LC - LE) < 1e-9)
AC = integrate.quad(lambda q: 0.5 * (4 * av * math.cos(2 * q))**2, -math.pi / 4, math.pi / 4)[0]
check("Q10 areas both 2 pi a^2", abs(AC - 2 * math.pi * av**2) < 1e-9 and abs(math.pi * 2 * av * av - AC) < 1e-9)

# ---------------------------------------------------------------- Q11 moving barrier (V = T = 1)
xb = lambda q: 75 / 32 - 4 * q + 2 * q**2
vb = lambda q: -4 + 4 * q
def next_hit(t0, x0, v_):
    """First time after t0 at which a particle at x0 with velocity v_ meets the barrier."""
    gap = lambda q: xb(q) - (x0 + v_ * (q - t0))
    grid = np.linspace(t0 + 1e-9, t0 + 2, 200001)
    i = int(np.argmax(gap(grid) <= 0))
    return optimize.brentq(gap, grid[i - 1], grid[i])


rebound = lambda t_, v_: vb(t_) - 0.5 * (v_ - vb(t_))   # massive barrier, e = 1/2
events = []
t1 = next_hit(0.0, 0.0, 1.0)
u1 = rebound(t1, 1.0)
events.append(("barrier", t1, u1))
tw = t1 - xb(t1) / u1
events.append(("wall", tw, -0.5 * u1))
t2_ = next_hit(tw, 0.0, -0.5 * u1)
events.append(("barrier", t2_, rebound(t2_, -0.5 * u1)))
check("Q11 first impact at 5T/8, speed after 11V/4",
      abs(events[0][1] - 0.625) < 1e-10 and abs(events[0][2] + 2.75) < 1e-9)
check("Q11 wall at 75T/88, then speed 11V/8",
      abs(events[1][1] - 75 / 88) < 1e-10 and abs(events[1][2] - 1.375) < 1e-9)
check("Q11 next barrier impact at 9T/8", abs(events[2][1] - 1.125) < 1e-10)

# ---------------------------------------------------------------- Q12 bowl (integrate the equations of motion)
m_, a_, g_ = 1.3, 0.7, 9.81
tq = sp.symbols("tq")
th = sp.Function("th")(tq)
Xb = sp.Function("X")(tq)
px, py = Xb + a_ * sp.cos(th), -a_ * sp.sin(th)
L = sp.Rational(1, 2) * 2 * m_ * Xb.diff(tq)**2 + sp.Rational(1, 2) * m_ * (px.diff(tq)**2 + py.diff(tq)**2) - m_ * g_ * py
eqs = [sp.diff(L.diff(q.diff(tq)), tq) - L.diff(q) for q in (Xb, th)]
acc = sp.solve(eqs, [Xb.diff(tq, 2), th.diff(tq, 2)])
thd, Xd, T0 = sp.symbols("thd Xd T0")
sub = lambda e_: sp.lambdify((T0, thd), e_.subs(th.diff(tq), thd).subs(th, T0), "math")
fX, fth = sub(acc[Xb.diff(tq, 2)]), sub(acc[th.diff(tq, 2)])
rhs = lambda q, s_: [s_[1], fth(s_[0], s_[1]), fX(s_[0], s_[1])]   # theta, theta', V_bowl
s0 = 1e-4
v0 = math.sqrt(2 * g_ * a_ * math.sin(s0)**3 / (3 * (3 - math.sin(s0)**2)))
sol = integrate.solve_ivp(rhs, (0, 1.0), [s0, 3 * v0 / (a_ * math.sin(s0)), v0], rtol=1e-11, atol=1e-13,
                          events=lambda q, s_: s_[0] - math.pi / 2, dense_output=True)
ok_m = ok_v = ok_R = True
for q in np.linspace(0, sol.t_events[0][0], 60)[1:]:
    thv, w_, V = sol.sol(q)
    sn = math.sin(thv)
    ok_m &= abs(3 * V - a_ * w_ * sn) < 1e-5
    ok_v &= abs(V * V - 2 * g_ * a_ * sn**3 / (3 * (3 - sn * sn))) < 1e-5
    if math.cos(thv) > 0.05:
        R = 2 * m_ * fX(thv, w_) / math.cos(thv)
        ok_R &= abs(R - 2 * m_ * g_ * sn * (9 - sn * sn) / (3 - sn * sn)**2) < 1e-4
check("Q12 3v = a theta' sin theta along the motion", ok_m)
check("Q12 v^2 = 2ga sin^3 / (3(3 - sin^2))", ok_v)
check("Q12 reaction 2mg sin(9 - sin^2)/(3 - sin^2)^2", ok_R)

# ---------------------------------------------------------------- Q13 disc (integrate)
for k in (1.28, 1.5, 3.0, 5.0):
    m_, b_, g_ = 1.0, 1.0, 9.81
    tension = lambda f_: k * m_ * g_ * max(math.pi * b_ - 2 * b_ * f_, 0) / (math.pi * b_)
    rhs = lambda q, s_: [s_[1], (2 * b_ * tension(s_[0]) - 2 * m_ * g_ * b_ * math.cos(s_[0])) / (6 * m_ * b_ * b_)]
    ev = lambda q, s_: s_[0] - math.pi / 2
    ev.terminal = True
    stop = lambda q, s_: s_[1]
    stop.terminal, stop.direction = True, -1
    sol = integrate.solve_ivp(rhs, (0, 50), [0, 0], events=[ev, stop], rtol=1e-11, atol=1e-13)
    reached = len(sol.t_events[0]) == 1
    w_ = sol.y[1, -1]
    R_up = 2 * m_ * g_ - m_ * 2 * b_ * w_**2 - tension(math.pi / 2)
    check(f"Q13 k = {k}: P reaches C with R = mg(10 - pi k)/3",
          reached and abs(R_up - m_ * g_ * (10 - math.pi * k) / 3) < 1e-6)
grid = np.linspace(1e-6, math.pi / 2, 100001)
check("Q13 (4/pi) f (1 - f/pi) >= sin f on [0, pi/2]", bool(np.all(4 / math.pi * grid * (1 - grid / math.pi) - np.sin(grid) > -1e-12)))

# ---------------------------------------------------------------- Q14 unwinding string
th_ = sp.symbols("theta", positive=True)
tq = sp.symbols("t")
q = sp.Function("q")(tq)
aa = sp.symbols("a", positive=True)
X = aa * sp.cos(q) + aa * q * sp.sin(q)
Yc = aa * sp.sin(q) - aa * q * sp.cos(q)
acc = sp.Matrix([X.diff(tq, 2), Yc.diff(tq, 2)])
along = sp.Matrix([-sp.sin(q), sp.cos(q)])
perp = sp.Matrix([sp.cos(q), sp.sin(q)])
check("Q14 acceleration along PQ = a q q'^2", sp.simplify(acc.dot(along) - aa * q * q.diff(tq)**2) == 0)
check("Q14 perpendicular = a q'^2 + a q q''", sp.simplify(acc.dot(perp) - aa * q.diff(tq)**2 - aa * q * q.diff(tq, 2)) == 0)
a_, m_, V_, lam = 1.3, 0.7, 2.1, 0.25
rhs = lambda u_, s_: [s_[1], -(1 / s_[0] + 2 * lam * s_[0]) * s_[1]**2]
ev = lambda u_, s_: s_[0] - math.pi
ev.terminal = True
sol = integrate.solve_ivp(rhs, (0, 100), [math.pi / 2, 2 * V_ / (math.pi * a_)], events=ev, rtol=1e-12, atol=1e-14)
thv, w_ = sol.y[:, -1]
check("Q14 theta' = V e^{lambda(pi^2/4 - theta^2)}/(a theta)",
      abs(w_ - V_ * math.exp(lam * (math.pi**2 / 4 - thv**2)) / (a_ * thv)) < 1e-9)
check("Q14 tension at pi = m V^2 e^{-3 lambda pi^2/2}/(pi a)",
      abs(m_ * a_ * thv * w_**2 - m_ * V_**2 * math.exp(-3 * lam * math.pi**2 / 2) / (math.pi * a_)) < 1e-9)

# ---------------------------------------------------------------- Q15 goat (a = 1)
F = lambda rr: math.pi * rr**2 / 4 if rr <= 1 else math.sqrt(rr**2 - 1) + math.pi * rr**2 / 4 - rr**2 * math.acos(1 / rr)
pts = rng.random((2_000_000, 2))
rad = np.hypot(pts[:, 0], pts[:, 1])
check("Q15 distribution function (Monte Carlo)", all(abs(np.mean(rad < rr) - F(rr)) < 2e-3 for rr in (0.4, 0.9, 1.1, 1.3)))
for rr in (0.5, 1.2, 1.38):
    d_ = (F(rr + 1e-6) - F(rr - 1e-6)) / 2e-6
    pdf = math.pi * rr / 2 if rr <= 1 else math.pi * rr / 2 - 2 * rr * math.acos(1 / rr)
    check(f"Q15 density at r = {rr}", abs(d_ - pdf) < 1e-5)
check("Q15 F(sqrt 2) = 1, median a sqrt(2/pi) < a", abs(F(math.sqrt(2) - 1e-12) - 1) < 1e-9 and abs(F(math.sqrt(2 / math.pi)) - 0.5) < 1e-12)
inner = integrate.quad(lambda q_: math.sqrt(1 - q_**2), 0.5, 1)[0] / (math.pi / 4)
check("Q15 tethered: 2/3 - sqrt3/(2 pi)", abs(inner - (2 / 3 - math.sqrt(3) / (2 * math.pi))) < 1e-12)

# ---------------------------------------------------------------- Q16 misprints
ok = True
for lam, p in ((3.0, 0.6), (0.7, 0.15), (8.0, 0.9)):
    qq = 1 - p
    for mm in range(0, 6):
        joint = [math.exp(-lam) * lam**(mm + j) / math.factorial(mm + j) * comb(mm + j, mm) * p**mm * qq**j for j in range(80)]
        tot = sum(joint)
        ok &= abs(tot - math.exp(-lam * p) * (lam * p)**mm / math.factorial(mm)) < 1e-12
        ok &= all(abs(joint[n_] / tot - (qq * lam)**n_ * math.exp(-qq * lam) / math.factorial(n_)) < 1e-12 for n_ in range(8))
check("Q16 posterior is Poisson((1-p) lambda); spotted count is Poisson(p lambda)", ok)

if FAILS:
    print(f"{len(FAILS)} check(s) FAILED")
    sys.exit(1)
print("All checks passed.")
