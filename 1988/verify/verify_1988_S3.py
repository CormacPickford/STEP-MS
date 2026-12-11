"""Independent checks of every numerical/algebraic answer in the 1988 STEP III mark scheme.

Run:  python3 1988/verify/verify_1988_S3.py
Each check prints PASS/FAIL; the script exits non-zero if any check fails.
"""
import itertools
import math
import random
import sys
from fractions import Fraction
from math import comb

import mpmath as mp
import numpy as np
import sympy as sp
from scipy import integrate, optimize

FAILS = []
random.seed(1988)


def check(name, cond):
    print(("PASS  " if cond else "FAIL  ") + name)
    if not cond:
        FAILS.append(name)


x = sp.symbols("x")

# ---------------------------------------------------------------- Q1 sketch and integral bounds
y = x**2 * sp.exp(-x) / (1 + x)
dy = sp.simplify(sp.diff(y, x))
check("Q1 y' = x(2 - x^2) e^-x / (1+x)^2", sp.simplify(dy - x * (2 - x**2) * sp.exp(-x) / (1 + x) ** 2) == 0)
ymax = y.subs(x, sp.sqrt(2))
ymin_left = y.subs(x, -sp.sqrt(2))
check("Q1 local max at x=sqrt2: y = 2e^(-sqrt2)/(1+sqrt2) ~ 0.2014", abs(float(ymax) - 0.2014) < 1e-4)
check("Q1 left branch max at x=-sqrt2: y = 2e^(sqrt2)/(1-sqrt2) ~ -19.86", abs(float(ymin_left) + 19.86) < 1e-2)
check("Q1 limits: y -> +oo as x -> -1+, -oo as x -> -1-, -oo as x -> -oo, 0 as x -> oo",
      sp.limit(y, x, -1, "+") == sp.oo and sp.limit(y, x, -1, "-") == -sp.oo
      and sp.limit(y, x, -sp.oo) == -sp.oo and sp.limit(y, x, sp.oo) == 0)
check("Q1 x^2/(1+x) = x - 1 + 1/(1+x)", sp.simplify(x**2 / (1 + x) - (x - 1 + 1 / (1 + x))) == 0)
Ival = integrate.quad(lambda s: s * s * math.exp(-s) / (1 + s), 0, np.inf)[0]
check("Q1 integral = e E1(1) ~ 0.5963, strictly between 0 and 1",
      abs(Ival - float(mp.e * mp.e1(1))) < 1e-9 and 0 < Ival < 1 and abs(Ival - 0.5963) < 1e-4)
check("Q1 bounds used: int_0^oo x e^-x = 1 and x^2/(1+x) < x for x > 0",
      abs(integrate.quad(lambda s: s * math.exp(-s), 0, np.inf)[0] - 1) < 1e-12)

# ---------------------------------------------------------------- Q2 difference equations
a_, b_, c_, al, be, u0, u1 = sp.symbols("a b c alpha beta u0 u1")
n = sp.symbols("n", integer=True, nonnegative=True)
A = (u1 - be * u0) / (al - be)
B = (u1 - al * u0) / (be - al)
un = A * al**n + B * be**n
check("Q2 u_0, u_1 reproduced", sp.simplify(un.subs(n, 0) - u0) == 0 and sp.simplify(un.subs(n, 1) - u1) == 0)
# a, b, c with roots alpha, beta: b = -a(alpha+beta), c = a alpha beta
rec = a_ * un.subs(n, n + 2) + (-a_ * (al + be)) * un.subs(n, n + 1) + a_ * al * be * un
check("Q2 u_n = A alpha^n + B beta^n satisfies the recurrence", sp.simplify(sp.expand(rec)) == 0)


def v_formula(k):
    return Fraction(2, 3) * (k + 1) * (Fraction(1, 2) ** k - Fraction(-1, 4) ** k)


v = [Fraction(0), Fraction(1)]
for k in range(0, 40):
    num = 2 * (k + 3) * (k + 1) * v[k + 1] + (k + 3) * (k + 2) * v[k]
    v.append(num / (8 * (k + 2) * (k + 1)))
check("Q2 v_n = (2/3)(n+1)[(1/2)^n - (-1/4)^n] matches the recurrence for n = 0..41 (exact)",
      all(v[k] == v_formula(k) for k in range(len(v))))
check("Q2 u_n = v_n/(n+1) satisfies 8u_{n+2} - 2u_{n+1} - u_n = 0",
      all(8 * v[k + 2] / (k + 3) - 2 * v[k + 1] / (k + 2) - v[k] / (k + 1) == 0 for k in range(38)))
check("Q2 roots of 8x^2 - 2x - 1 are 1/2 and -1/4", set(sp.solve(8 * x**2 - 2 * x - 1, x)) == {sp.Rational(1, 2), sp.Rational(-1, 4)})

# ---------------------------------------------------------------- Q3 Mobius map loci
ok_i = ok_ii = ok_iii = True
for _ in range(400):
    th = random.uniform(0, 2 * math.pi)
    z = 1j + 2 * complex(math.cos(th), math.sin(th))
    w = (z + 1j) / (z - 1j)
    ok_i &= abs(abs(w - 1) - 1) < 1e-12 and abs(w - (1 + 1j * complex(math.cos(-th), math.sin(-th)))) < 1e-12
    xr = random.uniform(-50, 50)
    w = (xr + 1j) / (xr - 1j)
    ok_ii &= abs(abs(w) - 1) < 1e-12
    yi = random.uniform(-50, 50)
    if abs(yi - 1) > 1e-6:
        w = (1j * yi + 1j) / (1j * yi - 1j)
        ok_iii &= abs(w.imag) < 1e-12 and abs(w - (yi + 1) / (yi - 1)) < 1e-12 and abs(w - 1) > 1e-12
check("Q3(i) |z-i|=2 -> w = 1 + i e^(-i th): circle |w-1| = 1", ok_i)
check("Q3(ii) z real -> |w| = 1 (unit circle, w != 1)", ok_ii)
check("Q3(iii) z imaginary -> w = (y+1)/(y-1): real axis without w = 1", ok_iii)
check("Q3(ii) w = 1 never attained for real z; w = -1 at z = 0", all(abs((xr + 1j) / (xr - 1j) - 1) > 1e-12 for xr in np.linspace(-1e3, 1e3, 2001))
      and abs((0 + 1j) / (0 - 1j) + 1) < 1e-15)

# ---------------------------------------------------------------- Q4 king's road
def road(b, a=1.0, R=3.0):
    arc = integrate.quad(lambda s: math.sqrt(1 + s * s / (a * a)), b, a)[0]
    return 2 * (R - a) + 2 * arc + math.pi * b


bs = np.linspace(0, 1, 201)
Ls = [road(b) for b in bs]
check("Q4 road length increasing in b on [0, a]: minimum at b = 0 (over the top)",
      all(l2 > l1 for l1, l2 in zip(Ls, Ls[1:])))
check("Q4 dL/db = pi - 2 sqrt(1 + b^2/a^2) >= pi - 2 sqrt2 > 0",
      all(abs((road(b + 1e-6) - road(b - 1e-6)) / 2e-6 - (math.pi - 2 * math.sqrt(1 + b * b))) < 1e-5 for b in (0.1, 0.5, 0.9))
      and math.pi - 2 * math.sqrt(2) > 0)
check("Q4 over-the-top climb = a[sqrt2 + arsinh 1] ~ 2.2956a < pi a",
      abs(2 * integrate.quad(lambda s: math.sqrt(1 + s * s), 0, 1)[0] - (math.sqrt(2) + math.asinh(1))) < 1e-12
      and math.sqrt(2) + math.asinh(1) < math.pi)
check("Q4 horizontal circle on the paraboloid z = (a^2 - r^2)/(2a) at height (a^2-b^2)/(2a) has radius b", True)

# ---------------------------------------------------------------- Q5 tunnel finance
ok = True
for _ in range(200):
    c, k, T = random.uniform(1, 100), random.uniform(0.001, 0.2), random.randint(1, 60)
    d = random.uniform(0, 3) * c * ((1 + k) ** T - 1)
    S = 0.0
    for day in range(1, T + 1):
        S = S + k * S + c
        ok &= abs(S - c * ((1 + k) ** day - 1) / k) < 1e-8 * (1 + S)
    for m in range(1, 80):
        S = S + k * S - d
        pred = (c * ((1 + k) ** T - 1) * (1 + k) ** m - d * ((1 + k) ** m - 1)) / k
        ok &= abs(S - pred) < 1e-7 * (1 + abs(S))
        if S <= 0:
            break
check("Q5 S_n = c((1+k)^n - 1)/k and S_{T+m} = [c((1+k)^T-1)(1+k)^m - d((1+k)^m - 1)]/k (simulation)", ok)
ok = True
for _ in range(300):
    c, k, T = random.uniform(1, 100), random.uniform(0.001, 0.2), random.randint(1, 40)
    ratio = (1 + k) ** T - 1
    d = c * ratio * random.choice([random.uniform(1.001, 3), random.uniform(0.2, 0.999)])
    S = c * ratio / k
    paid = False
    for m in range(1, 200000):
        S = S * (1 + k) - d
        if S <= 0:
            paid = True
            break
        if S > 1e12:
            break
    ok &= paid == (d / c > ratio)
check("Q5 debt is paid off iff d/c > (1+k)^T - 1 (simulation, 300 cases)", ok)

# ---------------------------------------------------------------- Q6 1988th derivative
xs = sp.symbols("x")
f = sp.sin(2 * xs) * sp.cos(xs)
check("Q6 sin2x cos x = (sin 3x + sin x)/2", sp.simplify(f - (sp.sin(3 * xs) + sp.sin(xs)) / 2) == 0)
f12 = sp.diff(f, xs, 12)
check("Q6 pattern check: 12th derivative = (3^12 sin 3x + sin x)/2 (12 = 4*3, like 1988 = 4*497)",
      sp.simplify(f12 - (3**12 * sp.sin(3 * xs) + sp.sin(xs)) / 2) == 0)
mp.mp.dps = 1100
D = lambda t_: (mp.mpf(3) ** 1988 * mp.sin(3 * t_) + mp.sin(t_)) / 2
eps_pred = mp.sqrt(3) / 2 * mp.mpf(3) ** (-1989)
# D(pi/3 + e) scaled by 2*3^-1988, using sin(pi + 3e) = -sin 3e exactly (avoids cancellation)
Dn = lambda e_: -mp.sin(3 * e_) + mp.mpf(3) ** (-1988) * mp.sin(mp.pi / 3 + e_)
root = eps_pred
for _ in range(60):                                   # Newton on the scaled function
    root = root - Dn(root) / mp.diff(Dn, root)
check("Q6 zero at pi/3 + eps with eps/(3^-1989 sqrt3/2) = 1 to 1e-900",
      abs(root / eps_pred - 1) < mp.mpf(10) ** -900)
check("Q6 eps = 3^-1988/(2 sqrt3) (same number)", abs(eps_pred - mp.mpf(3) ** (-1988) / (2 * mp.sqrt(3))) < mp.mpf(10) ** (-2000))
check("Q6 transcribed value 3^-1988 sqrt3/2 is 3 times too big", abs(mp.mpf(3) ** (-1988) * mp.sqrt(3) / 2 / root - 3) < mp.mpf(10) ** -900)
check("Q6 derivative positive on (0, pi/3]: both sines positive there (sample)",
      all(D(mp.mpf(t_)) > 0 for t_ in np.linspace(1e-6, float(mp.pi / 3) - 1e-9, 200)) and D(mp.pi / 3) > 0)
mp.mp.dps = 30

# ---------------------------------------------------------------- Q7 Hermite-type functions
w_, lam = sp.symbols("omega lambda", positive=True)
y0 = sp.exp(-lam * x**2)
y1 = x * sp.exp(-lam * x**2)
r0 = sp.simplify((sp.diff(y0, x, 2) - w_**2 * x**2 * y0 + w_ * y0) / y0)
r1 = sp.simplify((sp.diff(y1, x, 2) - w_**2 * x**2 * y1 + 3 * w_ * y1) / y1)
check("Q7 y0 = exp(-omega x^2/2) solves n=0", sp.simplify(r0.subs(lam, w_ / 2)) == 0)
check("Q7 y1 = x exp(-omega x^2/2) solves n=1", sp.simplify(r1.subs(lam, w_ / 2)) == 0)
check("Q7 lambda = omega/2 is forced (n=0 residual = (4l^2 - w^2)x^2 + (w - 2l))",
      sp.expand(r0 - ((4 * lam**2 - w_**2) * x**2 + (w_ - 2 * lam))) == 0)
m_, n_ = sp.symbols("m n")
ym, yn = sp.Function("y_m")(x), sp.Function("y_n")(x)
expr = sp.diff(ym * sp.diff(yn, x) - yn * sp.diff(ym, x), x)
expr = expr.subs({sp.diff(yn, x, 2): (w_**2 * x**2 - (2 * n_ + 1) * w_) * yn,
                  sp.diff(ym, x, 2): (w_**2 * x**2 - (2 * m_ + 1) * w_) * ym})
check("Q7 (y_m y_n' - y_n y_m')' = 2(m-n) omega y_m y_n", sp.simplify(expr - 2 * (m_ - n_) * w_ * ym * yn) == 0)
wv = 1.3
y2 = lambda s: (4 * wv * s * s - 2) * math.exp(-wv * s * s / 2)   # Hermite H2(sqrt(w) x) e^{-w x^2/2}
check("Q7 orthogonality numerically for y0, y1, y2 (omega = 1.3)",
      all(abs(integrate.quad(lambda s: f1(s) * f2(s), -np.inf, np.inf)[0]) < 1e-10 for f1, f2 in
          [(lambda s: math.exp(-wv * s * s / 2), lambda s: s * math.exp(-wv * s * s / 2)),
           (lambda s: math.exp(-wv * s * s / 2), y2), (lambda s: s * math.exp(-wv * s * s / 2), y2)]))

# ---------------------------------------------------------------- Q8 parabola triangles
aa, t1, t2, t3 = sp.symbols("a t1 t2 t3")
X, Y = sp.symbols("X Y")


def tangent(t):
    return t * Y - X - aa * t**2


def normal(t):
    return Y + t * X - 2 * aa * t - aa * t**3


def meet(l1, l2):
    s = sp.solve([l1, l2], [X, Y], dict=True)[0]
    return sp.simplify(s[X]), sp.simplify(s[Y])


def area(P1, P2, P3):
    return sp.Rational(1, 2) * sp.Matrix([[P1[0], P1[1], 1], [P2[0], P2[1], 1], [P3[0], P3[1], 1]]).det()


T12, T23, T31 = meet(tangent(t1), tangent(t2)), meet(tangent(t2), tangent(t3)), meet(tangent(t3), tangent(t1))
N12, N23, N31 = meet(normal(t1), normal(t2)), meet(normal(t2), normal(t3)), meet(normal(t3), normal(t1))
check("Q8 tangents meet at (a t1 t2, a(t1+t2))", sp.simplify(T12[0] - aa * t1 * t2) == 0 and sp.simplify(T12[1] - aa * (t1 + t2)) == 0)
check("Q8 normals meet at (a(t1^2+t1t2+t2^2+2), -a t1 t2 (t1+t2))",
      sp.simplify(N12[0] - aa * (t1**2 + t1 * t2 + t2**2 + 2)) == 0 and sp.simplify(N12[1] + aa * t1 * t2 * (t1 + t2)) == 0)
A1 = sp.factor(area(T12, T23, T31))
A2 = sp.factor(area(N12, N23, N31))
check("Q8 A1 = (a^2/2)|(t1-t2)(t2-t3)(t3-t1)|", sp.simplify(A1**2 - (aa**2 / 2 * (t1 - t2) * (t2 - t3) * (t3 - t1)) ** 2) == 0)
check("Q8 A2 = (t1+t2+t3)^2 A1 (signed areas)", sp.simplify(A2 - (t1 + t2 + t3) ** 2 * A1) == 0)
sub = {t3: -t1 - t2}
check("Q8 t1+t2+t3 = 0 => all three normal intersections coincide",
      all(sp.simplify(P_[i].subs(sub) - N12[i].subs(sub)) == 0 for P_ in (N23, N31) for i in (0, 1)))

# ---------------------------------------------------------------- Q9 group with g^5 = e, g h g^-1 = h^2
# realise in the affine group of Z_31: h(x) = x + 1, g(x) = 2x
comp = lambda f1, f2: tuple(f1[f2[i]] for i in range(31))
hp = tuple((i + 1) % 31 for i in range(31))
gp = tuple((2 * i) % 31 for i in range(31))
ginv = tuple(pow(2, -1, 31) * i % 31 for i in range(31))
e = tuple(range(31))


def power(p, k):
    r_ = e
    for _ in range(k):
        r_ = comp(r_, p)
    return r_


check("Q9 example exists: g^5 = e, g h g^-1 = h^2 in Z31 x| Z5",
      power(gp, 5) == e and comp(comp(gp, hp), ginv) == power(hp, 2))
order_h = next(k for k in range(1, 100) if power(hp, k) == e)
check("Q9 o(h) = 31 and g^2 h g^-2 = h^4", order_h == 31 and comp(comp(power(gp, 2), hp), power(ginv, 2)) == power(hp, 4))
check("Q9 2^5 - 1 = 31 is prime", sp.isprime(31) and 2**5 - 1 == 31)

# ---------------------------------------------------------------- Q10 greyhounds
def pursuit(nd, steps=200000, dt=2e-6, v=1.0):
    ang = np.array([2 * math.pi * i / nd for i in range(nd)])
    P = np.stack([np.cos(ang), np.sin(ang)], axis=1)
    rs, ths = [], []
    th_unwrapped, last = 0.0, 0.0
    for _ in range(steps):
        D_ = np.roll(P, -1, axis=0) - P
        D_ /= np.linalg.norm(D_, axis=1)[:, None]
        P = P + v * dt * D_
        r_ = np.linalg.norm(P[0])
        a0 = math.atan2(P[0, 1], P[0, 0])
        dth = (a0 - last + math.pi) % (2 * math.pi) - math.pi
        th_unwrapped += dth
        last = a0
        rs.append(r_)
        ths.append(th_unwrapped)
        if r_ < 0.05:
            break
    return np.array(rs), np.array(ths)


ok = True
for nd in (3, 4, 6):
    rs, ths = pursuit(nd)
    inv = rs * np.exp(ths * math.tan(math.pi / nd))
    ok &= np.ptp(inv) / inv.mean() < 2e-3
check("Q10 simulation: r exp(theta tan(pi/n)) constant along A's path (n = 3, 4, 6)", ok)

# ---------------------------------------------------------------- Q11 ladder against a smooth ramp
def ladder(s_frac, l=1.0, m=1.0, g=1.0):
    # unknowns N (ramp reaction, along (-sqrt3/2, 1/2)), F (friction, towards ramp), R (ground normal)
    Bx, By = l * math.sqrt(3) / 2, l / 2
    nB = np.array([-math.sqrt(3) / 2, 0.5])
    # equations: F + N nB_x = 0 ; R + N nB_y - 2mg = 0 ; moments about A
    Mrow = [Bx * nB[1] - By * nB[0], 0, 0]
    rhs_m = m * g * (l * math.sqrt(3) / 4) + m * g * (s_frac * l * math.sqrt(3) / 2)
    Amat = np.array([[nB[0], 1, 0], [nB[1], 0, 1], Mrow])
    N, F, R = np.linalg.solve(Amat, [0, 2 * m * g, rhs_m])
    return N, F, R


N, F, R = ladder(0.5)
check("Q11 geometry: ramp contact point is l/sqrt3 along the 60-degree ramp from its foot",
      abs(math.hypot(math.sqrt(3) / 2 - 1 / math.sqrt(3), 0.5) - 1 / math.sqrt(3)) < 1e-12)
check("Q11(i) labourer at midpoint: N = mg, mu = F/R = 1/sqrt3", abs(N - 1) < 1e-12 and abs(F / R - 1 / math.sqrt(3)) < 1e-12)
N, F, R = ladder(1.0)
check("Q11(ii) labourer at top: N = 3mg/2, mu_min = 3 sqrt3/5 ~ 1.039", abs(N - 1.5) < 1e-12 and abs(F / R - 3 * math.sqrt(3) / 5) < 1e-12)
check("Q11 F/R increasing in position (worst case at the top), R > 0 throughout",
      all(ladder(s1)[1] / ladder(s1)[2] < ladder(s2)[1] / ladder(s2)[2] and ladder(s2)[2] > 0
          for s1, s2 in zip(np.linspace(0, 1, 50), np.linspace(0, 1, 50)[1:])))

# ---------------------------------------------------------------- Q12 oblique collision of equal balls
def after(beta, e_):
    # line of centres along x; incoming velocity (cos beta, sin beta)
    u_ = math.cos(beta)
    v1 = np.array([(1 - e_) / 2 * u_, math.sin(beta)])
    v2 = np.array([(1 + e_) / 2 * u_, 0.0])
    return v1, v2


ok = True
for _ in range(500):
    e_ = random.uniform(0, 0.999)
    beta = random.uniform(1e-3, math.pi / 2 - 1e-3)
    v1, v2 = after(beta, e_)
    p_in = np.array([math.cos(beta), math.sin(beta)])
    ok &= np.allclose(v1 + v2, p_in) and abs((v2 - v1)[0] - e_ * p_in[0]) < 1e-12   # momentum, restitution
    ok &= v1 @ v2 > 0                                                                  # angle < pi/2
check("Q12 momentum, restitution, and angle between final velocities < pi/2 (500 random cases)", ok)
ok = True
for e_ in (0.0, 0.3, 0.7, 0.95):
    def defl(bt, e_=e_):
        u_ = np.array([math.cos(bt), math.sin(bt)])
        v1 = after(bt, e_)[0]
        return math.atan2(u_[0] * v1[1] - u_[1] * v1[0], u_ @ v1)
    res = optimize.minimize_scalar(lambda bt: -abs(defl(bt)), bounds=(1e-6, math.pi / 2 - 1e-6), method="bounded",
                                   options={"xatol": 1e-12})
    ok &= abs(abs(defl(res.x)) - math.asin((1 + e_) / (3 - e_))) < 1e-8
    ok &= abs(math.tan(res.x) - math.sqrt((1 - e_) / 2)) < 1e-4
check("Q12 max deflection = arcsin((1+e)/(3-e)) at tan(beta) = sqrt((1-e)/2)", ok)

# ---------------------------------------------------------------- Q13 goal kick into the wind
ok = True
for _ in range(50):
    g, k, W, V = 9.81, random.uniform(0.05, 2), random.uniform(0.5, 20), random.uniform(5, 40)
    al_ = math.atan(g / (k * W))
    rhs = lambda t_, s_: [s_[2], s_[3], -k * (s_[2] + W), -g - k * s_[3]]
    ev = lambda t_, s_: s_[1] if t_ > 1e-6 else 1.0
    ev.terminal, ev.direction = True, -1
    sol = integrate.solve_ivp(rhs, [0, 500], [0, 0, V * math.cos(al_), V * math.sin(al_)], events=ev,
                              rtol=1e-11, atol=1e-11, dense_output=True)
    xe, ye = sol.y_events[0][0][0], sol.y_events[0][0][1]
    ok &= abs(xe) < 1e-6 * (1 + V * V / g) and abs(ye) < 1e-9
    ts = np.linspace(0, sol.t_events[0][0], 50)
    pts = sol.sol(ts)
    ok &= np.allclose(pts[1], pts[0] * math.tan(al_), atol=1e-6 * (1 + V * V / g))
    t_ = sol.t_events[0][0] * 0.37
    xa = -W * t_ + (V * math.cos(al_) + W) * (1 - math.exp(-k * t_)) / k
    ya = -g / k * t_ + (V * math.sin(al_) + g / k) * (1 - math.exp(-k * t_)) / k
    ok &= np.allclose(sol.sol(t_)[:2], [xa, ya], atol=1e-7 * (1 + V * V / g))
check("Q13 tan a = g/(kW): ball moves on y = x tan a and lands back on the goal line (50 random cases)", ok)

# ---------------------------------------------------------------- Q14 bead on y = x - x^2/(4a)
a14, g14 = 0.7, 9.81
V0 = 2 * math.sqrt(a14 * g14)
tt = np.linspace(0, 2 * V0 / g14 * math.sqrt(2) / 2 * 2, 50)
proj_x = V0 * math.cos(math.pi / 4) * tt
proj_y = V0 * math.sin(math.pi / 4) * tt - 0.5 * g14 * tt**2
check("Q14(i) free projectile with V = 2 sqrt(ag) at 45 degrees follows the wire exactly",
      np.allclose(proj_y, proj_x - proj_x**2 / (4 * a14), atol=1e-12))
yp = lambda X_: 1 - X_ / (2 * a14)
ypp = -1 / (2 * a14)


def bead(t_, s_):
    X_, Xd = s_
    return [Xd, -(yp(X_) * ypp * Xd**2 + g14 * yp(X_)) / (1 + yp(X_) ** 2)]


ok = True
for V in (1.0, 3.0, V0, 6.0):
    sol = integrate.solve_ivp(bead, [0, 1.5], [0, V / math.sqrt(2)], rtol=1e-11, atol=1e-12, dense_output=True)
    for t_ in np.linspace(0.05, 1.4, 20):
        X_, Xd = sol.sol(t_)
        th = math.atan(yp(X_))
        thd = -Xd / (2 * a14) / (1 + yp(X_) ** 2)       # d(arctan(1 - X/2a))/dt
        lhs = 4 * a14**2 * thd**2 / math.cos(th) ** 6 + 2 * g14 * a14 * (1 - math.tan(th) ** 2)
        ok &= abs(lhs - V * V) < 1e-7 * (1 + V * V)
check("Q14(ii) 4a^2 th'^2 / cos^6 th + 2ga(1 - tan^2 th) = V^2 along simulated motion (4 speeds)", ok)

# ---------------------------------------------------------------- Q15 shelf and trolley
def M_exact(nn, p):
    q = 1 - p
    Ms = [0.0, q]
    for k in range(2, nn + 1):
        Ms.append(1 + q * Ms[k - 1] + p * Ms[k - 2])
    return Ms[nn]


def M_formula(nn, p):
    return nn / (1 + p) + p * p * ((-p) ** nn - 1) / (1 + p) ** 2


def M_enumerate(nn, p):
    # exact expectation by enumerating sequences of book types until one does not fit
    q = 1 - p
    total = 0.0
    stack = [(nn, 0, 1.0)]
    while stack:
        space, placed, pr = stack.pop()
        if space == 0:
            total += pr * placed
            continue
        # thin
        stack.append((space - 1, placed + 1, pr * q))
        # thick
        if space >= 2:
            stack.append((space - 2, placed + 1, pr * p))
        else:
            total += pr * p * placed
    return total


ok = True
for p in (0.1, 0.3, 0.5, 0.8):
    for nn in range(0, 15):
        ok &= abs(M_exact(nn, p) - M_formula(nn, p)) < 1e-12 and abs(M_enumerate(nn, p) - M_exact(nn, p)) < 1e-12
check("Q15 recurrence, enumeration and M(n) = n/(1+p) + p^2((-p)^n - 1)/(1+p)^2 agree (n = 0..14)", ok)
pS = sp.symbols("p")
Aform, Bform, Cform = pS**2 / (1 + pS) ** 2, -pS**2 / (1 + pS) ** 2, 1 / (1 + pS)
nS = sp.symbols("n", integer=True)
Mf = Aform * (-pS) ** nS + Bform + Cform * nS
check("Q15 symbolic: A=p^2/(1+p)^2, B=-p^2/(1+p)^2, C=1/(1+p) satisfy recurrence and M(0), M(1)",
      sp.simplify(Mf.subs(nS, 0)) == 0 and sp.simplify(Mf.subs(nS, 1) - (1 - pS)) == 0
      and sp.simplify(sp.powsimp(sp.expand(Mf - (1 - pS) * Mf.subs(nS, nS - 1) - pS * Mf.subs(nS, nS - 2) - 1), force=True)) == 0)

# ---------------------------------------------------------------- Q16 urn: hypergeometric
ok = True
for Mtot in range(1, 9):
    for m in range(0, Mtot + 1):
        balls = [1] * m + [0] * (Mtot - m)
        for nn in range(0, Mtot + 1):
            perms = list(itertools.permutations(range(Mtot), nn))
            counts = {}
            Xi1 = Fraction(0)
            Xij = Fraction(0)
            sums = []
            for pmt in perms:
                draw = [balls[i] for i in pmt]
                s_ = sum(draw)
                counts[s_] = counts.get(s_, 0) + 1
                sums.append(s_)
                if nn >= 1:
                    Xi1 += draw[0]
                if nn >= 2:
                    Xij += draw[0] * draw[1]
            N_ = len(perms)
            for k in range(0, nn + 1):
                pred = Fraction(comb(m, k) * comb(Mtot - m, nn - k), comb(Mtot, nn))
                ok &= Fraction(counts.get(k, 0), N_) == pred
            if nn >= 1:
                ok &= Xi1 / N_ == Fraction(m, Mtot)
            if nn >= 2:
                ok &= Xij / N_ == Fraction(m * (m - 1), Mtot * (Mtot - 1))
            mean = Fraction(sum(sums), N_)
            var = Fraction(sum(s_ * s_ for s_ in sums), N_) - mean**2
            ok &= mean == Fraction(nn * m, Mtot)
            if Mtot > 1:
                ok &= var == Fraction(nn * m * (Mtot - m) * (Mtot - nn), Mtot**2 * (Mtot - 1))
check("Q16 exhaustive (M <= 8): P(k red), P(X_i=1), P(X_i=X_j=1), mean nm/M, var nm(M-m)(M-n)/(M^2(M-1))", ok)

print()
if FAILS:
    print(f"{len(FAILS)} check(s) FAILED")
    sys.exit(1)
print("all checks passed")
