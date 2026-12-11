"""Independent checks of every numerical/algebraic answer in the 1991 STEP II mark scheme.

Run:  python3 1991/verify/verify_1991_S2.py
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
from scipy import integrate
from scipy.stats import norm

FAILS = []
random.seed(1991)
rng = np.random.default_rng(1991)
mp.mp.dps = 30


def check(name, cond):
    print(("PASS  " if cond else "FAIL  ") + name)
    if not cond:
        FAILS.append(name)


x, y, t, th, lam = sp.symbols("x y t theta lambda", real=True)

# ---------------------------------------------------------------- Q1 quadratics as multiples of squares
a_, b_, c_, k_ = sp.symbols("a b c k")
sq = sp.Poly(sp.expand(a_ * (x + k_) ** 2), x).all_coeffs()
check("Q1 a(x+k)^2 has b^2 - 4ac = 0", sp.simplify(sq[1] ** 2 - 4 * sq[0] * sq[2]) == 0)
f = 3 * x**2 + 4 * x
g = x**2 - 2
p = sp.Poly(f + lam * g, x).all_coeffs()
lams = sp.solve(sp.expand(p[1] ** 2 - 4 * p[0] * p[2]), lam)
check("Q1 lambda = -1, -2", sorted(lams) == [-2, -1])
check("Q1 f - g = 2(x+1)^2 and f - 2g = (x+2)^2",
      sp.expand(f - g - 2 * (x + 1) ** 2) == 0 and sp.expand(f - 2 * g - (x + 2) ** 2) == 0)
check("Q1 f = 4(x+1)^2 - (x+2)^2 (A=4, m=1, B=-1, n=2)", sp.expand(f - (4 * (x + 1) ** 2 - (x + 2) ** 2)) == 0)
check("Q1 g = 2(x+1)^2 - (x+2)^2 (C=2, D=-1)", sp.expand(g - (2 * (x + 1) ** 2 - (x + 2) ** 2)) == 0)
al = sp.symbols("alpha")
p2 = sp.Poly(f + lam * (x**2 + al), x).all_coeffs()
cond = sp.expand(p2[1] ** 2 - 4 * p2[0] * p2[2])      # = 16 - 4(3+lam) lam alpha
check("Q1 condition: alpha lam^2 + 3 alpha lam - 4 = 0", sp.expand(cond / -4 - (al * lam**2 + 3 * al * lam - 4)) == 0)
disc = sp.discriminant(al * lam**2 + 3 * al * lam - 4, lam)
alsol = [s for s in sp.solve(disc, al) if s != 0]
check("Q1 exactly one lambda: alpha = -16/9 (alpha = 0 gives none)", alsol == [sp.Rational(-16, 9)])
check("Q1 alpha=-16/9: lambda = -3/2 and f + lam g = (3/2)(x+4/3)^2",
      sp.solve((al * lam**2 + 3 * al * lam - 4).subs(al, sp.Rational(-16, 9)), lam) == [sp.Rational(-3, 2)]
      and sp.expand(f - sp.Rational(3, 2) * (x**2 - sp.Rational(16, 9)) - sp.Rational(3, 2) * (x + sp.Rational(4, 3)) ** 2) == 0)
check("Q1 lambda = -3 (leading coeff 0) is never a root", (al * lam**2 + 3 * al * lam - 4).subs(lam, -3) == -4)

# ---------------------------------------------------------------- Q2 hyperbola
s_, t_ = sp.symbols("s t")
H = 3 * y**2 - 10 * x * y + 3 * x**2 + 16 * y - 16 * x + 15
dydx = -sp.diff(H, x) / sp.diff(H, y)
grad = dydx.subs({x: s_, y: t_})
check("Q2 gradient (5t-3s+8)/(3t-5s+8)", sp.simplify(grad - (5 * t_ - 3 * s_ + 8) / (3 * t_ - 5 * s_ + 8)) == 0)
# intercept t - m s equals -(8t-8s+15)/(3t-5s+8) on the curve
icpt = sp.together(t_ - grad * s_ + (8 * t_ - 8 * s_ + 15) / (3 * t_ - 5 * s_ + 8))
num = sp.numer(icpt)
check("Q2 intercept: numerator is a multiple of the curve equation",
      sp.simplify(sp.expand(num) / sp.expand(H.subs({x: s_, y: t_}))).is_number)
# asymptotes: t = lam s + mu
for L, M, mslope, icp in ((3, -4, 3, -4), (sp.Rational(1, 3), sp.Rational(-4, 3), sp.Rational(1, 3), sp.Rational(-4, 3))):
    sub = sp.expand(H.subs({x: s_, y: L * s_ + M}))
    ok = sp.Poly(sub, s_).degree() <= 0
    lim_m = sp.limit(grad.subs(t_, L * s_ + M), s_, sp.oo)
    lim_c = sp.limit(-(8 * t_ - 8 * s_ + 15).subs(t_, L * s_ + M) / (3 * t_ - 5 * s_ + 8).subs(t_, L * s_ + M), s_, sp.oo)
    check(f"Q2 t = {L}s + {M}: s^2 and s terms vanish; tangent -> y = {mslope}x + {icp}", ok and lim_m == mslope and lim_c == icp)
check("Q2 angle of y=3x-4 with x-axis = angle of 3y=x-4 with y-axis", abs(math.atan(3) - (math.pi / 2 - math.atan(1 / 3))) < 1e-15)
check("Q2 centre (1,-1)", sp.solve([y - 3 * x + 4, 3 * y - x + 4], [x, y]) == {x: 1, y: -1})
X, Y = sp.symbols("X Y")
Hc = sp.expand(H.subs({x: X + 1, y: Y - 1}))
check("Q2 about the centre: 3X^2 - 10XY + 3Y^2 = 1", sp.expand(Hc - (3 * X**2 - 10 * X * Y + 3 * Y**2 - 1)) == 0)
P_, Q_ = sp.symbols("p q")
rot = sp.expand((3 * X**2 - 10 * X * Y + 3 * Y**2).subs({X: (P_ + Q_) / sp.sqrt(2), Y: (P_ - Q_) / sp.sqrt(2)}))
check("Q2 rotated: -2p^2 + 8q^2 = 1, transverse axis y = -x, other axis y = x - 2",
      sp.expand(rot - (-2 * P_**2 + 8 * Q_**2)) == 0)
# vertices on y = -x: X = -Y, 3X^2+10X^2+3X^2 = 16 X^2 = 1
check("Q2 vertices (1 +- 1/4, -1 -+ 1/4) lie on the curve",
      all(sp.simplify(H.subs({x: 1 + e, y: -1 - e})) == 0 for e in (sp.Rational(1, 4), sp.Rational(-1, 4))))

# ---------------------------------------------------------------- Q3 cyclic equations
xs, ys, zs, kk = sp.symbols("x y z k")
e1 = xs * ys + 1 - kk * ys
e2 = ys * zs + 1 - kk * zs
e3 = zs * xs + 1 - kk * xs
check("Q3 z*(1) + k*(2) gives xyz + k = (k^2-1) z", sp.expand(zs * e1 + kk * e2 - (xs * ys * zs + kk - (kk**2 - 1) * zs)) == 0)
check("Q3 x*(2) + k*(3) gives xyz + k = (k^2-1) x", sp.expand(xs * e2 + kk * e3 - (xs * ys * zs + kk - (kk**2 - 1) * xs)) == 0)
check("Q3 y*(3) + k*(1) gives xyz + k = (k^2-1) y", sp.expand(ys * e3 + kk * e1 - (xs * ys * zs + kk - (kk**2 - 1) * ys)) == 0)
ok = True
for _ in range(2000):        # random solutions with k = +-1: x, y = 1/(k-x), z = 1/(k-y)... must cycle
    k0 = random.choice([1, -1])
    x0 = Fr(random.randint(-50, 50), random.randint(1, 50))
    try:
        y0 = 1 / (k0 - x0)            # x + 1/y = k
        z0 = 1 / (k0 - y0)            # y + 1/z = k
        ok &= (z0 + 1 / x0 == k0) and (x0 * y0 * z0) ** 2 == 1 and x0 * y0 * z0 == -k0
    except ZeroDivisionError:
        pass
check("Q3 k = +-1: every chain closes, x^2y^2z^2 = 1, xyz = -k (2000 exact rational trials)", ok)
ok = True
for _ in range(500):          # for k^2 != 1 the chain does not close unless x = y = z
    k0 = Fr(random.randint(-30, 30), random.randint(1, 7))
    if k0 * k0 == 1:
        continue
    x0 = Fr(random.randint(-50, 50), random.randint(1, 50))
    try:
        y0 = 1 / (k0 - x0)
        z0 = 1 / (k0 - y0)
        if z0 + 1 / x0 == k0:
            ok &= (x0 == y0 == z0)
    except ZeroDivisionError:
        pass
check("Q3 k^2 != 1: chain closes only when x = y = z", ok)
xe, ye, ze = Fr(2), Fr(-1), Fr(1, 2)
check("Q3 example x=2, y=-1, z=1/2: x+1/y = y+1/z = z+1/x = 1, xyz = -1",
      xe + 1 / ye == ye + 1 / ze == ze + 1 / xe == 1 and xe * ye * ze == -1)

# ---------------------------------------------------------------- Q4 cos(2pi/5), cos(2pi/17)
phi = 2 * mp.pi / 5
yv = mp.cos(phi) + mp.cos(2 * phi)
check("Q4 2y^2 = 3y + 2 at phi = 2pi/5", abs(2 * yv**2 - 3 * yv - 2) < 1e-25)
check("Q4 y = -1/2", abs(yv + mp.mpf(1) / 2) < 1e-25)
ph = sp.symbols("phi")
expr = sp.expand_trig(2 * (sp.cos(ph) + sp.cos(2 * ph)) ** 2 - 3 * (sp.cos(ph) + sp.cos(2 * ph)) - 2)
check("Q4 symbolic: 2y^2-3y-2 = 0 at phi = 2pi/5 (sympy)", sp.simplify(expr.subs(ph, 2 * sp.pi / 5)) == 0)
the = 2 * mp.pi / 17
check("Q4 sum_{k=0}^{16} cos k theta = 0", abs(mp.fsum(mp.cos(k * the) for k in range(17))) < 1e-25)
z = mp.fsum(mp.cos(k * the) for k in (1, 2, 4, 8))
zp = mp.fsum(mp.cos(k * the) for k in (3, 5, 6, 7))
check("Q4 z = (sqrt17 - 1)/4", abs(z - (mp.sqrt(17) - 1) / 4) < 1e-25)
check("Q4 z + z' = -1/2 and z z' = -1", abs(z + zp + mp.mpf(1) / 2) < 1e-25 and abs(z * zp + 1) < 1e-25)
# the 32 half-products: each of cos(k theta), k = 1..8, appears exactly 4 times
cnt = {}
for a in (1, 2, 4, 8):
    for b in (3, 5, 6, 7):
        for m in (a + b, abs(a - b)):
            m = m % 17
            m = min(m, 17 - m)
            cnt[m] = cnt.get(m, 0) + 1
check("Q4 product z z': each cos(k theta), k=1..8, appears 4 times in the 32 half-terms", cnt == {k: 4 for k in range(1, 9)})
check("Q4 z > 0 (so the + root)", z > 0 and zp < 0)

# ---------------------------------------------------------------- Q5 Gregory's series (Siklos P22)
def I(k):
    return mp.quad(lambda u: mp.tan(u) ** k, [0, mp.pi / 4])


ok = True
for n in range(0, 9):
    rhs = (-1) ** n * (mp.log(2) / 2 + mp.fsum(mp.mpf(-1) ** m / (2 * m) for m in range(1, n + 1)))
    ok &= abs(I(2 * n + 1) - rhs) < 1e-20
check("Q5 integral of tan^(2n+1) formula, n = 0..8", ok)
check("Q5 recurrence I_{k+2} + I_k = 1/(k+1), k = 0..10", all(abs(I(k + 2) + I(k) - mp.mpf(1) / (k + 1)) < 1e-20 for k in range(11)))
ok = True
for n in range(0, 9):
    rhs = (-1) ** n * (mp.pi / 4 + mp.fsum(mp.mpf(-1) ** m / (2 * m - 1) for m in range(1, n + 1)))
    ok &= abs(I(2 * n) - rhs) < 1e-20
check("Q5 integral of tan^(2n) = (-1)^n (pi/4 + sum (-1)^m/(2m-1)), n = 0..8", ok)
check("Q5 bound 0 < I_k <= 1/(2(k-1)) (from I decreasing), k = 2..30",
      all(0 < I(k) <= mp.mpf(1) / (2 * (k - 1)) for k in range(2, 31)))
check("Q5 tan u <= 4u/pi on [0, pi/4] (convexity bound)", all(mp.tan(u) <= 4 * u / mp.pi + 1e-30 for u in mp.linspace(0, mp.pi / 4, 200)))
check("Q5 sums: ln2/2 and pi/4 (mpmath nsum)",
      abs(mp.nsum(lambda m: (-1) ** (m - 1) / (2 * m), [1, mp.inf]) - mp.log(2) / 2) < 1e-20
      and abs(mp.nsum(lambda m: (-1) ** (m - 1) / (2 * m - 1), [1, mp.inf]) - mp.pi / 4) < 1e-20)

# ---------------------------------------------------------------- Q6 integral inequalities
xx = np.linspace(0, np.pi / 2, 20001)
check("Q6 0 <= sin x <= x, cos x >= 1 - x^2/2, sin x >= x - x^3/6 on [0, pi/2]",
      np.all(np.sin(xx) <= xx + 1e-15) and np.all(np.sin(xx) >= 0) and np.all(np.cos(xx) >= 1 - xx**2 / 2 - 1e-15)
      and np.all(np.sin(xx) >= xx - xx**3 / 6 - 1e-15))
J1 = mp.quad(lambda u: u / (2 + mp.cos(u)) ** 2, [0, mp.mpf(1) / 10])
check("Q6 1/1800 <= J1 <= 1/1797", mp.mpf(1) / 1800 <= J1 <= mp.mpf(1) / 1797)
check("Q6 upper bound exact: int_0^{1/10} x/(3 - x^2/2)^2 dx = 1/1797",
      sp.integrate(x / (3 - x**2 / 2) ** 2, (x, 0, sp.Rational(1, 10))) == sp.Rational(1, 1797))
check("Q6 lower bound exact: int_0^{1/10} x/9 dx = 1/1800", sp.integrate(x / 9, (x, 0, sp.Rational(1, 10))) == sp.Rational(1, 1800))
check("Q6 the crude constant bound 200/599^2 * 1/200 exceeds 1/1797 (so the substitution is needed)",
      Fr(1, 200) * Fr(200, 599) ** 2 > Fr(1, 1797))
J2 = mp.quad(lambda u: u**2 / (1 - u + mp.sin(u)) ** 2, [0, mp.mpf(1) / 10])
check("Q6 1/3000 <= J2 <= 2/5999", mp.mpf(1) / 3000 <= J2 <= mp.mpf(2) / 5999)
check("Q6 exact: int_0^{1/10} x^2/(1 - x^3/6)^2 dx = 2/5999",
      sp.integrate(x**2 / (1 - x**3 / 6) ** 2, (x, 0, sp.Rational(1, 10))) == sp.Rational(2, 5999))
check("Q6 exact: int_0^{1/10} x^2 dx = 1/3000", sp.integrate(x**2, (x, 0, sp.Rational(1, 10))) == sp.Rational(1, 3000))

# ---------------------------------------------------------------- Q7 functional equations
X_, Y_ = sp.symbols("x y", positive=True)
Z_ = X_ * Y_ / (X_ + Y_ + 1)
check("Q7 dz/dx = (y^2+y)/(x+y+1)^2", sp.simplify(sp.diff(Z_, X_) - (Y_**2 + Y_) / (X_ + Y_ + 1) ** 2) == 0)
check("Q7 (y^2+y)/(x+y+1)^2 = z(z+1)/(x(x+1))", sp.simplify((Y_**2 + Y_) / (X_ + Y_ + 1) ** 2 - Z_ * (Z_ + 1) / (X_ * (X_ + 1))) == 0)
check("Q7 x = 1 gives z = y/(y+2), which covers (0,1)", sp.simplify(Z_.subs(X_, 1) - Y_ / (Y_ + 2)) == 0)
A_, B_ = sp.symbols("A B")
u = sp.symbols("u", positive=True)
gfun = lambda w: A_ * sp.log(w / (w + 1)) + B_
check("Q7 g' = A/(u(u+1)) so (u^2+u) g'(u) is constant", sp.simplify((u**2 + u) * sp.diff(gfun(u), u) - A_) == 0)
res = sp.simplify(sp.expand_log(gfun(X_) + gfun(Y_) - gfun(Z_), force=True))
check("Q7 g(x)+g(y)-g(z) = B, so (*) holds iff B = 0 (A arbitrary)", sp.simplify(res - B_) == 0)
check("Q7 h(x) = x/(x+1) satisfies h(z) = h(x) h(y)", sp.simplify(Z_ / (Z_ + 1) - X_ / (X_ + 1) * Y_ / (Y_ + 1)) == 0)
C_ = sp.symbols("C")
check("Q7 f = C ln x satisfies f(x)+f(y)=f(xy)", sp.simplify(sp.expand_log(C_ * sp.log(X_) + C_ * sp.log(Y_) - C_ * sp.log(X_ * Y_), force=True)) == 0)

# ---------------------------------------------------------------- Q8 quadratic ODEs
U = sp.symbols("U")
sols = sp.solve(U**2 + 2 * U * sp.sinh(x) - 1, U)
check("Q8 u = e^{-x} or -e^{x}",
      all(any(sp.simplify((s_ - r).rewrite(sp.exp)) == 0 for s_ in sols) for r in (sp.exp(-x), -sp.exp(x))))
y1 = 1 - sp.exp(-x)
check("Q8 y = 1 - e^{-x} solves (y')^2 + 2 y' sinh x - 1 = 0, y(0)=0, y'(0)=1>0",
      sp.simplify((sp.diff(y1, x) ** 2 + 2 * sp.diff(y1, x) * sp.sinh(x) - 1).rewrite(sp.exp)) == 0
      and y1.subs(x, 0) == 0 and sp.diff(y1, x).subs(x, 0) == 1)
y2 = 2 * sp.log(sp.cosh(x / 2))
r2 = sp.sinh(x) * sp.diff(y2, x) ** 2 + 2 * sp.diff(y2, x) - sp.sinh(x)
check("Q8 y = 2 ln cosh(x/2) solves sinh x y'^2 + 2y' - sinh x = 0, y(0) = 0",
      all(abs(float(r2.subs(x, v))) < 1e-12 for v in (-2.3, -0.7, 0.4, 1.1, 3.0)) and y2.subs(x, 0) == 0)
check("Q8 branches: (cosh x - 1)/sinh x = tanh(x/2), (-1-cosh x)/sinh x = -coth(x/2)",
      all(abs(float(((sp.cosh(x) - 1) / sp.sinh(x) - sp.tanh(x / 2)).subs(x, v))) < 1e-12
          and abs(float(((-1 - sp.cosh(x)) / sp.sinh(x) + sp.coth(x / 2)).subs(x, v))) < 1e-12 for v in (-1.5, 0.3, 2.2)))
check("Q8 y = 2 ln cosh(x/2) = ln((1 + cosh x)/2)",
      all(abs(float((y2 - sp.log((1 + sp.cosh(x)) / 2)).subs(x, v))) < 1e-12 for v in (-1, 0.5, 2)))

# ---------------------------------------------------------------- Q9 upper-triangular group mod 5
G = [(a, b, c) for a in range(1, 5) for b in range(5) for c in range(1, 5)]


def mul(P, Q):
    return (P[0] * Q[0] % 5, (P[0] * Q[1] + P[1] * Q[2]) % 5, P[2] * Q[2] % 5)


E = (1, 0, 1)
check("Q9 |G| = 80", len(G) == 80)
check("Q9 closure", all(mul(P, Q) in G for P in G for Q in G))
check("Q9 identity and inverses (a^-1, -b a^-1 c^-1, c^-1)",
      all(mul(P, (pow(P[0], -1, 5), (-P[1] * pow(P[0], -1, 5) * pow(P[2], -1, 5)) % 5, pow(P[2], -1, 5))) == E for P in G))
check("Q9 associativity (exhaustive)", all(mul(mul(P, Q), R) == mul(P, mul(Q, R)) for P in G for Q in G for R in G))
check("Q9 not commutative: [[1,1],[0,1]] and [[2,0],[0,1]]", mul((1, 1, 1), (2, 0, 1)) != mul((2, 0, 1), (1, 1, 1)))
S = [P for P in G if mul(P, P) == E]
check("Q9 12 elements with M^2 = I (1 of order 1, 11 of order 2)", len(S) == 12)
check("Q9 the 12 are: I, -I, and a = -c (b arbitrary): 10", sorted(S) == sorted([E, (4, 0, 4)] + [(1, b, 4) for b in range(5)] + [(4, b, 1) for b in range(5)]))
check("Q9 not a subgroup: 12 does not divide 80, and diag(1,-1)*[[1,1],[0,-1]] = [[1,1],[0,1]] has order 5",
      80 % 12 != 0 and mul((1, 0, 4), (1, 1, 4)) == (1, 1, 1) and (1, 1, 1) not in S)

# ---------------------------------------------------------------- Q10 shadow of a stick
ok = True
for _ in range(200):
    R = 1e3 * (1 + random.random())
    th0 = random.uniform(0.2, 1.4)
    ph0 = random.uniform(-1.2, 1.2)
    a = random.uniform(1, 2)
    h = random.uniform(0.01, 0.1)
    b = a + h
    n = np.array([0, math.cos(ph0), math.sin(ph0)])
    Sun = R * np.array([math.cos(th0), math.sin(th0), 0])
    if Sun @ n <= b:         # sun below the horizon: no shadow
        continue
    Tip = b * n
    lam_ = (a - Sun @ n) / (b - Sun @ n)     # point Sun + lam (Tip - Sun) on the plane r.n = a
    P = Sun + lam_ * (Tip - Sun)
    disp = P - a * n
    pred = R * h / (R * math.cos(ph0) * math.sin(th0) - b) * np.array(
        [-math.cos(th0), -math.sin(ph0) ** 2 * math.sin(th0), math.cos(ph0) * math.sin(ph0) * math.sin(th0)])
    ok &= np.allclose(disp, pred, rtol=1e-9, atol=1e-12) and abs(disp @ n) < 1e-9
check("Q10 shadow displacement formula (200 random configurations; displacement is horizontal)", ok)
th_, ph_, R_, a_s, h_ = sp.symbols("theta phi R a h", positive=True)
cc = R_ * sp.cos(ph_) * sp.sin(th_)
vec = -R_ * sp.Matrix([sp.cos(th_), sp.sin(th_), 0]) + cc * sp.Matrix([0, sp.cos(ph_), sp.sin(ph_)])
check("Q10 symbolic: -S + (S.n) n = R(-cos th, -sin^2 ph sin th, cos ph sin ph sin th)",
      sp.simplify(vec - R_ * sp.Matrix([-sp.cos(th_), -sp.sin(ph_) ** 2 * sp.sin(th_), sp.cos(ph_) * sp.sin(ph_) * sp.sin(th_)])) == sp.zeros(3, 1))

# ---------------------------------------------------------------- Q11 Ruritanian artillery
sv = sp.symbols("s", positive=True)          # s = sin^2(alpha)
D2 = sv * (1 - sv) + sv**2 / 4                 # (g/V^2)^2 * distance^2 at the top
check("Q11 D^2 at top = (V^4/g^2)(s - 3s^2/4), maximised at s = 2/3", sp.solve(sp.diff(D2, sv), sv) == [sp.Rational(2, 3)])
check("Q11 tan^2 alpha = 2, alpha = arctan sqrt2 = 54.7 deg", abs(math.degrees(math.atan(math.sqrt(2))) - 54.7356) < 1e-3)
check("Q11 max distance at the top = V^2/(g sqrt3)", D2.subs(sv, sp.Rational(2, 3)) == sp.Rational(1, 3))
al0 = math.atan(math.sqrt(2))
V, gg = 1.0, 1.0
T = 2 * V * math.sin(al0) / gg
tt = np.linspace(0, T, 200001)
r = np.hypot(V * math.cos(al0) * tt, V * math.sin(al0) * tt - gg * tt**2 / 2)
check("Q11 distance from the gun increases throughout the flight (no nearer approach on descent)", np.all(np.diff(r) > 0))
check("Q11 r.v = t(V^2 - 3/2 V g s t + g^2 t^2/2) has negative discriminant when sin^2 = 2/3", 9 / 4 * (2 / 3) - 2 < 0)
# brute force the gunners' true policy: maximise min distance on the descending branch
best = max(((min(np.hypot(V * math.cos(a) * tt2, V * math.sin(a) * tt2 - tt2**2 / 2)), a)
            for a in np.linspace(0.05, 1.5, 2901)
            for tt2 in [np.linspace(V * math.sin(a), 2 * V * math.sin(a), 400)]))
check("Q11 brute force: maximin over the descent is at alpha = arctan sqrt2", abs(best[1] - al0) < 1e-3)
check("Q11 distance monotonic iff sin(alpha) < 2 sqrt2/3: holds at the chosen angle", math.sin(al0) < 2 * math.sqrt(2) / 3)

# ---------------------------------------------------------------- Q12 elastic string with oscillating support
bb, nn, pp, tt_ = sp.symbols("b n p t", positive=True)
xsol = bb * nn / (nn**2 - pp**2) * (nn * sp.sin(pp * tt_) - pp * sp.sin(nn * tt_))
check("Q12 x(t) satisfies x'' = -n^2 (x - b sin pt)", sp.simplify(sp.diff(xsol, tt_, 2) + nn**2 * (xsol - bb * sp.sin(pp * tt_))) == 0)
check("Q12 x(0) = 0 and x'(0) = 0", xsol.subs(tt_, 0) == 0 and sp.simplify(sp.diff(xsol, tt_).subs(tt_, 0)) == 0)
ext = sp.simplify(xsol - bb * sp.sin(pp * tt_))
check("Q12 x - b sin pt = (bp/(n^2-p^2))(p sin pt - n sin nt)",
      sp.simplify(ext - bb * pp / (nn**2 - pp**2) * (pp * sp.sin(pp * tt_) - nn * sp.sin(nn * tt_))) == 0)
ok = True
for _ in range(300):
    n0 = random.uniform(1, 5)
    p0 = random.uniform(0.05, 0.95) * n0
    c0 = random.uniform(0.1, 2)
    b0 = random.uniform(0.01, 0.999) * (n0 - p0) * c0 / p0       # pb < (n-p)c
    ts = np.linspace(0, 200, 40001)
    extension = c0 + b0 * p0 / (n0**2 - p0**2) * (p0 * np.sin(p0 * ts) - n0 * np.sin(n0 * ts))
    ok &= np.all(extension > 0)
check("Q12 pb < (n-p)c keeps the string taut (300 random cases, t in [0,200])", ok)
# the condition is sufficient but not necessary: n = 2, p = 1 has max(2 sin 2t - sin t) < n + p = 3
n0, p0, c0 = 2.0, 1.0, 1.0
ts = np.linspace(0, 2 * np.pi, 2000001)          # period 2 pi since n/p = 2
Mx = np.max(n0 * np.sin(n0 * ts) - p0 * np.sin(p0 * ts))
b0 = 0.5 * ((n0 - p0) * c0 / p0 + c0 * (n0**2 - p0**2) / (p0 * Mx))   # between the two thresholds
mn = np.min(c0 + b0 * p0 / (n0**2 - p0**2) * (p0 * np.sin(p0 * ts) - n0 * np.sin(n0 * ts)))
check(f"Q12 condition sufficient, not necessary: n=2,p=1,c=1, max={Mx:.4f}<3, b={b0:.3f} > (n-p)c/p = 1 stays taut",
      Mx < 3 and b0 * p0 > (n0 - p0) * c0 and mn > 0)
n0, p0 = 3.0, 3.0 / math.sqrt(5)                 # incommensurate: sup(n sin nt - p sin pt) = n + p
ts = np.linspace(0, 4000, 4000001)
check("Q12 incommensurate n/p: sup(n sin nt - p sin pt) approaches n + p (so pb <= (n-p)c is then necessary)",
      np.max(n0 * np.sin(n0 * ts) - p0 * np.sin(p0 * ts)) > 0.999 * (n0 + p0))

# ---------------------------------------------------------------- Q13 rod and ring
m_, d_, k2, al_, xr, g_ = sp.symbols("m d k2 alpha x g", positive=True)
thv = sp.symbols("theta")
I_tot = m_ * k2 + al_ * m_ * xr**2
w2 = 2 * g_ * (m_ * d_ + al_ * m_ * xr) * sp.cos(thv) / I_tot          # energy from horizontal release
thdd = -g_ * (m_ * d_ + al_ * m_ * xr) * sp.sin(thv) / I_tot
check("Q13 theta'' = d(omega^2/2)/d theta", sp.simplify(sp.diff(w2 / 2, thv) - thdd) == 0)
F_need = al_ * m_ * (xr * w2 + g_ * sp.cos(thv))       # inward friction needed
N_need = al_ * m_ * (xr * thdd + g_ * sp.sin(thv))     # normal reaction
check("Q13 friction needed = alpha m g cos th (k^2+2xd+3 alpha x^2)/(k^2 + alpha x^2)",
      sp.simplify(F_need - al_ * m_ * g_ * sp.cos(thv) * (k2 + 2 * xr * d_ + 3 * al_ * xr**2) / (k2 + al_ * xr**2)) == 0)
check("Q13 normal reaction = alpha m g sin th (k^2 - xd)/(k^2 + alpha x^2)",
      sp.simplify(N_need - al_ * m_ * g_ * sp.sin(thv) * (k2 - xr * d_) / (k2 + al_ * xr**2)) == 0)
check("Q13 F/N = cot th (3 alpha x^2 + k^2 + 2xd)/(k^2 - xd): slip when mu tan th equals the given ratio",
      sp.simplify(F_need / N_need * sp.tan(thv) - (3 * al_ * xr**2 + k2 + 2 * xr * d_) / (k2 - xr * d_)) == 0)
# numerical integration of a rigid rod+ring from horizontal, compare slip angle
ok = True
for (mm, dd, kk2, aa, xx0, mu) in ((1, 0.5, 0.4, 0.3, 0.4, 0.5), (2, 0.3, 0.2, 1.0, 0.25, 0.8), (1, 0.6, 0.5, 0.5, 0.2, 0.3)):
    if kk2 <= xx0 * dd:
        continue
    Ri = (3 * aa * xx0**2 + kk2 + 2 * xx0 * dd) / (kk2 - xx0 * dd)
    th_pred = math.atan(Ri / mu)
    gv = 9.8
    def rhs(t_, z):
        return [z[1], -gv * (mm * dd + aa * mm * xx0) * math.sin(z[0]) / (mm * kk2 + aa * mm * xx0**2)]
    def slip(t_, z):
        F = aa * mm * (xx0 * z[1] ** 2 + gv * math.cos(z[0]))
        N = aa * mm * (xx0 * rhs(t_, z)[1] + gv * math.sin(z[0]))
        return mu * abs(N) - F
    slip.terminal = True
    sol = integrate.solve_ivp(rhs, [0, 10], [math.pi / 2, 0], events=slip, rtol=1e-11, atol=1e-12)
    ok &= len(sol.t_events[0]) == 1 and abs(sol.y_events[0][0][0] - th_pred) < 1e-6
check("Q13 simulated rigid motion: slip angle agrees with formula (3 cases)", ok)

# ---------------------------------------------------------------- Q14 boat aimed at B
alpha_, v_, h_ = 0.6, 1.3, 2.0


def boat(t_, z):
    xq, yq = z
    rr = math.hypot(xq, yq)
    return [-v_ * xq / rr, alpha_ * v_ - v_ * yq / rr]


def arrive(t_, z):
    return math.hypot(*z) - 1e-7
arrive.terminal = True
sol = integrate.solve_ivp(boat, [0, 100], [h_, 0.0], events=arrive, rtol=1e-12, atol=1e-14, dense_output=True)
check("Q14 crossing time h/(v(1-alpha^2)) (simulation, alpha=0.6)", abs(sol.t_events[0][0] - h_ / (v_ * (1 - alpha_**2))) < 1e-5)
ok = True
for tq in np.linspace(0.1, 0.9 * sol.t_events[0][0], 30):
    xq, yq = sol.sol(tq)
    thq = math.atan2(yq, xq)
    ok &= abs((xq / h_) ** alpha_ - 1 / (1 / math.cos(thq) + math.tan(thq))) < 1e-8
check("Q14 (x/h)^alpha = (sec th + tan th)^(-1) along the simulated path", ok)
sS, aS, hS, vS = sp.symbols("s alpha h v", positive=True)
check("Q14 int_0^oo e^{-s} cosh(alpha s) ds = 1/(1-alpha^2) (alpha = 0.1, 0.5, 0.9)",
      all(abs(mp.quad(lambda s0: mp.exp(-s0) * mp.cosh(a0 * s0), [0, mp.inf]) - 1 / (1 - mp.mpf(a0) ** 2)) < 1e-15 for a0 in (0.1, 0.5, 0.9)))
thS = sp.symbols("theta")
xth = hS * (1 / sp.cos(thS) + sp.tan(thS)) ** (-1 / aS)
check("Q14 x = h(sec+tan)^(-1/alpha) satisfies alpha dx/dtheta = -x sec theta",
      all(abs(float((aS * sp.diff(xth, thS) + xth / sp.cos(thS)).subs({aS: 0.37, hS: 1.7, thS: v}))) < 1e-12 for v in (0.1, 0.7, 1.3)))
check("Q14 tan th = sinh(alpha s) => sec + tan = e^{alpha s}, so x = h e^{-s}",
      all(abs(math.sqrt(1 + math.sinh(0.4 * s0) ** 2) + math.sinh(0.4 * s0) - math.exp(0.4 * s0)) < 1e-12 for s0 in (0.1, 1, 5)))
check("Q14 y = x tan th -> 0 as s -> oo because alpha < 1 (h e^{-s} sinh(alpha s) at s=60 tiny)", 2 * math.exp(-60) * math.sinh(0.6 * 60) < 1e-9)

# ---------------------------------------------------------------- Q15 expected walking distance
ok_p = ok_e = True
for m in range(2, 12):
    pairs = list(itertools.product(range(1, m + 1), repeat=2))
    for k in range(1, m):
        ok_p &= Fr(sum(1 for a, b in pairs if abs(a - b) == k), m * m) == Fr(2 * (m - k), m * m)
    ok_e &= Fr(sum(abs(a - b) for a, b in pairs), m * m) == Fr(m * m - 1, 3 * m)
check("Q15 P(|n1-n2|=k) = 2(m-k)/m^2 (exhaustive, m = 2..11)", ok_p)
check("Q15 E|n1-n2| = (m^2-1)/(3m) (exhaustive, m = 2..11)", ok_e)
check("Q15 m = 2: E(|n1-n2|+|n2-n3|) = 1 = 2(m^2-1)/(3m) (8 triples)",
      Fr(sum(abs(a - b) + abs(b - c) for a, b, c in itertools.product((1, 2), repeat=3)), 8) == 1)
ok = True
for m in (2, 3, 5):
    for r in (2, 3, 4):
        tot = Fr(sum(sum(abs(s[i] - s[i + 1]) for i in range(r - 1)) for s in itertools.product(range(1, m + 1), repeat=r)), m**r)
        ok &= tot == Fr((r - 1) * (m * m - 1), 3 * m)
check("Q15 E(sum of r-1 gaps) = (r-1)(m^2-1)/(3m) (exhaustive, small m, r)", ok)
ok = True
for m in (2, 3, 4, 6):
    for N in (0, 1, 2, 3):
        tot = Fr(0)
        for s in itertools.product(range(1, m + 1), repeat=N + 1):
            pos = 1
            for c in s:
                tot += abs(c - pos)
                pos = c
        ok &= tot / m ** (N + 1) == Fr(m - 1, 6 * m) * (2 * N * (m + 1) + 3 * m)
check("Q15 invigilator: E(distance)/d = (m-1)/(6m)[2N(m+1)+3m] (exhaustive)", ok)

# ---------------------------------------------------------------- Q16 reservoir
pS, QS, VS, uS = sp.symbols("p Q V u", positive=True)
usol = pS**2 * VS / (pS**2 + QS)
check("Q16 u = p^2 V/(p^2+Q) gives P(overflow) = p^2 (V/u - 1) = Q", sp.simplify(pS**2 * (VS / usol - 1) - QS) == 0)
# Monte Carlo of the two-day model
pq, Vq = 0.5, 1.0
Qq = 0.1
uq = pq**2 * Vq / (pq**2 + Qq)
M = 400000
r1 = rng.random(M) < pq
r2 = rng.random(M) < pq
t1 = rng.random(M)
t2 = 1 + rng.random(M)
over = np.zeros(M, bool)
# deficit after first rain (day 1) = V + u t1 - V; after second = V + u t2 - V*(rains so far)
n_before2 = r1.astype(int)
over |= r1 & (uq * t1 < 0)
over |= r2 & (Vq + uq * t2 - Vq * (n_before2 + 1) < 0)
check("Q16 simulation of the two-day model: P(overflow) = Q (Monte Carlo, 400k)", abs(over.mean() - Qq) < 0.003)
check("Q16 u lies in (V/2, V) exactly when 0 < Q < p^2", 0.5 < uq / Vq < 1)


def tail(nr, pr, K):
    return sum(math.comb(nr, j) * pr**j * (1 - pr) ** (nr - j) for j in range(K, nr + 1))


check("Q16 N ~ B(18,1/3): mean 6, variance 4", abs(18 / 3 - 6) < 1e-12 and abs(18 * (1 / 3) * (2 / 3) - 4) < 1e-12)
check("Q16 normal approx with continuity correction: P(N>=9) ~ 0.106 > 0.1, P(N>=10) ~ 0.040 < 0.1",
      abs((1 - norm.cdf(1.25)) - 0.1056) < 5e-4 and abs((1 - norm.cdf(1.75)) - 0.0401) < 5e-4)
check("Q16 exact binomial agrees: P(N>=9) = 0.108 > 0.1, P(N>=10) = 0.043: k = 9",
      tail(18, Fr(1, 3), 9) > Fr(1, 10) > tail(18, Fr(1, 3), 10))
check("Q16 (ii) N ~ B(36,1/6): mean 6, variance 5", abs(36 / 6 - 6) < 1e-12 and abs(36 * (1 / 6) * (5 / 6) - 5) < 1e-12)
check("Q16 (ii) continuous 90% point rises from 6+1.2816*2 = 8.56 to 6+1.2816*sqrt5 = 8.87 (higher)",
      abs(6 + norm.ppf(0.9) * 2 - 8.563) < 1e-3 and abs(6 + norm.ppf(0.9) * math.sqrt(5) - 8.866) < 1e-3)
check("Q16 (ii) exact: P(N>=9) = 0.133, P(N>=10) = 0.065: integer k still 9, but risk at k=9 rises from 0.043 to 0.065",
      tail(36, Fr(1, 6), 9) > Fr(1, 10) > tail(36, Fr(1, 6), 10) and tail(36, Fr(1, 6), 10) > tail(18, Fr(1, 3), 10))

if FAILS:
    print(f"{len(FAILS)} check(s) FAILED")
    sys.exit(1)
print("All checks passed.")
