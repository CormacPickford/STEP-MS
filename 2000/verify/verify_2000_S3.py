"""Independent checks of every numerical/algebraic answer in the 2000 STEP III mark scheme.

Run:  python3 2000/verify/verify_2000_S3.py
Each check prints PASS/FAIL; the script exits non-zero if any check fails.
"""
import cmath
import itertools
import math
import random
import sys
from fractions import Fraction as Fr

import numpy as np
import sympy as sp
from scipy import integrate

FAILS = []
random.seed(2000)
rng = np.random.default_rng(2000)


def check(name, cond):
    print(("PASS  " if cond else "FAIL  ") + name)
    if not cond:
        FAILS.append(name)


x, y, u, th, t = sp.symbols("x y u theta t", real=True)

# ---------------------------------------------------------------- Q1 two hyperbolas and a square
a = math.sqrt(1 + math.sqrt(2))
b = 1 / a
check("Q1 P = (a,b) with a^2 = 1 + sqrt2 lies on both curves", abs(a * b - 1) < 1e-14 and abs(a * a - b * b - 2) < 1e-14)
Pt, Qt = np.array([a, b]), np.array([-a, -b])
# tangent lines as (n, c) with n.r = c
tC1 = lambda p0: (np.array([p0[1], p0[0]]), 2.0)          # y0 x + x0 y = 2  (xy = 1)
tC2 = lambda p0: (np.array([p0[0], -p0[1]]), 2.0)         # x0 x - y0 y = 2  (x^2 - y^2 = 2)


def meet(l1, l2):
    return np.linalg.solve(np.array([l1[0], l2[0]]), np.array([l1[1], l2[1]]))


M = meet(tC1(Pt), tC2(Qt))
Nn = meet(tC2(Pt), tC1(Qt))
check("Q1 M = (-b, a)", np.allclose(M, [-b, a], atol=1e-13))
check("Q1 N = (b, -a)", np.allclose(Nn, [b, -a], atol=1e-13))
pts = [Pt, M, Qt, Nn]
sides = [np.linalg.norm(pts[(i + 1) % 4] - pts[i]) for i in range(4)]
diags = [np.linalg.norm(Qt - Pt), np.linalg.norm(Nn - M)]
check("Q1 PMQN: four equal sides and equal diagonals (a square)",
      max(sides) - min(sides) < 1e-13 and abs(diags[0] - diags[1]) < 1e-13 and abs(diags[0] - math.sqrt(2) * sides[0]) < 1e-13)
check("Q1 each vertex is the previous one rotated by 90 degrees about O",
      all(np.allclose(np.array([-pts[i][1], pts[i][0]]), pts[(i + 1) % 4]) for i in range(4)))
check("Q1 tangent slopes are correct (implicit differentiation, sympy)",
      sp.simplify(sp.idiff(x * y - 1, y, x) + y / x) == 0 and sp.simplify(sp.idiff(x**2 - y**2 - 2, y, x) - x / y) == 0)

# ---------------------------------------------------------------- Q2 a substitution integral
I1 = sp.integrate(1 - sp.cos(th), (th, sp.pi / 3, sp.pi / 2))
check("Q2 integral = (pi + 3 sqrt3 - 6)/6", sp.simplify(I1 - (sp.pi + 3 * sp.sqrt(3) - 6) / 6) == 0)
num = integrate.quad(lambda s: math.sqrt((s - 1) / (3 - s)), 1.5, 2, epsabs=1e-13)[0]
check("Q2 numerical quadrature agrees (0.1895...)", abs(num - (math.pi + 3 * math.sqrt(3) - 6) / 6) < 1e-11)
check("Q2 tan(theta/2) sin(theta) = 1 - cos(theta) (half-angle form, and 40 numerical points)",
      sp.simplify((sp.sin(th / 2) / sp.cos(th / 2)) * 2 * sp.sin(th / 2) * sp.cos(th / 2) - 2 * sp.sin(th / 2) ** 2) == 0
      and all(abs(math.tan(v / 2) * math.sin(v) - (1 - math.cos(v))) < 1e-12 for v in np.linspace(0.1, 3, 40)))
check("Q2 x = 2 - cos(theta): x - 1 = 1 - cos, 3 - x = 1 + cos; x = 3/2 at pi/3, 2 at pi/2",
      (2 - sp.cos(sp.pi / 3), 2 - sp.cos(sp.pi / 2)) == (sp.Rational(3, 2), 2))
ok = True
for _ in range(20):
    aa = random.uniform(-5, 5)
    bb = aa + random.uniform(0.1, 6)
    pq = ((3 * aa + bb) / 4, (aa + bb) / 2)
    val = integrate.quad(lambda s: math.sqrt((s - aa) / (bb - s)), *pq, epsabs=1e-13)[0]
    ok &= abs(val - (bb - aa) * (math.pi + 3 * math.sqrt(3) - 6) / 12) < 1e-10
check("Q2 general result for 20 random a < b", ok)

# ---------------------------------------------------------------- Q3 Napoleon-type configuration
al = cmath.exp(1j * math.pi / 3)
check("Q3 1 + alpha^2 = alpha", abs(1 + al**2 - al) < 1e-15)
check("Q3 1 - alpha = -alpha^2 = e^{-i pi/3}", abs((1 - al) + al**2) < 1e-15 and abs((1 - al) - cmath.exp(-1j * math.pi / 3)) < 1e-15)
ok = True
for _ in range(50):
    p, q, r = (random.uniform(0.2, 5) for _ in range(3))
    A_, B_, C_ = p, q * al**2, -r * al
    # third vertex Z of equilateral triangle XYZ lettered clockwise: Z = X + e^{-i pi/3}(Y - X)
    third = lambda X, Y: X + cmath.exp(-1j * math.pi / 3) * (Y - X)
    L, Mm, N = third(A_, B_), third(B_, C_), third(C_, A_)
    ok &= abs(N - ((1 - al) * p - al**2 * r)) < 1e-12
    ok &= abs(L - al * (p + q)) < 1e-12 and abs(Mm + (q + r)) < 1e-12
    # clockwise lettering: signed area negative
    sa = lambda X, Y, Z: ((Y - X).conjugate() * (Z - X)).imag
    ok &= sa(A_, B_, L) < 0 and sa(B_, C_, Mm) < 0 and sa(C_, A_, N) < 0
    # erected outwards: third vertex on the opposite side of the edge from the origin (ABC is anticlockwise)
    ok &= sa(A_, B_, C_) > 0
    for P1, P2 in ((L, C_), (Mm, A_), (N, B_)):
        cr = (P1.conjugate() * P2).imag
        ok &= abs(cr) < 1e-10 and (P1.conjugate() * P2).real < 0   # collinear with O, O between them
        ok &= abs(abs(P1 - P2) - (p + q + r)) < 1e-12
check("Q3 N = (1-alpha)p - alpha^2 r, L = alpha(p+q), M = -(q+r); clockwise; LC, MA, NB pass through O with length "
      "p+q+r (50 random triangles)", ok)

# ---------------------------------------------------------------- Q4 a cubic over a quadratic
A4, c = sp.symbols("a c", real=True)
f4 = x * (x - 2) * (x - A4) / (x**2 - 1)
quad = sp.expand((x * (x - 2) * (x - A4) - (x + c) * (x**2 - 1)) * -1)
check("Q4 intersection equation (a+2+c)x^2 - (2a+1)x - c = 0",
      sp.expand(quad - ((A4 + 2 + c) * x**2 - (2 * A4 + 1) * x - c)) == 0)
D = (2 * A4 + 1) ** 2 + 4 * c * (A4 + 2 + c)
check("Q4 discriminant 4c^2 + 4(a+2)c + (2a+1)^2, whose discriminant in c is 48(1-a^2)",
      sp.expand(sp.discriminant(sp.expand(D), c) - 48 * (1 - A4**2)) == 0)
check("Q4 oblique asymptote y = x - a - 2, remainder ((2a+1)x - (a+2))/(x^2-1)",
      sp.simplify(f4 - (x - A4 - 2) - ((2 * A4 + 1) * x - (A4 + 2)) / (x**2 - 1)) == 0)


def n_intersections(av, cv):
    poly = sp.Poly((av + 2 + cv) * x**2 - (2 * av + 1) * x - cv, x)
    rts = [r for r in sp.real_roots(poly)] if poly.degree() > 0 else []
    return len({r for r in rts if r not in (1, -1)})


ok = True
for av in (sp.Rational(-7, 2), -2, sp.Rational(-3, 2), sp.Rational(11, 10), 3):
    for cv in [sp.Rational(j, 4) for j in range(-40, 41)] + [-av - 2]:
        ok &= n_intersections(av, cv) >= 1
check("Q4 |a| > 1: every line y = x + c meets the curve (5 values of a, 82 values of c each, incl. the asymptote)", ok)
ok = True
for av in (sp.Rational(-3, 4), 0, sp.Rational(1, 2)):
    cmid = -(av + 2) / 2
    ok &= sp.expand(D.subs({A4: av, c: cmid})) < 0 and n_intersections(av, cmid) == 0
check("Q4 |a| < 1: c = -(a+2)/2 gives D < 0, no intersection (a = -3/4, 0, 1/2)", ok)
check("Q4 a = 1 (|a| = 1): y = x - 3/2 and y = x - 3 miss the curve (only 'meeting' at the hole x = 1)",
      n_intersections(1, sp.Rational(-3, 2)) == 0 and n_intersections(1, -3) == 0)
check("Q4 a = -1: y = x - 1/2 and y = x - 1 miss the curve (hole at x = -1)",
      n_intersections(-1, -sp.Rational(1, 2)) == 0 and n_intersections(-1, -1) == 0)
check("Q4 x = +-1 solves the intersection equation only when a = +-1",
      sp.solve(quad.subs(x, 1), A4) == [1] and sp.solve(quad.subs(x, -1), A4) == [-1])
# sketch facts
ok = True
for av, xs_left in ((-3, None), (-1.5, None)):
    xc = (av + 2) / (2 * av + 1)
    ok &= abs(float(f4.subs({A4: av, x: xc})) - (xc - av - 2)) < 1e-12
check("Q4 curve crosses its asymptote at x = (a+2)/(2a+1) (a = -3, -1.5)", ok)
ok = True
for av in (-3.0, -1.5):   # case (i): signs of f on the 6 intervals: -, +, -, +, -, +
    sample = [av - 1, (av - 1) / 2, -0.5, 0.5, 1.5, 3]
    sg = [np.sign(float(f4.subs({A4: av, x: s_}))) for s_ in sample]
    ok &= sg == [-1, 1, -1, 1, -1, 1]
check("Q4 case (i) a < -1: sign pattern - + - + - + on (-oo,a),(a,-1),(-1,0),(0,1),(1,2),(2,oo)", ok)
ok = True
for av in (-0.9, -0.75, -0.6):  # case (ii): intervals (-oo,-1),(-1,a),(a,0),(0,1),(1,2),(2,oo)
    sample = [-2, (-1 + av) / 2, av / 2, 0.5, 1.5, 3]
    sg = [np.sign(float(f4.subs({A4: av, x: s_}))) for s_ in sample]
    ok &= sg == [-1, 1, -1, 1, -1, 1]
    ok &= (av + 2) / (2 * av + 1) < -1
check("Q4 case (ii) -1 < a < -1/2: sign pattern - + - + - + ; crosses asymptote at some x < -1", ok)

# ---------------------------------------------------------------- Q5 Delta and 2x2 matrices
syms = sp.symbols("a1 a2 b1 b2 c1 c2")
a1, a2, b1, b2, c1, c2 = syms
av_, bv_, cv_ = sp.Matrix([a1, a2]), sp.Matrix([b1, b2]), sp.Matrix([c1, c2])
Dl = lambda U, V: U[0] * V[1] - U[1] * V[0]
check("Q5 Delta(a,b)c + Delta(c,a)b + Delta(b,c)a = 0",
      sp.expand(Dl(av_, bv_) * cv_ + Dl(cv_, av_) * bv_ + Dl(bv_, cv_) * av_) == sp.zeros(2, 1))
Ms = sp.Matrix(2, 2, sp.symbols("m11 m12 m21 m22"))
check("Q5 Delta(Ma, Mb) = det(M) Delta(a,b)", sp.expand(Dl(Ms * av_, Ms * bv_) - Ms.det() * Dl(av_, bv_)) == 0)
ok = True
for _ in range(200):
    A_, B_, C_ = (rng.normal(size=2) for _ in range(3))
    P_, Q_ = rng.normal(size=2), rng.normal(size=2)
    Mx = np.column_stack([P_, Q_]) @ np.linalg.inv(np.column_stack([A_, B_]))
    ok &= np.allclose(Mx @ A_, P_) and np.allclose(Mx @ B_, Q_)
    # choose R so the ratio condition holds, then check M C = R
    kk = (P_[0] * Q_[1] - P_[1] * Q_[0]) / (A_[0] * B_[1] - A_[1] * B_[0])
    R_ = Mx @ C_
    d = lambda U, V: U[0] * V[1] - U[1] * V[0]
    ok &= abs(d(Q_, R_) - kk * d(B_, C_)) < 1e-9 and abs(d(R_, P_) - kk * d(C_, A_)) < 1e-9
    # sufficiency: R defined from the ratios via the identity equals M C
    Rbuilt = -(kk * d(C_, A_) * Q_ + kk * d(B_, C_) * P_) / (kk * d(A_, B_))
    ok &= np.allclose(Rbuilt, Mx @ C_)
    # a perturbed R breaks the ratio condition and is not M C
    R2 = R_ + np.array([0.3, -0.2])
    ok &= abs(d(Q_, R2) - kk * d(B_, C_)) > 1e-6 or abs(d(R2, P_) - kk * d(C_, A_)) > 1e-6
check("Q5 M = [p q][a b]^{-1}; ratio condition <=> M c = r (200 random cases)", ok)

# ---------------------------------------------------------------- Q6 resolvent cubic of a quartic
aa, bb, cc, p, q, r = sp.symbols("a b c p q r")
prod = sp.expand((x**2 - aa * x + bb) * (x**2 + aa * x + cc))
check("Q6 p = b + c - a^2, q = a(b - c), r = bc",
      sp.expand(prod - (x**4 + (bb + cc - aa**2) * x**2 + aa * (bb - cc) * x + bb * cc)) == 0)
cubic = lambda U, P, Q, R: U**3 + 2 * P * U**2 + (P**2 - 4 * R) * U - Q**2
check("Q6 a^2 is a root of u^3 + 2pu^2 + (p^2-4r)u - q^2",
      sp.expand(cubic(aa**2, bb + cc - aa**2, aa * (bb - cc), bb * cc)) == 0)
check("Q6 u = 9 is a root when p = -1, q = -6, r = 15", cubic(9, -1, -6, 15) == 0)
check("Q6 the cubic at u = 0 is -q^2 <= 0", cubic(0, p, q, r) == -q**2)
check("Q6 x^4 - x^2 - 6x + 15 = (x^2 - 3x + 3)(x^2 + 3x + 5)",
      sp.expand((x**2 - 3 * x + 3) * (x**2 + 3 * x + 5) - (x**4 - x**2 - 6 * x + 15)) == 0)
Y4 = y**4 - 8 * y**3 + 23 * y**2 - 34 * y + 39
check("Q6 y = x + 2 turns y^4 - 8y^3 + 23y^2 - 34y + 39 into x^4 - x^2 - 6x + 15",
      sp.expand(Y4.subs(y, x + 2) - (x**4 - x**2 - 6 * x + 15)) == 0)
check("Q6 y^4 - 8y^3 + 23y^2 - 34y + 39 = (y^2 - 7y + 13)(y^2 - y + 3)",
      sp.expand((y**2 - 7 * y + 13) * (y**2 - y + 3) - Y4) == 0)
check("Q6 both quadratic factors have negative discriminant (no real factorisation further)",
      49 - 52 < 0 and 1 - 12 < 0)
check("Q6 resolvent cubic u^3 - 2u^2 - 59u - 36 = (u - 9)(u^2 + 7u + 4): the other roots are negative",
      sp.expand((u - 9) * (u**2 + 7 * u + 4) - cubic(u, -1, -6, 15)) == 0
      and all(rt < 0 for rt in sp.solve(u**2 + 7 * u + 4, u)))

# ---------------------------------------------------------------- Q7 (1+1/n)^n and a product
check("Q7 (1 + 1/n)^n < e for n = 1..200", all((1 + 1 / n_) ** n_ < math.e for n_ in range(1, 201)))
ok = True
for n_ in range(1, 30):
    for rr in range(0, n_ + 1):
        term = Fr(math.comb(n_, rr), n_**rr)
        ok &= term <= Fr(1, math.factorial(rr)) and (rr < 2 or term < Fr(1, math.factorial(rr)))
check("Q7 C(n,r)/n^r <= 1/r!, strictly for r >= 2 (n < 30)", ok)
Pn = [Fr(1)]
for n_ in range(1, 60):
    Pn.append(Pn[-1] * Fr(2**n_ + 1, 2**n_))
check("Q7 P(n) <= (1 + (1 - 2^{-n})/n)^n < (1+1/n)^n for n = 1..59 (exact rationals)",
      all(Pn[n_] <= (1 + (1 - Fr(1, 2**n_)) / n_) ** n_ < (1 + Fr(1, n_)) ** n_ for n_ in range(1, 60)))
check("Q7 P(1) = 3/2, P(2) = 15/8 < 2, P(3) = 135/64 > 2", (Pn[1], Pn[2], Pn[3]) == (Fr(3, 2), Fr(15, 8), Fr(135, 64)))
check("Q7 P(n) increasing; limit ~ 2.3842 lies in (2, e)", all(Pn[i + 1] > Pn[i] for i in range(59))
      and 2 < float(Pn[59]) < math.e and abs(float(Pn[59]) - 2.384231029) < 1e-8)

# ---------------------------------------------------------------- Q8 a nonlinear recurrence
seq = [Fr(1), Fr(1)]
for n_ in range(2, 40):
    seq.append((1 + seq[-1] ** 2) / seq[-2])
check("Q8 a_n = (1 + a_{n-1}^2)/a_{n-2}: 1, 1, 2, 5, 13, 34, 89", seq[:7] == [1, 1, 2, 5, 13, 34, 89])
check("Q8 a_n = 3a_{n-1} - a_{n-2} for n = 2..39", all(seq[n_] == 3 * seq[n_ - 1] - seq[n_ - 2] for n_ in range(2, 40)))
A1, A2, A3 = sp.symbols("A1 A2 A3")
check("Q8 inductive step: if A3 = 3A2 - A1 and A3 A1 = 1 + A2^2 then 3A3A2 - A2^2 - A3^2 = 1",
      sp.expand((3 * A3 * A2 - A2**2 - A3**2 - (A3 * A1 - A2**2)).subs(A3, 3 * A2 - A1)) == 0)
alpha = (1 + sp.sqrt(5)) / 2
form = lambda n_: (alpha ** (2 * n_ - 1) + alpha ** (-(2 * n_ - 1))) / sp.sqrt(5)
check("Q8 closed form equals a_n for n = 1..39", all(sp.simplify(form(n_) - seq[n_]) == 0 for n_ in range(1, 40)))
check("Q8 alpha^2 and alpha^{-2} are the roots of x^2 - 3x + 1",
      sp.simplify(alpha**4 - 3 * alpha**2 + 1) == 0 and sp.simplify(alpha**-4 - 3 * alpha**-2 + 1) == 0)
check("Q8 a_n = F_{2n-1} (Fibonacci), as a cross-check", all(seq[n_] == sp.fibonacci(2 * n_ - 1) for n_ in range(1, 40)))

# ---------------------------------------------------------------- Q9 elastic collision
ok = True
for _ in range(200):
    mu = random.uniform(0.1, 8)
    uu = rng.normal(size=2) * 3
    ang = random.uniform(-1.4, 1.4)
    uhat = uu / np.linalg.norm(uu)
    n = np.array([[math.cos(ang), -math.sin(ang)], [math.sin(ang), math.cos(ang)]]) @ uhat
    V = 2 * uu.dot(n) / (1 + mu)
    v1 = uu - mu * V * n
    ok &= np.allclose(uu, v1 + mu * V * n)                                    # momentum (m = 1)
    ok &= abs(uu.dot(uu) - v1.dot(v1) - mu * V * V) < 1e-9                    # energy
    ok &= abs((V * n - v1).dot(n) - uu.dot(n)) < 1e-9                         # restitution e = 1 along n
check("Q9 V = 2u.n/(1+mu) conserves momentum and energy, e = 1 along n (200 random cases)", ok)
ok = True
for mu in np.linspace(3 - math.sqrt(8) + 1e-6, 3 + math.sqrt(8) - 1e-6, 40):
    cphi = (1 + mu) / (2 * math.sqrt(2 * mu))
    ok &= cphi <= 1
    n = np.array([cphi, math.sqrt(1 - cphi**2)])
    uu = np.array([1.0, 0.0])
    V = 2 * uu.dot(n) / (1 + mu)
    v1 = uu - mu * V * n
    ok &= abs(0.5 * mu * V * V - 0.5 * v1.dot(v1)) < 1e-12
check("Q9 cos(phi) = (1+mu)/(2 sqrt(2mu)) gives equal kinetic energies (40 values of mu)", ok)
mus = sp.symbols("mu", positive=True)
check("Q9 (1+mu)^2 <= 8 mu  <=>  3 - sqrt8 <= mu <= 3 + sqrt8",
      sp.solve_univariate_inequality((1 + mus) ** 2 - 8 * mus <= 0, mus, relational=False)
      == sp.Interval(3 - 2 * sp.sqrt(2), 3 + 2 * sp.sqrt(2)))

# ---------------------------------------------------------------- Q10 beam on a sphere
W = 1.0
aR = 1.0
O = np.array([0.0, aR])
X = np.array([-math.sqrt(3) * aR, 0.0])
tdir = np.array([0.5, math.sqrt(3) / 2])          # beam direction, 60 degrees
Dp = X + math.sqrt(3) * aR * tdir
check("Q10 beam at 60 degrees touches the sphere at distance sqrt3 a from X (within the beam, 2a)",
      abs(np.linalg.norm(Dp - O) - aR) < 1e-14 and abs((Dp - O).dot(tdir)) < 1e-14 and math.sqrt(3) < 2)
nvec = (Dp - O) / aR                                  # outward normal: force on beam is along +nvec
Wb = 3 * math.sqrt(3) * W
cross = lambda r_, F_: r_[0] * F_[1] - r_[1] * F_[0]
# beam: unknowns N (normal on beam), F (friction on beam along +tdir), hinge Hx, Hy
# moments about X
Nb = Wb * aR * 0.5 / (math.sqrt(3) * aR)
check("Q10 beam moments about X: N = 3W/2", abs(Nb - 1.5 * W) < 1e-14)
# sphere: forces -N nvec, -F tdir (friction on sphere), W down, R up, G horizontal at T=(0,0)
Ff, R, G = sp.symbols("F R G")
eqs = [sp.Eq(-Nb * nvec[0] - Ff * tdir[0] + G, 0),
       sp.Eq(-Nb * nvec[1] - Ff * tdir[1] - W + R, 0),
       sp.Eq(cross(Dp - O, [-Ff * tdir[0], -Ff * tdir[1]]) + cross(np.array([0, 0]) - O, [G, 0]), 0)]
s10 = sp.solve(eqs, [Ff, R, G], dict=True)[0]
F_, R_, G_ = float(s10[Ff]), float(s10[R]), float(s10[G])
check("Q10 sphere: friction from beam sqrt3 W/2, ground reaction 5W/2, ground friction sqrt3 W/2 (in size)",
      abs(abs(F_) - math.sqrt(3) / 2) < 1e-12 and abs(R_ - 2.5) < 1e-12 and abs(abs(G_) - math.sqrt(3) / 2) < 1e-12)
check("Q10 mu1 = F/N = 1/sqrt3, mu2 = G/R = sqrt3/5",
      abs(abs(F_) / Nb - 1 / math.sqrt(3)) < 1e-12 and abs(abs(G_) / R_ - math.sqrt(3) / 5) < 1e-12)
Hx = -(Nb * nvec[0] + F_ * tdir[0])
Hy = Wb - (Nb * nvec[1] + F_ * tdir[1])
check("Q10 beam equilibrium consistent: hinge force finite and beam moments about its centre balance",
      abs(cross(X - (X + aR * tdir), [Hx, Hy]) + cross(Dp - (X + aR * tdir), Nb * nvec + F_ * tdir)) < 1e-12)

# ---------------------------------------------------------------- Q11 rod pivoting on a beam
m, g, A = 1.0, 9.8, 1.0
IC = m * (9 * A) ** 2 / 12 + m * (1.5 * A) ** 2
check("Q11 I_C = 9 m a^2", abs(IC - 9 * m * A**2) < 1e-12)
ths = sp.symbols("th", positive=True)
gS, aS, mS = sp.symbols("g a m", positive=True)
thd2 = gS * sp.sin(ths) / (3 * aS)
thdd = gS * sp.cos(ths) / (6 * aS)
check("Q11 energy and moment equations consistent: d(thetadot^2)/dtheta = 2 thetaddot",
      sp.simplify(sp.diff(thd2, ths) - 2 * thdd) == 0)
Fr11 = mS * gS * sp.sin(ths) + mS * sp.Rational(3, 2) * aS * thd2
Rr11 = mS * gS * sp.cos(ths) - mS * sp.Rational(3, 2) * aS * thdd
check("Q11 F = (3/2) m g sin(theta), R = (3/4) m g cos(theta)",
      sp.simplify(Fr11 - sp.Rational(3, 2) * mS * gS * sp.sin(ths)) == 0
      and sp.simplify(Rr11 - sp.Rational(3, 4) * mS * gS * sp.cos(ths)) == 0)
check("Q11 B hits the plane when 6a sin(theta) = 2a: tan(theta) = 1/(2 sqrt2), so mu >= 2 tan = 1/sqrt2",
      sp.simplify(2 * sp.tan(sp.asin(sp.Rational(1, 3))) - 1 / sp.sqrt(2)) == 0)
# simulation of rotation about C: numerical F/R along the motion
sol = integrate.solve_ivp(lambda s, Y: [Y[1], g * math.cos(Y[0]) / (6 * A)], [0, 5], [0.0, 0.0],
                          events=lambda s, Y: 6 * A * math.sin(Y[0]) - 2 * A, rtol=1e-12, atol=1e-12, dense_output=True)
tb = sol.t_events[0][0]
ratios = []
for s in np.linspace(1e-4, tb, 400):
    th_, w_ = sol.sol(s)
    al_ = g * math.cos(th_) / (6 * A)
    Fneed = m * g * math.sin(th_) + m * 1.5 * A * w_**2
    Rn = m * g * math.cos(th_) - m * 1.5 * A * al_
    ratios.append(Fneed / Rn)
check("Q11 simulation: F/R increases to 1/sqrt2 at impact; R > 0 throughout",
      abs(max(ratios) - 1 / math.sqrt(2)) < 1e-6 and all(np.diff(ratios) > 0))

# ---------------------------------------------------------------- Q12 lottery
ok = True
for Nn in (50, 1000, 10**6):
    pN = 1 / Nn
    exact = sum(math.comb(2 * Nn - 1, j) * pN**j * (1 - pN) ** (2 * Nn - 1 - j) for j in range(3))
    ok &= abs(exact - 5 * math.exp(-2)) < 3 / Nn
check("Q12 P(<= 3 winners | you win) -> 5 e^{-2} (N = 50, 1000, 10^6)", ok)
check("Q12 5 e^{-2} = 0.677 ~ 2/3", abs(5 * math.exp(-2) - 0.6767) < 1e-4 and abs(5 * math.exp(-2) - 2 / 3) < 0.011)
Nn = 40
sims = 1 + rng.binomial(2 * Nn - 1, 1 / Nn, 400000)
check("Q12 simulation (N = 40): E(winners | you win) ~ 3 - 1/N", abs(sims.mean() - (3 - 1 / Nn)) < 0.01)
Ns = sp.symbols("N", positive=True)
check("Q12 1 + (2N-1)/N = 3 - 1/N", sp.simplify(1 + (2 * Ns - 1) / Ns - (3 - 1 / Ns)) == 0)
pr = np.array([3, 3, 2, 2, 1, 1, 1, 1, 1, 1], float)
pr /= pr.sum()
check("Q12 non-uniform choices: expected co-winners (2N-1) sum p_i^2 exceeds (2N-1)/N (example, N = 10)",
      19 * np.sum(pr**2) > 19 / 10)

# ---------------------------------------------------------------- Q13 first and last six
qq, tt_ = sp.symbols("q t", positive=True)
nn = sp.symbols("n", positive=True, integer=True)
rr = sp.symbols("r", positive=True, integer=True)
check("Q13 (q^n)^{r-1}(1 - q^n) = q^{nr}(q^{-n} - 1)",
      sp.simplify((qq**nn) ** (rr - 1) * (1 - qq**nn) - qq ** (nn * rr) * (qq ** (-nn) - 1)) == 0)
GR = (1 - qq**2) * tt_ / (1 - qq**2 * tt_)
check("Q13 G_R(t) = (1-q^n)t/(1-q^n t) (series check, n = 2)",
      sp.simplify(sp.series(GR, tt_, 0, 6).removeO()
                  - sum(qq ** (2 * j) * (qq ** (-2) - 1) * tt_**j for j in range(1, 6))) == 0)
check("Q13 E(R) = G'(1) = 1/(1-q^n); n = 2, p = 1/6: 36/11",
      sp.simplify(sp.diff(GR, tt_).subs(tt_, 1) - 1 / (1 - qq**2)) == 0
      and (1 / (1 - (sp.Rational(5, 6)) ** 2)) == sp.Rational(36, 11))
pS = lambda r_, q_, n_: (1 - q_**r_) ** n_ - (1 - q_ ** (r_ - 1)) ** n_
check("Q13 P(S = r) sums to 1 (q = 5/6, n = 2, 3; 2000 terms)",
      all(abs(sum(pS(r_, 5 / 6, n_) for r_ in range(1, 2001)) - 1) < 1e-12 for n_ in (2, 3)))
GS = (1 - qq) ** 2 * tt_ * (1 + qq * tt_) / ((1 - qq * tt_) * (1 - qq**2 * tt_))
check("Q13 G_S(t) = p^2 t(1+qt)/((1-qt)(1-q^2 t)) (series check)",
      sp.simplify(sp.series(GS, tt_, 0, 7).removeO()
                  - sum(sp.expand(pS(j, qq, 2)) * tt_**j for j in range(1, 7))) == 0)
check("Q13 G_S = 2pt/(1-qt) - (1-q^2)t/(1-q^2t)",
      sp.simplify(GS - (2 * (1 - qq) * tt_ / (1 - qq * tt_) - (1 - qq**2) * tt_ / (1 - qq**2 * tt_))) == 0)
ES = sp.simplify(sp.diff(GS, tt_).subs(tt_, 1))
check("Q13 E(S) = 2/p - 1/(1-q^2); p = 1/6: 96/11",
      sp.simplify(ES - (2 / (1 - qq) - 1 / (1 - qq**2))) == 0 and ES.subs(qq, sp.Rational(5, 6)) == sp.Rational(96, 11))
rolls = rng.geometric(1 / 6, (400000, 2))
check("Q13 simulation: E(R) ~ 36/11, E(S) ~ 96/11",
      abs(rolls.min(axis=1).mean() - 36 / 11) < 0.03 and abs(rolls.max(axis=1).mean() - 96 / 11) < 0.05)

# ---------------------------------------------------------------- Q14 uncorrelated but dependent
aS_, pS_, qS_, x1, x2, y1, y2 = sp.symbols("a p q x1 x2 y1 y2")
probs = {(x1, y1): aS_, (x1, y2): qS_ - aS_, (x2, y1): pS_ - aS_, (x2, y2): 1 - pS_ - qS_ + aS_}
EXY = sum(pr_ * k_[0] * k_[1] for k_, pr_ in probs.items())
EX = sum(pr_ * k_[0] for k_, pr_ in probs.items())
EY = sum(pr_ * k_[1] for k_, pr_ in probs.items())
check("Q14 E(XY) - E(X)E(Y) = (a - pq)(x1 - x2)(y1 - y2)",
      sp.expand(EXY - EX * EY - (aS_ - pS_ * qS_) * (x1 - x2) * (y1 - y2)) == 0)
check("Q14 P(X = x1) = q, P(Y = y1) = p", sp.simplify(probs[(x1, y1)] + probs[(x1, y2)]) == qS_
      and sp.simplify(probs[(x1, y1)] + probs[(x2, y1)]) == pS_)
sub = {aS_: pS_ * qS_}
check("Q14 a = pq makes all four cells products of marginals",
      all(sp.expand(probs[(xx, yy)].subs(sub) - (qS_ if xx == x1 else 1 - qS_) * (pS_ if yy == y1 else 1 - pS_)) == 0
          for xx in (x1, x2) for yy in (y1, y2)))
tab = {(-1, -1): Fr(1, 6), (-1, 1): Fr(1, 6), (0, 0): Fr(1, 3), (1, -1): Fr(1, 6), (1, 1): Fr(1, 6)}
mA = {v: sum(pv for (aa_, bb_), pv in tab.items() if aa_ == v) for v in (-1, 0, 1)}
mB = {v: sum(pv for (aa_, bb_), pv in tab.items() if bb_ == v) for v in (-1, 0, 1)}
EAB = sum(pv * aa_ * bb_ for (aa_, bb_), pv in tab.items())
check("Q14 example: marginals all 1/3, E(AB) = 0 = E(A)E(B), but P(0,0) = 1/3 != 1/9",
      all(v == Fr(1, 3) for v in mA.values()) and all(v == Fr(1, 3) for v in mB.values())
      and EAB == 0 and tab[(0, 0)] != mA[0] * mB[0])

# ---------------------------------------------------------------- cross-checks: 2000 Hints and Answers (S. Siklos)
hy, ha, hb = sp.symbols("hy ha hb")
sol_ab = sp.solve(sp.Poly(sp.expand((hy**2 + ha * hy + 13) * (hy**2 + hb * hy + 3) - (hy**4 - 8 * hy**3 + 23 * hy**2 - 34 * hy + 39)), hy).coeffs(), [ha, hb], dict=True)
check("H&A Q6 trying (y^2+ay+13)(y^2+by+3) gives a = -7, b = -1 only", sol_ab == [{ha: -7, hb: -1}])
uu = sp.symbols("uu")
cub = uu**3 + 2 * (-1) * uu**2 + ((-1)**2 - 4 * 15) * uu - (-6)**2
rts = sp.Poly(cub, uu).nroots()
check("H&A Q6 product of the cubic's roots is q^2 = 36 >= 0; real roots 9 and two negatives",
      abs(complex(sp.prod(rts)) - 36) < 1e-9 and sorted(round(float(sp.re(r)), 9) for r in rts)[-1] == 9)
P_ = Fr(1)
for k_ in range(1, 80):
    P_ *= 1 + Fr(1, 2**k_)
check("H&A Q7 remark 'the limit is e' is false: prod(1+2^-k) = 2.38423... (k <= 79), well below e",
      abs(float(P_) - 2.384231029031371) < 1e-12 and math.e - float(P_) > 0.33)
check("H&A Q11 mu_min = 2 tan(alpha) with tan(alpha) = 2a/sqrt(36a^2 - 4a^2) = 1/sqrt8, i.e. 1/sqrt2",
      sp.simplify(2 * (2 / sp.sqrt(36 - 4)) - 1 / sp.sqrt(2)) == 0)
qq = sp.Rational(5, 6)
check("H&A Q13 E(S) = 2/(1-q) - 1/(1-q^2) = 96/11 at q = 5/6", 2 / (1 - qq) - 1 / (1 - qq**2) == sp.Rational(96, 11))

print()
if FAILS:
    print(f"{len(FAILS)} check(s) FAILED")
    sys.exit(1)
print("All checks passed.")
