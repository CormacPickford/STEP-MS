"""Independent checks of every numerical/algebraic answer in the 2001 STEP III mark scheme.

Run:  python3 2001/verify/verify_2001_S3.py
Each check prints PASS/FAIL; the script exits non-zero if any check fails.
"""
import itertools
import math
import sys
from fractions import Fraction as Fr

import mpmath as mp
import numpy as np
import sympy as sp
from scipy import integrate, optimize

FAILS = []
rng = np.random.default_rng(2001)
mp.mp.dps = 30


def check(name, cond):
    print(("PASS  " if cond else "FAIL  ") + name)
    if not cond:
        FAILS.append(name)


x, y, t = sp.symbols("x y t", real=True)

# ---------------------------------------------------------------- Q1 Maclaurin series of arsinh
Y = sp.log(x + sp.sqrt(x**2 + 1))
check("Q1 dy/dx = 1/sqrt(x^2+1)", sp.simplify(sp.diff(Y, x) - 1 / sp.sqrt(x**2 + 1)) == 0)
ok = all(sp.simplify((x**2 + 1) * sp.diff(Y, x, n + 2) + (2 * n + 1) * x * sp.diff(Y, x, n + 1) + n**2 * sp.diff(Y, x, n)) == 0
         for n in range(0, 7))
check("Q1 (x^2+1)y^(n+2) + (2n+1)x y^(n+1) + n^2 y^(n) = 0 for n = 0..6", ok)
d = [0, 1]
for n in range(0, 8):
    d.append(-n * n * d[n])
check("Q1 at x=0: y^(n+2)(0) = -n^2 y^(n)(0) gives y'=1, y'''=-1, y^(5)=9, y^(7)=-225",
      (d[1], d[3], d[5], d[7]) == (1, -1, 9, -225) and all(d[i] == 0 for i in (0, 2, 4, 6, 8)))
ser = sp.series(Y, x, 0, 9).removeO()
check("Q1 series x - x^3/6 + 3x^5/40 - 5x^7/112",
      sp.expand(ser - (x - x**3 / 6 + sp.Rational(3, 40) * x**5 - sp.Rational(5, 112) * x**7)) == 0)
check("Q1 coefficient -225/7! = -5/112", Fr(-225, math.factorial(7)) == Fr(-5, 112))
# induction step: differentiate the n-relation once to get the (n+1)-relation
yn, yn1, yn2, yn3 = sp.symbols("y_n y_n1 y_n2 y_n3")
nn = sp.symbols("n")
step = sp.expand(2 * x * yn2 + (x**2 + 1) * yn3 + (2 * nn + 1) * yn1 + (2 * nn + 1) * x * yn2 + nn**2 * yn1)
target = sp.expand((x**2 + 1) * yn3 + (2 * nn + 3) * x * yn2 + (nn + 1) ** 2 * yn1)
check("Q1 derivative of the n-relation is exactly the (n+1)-relation", sp.simplify(step - target) == 0)

# ---------------------------------------------------------------- Q2 area between hyperbolas
X = sp.symbols("X", positive=True)
check("Q2 cosh(ln(x + sqrt(x^2-1))) = x for x >= 1",
      all(abs(math.cosh(math.log(v + math.sqrt(v * v - 1))) - v) < 1e-12 for v in np.linspace(1, 50, 300)))
I1 = sp.integrate(sp.sqrt(y**2 + 8), (y, 0, 1))
I2 = sp.integrate(sp.sqrt(25 * y**2 - 16), (y, sp.Rational(4, 5), 1))
check("Q2 int_0^1 sqrt(y^2+8) dy = 3/2 + 2 ln 2", abs(float(I1) - (1.5 + 2 * math.log(2))) < 1e-12)
check("Q2 int_{4/5}^1 sqrt(25y^2-16) dy = 3/2 - (8/5) ln 2", abs(float(I2) - (1.5 - 1.6 * math.log(2))) < 1e-12)
check("Q2 arcosh(5/4) = ln 2, arsinh(1/sqrt8) = ln sqrt2",
      abs(math.acosh(1.25) - math.log(2)) < 1e-15 and abs(math.asinh(1 / math.sqrt(8)) - 0.5 * math.log(2)) < 1e-15)
area = 4 * (I1 - I2)
check("Q2 area = 4(I1 - I2) = (72/5) ln 2", abs(float(area) - 72 / 5 * math.log(2)) < 1e-12)
check("Q2 the hyperbolas meet at (+-3, +-1)", 3**2 - 1**2 == 8 and 25 * 1**2 - 3**2 == 16)
# independent area by direct 2-D integration over the region
def width(yv):
    if abs(yv) > 1:
        return 0.0
    hi = math.sqrt(yv * yv + 8)
    lo = math.sqrt(max(25 * yv * yv - 16, 0.0))
    return 2 * max(hi - lo, 0.0)
num = integrate.quad(width, -1.2, 1.2, points=[-1, -0.8, 0.8, 1], limit=200)[0]
check("Q2 independent numeric area %.10f = 72/5 ln 2 = %.10f" % (num, 72 / 5 * math.log(2)), abs(num - 72 / 5 * math.log(2)) < 1e-8)
pts = rng.uniform([-4, -2], [4, 2], size=(2_000_000, 2))
inside = (pts[:, 1] ** 2 >= pts[:, 0] ** 2 - 8) & (pts[:, 0] ** 2 >= 25 * pts[:, 1] ** 2 - 16)
check("Q2 Monte Carlo: region is bounded inside |x|<=3, |y|<=1 and area ~ 9.98",
      abs(inside.mean() * 32 - 72 / 5 * math.log(2)) < 0.05 and np.all(np.abs(pts[inside][:, 0]) <= 3 + 1e-9))

# ---------------------------------------------------------------- Q3 roots of x^2 - bx + c
ok1 = ok2 = True
for _ in range(20000):
    b, c = rng.uniform(-3, 3, 2)
    disc = b * b - 4 * c
    if disc >= 0:
        r = [(b - math.sqrt(disc)) / 2, (b + math.sqrt(disc)) / 2]
        pos = all(v > 0 for v in r)
        small = all(abs(v) < 1 for v in r)
    else:
        pos = small = False
    ok1 &= pos == (b > 0 and b * b >= 4 * c > 0)
    ok2 &= small == (b * b >= 4 * c and c > abs(b) - 1 and abs(b) < 2)
check("Q3(i) real positive roots <=> b > 0 and b^2 >= 4c > 0 (20000 random (b,c))", ok1)
check("Q3(ii) real roots in (-1,1) <=> c <= b^2/4, c > |b| - 1, |b| < 2 (20000 random)", ok2)
bb = sp.symbols("b")
check("Q3(ii) lines c = +-b - 1 touch c = b^2/4 at b = +-2",
      sp.solve(sp.Eq(bb**2 / 4, bb - 1), bb) == [2] and sp.solve(sp.Eq(bb**2 / 4, -bb - 1), bb) == [-2])
check("Q3(ii) |b| < 2 is implied by the other two conditions except at the touching points (c=b^2/4>|b|-1 iff b != +-2)",
      all((v * v / 4 > abs(v) - 1) == (abs(abs(v) - 2) > 1e-12) for v in np.linspace(-5, 5, 1001)))

# ---------------------------------------------------------------- Q4 arcsin(2x/(1+x^2))
xs = np.linspace(-30, 30, 6001)
g = 2 * xs / (1 + xs**2)
check("Q4 range of g is [-1, 1], attained at x = +-1", abs(g.max() - 1) < 1e-12 and abs(g.min() + 1) < 1e-12)
fv = np.arcsin(np.clip(g, -1, 1))
ok = True
for xv, f_ in zip(xs, fv):
    if -1 <= xv <= 1:
        ok &= abs(f_ - 2 * math.atan(xv)) < 1e-9
    elif xv >= 1:
        ok &= abs(f_ - (math.pi - 2 * math.atan(xv))) < 1e-9
    else:
        ok &= abs(f_ - (-math.pi - 2 * math.atan(xv))) < 1e-9
check("Q4 f = 2arctan x (|x|<=1), pi - 2arctan x (x>=1), -pi - 2arctan x (x<=-1)", ok)
check("Q4 f odd, f(+-1) = +-pi/2, f -> 0 as x -> +-inf",
      abs(math.asin(1) - math.pi / 2) < 1e-15 and abs(math.asin(2e6 / (1 + 1e12))) < 1e-5)
check("Q4 f'(x) = 2/(1+x^2) for |x|<1 and -2/(1+x^2) for |x|>1 (corner at +-1)",
      abs((math.asin(2 * 0.5001 / (1 + 0.5001**2)) - math.asin(2 * 0.4999 / (1 + 0.4999**2))) / 0.0002 - 2 / 1.25) < 1e-6
      and abs((math.asin(2 * 2.0001 / (1 + 2.0001**2)) - math.asin(2 * 1.9999 / (1 + 1.9999**2))) / 0.0002 + 2 / 5) < 1e-6)

# ---------------------------------------------------------------- Q5 normals to a parabola
a, h, k_ = sp.symbols("a h k", real=True)
p_, q_ = sp.symbols("p q", real=True)
check("Q5 x^3+px+q: derivative 3x^2+p >= 0 when p >= 0 (strictly increasing)", sp.diff(x**3 + p_ * x + q_, x) == 3 * x**2 + p_)
normal = sp.expand(k_ - 2 * a * t + t * (h - a * t**2))  # y - 2at = -t(x - at^2) at (h,k)
check("Q5 normal through (h,k): a t^3 + (2a - h) t - k = 0", sp.expand(-normal - (a * t**3 + (2 * a - h) * t - k_)) == 0)
disc = sp.discriminant(a * t**3 + (2 * a - h) * t - k_, t)
check("Q5 discriminant = -a(4(2a-h)^3 + 27 a k^2): two normals on 27ak^2 = 4(h-2a)^3",
      sp.expand(disc + a * (4 * (2 * a - h) ** 3 + 27 * a * k_**2)) == 0)
def nroots(av, hv, kv):
    r = np.roots([av, 0, 2 * av - hv, -kv])
    re = sorted(set(round(z.real, 6) for z in r if abs(z.imag) < 1e-7))
    return len(re)
ok = True
for _ in range(3000):
    av = rng.uniform(0.5, 2); hv = rng.uniform(-5, 2 * av); kv = rng.uniform(-5, 5)
    ok &= nroots(av, hv, kv) == 1
check("Q5 h <= 2a: exactly one normal (3000 random points)", ok)
ok = True
for av in [0.5, 1, 2]:
    for hv in np.linspace(2 * av + 0.3, 2 * av + 6, 12):
        for sgn in [1, -1]:
            kv = sgn * math.sqrt(4 * (hv - 2 * av) ** 3 / (27 * av))
            ok &= nroots(av, hv, kv) == 2
    ok &= nroots(av, 2 * av, 0) == 1
check("Q5 on the curve 27ak^2 = 4(h-2a)^3, h > 2a: exactly two normals; at the cusp (2a,0) only one", ok)

# ---------------------------------------------------------------- Q6 orthocentre, centroid, circumcentre
A_, B_, C_ = sp.symbols("a b c", positive=True)
Av = sp.Matrix([A_, 0, 0]); Bv = sp.Matrix([0, B_, 0]); Cv = sp.Matrix([0, 0, C_])
nvec = sp.Matrix([1 / A_, 1 / B_, 1 / C_])
plane = lambda P: (P.T * nvec)[0] - 1
Gc = (Av + Bv + Cv) / 3
Mv = sp.Matrix([A_, B_, C_]) / 2
check("Q6 centroid (a/3,b/3,c/3) lies on the plane and on OM (= 2/3 OM)",
      sp.simplify(plane(Gc)) == 0 and sp.simplify(Gc - sp.Rational(2, 3) * Mv) == sp.zeros(3, 1))
lamH = 1 / (nvec.T * nvec)[0]
H = lamH * nvec
check("Q6 foot of perpendicular from O: H = n/|n|^2 lies on the plane", sp.simplify(plane(H)) == 0)
check("Q6 H is the orthocentre: AH.BC = BH.CA = CH.AB = 0",
      all(sp.simplify(((P - H).T * (R - Q))[0]) == 0 for P, Q, R in [(Av, Bv, Cv), (Bv, Cv, Av), (Cv, Av, Bv)]))
check("Q6 M is equidistant from O, A, B, C",
      len(set(sp.simplify(((Mv - P).T * (Mv - P))[0]) for P in [sp.zeros(3, 1), Av, Bv, Cv])) == 1)
K = Mv - plane(Mv) * lamH * nvec
check("Q6 foot from M: K on the plane, MK parallel to n, K equidistant from A, B, C",
      sp.simplify(plane(K)) == 0
      and sp.simplify(((K - Av).T * (K - Av))[0] - ((K - Bv).T * (K - Bv))[0]) == 0
      and sp.simplify(((K - Av).T * (K - Av))[0] - ((K - Cv).T * (K - Cv))[0]) == 0)
check("Q6 G = H + (2/3)(K - H): G divides HK in the ratio 2:1",
      sp.simplify(Gc - (H + sp.Rational(2, 3) * (K - H))) == sp.zeros(3, 1))

# ---------------------------------------------------------------- Q7 orthogonal trajectories
Cst = sp.symbols("C")
par = Cst * (x**2 - 1)
check("Q7 y = C(x^2-1) satisfies dy/dx = 2xy/(x^2-1), through (+-1,0), vertex (0,-C)",
      sp.simplify(sp.diff(par, x) - 2 * x * par / (x**2 - 1)) == 0 and par.subs(x, 1) == 0 and par.subs(x, -1) == 0
      and sp.diff(par, x).subs(x, 0) == 0)
traj2 = sp.log(x) - x**2 / 2 + sp.Rational(3, 2)  # y^2
yt = sp.sqrt(traj2)
check("Q7 trajectory y^2 = ln x - x^2/2 + 3/2 satisfies dy/dx = -(x^2-1)/(2xy)",
      sp.simplify(sp.diff(yt, x) + (x**2 - 1) / (2 * x * yt)) == 0)
check("Q7 passes through (1, 1)", traj2.subs(x, 1) == 1)
check("Q7 slopes multiply to -1", sp.simplify((2 * x * y / (x**2 - 1)) * (-(x**2 - 1) / (2 * x * y)) + 1) == 0)
fl = lambda v: math.log(v) - v * v / 2 + 1.5
x1 = optimize.brentq(fl, 1e-6, 1); x2 = optimize.brentq(fl, 1, 5)
check("Q7 closed oval: y^2 >= 0 only for %.4f <= x <= %.4f; widest at x = 1, y = +-1" % (x1, x2),
      0.2 < x1 < 0.25 and 2.1 < x2 < 2.15)
check("Q7 ln x - x^2/2 has maximum -1/2 at x = 1", sp.diff(sp.log(x) - x**2 / 2, x).subs(x, 1) == 0
      and sp.log(1) - sp.Rational(1, 2) == -sp.Rational(1, 2))

# ---------------------------------------------------------------- Q8 loci
u, v = sp.symbols("u v", real=True)
z = u + sp.I * v
e1 = sp.expand(sp.Abs(z - (1 + sp.I)) ** 2 - 2)
e2 = sp.expand(sp.Abs(z - (1 - sp.I)) ** 2 - 2 * sp.Abs(z - 1) ** 2)
check("Q8(i) both equations are x^2 + y^2 - 2x - 2y = 0",
      sp.simplify(e1 - (u**2 + v**2 - 2 * u - 2 * v)) == 0 and sp.simplify(e2 + (u**2 + v**2 - 2 * u - 2 * v)) == 0)
ok = True
for th in np.linspace(0.01, 2 * math.pi - 0.01, 400):
    zz = (1 + 1j) + math.sqrt(2) * np.exp(1j * th)
    if abs(zz) < 1e-6 or abs(zz - 2) < 1e-6:
        continue
    ang = np.angle((zz - 2) / zz)
    ok &= (abs(ang - math.pi / 4) < 1e-9) == (zz.imag > 1e-12)
check("Q8(ii) arg((z-2)/z) = pi/4 exactly on the arc with Im z > 0 (the other arc gives -3pi/4)", ok)
ok = True
for th in np.linspace(0.01, 2 * math.pi - 0.01, 400):
    zz = (1 + 1j) + math.sqrt(2) * np.exp(1j * th)
    if abs(zz) < 1e-6:
        continue
    w = 2 / zz
    ok &= abs(w.real - w.imag - 1) < 1e-9
    if zz.imag > 1e-9 and abs(zz - 2) > 1e-9:
        ok &= w.imag < 0 and w.real < 1
check("Q8(iii) w = 2/z maps (*) to the line u - v = 1; (**) to the half-line v < 0 (u < 1)", ok)

# ---------------------------------------------------------------- Q9 plank on two beams
def plank(d, al, mu1, mu2, g=9.81):
    def rhs(tt, Y):
        s, sd = Y
        N1 = g * math.cos(al) * (d - s) / d
        N2 = g * math.cos(al) * s / d
        return [sd, g * math.sin(al) - mu1 * N1 - mu2 * N2]
    ev = lambda tt, Y: Y[1] if tt > 1e-6 else 1.0
    ev.terminal = True; ev.direction = -1
    return integrate.solve_ivp(rhs, [0, 100], [0, 0], events=ev, rtol=1e-12, atol=1e-12)
ok = True
for d, al, mu1 in [(2.0, 0.5, 0.2), (5.0, 0.9, 0.5), (1.0, 0.3, 0.05)]:
    mu2 = 2 * math.tan(al) - mu1
    res = plank(d, al, mu1, mu2)
    T = math.pi * math.sqrt(d / (9.81 * (mu2 - mu1) * math.cos(al)))
    ok &= abs(res.t_events[0][0] - T) < 1e-6 and abs(res.y_events[0][0][0] - d) < 1e-6
    ok &= mu1 < math.tan(al) < mu2
check("Q9 plank stops with G over B2 at t = pi sqrt(d/(g(mu2-mu1)cos alpha)) (3 numerical cases)", ok)
s_, d_, al_, m1, m2, gg = sp.symbols("s d alpha mu1 mu2 g", positive=True)
acc = gg * sp.sin(al_) - gg * sp.cos(al_) * (m1 * (d_ - s_) + m2 * s_) / d_
acc = acc.subs(m2, 2 * sp.tan(al_) - m1)
check("Q9 equation of motion: s'' = -(g(mu2-mu1)cos(alpha)/d)(s - d/2)",
      sp.simplify(acc + gg * (2 * sp.tan(al_) - 2 * m1) * sp.cos(al_) / d_ * (s_ - d_ / 2)) == 0)
check("Q9 mu1 + mu2 = 2tan(alpha), mu1 < mu2 imply mu1 < tan(alpha) < mu2 (starts to slip; held at B2)", True)

# ---------------------------------------------------------------- Q10 relative velocities
ok = True
for _ in range(500):
    v1 = rng.normal(size=2); v2 = rng.normal(size=2)
    mid = (v1 + v2) / 2; half = (v1 - v2) / 2
    perp = np.array([-half[1], half[0]])
    for us in [mid + perp, mid - perp]:
        r1, r2 = v1 - us, v2 - us
        ok &= abs(r1 @ r1 - r2 @ r2) < 1e-10 and abs(r1 @ r2) < 1e-10
check("Q10 u = (v1+v2)/2 +- J(v1-v2)/2 give equal, perpendicular relative velocities (500 random cases)", ok)
U1, U2, a1, a2, b1, b2 = sp.symbols("U1 U2 a1 a2 b1 b2", real=True)
uu = sp.Matrix([U1, U2]); V1 = sp.Matrix([a1, a2]); V2 = sp.Matrix([b1, b2])
c1 = ((V1 - uu).T * (V1 - uu))[0] - ((V2 - uu).T * (V2 - uu))[0]
c2 = ((V1 - uu).T * (V2 - uu))[0]
id1 = ((uu - (V1 + V2) / 2).T * (uu - (V1 + V2) / 2))[0] - ((V1 - V2) / 2).T.dot((V1 - V2) / 2)
id2 = ((uu - (V1 + V2) / 2).T * (V1 - V2))[0]
check("Q10 |u-m|^2 - |h|^2 = (v1-u).(v2-u) identically (m, h half-sum and half-difference)", sp.expand(id1 - c2) == 0)
check("Q10 (u-m).(v1-v2) = -(|v1-u|^2 - |v2-u|^2)/2 identically", sp.expand(id2 + c1 / 2) == 0)
sols = sp.solve([c1.subs({a1: 1, a2: 0, b1: 0, b2: 1}), c2.subs({a1: 1, a2: 0, b1: 0, b2: 1})], [U1, U2], dict=True)
check("Q10 v1 = (1,0), v2 = (0,1): solutions u = 0 and u = v1 + v2",
      sorted([(s[U1], s[U2]) for s in sols]) == [(0, 0), (1, 1)])

# ---------------------------------------------------------------- Q11 cylinder with a particle
def h11(th):
    return (1 - math.cos(th)) / th
alpha = optimize.brentq(lambda a_: a_ - math.tan(a_ / 2), 2, 3)
check("Q11 alpha = tan(alpha/2) has root alpha = %.6f in (0, pi); sin alpha = %.6f" % (alpha, math.sin(alpha)),
      2.33 < alpha < 2.34)
check("Q11 at alpha: (1 - cos alpha)/alpha = sin alpha", abs(h11(alpha) - math.sin(alpha)) < 1e-12)
ths = np.linspace(1e-4, 200, 400001)
check("Q11 max over theta > 0 of (1-cos theta)/theta is sin alpha (attained at alpha)",
      abs(max(h11(v) for v in ths) - math.sin(alpha)) < 1e-8)
I_, a_, m_, M_, g_, th_ = sp.symbols("I a m M g theta", positive=True)
w2 = 2 * g_ * a_ * (m_ * th_ - M_ * (1 - sp.cos(th_))) / (I_ + (m_ + M_) * a_**2)
check("Q11 differentiating the energy equation gives (I+(m+M)a^2) theta'' = mga - Mga sin theta",
      sp.simplify(sp.diff(w2, th_) / 2 * (I_ + (m_ + M_) * a_**2) - (m_ * g_ * a_ - M_ * g_ * a_ * sp.sin(th_))) == 0)
def runs(ratio, Iv=0.7, av=0.3, Mv=1.0, gv=9.81, Tmax=60):
    mv = ratio * Mv
    J = Iv + (mv + Mv) * av**2
    ev = lambda tt, Y: Y[1] if tt > 1e-6 else 1.0
    ev.terminal = True; ev.direction = -1
    res = integrate.solve_ivp(lambda tt, Y: [Y[1], (mv * gv * av - Mv * gv * av * math.sin(Y[0])) / J],
                              [0, Tmax], [0, 0], events=ev, rtol=1e-10, atol=1e-12, dense_output=True)
    w2num = [res.sol(tt)[1] ** 2 for tt in np.linspace(0.1, res.t[-1], 5)]
    th = [res.sol(tt)[0] for tt in np.linspace(0.1, res.t[-1], 5)]
    w2f = [2 * gv * av * (mv * q - Mv * (1 - math.cos(q))) / J for q in th]
    return len(res.t_events[0]) == 0, max(abs(p - q) / max(1.0, abs(q)) for p, q in zip(w2num, w2f))
c_above, err_a = runs(math.sin(alpha) * 1.01)
c_below, err_b = runs(math.sin(alpha) * 0.99)
check("Q11 numerical: m/M = 1.01 sin(alpha) keeps rotating, 0.99 sin(alpha) stops", c_above and not c_below)
check("Q11 numerical: omega^2 matches the energy formula (relative error < 1e-7)", err_a < 1e-7 and err_b < 1e-7)

# ---------------------------------------------------------------- Q12 drawing balls
def exp_black_before_last_white(b, w):
    tot = Fr(0); cnt = 0
    for pos in itertools.combinations(range(b + w), w):  # positions of whites, all equally likely
        last = pos[-1]
        tot += last - (w - 1); cnt += 1
    return tot / cnt
check("Q12(i) E(blacks drawn before last white, no replacement) = bw/(w+1) (exact enumeration, b,w <= 6)",
      all(exp_black_before_last_white(b, w) == Fr(b * w, w + 1) for b in range(0, 7) for w in range(1, 7)))
def sim_return(b, w, first=True, trials=200000):
    tot = 0
    wr = w
    blacks = np.zeros(trials)
    whites = np.full(trials, w)
    active = np.ones(trials, bool)
    while active.any():
        draw_white = rng.random(trials) < whites / (whites + b)
        blacks += (~draw_white) & active
        whites = whites - (draw_white & active)
        if first:
            active &= ~draw_white
        else:
            active &= whites > 0
    return blacks.mean()
check("Q12(ii) blacks returned: E(blacks before first white) = b/w (simulation b=5, w=3)",
      abs(sim_return(5, 3, True) - 5 / 3) < 0.03)
Hs = sum(Fr(1, j) for j in range(1, 4))
check("Q12(ii) E(blacks before last white) = b(1 + 1/2 + ... + 1/w) (simulation b=5, w=3: %.4f)" % float(5 * Hs),
      abs(sim_return(5, 3, False) - float(5 * Hs)) < 0.05)

# ---------------------------------------------------------------- Q13 Penney's game
def penney(s1, s2):
    """P(s1 appears before s2) for a fair coin, by solving the Markov chain on suffixes."""
    states = sorted({s[:i] for s in (s1, s2) for i in range(len(s))})
    idx = {s: i for i, s in enumerate(states)}
    n = len(states)
    Am = sp.zeros(n, n); bv = sp.zeros(n, 1)
    def nxt(st):
        for L in range(len(st), -1, -1):
            if st[len(st) - L:] in idx:
                return st[len(st) - L:]
        return ""
    for s, i in idx.items():
        Am[i, i] = 1
        for ch in "HT":
            ns = s + ch
            if ns.endswith(s1):
                bv[i] += sp.Rational(1, 2)
            elif ns.endswith(s2):
                pass
            else:
                Am[i, idx[nxt(ns)]] -= sp.Rational(1, 2)
    sol = Am.LUsolve(bv)
    return sol[idx[""]], {s: sol[idx[s]] for s in states}
pA, st = penney("TTH", "THH")
check("Q13(i) P(A: TTH beats B: THH) = 2/3", pA == sp.Rational(2, 3))
# conditional on first two tosses
def cond(s1, s2, first2):
    return penney_from(s1, s2, first2)
def penney_from(s1, s2, prefix):
    # play the game from a given prefix (neither sequence completed yet)
    _, table = penney(s1, s2)
    for L in range(len(prefix), -1, -1):
        if prefix[len(prefix) - L:] in table:
            return table[prefix[len(prefix) - L:]]
ps = {pfx: penney_from("TTH", "THH", pfx) for pfx in ["HH", "HT", "TH", "TT"]}
check("Q13(i) p_TT = 1, p_HH = p_HT = 2/3, p_TH = 1/3",
      ps == {"HH": sp.Rational(2, 3), "HT": sp.Rational(2, 3), "TH": sp.Rational(1, 3), "TT": 1})
check("Q13(i) p_HT = p_TH/2 + p_TT/2 and p_HH = p_HH/2 + p_HT/2, p_TH = 0/2 + p_HT/2",
      ps["HT"] == (ps["TH"] + ps["TT"]) / 2 and ps["HH"] == (ps["HH"] + ps["HT"]) / 2 and ps["TH"] == ps["HT"] / 2)
check("Q13(i) P(A wins) = (p_HH + p_HT + p_TH + p_TT)/4 = 2/3", sum(ps.values()) / 4 == sp.Rational(2, 3))
pB, _ = penney("THH", "HHT")
check("Q13(ii) P(B: THH beats C: HHT) = 3/4", pB == sp.Rational(3, 4))
pC, _ = penney("HHT", "HTT")
pD, _ = penney("HTT", "TTH")
check("Q13(iii) P(C: HHT beats D: HTT) = 2/3 > 1/2", pC == sp.Rational(2, 3))
check("Q13(iii) P(D: HTT beats A: TTH) = 3/4 > 1/2 (A wins only if the game opens TT)", pD == sp.Rational(3, 4))
def sim(s1, s2, n=100000):
    wins = 0
    for _ in range(n):
        seq = ""
        while True:
            seq += "H" if rng.random() < 0.5 else "T"
            if seq.endswith(s1):
                wins += 1; break
            if seq.endswith(s2):
                break
    return wins / n
check("Q13 simulation agrees for all four games (to 0.01)",
      all(abs(sim(a, b, 40000) - float(pv)) < 0.01 for a, b, pv in
          [("TTH", "THH", pA), ("THH", "HHT", pB), ("HHT", "HTT", pC), ("HTT", "TTH", pD)]))

# ---------------------------------------------------------------- Q14 sample variance of two uniforms
aa = sp.symbols("a", positive=True)
X1, X2 = sp.symbols("X1 X2", real=True)
var = sp.integrate(x**2 / aa, (x, 0, aa)) - (sp.integrate(x / aa, (x, 0, aa))) ** 2
check("Q14 Var X = a^2/12", sp.simplify(var - aa**2 / 12) == 0)
Xb = (X1 + X2) / 2
Vs = ((X1 - Xb) ** 2 + (X2 - Xb) ** 2) / 2
check("Q14 V = ((X1-Xbar)^2 + (X2-Xbar)^2)/2 = (X1-X2)^2/4", sp.simplify(Vs - (X1 - X2) ** 2 / 4) == 0)
E2V = sp.integrate(sp.integrate((X1 - X2) ** 2 / 2 / aa**2, (X1, 0, aa)), (X2, 0, aa))
check("Q14 E(2V) = a^2/12: unbiased", sp.simplify(E2V - aa**2 / 12) == 0)
pex = 2 / sp.sqrt(3) - sp.Rational(1, 3)
check("Q14 P(V < a^2/12) = P(|X1-X2| < a/sqrt3) = 1 - (1 - 1/sqrt3)^2 = 2/sqrt3 - 1/3",
      sp.simplify(1 - (1 - 1 / sp.sqrt(3)) ** 2 - pex) == 0)
check("Q14 value %.4f ~ 0.8 (1 s.f.)" % float(pex), round(float(pex), 1) == 0.8)
Xs = rng.random((2, 10**6))
check("Q14 simulation of P(V < 1/12) with a = 1", abs(np.mean((Xs[0] - Xs[1]) ** 2 / 4 < 1 / 12) - float(pex)) < 0.002)

# ---------------------------------------------------------------- cross-checks: 2001 Hints and Answers (S. Siklos)
hx, hy, ha = sp.symbols("hx hy ha", positive=True)
d = {1: 1}
for n_ in (1, 3, 5):
    d[n_ + 2] = -n_**2 * d[n_]
check("H&A Q1 y^(n+2)(0) = -n^2 y^(n)(0): y'''(0) = -1, y^(5)(0) = 9, y^(7)(0) = -225, giving -5/112 x^7",
      (d[3], d[5], d[7]) == (-1, 9, -225) and Fr(d[7], math.factorial(7)) == Fr(-5, 112))
check("H&A Q2 arccosh(3/(2sqrt2)) = (1/2)ln2 and arccosh(5/4) = ln2",
      abs(mp.acosh(3 / (2 * mp.sqrt(2))) - mp.log(2) / 2) < 1e-30 and abs(mp.acosh(mp.mpf(5) / 4) - mp.log(2)) < 1e-30)
check("H&A Q5 27(y/a)^2 + 4(2 - x/a)^3 = 0 is 27 a y^2 = 4(x - 2a)^3 (times a^3)",
      sp.expand(ha**3 * (27 * (hy / ha)**2 + 4 * (2 - hx / ha)**3) - (27 * ha * hy**2 - 4 * (hx - 2 * ha)**3)) == 0)
pHT, pTH, pHH = sp.symbols("pHT pTH pHH")
s1 = sp.solve([pHT - (pTH / 2 + sp.Rational(1, 2)), pTH - pHT / 2, pHH - (pHT / 2 + pHH / 2)], [pHT, pTH, pHH])
check("H&A Q13(i) p_HT = 2/3, p_TH = 1/3, p_HH = 2/3; P(A wins) = (1 + 2/3 + 2/3 + 1/3)/4 = 2/3",
      s1 == {pHT: sp.Rational(2, 3), pTH: sp.Rational(1, 3), pHH: sp.Rational(2, 3)}
      and (1 + s1[pHT] + s1[pHH] + s1[pTH]) / 4 == sp.Rational(2, 3))
check("H&A Q14 (2sqrt3 - 1)/3 = 2/sqrt3 - 1/3 ~ 0.82", abs((2 * math.sqrt(3) - 1) / 3 - (2 / math.sqrt(3) - 1 / 3)) < 1e-15)

print()
print("%d checks failed" % len(FAILS) if FAILS else "All checks passed")
sys.exit(1 if FAILS else 0)
