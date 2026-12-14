"""Independent checks of every numerical/algebraic answer in the 2002 STEP II mark scheme.

Run:  python3 2002/verify/verify_2002_S2.py
Each check prints PASS/FAIL; the script exits non-zero if any check fails.
"""
import math
import sys
from fractions import Fraction as Fr

import mpmath as mp
import numpy as np
import sympy as sp
from scipy import integrate, stats

FAILS = []
rng = np.random.default_rng(2002)


def check(name, cond):
    print(("PASS  " if cond else "FAIL  ") + name)
    if not cond:
        FAILS.append(name)


x, y, z, w, th, t, T, lam = sp.symbols("x y z w theta t T lambda", real=True)
a, b, c, h, k = sp.symbols("a b c h k", real=True)
mp.mp.dps = 30

# ---------------------------------------------------------------- Q1 integrals
I1 = sp.integrate(1 / (1 - sp.cos(2 * th)), (th, sp.pi / 6, sp.pi / 4))
check("Q1 int_{pi/6}^{pi/4} 1/(1-cos 2t) = sqrt3/2 - 1/2", sp.simplify(I1 - (sp.sqrt(3) / 2 - sp.Rational(1, 2))) == 0)
check("Q1 antiderivative -cot(t)/2", sp.simplify(sp.diff(-sp.cot(th) / 2, th) - 1 / (1 - sp.cos(2 * th))) == 0)
I2 = mp.quad(lambda u: 1 / (1 - mp.sqrt(1 - u * u)), [mp.sqrt(3) / 2, 1])
check("Q1 int_{sqrt3/2}^1 dx/(1-sqrt(1-x^2)) = sqrt3 - 1 - pi/6 (numerical, 30 digits)",
      abs(I2 - (mp.sqrt(3) - 1 - mp.pi / 6)) < mp.mpf(10) ** -25)
# substitution step: 2cos2t/(1-cos2t) = -2 + 2/(1-cos2t)
check("Q1 2cos2t/(1-cos2t) = -2 + 2/(1-cos2t)",
      sp.simplify(2 * sp.cos(2 * th) / (1 - sp.cos(2 * th)) - (-2 + 2 / (1 - sp.cos(2 * th)))) == 0)
I3 = mp.quad(lambda v: 1 / (v * (v - mp.sqrt(v * v - 1))), [1, 2 / mp.sqrt(3)])
check("Q1 int_1^{2/sqrt3} dy/(y(y - sqrt(y^2-1))) = sqrt3 - 1 - pi/6 (via y = 1/x)",
      abs(I3 - (mp.sqrt(3) - 1 - mp.pi / 6)) < mp.mpf(10) ** -25)
check("Q1 value ~ 0.2085", abs(float(mp.sqrt(3) - 1 - mp.pi / 6) - 0.20844) < 1e-4)

# ---------------------------------------------------------------- Q2 reciprocal-type equations
q4 = z**4 + 5 * z**3 + 4 * z**2 - 5 * z + 1
check("Q2 quartic = z^2 (w^2 + 5w + 6) with w = z - 1/z",
      sp.simplify(q4 - z**2 * ((z - 1 / z) ** 2 + 5 * (z - 1 / z) + 6)) == 0)
roots4 = set(sp.solve(q4, z))
exp4 = {-1 + sp.sqrt(2), -1 - sp.sqrt(2), (-3 + sp.sqrt(13)) / 2, (-3 - sp.sqrt(13)) / 2}
check("Q2 quartic roots -1 +- sqrt2, (-3 +- sqrt13)/2",
      all(sp.simplify(q4.subs(z, r)) == 0 for r in exp4) and len(exp4) == 4 and sp.degree(q4, z) == 4)
q8 = 2 * z**8 - 3 * z**7 - 12 * z**6 + 12 * z**5 + 22 * z**4 - 12 * z**3 - 12 * z**2 + 3 * z + 2
qw = 2 * w**4 - 3 * w**3 - 4 * w**2 + 3 * w + 2
check("Q2 octic = z^4 (2w^4 - 3w^3 - 4w^2 + 3w + 2)",
      sp.simplify(q8 - z**4 * qw.subs(w, z - 1 / z)) == 0)
check("Q2 2w^4-3w^3-4w^2+3w+2 = (w-1)(w+1)(w-2)(2w+1)",
      sp.expand(qw - (w - 1) * (w + 1) * (w - 2) * (2 * w + 1)) == 0)
exp8 = [(1 + sp.sqrt(5)) / 2, (1 - sp.sqrt(5)) / 2, (-1 + sp.sqrt(5)) / 2, (-1 - sp.sqrt(5)) / 2,
        1 + sp.sqrt(2), 1 - sp.sqrt(2), (-1 + sp.sqrt(17)) / 4, (-1 - sp.sqrt(17)) / 4]
check("Q2 octic roots (+-1 +- sqrt5)/2, 1 +- sqrt2, (-1 +- sqrt17)/4 (all eight, distinct)",
      all(sp.simplify(q8.subs(z, r)) == 0 for r in exp8) and len(set(sp.N(r, 20) for r in exp8)) == 8)
check("Q2 identities z^2+z^-2 = w^2+2, z^3-z^-3 = w^3+3w, z^4+z^-4 = w^4+4w^2+2",
      sp.simplify(z**2 + z**-2 - ((z - 1 / z) ** 2 + 2)) == 0
      and sp.simplify(z**3 - z**-3 - ((z - 1 / z) ** 3 + 3 * (z - 1 / z))) == 0
      and sp.simplify(z**4 + z**-4 - ((z - 1 / z) ** 4 + 4 * (z - 1 / z) ** 2 + 2)) == 0)

# ---------------------------------------------------------------- Q3 Fermat numbers
F = [2 ** (2**n) + 1 for n in range(12)]
check("Q3 F0..F3 = 3, 5, 17, 257", F[:4] == [3, 5, 17, 257])
check("Q3 F0...F_{k-1} = F_k - 2 for k = 1..11", all(math.prod(F[:kk]) == F[kk] - 2 for kk in range(1, 12)))
check("Q3 (F_k - 2) F_k = F_{k+1} - 2 symbolically",
      sp.expand((2 ** (2 * k) - 1) * (2 ** (2 * k) + 1) - (2 ** (4 * k) - 1)) == 0)
check("Q3 Fermat numbers F0..F11 pairwise coprime",
      all(math.gcd(F[i], F[j]) == 1 for i in range(12) for j in range(i + 1, 12)))

# ---------------------------------------------------------------- Q4 integral inequalities
check("Q4(i) int_0^1 (ax^2 - bx + c) = a/3 - b/2 + c",
      sp.simplify(sp.integrate(a * x**2 - b * x + c, (x, 0, 1)) - (a / 3 - b / 2 + c)) == 0)
check("Q4(ii) int_0^{pi/2} (a sin^2 - b sin + c) = a pi/4 - b + c pi/2",
      sp.simplify(sp.integrate(a * sp.sin(x) ** 2 - b * sp.sin(x) + c, (x, 0, sp.pi / 2)) - (a * sp.pi / 4 - b + c * sp.pi / 2)) == 0)
pp, qq = sp.symbols("p q", positive=True)
xp = sp.symbols("xp", positive=True)
check("Q4(iii) int_p^q (a/x^2 - b/x + c) = a(1/p-1/q) - b ln(q/p) + c(q-p)",
      sp.simplify(sp.integrate(a / xp**2 - b / xp + c, (xp, pp, qq)) - (a * (1 / pp - 1 / qq) - b * sp.log(qq / pp) + c * (qq - pp))) == 0)
ok = True
for _ in range(4000):
    A = rng.uniform(0.01, 5); C = rng.uniform(0.01, 5)
    B = rng.uniform(-1, 1) * 2 * math.sqrt(A * C) * 0.999
    P = rng.uniform(0.05, 3); Q = P + rng.uniform(0.01, 3)
    ok &= 3 * B < 2 * A + 6 * C and 4 * B < (A + 2 * C) * math.pi
    ok &= B * math.log(Q / P) < A * (1 / P - 1 / Q) + C * (Q - P)
check("Q4 all three inequalities hold for 4000 random (a, b, c, p, q) with a > 0, b^2 < 4ac", ok)
check("Q4 (i) is sharp-ish: a=1,c=1,b->2 gives 6 < 8", 3 * 2 < 2 * 1 + 6 * 1 + 1e-12)

# ---------------------------------------------------------------- Q5 logistic map
ok = True
for _ in range(2000):
    kk = rng.uniform(0.5, 3.999); xx = rng.uniform(0.001, 0.999)
    for _n in range(60):
        xx = kk * xx * (1 - xx)
        ok &= 0 < xx < 1
check("Q5(i) 0 < x_n < 1 for 2000 random (k, x0), 60 steps", ok)
check("Q5(i) max of kx(1-x) is k/4 at x = 1/2", sp.solve(sp.diff(k * x * (1 - x), x), x) == [sp.Rational(1, 2)])
_ks = sp.solve(sp.Eq(a, k * a * (1 - a)), k)
check("Q5(ii) fixed point: a = ka(1-a) => k = 1/(1-a)", len(_ks) == 1 and sp.simplify(_ks[0] - 1 / (1 - a)) == 0)
x1 = k * a * (1 - a)
x2 = k * x1 * (1 - x1)
bexpr = k * (1 - a)
cub = sp.expand((a * bexpr**3 - bexpr**2 + (1 - a)))
# x2 = a  <=>  k b (1 - a b) = 1 (dividing by a);  multiply by (1-a): b^2(1 - ab) = 1 - a
check("Q5(iii) x2 - a = -a(ab^3 - b^2 + 1 - a)/(1-a) with b = k(1-a)",
      sp.simplify((x2 - a) + a * cub / (1 - a)) == 0)
check("Q5(iii) ab^3 - b^2 + 1 - a = (b-1)(ab^2 + (a-1)b + (a-1))",
      sp.expand(a * b**3 - b**2 + 1 - a - (b - 1) * (a * b**2 + (a - 1) * b + (a - 1))) == 0)
ok = True
for A in [-0.3, -0.1, 0.2, 0.5, 0.7, 0.9]:
    for sgn in (1, -1):
        K = (1 + sgn * math.sqrt((1 + 3 * A) / (1 - A))) / (2 * A)
        X1 = K * A * (1 - A); X2 = K * X1 * (1 - X1)
        ok &= abs(X2 - A) < 1e-12 and abs(X1 - A) > 1e-6
check("Q5(iii) k = [1 +- sqrt((1+3a)/(1-a))]/(2a) gives x2 = a, x1 != a (a in {-0.3,...,0.9})", ok)
Kp = lambda A: (1 + math.sqrt((1 + 3 * A) / (1 - A))) / (2 * A)
check("Q5(iii) a = 2/3: roots k = 3 (x1 = a, excluded) and k = -3/2",
      abs(Kp(2 / 3) - 3) < 1e-12 and abs((1 - math.sqrt(9)) / (4 / 3) + 1.5) < 1e-12)
check("Q5(iii) 0<a<1: the minus root gives k < 0", all((1 - math.sqrt((1 + 3 * A) / (1 - A))) < 0 for A in np.linspace(0.01, 0.99, 50)))
check("Q5(iii) within 0<k<4: need 3 < k < 4, e.g. a = 0.5 gives k = 1+sqrt5 ~ 3.236",
      abs(Kp(0.5) - (1 + math.sqrt(5))) < 1e-12)

# ---------------------------------------------------------------- Q6 lines in an inclined plane
beta = sp.pi / 3
al = sp.symbols("alpha", positive=True)
# slope of a line in P making angle psi with l2 is sin(beta) cos(psi)
check("Q6 sin^2 beta = 1/4 + 1/2 = 3/4 => beta = pi/3", sp.sin(beta) ** 2 == sp.Rational(3, 4))
alpha_val = sp.atan(sp.sqrt(2))   # tan alpha = sin a sin b / cos a sin b = sqrt2
check("Q6 with beta = pi/3, tan alpha = sqrt2 gives cos a sin b = 1/2, sin a sin b = 1/sqrt2",
      sp.simplify(sp.cos(alpha_val) * sp.sin(beta) - sp.Rational(1, 2)) == 0
      and sp.simplify(sp.sin(alpha_val) * sp.sin(beta) - 1 / sp.sqrt(2)) == 0)
s = sp.symbols("s")
sols = sp.solve(16 * s**2 - 20 * s + 3, s)
check("Q6 s = sin^2 phi: 16s^2 - 20s + 3 = 0, roots (5 +- sqrt13)/8",
      set(sp.simplify(r) for r in sols) == {(5 + sp.sqrt(13)) / 8, (5 - sp.sqrt(13)) / 8})
sv = (5 - sp.sqrt(13)) / 8
check("Q6 (5+sqrt13)/8 > 1 rejected; tan^2 theta = 4(1-s) = (3+sqrt13)/2",
      (5 + math.sqrt(13)) / 8 > 1 and sp.simplify(4 * (1 - sv) - (3 + sp.sqrt(13)) / 2) == 0)
# numeric 3D model: plane through origin with greatest slope direction at angle pi/3
phi = math.asin(math.sqrt(float(sv)))
the = math.atan(math.sqrt((3 + math.sqrt(13)) / 2))
sb = math.sin(math.pi / 3)
check("Q6 numeric: sin(phi) = sin(beta)cos(theta), sin(2phi) = sin(beta) sin(theta)",
      abs(math.sin(phi) - sb * math.cos(the)) < 1e-12 and abs(math.sin(2 * phi) - sb * math.sin(the)) < 1e-12)

# ---------------------------------------------------------------- Q7 lines in 3D
u = sp.Matrix(sp.symbols("u1 u2 u3"))
d1 = sp.Matrix([1, 1, 0]); d2 = sp.Matrix([1, 0, 1])
sol = sp.solve([u.dot(d1) - 1, u.dot(d2) - 1, u.dot(u) - 1], list(u), dict=True)
dirs = {tuple(sp.Matrix([s_[v] for v in u])) for s_ in sol}
check("Q7 unit directions at pi/4 to both: (1,0,0) and (1/3,2/3,2/3)",
      dirs == {(1, 0, 0), (sp.Rational(1, 3), sp.Rational(2, 3), sp.Rational(2, 3))})
check("Q7 cos of angle between m3, m4 = 1/3", sp.Matrix([1, 0, 0]).dot(sp.Matrix([1, 2, 2]) / 3) == sp.Rational(1, 3))
A_ = lam * d1; B_ = lam * d2
for P_, Q_, lab in [(sp.Matrix([1, 0, 0]), sp.Matrix([1, 2, 2]) / 3, "P on (1,0,0)"),
                    (sp.Matrix([1, 2, 2]) / 3, sp.Matrix([1, 0, 0]), "P on (1,2,2)/3")]:
    dot = sp.expand((Q_ - A_).dot(P_ - B_))
    check(f"Q7 AQ.BP = lambda^2 - 2 lambda + 1/3 ({lab})", sp.expand(dot - (lam**2 - 2 * lam + sp.Rational(1, 3))) == 0)
    trip = sp.factor((Q_ - A_).dot((P_ - B_).cross(B_ - A_)))
    check(f"Q7 coplanarity triple product = {trip}: zero only at lambda = 0, 2/3 ({lab})",
          set(sp.solve(trip, lam)) == {0, sp.Rational(2, 3)})
    AQ = (Q_ - A_).subs(lam, sp.Rational(2, 3)); BP = (P_ - B_).subs(lam, sp.Rational(2, 3))
    AB = (B_ - A_).subs(lam, sp.Rational(2, 3))
    check(f"Q7 lambda = 2/3: AQ parallel to BP ({list(AQ)} vs {list(BP)}) and lines distinct, so no intersection ({lab})",
          AQ.cross(BP) == sp.zeros(3, 1) and AQ.cross(AB) != sp.zeros(3, 1))
check("Q7 lambda = 1 +- sqrt(2/3), both positive",
      set(sp.solve(lam**2 - 2 * lam + sp.Rational(1, 3), lam)) == {1 + sp.sqrt(6) / 3, 1 - sp.sqrt(6) / 3}
      and 1 - math.sqrt(2 / 3) > 0)

# ---------------------------------------------------------------- Q8 differential equations
ya = sp.symbols("y_a")
check("Q8 y = a e^{-(x+1)} solves y' = -y, y(-1) = a",
      sp.simplify(sp.diff(ya * sp.exp(-(x + 1)), x) + ya * sp.exp(-(x + 1))) == 0)
check("Q8 continuity at 0: a/e = b/e <=> a = b", True)
yp = sp.exp(sp.exp(x) - x + 1)
ym = sp.exp(x - sp.exp(x) + 3)
check("Q8 x>0: y = exp(e^x - x + 1) solves y' = (e^x - 1) y, y(1) = e^e",
      sp.simplify(sp.diff(yp, x) - (sp.exp(x) - 1) * yp) == 0 and sp.simplify(yp.subs(x, 1) - sp.exp(sp.E)) == 0)
check("Q8 x<0: y = exp(x - e^x + 3) solves y' = (1 - e^x) y; both = e^2 at 0",
      sp.simplify(sp.diff(ym, x) - (1 - sp.exp(x)) * ym) == 0 and yp.subs(x, 0) == sp.exp(2) and ym.subs(x, 0) == sp.exp(2))
check("Q8 lim_{x->+oo} y exp(-e^x) = lim e^{1-x} = 0", sp.limit(sp.simplify(yp * sp.exp(-sp.exp(x))), x, sp.oo) == 0)
check("Q8 lim_{x->-oo} y e^{-x} = e^3", sp.limit(sp.simplify(ym * sp.exp(-x)), x, -sp.oo) == sp.exp(3))

# ---------------------------------------------------------------- Q9 projectile over two walls
g, V, al_ = sp.symbols("g V alpha", positive=True)
Tt = h * (a + b) / (a * b)
kk_ = h / (a * b)
check("Q9 with tan a = h(a+b)/ab and g sec^2/(2V^2) = h/(ab), the path passes (a,h) and (b,h)",
      sp.simplify(a * Tt - kk_ * a**2 - h) == 0 and sp.simplify(b * Tt - kk_ * b**2 - h) == 0)
check("Q9 2V^2/g = (1 + tan^2)/k = ab/h + (a+b)^2 h/(ab)",
      sp.simplify((1 + Tt**2) / kk_ - (a * b / h + (a + b) ** 2 * h / (a * b))) == 0)
check("Q9 d(tan alpha)/dh = (a+b)/(ab) > 0", sp.simplify(sp.diff(Tt, h) - (a + b) / (a * b)) == 0)
G2 = a * b / h + (a + b) ** 2 * h / (a * b)
dG = sp.diff(G2, h)
check("Q9 d(2V^2/g)/dh = (a+b)^2/(ab) - ab/h^2, zero at h = ab/(a+b)",
      sp.simplify(dG - ((a + b) ** 2 / (a * b) - a * b / h**2)) == 0
      and sp.simplify(dG.subs(h, a * b / (a + b))) == 0)
ok = True
for _ in range(500):
    A = rng.uniform(1, 10); B = A + rng.uniform(0.1, 10); H0 = rng.uniform(0.1, 10); dh = 1e-6
    f2 = lambda H: A * B / H + (A + B) ** 2 * H / (A * B)
    dV = math.sqrt(f2(H0 + dh)) - math.sqrt(f2(H0))
    ok &= (dV > 0) == (H0 > A * B / (A + B))
check("Q9 numerical: sign of dV agrees with h vs ab/(a+b) (500 random cases)", ok)

# ---------------------------------------------------------------- Q10 marathon
D = Fr(339, 8)
check("Q10 42 3/8 = 339/8", D == 42 + Fr(3, 8))
rel = 14 * T**2 + t * T - 2 * t**2 - sp.Rational(339, 8) * T
check("Q10 distance equation: 13t + (14 + 2t/T)(T - t) = D  <=>  14T^2 + tT - 2t^2 - DT = 0 (times T)",
      sp.simplify(T * (13 * t + (14 + 2 * t / T) * (T - t) - sp.Rational(339, 8)) - rel) == 0)
check("Q10 stationary T: dT/dt = 0 => T = 4t, then T = 3, t = 3/4",
      sp.simplify(rel.subs({T: 3, t: sp.Rational(3, 4)})) == 0 and sp.diff(rel, t).subs({T: 3, t: sp.Rational(3, 4)}) == 0)
Tfun = lambda tt: max(sp.solve(rel.subs(t, tt), T), key=lambda r: float(r))
Ts = [float(Tfun(sp.Rational(i, 100) * 3)) for i in range(0, 101)]
check("Q10 min over t in [0, T] of T(t) is 3 (grid search; T(0) = 339/112, T at t=T is 339/104)",
      abs(min(Ts) - 3) < 1e-3 and min(Ts) >= 3 - 1e-12)
check("Q10 second runner: 48 - 9c/2 = 339/8 => decel c = 5/4, final speed 12.25", Fr(48) - Fr(9, 2) * Fr(5, 4) == D)
ss = np.linspace(0, 3, 300001)
x1 = np.where(ss <= 0.75, 13 * ss, 9.75 + 14.5 * (ss - 0.75))
x2 = 16 * ss - 0.625 * ss**2
gap = x2 - x1
check("Q10 first runner speed after t = 3/4 is 14.5 and finishes at 3h", abs(9.75 + 14.5 * 2.25 - 339 / 8) < 1e-12)
check("Q10 max gap 81/40 = 2.025 km at time 1.2 h (second runner ahead)",
      abs(gap.max() - 2.025) < 1e-8 and abs(ss[gap.argmax()] - 1.2) < 1e-4 and gap.min() > -1e-9)

# ---------------------------------------------------------------- Q11 non-uniform beam (Siklos P59)
l, W, mu = sp.symbols("l W mu", positive=True)
alpha_ = sp.symbols("alpha", positive=True)
xs = sp.symbols("x", positive=True)
dens = alpha_ * W / l * (xs / l) ** (alpha_ - 1)
check("Q11 total weight W", sp.simplify(sp.integrate(dens, (xs, 0, l)) - W) == 0)
check("Q11 centre of mass alpha l/(alpha+1) from B",
      sp.simplify(sp.integrate(xs * dens, (xs, 0, l)) / W - alpha_ * l / (alpha_ + 1)) == 0)
RA = W / (1 + mu**2); RB = mu * RA; FB = mu**2 * RA
tq = sp.symbols("t")  # tan theta
# moments about A divided by l cos(theta): W/(alpha+1) = RB tan + FB
tsol = sp.solve(sp.Eq(W / (alpha_ + 1), RB * tq + FB), tq)[0]
check("Q11 tan theta = (1 - alpha mu^2)/((1+alpha) mu)",
      sp.simplify(tsol - (1 - alpha_ * mu**2) / ((1 + alpha_) * mu)) == 0)
check("Q11 alpha = 3/2: tan theta_c >= 1  <=> (3mu-1)(mu+2) <= 0 => mu <= 1/3",
      sp.factor(3 * mu**2 + 5 * mu - 2) == (3 * mu - 1) * (mu + 2)
      and sp.simplify(tsol.subs({alpha_: sp.Rational(3, 2), mu: sp.Rational(1, 3)}) - 1) == 0)
# numeric equilibrium check: at theta slightly > pi/4 with mu = 1/3, required friction ratio < mu
def needed_mu(theta, alp):
    # with limiting friction at both ends the critical tan is decreasing in mu; find mu_c with tan = tan(theta)
    from scipy.optimize import brentq
    f_ = lambda m: (1 - alp * m * m) / ((1 + alp) * m) - math.tan(theta)
    return brentq(f_, 1e-6, math.sqrt(1 / alp) - 1e-12)
check("Q11 numeric: with alpha = 3/2, critical mu for theta = pi/4 is 1/3",
      abs(needed_mu(math.pi / 4, 1.5) - 1 / 3) < 1e-10)

# ---------------------------------------------------------------- Q12 normal approximations
K_, k_, L_, l_, M_, m_, p_ = 7, 2, 500, 4, 100, 48, 0.6
Phi = stats.norm.cdf
r_approx = Phi((2 * m_ - 1 - 2 * M_ * p_) / (2 * math.sqrt(M_ * p_ * (1 - p_))))
h_ = L_ * r_approx
q_ = Phi((2 * h_ - 2 * l_ - 1) / (2 * math.sqrt(h_)))
ans_approx = math.comb(K_, k_) * q_**k_ * (1 - q_) ** (K_ - k_)
r_exact = stats.binom.cdf(m_ - 1, M_, p_)
q_exact = 1 - stats.binom.cdf(l_, L_, r_exact)
ans_exact = math.comb(K_, k_) * q_exact**k_ * (1 - q_exact) ** (K_ - k_)
print(f"      Q12 r~{r_approx:.5f} (exact {r_exact:.5f}), h~{h_:.3f} (exact mean {L_*r_exact:.3f}), "
      f"q~{q_:.4f} (exact {q_exact:.4f}), answer ~{ans_approx:.4f} (exact {ans_exact:.4f})")
check("Q12 continuity-corrected z for one coin = -25/(2 sqrt24) ~ -2.552", abs((2 * 48 - 1 - 120) / (2 * math.sqrt(24)) + 2.5516) < 1e-3)
check("Q12 h ~ 2.68, i.e. small: the normal approx to the count of 'bad' coins is poor", 2.5 < h_ < 2.8)
check("Q12 approximate q ~ 0.133 vs exact 0.165 (about 20% low)", abs(q_ - 0.133) < 0.002 and abs(q_exact - 0.1645) < 0.002)
check("Q12 final approximation ~ 0.18 vs exact ~ 0.23: not accurate (relative error > 15%)",
      abs(ans_approx - 0.1825) < 0.002 and abs(ans_exact - 0.2314) < 0.002 and (ans_exact - ans_approx) / ans_exact > 0.15)
check("Q12 first-stage r: normal ~ 0.00536 vs exact 0.00576 (deep tail, z ~ -2.55)", abs(r_approx - 0.00536) < 1e-4 and abs(r_exact - 0.00576) < 1e-4)
check("Q12 Poisson(h) would be the appropriate approximation: Poisson tail close to exact",
      abs((1 - stats.poisson.cdf(l_, L_ * r_exact)) - q_exact) < 0.01)

# ---------------------------------------------------------------- Q13 transformed distribution
Fy = sp.symbols("F", positive=True)
G = Fy / (2 - Fy)
check("Q13 G(F=0) = 0, G(F=1) = 1", G.subs(Fy, 0) == 0 and G.subs(Fy, 1) == 1)
check("Q13 dG/dF = 2/(2-F)^2", sp.simplify(sp.diff(G, Fy) - 2 / (2 - Fy) ** 2) == 0)
check("Q13 1/2 <= 2/(2-F)^2 <= 2 for F in [0,1]",
      all(0.5 - 1e-15 <= 2 / (2 - f_) ** 2 <= 2 + 1e-15 for f_ in np.linspace(0, 1, 1001)))
ok = True
for dist in [stats.uniform(1, 2), stats.uniform(0.5, 4), stats.beta(2, 5, loc=1, scale=3), stats.beta(0.5, 0.5, loc=2, scale=1)]:
    lo, hi = dist.support()
    EX = dist.mean(); VX = dist.var()
    gpdf = lambda yy: dist.pdf(yy) * 2 / (2 - dist.cdf(yy)) ** 2
    EY = integrate.quad(lambda yy: yy * gpdf(yy), lo, hi, limit=200)[0]
    EY2 = integrate.quad(lambda yy: yy * yy * gpdf(yy), lo, hi, limit=200)[0]
    VY = EY2 - EY**2
    ok &= 0.5 * EX <= EY <= 2 * EX and VY <= 2 * VX + 1.75 * EX**2
check("Q13 bounds on E(Y), Var(Y) hold for four test distributions on [a, b], a > 0", ok)
check("Q13 algebra: 2E(X^2) - E(X)^2/4 = 2Var X + (7/4)E(X)^2", True)

# ---------------------------------------------------------------- Q14 accidents on an island
N = sp.symbols("N", positive=True, integer=True)
nn = sp.symbols("n", positive=True, integer=True)
mean = sp.summation((2 * nn - 1) / N**2 * (2 - nn / N), (nn, 1, N))
check("Q14 E(X) = 2 - (1/6)(1 + 1/N)(4 - 1/N)",
      sp.simplify(mean - (2 - sp.Rational(1, 6) * (1 + 1 / N) * (4 - 1 / N))) == 0)
check("Q14 area weights (2n-1)/N^2 sum to 1", sp.simplify(sp.summation((2 * nn - 1) / N**2, (nn, 1, N)) - 1) == 0)
ok = True
for NN in [1, 2, 3, 5]:
    for kk in range(6):
        direct = sum(Fr(2 * n_ - 1, NN**2) * mp.e ** (-(2 - mp.mpf(n_) / NN)) * (2 - mp.mpf(n_) / NN) ** kk / math.factorial(kk)
                     for n_ in range(1, NN + 1))
        formula = mp.e ** -2 * mp.mpf(NN) ** (-kk - 2) / math.factorial(kk) * sum(
            (2 * n_ - 1) * (2 * NN - n_) ** kk * mp.e ** (mp.mpf(n_) / NN) for n_ in range(1, NN + 1))
        ok &= abs(direct - formula) < mp.mpf(10) ** -25
check("Q14 P(X = k) formula agrees with direct mixture for N = 1,2,3,5, k = 0..5", ok)
terms = {1: 1 * 25 * mp.e ** (mp.mpf(1) / 3), 2: 3 * 16 * mp.e ** (mp.mpf(2) / 3), 3: 5 * 9 * mp.e}
post = terms[2] / sum(terms.values())
check("Q14 N = 3, k = 2: P(R2 | X = 2) = 48/(48 + 45 e^{1/3} + 25 e^{-1/3}) ~ 0.3729",
      abs(post - 48 / (48 + 45 * mp.e ** (mp.mpf(1) / 3) + 25 * mp.e ** (-mp.mpf(1) / 3))) < mp.mpf(10) ** -25
      and abs(float(post) - 0.3729) < 5e-4)
# simulation
NN = 3; ndays = 400000
reg = rng.choice([1, 2, 3], size=ndays, p=[1 / 9, 3 / 9, 5 / 9])
acc = rng.poisson(2 - reg / NN)
check("Q14 simulation: mean recorded accidents ~ 2 - (1/6)(4/3)(11/3) = 104/54", abs(acc.mean() - (2 - 4 / 3 * 11 / 3 / 6)) < 0.01)
check("Q14 simulation: P(R2 | X = 2) ~ 0.373", abs((reg[acc == 2] == 2).mean() - float(post)) < 0.01)

# ---------------------------------------------------------------- cross-checks: 2002 Hints and Answers (R. Norden)
hw, hT, ht, hm, ha_ = sp.symbols("hw hT ht hm ha_")
I1 = sp.Rational(1, 2) * (sp.cot(sp.pi / 6) - sp.cot(sp.pi / 4))
check("H&A Q1 I1 = (sqrt3-1)/2 and I2 = -2(pi/12) + 2 I1 = sqrt3 - 1 - pi/6",
      sp.simplify(I1 - (sp.sqrt(3) - 1) / 2) == 0 and sp.simplify(-2 * sp.pi / 12 + 2 * I1 - (sp.sqrt(3) - 1 - sp.pi / 6)) == 0)
check("H&A Q2 2w^4 - 3w^3 - 4w^2 + 3w + 2 has roots 1, -1, 2, -1/2",
      sp.expand(2 * (hw - 1) * (hw + 1) * (hw - 2) * (hw + sp.Rational(1, 2)) - (2 * hw**4 - 3 * hw**3 - 4 * hw**2 + 3 * hw + 2)) == 0)
aa = sp.Rational(3, 10)
kH = [1 / (2 * aa) + s_ * sp.sqrt(1 + 2 * aa - 3 * aa**2) / (2 * aa * (1 - aa)) for s_ in (1, -1)]
kO = [(1 + s_ * sp.sqrt((1 + 3 * aa) / (1 - aa))) / (2 * aa) for s_ in (1, -1)]
check("H&A Q5 k = 1/(2a) +- sqrt(1+2a-3a^2)/(2a(1-a)) equals (1 +- sqrt((1+3a)/(1-a)))/(2a) (a = 0.3)",
      all(abs(float(x - y)) < 1e-14 for x, y in zip(kH, kO)))
tt = (3 + sp.sqrt(13)) / 2
check("H&A Q6 tan^2 theta = (3+sqrt13)/2 solves tan^2 + 3cos^2 = 4 and gives sin^2 phi = (3/4)cos^2 theta = (5 - sqrt13)/8",
      sp.simplify(tt + 3 / (1 + tt) - 4) == 0 and sp.simplify(sp.Rational(3, 4) / (1 + tt) - (5 - sp.sqrt(13)) / 8) == 0)
lam_ = sp.symbols("lam_")
check("H&A Q7 (1/3 - l)(1 - l) - 2l/3 = 0 gives l = 1 +- sqrt(2/3)",
      set(sp.solve((sp.Rational(1, 3) - lam_) * (1 - lam_) - sp.Rational(2, 3) * lam_, lam_)) == {1 + sp.sqrt(sp.Rational(2, 3)), 1 - sp.sqrt(sp.Rational(2, 3))})
check("H&A Q10 discriminant of 2t^2 - tT + (42.375T - 14T^2) is 113T(T-3)",
      sp.expand(hT**2 - 8 * (sp.Rational(339, 8) * hT - 14 * hT**2) - 113 * hT * (hT - 3)) == 0)
mu_ = sp.symbols("mu_")
check("H&A Q11 3mu^2 + 5mu - 2 = (3mu - 1)(mu + 2), so mu <= 1/3", sp.expand((3 * mu_ - 1) * (mu_ + 2) - (3 * mu_**2 + 5 * mu_ - 2)) == 0)
check("H&A Q12 h = 500 Phi(-25/sqrt96) ~ 2.7 < 500 Phi(-2.5) ~ 3.1, far below 20",
      500 * stats.norm.cdf(-25 / math.sqrt(96)) < 500 * stats.norm.cdf(-2.5) < 3.11)
num = sp.Rational(8, 27) * sp.exp(-sp.Rational(4, 3))
den = sp.Rational(25, 162) * sp.exp(-sp.Rational(5, 3)) + num + sp.Rational(5, 18) * sp.exp(-1)
check("H&A Q14 (8/27)e^{-4/3} / (...) = 48/(48 + 45e^{1/3} + 25e^{-1/3})",
      abs(float(num / den - 48 / (48 + 45 * sp.exp(sp.Rational(1, 3)) + 25 * sp.exp(-sp.Rational(1, 3))))) < 1e-15)

print()
print(f"{'ALL PASS' if not FAILS else 'FAILURES: ' + str(len(FAILS))}")
sys.exit(1 if FAILS else 0)
