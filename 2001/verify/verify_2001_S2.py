"""Independent checks of every numerical/algebraic answer in the 2001 STEP II mark scheme.

Run:  python3 2001/verify/verify_2001_S2.py
Each check prints PASS/FAIL; the script exits non-zero if any check fails.
"""
import math
import sys
from fractions import Fraction as Fr

import mpmath as mp
import numpy as np
import sympy as sp
from scipy import integrate, optimize, stats

FAILS = []
rng = np.random.default_rng(2001)


def check(name, cond):
    print(("PASS  " if cond else "FAIL  ") + name)
    if not cond:
        FAILS.append(name)


x, y, t, k, lam, p = sp.symbols("x y t k lambda p", real=True)
mp.mp.dps = 40

# ---------------------------------------------------------------- Q1 binomial approximations
ser = sp.series(sp.sqrt(1 - x), x, 0, 4).removeO()
check("Q1 sqrt(1-x) = 1 - x/2 - x^2/8 - x^3/16 + ...",
      sp.expand(ser - (1 - x / 2 - x**2 / 8 - x**3 / 16)) == 0)
quad = 1 - Fr(1, 200) - Fr(1, 80000)
check("Q1 sqrt(99/100) ~ 0.9949875 = 1 - 1/200 - 1/80000", quad == Fr(9949875, 10**7))
check("Q1 sqrt(11) = (10/3) sqrt(0.99) ~ (10/3)*0.9949875 = 79599/24000", Fr(10, 3) * quad == Fr(79599, 24000))
err = mp.mpf(79599) / 24000 - mp.sqrt(11)
check("Q1 error in sqrt(11): first neglected term (10/3)*1e-6/16 = 2.08e-7, true error 2.10e-7; both 2e-7 to 1 s.f., approximation too big",
      err > 0 and abs(err - mp.mpf(10) / 3 * mp.mpf("1e-6") / 16) < 2e-9 and abs(float(err) - 2e-7) < 0.5e-7)
check("Q1 9*1111 = 9999 = 10^4 (1 - 10^-4)", 9 * 1111 == 9999)
approx = Fr(100, 3) * (1 - Fr(1, 20000) - Fr(1, 800000000))
check("Q1 sqrt(1111) ~ 799959999/24000000", approx == Fr(799959999, 24000000))
err2 = mp.mpf(799959999) / 24000000 - mp.sqrt(1111)
check("Q1 error in sqrt(1111) ~ 2.08e-12, i.e. 'about 2e-12'", abs(err2 - mp.mpf(100) / 3 * mp.mpf("1e-12") / 16) < 1e-15)

# ---------------------------------------------------------------- Q2 integer parts
def floor_sum(N):
    return sum((-1) ** (kk // N) * kk for kk in range(1, 2 * N + 1))


check("Q2 sum (-1)^[k/N] k = 2N - N^2 for N = 1..300", all(floor_sum(N) == 2 * N - N * N for N in range(1, 301)))


def S(N):
    return sum(Fr((-1) ** (kk // N), 2**kk) for kk in range(1, 2 * N + 1))


check("Q2 S_N = 1 - 2^(2-N) + 3*2^(-2N) for N = 1..60",
      all(S(N) == 1 - Fr(4, 2**N) + Fr(3, 4**N) for N in range(1, 61)))
check("Q2 S_1 = -1/4, S_2 = 3/16", S(1) == Fr(-1, 4) and S(2) == Fr(3, 16))
check("Q2 S_N -> 1", abs(float(S(60)) - 1) < 1e-15)

# ---------------------------------------------------------------- Q3 cuboid
l = sp.symbols("l", positive=True)
A = sp.Matrix([0, 0, 0]); B = sp.Matrix([2, 0, 0]); C = sp.Matrix([2, 1, 0]); D = sp.Matrix([0, 1, 0])
E = A + sp.Matrix([0, 0, l]); F = B + sp.Matrix([0, 0, l]); G = C + sp.Matrix([0, 0, l]); H = D + sp.Matrix([0, 0, l])
AG, BH = G - A, H - B
check("Q3 AG.BH = lambda^2 - 3", sp.simplify(AG.dot(BH) - (l**2 - 3)) == 0)
check("Q3 |AG|^2 = |BH|^2 = 5 + lambda^2", sp.simplify(AG.dot(AG) - (5 + l**2)) == 0 and sp.simplify(BH.dot(BH) - (5 + l**2)) == 0)
R = (2 * l) / (2 * (2 * 1 + 2 * l + 1 * l))
check("Q3 R = lambda/(2+3lambda)", sp.simplify(R - l / (2 + 3 * l)) == 0)
check("Q3 1/3 - R = 2/(3(2+3lambda)) > 0", sp.simplify(sp.Rational(1, 3) - R - 2 / (3 * (2 + 3 * l))) == 0)
check("Q3 R >= 1/4 <=> lambda >= 2 (R increasing, R(2) = 1/4)",
      R.subs(l, 2) == sp.Rational(1, 4) and sp.simplify(sp.diff(R, l) - 2 / (2 + 3 * l) ** 2) == 0)
cosa = (l**2 - 3) / (l**2 + 5)
check("Q3 cos(alpha) = 1 - 8/(lambda^2+5), increasing; = 1/9 at lambda = 2",
      sp.simplify(cosa - (1 - 8 / (l**2 + 5))) == 0 and cosa.subs(l, 2) == sp.Rational(1, 9))
ok = True
for lv in np.linspace(0.01, 50, 2000):
    v1 = np.array([2, 1, lv]); v2 = np.array([-2, 1, lv])
    ang = math.acos(abs(v1 @ v2) / (v1 @ v1))
    ok &= abs(math.cos(ang) - abs((3 - lv**2) / (5 + lv**2))) < 1e-12
    if lv / (2 + 3 * lv) >= 0.25:
        ok &= ang <= math.acos(1 / 9) + 1e-12
check("Q3 numeric: acute angle formula and alpha <= arccos(1/9) when R >= 1/4", ok)

# ---------------------------------------------------------------- Q4 trigonometric roots
P_, Q_, R_ = sp.symbols("P Q R", real=True)
f = P_ * sp.sin(x) + Q_ * sp.sin(2 * x) + R_ * sp.sin(3 * x)
c = sp.symbols("c")
fact = sp.sin(x) * (4 * R_ * sp.cos(x) ** 2 + 2 * Q_ * sp.cos(x) + P_ - R_)
check("Q4 f = sin x (4R cos^2 x + 2Q cos x + P - R)", sp.simplify(sp.expand_trig(f - fact)) == 0)
check("Q4 discriminant of 4Rc^2+2Qc+P-R is 4(Q^2 - 4R(P-R))",
      sp.expand(sp.discriminant(4 * R_ * c**2 + 2 * Q_ * c + P_ - R_, c) - 4 * (Q_**2 - 4 * R_ * (P_ - R_))) == 0)
th = sp.symbols("theta")
gfac = -2 * sp.sin(th) * (2 * sp.cos(th) + 1) * (sp.cos(th) - 1)
check("Q4 sin th + sin 2th - sin 3th = -2 sin th (2cos th + 1)(cos th - 1)",
      sp.simplify(sp.expand_trig(sp.sin(th) + sp.sin(2 * th) - sp.sin(3 * th) - gfac)) == 0)
check("Q4 P=1,Q=1,R=-1 fails Q^2 < 4R(P-R) (so other roots exist)", not (1 < 4 * (-1) * (1 + 1)))


def largest_root(n):
    g = lambda xx: math.sin(2 * n * xx) + math.sin(4 * n * xx) - math.sin(6 * n * xx)
    xs = np.linspace(1e-9, math.pi / 2 - 1e-9, 200001)
    best = None
    vals = [g(v) for v in xs]
    for i in range(len(xs) - 1):
        if vals[i] == 0 or vals[i] * vals[i + 1] < 0:
            best = optimize.brentq(g, xs[i], xs[i + 1])
    # double roots (cos th = 1 touch) do not change sign; they are at th = 2m pi, x = m pi/n, below the answer anyway
    return best


ok = True
for n in range(1, 9):
    exp_ = math.pi / 2 - (math.pi / (3 * n) if n % 2 == 0 else math.pi / (6 * n))
    r = largest_root(n)
    ok &= abs(r - exp_) < 1e-7
check("Q4 largest root in (0, pi/2): pi/2 - pi/(3n) (n even), pi/2 - pi/(6n) (n odd), n = 1..8", ok)

# ---------------------------------------------------------------- Q5 curve sketching (Siklos P50)
y1 = x**2 * sp.exp(-x**2) / 2
check("Q5 C1: y = x^2 e^{-x^2}/2 has the given gradient and y(0)=0",
      sp.simplify(sp.diff(y1, x) - x * (1 - x**2) * sp.exp(-x**2)) == 0 and y1.subs(x, 0) == 0)
check("Q5 C1 maxima at (+-1, e^{-1}/2)", sp.simplify(y1.subs(x, 1) - sp.exp(-1) / 2) == 0 and y1.subs(x, -1) == y1.subs(x, 1))
d2 = sp.diff(x * (1 - x**2) * sp.exp(-x**2), x)
check("Q5 C1 y'' = (2x^4 - 5x^2 + 1)e^{-x^2}: +1 at 0, -2/e at +-1",
      sp.simplify(d2 - (2 * x**4 - 5 * x**2 + 1) * sp.exp(-x**2)) == 0 and d2.subs(x, 0) == 1
      and sp.simplify(d2.subs(x, 1) + 2 * sp.exp(-1)) == 0)
kval = integrate.quad(lambda s: s * (1 - s * s) * math.exp(-s**3), 0, 1)[0]
check("Q5 k = int_0^1 x(1-x^2)e^{-x^3} dx = %.6f > e^{-1}/2 = %.6f" % (kval, math.exp(-1) / 2), kval > math.exp(-1) / 2)
d2b = sp.diff(x * (1 - x**2) * sp.exp(-x**3), x)
check("Q5 C2: y''(0) = 1 > 0 (min), y''(1) = -2/e < 0 (max)",
      d2b.subs(x, 0) == 1 and sp.simplify(d2b.subs(x, 1) + 2 * sp.exp(-1)) == 0)
lim2 = integrate.quad(lambda s: s * (1 - s * s) * math.exp(-s**3), 0, np.inf)[0]
check("Q5 aside: C2 tends to %.4f (not 0) as x -> +inf (Siklos quotes ~0.153)" % lim2, abs(lim2 - 0.153) < 0.001)

# ---------------------------------------------------------------- Q6 integrals
check("Q6 int_0^1 x^4/(1+x^2) = pi/4 - 2/3",
      sp.simplify(sp.integrate(x**4 / (1 + x**2), (x, 0, 1)) - (sp.pi / 4 - sp.Rational(2, 3))) == 0)
xs = np.linspace(-0.99, 50, 400)
check("Q6 arctan((1-x)/(1+x)) = pi/4 - arctan x for x > -1",
      max(abs(math.atan((1 - v) / (1 + v)) - (math.pi / 4 - math.atan(v))) for v in xs) < 1e-12)
check("Q6 int_0^1 x^3 arctan x = 1/6", sp.simplify(sp.integrate(x**3 * sp.atan(x), (x, 0, 1)) - sp.Rational(1, 6)) == 0)
I1 = mp.quad(lambda s: s**3 * mp.atan((1 - s) / (1 + s)), [0, 1])
check("Q6(i) = pi/16 - 1/6 = %.10f" % float(mp.pi / 16 - mp.mpf(1) / 6), abs(I1 - (mp.pi / 16 - mp.mpf(1) / 6)) < 1e-30)
I2 = mp.quad(lambda s: (1 - s) ** 3 / (1 + s) ** 5 * mp.atan(s), [0, 1])
check("Q6(ii) = pi/32 - 1/12 = half of (i)", abs(I2 - (mp.pi / 32 - mp.mpf(1) / 12)) < 1e-30)
yy = (1 - x) / (1 + x)
jac = sp.simplify((1 - yy) ** 3 / (1 + yy) ** 5 * sp.diff(yy, x))
check("Q6(ii) substitution y = (1-x)/(1+x): integrand factor becomes -x^3/2 dx", sp.simplify(jac + x**3 / 2) == 0)

# ---------------------------------------------------------------- Q7 dodecagon
w = sp.exp(sp.I * sp.pi / 6)
O_, P0 = 0, 2
Q0 = P0 + 2 * w
R0 = Q0 + 2 * w**2
S0 = R0 + 2 * w**3
check("Q7 Q = 2 + sqrt3 + i", sp.simplify(sp.expand_complex(Q0) - (2 + sp.sqrt(3) + sp.I)) == 0)
check("Q7 S = (3+sqrt3)(1+i)", sp.simplify(sp.expand_complex(S0) - (3 + sp.sqrt(3)) * (1 + sp.I)) == 0)
Cc = 1 + sp.I * (2 + sp.sqrt(3))
check("Q7 centre C = 1 + (2+sqrt3)i equidistant from O, P, Q",
      all(sp.simplify(sp.Abs(Cc - z) ** 2 - sp.Abs(Cc) ** 2) == 0 for z in [P0, sp.expand_complex(Q0)]))
check("Q7 arg C = 5pi/12 (tan 75 deg = 2 + sqrt3)", sp.simplify(sp.tan(5 * sp.pi / 12) - (2 + sp.sqrt(3))) == 0)
newS = sp.expand_complex(S0 * sp.exp(sp.I * 7 * sp.pi / 12))
check("Q7 rotate by 7pi/12: S -> -(3sqrt2+sqrt6)(sqrt3 - i)/2",
      sp.simplify(newS + (3 * sp.sqrt(2) + sp.sqrt(6)) * (sp.sqrt(3) - sp.I) / 2) == 0)
Crot = complex(sp.N(Cc * sp.exp(sp.I * 7 * sp.pi / 12), 30))
check("Q7 rotated C lies on the negative real axis (and no smaller anticlockwise turn puts C on the axis)",
      abs(Crot.imag) < 1e-20 and Crot.real < 0 and abs(float(sp.arg(Cc)) - 5 * math.pi / 12) < 1e-15)
verts = [complex(sp.N(Cc)) + (0 - complex(sp.N(Cc))) * np.exp(-1j * math.pi / 6 * j) for j in range(12)]
check("Q7 all 12 vertices have Im >= 0 (polygon in the upper half-plane)", min(v.imag for v in verts) > -1e-12)

# ---------------------------------------------------------------- Q8 periodic coefficient
f8 = lambda s: 2 + math.sin(2 * math.pi * s)
F1 = integrate.quad(f8, 0, 1)[0]
ok = all(abs(integrate.quad(f8, 0, n, limit=200)[0] - n * F1) < 1e-8 for n in range(1, 8))
check("Q8 example f = 2 + sin 2pi x: F(n) = nF(1) for n = 1..7", ok)
sol = integrate.solve_ivp(lambda s, Y: -f8(s) * Y, [0, 6], [1.0], rtol=1e-11, atol=1e-14, dense_output=True)
ok = all(abs(sol.sol(n)[0] - math.exp(-n * F1)) < 1e-8 for n in range(1, 7))
check("Q8 ODE y' + f y = 0, y(0)=1: y(n) = e^{-nF(1)} -> 0 (numerical, n = 1..6)", ok)
f8b = lambda s: 1.5 + math.cos(2 * math.pi * s) ** 3 + 0.2 * math.sin(6 * math.pi * s)
F1b = integrate.quad(f8b, 0, 1)[0]
check("Q8 another positive period-1 f: F(n) = nF(1)",
      all(abs(integrate.quad(f8b, 0, n, limit=200)[0] - n * F1b) < 1e-8 for n in range(1, 6)))

# ---------------------------------------------------------------- Q9 air resistance
a_, b_, u_, g_ = sp.symbols("alpha beta u g", positive=True)
X = sp.symbols("X", positive=True)
work = sp.integrate(a_ * sp.exp(-b_ * X), (X, 0, x))
check("Q9 energy expended = (alpha/beta)(1 - e^{-beta x})", sp.simplify(work - a_ / b_ * (1 - sp.exp(-b_ * x))) == 0)
v2 = u_**2 - 2 * work
check("Q9 F = beta v^2/2 + alpha - beta u^2/2", sp.simplify(a_ * sp.exp(-b_ * x) - (b_ * v2 / 2 + a_ - b_ * u_**2 / 2)) == 0)
# numerical: resistance = beta v^2 /2, solve upward motion, compare with F formula, then top: F = g
al, be, uu, gg = 30.0, 0.4, 9.0, 9.8
al = 0.5 * be * uu**2 + gg
up = integrate.solve_ivp(lambda s, Y: [Y[1], -gg - 0.5 * be * Y[1] ** 2], [0, 5], [0, uu],
                         rtol=1e-11, atol=1e-12, events=lambda s, Y: Y[1], dense_output=True)
ok = True
for s in np.linspace(0, up.t_events[0][0], 30):
    hgt, vel = up.sol(s)
    ok &= abs((gg + 0.5 * be * vel**2) - al * math.exp(-be * hgt)) < 1e-6
check("Q9 resistance beta v^2/2 with alpha = beta u^2/2 + g reproduces F = alpha e^{-beta x} (numerical)", ok)
down = integrate.solve_ivp(lambda s, Y: [Y[1], gg - 0.5 * be * Y[1] ** 2], [0, 6], [0, 0], rtol=1e-11, atol=1e-12, dense_output=True)
ok = True
for s in np.linspace(0.05, 6, 30):
    yd, vd = down.sol(s)
    ok &= abs(0.5 * be * vd**2 - gg * (1 - math.exp(-be * yd))) < 1e-6
check("Q9 downward resistance = g(1 - e^{-beta y}) (numerical)", ok)

# ---------------------------------------------------------------- Q10 collisions
m_, kk, e1, e2, U = sp.symbols("m k e1 e2 u", positive=True)
vA = U * (1 - kk * e1) / (1 + kk)
vB = U * (1 + e1) / (1 + kk)
check("Q10 momentum and restitution after A-B impact",
      sp.simplify(m_ * vA + kk * m_ * vB - m_ * U) == 0 and sp.simplify(vB - vA - e1 * U) == 0)
check("Q10 second collision iff vA > -e2 vB  <=>  k e1 < 1 + e2(1+e1)",
      sp.simplify((vA + e2 * vB) * (1 + kk) / U - (1 + e2 * (1 + e1) - kk * e1)) == 0)
KE = (m_ * vA**2 + kk * m_ * (e2 * vB) ** 2) / 2
KEs = sp.simplify(KE.subs({e1: sp.Rational(1, 3), e2: sp.Rational(1, 2)}))
check("Q10 KE = m u^2 (k^2 - 2k + 9) / (18 (1+k)^2)", sp.simplify(KEs - m_ * U**2 * (kk**2 - 2 * kk + 9) / (18 * (1 + kk) ** 2)) == 0)
check("Q10 KE - m u^2/27 = m u^2 (k-5)^2 / (54 (1+k)^2) > 0 for k < 5",
      sp.simplify(KEs - m_ * U**2 / 27 - m_ * U**2 * (kk - 5) ** 2 / (54 * (1 + kk) ** 2)) == 0)
check("Q10 with e1=1/3, e2=1/2 the second-collision bound is k < 5", (1 + Fr(1, 2) * (1 + Fr(1, 3))) / Fr(1, 3) == 5)

# ---------------------------------------------------------------- Q11 missile
uu_, vv, ve, gg_, Dd = sp.symbols("u v v_e g D", positive=True)
Hh = vv**2 / (2 * gg_)
tt = (ve + sp.sqrt(ve**2 + 2 * gg_ * Hh)) / gg_
check("Q11 fall time from H = v^2/2g with initial upward v_e satisfies -H = v_e t - g t^2/2",
      sp.simplify(ve * tt - gg_ * tt**2 / 2 + Hh) == 0)
Rr = uu_ * vv / gg_ + uu_ * tt
check("Q11 gR/u = v + v_e + sqrt(v_e^2 + v^2)", sp.simplify(gg_ * Rr / uu_ - (vv + ve + sp.sqrt(ve**2 + vv**2))) == 0)
cc = (gg_ * Dd - uu_ * vv) / uu_
thr = (cc**2 - vv**2) / (2 * cc)
check("Q11 threshold (c^2 - v^2)/(2c), c = gD/u - v, equals (gD/2u)(gD-2uv)/(gD-uv)",
      sp.simplify(thr - gg_ * Dd / (2 * uu_) * (gg_ * Dd - 2 * uu_ * vv) / (gg_ * Dd - uu_ * vv)) == 0)
ok = True
for _ in range(3000):
    u0, v0, g0 = rng.uniform(1, 20), rng.uniform(1, 20), 9.8
    D0 = 2 * u0 * v0 / g0 * rng.uniform(1.001, 4)
    thr0 = g0 * D0 / (2 * u0) * (g0 * D0 - 2 * u0 * v0) / (g0 * D0 - u0 * v0)
    for ve0 in [thr0 * 0.98, thr0 * 1.02]:
        R0 = u0 / g0 * (v0 + ve0 + math.sqrt(ve0**2 + v0**2))
        ok &= (R0 > D0) == (ve0 > thr0)
check("Q11 numeric: R > D exactly when v_e exceeds the threshold (3000 random cases)", ok)

# ---------------------------------------------------------------- Q12 lottery (Siklos P69)
lam12 = 2.8
pm = [stats.poisson.pmf(j, lam12) for j in range(10)]
check("Q12 Poisson(2.8) mode is 2, so most probable number of winning tickets is 3", int(np.argmax(pm)) == 2)
Nb = 10**6
bm = [stats.binom.pmf(j, int(2.8 * Nb), 1 / Nb) for j in range(10)]
check("Q12 exact Binomial(2.8N, 1/N) has the same mode 2 (N = 10^6)", int(np.argmax(bm)) == 2)
Ewin = sum(stats.poisson.pmf(j, lam12) / (j + 1) for j in range(200))
check("Q12 E[1/(X+1)] = (1 - e^{-2.8})/2.8 = 5(1-e^{-2.8})/14", abs(Ewin - 5 * (1 - math.exp(-2.8)) / 14) < 1e-14)
Ebin = sum(stats.binom.pmf(j, int(2.8 * 1000), 1 / 1000) / (j + 1) for j in range(200))
check("Q12 binomial (N=1000) value agrees to 1e-3", abs(Ebin - Ewin) < 1e-3)
ratios_ok = (2.8 / 1 > 1) and (2.8 / 2 > 1) and (2.8 / 3 < 1)
check("Q12 p_j/p_{j-1} = 2.8/j: >1 for j=1,2, <1 for j>=3", ratios_ok)

# ---------------------------------------------------------------- Q13 light bulbs
al_, kq = sp.symbols("alpha k", positive=True)
T_ = sp.symbols("T", positive=True)
mean = sp.integrate((1 + kq * T_) ** (-al_), (T_, 0, sp.oo), conds="none")
check("Q13 mean m = 1/(k(alpha-1)) (alpha > 1)", sp.simplify(mean.subs(al_, 3) - 1 / (2 * kq)) == 0
      and abs(float(integrate.quad(lambda s: (1 + 0.01 * s) ** -2.5, 0, np.inf)[0]) - 1 / (0.01 * 1.5)) < 1e-6)
Mmed = (2 ** (1 / al_) - 1) / kq
check("Q13 median M = (2^{1/alpha} - 1)/k", sp.simplify((1 + kq * Mmed) ** al_ - 2) == 0)
ratio = lambda a: 1 / ((a - 1) * (2 ** (1 / a) - 1))
check("Q13 m/M at alpha = 2 is 1/(sqrt2 - 1) = 2.414 ~ 2.4", abs(ratio(2) - (math.sqrt(2) + 1)) < 1e-12)
aroot = optimize.brentq(lambda a: ratio(a) - 2.4, 1.5, 3)
check("Q13 exact solution of m/M = 2.4 is alpha = %.4f ~ 2" % aroot, abs(aroot - 2) < 0.02)
check("Q13 k = 1/2400 from the mean (or (sqrt2-1)/1000 = 1/2414 from the median)",
      abs(1 / (2400 * (2 - 1)) - 1 / 2400) < 1e-18 and abs(1000 / (math.sqrt(2) - 1) - 2414.2) < 0.1)
for kv in [1 / 2400, (math.sqrt(2) - 1) / 1000]:
    Mv, mv = (math.sqrt(2) - 1) / kv, 1 / kv
    pr = ((1 + kv * Mv) / (1 + kv * mv)) ** 2
    check("Q13 P(T > m | T > M) = 1/2 with alpha = 2 (k = %.3e)" % kv, abs(pr - 0.5) < 1e-12)
sim = 2400 * ((1 - rng.random(10**6)) ** (-1 / 2) - 1)  # inverse transform, alpha = 2, k = 1/2400
cond = sim[sim > (math.sqrt(2) - 1) * 2400]
check("Q13 simulation: P(T > m | T > M) ~ 0.5", abs(np.mean(cond > 2400) - 0.5) < 0.01)
check("Q13 simulation: sample median ~ (sqrt2-1)*2400 = 994", abs(np.median(sim) - (math.sqrt(2) - 1) * 2400) < 10)

# ---------------------------------------------------------------- Q14 combining two coins
VarT = lam**2 * p * (1 - p) + sp.Rational(1, 4) * (1 - lam) ** 2 * 2 * p * (1 - 2 * p)
ET = lam * p + sp.Rational(1, 2) * (1 - lam) * 2 * p
check("Q14 E(T) = p", sp.simplify(ET - p) == 0)
lstar = sp.solve(sp.diff(VarT, lam), lam)[0]
check("Q14 dVar/dlambda = 0 at lambda = (1-2p)/(3-4p)", sp.simplify(lstar - (1 - 2 * p) / (3 - 4 * p)) == 0)
check("Q14 d2Var/dlambda2 = p(3-4p) > 0 (minimum)", sp.simplify(sp.diff(VarT, lam, 2) - p * (3 - 4 * p)) == 0)
check("Q14 minimum Var(T) = p(1-p)(1-2p)/(3-4p)",
      sp.simplify(VarT.subs(lam, lstar) - p * (1 - p) * (1 - 2 * p) / (3 - 4 * p)) == 0)
pv, n14, b14 = 0.3, 40, 0.1
lv = (1 - 2 * pv) / (3 - 4 * pv)
Xs = rng.random((200000, n14)) < pv
Ys = rng.random((200000, n14)) < 2 * pv
Tbar = (lv * Xs + 0.5 * (1 - lv) * Ys).mean(axis=1)
s = math.sqrt(pv * (1 - pv) * (1 - 2 * pv) / ((3 - 4 * pv) * n14))
emp = np.mean(np.abs(Tbar - pv) < b14)
check("Q14 simulation (p=0.3, n=40, b=0.1): P(|Tbar-p|<b) = %.3f vs 2Phi(b/s)-1 = %.3f" % (emp, 2 * stats.norm.cdf(b14 / s) - 1),
      abs(emp - (2 * stats.norm.cdf(b14 / s) - 1)) < 0.02)

# ---------------------------------------------------------------- cross-checks: 2001 Hints and Answers (S. Siklos)
hk, hl, hp, hN = sp.symbols("hk hl hp hN", positive=True)
check("H&A Q1 sqrt1111 ~ 266653333/8000000 is our 799959999/24000000", Fr(266653333, 8000000) == Fr(799959999, 24000000))
check("H&A Q1 errors ~ (10/48)e-6 = 2e-7 (1 s.f.) and (100/48)e-12 = 2e-12; true errors agree to 2 s.f.",
      abs(float(Fr(79599, 24000)) - math.sqrt(11) - 10 / 48 * 1e-6) < 0.01e-6
      and abs(float(mp.mpf(799959999) / 24000000 - mp.sqrt(1111)) - 100 / 48 * 1e-12) < 0.05e-12)
SN_HA = 1 - 2 / 2**(hN - 1) + 1 / 2**(2 * hN - 1) + 1 / 2**(2 * hN)
check("H&A Q2 1 - 2^{1-N} - 2^{1-N} ... form equals 1 - 2^{2-N} + 3 2^{-2N}",
      all(sp.simplify(SN_HA.subs(hN, n_) - (1 - sp.Integer(2)**(2 - n_) + 3 * sp.Integer(2)**(-2 * n_))) == 0 for n_ in range(1, 12)))
check("H&A Q3 cos alpha = (l^2-3)/(l^2+5) >= 1/9 for l >= 2 (decreasing alpha)",
      all((l_**2 - 3) / (l_**2 + 5) >= 1 / 9 - 1e-15 for l_ in np.linspace(2, 60, 2000)) and abs((4 - 3) / (4 + 5) - 1 / 9) < 1e-15)
KE = sp.Rational(1, 2) * (4 * hk + (3 - hk)**2) / (9 * (1 + hk)**2)
check("H&A Q10 d/dk KE is proportional to 4(k-5)/(1+k)^3 and KE(5) = 1/27 (units mu^2)",
      sp.simplify(sp.diff(KE, hk) / (4 * (hk - 5) / (1 + hk)**3)).is_number and KE.subs(hk, 5) == sp.Rational(1, 27))
check("H&A Q12 e^-2.8 (e^2.8 - 1)/2.8 = 5(1 - e^-2.8)/14", abs(math.exp(-2.8) * (math.exp(2.8) - 1) / 2.8 - 5 * (1 - math.exp(-2.8)) / 14) < 1e-15)
lam = (1 - 2 * hp) / (3 - 4 * hp)
sig2 = lam**2 * hp * (1 - hp) + sp.Rational(1, 2) * (1 - lam)**2 * hp * (1 - 2 * hp)
check("H&A Q14 its minimum variance at lambda = (1-2p)/(3-4p) equals p(1-p)(1-2p)/(3-4p)",
      sp.simplify(sig2 - hp * (1 - hp) * (1 - 2 * hp) / (3 - 4 * hp)) == 0)

print()
print("%d checks failed" % len(FAILS) if FAILS else "All checks passed")
sys.exit(1 if FAILS else 0)
