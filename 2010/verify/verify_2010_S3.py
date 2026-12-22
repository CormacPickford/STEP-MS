"""Independent checks of every numerical/algebraic answer in the 2010 STEP III mark scheme.

Run:  python3 2010/verify/verify_2010_S3.py
Each check prints PASS/FAIL; the script exits non-zero if any check fails.
"""
import math
import sys
from fractions import Fraction as F

import mpmath as mp
import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp

FAILS = []
rng = np.random.default_rng(2010)
mp.mp.dps = 30


def check(name, cond):
    print(("PASS  " if cond else "FAIL  ") + name)
    if not cond:
        FAILS.append(name)


def close(u, v, tol=1e-12):
    return abs(u - v) < tol


x, y, t = sp.symbols("x y t")

# ---------------------------------------------------------------- Q1
ok = True
for n in range(1, 7):
    xs = sp.symbols(f"x1:{n + 2}")
    A = sum(xs[:n]) / n
    B = sum((z - A) ** 2 for z in xs[:n]) / n
    C = sum(xs) / (n + 1)
    D = sum((z - C) ** 2 for z in xs) / (n + 1)
    ok &= sp.expand(C - (n * A + xs[n]) / (n + 1)) == 0
    ok &= sp.expand(B - (sum(z**2 for z in xs[:n]) / n - A**2)) == 0
    ok &= sp.expand(D - sp.Rational(n, (n + 1) ** 2) * ((n + 1) * B + (xs[n] - A) ** 2)) == 0
check("Q1 C, B and D formulae for n = 1..6 (symbolic)", ok)
ok = True
for _ in range(3000):
    n = int(rng.integers(2, 8))
    d = rng.normal(size=n)
    A, B = d.mean(), d.var()
    z = A + rng.uniform(-3, 3) * math.sqrt((n + 1) * B / n)
    D = np.append(d, z).var()
    h = math.sqrt((n + 1) * B / n)
    ok &= (n + 1) * D >= n * B - 1e-12 and ((D < B) == (A - h < z < A + h))
check("Q1 (n+1)D >= nB and D < B exactly inside the interval (random data)", ok)

# ---------------------------------------------------------------- Q2
ok1 = ok2 = ok3 = True
for a in [0.3, 1.0, 2.5]:
    a = mp.mpf(a)
    ok1 &= close(mp.quad(lambda s: 1 / (s**2 + 2 * s * mp.cosh(a) + 1), [0, 1]), a / (2 * mp.sinh(a)), 1e-20)
    ok2 &= close(mp.quad(lambda s: 1 / (s**2 + 2 * s * mp.sinh(a) - 1), [1, 10, mp.inf]),
                 (a + mp.log(mp.coth(a / 2))) / (2 * mp.cosh(a)), 1e-18)
    ok3 &= close(mp.quad(lambda s: 1 / (s**4 + 2 * s**2 * mp.cosh(a) + 1), [0, 1, mp.inf]), mp.pi / (4 * mp.cosh(a / 2)), 1e-20)
check("Q2(i) integral = a/(2 sinh a)", ok1)
check("Q2(ii) first integral = (a + ln coth(a/2))/(2 cosh a)", ok2)
check("Q2(ii) second integral = pi/(4 cosh(a/2))", ok3)


# ---------------------------------------------------------------- Q3
def Cn(n):
    roots = [mp.expjpi(mp.mpf(2 * k) / n) for k in range(n) if math.gcd(k, n) == 1]
    coeffs = [mp.mpc(1)]
    for r in roots:
        coeffs = [a_ - r * b_ for a_, b_ in zip(coeffs + [0], [0] + coeffs)]
    return sp.Poly([int(mp.nint(c.real)) for c in coeffs], x)


polys = {n: Cn(n) for n in range(1, 31)}
check("Q3 root products agree with cyclotomic polynomials, n <= 30",
      all(polys[n] == sp.Poly(sp.cyclotomic_poly(n, x), x) for n in polys))
want = {1: x - 1, 2: x + 1, 3: x**2 + x + 1, 4: x**2 + 1, 5: x**4 + x**3 + x**2 + x + 1, 6: x**2 - x + 1}
check("Q3 C1..C6 as stated", all(polys[n] == sp.Poly(want[n], x) for n in want))
check("Q3(ii) only n = 8 gives x^4 + 1 (phi(n) = 4 forces n in {5,8,10,12})",
      [n for n in polys if polys[n] == sp.Poly(x**4 + 1, x)] == [8] and [n for n in range(1, 200) if sp.totient(n) == 4] == [5, 8, 10, 12])
check("Q3(iii) C_p = (x^p - 1)/(x - 1) for primes", all(polys[p] == sp.Poly(sum(x**i for i in range(p)), x) for p in [2, 3, 5, 7, 11, 13, 29]))
check("Q3(iv) no C_q equals C_r C_s for q, r, s <= 30", not any(polys[q] == polys[r] * polys[s] for q in polys for r in polys for s in polys))

# ---------------------------------------------------------------- Q4
a, b, c, d, q, r = sp.symbols("a b c d q r")
cond = (b - d) ** 2 - a * (b - d) * (a - c) + b * (a - c) ** 2
check("Q4(i) the condition is exactly the resultant of the two quadratics",
      sp.expand(sp.resultant(x**2 + a * x + b, x**2 + c * x + d, x) - cond) == 0)
check("Q4(i) with a = c the condition reduces to (b-d)^2 = 0", sp.factor(cond.subs(c, a)) == (b - d) ** 2)
cond2 = (b - r) ** 2 - a * (b - r) * (a + b - q) + b * (a + b - q) ** 2
check("Q4(ii) condition is the resultant of the quadratic and cubic (up to sign)",
      sp.expand(sp.resultant(x**2 + a * x + b, x**3 + (a + 1) * x**2 + q * x + r, x) - cond2) == 0)
bvals = sp.solve(cond2.subs({a: sp.Rational(5, 2), q: sp.Rational(5, 2), r: sp.Rational(1, 2)}), b)
want = [sp.Integer(1), (1 + sp.sqrt(5)) / 4, (1 - sp.sqrt(5)) / 4]
check("Q4(ii) b = 1, (1 +- sqrt5)/4", len(bvals) == 3 and all(any(sp.simplify(v - w) == 0 for v in bvals) for w in want))
ok = True
for w in want:
    r1 = np.roots([2, 5, 2 * float(w)])
    ok &= min(abs(np.polyval([2, 7, 5, 1], z)) for z in r1) < 1e-10
check("Q4(ii) each b really gives a common root", ok)

# ---------------------------------------------------------------- Q5
A_, m, n = sp.symbols("A m n")
s = A_
C = sp.Matrix([s, s])
P, Q = sp.Matrix([s * n, 0]), sp.Matrix([0, s * m])
R = sp.Matrix([0, s * n / (n - 1)])
S = sp.Matrix([s * m / (m - 1), 0])
col = lambda p1, p2, p3: sp.simplify(sp.Matrix.hstack(p2 - p1, p3 - p1).det())
check("Q5 R on CP and line DA; S on CQ and line BA", col(C, P, R) == 0 and col(C, Q, S) == 0)
sol = sp.solve([n * (m - 1) * x + m * (n - 1) * y - s * m * n, m * x + n * y - s * m * n], [x, y], dict=True)[0]
T = sp.Matrix([sol[x], sol[y]])
check("Q5 T lies on RS and PQ, and x + y = 0 there", col(R, S, T) == 0 and col(P, Q, T) == 0 and sp.simplify(T[0] + T[1]) == 0)
check("Q5 T = (amn/(m-n), -amn/(m-n))", sp.simplify(T[0] - s * m * n / (m - n)) == 0)
ok = True
for _ in range(300):
    mm, nn = sorted(rng.uniform(0.02, 0.98, 2))
    ok &= abs((mm * nn - mm - nn)) > 0 and ((mm - 1) * (nn - 1) < 1) and (nn - mm) > 0
check("Q5 mn - m - n is never 0 on 0 < m < n < 1", ok)
# the four lines x+y=0, x+y=2a, x-y=a, x-y=-a
corners = [(0.5, -0.5), (1.5, 0.5), (0.5, 1.5), (-0.5, 0.5)]
sides = [math.dist(corners[i], corners[(i + 1) % 4]) for i in range(4)]
check("Q5 the four perpendiculars bound a square of area 2a^2 (a = 1)", all(close(z, math.sqrt(2)) for z in sides)
      and close(math.dist(corners[0], corners[2]), 2))


# ---------------------------------------------------------------- Q6
def rot(axis, ang):
    ax = np.array(axis, float)
    ax /= np.linalg.norm(ax)
    K = np.array([[0, -ax[2], ax[1]], [ax[2], 0, -ax[0]], [-ax[1], ax[0], 0]])
    return np.eye(3) + math.sin(ang) * K + (1 - math.cos(ang)) * K @ K


ok = okth = okax = True
for _ in range(200):
    ph, lm = rng.uniform(0.05, 1.5, 2)
    R1 = rot((0, 0, 1), ph)
    R2 = rot((math.sin(ph), -math.cos(ph), 0), lm)
    M = R2 @ R1
    P2 = np.array([math.cos(ph) * math.cos(lm), math.sin(ph) * math.cos(lm), math.sin(lm)])
    Q2 = np.array([-math.sin(ph), math.cos(ph), 0])
    R2p = np.array([-math.cos(ph) * math.sin(lm), -math.sin(ph) * math.sin(lm), math.cos(lm)])
    ok &= np.allclose(M[:, 0], P2) and np.allclose(M[:, 1], Q2) and np.allclose(M[:, 2], R2p)
    th = math.acos(P2[0])
    okth &= close(math.cos(th), math.cos(ph) * math.cos(lm))
    axis = np.array([0, -math.sin(lm), math.sin(ph) * math.cos(lm)])
    okax &= np.allclose(rot(axis, -th) @ P2, [1, 0, 0]) or np.allclose(rot(axis, th) @ P2, [1, 0, 0])
check("Q6 P2, Q2, R2 from rotation matrices", ok)
check("Q6 cos theta = cos phi cos lambda", okth)
check("Q6 rotation about (0, -sin lambda, sin phi cos lambda) returns P2 to P0", okax)

# ---------------------------------------------------------------- Q7
mm = sp.symbols("m")
Y = sp.cos(mm * sp.asin(x))


def ode(nn):
    return (1 - x**2) * sp.diff(Y, x, nn + 2) - (2 * nn + 1) * x * sp.diff(Y, x, nn + 1) + (mm**2 - nn**2) * sp.diff(Y, x, nn)


ok = True
for nn in range(0, 7):
    e = ode(nn)
    ok &= all(abs(sp.N(e.subs({x: xv, mm: mv}), 30)) < 1e-18 for xv, mv in [(sp.Rational(3, 10), sp.Rational(7, 3)), (-sp.Rational(3, 5), 4)])
check("Q7 (1-x^2)y^(n+2) - (2n+1)x y^(n+1) + (m^2-n^2) y^(n) = 0 for n = 0..6", ok)
ser = sp.series(Y, x, 0, 6).removeO()
check("Q7 Maclaurin series 1 - m^2 x^2/2 + m^2(m^2-4) x^4/24",
      sp.simplify(ser.coeff(x, 0) - 1) == 0 and sp.simplify(ser.coeff(x, 2) + mm**2 / 2) == 0
      and sp.simplify(ser.coeff(x, 4) - mm**2 * (mm**2 - 4) / 24) == 0 and ser.coeff(x, 1) == 0 and ser.coeff(x, 3) == 0)
ok = True
for mv in [2, 4, 6, 8, -4]:
    coeff, poly = sp.Integer(1), sp.Integer(1)
    for k in range(0, 12):
        coeff *= -(mv**2 - (2 * k) ** 2) / sp.Integer((2 * k + 1) * (2 * k + 2))
        poly += coeff * t ** (2 * k + 2)
    ok &= sp.degree(poly, t) == abs(mv)
    ok &= all(close(float(poly.subs(t, math.sin(th))), math.cos(mv * th), 1e-9) for th in [0.3, 1.1, -0.9])
check("Q7 for even m the series is a polynomial in sin theta of degree |m| equal to cos m theta", ok)

# ---------------------------------------------------------------- Q8
Qx = 1 + 2 * x + 3 * x**2
integrand = (5 * x**2 - 4 * x - 3) / Qx**2
check("Q8(i) derivative of (1-x+x^2)/Q is the integrand", sp.simplify(sp.diff((1 - x + x**2) / Qx, x) - integrand) == 0)
a0, b0, c0 = sp.symbols("a0 b0 c0")
Rx = a0 + b0 * x + c0 * x**2
fam = sp.solve(sp.Poly(Qx * sp.diff(Rx, x) - sp.diff(Qx, x) * Rx - (5 * x**2 - 4 * x - 3), x).coeffs(), [b0, c0], dict=True)[0]
check("Q8(i) one-parameter family b = 2a-3, c = 3a-2, i.e. R = R_0 + aQ",
      fam[b0] == 2 * a0 - 3 and fam[c0] == 3 * a0 - 2 and sp.expand(Rx.subs(fam) - (-3 * x - 2 * x**2) - a0 * Qx) == 0)
k = sp.symbols("k")
Qt = 1 + sp.cos(x) + 2 * sp.sin(x)
yg = 4 + 5 * sp.sin(x) + k * Qt
res = Qt * sp.diff(yg, x) + (sp.sin(x) - 2 * sp.cos(x)) * yg - (5 - 3 * sp.cos(x) + 4 * sp.sin(x))
check("Q8(ii) y = 4 + 5 sin x + k(1 + cos x + 2 sin x) satisfies the equation", sp.simplify(sp.expand(res)) == 0)
check("Q8(ii) second form -4cos x - 3 sin x differs from 4 + 5 sin x by -4Q",
      sp.expand((-4 * sp.cos(x) - 3 * sp.sin(x)) - (4 + 5 * sp.sin(x)) + 4 * Qt) == 0)

# ---------------------------------------------------------------- Q9
ok = True
for M, mv in [(1.0, 0.8), (2.0, 1.5)]:
    g, aa = 9.81, 1.3
    ivp = solve_ivp(lambda tt, z: [z[1], (M - mv * math.cos(z[0])) * g / ((M + mv) * aa)], (0, 3), [0, 0], rtol=1e-11, atol=1e-12, dense_output=True)
    for tt in np.linspace(0.05, 3, 40):
        th, om = ivp.sol(tt)
        if th > math.pi / 2:
            break
        v2 = (aa * om) ** 2
        ok &= close(v2, 2 * g * aa * (M * th - mv * math.sin(th)) / (mv + M), 1e-6)
        Rn = mv * g * math.sin(th) - mv * v2 / aa
        ok &= close(Rn, mv * g * ((3 * mv + M) * math.sin(th) - 2 * M * th) / (mv + M), 1e-5)
check("Q9 v^2 and R from integrating the equation of motion", ok)
th = np.linspace(1e-6, math.pi / 2, 20000)
crit = (math.pi - 1) / 3
minR = lambda ratio: np.min((3 * ratio + 1) * np.sin(th) - 2 * th)
check("Q9 R >= 0 on [0, pi/2] exactly when m/M >= (pi-1)/3", minR(crit + 1e-6) >= 0 and minR(crit - 1e-4) < 0 and crit < 1)

# ---------------------------------------------------------------- Q10
mv, aa, bb, cc, lam = 0.7, 1.0, 2.5, 0.8, 3.0


def accel(ph):
    PB = math.sqrt(aa**2 + bb**2 - 2 * aa * bb * math.cos(ph))
    theta = math.asin(aa * math.sin(ph) / PB)
    return -lam * (aa * math.sin(ph) / (cc * math.sin(theta)) - 1) * math.sin(theta + ph) / (mv * aa)


def energy_accel(ph):
    PB = math.sqrt(aa**2 + bb**2 - 2 * aa * bb * math.cos(ph))
    return -lam * (PB - cc) * aa * bb * math.sin(ph) / (cc * PB) / (mv * aa**2)


check("Q10 sine-rule equation of motion matches the energy derivative",
      all(close(accel(ph), energy_accel(ph), 1e-10) for ph in [0.01, 0.4, 1.2, 2.0, 3.0]))
ev = lambda tt, z: z[1]
ev.direction = -1
sol = solve_ivp(lambda tt, z: [z[1], accel(z[0]) if abs(z[0]) > 1e-12 else 0.0], (0, 60), [1e-3, 0], events=ev, rtol=1e-12, atol=1e-14)
period = np.diff(sol.t_events[0]).mean()
formula = 2 * math.pi * math.sqrt(mv * aa * cc * (bb - aa) / (lam * bb * (bb - aa - cc)))
check("Q10 period formula matches numerical integration at small amplitude", close(period / formula, 1, 1e-5))

# ---------------------------------------------------------------- Q11
u, M_, m_, mu, g_, R_ = sp.symbols("u M m mu g R", positive=True)
ap = (R_ - mu * (M_ + m_) * g_) / M_
a_rel = R_ / m_ + ap
v = ap * u / a_rel
check("Q11 av = (Ru - (M+m) mu g u)/M", sp.simplify(a_rel * v - (R_ * u - (M_ + m_) * mu * g_ * u) / M_) == 0)
check("Q11 block distance uv/(2a)", sp.simplify(v**2 / (2 * ap) - u * v / (2 * a_rel)) == 0)
check("Q11 total distance muv/(2(M+m) mu g)",
      sp.simplify(u * v / (2 * a_rel) + v**2 / (2 * mu * g_) - m_ * u * v / (2 * (M_ + m_) * mu * g_)) == 0)
nm = {u: 100.0, M_: 2.0, m_: 0.05, mu: 0.4, g_: 9.81, R_: 500.0}
dt, vb, vB, X = 1e-6, nm[u], 0.0, 0.0
Rv, Mv, mvb, muv, gv = nm[R_], nm[M_], nm[m_], nm[mu], nm[g_]
while vb - vB > 0:
    vb -= Rv / mvb * dt
    X += vB * dt
    vB += (Rv - muv * (Mv + mvb) * gv) / Mv * dt
X += vB**2 / (2 * muv * gv)
check("Q11 step-by-step simulation gives the same total distance",
      close(X / float((m_ * u * v / (2 * (M_ + m_) * mu * g_)).subs(nm)), 1, 1e-3))

# ---------------------------------------------------------------- Q12
aa_, bb_, rr, dd = sp.symbols("a b r d")
ser = sum((1 + i * dd) * rr**i for i in range(8))
check("Q12 series formula (first 8 terms)",
      sp.expand(sp.series(1 / (1 - rr) + rr * dd / (1 - rr) ** 2, rr, 0, 8).removeO() - ser) == 0)
ap_, bp_ = 1 - aa_, 1 - bb_
alpha = aa_ / (1 - ap_ * bp_)
beta = ap_ * bb_ / (1 - ap_ * bp_)
En = (2 - aa_) / (1 - ap_ * bp_)
check("Q12 alpha + beta = 1 and E = alpha/a + beta/b", sp.simplify(alpha + beta - 1) == 0 and sp.simplify(En - alpha / aa_ - beta / bb_) == 0)
ok = True
for av, bv in [(F(1, 3), F(1, 4)), (F(7, 10), F(1, 10))]:
    pa, EN, pw, alive = 1 - av, F(0), F(0), F(1)
    for shot in range(1, 400):
        hit = av if shot % 2 else bv
        EN += shot * alive * hit
        if shot % 2:
            pw += alive * hit
        alive *= 1 - hit
    ok &= close(float(pw), float(av / (1 - (1 - av) * (1 - bv))), 1e-9) and close(float(EN), float((2 - av) / (1 - (1 - av) * (1 - bv))), 1e-9)
check("Q12 alpha and expected shots by exact partial sums", ok)
N = 400000
av, bv = 0.3, 0.55
ka, kb = rng.geometric(av, N), rng.geometric(bv, N)
shots = np.where(ka <= kb, 2 * ka - 1, 2 * kb)
check("Q12 simulation of the contest", close(shots.mean(), (2 - av) / (1 - (1 - av) * (1 - bv)), 0.02)
      and close((ka <= kb).mean(), av / (1 - (1 - av) * (1 - bv)), 0.005))

# ---------------------------------------------------------------- Q13
r12, r13, r23 = sp.symbols("r12 r13 r23")
s12 = sp.sqrt(1 - r12**2)
a3, b3 = r13, (r23 - r12 * r13) / s12
c3 = sp.sqrt(1 - a3**2 - b3**2)
L = sp.Matrix([[1, 0, 0], [r12, s12, 0], [a3, b3, c3]])
Sig = sp.simplify(L * L.T)
check("Q13 (Y1,Y2,Y3) have unit variances and the required correlations",
      Sig == sp.Matrix([[1, r12, r13], [r12, 1, r23], [r13, r23, 1]]))
target = np.array([[1, 0.5, -0.2], [0.5, 1, 0.3], [-0.2, 0.3, 1]])
num = np.array(L.subs({r12: 0.5, r13: -0.2, r23: 0.3}).evalf(), float)
check("Q13 matches the Cholesky factor of a sample correlation matrix", np.allclose(num, np.linalg.cholesky(target)))
Z = rng.standard_normal((3, 400000))
Xs = np.array([[1], [-2], [5]]) + np.array([[2], [0.5], [3]]) * (num @ Z)
check("Q13 X_i = mu_i + sigma_i Y_i have the stated means, sds and correlations (simulation)",
      np.allclose(Xs.mean(1), [1, -2, 5], atol=0.02) and np.allclose(Xs.std(1), [2, 0.5, 3], atol=0.02)
      and np.allclose(np.corrcoef(Xs), target, atol=0.01))

print(f"\n{'ALL CHECKS PASSED' if not FAILS else 'FAILED: ' + str(FAILS)}")
sys.exit(1 if FAILS else 0)
