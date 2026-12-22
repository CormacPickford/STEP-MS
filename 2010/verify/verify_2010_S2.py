"""Independent checks of every numerical/algebraic answer in the 2010 STEP II mark scheme.

Run:  python3 2010/verify/verify_2010_S2.py
Each check prints PASS/FAIL; the script exits non-zero if any check fails.
"""
import itertools
import math
import sys
from fractions import Fraction as F

import mpmath as mp
import numpy as np
import sympy as sp

FAILS = []
rng = np.random.default_rng(2010)
mp.mp.dps = 30


def check(name, cond):
    print(("PASS  " if cond else "FAIL  ") + name)
    if not cond:
        FAILS.append(name)


def close(u, v, tol=1e-12):
    return abs(u - v) < tol


x, t, u, v, q, p = sp.symbols("x t u v q p")
a, b, c, k = sp.symbols("a b c k")

# ---------------------------------------------------------------- Q1
y = 1 - x + sp.tan(x)
x0 = sp.pi / 4
vals = [sp.simplify(sp.diff(y, x, i).subs(x, x0)) for i in range(3)]
check("Q1 y, y', y'' at pi/4 are 2 - pi/4, 1, 4", vals == [2 - sp.pi / 4, 1, 4])
A, B, R2 = sp.symbols("A B R2")
y0, y1, y2 = vals
sol = sp.solve([(x0 - A) ** 2 + (y0 - B) ** 2 - R2, (x0 - A) + (y0 - B) * y1, 1 + (y0 - B) * y2 + y1**2], [A, B, R2], dict=True)
check("Q1 the unique circle has centre (pi/4 - 1/2, 5/2 - pi/4) and r^2 = 1/2",
      len(sol) == 1 and sp.simplify(sol[0][A] - (sp.pi / 4 - sp.Rational(1, 2))) == 0
      and sp.simplify(sol[0][B] - (sp.Rational(5, 2) - sp.pi / 4)) == 0 and sp.simplify(sol[0][R2] - sp.Rational(1, 2)) == 0)
check("Q1 curvature radius (1 + y'^2)^(3/2)/y'' also gives 1/sqrt2", sp.simplify((1 + y1**2) ** sp.Rational(3, 2) / y2 - 1 / sp.sqrt(2)) == 0)

# ---------------------------------------------------------------- Q2
check("Q2 cos 3x and sin 3x identities", sp.simplify(sp.expand_trig(sp.cos(3 * x)) - (4 * sp.cos(x) ** 3 - 3 * sp.cos(x))) == 0
      and sp.simplify(sp.expand_trig(sp.sin(3 * x)) - (3 * sp.sin(x) - 4 * sp.sin(x) ** 3)) == 0)


def I_c(cc):
    return -mp.mpf(8) / 3 * cc**3 + cc + mp.mpf(5) / 3


def J_c(cc):
    return -2 * cc**4 + cc**2 / 2 + mp.mpf(3) / 2


ok = True
for al in [0.3, 1.1, 2.4, 3.7, 5.9, -1.3]:
    ok &= close(mp.quad(lambda s: 7 * mp.sin(s) - 8 * mp.sin(s) ** 3, [0, al]), I_c(mp.cos(al)), 1e-20)
    eustace = 7 * mp.sin(al) ** 2 / 2 - 8 * mp.sin(al) ** 4 / 4
    ok &= close(eustace, J_c(mp.cos(al)), 1e-20)
check("Q2 I(alpha) = -8c^3/3 + c + 5/3 (quadrature) and Eustace's J = -2c^4 + c^2/2 + 3/2", ok)
check("Q2(i) c = 1 is the only real root of I = 0", sp.real_roots(sp.Poly(-8 * c**3 + 3 * c + 5, c)) == [1])
Ic = -sp.Rational(8, 3) * c**3 + c + sp.Rational(5, 3)
Jc = -2 * c**4 + c**2 / 2 + sp.Rational(3, 2)
check("Q2(ii) both equal 245/162 at c = -1/6", Ic.subs(c, -sp.Rational(1, 6)) == Jc.subs(c, -sp.Rational(1, 6)) == sp.Rational(245, 162))
check("Q2(ii) 6(Ic - Jc) = (c-1)^2 (2c+1)(6c+1) = 12c^4 - 16c^3 - 3c^2 + 6c + 1",
      sp.expand(6 * (Ic - Jc) - (c - 1) ** 2 * (2 * c + 1) * (6 * c + 1)) == 0
      and sp.expand(6 * (Ic - Jc) - (12 * c**4 - 16 * c**3 - 3 * c**2 + 6 * c + 1)) == 0)
ac = math.acos(1 / 6)
fam = [s for n_ in range(-2, 3) for s in (2 * n_ * math.pi, 2 * n_ * math.pi + 2 * math.pi / 3, 2 * n_ * math.pi - 2 * math.pi / 3,
                                          (2 * n_ + 1) * math.pi + ac, (2 * n_ + 1) * math.pi - ac)]
grid = np.linspace(-6, 6, 120001)
diff = lambda s: 6 * ((-8 / 3 * np.cos(s) ** 3 + np.cos(s) + 5 / 3) - (-2 * np.cos(s) ** 4 + np.cos(s) ** 2 / 2 + 1.5))
near_zero = grid[np.abs(diff(grid)) < 1e-9]
check("Q2(ii) general solution set 2n pi, 2n pi +- 2pi/3, (2n+1)pi +- arccos(1/6) solves I = J, and nothing else does",
      all(abs(diff(s)) < 1e-9 for s in fam) and all(min(abs(z - s) for s in fam) < 1e-2 for z in near_zero))  # (c-1)^2 is a flat double root
Jalt = -2 * c**4 + 4 * c**2 - 7 * c + 5
check("Q2 special scheme: J = -2c^4+4c^2-7c+5, 4067/648 at -1/6, difference 2(c-1)^3(3c+5)",
      all(close(-7 * math.cos(s) - 2 * math.sin(s) ** 4 + 7, float(Jalt.subs(c, math.cos(s))), 1e-10) for s in [0.4, 2.2])
      and Jalt.subs(c, -sp.Rational(1, 6)) == sp.Rational(4067, 648)
      and sp.expand(3 * (Jalt - Ic) + 2 * (c - 1) ** 3 * (3 * c + 5)) == 0)

# ---------------------------------------------------------------- Q3
s5 = sp.sqrt(5)
lam, mu, aa = (1 + s5) / 2, (1 - s5) / 2, 1 / s5
Fn = lambda n: sp.expand(aa * lam**n - aa * mu**n)
check("Q3(i) F0..F3 = 0,1,1,2 and lambda^2 + lambda mu + mu^2 = 2",
      [sp.simplify(Fn(n)) for n in range(4)] == [0, 1, 1, 2] and sp.expand(lam**2 + lam * mu + mu**2) == 2)
L_, M_, A_ = sp.symbols("L M A")
sols = sp.solve([A_ * (L_ - M_) - 1, A_ * (L_**2 - M_**2) - 1, A_ * (L_**3 - M_**3) - 2], [L_, M_, A_], dict=True)
pos = [s for s in sols if s[A_].is_real and s[A_] > 0]
check("Q3(i) only one solution with a > 0", len(pos) == 1 and sp.simplify(pos[0][L_] - lam) == 0 and sp.simplify(pos[0][A_] - aa) == 0)
check("Q3(ii) (1+sqrt5)^6 = 576 + 256 sqrt5 and F6 = 8", sp.expand((1 + s5) ** 6) == 576 + 256 * s5 and sp.simplify(Fn(6)) == 8)
fib = [0, 1]
for _ in range(200):
    fib.append(fib[-1] + fib[-2])
check("Q3(iii) sum F_n / 2^(n+1) = 1", close(float(sum(F(fib[n], 2 ** (n + 1)) for n in range(150))), 1.0, 1e-12))

# ---------------------------------------------------------------- Q4
i1 = mp.quad(lambda s: mp.log(s + 1) / mp.log(2 + s - s**2), [0, 1])
check("Q4 log integral = 1/2", close(i1, mp.mpf(1) / 2, 1e-20))
i2 = mp.quad(lambda s: mp.sin(s) / mp.sin(s + mp.pi / 4), [0, mp.pi / 2])
check("Q4 sine integral = sqrt2 pi / 4", close(i2, mp.sqrt(2) * mp.pi / 4, 1e-20))
i3 = mp.quad(lambda s: mp.sin(s) / (s * (mp.sin(s) + mp.sin(1 / s))), [mp.mpf(1) / 2, 1, 2])
check("Q4(ii) integral = ln 2", close(i3, mp.log(2), 1e-20))
ok = all(close(mp.quad(lambda s: f(s) / (f(s) + f(A0 - s)), [0, A0]), mp.mpf(A0) / 2, 1e-18)
         for f in (mp.exp, lambda s: 1 + s**3) for A0 in (1, 2.5))
check("Q4(i) general result a/2 for test functions", ok)

# ---------------------------------------------------------------- Q5
OA, OB = sp.Matrix([1, 1, 1]), sp.Matrix([5, -1, -1])
cang = lambda P, Q: sp.simplify(P.dot(Q) / (P.norm() * Q.norm()))
check("Q5 cos 2alpha = 1/3", cang(OA, OB) == sp.Rational(1, 3))
m, n, w = sp.symbols("m n w")
L = sp.Matrix([m, n, w])
check("Q5(i) equal inclination is m = 2n + 2p", sp.expand(3 * L.dot(OA) - L.dot(OB) - 2 * (-m + 2 * n + 2 * w)) == 0)
bis = sp.Matrix([4, 1, 1])
check("Q5(i) (4,1,1) makes cos alpha = sqrt(2/3) with both, and lies in the plane OAB",
      sp.simplify(cang(bis, OA) - sp.sqrt(sp.Rational(2, 3))) == 0 and sp.simplify(cang(bis, OB) - sp.sqrt(sp.Rational(2, 3))) == 0
      and sp.Matrix.hstack(bis, OA, OB).det() == 0)
check("Q5(ii) (u+v+w)^2 = 2(u^2+v^2+w^2) is the cone x^2+y^2+z^2 = 2(yz+zx+xy)",
      sp.expand((m + n + w) ** 2 - 2 * (m**2 + n**2 + w**2) + (m**2 + n**2 + w**2 - 2 * (n * w + w * m + m * n))) == 0)

# ---------------------------------------------------------------- Q6
s3 = sp.sqrt(3)
VA, VB, VC = sp.Matrix([-sp.Rational(1, 2), 0, 0]), sp.Matrix([sp.Rational(1, 2), 0, 0]), sp.Matrix([0, s3 / 2, 0])
VD = sp.Matrix([0, s3 / 6, sp.sqrt(6) / 3])
V = [VA, VB, VC, VD]
check("Q6(i) all six edges are 1, so PD = sqrt6/3", all(sp.simplify((P - Q).norm() - 1) == 0 for P, Q in itertools.combinations(V, 2)))
n1 = (VB - VA).cross(VC - VA)
n2 = (VB - VA).cross(VD - VA)
check("Q6(ii) cos of the angle between faces = 1/3", sp.simplify(abs(n1.dot(n2)) / (n1.norm() * n2.norm()) - sp.Rational(1, 3)) == 0)
S = (VA + VB + VC + VD) / 4


def dist(P, a0, b0, c0):
    nn = (b0 - a0).cross(c0 - a0)
    return sp.simplify(abs((P - a0).dot(nn)) / nn.norm())


check("Q6(iii) centroid is sqrt6/12 from all four faces", all(sp.simplify(dist(S, *f) - sp.sqrt(6) / 12) == 0
                                                             for f in itertools.combinations(V, 3)))
X = sp.symbols("X")
good = sp.solve(X**2 - sp.Rational(1, 3) - (sp.sqrt(6) / 3 - X) ** 2, X)[0]
bad = sp.solve(X**2 - sp.Rational(1, 12) - (sp.sqrt(6) / 3 - X) ** 2, X)[0]
check("Q6(iii) x = sqrt6/4 from x^2 = 1/3 + ..., and the official 1/12 would give 3 sqrt6/16",
      sp.simplify(good - sp.sqrt(6) / 4) == 0 and sp.simplify(bad - 3 * sp.sqrt(6) / 16) == 0
      and sp.simplify((S - VA).norm() - good) == 0)
th = sp.acos(sp.Rational(1, 3))
check("Q6 half-angle alternative: tan(theta/2) = 1/sqrt2", sp.N(sp.tan(th / 2) - 1 / sp.sqrt(2), 30, chop=True) == 0)

# ---------------------------------------------------------------- Q7
sq = sp.symbols("s", positive=True)  # s = sqrt q
yy = lambda X_: X_**3 - 3 * sq**2 * X_ - sq**2 * (1 + sq**2)
check("Q7(i) turning values -q(sqrt q +- 1)^2", sp.expand(yy(sq) + sq**2 * (sq + 1) ** 2) == 0 and sp.expand(yy(-sq) + sq**2 * (sq - 1) ** 2) == 0)
W = sp.symbols("W")
r = sp.symbols("r", positive=True)  # r = q^(1/3)
check("Q7(ii) W^2 - q(1+q)W + q^3 = (W - q)(W - q^2)", sp.expand((W - q) * (W - q**2) - (W**2 - q * (1 + q) * W + q**3)) == 0)
ok = True
for qq in [0.05, 0.5, 0.99, 1.01, 3.0, 40.0]:
    roots = np.roots([1, 0, -3 * qq, -qq * (1 + qq)])
    real = [z.real for z in roots if abs(z.imag) < 1e-8]
    ok &= len(real) == 1 and close(real[0], qq ** (1 / 3) + qq ** (2 / 3), 1e-7)
check("Q7(ii) exactly one real root, q^(1/3) + q^(2/3)", ok)
al, be = sp.symbols("al be")
check("Q7(iii) (al^2-be)(be^2-al) = q^2 + q - (al^3+be^3), al^3+be^3 = p^3 - 3qp",
      sp.expand((al**2 - be) * (be**2 - al) - ((al * be) ** 2 + al * be - al**3 - be**3)) == 0
      and sp.expand(al**3 + be**3 - ((al + be) ** 3 - 3 * al * be * (al + be))) == 0)
check("Q7(iii) roots r and r^2 give p = r + r^2, q = r^3 satisfying p^3 - 3qp - q(1+q) = 0",
      sp.expand((r + r**2) ** 3 - 3 * r**3 * (r + r**2) - r**3 * (1 + r**3)) == 0)

# ---------------------------------------------------------------- Q8
J = -sp.exp(-x) * (sp.cos(x) + sp.sin(x)) / 2
check("Q8 antiderivative of e^-x sin x", sp.simplify(sp.diff(J, x) - sp.exp(-x) * sp.sin(x)) == 0)
An = lambda n: (mp.e ** (2 * mp.pi) - 1) / 2 * mp.e ** (-(4 * n + 1) * mp.pi / 2)
ok = all(close(mp.quad(lambda s: mp.exp(-s) * (1 - mp.sin(s)), [(4 * n - 3) * mp.pi / 2, (4 * n + 1) * mp.pi / 2]) / An(n), 1, 1e-20)
         for n in range(1, 6))
check("Q8 A_n by quadrature for n = 1..5", ok)
check("Q8 sum of A_n = e^(-pi/2)/2", close(mp.nsum(An, [1, mp.inf]), mp.exp(-mp.pi / 2) / 2, 1e-20))

# ---------------------------------------------------------------- Q9
ok, trials = True, 0
while trials < 4000:
    alpha, beta = rng.uniform(0.05, 1.52, 2)
    uu, g = rng.uniform(1, 30), 9.81
    vv = uu * math.sin(alpha) / math.sin(beta)
    top, land = uu * math.sin(alpha) / g, 2 * uu * math.sin(alpha) / g
    tau = rng.uniform(top, land)
    aa_, bb_ = uu * math.cos(alpha) * tau, vv * math.cos(beta) * tau
    h = (uu * math.sin(alpha)) ** 2 / (2 * g)
    cot = lambda z: 1 / math.tan(z)
    ok &= 2 * h * cot(beta) < bb_ < 4 * h * cot(beta) and 2 * h * cot(alpha) < aa_ < 4 * h * cot(alpha)
    trials += 1
check("Q9 both pairs of bounds over 4000 random collisions after the highest point", ok)

# ---------------------------------------------------------------- Q10
va, vb, bb = sp.symbols("va vb bb")
s10 = sp.solve([bb * u - bb * vb - va, u - va + vb], [va, vb])
check("Q10(i) v_A = 2bu/(b+1), v_B = (b-1)u/(b+1)", sp.simplify(s10[va] - 2 * bb * u / (bb + 1)) == 0
      and sp.simplify(s10[vb] - (bb - 1) * u / (bb + 1)) == 0)


def chain(n_, lam_):
    masses = [lam_ ** (n_ + 1 - i) for i in range(1, n_ + 1)] + [1.0]
    vel = [1.0] + [0.0] * n_
    while True:
        hit = [i for i in range(n_) if vel[i] > vel[i + 1] + 1e-12]
        if not hit:
            return vel[-1]
        i = hit[0]
        m1, m2, v1, v2 = masses[i], masses[i + 1], vel[i], vel[i + 1]
        vel[i] = ((m1 - m2) * v1 + 2 * m2 * v2) / (m1 + m2)
        vel[i + 1] = ((m2 - m1) * v2 + 2 * m1 * v1) / (m1 + m2)


check("Q10(ii) full collision simulation gives (2 lambda/(lambda+1))^n",
      all(close(chain(n_, l_) / (2 * l_ / (l_ + 1)) ** n_, 1, 1e-9) for n_ in (1, 3, 7, 10) for l_ in (1.5, 4.0)))
check("Q10 least n for lambda = 4 is 7", (8 / 5) ** 6 < 20 < (8 / 5) ** 7 and chain(6, 4.0) < 20 < chain(7, 4.0))
check("Q10 logarithm arithmetic", close(3 * 0.30103 - (1 - 0.30103), 0.20412, 1e-9) and 6 * 0.20412 < 1.30103 < 7 * 0.20412)

# ---------------------------------------------------------------- Q11
ok = True
for _ in range(200):
    theta = rng.uniform(0.05, 1.3)
    beta = rng.uniform(0.2, 1.5)
    W_, Llen = 1.0, 1.0
    T = 2 * W_ * math.cos(theta) / (3 * math.sin(beta))
    Rx = -T * math.cos(beta - theta)          # horizontal balance
    Ry = W_ - T * math.sin(beta - theta)      # vertical balance
    alpha = (math.atan2(Ry, Rx) - (math.pi - theta)) * -1
    ok &= close(1 / math.tan(alpha), 3 * math.tan(theta) + 2 / math.tan(beta), 1e-8)
check("Q11 cot alpha = 3 tan theta + 2 cot beta for 200 random equilibria", ok)
check("Q11 theta = 30, beta = 45 give alpha = 15 degrees",
      close(math.degrees(math.atan(1 / (3 * math.tan(math.pi / 6) + 2))), 15, 1e-10))

# ---------------------------------------------------------------- Q12
kk = (1 - b) / (a - b)
EX = sp.integrate(a * x, (x, 0, kk)) + sp.integrate(b * x, (x, kk, 1))
check("Q12(i) E(X) = (1 - 2b + ab)/(2(a-b))", sp.simplify(EX - (1 - 2 * b + a * b) / (2 * (a - b))) == 0)
E_ = (1 - 2 * b + a * b) / (2 * (a - b))
check("Q12(iii) both factorisations of E - M",
      sp.simplify(E_ - 1 / (2 * a) - b * (1 - a) ** 2 / (2 * a * (a - b))) == 0
      and sp.simplify(E_ - 1 + 1 / (2 * b) - a * (1 - b) ** 2 / (2 * b * (a - b))) == 0)
ok, seen = True, set()
for _ in range(5000):
    a_, b_ = 1 + rng.uniform(0.001, 4), rng.uniform(0.001, 0.999)
    k_ = (1 - b_) / (a_ - b_)
    first = a_ + b_ >= 2 * a_ * b_
    M = 1 / (2 * a_) if first else 1 - 1 / (2 * b_)
    cdf = a_ * min(M, k_) + b_ * max(M - k_, 0)
    ok &= close(cdf, 0.5, 1e-9) and M < (1 - 2 * b_ + a_ * b_) / (2 * (a_ - b_))
    seen.add(first)
check("Q12(ii),(iii) median formula and M < E(X), both cases sampled", ok and seen == {True, False})


# ---------------------------------------------------------------- Q13
def match(order, pv, qv):
    total = F(0)
    for res in itertools.product([0, 1], repeat=len(order)):
        pr = F(1)
        for who, won in zip(order, res):
            s = pv if who == "P" else qv
            pr *= s if won else 1 - s
        if any(w_ and o == "P" for o, w_ in zip(order, res)) and any(w_ and o == "Q" for o, w_ in zip(order, res)):
            total += pr
    return total


ok = True
for pv, qv in [(F(1, 7), F(2, 3)), (F(1, 4), F(1, 2)), (F(2, 5), F(3, 7))]:
    ok &= match("PQP", pv, qv) == pv * qv * (2 - pv) and match("QPQ", pv, qv) == pv * qv * (2 - qv)
    ok &= match("PPPQ", pv, qv) == pv * qv * (3 - 3 * pv + pv**2) and match("PQQQ", pv, qv) == pv * qv * (3 - 3 * qv + qv**2)
    ok &= match("PPQQ", pv, qv) == pv * qv * (2 - pv) * (2 - qv)
check("Q13 five match probabilities by enumeration", ok)
w1, w2, w3 = p * q * (3 - 3 * p + p**2), p * q * (2 - p) * (2 - q), p * q * (3 - 3 * q + q**2)
check("Q13 factorised differences w1-w3 and w1-w2",
      sp.expand(w1 - w3 - p * q * (q - p) * (3 - p - q)) == 0 and sp.expand(w1 - w2 - p * q * ((2 - p) * (q - p) - (1 - p))) == 0)
check("Q13 examples: (1/4, 1/2) favours strategy 2, (1/4, 11/16) favours strategy 1, both with q - p < 1/2",
      match("PPQQ", F(1, 4), F(1, 2)) > match("PPPQ", F(1, 4), F(1, 2))
      and match("PPPQ", F(1, 4), F(11, 16)) > match("PPQQ", F(1, 4), F(11, 16)) and F(11, 16) - F(1, 4) < F(1, 2))
pp, ee = sp.symbols("pp ee")
qq_ = pp + sp.Rational(1, 2) + ee
check("Q13 official alternative identity", sp.expand((w1 - w2).subs({p: pp, q: qq_}) - pp * qq_ * (pp / 2 + (2 - pp) * ee)) == 0)

print(f"\n{'ALL CHECKS PASSED' if not FAILS else 'FAILED: ' + str(FAILS)}")
sys.exit(1 if FAILS else 0)
