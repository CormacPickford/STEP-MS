"""Independent checks of every answer in 2020-S3-MS.tex.  Exits non-zero on any failure."""
import cmath
import math
import random
import sys
from fractions import Fraction

import numpy as np
import sympy as sp
from mpmath import mp, mpf, quad, cos as mcos, sin as msin, sqrt as msqrt, log as mlog, pi as mpi, factorial

mp.dps = 30
RESULTS = []
random.seed(2020)


def check(name, ok):
    RESULTS.append(bool(ok))
    print(("PASS " if ok else "FAIL ") + name)


def close(a, b, tol=1e-9):
    return abs(complex(a) - complex(b)) <= tol * max(1.0, abs(complex(b)))


x, y, k, a, b, c, n = sp.symbols('x y k a b c n', real=True)


# ---------------- Q1
def I(a_, b_):
    return quad(lambda t: mcos(t)**a_ * mcos(b_ * t), mp.linspace(0, mpi / 2, 4))


check("Q1(i) reduction formula, a,b = 1..7",
      all(abs(I(i, j) - mpf(i) / (i + j) * I(i - 1, j - 1)) < mpf('1e-20') for i in range(1, 8) for j in range(1, 8)))
check("Q1(ii) closed form, n,m = 0..6", all(
    abs(I(i, i + 2 * j + 1) - (-1)**j * mpf(2)**i * factorial(i) * factorial(2 * j) * factorial(i + j)
        / (factorial(j) * factorial(2 * i + 2 * j + 1))) < mpf('1e-20') for i in range(7) for j in range(7)))

# ---------------- Q2
Y = sp.Function('y')(x)
eq = sp.sinh(x) + sp.sinh(Y)
d1 = sp.solve(sp.diff(eq, x), sp.diff(Y, x))[0]
d2 = sp.solve(sp.diff(eq, x, 2), sp.diff(Y, x, 2))[0].subs(sp.diff(Y, x), d1)
S, T = sp.symbols('S T')
target = -(sp.sinh(x) + sp.sinh(Y)) * (1 + sp.sinh(x) * sp.sinh(Y)) / sp.cosh(Y)**3
ok = all(abs(sp.N((d2 - target).subs(Y, v).subs(x, u), 25)) < 1e-12 for u, v in ((0.3, 1.1), (-1.2, 0.7), (2.0, -0.4)))
check("Q2(i) y'' = -(sinh x+sinh y)(1+sinh x sinh y)/cosh^3 y", ok)
ok_infl = ok_bound = ok_quad = True
for kk in (0.2, 1.0, 3.5):
    r1, r2 = kk + math.sqrt(kk * kk + 1), kk - math.sqrt(kk * kk + 1)
    xi, yi = math.asinh(r1), math.asinh(r2)
    ok_infl &= close(math.sinh(xi) + math.sinh(yi), 2 * kk) and close(1 + math.sinh(xi) * math.sinh(yi), 0)
    for i in range(-600, 601):
        u = i / 100
        v = math.asinh(2 * kk - math.sinh(u))
        s_ = u + v
        ok_bound &= s_ > 0 and math.cosh(s_) <= 2 * kk * kk + 1 + 1e-9 and math.cosh(s_) > 1
        ok_quad &= abs(math.exp(2 * u) * (1 - math.exp(-s_)) - 4 * kk * math.exp(u) + math.exp(s_) - 1) < 1e-6 * math.exp(2 * abs(u))
    ok_bound &= close(math.cosh(2 * math.asinh(kk)), 2 * kk * kk + 1)
check("Q2(i) points of inflection", ok_infl)
check("Q2(ii) quadratic in e^x", ok_quad)
check("Q2(ii) 0 < x+y <= arcosh(2k^2+1), equality at x=y", ok_bound)

# ---------------- Q3
w = cmath.exp(1j * math.pi / 6)
rc = lambda: complex(random.uniform(-5, 5), random.uniform(-5, 5))


def G(p, q_):
    K = p + (q_ - p) * cmath.exp(-1j * math.pi / 3)
    return (p + q_ + K) / 3


ok1 = ok2 = ok3 = True
for _ in range(1000):
    A_, B_, C_, D_ = rc(), rc(), rc(), rc()
    ok1 &= close(G(A_, B_), (w * A_ + w.conjugate() * B_) / math.sqrt(3))
    Dp = A_ - B_ + C_
    q2 = [G(A_, B_), G(B_, C_), G(C_, Dp), G(Dp, A_)]
    ok2 &= close(q2[1] - q2[0], q2[2] - q2[3])
    q2n = [G(A_, B_), G(B_, C_), G(C_, D_), G(D_, A_)]
    defect = (q2n[1] - q2n[0]) - (q2n[2] - q2n[3])
    ok2 &= close(defect, (w - w.conjugate()) * ((B_ - A_) - (C_ - D_)) / math.sqrt(3))
    g1, g2, g3 = G(A_, B_), G(B_, C_), G(C_, A_)
    ok3 &= close(g3 - g1, cmath.exp(1j * math.pi / 3) * (g2 - g1))
check("Q3(i) formula for g_ab", ok1)
check("Q3(ii) parallelogram iff parallelogram", ok2)
check("Q3(iii) T2 equilateral", ok3)

# ---------------- Q4
al, be = sp.symbols('al be', real=True)
nv = sp.Matrix([sp.sin(al) * sp.cos(be), sp.sin(al) * sp.sin(be), sp.cos(al)])
X = sp.Matrix(sp.symbols('x1:4'))
check("Q4 stem: foot lies on plane", sp.simplify((X - X.dot(nv) * nv).dot(nv)) == 0)
M = sp.eye(3) - 2 * nv * nv.T
N_ = 2 * nv * nv.T - sp.eye(3)
p, q_, r = sp.symbols('p q r', real=True)
Ms = sp.Matrix([[q_**2 + r**2 - p**2, -2 * p * q_, -2 * p * r], [-2 * p * q_, r**2 + p**2 - q_**2, -2 * q_ * r],
                [-2 * p * r, -2 * q_ * r, p**2 + q_**2 - r**2]])
check("Q4(i) M", sp.simplify(Ms.subs({p: nv[0], q_: nv[1], r: nv[2]}, simultaneous=True) - M) == sp.zeros(3))
check("Q4(iii),(iv) N=-M and NM=-I", sp.simplify(N_ * M + sp.eye(3)) == sp.zeros(3))
m2 = sp.Matrix([[64, 48, 60], [48, 36, -80], [60, -80, 0]]) / 100
nn = sp.Matrix([3, -4, -5]) / sp.sqrt(50)
check("Q4(ii) given matrix is reflection in 3x-4y-5z=0", sp.simplify(sp.eye(3) - 2 * nn * nn.T - m2) == sp.zeros(3))

# ---------------- Q5
ok0 = oka = okb = True
for m_ in range(1, 7):
    ok0 &= sp.expand((x - y) * sum(x**(m_ - i) * y**(i - 1) for i in range(1, m_ + 1)) - x**m_ + y**m_) == 0
    ex = 1 / (k**m_ * (x - k)) - sum(1 / (k**(m_ - i) * x**i) for i in range(1, m_ + 1)) / k
    oka &= sp.simplify(ex - 1 / (x**m_ * (x - k))) == 0
    ex2 = (1 / (k**m_ * (x - k)**2) - m_ / (x * k**m_ * (x - k))
           + sum(sp.Integer(m_ - i) / (k**(m_ + 1 - i) * x**(i + 1)) for i in range(1, m_ + 1)))
    okb &= sp.simplify(ex2 - 1 / (x**m_ * (x - k)**2)) == 0
check("Q5 stem identity", ok0)
check("Q5(i)(a) expansion, n=1..6", oka)
check("Q5(i)(b) expansion, n=1..6", okb)
lim = quad(lambda t: 1 / (t**3 * (t - 1)**2), [2, 10, mp.inf])
check("Q5(ii) limit = 17/8 - 3 ln 2", abs(lim - (mpf(17) / 8 - 3 * mlog(2))) < mpf('1e-20'))

# ---------------- Q6
th = mpi / 4
check("Q6 r = 1/sqrt2 at the ends", abs((1 / msqrt(2))**2 - 2 * (1 / msqrt(2)) * mcos(th) + msin(th)**2) < mpf('1e-25'))
inner = lambda t: mcos(t) - msqrt(mcos(2 * t))
outer = lambda t: mcos(t) + msqrt(mcos(2 * t))
check("Q6 small r approx theta^2/2", abs(inner(mpf('1e-4')) / (mpf('1e-8') / 2) - 1) < mpf('1e-6'))
area = quad(lambda t: (outer(t)**2 - inner(t)**2) / 2, [0, mpi / 4])
check("Q6 area = pi/(2 sqrt2)", abs(area - mpi / (2 * msqrt(2))) < mpf('1e-15'))

# ---------------- Q7
g = 2 / x
f = 1 + 4 / x - g
check("Q7 g=2/x satisfies the first-order equation", sp.simplify(sp.diff(g, x) + f * g - 2 / x - 2 / x**2) == 0)
ysol = x**2 + (7 - 3 * sp.exp(1 - x)) / x**2
res = sp.diff(ysol, x, 2) + (1 + 4 / x) * sp.diff(ysol, x) + (2 / x + 2 / x**2) * ysol - 4 * x - 12
check("Q7 solution satisfies (2)", sp.simplify(res) == 0)
check("Q7 initial conditions", sp.simplify(ysol.subs(x, 1)) == 5 and sp.simplify(sp.diff(ysol, x).subs(x, 1)) == -3)

# ---------------- Q8
LIM = 1 << 18
u = [0, 1] + [0] * (LIM - 1)
for i in range(2, LIM + 1):
    u[i] = u[i // 2] if i % 2 == 0 else u[i // 2] + u[i // 2 + 1]
check("Q8(i) odd-subscript term larger", all(u[i] > u[i - 1] and u[i] > u[i + 1] for i in range(3, LIM, 2)))
check("Q8(ii) consecutive terms co-prime", all(math.gcd(u[i], u[i + 1]) == 1 for i in range(1, LIM)))
pairs = [(u[i], u[i + 1]) for i in range(1, LIM)]
check("Q8(iii) no ordered pair repeats", len(set(pairs)) == len(pairs))
ps = set(pairs)
check("Q8(v) every co-prime pair with a+b<=19 occurs",
      all((i, j) in ps for i in range(1, 19) for j in range(1, 20 - i) if math.gcd(i, j) == 1))

# ---------------- Q9
ok1 = ok2 = True
count = 0
while count < 2000:
    beta = random.uniform(0.05, 1.3)
    alpha = random.uniform(beta + 0.02, 1.52)
    mu = random.uniform(0.01, 1.5)
    # positive reactions need sin(alpha+beta) + mu cos(alpha+beta) > 0
    if math.sin(alpha + beta) + mu * math.cos(alpha + beta) <= 0.02:
        continue
    for friction in (0.0, mu):
        # unknowns R, S, tan(phi); W = 1
        A_ = np.array([[math.cos(alpha), math.cos(beta) - friction * math.sin(beta)],
                       [math.sin(alpha), -(math.sin(beta) + friction * math.cos(beta))]])
        R, S_ = np.linalg.solve(A_, [1.0, 0.0])
        # moments about Q: W cos(phi) = 2R cos(alpha - phi)
        tphi = (1 - 2 * R * math.cos(alpha)) / (2 * R * math.sin(alpha))
        ttheta = (1 / math.tan(beta) - 1 / math.tan(alpha)) / 2
        if friction == 0.0:
            ok1 &= R > 0 and S_ > 0 and close(tphi, ttheta, 1e-7)
        else:
            ok2 &= R > 0 and S_ > 0 and close(ttheta - tphi, mu / ((mu + math.tan(beta)) * math.sin(2 * beta)), 1e-7)
    count += 1
check("Q9(i) 2 tan(theta) = cot(beta) - cot(alpha)", ok1)
check("Q9(ii) tan(theta) - tan(phi)", ok2)

# ---------------- Q10
ok_R = ok_lo = ok_hi = ok_all = True
for _ in range(3000):
    m_, kk, aa, bb = (random.uniform(0.2, 4) for _ in range(4))
    gg = 9.81
    Om = math.sqrt(kk * gg / aa)
    om = Om * random.choice((random.uniform(0.05, 0.99), random.uniform(1.01, 3), 1.0))
    hh = random.uniform(0, aa * (1 + 1 / kk) + 2 * bb + 1)
    R = lambda xx: m_ * gg + m_ * Om**2 * (aa + xx - hh) + m_ * om**2 * (bb - xx)
    xx = random.uniform(0, 2 * bb)
    newton = m_ * gg - kk * m_ * gg * (hh - aa - xx) / aa + m_ * om**2 * (bb - xx)
    ok_R &= close(R(xx), newton)
    stays = min(R(0), R(2 * bb)) >= 0
    base = aa * (1 + 1 / kk)
    if om < Om:
        ok_lo &= stays == (hh <= base + om**2 * bb / Om**2)
    elif om > Om:
        ok_hi &= stays == (hh <= base + 2 * bb - om**2 * bb / Om**2)
    if stays:
        ok_all &= hh <= base + bb + 1e-9
check("Q10 reaction R", ok_R)
check("Q10 bound for omega < Omega", ok_lo)
check("Q10 bound for omega > Omega", ok_hi)
check("Q10 h <= a(1+1/k)+b whenever contact is kept", ok_all)

# ---------------- Q11
ok = True
for av, bv in ((1, 2), (mpf('0.5'), 5), (3, 4)):
    av, bv = mpf(av), mpf(bv)
    cv = av * bv / (av + bv)
    f_ = lambda t: cv * t / (t - cv)
    L = mlog((bv - cv) / (av - cv))
    EZ = quad(f_, [av, bv]) / (bv - av)
    EZ2 = quad(lambda t: f_(t)**2, [av, bv]) / (bv - av)
    ok &= abs(f_(av) - bv) < 1e-25 and abs(f_(bv) - av) < 1e-25
    ok &= abs(EZ - (cv + cv**2 * L / (bv - av))) < 1e-20
    ok &= abs(EZ2 - (2 * cv**2 + 2 * cv**3 * L / (bv - av))) < 1e-20
    ok &= abs(EZ2 - (-av * bv + quad(lambda t: 2 * t * f_(t), [av, bv]) / (bv - av))) < 1e-20
    ok &= abs((EZ2 - EZ**2) - (cv**2 - (cv**2 * L / (bv - av))**2)) < 1e-20 and EZ2 > EZ**2
    h_ = lambda t: av + bv - t
    ok &= abs(quad(lambda t: h_(t)**2, [av, bv]) / (bv - av)
              - (-av * bv + quad(lambda t: 2 * t * h_(t), [av, bv]) / (bv - av))) < 1e-20
check("Q11 E(Z), E(Z^2), Var(Z), formula of (i)", ok)
ok = True
for _ in range(20000):
    av = random.uniform(0.01, 10)
    bv = av + random.uniform(0.01, 20)
    cv = av * bv / (av + bv)
    ok &= math.log((bv - cv) / (av - cv)) < (bv - av) / cv
check("Q11(ii) inequality", ok)

# ---------------- Q12
pp, Nmax = Fraction(1, 3), 40
qq = 1 - pp
pm = lambda i: qq**(i - 1) * pp
ok = True
for s_ in range(2, 15):
    ok &= sum(pm(i) * pm(s_ - i) for i in range(1, s_)) == (s_ - 1) * pp**2 * qq**(s_ - 2)
for t in range(1, 15):
    ok &= sum(pm(i) * pm(j) for i in range(1, t + 1) for j in range(1, t + 1) if max(i, j) == t) == \
        pp * qq**(t - 1) * (2 - qq**(t - 1) - qq**t)
check("Q12(i) distributions of S and T", ok)
ok = True
for p_ in (0.2, 0.5, 0.85):
    q2_ = 1 - p_
    Ns = 400
    joint = {}
    for i in range(1, Ns):
        for j in range(1, Ns):
            pr = q2_**(i - 1) * p_ * q2_**(j - 1) * p_
            joint[(i, j)] = pr
    stats = (lambda i, j: i + j, lambda i, j: max(i, j), lambda i, j: abs(i - j), lambda i, j: min(i, j))
    marg = [dict() for _ in range(4)]
    two = {}
    for (i, j), pr in joint.items():
        v = [s(i, j) for s in stats]
        for t in range(4):
            marg[t][v[t]] = marg[t].get(v[t], 0) + pr
        for pair in ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)):
            key = (pair, v[pair[0]], v[pair[1]])
            two[key] = two.get(key, 0) + pr
    ok &= all(abs(marg[2].get(uu, 0) - (p_ / (1 + q2_) if uu == 0 else 2 * p_ * q2_**uu / (1 + q2_))) < 1e-12
              for uu in range(10))
    ok &= all(abs(marg[3].get(ww, 0) - p_ * q2_**(2 * ww - 2) * (1 + q2_)) < 1e-12 for ww in range(1, 10))
    ok &= all(abs(two.get(((2, 3), uu, ww), 0) - marg[2][uu] * marg[3][ww]) < 1e-12
              for uu in range(8) for ww in range(1, 8))
    for pair, vals in (((0, 1), (2, 3)), ((0, 2), (2, 3)), ((0, 3), (2, 3)), ((1, 2), (1, 1)), ((1, 3), (1, 2))):
        ok &= two.get((pair, *vals), 0) == 0 and marg[pair[0]][vals[0]] > 0 and marg[pair[1]][vals[1]] > 0
check("Q12(ii)-(iv) U, W distributions, independence, five dependent pairs", ok)

print(f"\n{sum(RESULTS)}/{len(RESULTS)} checks passed")
sys.exit(0 if all(RESULTS) else 1)
