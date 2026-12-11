"""Independent checks of every numerical/algebraic answer in the 1987 STEP II mark scheme.

Run:  python3 1987/verify/verify_1987_S2.py
Each check prints PASS/FAIL; the script exits non-zero if any check fails.
"""
import math
import random
import sys
from fractions import Fraction

import sympy as sp

FAILS = []


def check(name, cond):
    print(("PASS  " if cond else "FAIL  ") + name)
    if not cond:
        FAILS.append(name)


# ---------------------------------------------------------------- Q1
a, b, c, x, p, q, r = sp.symbols("a b c x p q r")
lhs = a**2 + b**2 + c**2
rhs1 = (x - a) ** 2 + (2 * x - b) ** 2 + (3 * x - c) ** 2
check("Q1(i) identity under a+2b+3c=7x",
      sp.simplify((rhs1 - lhs).subs(a, 7 * x - 2 * b - 3 * c)) == 0)
rhs2 = (2 * x - a) ** 2 + (3 * x - b) ** 2 + (3 * x - c) ** 2
check("Q1(ii) identity under 2a+3b+3c=11x",
      sp.simplify((rhs2 - lhs).subs(a, (11 * x - 3 * b - 3 * c) / 2)) == 0)
gen = (p * x - a) ** 2 + (q * x - b) ** 2 + (r * x - c) ** 2 - lhs
check("Q1 general: difference = x[(p^2+q^2+r^2)x - 2(pa+qb+rc)]",
      sp.expand(gen - x * ((p**2 + q**2 + r**2) * x - 2 * (p * a + q * b + r * c))) == 0)

# ---------------------------------------------------------------- Q2
A, B, C = sp.symbols("A B C")
sA, sB, sC = sp.sin(A) ** 2, sp.sin(B) ** 2, sp.sin(C) ** 2
E = sA**2 + sB**2 + sC**2 - 2 * sB * sC - 2 * sC * sA - 2 * sA * sB + 4 * sA * sB * sC
F = sp.sin(A + B + C) * sp.sin(A + B - C) * sp.sin(A - B + C) * sp.sin(A - B - C)
ok = True
for _ in range(200):
    vals = {A: random.uniform(-4, 4), B: random.uniform(-4, 4), C: random.uniform(-4, 4)}
    if abs(float(E.subs(vals)) - float(F.subs(vals))) > 1e-9:
        ok = False
check("Q2 E = sin(A+B+C)sin(A+B-C)sin(A-B+C)sin(A-B-C) (200 random points)", ok)
cc = sp.symbols("cc")
quad = sp.expand(E.subs(sp.sin(C) ** 2, cc))
fact = (cc - sp.sin(A + B) ** 2) * (cc - sp.sin(A - B) ** 2)
ok = all(abs(float((quad - fact).subs({A: random.uniform(-3, 3), B: random.uniform(-3, 3), cc: random.uniform(0, 1)}))) < 1e-9
         for _ in range(100))
check("Q2 quadratic in sin^2 C has roots sin^2(A+B), sin^2(A-B)", ok)

# ---------------------------------------------------------------- Q3
ok = True
for aa in range(1, 12):
    for bb in range(1, 2 * aa - 1):
        al = sp.sqrt(aa**2 - bb)
        for n in range(1, 8):
            alpha_n = sp.expand((aa + al) ** n)
            beta_n = sp.expand((aa - al) ** n)
            Nn = sp.nsimplify(sp.expand(alpha_n + beta_n))
            rr = beta_n
            if not (Nn.is_integer and 0 < float(rr) < 1):
                ok = False
            if sp.simplify(rr**2 - Nn * rr + bb**n) != 0:
                ok = False
check("Q3 N=alpha^n+beta^n integer, 0<r=beta^n<1, r^2-Nr+b^n=0 (a<=11,n<=7)", ok)
mp_r = [(8 - 3 * sp.sqrt(7)) ** n for n in (1, 5, 10)]
ratio_base = float((8 - 3 * sp.sqrt(7)) * 16)
check("Q3 (8-3sqrt7)*16 = %.6f (close to 1, so r ~ 2^(-4n) on a log scale)" % ratio_base,
      abs(ratio_base - 1) < 0.005)
frac = float(sp.N((8 + 3 * sp.sqrt(7)) ** 6, 40) % 1)
check("Q3 (8+3sqrt7)^6 is within 2^-23 below an integer: 1-frac = %.3e" % (1 - frac),
      2**-24 < 1 - frac < 2**-23)

# ---------------------------------------------------------------- Q4
w = sp.Rational(-1, 2) + sp.sqrt(3) * sp.I / 2  # e^{2 pi i/3}
al, be, ga = sp.symbols("alpha beta gamma")
prod = sp.expand((al + w * be + w**2 * ga) * (al + w**2 * be + w * ga))
check("Q4 (a+wb+w^2c)(a+w^2b+wc) = a^2+b^2+c^2-ab-bc-ca",
      sp.expand(prod - (al**2 + be**2 + ga**2 - al * be - be * ga - ga * al)) == 0)
z, aa_, bb_, cc_ = sp.symbols("z a b c")
check("Q4 a^2+b^2+c^2-ab-bc-ca in terms of coefficients = a^2-3b",
      sp.expand((al + be + ga) ** 2 - 3 * (al * be + be * ga + ga * al)
                - (al**2 + be**2 + ga**2 - al * be - be * ga - ga * al)) == 0)
ok = True
for _ in range(50):
    ac = complex(random.uniform(-3, 3), random.uniform(-3, 3))
    c0 = complex(random.uniform(-3, 3), random.uniform(-3, 3))
    bc = ac**2 / 3
    import numpy as np
    roots = np.roots([1, ac, bc, c0])
    sides = sorted(abs(roots[i] - roots[j]) for i, j in ((0, 1), (1, 2), (0, 2)))
    if sides[2] - sides[0] > 1e-7 * max(1, sides[2]):
        ok = False
check("Q4 a^2=3b => roots equilateral (50 random complex cubics)", ok)

# ---------------------------------------------------------------- Q5
y = sp.symbols("y")
xs = sum(Fraction(math.factorial(3 * n), math.factorial(n) * math.factorial(2 * n + 1) * 2 ** (4 * n + 1))
         for n in range(60))
xf = float(xs)
check("Q5(ii) series sum %.12f satisfies x - x^3/4 = 1/2" % xf, abs(xf - xf**3 / 4 - 0.5) < 1e-12)
check("Q5(ii) n=0,1 terms are 1/2, 1/32",
      Fraction(1, 2) == Fraction(math.factorial(0), 2) and
      Fraction(math.factorial(3), math.factorial(1) * math.factorial(3) * 2**5) == Fraction(1, 32))
lam = 0.2
xs3 = sum(n ** (n - 1) * lam ** (n - 1) / math.factorial(n) for n in range(1, 120))
check("Q5(iii) x = sum n^(n-1) lam^(n-1)/n! satisfies x = e^(lam x) at lam=0.2 (x=%.10f)" % xs3,
      abs(xs3 - math.exp(lam * xs3)) < 1e-12)
lam_s = sp.symbols("lambda")
ser = sum(sp.Integer(n) ** (n - 1) * lam_s ** (n - 1) / sp.factorial(n) for n in range(1, 6))
check("Q5(iii) first terms 1 + lam + 3/2 lam^2 + 8/3 lam^3 + 125/24 lam^4",
      sp.expand(ser - (1 + lam_s + sp.Rational(3, 2) * lam_s**2 + sp.Rational(8, 3) * lam_s**3
                       + sp.Rational(125, 24) * lam_s**4)) == 0)
# check that the general Lagrange term for (iii) is right via sympy differentiation
cst = sp.symbols("c")
term3 = [sp.diff((cst * sp.exp(lam_s * y)) ** n, y, n - 1).subs(y, 0) / sp.factorial(n) for n in range(1, 5)]
check("Q5(iii) D^{n-1}[e^{n lam y}] at y=0 equals (n lam)^{n-1}",
      all(sp.simplify(term3[n - 1] - cst**n * (n * lam_s) ** (n - 1) / sp.factorial(n)) == 0 for n in range(1, 5)))

# ---------------------------------------------------------------- Q6
th = sp.symbols("theta")
ok = True
for alpha in (0.1, 0.3, 0.7, 1.0, 1.3):
    f = lambda t: math.cos(t) ** 2 / (1 - math.sin(t) * math.sin(2 * alpha))
    import scipy.integrate as si
    val, _ = si.quad(f, -math.pi / 2, math.pi / 2, limit=200)
    expect = math.pi / 2 / math.cos(alpha) ** 2 if alpha < math.pi / 4 else math.pi / 2 / math.sin(alpha) ** 2
    if abs(val - expect) > 1e-7:
        ok = False
        print("   alpha", alpha, val, expect)
check("Q6 I = (pi/2)sec^2(alpha) for alpha<pi/4, (pi/2)cosec^2(alpha) for pi/4<alpha<pi/2", ok)
s_ = sp.symbols("s", positive=True)
check("Q6 integrand split cos^2/(1-s^2 sin^2) = 1/s^2 - (1-s^2)/s^2 * 1/(1-s^2 sin^2)",
      sp.simplify(sp.cos(th) ** 2 / (1 - s_**2 * sp.sin(th) ** 2)
                  - (1 / s_**2 - (1 - s_**2) / s_**2 / (1 - s_**2 * sp.sin(th) ** 2))) == 0)

# ---------------------------------------------------------------- Q7
def g(n):
    return n ** (n + 0.5) * math.exp(1 - n)


def h(k, n):
    return math.factorial(k) * n ** (k * n + 0.5) * (math.e / k) ** (k * (1 - n))


ok = all(math.factorial(n) < g(n) for n in range(2, 60))
check("Q7 n! < g(n) for 2<=n<60", ok)
ok = True
for k in range(2, 8):
    for n in range(2, 12):
        f_ = math.factorial(k * n)
        if not (f_ < h(k, n) < g(k * n)):
            ok = False
check("Q7 (kn)! < k! n^(kn+1/2)(e/k)^(k(1-n)) < g(kn) for k=2..7, n=2..11", ok)
ok = all(abs(h(k, n) / g(k * n) - math.factorial(k) / g(k)) < 1e-9 * h(k, n) / g(k * n)
         for k in range(1, 8) for n in range(2, 10))
check("Q7 ratio h/g(kn) = k!/g(k), independent of n", ok)

# ---------------------------------------------------------------- Q8
av = sp.Matrix(sp.symbols("a1 a2 a3"))
bv = sp.Matrix(sp.symbols("b1 b2 b3"))
rv = sp.Matrix(sp.symbols("r1 r2 r3"))
d2 = (av - bv).dot(av - bv)
e1 = (av - bv).dot(rv) - (av.dot(av) - bv.dot(bv)) / 2
e2 = (av - rv).dot(bv - rv)
e3 = (rv - av).dot(rv - av) - d2 / 2
e4 = (rv - bv).dot(rv - bv) - d2 / 2
check("Q8 (iii)-(iv) = -2*(i)", sp.expand(e3 - e4 + 2 * e1) == 0)
check("Q8 (iii)+(iv) = 2*(ii)", sp.expand(e3 + e4 - 2 * e2) == 0)

# ---------------------------------------------------------------- Q9
ok = True
for n in (2, 3, 4):
    for _ in range(20):
        M = sp.randMatrix(n, n, -5, 5)
        Askew = M - M.T
        I_ = sp.eye(n)
        if (I_ - Askew).det() == 0:
            continue
        Bm = (I_ + Askew) * (I_ - Askew).inv()
        if sp.simplify(Bm.T * Bm - I_) != sp.zeros(n, n):
            ok = False
        Anon = M  # generic, not skew
        if (I_ - Anon).det() != 0 and Anon + Anon.T != sp.zeros(n, n):
            Bn = (I_ + Anon) * (I_ - Anon).inv()
            if sp.simplify(Bn.T * Bn - I_) == sp.zeros(n, n):
                ok = False
check("Q9 skew A => B orthogonal; non-skew A => B not orthogonal (random integer matrices)", ok)

# ---------------------------------------------------------------- Q10
def table_ok(N, op):
    S = range(1, N + 1)
    assoc = all(op(op(i, j), k) == op(i, op(j, k)) for i in S for j in S for k in S)
    ident = [e for e in S if all(op(e, k) == k and op(k, e) == k for k in S)]
    inv = bool(ident) and all(any(op(k, m) == ident[0] and op(m, k) == ident[0] for m in S) for k in S)
    closed = all(1 <= op(i, j) <= N for i in S for j in S)
    return closed, assoc, ident, inv


ok = True
for N in range(3, 9):
    cl, asc, idt, inv = table_ok(N, max)
    ok &= cl and asc and idt == [1] and not inv
    cl, asc, idt, inv = table_ok(N, lambda j, k: abs(j - k) + 1)
    ok &= cl and (not asc) and idt == [1] and inv
check("Q10 max: closed, assoc, identity a1, no inverses; |j-k|+1: closed, identity a1, inverses, NOT assoc (N=3..8)", ok)
op = lambda j, k: abs(j - k) + 1
check("Q10 counterexample (a2*a2)*a3 = a3, a2*(a2*a3) = a1", op(op(2, 2), 3) == 3 and op(2, op(2, 3)) == 1)

# ---------------------------------------------------------------- Q11
# numerical check of the moment equations for random configurations
ok = True
for _ in range(100):
    al_ = random.uniform(0.05, 1.4)
    th_ = random.uniform(0.0, math.pi)
    aa = random.uniform(0.5, 2)
    bb = aa + random.uniform(0.1, 2)
    W = 1.0
    # plane basis: u up slope, v horizontal in plane, n normal; vertical k = cos(al) n + sin(al) u
    import numpy as np
    u = np.array([1.0, 0, 0]); v = np.array([0, 1.0, 0]); nvec = np.array([0, 0, 1.0])
    e = math.cos(th_) * u + math.sin(th_) * v
    t = -math.sin(th_) * u + math.cos(th_) * v
    weight = -W * (math.cos(al_) * nvec + math.sin(al_) * u)
    # unknowns R (along n) and F (along t) at P; solve moment about O = 0
    Mw = np.cross(bb / 2 * e, weight)
    MR = np.cross(aa * e, nvec)
    MF = np.cross(aa * e, t)
    sol, *_ = np.linalg.lstsq(np.column_stack([MR, MF]), -Mw, rcond=None)
    R, Fr = sol
    resid = np.linalg.norm(Mw + R * MR + Fr * MF)
    if resid > 1e-10 or abs(abs(Fr) / R - math.tan(al_) * math.sin(th_)) > 1e-10:
        ok = False
check("Q11 limiting friction: mu = tan(alpha) sin(theta) (100 random configs)", ok)

# ---------------------------------------------------------------- Q12
d = sp.symbols("d", positive=True)
r_ = 2 * d / (1 + sp.cos(th))
drdth = sp.diff(r_, th)
vb2_over_thdot2 = sp.simplify(drdth**2 + r_**2)
rdot2_over_thdot2 = sp.simplify(drdth**2)
ratio = sp.simplify(rdot2_over_thdot2 / vb2_over_thdot2)
rr_ = sp.symbols("rr", positive=True)
check("Q12 rdot^2 / v_b^2 = (r-d)/r on r(1+cos th)=2d",
      sp.simplify(ratio.subs(sp.cos(th), 2 * d / rr_ - 1).subs(sp.sin(th) ** 2, 1 - (2 * d / rr_ - 1) ** 2)
                  - (rr_ - d) / rr_) == 0 or
      all(abs(float((ratio - (r_ - d) / r_).subs({d: 1.3, th: tv}))) < 1e-12 for tv in (0.3, 1.1, 2.0, 2.9)))
check("Q12 potential r(1+cos th) constant gives mg*const (equilibrium everywhere)",
      sp.simplify(r_ * (1 + sp.cos(th)) - 2 * d) == 0)

# ---------------------------------------------------------------- Q13
ok = True
for _ in range(200):
    L, Bw = random.uniform(1, 3), random.uniform(1, 3)
    e = random.uniform(0.1, 1.0)
    pp = random.uniform(0.01, 0.99) * L
    tt = e * Bw / (L - (1 - e) * pp)
    # simulate
    x0, y0 = pp, 0.0
    vx, vy = -1.0, tt
    pos = (x0, y0)
    seq = []
    for wall in ("left", "top", "right", "bottom"):
        if wall == "left":
            s = (0 - pos[0]) / vx; pos = (0.0, pos[1] + vy * s); vx = -e * vx
        elif wall == "top":
            s = (Bw - pos[1]) / vy; pos = (pos[0] + vx * s, Bw); vy = -e * vy
        elif wall == "right":
            s = (L - pos[0]) / vx; pos = (L, pos[1] + vy * s); vx = -e * vx
        else:
            s = (0 - pos[1]) / vy; pos = (pos[0] + vx * s, 0.0)
        seq.append(pos)
    inside = 0 < seq[0][1] < Bw and 0 < seq[1][0] < L and 0 < seq[2][1] < Bw
    if not (inside and abs(seq[3][0] - pp) < 1e-9 and abs(seq[1][0] - (L - pp)) < 1e-9):
        ok = False
check("Q13 tan = eB/(L-(1-e)p) closes the 4-cushion loop; second hit at L-p (200 random cases)", ok)

# ---------------------------------------------------------------- Q14
t_, lam_, m_, l_, al_ = sp.symbols("t lambda m l alpha", positive=True)
X0 = sp.symbols("X0", positive=True)
om = 2 * sp.pi * sp.sin(al_) * sp.sqrt(lam_ / (m_ * l_))
xsol = l_ + (X0 - l_) * sp.cos(om * t_)
check("Q14 x = l + (x0-l)cos(wt) solves the ODE",
      sp.simplify(sp.diff(xsol, t_, 2) + 4 * sp.pi**2 * lam_ / (m_ * l_) * (xsol - l_) * sp.sin(al_) ** 2) == 0)
t0 = sp.sqrt(m_ * l_ / lam_) / (4 * sp.sin(al_))
check("Q14 t0 = (1/4)cosec(alpha) sqrt(ml/lambda) makes x=l", sp.simplify(xsol.subs(t_, t0) - l_) == 0)

# ---------------------------------------------------------------- Q15
def mc_collision(l1, l2, d1, d2, V=1.0, n=400000):
    import numpy as np
    rng = np.random.default_rng(1)
    u1 = rng.uniform(0, V, n); u2 = rng.uniform(0, V, n)
    coll = (d1 / u1 < (d2 + l2) / u2) & (d2 / u2 < (d1 + l1) / u1)
    return coll.mean()


def formula(l1, l2, d1, d2):
    m1 = d2 / (d1 + l1); m2 = (d2 + l2) / d1
    if m1 >= 1:
        return (l1 * l2 + l2 * d1 + l1 * d2) / (2 * d2 * (l2 + d2))
    if m2 <= 1:
        return (l1 * l2 + l2 * d1 + l1 * d2) / (2 * d1 * (l1 + d1))
    return 1 - m1 / 2 - 1 / (2 * m2)


ok = True
for (l1, l2, d1, d2) in [(1, 0.5, 2, 4), (0.3, 1, 5, 2), (1, 1, 2, 2.5), (2, 1, 1.5, 1.8), (0.5, 0.5, 1, 1)]:
    mc, fo = mc_collision(l1, l2, d1, d2), formula(l1, l2, d1, d2)
    if abs(mc - fo) > 0.004:
        ok = False
        print("   ", l1, l2, d1, d2, mc, fo)
check("Q15 three-case collision probabilities agree with Monte Carlo", ok)

# ---------------------------------------------------------------- Q16
pp_, qq_ = sp.symbols("p q", positive=True)
post1 = sp.Rational(1, 2) * pp_ * qq_ / (sp.Rational(1, 2) * pp_ * qq_ + sp.Rational(1, 2) * (1 - pp_) * (1 - qq_))
check("Q16 P(body | both say yes) = pq/(1-p-q+2pq)", sp.simplify(post1 - pp_ * qq_ / (1 - pp_ - qq_ + 2 * pp_ * qq_)) == 0)
post2 = sp.Rational(1, 3) * pp_ * qq_ / (sp.Rational(2, 3) * pp_ * qq_ + sp.Rational(1, 3) * (1 - pp_) * (1 - qq_))
check("Q16 P(A and B | both say A in) = pq/(1-p-q+3pq)", sp.simplify(post2 - pp_ * qq_ / (1 - pp_ - qq_ + 3 * pp_ * qq_)) == 0)

print()
print("ALL PASS" if not FAILS else "FAILURES: %s" % FAILS)
sys.exit(1 if FAILS else 0)
