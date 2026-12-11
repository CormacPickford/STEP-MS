"""Independent checks of every numerical/algebraic answer in the 1989 STEP II mark scheme.

Run:  python3 1989/verify/verify_1989_S2.py
Each check prints PASS/FAIL; the script exits non-zero if any check fails.
"""
import itertools
import math
import random
import sys

import mpmath as mp
import numpy as np
import sympy as sp
from scipy import integrate

FAILS = []
random.seed(1989)
rng = np.random.default_rng(1989)


def check(name, cond):
    print(("PASS  " if cond else "FAIL  ") + name)
    if not cond:
        FAILS.append(name)


x, y, t, th = sp.symbols("x y t theta", real=True)


def numzero(expr, syms, lo=0.1, hi=1.4, n=25, tol=1e-10):
    """True if expr vanishes at n random points (used where sympy's trig simplification is weak)."""
    fn = sp.lambdify(syms, expr, "mpmath")
    for _ in range(n):
        vals = [mp.mpf(random.uniform(lo, hi)) for _ in syms]
        if abs(fn(*vals)) > tol:
            return False
    return True

# ---------------------------------------------------------------- Q1 cubic by trigonometry
check("Q1 cos3t = 4cos^3 t - 3cos t", sp.simplify(sp.expand_trig(sp.cos(3 * th)) - (4 * sp.cos(th) ** 3 - 3 * sp.cos(th))) == 0)
cub = 24 * x**3 - 72 * x**2 + 66 * x - 19
Y = sp.symbols("Y")
dep = sp.expand(cub.subs(x, Y + 1))
check("Q1 x = y + 1 (a = -1) removes the square term: 24y^3 - 6y - 1", dep == 24 * Y**3 - 6 * Y - 1)
Z = sp.symbols("Z")
red = sp.expand(dep.subs(Y, Z / sp.sqrt(3)) * sp.sqrt(3) / 2)
check("Q1 y = z/sqrt3 (b = sqrt3) gives 4z^3 - 3z - sqrt3/2", sp.simplify(red - (4 * Z**3 - 3 * Z - sp.sqrt(3) / 2)) == 0)
roots_trig = sorted(1 + math.cos(math.pi / 18 + 2 * k * math.pi / 3) / math.sqrt(3) for k in range(3))
roots_num = sorted(np.roots([24, -72, 66, -19]).real)
check("Q1 roots 1 + cos(pi/18 + 2k pi/3)/sqrt3 agree with numpy", np.allclose(roots_trig, roots_num, atol=1e-12))
check("Q1 roots to 3 s.f.: 0.629, 0.803, 1.57",
      [float(f"{r:.3g}") for r in roots_trig] == [0.629, 0.803, 1.57])
check("Q1 roots sum to 3", abs(sum(roots_trig) - 3) < 1e-12)
# counterexamples: the method needs p < 0 (real b) and |k| <= 1 (real theta), i.e. three real roots
check("Q1 x^3 + x + 1 = 0 has only one real root (p = 1 > 0, no real b)",
      sum(1 for r in np.roots([1, 0, 1, 1]) if abs(r.imag) < 1e-9) == 1)
check("Q1 x^3 - 3x - 4: z = x/2 gives 4z^3 - 3z = 2, |k| > 1",
      sp.expand((Z**3 * 8 - 3 * 2 * Z - 4) / 2 - (4 * Z**3 - 3 * Z - 2)) == 0)
ok = True
for _ in range(300):        # depressed cubic y^3 + p y + q, p < 0: |k| <= 1 iff three real roots
    p, q = -random.uniform(0.1, 5), random.uniform(-5, 5)
    b = math.sqrt(-3 / (4 * p))
    k = -4 * q * b**3
    nreal = sum(1 for r in np.roots([1, 0, p, q]) if abs(r.imag) < 1e-7)
    if abs(abs(k) - 1) > 1e-3:
        ok &= (abs(k) < 1) == (nreal == 3)
check("Q1 for p<0: |k| <= 1 exactly when the cubic has three real roots (300 random cubics)", ok)

# ---------------------------------------------------------------- Q2 tan, x cot x, x cosec x series
N = 16
ser_tan = sp.series(sp.tan(x), x, 0, N + 1).removeO()
ser_cot = sp.series(x * sp.cot(x), x, 0, N + 1).removeO()
ser_csc = sp.series(x / sp.sin(x), x, 0, N + 1).removeO()
a_ = [ser_tan.coeff(x, n) for n in range(N + 1)]
b_ = [ser_cot.coeff(x, n) for n in range(N + 1)]
c_ = [ser_csc.coeff(x, n) for n in range(N + 1)]
check("Q2 cot x - tan x = 2 cot 2x", numzero(sp.cot(x) - sp.tan(x) - 2 * sp.cot(2 * x), [x]))
check("Q2 tan x + cot x = 2 cosec 2x", numzero(sp.tan(x) + sp.cot(x) - 2 / sp.sin(2 * x), [x]))
check("Q2 a_{n-1} = (1 - 2^n) b_n for n = 1..16", all(a_[n - 1] == (1 - 2**n) * b_[n] for n in range(1, N + 1)))
check("Q2 a_{n-1} + b_n = 2^n c_n for n = 1..16", all(a_[n - 1] + b_[n] == 2**n * c_[n] for n in range(1, N + 1)))
check("Q2 c_n = (2^(n-1)-1)/((2^n-1) 2^(n-1)) a_{n-1} for n = 1..16",
      all(c_[n] == sp.Rational(2 ** (n - 1) - 1, (2**n - 1) * 2 ** (n - 1)) * a_[n - 1] for n in range(1, N + 1)))
check("Q2 sample values: a_1 = 1, a_3 = 1/3, b_2 = -1/3, c_2 = 1/6",
      (a_[1], a_[3], b_[2], c_[2]) == (1, sp.Rational(1, 3), -sp.Rational(1, 3), sp.Rational(1, 6)))

# ---------------------------------------------------------------- Q3 sinh map: confocal ellipse and hyperbola
X, Yv = sp.symbols("X Y", real=True)
w = sp.sinh(X + sp.I * Yv)
U = sp.simplify(sp.re(sp.expand_complex(w)))
V = sp.simplify(sp.im(sp.expand_complex(w)))
check("Q3 2(u+iv) = e^z - e^-z gives u = sinh x cos y, v = cosh x sin y",
      sp.simplify(U - sp.sinh(X) * sp.cos(Yv)) == 0 and sp.simplify(V - sp.cosh(X) * sp.sin(Yv)) == 0)
a, b = sp.symbols("a b", positive=True)
uu, vv = sp.sinh(a) * sp.cos(Yv), sp.cosh(a) * sp.sin(Yv)
check("Q3 x = a lies on (u/sinh a)^2 + (v/cosh a)^2 = 1", sp.simplify((uu / sp.sinh(a)) ** 2 + (vv / sp.cosh(a)) ** 2 - 1) == 0)
uu2, vv2 = sp.sinh(X) * sp.cos(b), sp.cosh(X) * sp.sin(b)
check("Q3 y = b lies on (v/sin b)^2 - (u/cos b)^2 = 1", sp.simplify((vv2 / sp.sin(b)) ** 2 - (uu2 / sp.cos(b)) ** 2 - 1) == 0)
ok = True
for _ in range(50):
    av, bv = random.uniform(0.1, 2), random.uniform(0.05, math.pi / 2 - 0.05)
    if random.random() < 0.5:
        bv = math.pi - bv                         # 0 < sin b < 1 also allows obtuse b
    t1 = np.array([-math.sinh(av) * math.sin(bv), math.cosh(av) * math.cos(bv)])   # d/dy along x = a
    t2 = np.array([math.cosh(av) * math.cos(bv), math.sinh(av) * math.sin(bv)])    # d/dx along y = b
    ok &= abs(t1 @ t2) < 1e-12 and np.linalg.norm(t1) > 1e-6 and np.linalg.norm(t2) > 1e-6
check("Q3 tangents at (sinh a cos b, cosh a sin b) are perpendicular (50 random a, b)", ok)
check("Q3 confocal: ellipse c^2 = cosh^2 a - sinh^2 a = 1, hyperbola c^2 = sin^2 b + cos^2 b = 1",
      sp.simplify(sp.cosh(a) ** 2 - sp.sinh(a) ** 2 - 1) == 0)
check("Q3 v = cosh x sin b > 0 on y = b, so only the upper branch", all(math.cosh(s) * math.sin(0.7) > 0 for s in np.linspace(-5, 5, 11)))

# ---------------------------------------------------------------- Q4 the rational function
aa, bb, cc, dd, zz = sp.symbols("a b c d z")
f = (x - aa) * (x - bb) / ((x - cc) * (x - dd))
lhs = sp.simplify(x * sp.diff(f, x) / f)
rhs = 1 / (1 - aa / x) + 1 / (1 - bb / x) - 1 / (1 - cc / x) - 1 / (1 - dd / x)
check("Q4 x f'/f identity", sp.simplify(lhs - rhs) == 0)
ser = sp.series(rhs.subs(x, 1 / Y), Y, 0, 2).removeO()
check("Q4 x f'/f = (a+b-c-d)/x + O(1/x^2)", sp.simplify(ser - (aa + bb - cc - dd) * Y) == 0)
disc = sp.expand((aa + bb - zz * (cc + dd)) ** 2 - 4 * (1 - zz) * (aa * bb - zz * cc * dd))
P, Q = (aa - cc) * (bb - dd), (aa - dd) * (bb - cc)
given = sp.expand(((cc - dd) ** 2 * zz + P + Q) ** 2 - 4 * P * Q)
check("Q4 given expression = (c-d)^2 x discriminant of (1-z)x^2 - (a+b-z(c+d))x + ab - zcd",
      sp.expand(given - (cc - dd) ** 2 * disc) == 0)
check("Q4 P - Q = (a-b)(c-d)", sp.expand(P - Q - (aa - bb) * (cc - dd)) == 0)


def rng_misses(av, bv, cv, dv):
    """Numerically decide whether f misses some real values (sample the graph densely)."""
    pts = np.concatenate([np.linspace(-60, 60, 400001)])
    pts = pts[(np.abs(pts - cv) > 1e-6) & (np.abs(pts - dv) > 1e-6)]
    vals = (pts - av) * (pts - bv) / ((pts - cv) * (pts - dv))
    PQ = (av - cv) * (bv - dv) * (av - dv) * (bv - cv)
    if PQ <= 0:
        return False, PQ
    # the excluded interval is |(c-d)^2 z + P + Q| < 2 sqrt(PQ)
    Pv, Qv = (av - cv) * (bv - dv), (av - dv) * (bv - cv)
    zmid = -(Pv + Qv) / (cv - dv) ** 2
    return not np.any(np.abs(vals - zmid) < 1e-3), PQ


cases = {"a<b<c<d": (0, 1, 2, 3), "a<c<b<d": (0, 2, 1, 3), "a<c<d<b, a+b>c+d": (0, 4, 1, 2),
         "a<c<d<b, a+b<c+d": (0, 4, 2, 3)}
expect = {"a<b<c<d": True, "a<c<b<d": False, "a<c<d<b, a+b>c+d": True, "a<c<d<b, a+b<c+d": True}
for name, (av, bv, cv, dv) in cases.items():
    miss, PQ = rng_misses(av, bv, cv, dv)
    check(f"Q4 case {name}: range misses an interval = {expect[name]} (PQ = {PQ})", miss == expect[name] and (PQ > 0) == expect[name])
ok = True
for _ in range(400):
    av, bv, cv, dv = rng.uniform(-5, 5, 4)
    if min(abs(av - bv), abs(av - cv), abs(av - dv), abs(bv - cv), abs(bv - dv), abs(cv - dv)) < 0.2:
        continue
    lo, hi = sorted((cv, dv))
    PQ = (av - cv) * (bv - dv) * (av - dv) * (bv - cv)
    interlace = (lo < av < hi) != (lo < bv < hi)        # exactly one zero between the poles
    ok &= (PQ < 0) == interlace
check("Q4 range is all of R (PQ < 0) iff exactly one of a, b lies between c and d (400 random cases)", ok)

# ---------------------------------------------------------------- Q5 polar gradient and the parabolic mirror
r = sp.Function("r")(th)
xp, yp = r * sp.cos(th), r * sp.sin(th)
grad = sp.diff(yp, th) / sp.diff(xp, th)
rp = sp.diff(r, th)
check("Q5 dy/dx = (r' tan + r)/(r' - r tan)", sp.simplify(grad - (rp * sp.tan(th) + r) / (rp - r * sp.tan(th))) == 0)
k = sp.symbols("k", positive=True)
rr = 2 * k / (1 + sp.cos(th))
g1 = (sp.diff(rr, th) * sp.tan(th) + rr) / (sp.diff(rr, th) - rr * sp.tan(th))
check("Q5 r = 2k/(1+cos) has gradient -cot(theta/2)", numzero(g1 + sp.cot(th / 2), [th, k], 0.2, 2.5))
check("Q5 r(1+cos) = 2k is y^2 = 4k(k - x)", sp.simplify(((rr * sp.sin(th)) ** 2 - 4 * k * (k - rr * sp.cos(th)))) == 0)
check("Q5 r'/r = tan(theta/2) for r = 2k/(1+cos)", numzero(sp.diff(rr, th) / rr - sp.tan(th / 2), [th, k], 0.2, 2.5))
ok = True
for _ in range(50):            # reflection law on y^2 = 4k(k - x), O at origin: rays travelling in +x reflect through O
    kv, yv = random.uniform(0.5, 2), random.uniform(-3, 3)
    xv = kv - yv**2 / (4 * kv)
    tang = np.array([-yv / (2 * kv), 1.0]); tang /= np.linalg.norm(tang)
    nrm = np.array([tang[1], -tang[0]])
    d_in = np.array([1.0, 0.0])
    d_out = d_in - 2 * (d_in @ nrm) * nrm
    to_O = -np.array([xv, yv]); to_O /= np.linalg.norm(to_O)
    ok &= np.allclose(d_out, to_O, atol=1e-12)
check("Q5 reflection on y^2 = 4k(k-x) sends rays parallel to the axis through the focus O (50 points)", ok)

# ---------------------------------------------------------------- Q6 integrals of inverse functions
ok = True
for fn, gn, A_, B_ in [(lambda s: s**3 + s, None, 0.5, 2.0), (math.exp, math.log, 0.3, 1.7), (lambda s: s**2, math.sqrt, 1.0, 3.0)]:
    al, be = fn(A_), fn(B_)
    if gn is None:
        gn = lambda yy: float(sp.nsolve(sp.Symbol("s") ** 3 + sp.Symbol("s") - yy, sp.Symbol("s"), 1))
    I1 = integrate.quad(fn, A_, B_)[0]
    I2 = integrate.quad(gn, al, be)[0]
    ok &= abs(I1 - (B_ * be - A_ * al - I2)) < 1e-8
    J1 = 2 * math.pi * integrate.quad(lambda s: s * fn(s), A_, B_)[0]
    J2 = math.pi * integrate.quad(lambda yy: gn(yy) ** 2, al, be)[0]
    ok &= abs(J1 - (math.pi * (B_**2 * be - A_**2 * al) - J2)) < 1e-7
check("Q6 both formulas hold numerically for f = s^3+s, e^s, s^2", ok)

# ---------------------------------------------------------------- Q7 the differential equation
bq = sp.symbols("b", real=True)
A, B = sp.symbols("A B")
xs = sp.symbols("x", positive=True)
ysol = A * sp.cos(xs ** (bq + 1) / (bq + 1)) + B * sp.sin(xs ** (bq + 1) / (bq + 1))
ode = xs * sp.diff(ysol, xs, 2) - bq * sp.diff(ysol, xs) + xs ** (2 * bq + 1) * ysol
check("Q7 y = A cos(x^(b+1)/(b+1)) + B sin(x^(b+1)/(b+1)) solves the ODE", sp.simplify(ode) == 0)
tq = sp.symbols("t", positive=True)
al = sp.symbols("alpha", positive=True)
yt = sp.Function("Yt")
# with t = x^alpha: x y'' - b y' = alpha x^(alpha-1) (alpha - 1 - b) Y_t + alpha^2 x^(2alpha-1) Y_tt
Yf = sp.Function("Yf")
expr = xs * sp.diff(Yf(xs**al), xs, 2) - bq * sp.diff(Yf(xs**al), xs)
expr = sp.simplify(expr.subs(al, bq + 1))
check("Q7 alpha = b+1 removes the first-derivative term",
      sp.simplify(expr - (bq + 1) ** 2 * xs ** (2 * bq + 1) * sp.Subs(sp.Derivative(Yf(tq), tq, 2), tq, xs ** (bq + 1)).doit()) == 0)


def dydx(bv, Av, Bv, xv):
    u = xv ** (bv + 1) / (bv + 1)
    return xv**bv * (Bv * math.cos(u) - Av * math.sin(u))


ok = True
for bv in (0.5, 1.0, 2.0):
    for Bv in (-2.0, 0.0, 3.0):
        ok &= abs(dydx(bv, 1.0, Bv, 1e-8)) < 1e-3
check("Q7 b>0: y -> 1, y' -> 0 for every B (non-unique)", ok)
check("Q7 b = 0: y' -> B, so B = 0 forced (unique)", abs(dydx(0.0, 1.0, 2.0, 1e-9) - 2.0) < 1e-6)
check("Q7 -1/2 < b < 0: B = 0 gives y' -> 0, B != 0 diverges",
      abs(dydx(-0.3, 1.0, 0.0, 1e-12)) < 1e-3 and abs(dydx(-0.3, 1.0, 0.1, 1e-12)) > 1e2)
check("Q7 b = -1/2: y' -> -2 (no solution)", abs(dydx(-0.5, 1.0, 0.0, 1e-12) + 2) < 1e-6)
check("Q7 -1 < b < -1/2: y' unbounded (no solution)", abs(dydx(-0.7, 1.0, 0.0, 1e-12)) > 1e2)

# ---------------------------------------------------------------- Q8 two Mobius maps generate A4
Om = sp.exp(sp.I * sp.pi / 3)
check("Q8 Omega^2 - Omega + 1 = 0", sp.simplify(sp.expand_complex(Om**2 - Om + 1)) == 0)
zpts = [0, 1, sp.expand_complex(Om**2), sp.expand_complex(-Om)]
Rm = lambda z: sp.expand_complex(Om**2 * z)
Tm = lambda z: sp.simplify(sp.expand_complex((Om * z + Om**2) / (2 * Om**2 * z + 1)))


def perm_of(m):
    out = []
    for z in zpts:
        img = m(z)
        idx = [i for i, w2 in enumerate(zpts) if sp.simplify(sp.expand_complex(img - w2)) == 0]
        out.append(idx[0] if idx else None)
    return tuple(out)


pR, pT = perm_of(Rm), perm_of(Tm)
check(f"Q8 R permutes the points: {pR} (z0 fixed, z1->z2->z3->z1)", pR == (0, 2, 3, 1))
check(f"Q8 T permutes the points: {pT} (z1 fixed, z0->z2->z3->z0)", pT == (2, 1, 3, 0))
# group generated, as permutations and as Mobius matrices
def compose(p1, p2):        # p1 after p2
    return tuple(p1[p2[i]] for i in range(4))


grp = {(0, 1, 2, 3)}
frontier = [(0, 1, 2, 3)]
while frontier:
    g = frontier.pop()
    for h in (pR, pT):
        n = compose(h, g)
        if n not in grp:
            grp.add(n); frontier.append(n)


def parity(p):
    return sum(1 for i, j in itertools.combinations(range(4), 2) if p[i] > p[j]) % 2


check("Q8 group generated has order 12", len(grp) == 12)
check("Q8 it is exactly the even permutations (A4)", all(parity(p) == 0 for p in grp))
om = complex(math.cos(math.pi / 3), math.sin(math.pi / 3))
MR = np.array([[om**2, 0], [0, 1]])
MT = np.array([[om, om**2], [2 * om**2, 1]])


def normm(M):
    M = M / np.sqrt(np.linalg.det(M))
    return M if (M[0, 0].real, M[0, 0].imag) >= (0, 0) else -M


mats = [normm(np.eye(2, dtype=complex))]
front = list(mats)
while front and len(mats) < 100:
    g = front.pop()
    for h in (MR, MT):
        n = normm(h @ g)
        if not any(np.allclose(n, m2) or np.allclose(n, -m2) for m2 in mats):
            mats.append(n); front.append(n)
check("Q8 the Mobius maps generated by R and T form a group of order 12", len(mats) == 12)

# ---------------------------------------------------------------- Q9 matrix exponential
Am = sp.Matrix([[-3, -1], [8, 3]])
check("Q9 A^2 = I", Am**2 == sp.eye(2))
F = sp.eye(2) * sp.cosh(t) + Am * sp.sinh(t)
from scipy.linalg import expm
check("Q9 F = exp(tA) = I cosh t + A sinh t (t = -1.3, 0.4, 2.1)",
      all(np.allclose(expm(np.array([[-3.0, -1.0], [8.0, 3.0]]) * tv),
                      np.array(F.subs(t, tv).evalf(), dtype=float), atol=1e-10) for tv in (-1.3, 0.4, 2.1)))
check("Q9 F^-1 = I cosh t - A sinh t", sp.simplify(F * (sp.eye(2) * sp.cosh(t) - Am * sp.sinh(t))) == sp.eye(2))
check("Q9 dF/dt = FA", sp.simplify(F.diff(t) - F * Am) == sp.zeros(2))
alp, bet = sp.symbols("alpha beta")
rsol = sp.Matrix([alp * sp.cosh(t) + (3 * alp + bet) * sp.sinh(t), bet * sp.cosh(t) - (8 * alp + 3 * bet) * sp.sinh(t)])
check("Q9 r(t) solves dr/dt + A r = 0 with r(0) = (alpha, beta)",
      sp.simplify(rsol.diff(t) + Am * rsol) == sp.zeros(2, 1) and rsol.subs(t, 0) == sp.Matrix([alp, bet]))
check("Q9 r = F^-1 r(0)", sp.simplify((sp.eye(2) * sp.cosh(t) - Am * sp.sinh(t)) * sp.Matrix([alp, bet]) - rsol) == sp.zeros(2, 1))

# ---------------------------------------------------------------- Q10 lines and planes
bp = sp.symbols("b")
n1, n2 = sp.Matrix([1, 1, bp]), sp.Matrix([bp, bp, 1])
cr = n1.cross(n2)
check("Q10 n1 x n2 = (1-b^2)(1,-1,0)", sp.simplify(cr - (1 - bp**2) * sp.Matrix([1, -1, 0])) == sp.zeros(3, 1))
check("Q10 b = 1 and b = -1: the two planes coincide",
      all(sp.Matrix([[1, 1, bv, bv + 2], [bv, bv, 1, 2 * bv + 1]]).rank() == 1 for bv in (1, -1)))
pt = sp.Matrix([1, 1, 1])
check("Q10 (1,1,1) lies on both planes for every b",
      sp.simplify(pt.dot(n1) - (bp + 2)) == 0 and sp.simplify(pt.dot(n2) - (2 * bp + 1)) == 0)
check("Q10 a.u = 0 for a = (1,1,1), u = (1,-1,0)", pt.dot(sp.Matrix([1, -1, 0])) == 0)
cq, dq, mu = sp.symbols("c d mu")
e1 = mu + dq * mu + bp * cq - (bp + 2)
e2 = bp * mu + bp * dq * mu + cq - (2 * bp + 1)
check("Q10 eliminating mu(1+d): consistency iff (b^2-1)(c-1) = 0",
      sp.expand((bp * e1 - e2) - ((bp**2 - 1) * (cq - 1))) == 0)
ok = True
for bv in (-1, 1, 2, sp.Rational(1, 2)):
    for cv in (1, 3):
        for dv in (-1, 0, 2):
            sol = sp.solve([e1.subs({bp: bv, cq: cv, dq: dv}), e2.subs({bp: bv, cq: cv, dq: dv})], [mu], dict=True)
            # count points: infinite if both equations vanish identically in mu
            E1, E2 = e1.subs({bp: bv, cq: cv, dq: dv}), e2.subs({bp: bv, cq: cv, dq: dv})
            if sp.expand(E1) == 0 and sp.expand(E2) == 0:
                npts = "inf"
            else:
                npts = len(sol)
            predicted_one = (dv != -1) and ((bv**2 - 1) * (cv - 1) == 0)
            ok &= (npts == 1) == predicted_one
check("Q10 exactly one point iff d != -1 and (b = +-1 or c = 1) (grid)", ok)

# ---------------------------------------------------------------- Q11 the lift and the tile
M, m, g, h = sp.symbols("M m g h", positive=True)
Tc, al_ = sp.symbols("T a_l")
sol11 = sp.solve([(M - m) * al_ - (Tc - (M - m) * g), M * al_ - (M * g - Tc)], [Tc, al_], dict=True)[0]
acc_lift = sol11[al_]                          # lift (mass M - m after the tile leaves) accelerates upwards
check("Q11 Newton's laws for lift (M-m) and counterweight (M): a = mg/(2M-m)", sp.simplify(acc_lift - m * g / (2 * M - m)) == 0)
rel = g + acc_lift
tt = sp.sqrt(2 * h / rel)
check("Q11 lift acceleration mg/(2M-m); relative acceleration 2Mg/(2M-m)", sp.simplify(rel - 2 * M * g / (2 * M - m)) == 0)
check("Q11 fall time t = sqrt((2M-m)h/(Mg))", sp.simplify(tt**2 - (2 * M - m) * h / (M * g)) == 0)
check("Q11 the printed sqrt(2(M-m)h/(Mg)) differs from it (by m h/(Mg) in t^2)",
      sp.simplify((2 * M - m) * h / (M * g) - 2 * (M - m) * h / (M * g) - m * h / (M * g)) == 0)
Vl = acc_lift * tt
w = g * tt
mom = (M - m) * Vl + M * Vl - m * w                  # 'momentum' along the cable (lift up, counterweight down)
check("Q11 total momentum along the cable is zero just before impact, so all at rest after", sp.simplify(mom) == 0)
KE = sp.Rational(1, 2) * (2 * M - m) * Vl**2 + sp.Rational(1, 2) * m * w**2
check("Q11 kinetic energy lost = mgh", sp.simplify(KE - m * g * h) == 0)
# simulation with numbers
Mv, mv, gv, hv = 50.0, 3.0, 9.8, 2.5
a_l = mv * gv / (2 * Mv - mv)
tsim = math.sqrt(2 * hv / (gv + a_l))
check("Q11 numeric (M=50,m=3,h=2.5): t from kinematics matches formula",
      abs(tsim - math.sqrt((2 * Mv - mv) * hv / (Mv * gv))) < 1e-12)

# ---------------------------------------------------------------- Q12 lamina on two pegs
ok = True
for _ in range(200):
    av, bv = random.uniform(0.5, 3), random.uniform(0.5, 3)
    th_ = random.uniform(0.05, math.pi / 2 - 0.05)
    s, c = math.sin(th_), math.cos(th_)
    dv = (bv * c - av * s) / math.cos(2 * th_) if abs(math.cos(2 * th_)) > 1e-3 else None
    if dv is None or dv <= 0:
        continue
    pdist, qdist = dv * s, dv * c          # corner-to-peg distances along the 2a and 2b sides
    if not (0 < pdist < 2 * av and 0 < qdist < 2 * bv):
        continue
    e1 = np.array([-s, c]); e2 = np.array([c, s])      # 2a side up-left, 2b side up-right (angle theta)
    P1, P2, G = pdist * e1, qdist * e2, av * e1 + bv * e2
    ok &= abs(P1[1] - P2[1]) < 1e-12 and abs(np.linalg.norm(P1 - P2) - dv) < 1e-12
    K = P1 + qdist * e2                                # meet of the two normal reactions
    ok &= abs(K[0] - G[0]) < 1e-12                     # weight passes through it: three-force equilibrium
    ok &= (pdist < av) == (qdist < bv)
check("Q12 with p = d sin, q = d cos and b cos - a sin = d cos 2theta: pegs level, d apart, forces concurrent; p<a iff q<b", ok)
ok = True
for _ in range(200):     # the moment condition gives back the stated relation
    av, bv, dv = random.uniform(0.5, 3), random.uniform(0.5, 3), random.uniform(0.5, 3)
    th_ = random.uniform(0.05, 1.5)
    s, c = math.sin(th_), math.cos(th_)
    ok &= abs(((dv * c - bv) * c - (dv * s - av) * s) - (dv * math.cos(2 * th_) - (bv * c - av * s))) < 1e-12
check("Q12 (q-b)cos = (p-a)sin with p = d sin, q = d cos is b cos - a sin = d cos 2theta", ok)

# ---------------------------------------------------------------- Q13 dynamically equivalent systems
aq = sp.symbols("a", positive=True)
s_ = sp.symbols("s")
mrod = sp.symbols("m", positive=True)
I_rod = sp.integrate((mrod / (2 * aq)) * s_**2, (s_, -aq, aq))
check("Q13 rod: masses m/6, 2m/3, m/6 give the same MI about the perpendicular axis",
      sp.simplify(I_rod - 2 * (mrod / 6) * aq**2) == 0)
Mq = sp.symbols("M", positive=True)
pts = [((sx, sy), Mq / 36) for sx in (-1, 1) for sy in (-1, 1)] + \
      [((sx, 0), Mq / 9) for sx in (-1, 1)] + [((0, sy), Mq / 9) for sy in (-1, 1)] + [((0, 0), 4 * Mq / 9)]
bq2 = sp.symbols("b", positive=True)
check("Q13 lamina particle masses total M", sp.simplify(sum(mm for _, mm in pts) - Mq) == 0)
# compare second moments of the lamina [-a,a]x[-b,b] and the particle system: sum x^2, y^2, xy
u_, v_ = sp.symbols("u v")
dens = Mq / (4 * aq * bq2)
lam = {k_: sp.integrate(sp.integrate(dens * e_, (u_, -aq, aq)), (v_, -bq2, bq2))
       for k_, e_ in (("xx", u_**2), ("yy", v_**2), ("xy", u_ * v_), ("x", u_), ("y", v_))}
par = {"xx": sum(mm * (sx * aq) ** 2 for (sx, sy), mm in pts), "yy": sum(mm * (sy * bq2) ** 2 for (sx, sy), mm in pts),
       "xy": sum(mm * sx * sy * aq * bq2 for (sx, sy), mm in pts), "x": sum(mm * sx * aq for (sx, sy), mm in pts),
       "y": sum(mm * sy * bq2 for (sx, sy), mm in pts)}
check("Q13 lamina and 9-particle system have equal first and second moments (so equal MI about every axis)",
      all(sp.simplify(lam[k_] - par[k_]) == 0 for k_ in lam))
# square of side 2a about a diagonal y = x: distance^2 = (x - y)^2 / 2
Idiag = sum(mm * ((sx - sy) * aq) ** 2 / 2 for (sx, sy), mm in pts)
check("Q13 square lamina about a diagonal: Ma^2/3", sp.simplify(Idiag.subs(bq2, aq) - Mq * aq**2 / 3) == 0)
lamdiag = sp.integrate(sp.integrate(Mq / (4 * aq**2) * (u_ - v_) ** 2 / 2, (u_, -aq, aq)), (v_, -aq, aq))
check("Q13 direct integration agrees: Ma^2/3", sp.simplify(lamdiag - Mq * aq**2 / 3) == 0)
m1, m2, m3 = sp.symbols("m1 m2 m3")
kden = mrod / (2 * aq**2)                    # density k s on [0, 2a] with total mass m
mom0 = sp.integrate(kden * s_, (s_, 0, 2 * aq))
mom1 = sp.integrate(kden * s_**2, (s_, 0, 2 * aq))
mom2 = sp.integrate(kden * s_**3, (s_, 0, 2 * aq))
sol = sp.solve([m1 + m2 + m3 - mom0, m2 * aq + m3 * 2 * aq - mom1, m2 * aq**2 + m3 * 4 * aq**2 - mom2], [m1, m2, m3])
check("Q13 non-uniform rod: centre of mass 4a/3 from the light end", sp.simplify(mom1 / mom0 - 4 * aq / 3) == 0)
check("Q13 non-uniform rod: m1 = 0, m2 = 2m/3, m3 = m/3", sol == {m1: 0, m2: 2 * mrod / 3, m3: mrod / 3})

# ---------------------------------------------------------------- Q14 string over the table edge
thq = sp.symbols("theta")
Tq = 3 * sp.Symbol("m") * sp.Symbol("g") * sp.sin(thq)
mv_, gv_ = sp.Symbol("m"), sp.Symbol("g")
v2 = 2 * gv_ * sp.Symbol("a") * sp.sin(thq)
check("Q14 radial equation: T - mg sin = m v^2/a gives T = 3mg sin theta",
      sp.simplify(Tq - mv_ * gv_ * sp.sin(thq) - mv_ * v2 / sp.Symbol("a")) == 0)
Fmag = lambda tv: 3 * math.sin(tv) * math.sqrt((math.cos(tv) - 1) ** 2 + math.sin(tv) ** 2)    # in units of mg
grid = np.linspace(0, math.pi, 200001)
vals = np.array([Fmag(tv) for tv in grid[::10]])
check("Q14 max |force on edge| over 0..pi = 8/sqrt3 mg", abs(vals.max() - 8 / math.sqrt(3)) < 1e-6)
check("Q14 the maximum is at cos theta = -1/3 (theta = 109.47 deg)",
      abs(grid[::10][vals.argmax()] - math.acos(-1 / 3)) < 1e-3)
check("Q14 |F| = 6mg sin theta sin(theta/2)",
      all(abs(Fmag(tv) - 6 * math.sin(tv) * math.sin(tv / 2)) < 1e-12 for tv in np.linspace(0, math.pi, 50)))

# ---------------------------------------------------------------- Q15 the semicircle
pi = sp.pi
p_one = 2 * (2 / (pi + 2)) * (pi / (pi + 2))
check("Q15 P(exactly one on diameter) = 4 pi/(pi+2)^2", sp.simplify(p_one - 4 * pi / (pi + 2) ** 2) == 0)
EA1 = sp.Rational(1, 2) * sp.Rational(1, 2) * (2 / pi)
xq = sp.symbols("x")
EA2 = sp.integrate(sp.Rational(1, 2) * sp.sin(xq) * 2 * (pi - xq) / pi**2, (xq, 0, pi))
check("Q15 (i) E(A | one on diameter) = 1/(2pi)", sp.simplify(EA1 - 1 / (2 * pi)) == 0)
check("Q15 (ii) E(A | none on diameter) = 1/pi", sp.simplify(EA2 - 1 / pi) == 0)
EA = p_one * EA1 + (pi / (pi + 2)) ** 2 * EA2
check("Q15 E(A) = 1/(2+pi)", sp.simplify(EA - 1 / (2 + pi)) == 0)
Nmc = 2_000_000
L = math.pi + 2


def sample_pts(n):
    s = rng.uniform(0, L, n)
    onarc = s < math.pi
    xx = np.where(onarc, np.cos(s), s - math.pi - 1)
    yy = np.where(onarc, np.sin(s), 0.0)
    return xx, yy, onarc


x1, y1, a1 = sample_pts(Nmc)
x2, y2, a2 = sample_pts(Nmc)
area = 0.5 * np.abs(x1 * y2 - x2 * y1)
one = a1 ^ a2
check(f"Q15 Monte Carlo P(one on diameter) = {one.mean():.4f} vs {4 * math.pi / L**2:.4f}",
      abs(one.mean() - 4 * math.pi / L**2) < 0.002)
check(f"Q15 Monte Carlo E(A | one) = {area[one].mean():.4f} vs {1 / (2 * math.pi):.4f}", abs(area[one].mean() - 1 / (2 * math.pi)) < 0.002)
check(f"Q15 Monte Carlo E(A | none) = {area[a1 & a2].mean():.4f} vs {1 / math.pi:.4f}", abs(area[a1 & a2].mean() - 1 / math.pi) < 0.002)
check(f"Q15 Monte Carlo E(A) = {area.mean():.4f} vs {1 / L:.4f}", abs(area.mean() - 1 / L) < 0.002)

# ---------------------------------------------------------------- Q16 quality control
def dist_after(n, Nn, p):
    """Exact distribution of the number of faulty widgets after quality control."""
    out = [0.0] * (Nn + n + 1)
    for s in range(n + 1):
        ps = math.comb(n, s) * p**s * (1 - p) ** (n - s)
        if s >= 2:
            out[0] += ps
            continue
        for j in range(Nn + 1):
            out[s + j] += ps * math.comb(Nn, j) * p**j * (1 - p) ** (Nn - j)
    return out


def formula(k, n, Nn, p):
    return (Nn + 1 + k * (n - 1)) * math.factorial(Nn) / (math.factorial(Nn - k + 1) * math.factorial(k)) \
        * p**k * (1 - p) ** (Nn + n - k)


ok_k = ok_top = ok_E = True
k0_note = True
for n in (2, 3, 5, 8):
    for Nn in (1, 4, 10):
        for p in (0.05, 0.3, 0.7):
            d = dist_after(n, Nn, p)
            ok_k &= all(abs(d[k] - formula(k, n, Nn, p)) < 1e-12 for k in range(1, Nn + 1))
            ok_top &= abs(d[Nn + 1] - formula(Nn + 1, n, Nn, p)) < 1e-12
            ok_E &= abs(sum(k * d[k] for k in range(len(d))) - (Nn + n + p * Nn * (n - 1)) * p * (1 - p) ** (n - 1)) < 1e-12
            k0_note &= d[0] > formula(0, n, Nn, p)
check("Q16 formula correct for 1 <= k <= N (exact enumeration, 36 parameter sets)", ok_k)
check("Q16 formula also correct for k = N+1", ok_top)
check("Q16 expected number = [N+n+pN(n-1)] p (1-p)^(n-1)", ok_E)
check("Q16 formula does NOT give P(0): that also includes batches with >= 2 sample faults", k0_note)
kk, nn, NN = sp.symbols("k n N", positive=True, integer=True)
check("Q16 C(N,k) + n C(N,k-1) = [N+1+k(n-1)] N!/((N-k+1)! k!)",
      all(math.comb(Nn, k) + n * math.comb(Nn, k - 1) == (Nn + 1 + k * (n - 1)) * math.factorial(Nn)
          // (math.factorial(Nn - k + 1) * math.factorial(k)) for n in range(2, 7) for Nn in range(1, 9) for k in range(1, Nn + 2)))

if FAILS:
    print(f"{len(FAILS)} check(s) FAILED")
    sys.exit(1)
print("All checks passed.")
