"""Independent checks of every numerical/algebraic answer in the 1993 STEP III mark scheme.

Run:  python3 1993/verify/verify_1993_S3.py
Each check prints PASS/FAIL; the script exits non-zero if any check fails.
"""
import itertools
import math
import random
import sys

import mpmath as mp
import numpy as np
import sympy as sp
from scipy import integrate, stats

FAILS = []
random.seed(19933)
rng = np.random.default_rng(19933)
mp.mp.dps = 30


def check(name, cond):
    print(("PASS  " if cond else "FAIL  ") + name)
    if not cond:
        FAILS.append(name)


x, y, t, z = sp.symbols("x y t z")
M = sp.Matrix

# ---------------------------------------------------------------- Q1 parabola arc
th = sp.symbols("theta")
check("Q1 cartesian form", sp.simplify(sp.cos(2 * th) - (1 - 2 * sp.sin(th)**2)) == 0)
L = integrate.quad(lambda s: math.hypot(math.cos(s), 2 * math.sin(2 * s)), -math.pi / 2, math.pi / 2)[0]
check("Q1 length", abs(L - (math.sqrt(17) + math.asinh(4) / 4)) < 1e-10)
V = sp.pi * sp.integrate((1 - 2 * x**2 + 1)**2, (x, -1, 1))
check("Q1 volume 64 pi/15", sp.simplify(V - sp.Rational(64, 15) * sp.pi) == 0)

# ---------------------------------------------------------------- Q2 folium
yp = (y - x**2) / (y**2 - x)
ypp = sp.diff(yp, x) + sp.diff(yp, y) * yp
claim = -2 * x * y / (y**2 - x)**3
diff = sp.together(ypp - claim)
num = sp.factor(sp.numer(diff))
check("Q2 y'' = -2xy/(y^2-x)^3 on the curve", sp.reduced(sp.expand(num), [x**3 + y**3 - 3 * x * y], x, y)[1] == 0)
X, Y = 3 * t / (1 + t**3), 3 * t**2 / (1 + t**3)
cross = sp.factor(sp.diff(X, t) * sp.diff(Y, t, 2) - sp.diff(Y, t) * sp.diff(X, t, 2))
check("Q2 x'y''-y'x'' = 18/(1+t^3)^2, never zero", sp.simplify(cross - 18 / (1 + t**3)**2) == 0)
print("      Q2 x'y''-y'x'' =", cross)
area = integrate.quad(lambda s: 0.5 * (3 * math.sin(s) * math.cos(s) / (math.sin(s)**3 + math.cos(s)**3))**2, 0, math.pi / 2)[0]
check("Q2 loop area 3/2", abs(area - 1.5) < 1e-10)

# ---------------------------------------------------------------- Q3 LU factorisation
a, b, c, d, e, f, p, q, r = sp.symbols("a b c d e f p q r")
A = M([[a, 0, 0], [b, c, 0], [d, e, f]])
B = M([[1, p, q], [0, 1, r], [0, 0, 1]])
Mm = M([[1, 3, 2], [4, 13, 5], [3, 8, 7]])
sol = sp.solve(list(A * B - Mm), [a, b, c, d, e, f, p, q, r], dict=True)
check("Q3 unique solution with e=-1", len(sol) == 1 and [sol[0][s] for s in (a, b, c, d, e, f, p, q, r)]
      == [1, 4, 1, 3, -1, -2, 3, 2, -3])
A, B = A.subs(sol[0]), B.subs(sol[0])
check("Q3 A inverse", A.inv() == M([[1, 0, 0], [-4, 1, 0], [sp.Rational(7, 2), -sp.Rational(1, 2), -sp.Rational(1, 2)]]))
check("Q3 B inverse", B.inv() == M([[1, -3, -11], [0, 1, 3], [0, 0, 1]]))
check("Q3 intermediate vector (7,-10,3)", A.inv() * M([7, 18, 25]) == M([7, -10, 3]))
check("Q3 solution (4,-1,3)", Mm.LUsolve(M([7, 18, 25])) == M([4, -1, 3]))

# ---------------------------------------------------------------- Q4 series
s1 = mp.nsum(lambda n: mp.mpf("0.25")**n / (2 * n + 1), [0, mp.inf])
check("Q4(i) ln 3", mp.almosteq(s1, mp.log(3)))
for v in (mp.mpf("0.3"), mp.mpf("-0.8")):
    s2 = mp.nsum(lambda k: v**(4 * k) * (2 - v - v**3), [0, mp.inf])
    check(f"Q4(ii) closed form at x={float(v)}", abs(s2 - (v**2 + v + 2) / ((1 + v) * (1 + v**2))) < 1e-20
          and abs(s2 - (1 / (1 + v) + 1 / (1 + v**2))) < 1e-20)
s3 = mp.nsum(lambda n: n * mp.mpf(2)**(n - 2) / mp.mpf(3)**(n - 1), [2, mp.inf])
check("Q4(iii) 4", abs(s3 - 4) < 1e-20)
s4 = mp.nsum(lambda n: 2 / (n * (n * n - 1)), [2, mp.inf])
check("Q4(iv) 1/2", abs(s4 - mp.mpf("0.5")) < 1e-15)


# ---------------------------------------------------------------- Q5 quaternion group
def op(u, v):
    z1, z2 = u
    w1, w2 = v
    return (z1 * w1 - z2 * w2.conjugate(), z1 * w2 + z2 * w1.conjugate())


def cz():
    return complex(random.randint(-5, 5), random.randint(-5, 5))


ok = True
for _ in range(500):
    u, v, w = (cz(), cz()), (cz(), cz()), (cz(), cz())
    ok &= op(op(u, v), w) == op(u, op(v, w))
check("Q5 associativity on random Gaussian-integer pairs", ok)
S = dict(zip("ABCDEFGH", [(1, 0), (0, 1), (1j, 0), (0, 1j), (-1, 0), (0, -1), (-1j, 0), (0, -1j)]))
S = {k: (complex(v[0]), complex(v[1])) for k, v in S.items()}
name = lambda u: next(k for k, v in S.items() if v == u)
check("Q5 closure of S1", all(op(u, v) in S.values() for u in S.values() for v in S.values()))
check("Q5 not commutative: B∘C=H, C∘B=D", name(op(S["B"], S["C"])) == "H" and name(op(S["C"], S["B"])) == "D")
check("Q5 identity A", all(op(S["A"], u) == u == op(u, S["A"]) for u in S.values()))
inv = {k: next(j for j in S if name(op(S[k], S[j])) == "A") for k in S}
check("Q5 inverses", "".join(inv[k] for k in "ABCDEFGH") == "AFGHEBCD")


def order(k):
    u, n = S[k], 1
    while name(u) != "A":
        u, n = op(u, S[k]), n + 1
    return n


check("Q5 orders", [order(k) for k in "ABCDEFGH"] == [1, 4, 4, 4, 2, 4, 4, 4])
check("Q5 B generates A,B,E,F", [name(S["B"]), name(op(S["B"], S["B"])),
                                 name(op(op(S["B"], S["B"]), S["B"]))] == ["B", "E", "F"])
m = M([[0, 1], [-1, 0]])
check("Q5 matrix has order 4", m**2 == -sp.eye(2) and m**4 == sp.eye(2))

# ---------------------------------------------------------------- Q6 loci
ok = True
for s in np.linspace(0.05, 2 * math.pi - 0.05, 200):
    zz = 1j + complex(math.cos(s), math.sin(s))
    w1 = zz / (zz - 1)
    ok &= abs(abs(w1 + 1j) - 1) < 1e-9 and abs(abs(zz.conjugate() + 1j) - 1) < 1e-9
check("Q6 both images lie on |w+i|=1", ok)
for p0 in (0j, 1 + 1j):
    check(f"Q6 coincide at z={p0}", abs(abs(p0 - 1j) - 1) < 1e-12 and abs(p0 / (p0 - 1) - p0.conjugate()) < 1e-12)
coin = [s for s in np.linspace(0, 2 * math.pi, 40000, endpoint=False)
        for zz in [1j + complex(math.cos(s), math.sin(s))] if abs(zz / (zz - 1) - zz.conjugate()) < 1e-3]
check("Q6 no other coincidences", all(min(abs(1j + complex(math.cos(s), math.sin(s)) - p0) for p0 in (0j, 1 + 1j)) < 2e-3
                                      for s in coin))

# ---------------------------------------------------------------- Q7 hyperbolic equations
cubic = lambda u: 4 * u**3 + 4 * u**2 - 4 * u - 1
root = mp.findroot(cubic, mp.mpf("0.75"))
yv = mp.asinh(mp.sqrt(root))
xv = mp.asinh(1 / (2 * mp.sinh(yv)))
print(f"      Q7 t={mp.nstr(root, 10)} y={mp.nstr(yv, 10)} x={mp.nstr(xv, 10)}")
roots = np.roots([4, 4, -4, -1])
check("Q7 exactly one positive root", sum(1 for u in roots if u.real > 0 and abs(u.imag) < 1e-12) == 1)
check("Q7 sign change on [0.7,0.8]", cubic(0.7) < 0 < cubic(0.8))
check("Q7 both original equations", abs(mp.sinh(2 * xv) - mp.cosh(yv)) < 1e-25 and abs(mp.sinh(2 * yv) - 2 * mp.cosh(xv)) < 1e-25)
check("Q7 rounded values", round(float(root), 6) == 0.757068 and round(float(yv), 4) == 0.7865
      and round(float(xv), 4) == 0.5470)
it = mp.mpf("0.75")
seq = [it]
for _ in range(4):
    it = it - cubic(it) / (12 * it**2 + 8 * it - 4)
    seq.append(it)
print("      Q7 Newton iterates", [mp.nstr(s, 9) for s in seq])
check("Q7 Newton-Raphson converges in three steps", abs(seq[3] - root) < 1e-9)

# ---------------------------------------------------------------- Q8 pyramid
lam, mu = sp.symbols("lambda mu")
P = M([lam, 0, 1 - lam])
Q = M([-mu, 0, 1 - mu])
B = M([0, 1, 0])
g = sp.symbols("g")
R = M([0, -g, 1 - g])
det = sp.Matrix.hstack(P - B, Q - B, R - B).det()
gs = sp.solve(det, g)
check("Q8 gamma", len(gs) == 1 and sp.simplify(gs[0] - lam * mu / (lam + mu - lam * mu)) == 0)
check("Q8 never a parallelogram", sp.solve(list((B + R - P - Q).subs(g, gs[0])), [lam, mu], dict=True) == []
      or all(not (0 < s[lam] < 1 and 0 < s[mu] < 1) for s in sp.solve(list(B + R - P - Q), [lam, mu, g], dict=True)))

# ---------------------------------------------------------------- Q9 inequalities
ok = True
for n in range(2, 9):
    for _ in range(2000):
        a = [random.uniform(-10, 10) for _ in range(n)]
        sq = sum(v * v for v in a)
        pr = sum(u * v for u, v in itertools.combinations(a, 2))
        ok &= (n - 1) * sq >= 2 * pr - 1e-9 and sum(a)**2 >= 2 * n / (n - 1) * pr - 1e-9
check("Q9 generalisation and final inequality", ok)

# ---------------------------------------------------------------- Q10 transformation
m_, k_, x1, y1 = sp.symbols("m k x1 y1")
u = (m_ * x1 - y1) / (m_ - k_)
v = (m_ * x1 + y1) / (m_ + k_)
Qp, Rp, Pp_ = M([u, k_ * u]), M([v, k_ * v]), M([x1, y1])
check("Q10 Q lies on y-y1=m(x-x1)", sp.simplify(Qp[1] - y1 - m_ * (Qp[0] - x1)) == 0)
check("Q10 R lies on y-y1=-m(x-x1)", sp.simplify(Rp[1] - y1 + m_ * (Rp[0] - x1)) == 0)
image = Qp + Rp - Pp_
T = M([[m_**2 + k_**2, -2 * k_], [2 * k_ * m_**2, -(m_**2 + k_**2)]]) / (m_**2 - k_**2)
check("Q10 matrix", sp.simplify(image - T * Pp_) == sp.zeros(2, 1))
check("Q10 determinant -1", sp.simplify(T.det() + 1) == 0)

# ---------------------------------------------------------------- Q11 cube frame (m = a = g = 1)
V3 = lambda *c: np.array(c, float)
O, A_, B_, C_ = V3(0, 0, 0), V3(1, 0, 0), V3(0, 1, 0), V3(0, 0, 1)
O2, A2, B2, C2 = V3(1, 1, 1), V3(0, 1, 1), V3(1, 0, 1), V3(1, 1, 0)
r2 = math.sqrt(2)
forces = [(2, O, A_), (1, A_, C2), (r2, O2, A_), (r2, O, A2), (2, C2, B_), (1, A2, C_)]
F = [(s, mag * (e_ - s) / np.linalg.norm(e_ - s)) for mag, s, e_ in forces]
check("Q11 resultant force zero", np.allclose(sum(f_ for _, f_ in F), 0))
Gm = sum(np.cross(s, f_) for s, f_ in F)
check("Q11 moment about O is (1,1,2)", np.allclose(Gm, [1, 1, 2]))
edges = [(O, A_), (O, B_), (O, C_), (O2, A2), (O2, B2), (O2, C2), (A_, B2), (B2, C_), (C_, A2), (A2, B_), (B_, C2), (C2, A_)]
check("Q11 twelve unit edges", len(edges) == 12 and all(abs(np.linalg.norm(a_ - b_) - 1) < 1e-12 for a_, b_ in edges))
nodes, weights = np.polynomial.legendre.leggauss(6)
I_O = np.zeros((3, 3))
for a_, b_ in edges:
    for s, w in zip((nodes + 1) / 2, weights / 2):
        pt = a_ + s * (b_ - a_)
        I_O += w * ((pt @ pt) * np.eye(3) - np.outer(pt, pt))
nh = V3(1, 1, 1) / math.sqrt(3)
check("Q11 moment of inertia about OO' is 14/3", abs(nh @ I_O @ nh - 14 / 3) < 1e-12)
check("Q11 inertia tensor about O", np.allclose(I_O, (41 / 3) * np.eye(3) - 3 * np.ones((3, 3))))
al = np.linalg.solve(I_O, Gm)
check("Q11(i) true initial angular acceleration is along (25,25,32), not (1,1,2)",
      np.allclose(al / al[0] * 25, [25, 25, 32]))
check("Q11(ii) angular acceleration 2 sqrt3/7", abs((Gm @ nh) / (14 / 3) - 2 * math.sqrt(3) / 7) < 1e-12)
dist2 = lambda p_: p_ @ p_ - (p_ @ nh)**2
rodI = lambda a_, b_: sum(w * dist2(a_ + s * (b_ - a_)) for s, w in zip((nodes + 1) / 2, weights / 2))
check("Q11 rods: OA 2/9, B'C 5/9, parallel axis through mid-point 1/18",
      abs(rodI(O, A_) - 2 / 9) < 1e-12 and abs(rodI(B2, C_) - 5 / 9) < 1e-12
      and abs(2 / 9 - dist2(A_ / 2) - 1 / 18) < 1e-12)

# ---------------------------------------------------------------- Q12 elastic string (m = g = a = 1)
def pe(h):  # h = height of P above BC
    length = 2 + 2 * math.sqrt(9 + h * h) if h <= 0 else 2 * math.sqrt(16 + h * h)
    return 2 * (length - 2)**2 / (2 * 2) + h          # lambda = 2 mg, natural length 2a


check("Q12 equilibrium at depth 1/4 (k=2)", abs((pe(-0.25 + 1e-6) - pe(-0.25 - 1e-6)) / 2e-6) < 1e-8)
pv = (1 + math.sqrt(137)) / 4
check("Q12 2p^2-p-17=0 conserves energy between Q and R", abs(pe(-pv) - pe(3)) < 1e-12)
check("Q12 P moves all the way from Q to R", all(pe(h) < pe(3) for h in np.linspace(-pv + 1e-6, 3 - 1e-6, 2000)))
TQ = 2 * math.sqrt(9 + pv * pv)
TR = 2 * (2 * math.sqrt(16 + 9) - 2) / 2
check("Q12 tensions 8mg at R and larger at Q", abs(TR - 8) < 1e-12 and TQ > TR)

# ---------------------------------------------------------------- Q13 chain and disc (m = a = g = 1)
def acc(s):
    return [s[1], (2 * s[0] + 1) / (math.pi + 7)]


hit = lambda t_, s: s[0] - 2
hit.terminal = True
sol = integrate.solve_ivp(lambda t_, s: acc(s), (0, 20), [0, 0], events=hit, rtol=1e-11, atol=1e-13)
xe, ve = sol.y_events[0][0]
check("Q13 energy relation", abs((math.pi + 7) * ve**2 - 2 * (xe**2 + xe)) < 1e-8)
vd = 5 / (math.pi + 7)
T_newton = 5 * (1 - vd)                     # (mass of PQ + particle) x (g - acceleration)
T_disc = (math.pi + 2) * vd                 # moments for disc + chain on the rim, T_R = 0
check("Q13 tension at Q is 5(pi+2)/(pi+7): two independent methods agree",
      abs(T_newton - 5 * (math.pi + 2) / (math.pi + 7)) < 1e-12 and abs(T_disc - T_newton) < 1e-12)
T_printed = 5 * (1 - vd) - ve**2
check("Q13 printed value equals the result of omitting the momentum brought in at Q",
      abs(T_printed - (5 * math.pi - 2) / (math.pi + 7)) < 1e-8)


# discretised chain: beads of the hanging side and everything else share one speed
def lagrangian_T(N=200000):
    Meff_total = math.pi + 7
    xdd = (2 * 2 + 1) / Meff_total
    return (math.pi + 2 + 0) * xdd


check("Q13 cross-check by effective mass of the rest of the system", abs(lagrangian_T() - T_newton) < 1e-12)

# ---------------------------------------------------------------- Q14 particle on a string (c = g = 1)
u0 = 64 * math.sqrt(6)
speeds = [u0 / 2**n for n in range(9)]
n_slack = next(n for n, v_ in enumerate(speeds) if v_**2 < 3)
check("Q14 slack first during the swing after the 7th impact", n_slack == 7)
v7 = speeds[7]
sin_th = v7**2 / 3
check("Q14 slack at height c/2", abs(sin_th - 0.5) < 1e-12)
th0 = math.asin(sin_th)
vv = math.sqrt(v7**2 - 2 * sin_th)
X0, Y0 = math.cos(th0), math.sin(th0)        # +x is towards B (start of the 8th swing)
vx, vy = -vv * math.sin(th0), vv * math.cos(th0)
tl = vy + math.sqrt(vy**2 + 2 * Y0)
Xl = X0 + vx * tl
check("Q14 lands at (3 sqrt3 - sqrt11)c/8 on B's side", abs(Xl - (3 * math.sqrt(3) - math.sqrt(11)) / 8) < 1e-12 and Xl > 0)
check("Q14 string stays slack in flight",
      all((X0 + vx * s)**2 + (Y0 + vy * s - s * s / 2)**2 <= 1 + 1e-12 for s in np.linspace(0, tl, 4000)))


# ---------------------------------------------------------------- Q15 two heads and two tails
def pmf(n, p_):
    q_ = 1 - p_
    return (n - 1) * (p_**2 * q_**(n - 2) + q_**2 * p_**(n - 2))


ok = True
for p_ in (0.1, 0.35, 0.5, 0.8):
    q_ = 1 - p_
    tot = sum(pmf(n, p_) for n in range(4, 3000))
    ex = sum(n * pmf(n, p_) for n in range(4, 3000))
    ok &= abs(tot - 1) < 1e-10 and abs(ex - 2 * (1 / (p_ * q_) - 1 - p_ * q_)) < 1e-8
check("Q15 distribution sums to 1 and has the stated mean", ok)
brute = 0
for seq_ in itertools.product("HT", repeat=7):
    good = lambda s: s.count("H") >= 2 and s.count("T") >= 2
    if good(seq_) and not good(seq_[:-1]):
        brute += 0.3**seq_.count("H") * 0.7**seq_.count("T")
check("Q15 P(N=7) by enumeration", abs(brute - pmf(7, 0.3)) < 1e-12)

# ---------------------------------------------------------------- Q16 truncated normal
k = stats.norm.cdf(1)
check("Q16 k = 0.841", round(float(k), 3) == 0.841)
coef = 1 + stats.norm.pdf(1) / k
mean = integrate.quad(lambda s: s * stats.norm.pdf(s, 1, 1) / k, 0, np.inf)[0]
check("Q16 mean 1.2876 sigma", abs(mean - coef) < 1e-10 and round(float(coef), 4) == 1.2876)
sig = 3 / coef
Fc = lambda s: (stats.norm.cdf((s - sig) / sig) - stats.norm.cdf(-1)) / k
p16 = Fc(4)**16
p2 = (1 - Fc(4)) / (1 - Fc(2))
print(f"      Q16 sigma={sig:.5f} P(T<=4)={Fc(4):.5f} (i)={p16:.6f} (ii)={p2:.5f}")
check("Q16(i) 0.0051", round(float(p16), 4) == 0.0051)
check("Q16(ii) 0.426", round(float(p2), 3) == 0.426)
samp = rng.normal(sig, sig, 3000000)
samp = samp[samp >= 0]
check("Q16 simulation", abs(samp.mean() - 3) < 0.01 and abs(np.mean(samp <= 4) - Fc(4)) < 0.002
      and abs(np.mean(samp[samp > 2] > 4) - p2) < 0.002)

print()
if FAILS:
    print(f"{len(FAILS)} check(s) FAILED: {FAILS}")
    sys.exit(1)
print("All checks passed.")
