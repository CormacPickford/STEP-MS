"""Independent checks of every numerical/algebraic answer in the 1992 STEP II mark scheme.

Run:  python3 1992/verify/verify_1992_S2.py
Each check prints PASS/FAIL; the script exits non-zero if any check fails.
"""
import itertools
import math
import random
import sys
from fractions import Fraction as Fr
from math import comb

import mpmath as mp
import numpy as np
import sympy as sp
from scipy import integrate, optimize

FAILS = []
random.seed(19922)
rng = np.random.default_rng(19922)
mp.mp.dps = 30


def check(name, cond):
    print(("PASS  " if cond else "FAIL  ") + name)
    if not cond:
        FAILS.append(name)


x, y, a, b, c, w, z, lam, mu, m = sp.symbols("x y a b c w z lambda mu m")
n = sp.symbols("n", positive=True)

# ---------------------------------------------------------------- Q1 limits
for name, f, L in [
    ("(i) 1", lambda k: k / (k + 1), 1),
    ("(ii) 0", lambda k: (5 * k + 1) / (k**2 - 3 * k + 4), 0),
    ("(iii) 0", lambda k: mp.sin(k) / k, 0),
    ("(iv) 1", lambda k: mp.sin(1 / k) * k, 1),
    ("(v) 2/pi", lambda k: 1 / mp.atan(k), 2 / mp.pi),
    ("(vi) 1/2", lambda k: (mp.sqrt(k + 1) - mp.sqrt(k)) / (mp.sqrt(k + 2) - mp.sqrt(k)), mp.mpf(1) / 2),
]:
    check(f"Q1 limit {name}", abs(f(mp.mpf(10) ** 12) - L) < mp.mpf("1e-9"))
k = mp.mpf(37)
check("Q1 (vi) rationalised form",
      mp.almosteq((mp.sqrt(k + 1) - mp.sqrt(k)) / (mp.sqrt(k + 2) - mp.sqrt(k)),
                  (mp.sqrt(k + 2) + mp.sqrt(k)) / (2 * (mp.sqrt(k + 1) + mp.sqrt(k)))))

# ---------------------------------------------------------------- Q2 Clairaut
line = m * x - sp.cosh(m)
check("Q2 every line y = mx - cosh m satisfies (*)",
      sp.simplify(line - (x * sp.diff(line, x) - sp.cosh(sp.diff(line, x)))) == 0)
env = x * sp.asinh(x) - sp.sqrt(1 + x**2)
p = sp.diff(env, x)
check("Q2 singular solution has y' = arsinh x", sp.simplify(p - sp.asinh(x)) == 0)
check("Q2 singular solution satisfies (*)",
      all(abs(float((env - (x * p - sp.cosh(p))).subs(x, v))) < 1e-12 for v in (-3, -0.5, 0, 1, 4)))
check("Q2 adding C != 0 to the singular solution breaks (*)",
      abs(float((env + 1 - (x * p - sp.cosh(p))).subs(x, sp.Rational(7, 10))) - 1) < 1e-12)

# ---------------------------------------------------------------- Q3 hypocycloid
phi = sp.symbols("phi", real=True)
X = 3 * sp.cos(phi) + sp.cos(3 * phi)
Y = 3 * sp.sin(phi) - sp.sin(3 * phi)
check("Q3 curve is (4cos^3, 4sin^3)",
      sp.simplify(sp.expand_trig(X - 4 * sp.cos(phi)**3)) == 0 and sp.simplify(sp.expand_trig(Y - 4 * sp.sin(phi)**3)) == 0)
ok = True
for v in np.linspace(0, 2 * math.pi, 41):
    P = 3 * np.exp(1j * v)
    B = P + 1 * np.exp(1j * (v - 4 * v))  # rotate by -4v from the line of centres
    ok &= abs(B.real - float(X.subs(phi, v))) < 1e-12 and abs(B.imag - float(Y.subs(phi, v))) < 1e-12
check("Q3 rolling model reproduces the coordinates", ok)
area = sp.integrate(sp.expand(sp.expand_trig(X * sp.diff(Y, phi))), (phi, 0, 2 * sp.pi))
check("Q3 area 6 pi (symbolic)", sp.simplify(area - 6 * sp.pi) == 0)
ts = np.linspace(0, 2 * math.pi, 20001)
px, py = 4 * np.cos(ts)**3, 4 * np.sin(ts)**3
check("Q3 area 6 pi (shoelace)", abs(0.5 * abs(np.sum(px[:-1] * py[1:] - px[1:] * py[:-1])) - 6 * math.pi) < 1e-5)

# ---------------------------------------------------------------- Q4 derivation
def D(poly):  # poly: list of coefficients, lowest first; uses only rules (i)-(iv)
    def Dpow(k):
        if k == 0:
            return sp.Integer(0)
        if k == 1:
            return sp.Integer(1)
        return sp.expand(x**(k - 1) * 1 + x * Dpow(k - 1))
    return sp.expand(sum(cf * Dpow(k) for k, cf in enumerate(poly)))


check("Q4 D x^2 = 2x, D x^3 = 3x^2", D([0, 0, 1]) == 2 * x and D([0, 0, 0, 1]) == 3 * x**2)
ok = True
for _ in range(50):
    cf = [sp.Rational(random.randint(-9, 9), random.randint(1, 5)) for _ in range(random.randint(1, 8))]
    ok &= sp.expand(D(cf) - sp.diff(sum(q * x**i for i, q in enumerate(cf)), x)) == 0
check("Q4 operator built from the rules equals d/dx on 50 random polynomials", ok)

# ---------------------------------------------------------------- Q5 SL2
y_, x_ = sp.symbols("y_ x_")
A = sp.Matrix([[w, x_], [y_, z]])
inv = sp.Matrix([[z, -x_], [-y_, w]])
check("Q5 inverse (z,-x;-y,w) when det = 1", sp.expand(A * inv - (w * z - x_ * y_) * sp.eye(2)) == sp.zeros(2))
check("Q5 Cayley-Hamilton A^2 - (w+z)A + det I = 0",
      sp.expand(A * A - (w + z) * A + (w * z - x_ * y_) * sp.eye(2)) == sp.zeros(2))
T, d_ = w + z, w * z - x_ * y_
check("Q5 A^3 = (T^2 - det)A - T det I",
      sp.expand(A**3 - ((T**2 - d_) * A - T * d_ * sp.eye(2))) == sp.zeros(2))
E = sp.Matrix([[0, -1], [1, -1]])
check("Q5 example (0,-1;1,-1) has det 1 and order exactly 3",
      E.det() == 1 and E**3 == sp.eye(2) and E != sp.eye(2) and E**2 != sp.eye(2))
vals = [Fr(i, 2) for i in range(-6, 7)]
ok3 = ok2 = True
for W, Xv, Yv, Z in itertools.product(vals, repeat=4):
    if W * Z - Xv * Yv != 1:
        continue
    M = ((W, Xv), (Yv, Z))
    mul = lambda P, Q: tuple(tuple(sum(P[i][t] * Q[t][j] for t in range(2)) for j in range(2)) for i in range(2))
    I2 = ((1, 0), (0, 1))
    M2 = mul(M, M)
    M3 = mul(M2, M)
    ok3 &= (M3 == I2 and M != I2) == (W + Z == -1)
    ok2 &= (M2 == I2 and M != I2) == (M == ((-1, 0), (0, -1)))
check("Q5 order 3 iff w+z = -1 (exhaustive half-integer search)", ok3)
check("Q5 only -I has order 2 (exhaustive half-integer search)", ok2)

# ---------------------------------------------------------------- Q6 tangency
F = lambda t: t * mp.tan(t) - mp.log(2 / mp.cos(t))
x0 = mp.findroot(F, mp.mpf("0.9"))
k0 = mp.tan(x0)
check("Q6 F(0.905) < 0 < F(0.915), so x0 = 0.91 to 2 d.p.", F(mp.mpf("0.905")) < 0 < F(mp.mpf("0.915")))
check("Q6 x0 = 0.9144, k0 = 1.298", abs(x0 - mp.mpf("0.9144")) < 5e-5 and abs(k0 - mp.mpf("1.2981")) < 5e-5)
check("Q6 ln(2 sec x0)/x0 = tan x0", mp.almosteq(mp.log(2 / mp.cos(x0)) / x0, k0))


def nroots(kk):
    xs = np.linspace(0, math.pi / 2 - 1e-6, 400001)
    g = np.log(2 / np.cos(xs)) - kk * xs
    return int(np.sum(np.sign(g[1:]) != np.sign(g[:-1])))


check("Q6 no roots for k = 0.4 and 1.29; two for k = 1.31 and 3",
      [nroots(0.4), nroots(1.29), nroots(1.31), nroots(3)] == [0, 0, 2, 2])
check("Q6 ln(2 sec x) < sec x on [0, pi/2)", all(math.log(2 / math.cos(t)) < 1 / math.cos(t) for t in np.linspace(0, 1.57, 2000)))

# ---------------------------------------------------------------- Q7 repeated roots
pa, qa, ra = 2 * a + c, a**2 + 2 * a * c, a**2 * c
check("Q7 (i) b = -2a: 4q^3 + 27r^2 = 0",
      sp.expand(4 * qa.subs(c, -2 * a)**3 + 27 * ra.subs(c, -2 * a)**2) == 0)
check("Q7 (ii) identity for roots a, a, c",
      sp.expand(sp.simplify(4 * (qa - pa**2 / 3)**3 + 27 * (2 * pa**3 / 27 - pa * qa / 3 + ra)**2)) == 0)
p_, q_, r_ = sp.symbols("p q r")
dep = sp.expand((y + p_ / 3)**3 - p_ * (y + p_ / 3)**2 + q_ * (y + p_ / 3) - r_)
check("Q7 (ii) substitution x = y + p/3",
      sp.expand(dep - (y**3 + (q_ - p_**2 / 3) * y - (2 * p_**3 / 27 - p_ * q_ / 3 + r_))) == 0)

# ---------------------------------------------------------------- Q8 integrals
def deriv_ok(F_, f_, pts):
    return all(abs(mp.diff(F_, mp.mpf(v)) - f_(mp.mpf(v))) < 1e-15 for v in pts)


check("Q8 (i)", deriv_ok(lambda t: mp.log(abs((t - 1) / (t + 1))) / 4 - 1 / (2 * (t - 1)),
                         lambda t: t / ((t - 1) * (t**2 - 1)), ["-3", "-0.4", "0.3", "2.5"]))
al = mp.atan(mp.mpf(4) / 3)
check("Q8 (ii) secant form", deriv_ok(lambda t: mp.log(abs(mp.sec(t - al) + mp.tan(t - al))) / 5,
                                      lambda t: 1 / (3 * mp.cos(t) + 4 * mp.sin(t)), ["0", "0.7", "2", "4"]))
check("Q8 (ii) half-angle form", deriv_ok(lambda t: mp.log(abs((1 + 3 * mp.tan(t / 2)) / (3 - mp.tan(t / 2)))) / 5,
                                          lambda t: 1 / (3 * mp.cos(t) + 4 * mp.sin(t)), ["0", "0.7", "2", "4"]))
check("Q8 (iii)", deriv_ok(lambda t: mp.log(abs(mp.tanh(t / 2))), lambda t: 1 / mp.sinh(t), ["-2", "-0.3", "0.5", "3"]))

# ---------------------------------------------------------------- Q9 triple products
av = sp.Matrix(sp.symbols("a1:4"))
bv = sp.Matrix(sp.symbols("b1:4"))
cv = sp.Matrix(sp.symbols("c1:4"))
nv = (bv - av).cross(cv - av)
check("Q9 n = axb + bxc + cxa", sp.expand(nv - (av.cross(bv) + bv.cross(cv) + cv.cross(av))) == sp.zeros(3, 1))
abc = sp.expand(av.dot(bv.cross(cv)))
check("Q9 a.n = a.(bxc), b.n = b.(cxa), c.n = c.(axb), all equal",
      all(sp.expand(u.dot(nv) - v) == 0 for u, v in
          [(av, abc), (bv, bv.dot(cv.cross(av))), (cv, cv.dot(av.cross(bv))), (bv, abc), (cv, abc)]))

# ---------------------------------------------------------------- Q10 loci and cross-ratio
ok = True
for alpha in (0.3, 1.0, math.pi / 2):
    centre = 0.5 + 0.5j / math.tan(alpha)
    R = 0.5 / math.sin(alpha)
    for s in np.linspace(0, 2 * math.pi, 73)[1:-1]:
        zz = centre + R * np.exp(1j * s)
        if abs(zz.imag) < 1e-6:
            continue
        arg = np.angle((zz - 1) / zz)
        ok &= abs(arg - (alpha if zz.imag > 0 else alpha - math.pi)) < 1e-9
check("Q10 (i),(ii) arcs of the circle centre 1/2 + (i/2)cot a, radius 1/(2 sin a)", ok)
check("Q10 (iii) Re z = 1/2", all(abs(abs((zz - 1) / zz) - 1) < 1e-12 for zz in 0.5 + 1j * np.linspace(-5, 5, 21)))
ok = True
for _ in range(500):
    ang = np.sort(rng.uniform(0, 2 * math.pi, 4))
    if rng.random() < 0.5:
        ang = ang[::-1]
    z1, z2, z3, z4 = (2 - 1j) + 3 * np.exp(1j * ang)
    W = (z1 - z2) * (z3 - z4) / ((z4 - z1) * (z2 - z3))
    ok &= abs(W.imag) < 1e-8 * max(1, abs(W)) and W.real < 0
check("Q10 w is real (and negative) for random cyclic quadrilaterals", ok)

# ---------------------------------------------------------------- Q11 cliff
def max_gap(V, h, g=9.81):
    def neg(th):
        u, v = V * math.cos(th), V * math.sin(th)
        d2 = v * v - 2 * g * h
        return -(2 * u * math.sqrt(d2) / g) if d2 > 0 else 0.0
    ths = np.linspace(1e-4, math.pi / 2 - 1e-4, 4001)
    th0 = ths[np.argmin([neg(t) for t in ths])]
    res = optimize.minimize_scalar(neg, bounds=(th0 - 1e-3, th0 + 1e-3), method="bounded", options={"xatol": 1e-12})
    return -res.fun


ok = True
for _ in range(30):
    h = rng.uniform(1, 40)
    V = math.sqrt(2 * 9.81 * h) * rng.uniform(1.05, 2.5)
    ok &= abs(max_gap(V, h) - (V * V - 2 * 9.81 * h) / 9.81) < 1e-6
check("Q11 greatest horizontal gap at cliff height is (V^2 - 2gh)/g", ok)
g, h, d = 9.81, 20.0, 15.0
V = math.sqrt(g * (2 * h + d))
u = math.sqrt((V * V - 2 * g * h) / 2)
vy = math.sqrt(V * V - u * u)
t2 = (vy + u) / g
x_throw = u * t2 - d
height = lambda X: vy * (X / u) - g * (X / u)**2 / 2
check("Q11 critical throw: clears the edge and arrives d beyond it",
      x_throw >= 0 and height(x_throw) >= h - 1e-9 and abs(height(x_throw + d) - h) < 1e-9)

# ---------------------------------------------------------------- Q12 wheels
def equilibria(kk):
    """Solve both wheels' moment equations with independent angles; return distinct solutions."""
    r, dd, mm, g = 1.0, 4.0, 1.0, 9.81
    lamv = mm * g * dd / (kk * r)

    def eqs(q):
        t1, t2 = q
        P1 = np.array([-r * math.sin(t1), -r * math.cos(t1)])
        P2 = np.array([dd + r * math.sin(t2), -r * math.cos(t2)])
        L = np.linalg.norm(P2 - P1)
        T = lamv * max(L - dd, 0) / dd
        e = (P2 - P1) / L
        M1 = P1[0] * T * e[1] - P1[1] * T * e[0]
        Q = P2 - np.array([dd, 0])
        M2 = -(Q[0] * T * e[1] - Q[1] * T * e[0])
        return [M1 - mm * g * r, M2 + mm * g * r]

    sols = []
    for s1 in np.linspace(-3, 3, 9):
        for s2 in np.linspace(-3, 3, 9):
            sol = optimize.root(eqs, [s1, s2], tol=1e-13)
            if np.max(np.abs(eqs(sol.x))) < 1e-8:
                q = np.mod(sol.x, 2 * math.pi)
                if not any(np.max(np.abs(np.angle(np.exp(1j * (q - o))))) < 1e-4 for o in sols):
                    sols.append(q)
    return sols


s = equilibria(0.5)
check("Q12 k = mgd/(lambda r) = 0.5: two equilibria, theta = 15 and 75 degrees, symmetric",
      len(s) == 2 and sorted(round(math.degrees(q[0]), 4) for q in s) == [15.0, 75.0] and all(abs(q[0] - q[1]) < 1e-6 for q in s))
check("Q12 k = 1.2: no equilibria", len(equilibria(1.2)) == 0)
s = equilibria(0.999999)
check("Q12 k -> 1: the two positions merge at 45 degrees", all(abs(math.degrees(q[0]) - 45) < 0.1 for q in s) and len(s) >= 1)

# ---------------------------------------------------------------- Q13 two particles
def simulate(mu_, bb, dd, e, g=9.81):
    a0 = g * (1 - mu_) / 2
    if bb >= dd:
        return True, None
    V2 = 2 * a0 * bb
    falls = bb + V2 / (2 * mu_ * g) > dd
    t1 = math.sqrt(V2) / (mu_ * g)
    t2 = 2 * e * math.sqrt(V2) / g
    return falls, t1 < t2


ok1 = ok2 = True
for _ in range(2000):
    mu_, dd, e = random.uniform(.01, .99), random.uniform(.5, 5), random.random()
    bb = random.uniform(.01, 1.9) * dd
    falls, first = simulate(mu_, bb, dd, e)
    ok1 &= falls == (mu_ < bb / (2 * dd - bb))
    if not falls and abs(e - 1 / (2 * mu_)) > 1e-9:
        ok2 &= first == (e > 1 / (2 * mu_))
check("Q13 P1 falls iff mu < b/(2d-b)", ok1)
check("Q13 P1 stops before the second bounce iff e > 1/(2 mu)", ok2)

# ---------------------------------------------------------------- Q14 pulleys
m1, m2, m3, G, T_, a1, a2, a3 = sp.symbols("m1 m2 m3 g T a1 a2 a3", positive=True)
a1, a2, a3 = sp.symbols("a1 a2 a3")
sol = sp.solve([m1 * G - T_ - m1 * a1, m2 * G - T_ - m2 * a2, m3 * G - 2 * T_ - m3 * a3, a1 + a2 + 2 * a3],
               [T_, a1, a2, a3], dict=True)[0]
D_ = m2 * m3 + m1 * m3 + 4 * m1 * m2
check("Q14 T = 4 m1 m2 m3 g / (m2m3 + m1m3 + 4m1m2)", sp.simplify(sol[T_] - 4 * m1 * m2 * m3 * G / D_) == 0)
check("Q14 a3 = g(m3(m1+m2) - 4 m1 m2)/D", sp.simplify(sol[a3] - G * (m3 * (m1 + m2) - 4 * m1 * m2) / D_) == 0)

# ---------------------------------------------------------------- Q15 random walk
def P(s):
    return Fr(sum(comb(s, h) for h in range(s + 1) if 2 * h - s in (2, 3, 4, 5)), 2**s)


check("Q15 P(5) = 3/16, P(6) = 21/64", P(5) == Fr(3, 16) and P(6) == Fr(21, 64))
check("Q15 P(2k) = C(2k+1,k-1)/4^k", all(P(2 * j) == Fr(comb(2 * j + 1, j - 1), 4**j) for j in range(1, 40)))
check("Q15 P(2k+1) = C(2k+2,k-1)/2^(2k+1)", all(P(2 * j + 1) == Fr(comb(2 * j + 2, j - 1), 2**(2 * j + 1)) for j in range(1, 40)))
allP = {s: P(s) for s in range(0, 200)}
best = max(allP.values())
check("Q15 greatest value 21/64 exactly at s = 6 and 8", best == Fr(21, 64) and [s for s, v in allP.items() if v == best] == [6, 8])
odd = {s: v for s, v in allP.items() if s % 2}
check("Q15 greatest odd value 1001/4096 at s = 13 and 15",
      max(odd.values()) == Fr(1001, 4096) and [s for s, v in odd.items() if v == max(odd.values())] == [13, 15])

# ---------------------------------------------------------------- Q16 toffees and mints
def brute(nn, mm, p):
    """Exact distribution of (N, kind) by walking every state."""
    out = {}
    states = {(nn, mm): Fr(1)}
    step = 0
    while states:
        step += 1
        nxt = {}
        for (t, s), pr in states.items():
            for kind, q in (("T", p), ("M", 1 - p)):
                left = t if kind == "T" else s
                if left == 0:
                    out[(step, kind)] = out.get((step, kind), 0) + pr * q
                else:
                    key = (t - 1, s) if kind == "T" else (t, s - 1)
                    nxt[key] = nxt.get(key, 0) + pr * q
        states = nxt
    return out


ok = True
for nn, mm, p in itertools.product(range(0, 6), range(0, 6), (Fr(1, 2), Fr(3, 10), Fr(4, 5))):
    dist = brute(nn, mm, p)
    q = 1 - p
    for N in range(min(nn, mm) + 1, nn + mm + 2):
        tT = comb(N - 1, nn) * p**(nn + 1) * q**(N - 1 - nn) if 0 <= N - 1 - nn <= mm else 0
        tM = comb(N - 1, mm) * q**(mm + 1) * p**(N - 1 - mm) if 0 <= N - 1 - mm <= nn else 0
        a_ = dist.get((N, "T"), 0)
        b_ = dist.get((N, "M"), 0)
        ok &= a_ == tT and b_ == tM
        if nn < N <= nn + mm + 1 and mm < N:
            form = 1 / (1 + Fr(comb(N - 1, mm), comb(N - 1, nn)) * (q / p)**(mm + nn + 2 - N))
            ok &= form == a_ / (a_ + b_)
check("Q16 conditional probability formula matches exact enumeration for n, m <= 5", ok)

if FAILS:
    print(f"{len(FAILS)} check(s) FAILED")
    sys.exit(1)
print("All checks passed.")
