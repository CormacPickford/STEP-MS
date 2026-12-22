"""Independent checks of every numerical/algebraic answer in the 1998 STEP II mark scheme.

Run:  python3 1998/verify/verify_1998_S2.py
Each check prints PASS/FAIL; the script exits non-zero if any check fails.
"""
import math
import sys
from fractions import Fraction as Fr

import mpmath as mp
import numpy as np
import sympy as sp
from scipy import integrate

FAILS = []
rng = np.random.default_rng(1998)


def check(name, cond):
    print(("PASS  " if cond else "FAIL  ") + name)
    if not cond:
        FAILS.append(name)


mp.mp.dps = 40
x, t, u, th, ph, lam = sp.symbols("x t u theta phi lambda", real=True)
n = sp.symbols("n", integer=True)

# ---------------------------------------------------------------- Q1
check("Q1 (n-3)^3+n^3-(n+3)^3 = n^2(n-18)-54", sp.expand((n - 3)**3 + n**3 - (n + 3)**3 - (n**2 * (n - 18) - 54)) == 0)
check("Q1 (n-6)^3+n^3-(n+6)^3 = n^2(n-36)-432", sp.expand((n - 6)**3 + n**3 - (n + 6)**3 - (n**2 * (n - 36) - 432)) == 0)
for c, label in ((3, "*"), (6, "**")):
    check(f"Q1 no integer root of ({label}) for |n| <= 10^4", not any((k - c)**3 + k**3 == (k + c)**3 for k in range(-10**4, 10**4 + 1)))
check("Q1 square factors of 54 are 1 and 9 only", [k * k for k in range(1, 8) if 54 % (k * k) == 0] == [1, 9])

# ---------------------------------------------------------------- Q2
def gbinom(a, k):
    out = Fr(1)
    for i in range(k):
        out *= (a - i) / Fr(i + 1)
    return out


S = sum(gbinom(Fr(1, 2), k) * Fr(-2, 100)**k for k in range(4))
check("Q2 four terms of (1-0.02)^(1/2) = 0.9899495", S == Fr(9899495, 10**7))
check("Q2 gives sqrt2 = 1.414214 (6 dp)", round(float(S * Fr(10, 7)), 6) == 1.414214 == round(math.sqrt(2), 6))
check("Q2 coefficients of (1+u)^(1/3): 1/3, -1/9, 5/81", [gbinom(Fr(1, 3), k) for k in (1, 2, 3)] == [Fr(1, 3), Fr(-1, 9), Fr(5, 81)])
C = sum(gbinom(Fr(1, 3), k) * Fr(3, 125)**k for k in range(4))
check("Q2 (128/125)^(1/3) series = 1.0079369 (7 dp)", round(float(C), 7) == 1.0079369)
check("Q2 gives cbrt2 = 1.259921 (6 dp)", round(float(C * Fr(10, 8)), 6) == 1.259921 == round(2**(1 / 3), 6))
C3 = sum(gbinom(Fr(1, 3), k) * Fr(3, 125)**k for k in range(3))
check("Q2 three terms are not enough (1.259920)", round(float(C3 * Fr(10, 8)), 6) != 1.259921)
check("Q2 (98/100)^(1/2) = 7 sqrt2/10", sp.simplify(sp.sqrt(sp.Rational(98, 100)) - 7 * sp.sqrt(2) / 10) == 0)

# ---------------------------------------------------------------- Q3
def b(k):
    return Fr(2 * k - 1, k * (k + 1) * (k + 2))


check("Q3 partial fractions -1/2, 3, -5/2", all(b(k) == Fr(-1, 2) / k + Fr(3) / (k + 1) - Fr(5, 2) / (k + 2) for k in range(1, 50)))
acc, ok = Fr(0), True
for N in range(1, 301):
    acc += b(N)
    ok = ok and acc == Fr(1, 2) * (Fr(3, 2) + Fr(1, N + 1) - Fr(5, N + 2))
check("Q3 formula for S_N, N=1..300", ok)
check("Q3 limit 3/4", sp.limit((sp.Rational(3, 2) + 1 / (x + 1) - 5 / (x + 2)) / 2, x, sp.oo) == sp.Rational(3, 4))
a, ok = Fr(2, 9), True
for k in range(1, 200):
    if k > 1:
        a *= Fr((k - 1) * (2 * k - 1), (k + 2) * (2 * k - 3))
    ok = ok and a == Fr(2, 9) * Fr(6 * (2 * k - 1), k * (k + 1) * (k + 2)) and a == Fr(4, 3) * b(k)
check("Q3 a_n/a_1 = 6(2n-1)/(n(n+1)(n+2))", ok)
check("Q3 sum a_n = (4/3)(3/4) = 1", abs(float(mp.nsum(lambda k: mp.mpf(4) / 3 * (2 * k - 1) / (k * (k + 1) * (k + 2)), [1, mp.inf])) - 1) < 1e-12)

# ---------------------------------------------------------------- Q4
def I(m):
    return mp.quad(lambda s: (mp.pi / 2 - s) * mp.sin((m + mp.mpf(1) / 2) * s) / mp.sin(s / 2), [0, mp.pi / 2, mp.pi])


mp.mp.dps = 25
vals = [I(m) for m in range(10)]
check("Q4 I_0 = 0 and I_1 = 4", abs(vals[0]) < 1e-18 and abs(vals[1] - 4) < 1e-18)
check("Q4 I_n - I_{n-1} = 4/n^2 (odd) or 0 (even), n=1..9",
      all(abs(vals[m] - vals[m - 1] - (mp.mpf(4) / m**2 if m % 2 else 0)) < 1e-18 for m in range(1, 10)))
check("Q4 I_n = sum_{r<=floor((n+1)/2)} 4/(2r-1)^2",
      all(abs(vals[m] - sum(mp.mpf(4) / (2 * r - 1)**2 for r in range(1, (m + 1) // 2 + 1))) < 1e-18 for m in range(10)))
mp.mp.dps = 40

# ---------------------------------------------------------------- Q5
check("Q5 3*sum_{1}^{n} 4^-i = 1 - 4^-n", all(3 * sum(Fr(1, 4**i) for i in range(1, m + 1)) == 1 - Fr(1, 4**m) for m in range(1, 30)))
smallest = 10.0
for _ in range(4000):
    m = rng.integers(1, 9)
    co = 3 * np.sqrt(rng.random(m)) * np.exp(2j * np.pi * rng.random(m))
    if rng.random() < 0.5:
        co = 3 * np.exp(2j * np.pi * rng.random(m))
    r = np.roots(np.concatenate([co[::-1], [-1]]))
    if len(r):
        smallest = min(smallest, np.abs(r).min())
r = np.roots(np.concatenate([np.full(30, 3.0), [-1]]))
check("Q5 every root of random admissible polynomials has |z| > 1/4", smallest > 0.25 and np.abs(r).min() > 0.25)

# ---------------------------------------------------------------- Q6
x1, y1 = th + sp.sin(th), 1 + sp.cos(th)
x2, y2 = th - sp.sin(th), -(1 + sp.cos(th))
g1, g2 = sp.diff(y1, th) / sp.diff(x1, th), sp.diff(y2, th) / sp.diff(x2, th)
check("Q6 gradients at pi/2: -1, 1", [g1.subs(th, sp.pi / 2), g2.subs(th, sp.pi / 2)] == [-1, 1])
check("Q6 gradients at 3pi/2: 1, -1", [g1.subs(th, 3 * sp.pi / 2), g2.subs(th, 3 * sp.pi / 2)] == [1, -1])
line = lambda X, Y: (X - th) * sp.cos(th / 2) - Y * sp.sin(th / 2)
check("Q6 (x1,y1) lies on (x-theta)cos(theta/2)=y sin(theta/2)", all(abs(float(line(x1, y1).subs(th, v))) < 1e-12 for v in np.linspace(0, 2 * math.pi, 41)))
check("Q6 that line is perpendicular to the tangent of (1)",
      all(abs(float((sp.diff(x1, th) * sp.sin(th / 2) + sp.diff(y1, th) * sp.cos(th / 2)).subs(th, v))) < 1e-12 for v in np.linspace(0.1, 6.1, 31)))
check("Q6 (x2,y2) lies on the same line", all(abs(float(line(x2, y2).subs(th, v))) < 1e-12 for v in np.linspace(0, 2 * math.pi, 41)))
check("Q6 the line has the direction of the tangent of (2)",
      all(abs(float((sp.diff(x2, th) * sp.cos(th / 2) - sp.diff(y2, th) * sp.sin(th / 2)).subs(th, v))) < 1e-12 for v in np.linspace(0, 2 * math.pi, 41)))
check("Q6 curve (1) is curve (2) shifted by (pi, 2)",
      sp.simplify(x1.subs(th, ph + sp.pi) - x2.subs(th, ph) - sp.pi) == 0 and sp.simplify(y1.subs(th, ph + sp.pi) - y2.subs(th, ph) - 2) == 0)

# ---------------------------------------------------------------- Q7
f = sp.tan(x) - x
g = 2 - 2 * sp.cos(x) - x * sp.sin(x)
h = 2 * x + x * sp.cos(2 * x) - sp.Rational(3, 2) * sp.sin(2 * x)
F = x * sp.cos(x)**sp.Rational(1, 3) / sp.sin(x)
check("Q7 f' = tan^2 x", sp.simplify(sp.diff(f, x) - sp.tan(x)**2) == 0)
check("Q7 g' = f cos x", sp.simplify(sp.diff(g, x) - f * sp.cos(x)) == 0)
check("Q7 h'(x) = g(2x)", sp.simplify(sp.diff(h, x) - g.subs(x, 2 * x)) == 0)
check("Q7 h = x(sin^2 + 3cos^2) - 3 sin cos", sp.simplify(sp.expand_trig(h - (x * (sp.sin(x)**2 + 3 * sp.cos(x)**2) - 3 * sp.sin(x) * sp.cos(x)))) == 0)
check("Q7 F'/F = -h/(3x sin cos)",
      all(abs(float((sp.diff(F, x) / F + h / (3 * x * sp.sin(x) * sp.cos(x))).subs(x, v))) < 1e-10 for v in np.linspace(0.05, 0.75, 15)))
fn = sp.lambdify(x, [f, g], "mpmath")
check("Q7 f, g > 0 on (0, pi/2)", all(min(fn(mp.pi / 2 * k / 400)) > 0 for k in range(1, 400)))
hn = sp.lambdify(x, h, "mpmath")
check("Q7 h > 0 on (0, pi/4)", all(hn(mp.pi / 4 * k / 400) > 0 for k in range(1, 400)))
dF = sp.lambdify(x, sp.diff(F, x), "mpmath")
check("Q7 F' < 0 on (0, pi/4)", all(dF(mp.pi / 4 * k / 200) < 0 for k in range(1, 201)))

# ---------------------------------------------------------------- Q8
av = sp.Matrix(sp.symbols("a1:4")); bv = sp.Matrix(sp.symbols("b1:4")); cv = sp.Matrix(sp.symbols("c1:4")); pv = sp.Matrix(sp.symbols("p1:4"))
zero = sp.zeros(3, 1)
rv = (av + bv + cv) / 3
med = lambda A, B, C: (A + sp.Rational(2, 3) * ((B + C) / 2 - A) - rv).expand() == zero
check("Q8 all three medians pass through (a+b+c)/3", med(av, bv, cv) and med(bv, cv, av) and med(cv, av, bv))
qv = (av + bv + cv - pv) / 2
lin = [(bv + cv) / 2 + (av - pv) / 2, (cv + av) / 2 + (bv - pv) / 2, (av + bv) / 2 + (cv - pv) / 2]
check("Q8 the three lines meet at (a+b+c-p)/2 (parameter 1/2)", all((v - qv).expand() == zero for v in lin))
check("Q8 r = p + (2/3)(q - p)", (pv + sp.Rational(2, 3) * (qv - pv) - rv).expand() == zero)

# ---------------------------------------------------------------- Q9
ang = {"A": 120, "B": 180, "C": 240, "D": 300, "E": 0, "F": 60}
P = {k: np.array([math.cos(math.radians(v)), math.sin(math.radians(v))]) for k, v in ang.items()}
rods = ["AB", "BC", "CD", "DE", "EF", "AF", "BD", "BE", "BF"]
M = np.zeros((12, 12)); load = np.zeros(12)
names = list(P)
for j, r in enumerate(rods):
    p, q = r
    d = P[q] - P[p]; d /= np.linalg.norm(d)
    M[2 * names.index(p):2 * names.index(p) + 2, j] += d
    M[2 * names.index(q):2 * names.index(q) + 2, j] -= d
# support reactions: (Rx, Ry) at A, horizontal H at C (vertical line AC, so H must vanish)
iA, iC = names.index("A"), names.index("C")
M[2 * iA, 9] = 1; M[2 * iA + 1, 10] = 1; M[2 * iC, 11] = 1
load[2 * iC + 1] = -1
sol = np.linalg.solve(M, -load)
T = dict(zip(rods, sol[:9]))
s3 = math.sqrt(3)
exp = {"AB": 2 / s3, "BC": 2 / s3, "CD": 1 / s3, "AF": 1 / s3, "DE": 1 / (2 * s3), "EF": 1 / (2 * s3), "BD": -0.5, "BF": -0.5, "BE": -1 / (2 * s3)}
check("Q9 reaction at A is (0, 1); no horizontal force at C", np.allclose(sol[9:], [0, 1, 0]))
check("Q9 all nine rod forces (braces in thrust, sides in tension)", all(abs(T[k] - exp[k]) < 1e-12 for k in rods))
check("Q9 AC vertical with A above C, BE horizontal", np.isclose(P["A"][0], P["C"][0]) and P["A"][1] > P["C"][1] and np.isclose(P["B"][1], P["E"][1]))

# ---------------------------------------------------------------- Q10
ok = True
for _ in range(200):
    m, W, al, T_, gg = rng.uniform(0.2, 5), rng.uniform(0.2, 5), rng.uniform(0.1, 1.45), rng.uniform(0.2, 3), 9.81
    # Newton: unknowns wedge acceleration A (leftwards), relative acceleration r down the face, normal force N
    Mx = np.array([[W, 0, -math.sin(al)], [-m, m * math.cos(al), -math.sin(al)], [0, m * math.sin(al), math.cos(al)]])
    Ac, r, N = np.linalg.solve(Mx, [0, 0, m * gg])
    vx, vy, V = (r * math.cos(al) - Ac) * T_, r * math.sin(al) * T_, Ac * T_
    v, be, y = math.hypot(vx, vy), math.atan2(vy, vx), 0.5 * r * math.sin(al) * T_**2
    ok = ok and math.isclose(V * math.sin(al), v * math.sin(be - al))
    ok = ok and math.isclose(math.tan(be), (1 + m / W) * math.tan(al))
    ok = ok and math.isclose(2 * gg * y, v**2 * (W + m * math.cos(be)**2) / W)
    ok = ok and math.isclose(y, gg * W * T_**2 * math.sin(be)**2 / (2 * (W + m * math.cos(be)**2)))
check("Q10 (i)-(iii) and y(t) agree with Newton's equations (200 random cases)", ok)
k = sp.symbols("k", positive=True)
yt = k**2 * t**2 / 4
check("Q10 y = k^2 t^2/4 solves y' = k sqrt(y), y(0)=0", sp.simplify(sp.diff(yt, t) - k * sp.sqrt(yt).rewrite(sp.Pow)).subs(t, 2) == 0)

# ---------------------------------------------------------------- Q11
U, al, gs, v = sp.symbols("u alpha g v", positive=True)
Tf = 2 * U * sp.sin(al) / gs
bx, by = U * t * sp.cos(al), U * t * sp.sin(al) - gs * t**2 / 2
check("Q11 standing: tan = g t/(2u cos a)", sp.simplify(by / (U * Tf * sp.cos(al) - bx) - gs * t / (2 * U * sp.cos(al))) == 0)
check("Q11 running: tan = g t/(2(v + u cos a))",
      sp.simplify(by / (U * Tf * sp.cos(al) + v * Tf - v * t - bx) - gs * t / (2 * (v + U * sp.cos(al)))) == 0)
tanw = lambda s, w, D: 9.81 * s * (2.0 - s) / 2 / (D - (w + 10.0) * s)   # T=2, u cos a=10, catching v=3 => D=26
deriv = lambda w: [(tanw(s + 1e-6, w, 26.0) - tanw(s - 1e-6, w, 26.0)) / 2e-6 for s in (0.2, 0.8, 1.4)]
check("Q11 derivative constant at the catching speed, not at other speeds", np.ptp(deriv(3.0)) < 1e-6 and np.ptp(deriv(2.0)) > 1e-2 and np.ptp(deriv(2.9)) > 1e-3)

# ---------------------------------------------------------------- Q12
s1, f1 = Fr(1, 100) * Fr(9, 10), Fr(99, 100) * Fr(1, 11)
check("Q12 P(sufferer | AL+) = 1/11", s1 / (s1 + f1) == Fr(1, 11))
p = Fr(9, 100)
check("Q12 p = 9/100 gives one half", s1 * Fr(9, 10) / (s1 * Fr(9, 10) + f1 * p) == Fr(1, 2))
N = 10**7
dis = rng.random(N) < 0.01
al_ = rng.random(N) < np.where(dis, 0.9, 1 / 11)
st = rng.random(N) < np.where(dis, 0.9, 0.09)
check("Q12 simulation", abs(dis[al_].mean() - 1 / 11) < 0.003 and abs(dis[al_ & st].mean() - 0.5) < 0.01)

# ---------------------------------------------------------------- Q13
lp = sp.symbols("l", positive=True); tt = sp.symbols("tt", positive=True)
check("Q13 P(X>t) = e^{-lambda t}", sp.simplify(sp.integrate(lp * sp.exp(-lp * x), (x, tt, sp.oo)) - sp.exp(-lp * tt)) == 0)
check("Q13 P(X>Y) = 1/2", sp.simplify(sp.integrate(sp.exp(-lp * x) * lp * sp.exp(-lp * x), (x, 0, sp.oo))) == sp.Rational(1, 2))
X1, X2 = rng.exponential(1, 10**6), rng.exponential(1, 10**6)
arrive = 0.7
alive = (X1 > arrive) & (X2 > arrive)
check("Q13 simulation: both still busy t=0.5 after arrival = e^{-1}", abs(((X1[alive] > 1.2) & (X2[alive] > 1.2)).mean() - math.exp(-1)) < 0.005)
first = np.minimum(X1, X2); other = np.abs(X1 - X2); mine = rng.exponential(1, 10**6)
check("Q13 simulation: P(still being served) = 1/2", abs((mine > other).mean() - 0.5) < 0.003)

# ---------------------------------------------------------------- Q14
def esal(N, p):
    return sum(Fr(1, 1 + k) * math.comb(N, k) * p**k * (1 - p)**(N - k) for k in range(N + 1))


check("Q14 E[1/(1+X)] = (1-(1-p)^{N+1})/((N+1)p)",
      all(esal(N, p) == (1 - (1 - p)**(N + 1)) / ((N + 1) * p) for N in (1, 2, 5, 17, 40) for p in (Fr(1, 10), Fr(1, 3), Fr(4, 5))))
lm = mp.mpf("2.3")
check("Q14 Poisson: E[1/(1+X)] = (1-e^-l)/l", abs(mp.nsum(lambda k: mp.exp(-lm) * lm**k / mp.factorial(k) / (1 + k), [0, mp.inf]) - (1 - mp.exp(-lm)) / lm) < mp.mpf(10)**-30)

print(f"\n{len(FAILS)} failed")
sys.exit(1 if FAILS else 0)
