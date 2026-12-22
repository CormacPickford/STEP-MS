"""Independent checks of every numerical/algebraic answer in the 1996 STEP II mark scheme.

Run:  python3 1996/verify/verify_1996_S2.py
Each check prints PASS/FAIL; the script exits non-zero if any check fails.
"""
import itertools
import math
import sys
from fractions import Fraction as Fr

import mpmath as mp
import numpy as np
import sympy as sp
from scipy import integrate

FAILS = []
rng = np.random.default_rng(1996)
mp.mp.dps = 30


def check(name, cond):
    print(("PASS  " if cond else "FAIL  ") + name)
    if not cond:
        FAILS.append(name)


x, t = sp.symbols("x t")

# ---------------------------------------------------------------- Q1 coefficient of x^6
p4 = sum((-1) ** k * (k + 1) * x**k for k in range(5))
p6 = sum((-1) ** k * (k + 1) * x**k for k in range(7))
c4 = sp.Poly(sp.expand(p4**3), x)
c6 = sp.Poly(sp.expand(p6**3), x)
check("Q1(i) coefficient of x^6 is 369", c4.coeff_monomial(x**6) == 369)
check("Q1(ii) coefficient of x^6 is 462 = C(11,5)", c6.coeff_monomial(x**6) == 462 == math.comb(11, 5))
check("Q1 omitted terms: 3*7 from x^6 and 72 from x^5 x", 462 - 3 * 7 - 6 * (-6) * (-2) == 369)
sq = sp.Poly(sp.expand(p4**2), x)
check("Q1(i) coefficients of the square 1,-4,10,-20,35,-44,46",
      [sq.coeff_monomial(x**k) for k in range(7)] == [1, -4, 10, -20, 35, -44, 46])

# ---------------------------------------------------------------- Q2 non-linear equations
y, z = sp.symbols("y z")
sols = sp.solve([2 * y * z + z * x - 5 * x * y - 2, y * z - z * x + 2 * x * y - 1,
                 y * z - 2 * z * x + 6 * x * y - 3], [x, y, z], dict=True)
check("Q2 solutions are exactly (2,1,3) and (-2,-1,-3)",
      sorted((s[x], s[y], s[z]) for s in sols) == [(-2, -1, -3), (2, 1, 3)])

# ---------------------------------------------------------------- Q3 Fibonacci
F = [0, 1]
for _ in range(60):
    F.append(F[-1] + F[-2])
check("Q3 F2..F7", F[2:8] == [1, 2, 3, 5, 8, 13])
check("Q3 F(n+1)F(n-1)-F(n)^2 = (-1)^n", all(F[n + 1] * F[n - 1] - F[n] ** 2 == (-1) ** n for n in range(1, 40)))
check("Q3 F(n+k) = F(k)F(n+1)+F(k-1)F(n)",
      all(F[n + k] == F[k] * F[n + 1] + F[k - 1] * F[n] for n in range(1, 25) for k in range(1, 25)))

# ---------------------------------------------------------------- Q4 integral
u = sp.symbols("u")
check("Q4 cos 4u identity", sp.simplify(sp.expand_trig(sp.cos(4 * u)) - (8 * sp.cos(u) ** 4 - 8 * sp.cos(u) ** 2 + 1)) == 0)
exact = 4 * mp.sqrt(2) - mp.pi - 2
I1 = mp.quad(lambda s: 1 / (mp.sqrt(1 + s) + mp.sqrt(1 - s) + 2), [-1, 0, 1])
I2 = mp.quad(lambda s: mp.sin(s) / (4 * mp.cos(s / 4 - mp.pi / 8) ** 2), [0, mp.pi])
I3 = mp.quad(lambda s: mp.cos(4 * s) / mp.cos(s) ** 2, [-mp.pi / 8, mp.pi / 8])
check("Q4 original integral = 4 sqrt2 - pi - 2", abs(I1 - exact) < 1e-15)
check("Q4 t-form", abs(I2 - exact) < 1e-20)
check("Q4 u-form (integral of cos4u/cos^2u)", abs(I3 - exact) < 1e-20)
check("Q4 tan(pi/8) = sqrt2 - 1", abs(mp.tan(mp.pi / 8) - (mp.sqrt(2) - 1)) < 1e-25)
# Siklos's substitution x = sin 4t
I4 = mp.quad(lambda s: 2 * mp.cos(4 * s) / mp.cos(s) ** 2, [0, mp.pi / 8])
check("Q4 Siklos form (x = sin 4t)", abs(I4 - exact) < 1e-20)

# ---------------------------------------------------------------- Q5 fifth roots of unity
s5 = sp.sqrt(5)
roots = []
for uu, im2 in (((-1 + s5) / 2, 10 + 2 * s5), ((-1 - s5) / 2, 10 - 2 * s5)):
    for sign in (1, -1):
        roots.append((uu / 2 + sign * sp.I * sp.sqrt(im2) / 4))
    check("Q5 u satisfies u^2+u-1=0", sp.expand(uu**2 + uu - 1) == 0)
check("Q5 the four explicit roots satisfy (*)",
      all(abs(sp.N(r**4 + r**3 + r**2 + r + 1, 40)) < 1e-35 for r in roots))
check("Q5 they are exp(2 pi i k/5), k=1..4",
      sorted(round(float(sp.arg(sp.N(r, 30))) / (2 * math.pi / 5)) % 5 for r in roots) == [1, 2, 3, 4])
check("Q5 sin 2pi/5 and cos 2pi/5",
      abs(mp.sin(2 * mp.pi / 5) - mp.sqrt(10 + 2 * mp.sqrt(5)) / 4) < 1e-25
      and abs(mp.cos(2 * mp.pi / 5) - (mp.sqrt(5) - 1) / 4) < 1e-25)

# ---------------------------------------------------------------- Q6 proper factors


def proper(n):
    return sum(1 for d in range(2, n) if n % d == 0)


check("Q6 12 has 4 and 16 has 3 proper factors", proper(12) == 4 and proper(16) == 3)
check("Q6 formula prod(m+1)-2",
      all(proper(n) == math.prod(m + 1 for m in sp.factorint(n).values()) - 2 for n in range(2, 1500)))
check("Q6(i) smallest with exactly 12 is 192", next(n for n in range(2, 10**4) if proper(n) == 12) == 192)
check("Q6(ii) smallest with at least 12 is 120", next(n for n in range(2, 10**4) if proper(n) >= 12) == 120)
check("Q6 candidate table", [proper(n) for n in (8192, 192, 144, 216, 120, 180, 210)] == [12, 12, 13, 14, 14, 16, 14])

# ---------------------------------------------------------------- Q7 locus pr = qs (unit square)
X, Y = sp.symbols("X Y")
quartic = (Y * (Y - 1)) ** 2 - (X * (X - 1)) ** 2
product = (Y - X) * (Y + X - 1) * ((X - sp.Rational(1, 2)) ** 2 + (Y - sp.Rational(1, 2)) ** 2 - sp.Rational(1, 2))
check("Q7 (pr)^2-(qs)^2 = diagonals x circumcircle", sp.expand(quartic - product) == 0)
pts = [(v, v) for v in (-2, -0.3, 0.4, 1.7)] + [(v, 1 - v) for v in (-1.5, 0.2, 2.4)]
pts += [(0.5 + math.cos(a) / math.sqrt(2), 0.5 + math.sin(a) / math.sqrt(2)) for a in np.linspace(0, 6.28, 25)]
check("Q7 every such point has pr = qs",
      all(abs(abs(b) * abs(b - 1) - abs(a - 1) * abs(a)) < 1e-12 for a, b in pts))

# ---------------------------------------------------------------- Q8 functional ODE
f = lambda s: 2 * sp.cos(s) - sp.cos(2 * s) - s
check("Q8 f satisfies f''(x)+f(-x)=x+3cos2x",
      sp.simplify(sp.diff(f(x), x, 2) + f(-x) - x - 3 * sp.cos(2 * x)) == 0)
check("Q8 initial conditions", f(sp.Integer(0)) == 1 and sp.diff(f(x), x).subs(x, 0) == -1)
g = sp.expand(f(x) + f(-x))
h = sp.expand(f(x) - f(-x))
check("Q8 g = 4cos x - 2cos 2x", sp.simplify(g - 4 * sp.cos(x) + 2 * sp.cos(2 * x)) == 0)
check("Q8 h = -2x and h''-h=2x", h == -2 * x and sp.expand(sp.diff(h, x, 2) - h - 2 * x) == 0)

# ---------------------------------------------------------------- Q9 cone and hemisphere
lam, a = sp.symbols("lambda a", positive=True)
mc, mh = sp.pi * a**3 * lam / 3, 2 * sp.pi * a**3 / 3
hG = sp.simplify((mc * lam * a / 4 - mh * 3 * a / 8) / (mc + mh))
check("Q9 height of G above the join a(lambda^2-3)/(4(lambda+2))", sp.simplify(hG - a * (lam**2 - 3) / (4 * (lam + 2))) == 0)
ok = True
for L in (0.05, 0.5, 1, 1.7320508, 2, 5, 30):
    hv = (L**2 - 3) / (4 * (L + 2))
    R, V, G = np.array([1.0, 0]), np.array([0.0, L]), np.array([0.0, hv])
    s = float((G - R) @ (V - R) / ((V - R) @ (V - R)))
    ok &= 0 < s < 1 and abs(s - (1 + L * hv) / (1 + L**2)) < 1e-12
check("Q9 foot of perpendicular from G lies inside the slant generator", ok)
check("Q9 cubic lambda^3+lambda+8 factor",
      sp.simplify(1 + lam * hG / a - (lam**3 + lam + 8) / (4 * (lam + 2))) == 0)

# ---------------------------------------------------------------- Q10 fairground wheel


def max_height_above_top(w, aa=1.0, gg=9.81):
    th = np.linspace(-math.pi, math.pi, 2_000_001)
    vy = aa * w * np.cos(th)
    return float(np.max(aa * np.sin(th) + np.where(vy > 0, vy**2 / (2 * gg), 0)) - aa)


w0 = math.sqrt(9.81)
check("Q10 no release point beats the top for w <= w0", all(max_height_above_top(k * w0) < 1e-9 for k in (0.2, 0.7, 0.99, 1.0)))
check("Q10 maximum height (a/2)(w/w0 - w0/w)^2",
      all(abs(max_height_above_top(k * w0) - 0.5 * (k - 1 / k) ** 2) < 1e-8 for k in (1.01, 1.5, 2.0, 4.0)))

# ---------------------------------------------------------------- Q11 lift
ok_slack = ok_amp = True
gg, aa = 9.81, 0.2
om = math.sqrt(gg / aa)
for ff, T in ((0.5, 0.13), (3.0, 0.5), (4.8, math.pi / om), (2.0, 2 * math.pi / om), (4.0, 1.9)):
    rhs = lambda s, v: [v[1], (gg - (ff if s < T else 0)) - gg * v[0] / aa]
    s1 = integrate.solve_ivp(rhs, (0, T), [aa, 0], rtol=1e-11, atol=1e-13, dense_output=True)
    rhs2 = lambda s, v: [v[1], gg - gg * v[0] / aa]
    s2 = integrate.solve_ivp(rhs2, (T, T + 4), s1.y[:, -1], rtol=1e-11, atol=1e-13, dense_output=True)
    y1 = s1.sol(np.linspace(0, T, 4000))[0]
    y2 = s2.sol(np.linspace(T, T + 4, 40000))[0]
    ok_slack &= y1.min() > 0 and y2.min() > 0
    ok_amp &= abs((y2.max() - y2.min()) / 2 - 2 * aa * ff / gg * abs(math.sin(om * T / 2))) < 1e-7
    if T > 2 * math.pi / om:
        ok_amp &= abs((y1.max() - y1.min()) / 2 - aa * ff / gg) < 1e-7
check("Q11 string stays taut in both phases", ok_slack)
check("Q11 amplitudes af/g and (2af/g)|sin(wT/2)|", ok_amp)

# ---------------------------------------------------------------- Q12 maximum of uniforms; first failure
n = sp.symbols("n", positive=True, integer=True)
ok = True
for k in range(1, 12):
    m1 = sp.integrate(x * k * x ** (k - 1), (x, 0, 1))
    m2 = sp.integrate(x**2 * k * x ** (k - 1), (x, 0, 1))
    ok &= m1 == sp.Rational(k, k + 1) and m2 - m1**2 == sp.Rational(k, (k + 2) * (k + 1) ** 2)
check("Q12(i) mean n/(n+1), variance n/((n+2)(n+1)^2)", ok)
sim = rng.exponential(2.5, (400000, 6)).min(axis=1)
check("Q12(ii) first failure mean lambda/n", abs(sim.mean() - 2.5 / 6) < 0.005)

# ---------------------------------------------------------------- Q13 grid walkers
check("Q13 Vandermonde identity",
      all(sum(math.comb(m, r) * math.comb(m, m - r) for r in range(m + 1)) == math.comb(2 * m, m) for m in range(1, 30)))


def meet_prob(m, delay):
    """Exact meeting probability by enumerating both paths in half-minute steps."""
    total = Fr(0)
    horizon = 2 * (2 * m + delay) + 2
    for mine in itertools.product("NW", repeat=2 * m):
        for hers in itertools.product("SE", repeat=2 * m):
            def pos(path, start, step, tt):  # tt in half-minutes
                px, py = start
                done = max(0, min(tt, 2 * len(path)))
                for i in range(done // 2):
                    dx, dy = step[path[i]]
                    px, py = px + 2 * dx, py + 2 * dy
                if done % 2:
                    dx, dy = step[path[done // 2]]
                    px, py = px + dx, py + dy
                return px, py
            steps = {"N": (0, 1), "W": (-1, 0), "S": (0, -1), "E": (1, 0)}
            if any(pos(mine, (0, 0), steps, tt - 2 * delay) == pos(hers, (-2 * m, 2 * m), steps, tt)
                   for tt in range(horizon)):
                total += Fr(1, 4 ** (2 * m))
    return total


ok = all(meet_prob(m, d) == Fr(math.comb(2 * m, m), 4**m) for m, d in ((1, 0), (2, 0), (2, 2), (3, 0), (3, 2), (4, 4)))
check("Q13 probability C(2n,n)/4^n for delays 2k with 2k<=n (enumeration)", ok)
check("Q13 n=1, delay 1 minute: probability 1/4", meet_prob(1, 1) == Fr(1, 4))

# ---------------------------------------------------------------- Q14 truncated uniform


def EY(k):
    return Fr(1, 4) * Fr(1, 4) ** k + Fr(1, 4) * Fr(3, 4) ** k + (Fr(3, 4) ** (k + 1) - Fr(1, 4) ** (k + 1)) / (k + 1)


check("Q14 closed form of E(Y^n)",
      all(EY(k) == (1 + 3**k + Fr(3 ** (k + 1) - 1, k + 1)) / 4 ** (k + 1) for k in range(1, 30)))
check("Q14 E(Y)=1/2 and E(X^2)-E(Y^2)=1/24", EY(1) == Fr(1, 2) and Fr(1, 3) - EY(2) == Fr(1, 24))
check("Q14 E(X^n)>E(Y^n) for 2<=n<200", all(Fr(1, k + 1) > EY(k) for k in range(2, 200)))
var = EY(2) - EY(1) ** 2
check("Q14 Var Y = 1/24, sum has mean 120000 and sd 100",
      var == Fr(1, 24) and 240000 * EY(1) == 120000 and 240000 * var == 10000)
K = 120000 + 100 * float(mp.sqrt(2) * mp.erfinv(0.5))
check("Q14 K = 120067 (to nearest integer)", round(K) == 120067)

print(f"\n{len(FAILS)} failure(s)")
sys.exit(1 if FAILS else 0)
