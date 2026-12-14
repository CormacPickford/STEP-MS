"""Independent checks of every numerical/algebraic answer in the 2004 STEP III mark scheme.

Run:  python3 2004/verify/verify_2004_S3.py
Each check prints PASS/FAIL; the script exits non-zero if any check fails.
"""
import math
import sys
from fractions import Fraction as Fr
from itertools import permutations

import mpmath as mp
import numpy as np
import sympy as sp
from scipy import integrate, stats

FAILS = []
rng = np.random.default_rng(2004)


def check(name, cond):
    print(("PASS  " if cond else "FAIL  ") + name)
    if not cond:
        FAILS.append(name)


mp.mp.dps = 40
x, t, u = sp.symbols("x t u", real=True)
r2 = sp.sqrt(2)

# ---------------------------------------------------------------- Q1 hyperbolic integrals
L = sp.log((r2 + 1) / (r2 - 1))
for A in [mp.mpf("0.3"), mp.mpf(2), mp.mpf(5)]:
    lhs = mp.quad(lambda X: mp.sinh(X) / (2 * mp.cosh(X) ** 2 - 1), [0, A])
    rhs = 1 / (2 * mp.sqrt(2)) * mp.log((mp.sqrt(2) * mp.cosh(A) - 1) / (mp.sqrt(2) * mp.cosh(A) + 1)) + 1 / (2 * mp.sqrt(2)) * mp.log((mp.sqrt(2) + 1) / (mp.sqrt(2) - 1))
    ok1 = abs(lhs - rhs) < mp.mpf(10) ** -30
    lhs2 = mp.quad(lambda X: mp.cosh(X) / (1 + 2 * mp.sinh(X) ** 2), [0, A])
    ok2 = abs(lhs2 - mp.atan(mp.sqrt(2) * mp.sinh(A)) / mp.sqrt(2)) < mp.mpf(10) ** -30
    check(f"Q1 a={float(A)}: sinh integral = given log form; cosh integral = arctan(√2 sinh a)/√2", ok1 and ok2)
check("Q1 1/(2u²-1) = (1/2)(1/(√2u-1) - 1/(√2u+1)) partial fractions",
      sp.simplify(1 / (2 * u**2 - 1) - (1 / (r2 * u - 1) - 1 / (r2 * u + 1)) / 2) == 0)
I_inf = mp.quad(lambda X: (mp.cosh(X) - mp.sinh(X)) / (1 + 2 * mp.sinh(X) ** 2), [0, mp.inf])
target = mp.pi / (2 * mp.sqrt(2)) - 1 / (2 * mp.sqrt(2)) * mp.log((mp.sqrt(2) + 1) / (mp.sqrt(2) - 1))
check("Q1 ∫0^∞ (cosh - sinh)/(1 + 2 sinh²) = π/(2√2) - (1/2√2) ln((√2+1)/(√2-1))", abs(I_inf - target) < mp.mpf(10) ** -25)
check("Q1 u = e^x turns the integrand into 2/(1+u^4) du",
      sp.simplify(((sp.cosh(x) - sp.sinh(x)) / (1 + 2 * sp.sinh(x) ** 2)).rewrite(sp.exp).subs(x, sp.log(u)) / u - 2 / (1 + u**4)) == 0)
J = mp.quad(lambda U: 1 / (1 + U**4), [1, mp.inf])
check("Q1 ∫1^∞ du/(1+u^4) = (π - 2 ln(1+√2))/(4√2) ≈ 0.24374", abs(J - (mp.pi - 2 * mp.log(1 + mp.sqrt(2))) / (4 * mp.sqrt(2))) < mp.mpf(10) ** -25 and abs(J - mp.mpf("0.243747")) < 1e-5)
check("Q1 ln((√2+1)/(√2-1)) = 2 ln(√2+1)", abs(mp.log((mp.sqrt(2) + 1) / (mp.sqrt(2) - 1)) - 2 * mp.log(1 + mp.sqrt(2))) < 1e-30)

# ---------------------------------------------------------------- Q2 curve with oblique asymptote
f = x - 4 - 16 * (2 * x + 1) ** 2 / (x**2 * (x - 4))
check("Q2 f - (x-4) -> 0 as x -> ±∞ (oblique asymptote y = x - 4)", sp.limit(f - (x - 4), x, sp.oo) == 0 and sp.limit(f - (x - 4), x, -sp.oo) == 0)
check("Q2 tangency: f = x-4 and f' = 1 at x = -1/2 (point (-1/2, -9/2))",
      f.subs(x, sp.Rational(-1, 2)) == sp.Rational(-9, 2) and sp.diff(f, x).subs(x, sp.Rational(-1, 2)) == 1)
num0 = sp.factor(sp.numer(sp.together(f)))
check("Q2 numerator of f: (x+2)^2 (x^2 - 12x - 4)", sp.expand(num0 - (x + 2) ** 2 * (x**2 - 12 * x - 4)) == 0)
check("Q2 double root x = -2; other roots 6 ± 2√10", set(sp.solve(x**2 - 12 * x - 4, x)) == {6 + 2 * sp.sqrt(10), 6 - 2 * sp.sqrt(10)})
dnum = sp.numer(sp.together(sp.diff(f, x)))
crit = sorted(float(sp.re(r)) for r in sp.Poly(dnum, x).nroots() if abs(sp.im(r)) < 1e-12)
check("Q2 stationary points at x = -2 (max, y=0), ≈ -0.509 (min, y≈-4.505), ≈ 1.352 (min, y≈42.70)",
      len(crit) == 3 and abs(crit[0] + 2) < 1e-9 and abs(crit[1] + 0.50932) < 1e-4 and abs(crit[2] - 1.35152) < 1e-4
      and abs(float(f.subs(x, crit[1])) + 4.5046) < 1e-3 and abs(float(f.subs(x, crit[2])) - 42.703) < 1e-2)
check("Q2 f -> +∞ as x -> 0 (both sides); f -> +∞ as x -> 4-, -∞ as x -> 4+",
      sp.limit(f, x, 0, "+") == sp.oo and sp.limit(f, x, 0, "-") == sp.oo and sp.limit(f, x, 4, "-") == sp.oo and sp.limit(f, x, 4, "+") == -sp.oo)

# ---------------------------------------------------------------- Q3 Σ 1/n²
n = sp.symbols("n", integer=True, positive=True)
ok = True
for N in range(2, 200):
    mid = Fr(4, (2 * N - 1) ** 2); integ = Fr(1, N - 1) - Fr(1, N); trap = Fr(1, 2) * (Fr(1, N * N) + Fr(1, (N - 1) ** 2))
    ok &= mid < integ < trap
check("Q3 4/(2n-1)² < 1/(n-1) - 1/n < (1/2)(1/n² + 1/(n-1)²) for 2 ≤ n < 200 (exact)", ok)
check("Q3 ∫_{n-1}^n x^{-2} dx = 1/(n-1) - 1/n", sp.simplify(sp.integrate(x**-2, (x, n - 1, n)) - (1 / (n - 1) - 1 / n)) == 0)
S = mp.pi**2 / 6; Odd = mp.pi**2 / 8 - 1   # sum over odd ≥ 3
check("Q3 4(1/3² + 1/5² + ...) = π²/2 - 4 < 1 < 1/2 + (S - 1)", 4 * Odd < 1 < mp.mpf(1) / 2 + (S - 1))
check("Q3 (1/2)(S - 1 - 1/4) < Σ odd≥3", (S - 1 - mp.mpf(1) / 4) / 2 < Odd)
check("Q3 3/2 < π²/6 < 7/4", mp.mpf(3) / 2 < S < mp.mpf(7) / 4)
check("Q3 even terms: 1/(2k)² < 1/(2k-1)² termwise", all(Fr(1, (2 * k) ** 2) < Fr(1, (2 * k - 1) ** 2) for k in range(2, 100)))

# ---------------------------------------------------------------- Q4 chain of circles
def chain(al, d=1.0, N=400):
    s = math.sin(al)
    r0 = d * s
    xs = [d]; rs = [r0]
    for _ in range(N):
        # next centre x with x*s = r, touching previous: x_prev - x = r_prev + r
        xn = (xs[-1] - rs[-1]) / (1 + s)
        xs.append(xn); rs.append(xn * s)
    return rs
ok = True
for al in [0.2, 0.7, 1.2]:
    rs = chain(al)
    q = (1 - math.sin(al)) / (1 + math.sin(al))
    ok &= all(abs(rs[i + 1] / rs[i] - q) < 1e-12 for i in range(5))
check("Q4 r_{n+1}/r_n = (1 - sin α)/(1 + sin α) (geometric construction)", ok)
ok = True
for al in [0.2, 0.7, 1.2]:
    rs = chain(al)
    S_ = math.pi * rs[0] ** 2 / 2 + sum(math.pi * r * r for r in rs[1:])
    ok &= abs(S_ - (1 + math.sin(al) ** 2) / (4 * math.sin(al)) * math.pi * rs[0] ** 2) < 1e-12
check("Q4 S = (1 + sin²α)/(4 sin α) π r0²", ok)
al_ = sp.symbols("alpha", positive=True)
ratio = sp.pi * (1 + sp.sin(al_) ** 2) * sp.cos(al_) / 4
check("Q4 S / area(OAB) = π(1+sin²α)cos α/4 (area = r0²/(sin α cos α))",
      sp.simplify(((1 + sp.sin(al_) ** 2) / (4 * sp.sin(al_)) * sp.pi) / (1 / (sp.sin(al_) * sp.cos(al_))) - ratio) == 0)
cbest = sp.sqrt(sp.Rational(2, 3))
check("Q4 max at cos α = √(2/3): ratio = (π/3)√(2/3) ≈ 0.855 > 4/5",
      sp.simplify(ratio.subs(al_, sp.acos(cbest)) - sp.pi / 3 * cbest) == 0 and float(sp.pi / 3 * cbest) > 0.8)
check("Q4 α = π/4: ratio = 3π√2/16 ≈ 0.833 > 4/5 (15π√2 > 64)", sp.simplify(ratio.subs(al_, sp.pi / 4) - 3 * sp.pi * r2 / 16) == 0 and 15 * math.pi * math.sqrt(2) > 64)
check("Q4 not every α: ratio -> π/4 < 4/5 as α -> 0", sp.limit(ratio, al_, 0) == sp.pi / 4 and math.pi / 4 < 0.8)
check("Q4 ratio > 4/5 on an interval of α (e.g. α = 0.6155 rad and α=0.5)", float(ratio.subs(al_, math.acos(math.sqrt(2 / 3)))) > 0.8 and float(ratio.subs(al_, 0.5)) > 0.8)

# ---------------------------------------------------------------- Q5 trig equations
check("Q5 counterexample α=β=0, x=π: tan x = tan(α+β) but cos(x-α) = -1 ≠ cos β", math.isclose(math.tan(math.pi), 0, abs_tol=1e-12) and math.cos(math.pi) == -1)
w = math.atan(4 / 3)
sola = [X for X in [w, w + math.pi, w + math.pi / 2, w + 3 * math.pi / 2] if abs(math.cos(X) - 7 * math.sin(X) - 5) < 1e-12]
check("Q5(a) solutions π + ω and 3π/2 + ω only", np.allclose(sola, [w + math.pi, w + 3 * math.pi / 2]))
xs = np.linspace(0, 2 * math.pi, 2000001)
def nroots(vals):
    return int(np.sum(np.sign(vals[:-1]) * np.sign(vals[1:]) < 0))
check("Q5(a) exactly two roots in [0, 2π] (sign changes)", nroots(np.cos(xs) - 7 * np.sin(xs) - 5) == 2)
check("Q5(a) tan(α ± π/4) with tan α = -7: 4/3 and -3/4", math.isclose((-7 + 1) / (1 + 7), -0.75) and math.isclose((-7 - 1) / (1 - 7), 4 / 3))
check("Q5(b) ω and 2ω satisfy 2cos x + 11 sin x = 10", abs(2 * math.cos(w) + 11 * math.sin(w) - 10) < 1e-12 and abs(2 * math.cos(2 * w) + 11 * math.sin(2 * w) - 10) < 1e-12)
check("Q5(b) exactly two roots in [0, 2π]", nroots(2 * np.cos(xs) + 11 * np.sin(xs) - 10) == 2)
check("Q5(b) tan(α+β) = -24/7 = tan 2ω, tan(α-β) = 4/3 (tan α = 11/2, tan β = 1/2)",
      Fr(11, 2) + Fr(1, 2) == 6 and (Fr(6) / (1 - Fr(11, 4))) == Fr(-24, 7) and (Fr(5) / (1 + Fr(11, 4))) == Fr(4, 3)
      and Fr(2) * Fr(4, 3) / (1 - Fr(16, 9)) == Fr(-24, 7))

# ---------------------------------------------------------------- Q6 recurrence
w0, w1, w2 = sp.symbols("w0 w1 w2")
Fn = lambda a, b: a**2 + b**2 - 4 * a * b
check("Q6 F_n - F_{n-1} = (w_n - w_{n-2})(w_n + w_{n-2} - 4w_{n-1})", sp.expand(Fn(w2, w1) - Fn(w1, w0) - (w2 - w0) * (w2 + w0 - 4 * w1)) == 0)
uu = [1, 2]
for _ in range(30): uu.append(4 * uu[-1] - uu[-2])
check("Q6 u_n² + u_{n-1}² = 4u_n u_{n-1} - 3 for n = 1..31", all(uu[i] ** 2 + uu[i - 1] ** 2 == 4 * uu[i] * uu[i - 1] - 3 for i in range(1, len(uu))))
v1 = sp.symbols("v1")
check("Q6 v_0 = 1 forces v_1 = 2 (double root)", sp.solve(v1**2 + 1 - 4 * v1 + 3, v1) == [2])
alt = [1 if i % 2 == 0 else 2 for i in range(20)]
check("Q6(b) 1,2,1,2,... satisfies (*)", all(alt[i] ** 2 + alt[i - 1] ** 2 == 4 * alt[i] * alt[i - 1] - 3 for i in range(1, 20)))
p4 = [[1, 2, 7, 2][i % 4] for i in range(24)]
check("Q6(c) 1,2,7,2,1,2,7,2,... (period 4) satisfies (*)", all(p4[i] ** 2 + p4[i - 1] ** 2 == 4 * p4[i] * p4[i - 1] - 3 for i in range(1, 24)))
# every sequence with v0=1 satisfying (*): branch tree to depth 8, all have v_n = 4v_{n-1}-v_{n-2} or v_{n-2}
def ext(seq, depth):
    if depth == 0: return [seq]
    a, b = seq[-2], seq[-1]
    # solutions of y^2 - 4by + b^2 + 3 = 0
    disc = 16 * b * b - 4 * (b * b + 3)
    rt = math.isqrt(disc)
    out = []
    if rt * rt == disc:
        for y in {(4 * b + rt) // 2, (4 * b - rt) // 2}:
            if y * y + b * b == 4 * y * b - 3: out += ext(seq + [y], depth - 1)
    return out
seqs = ext([1, 2], 6)
check("Q6 enumeration: each next term is 4v_{n-1} - v_{n-2} or v_{n-2}",
      all(all(s_[i] in (4 * s_[i - 1] - s_[i - 2], s_[i - 2]) for i in range(2, len(s_))) for s_ in seqs))
check("Q6 the only period-4 (non-period-2) sequences start 1,2,7,2 (enumeration of first 4 terms)",
      {tuple(s_[:5]) for s_ in seqs if s_[:5] == [1, 2, s_[2], s_[3], 1] and s_[2] != 1} == {(1, 2, 7, 2, 1)})

# ---------------------------------------------------------------- Q7 ln 2
def I(N):
    return mp.quad(lambda T: T ** (N - 1) / (T + 1) ** N, [0, 1])
check("Q7 I_1 = ln 2", abs(I(1) - mp.log(2)) < 1e-30)
check("Q7 I_{n+1} < I_n/2 (n = 1..10)", all(I(N + 1) < I(N) / 2 for N in range(1, 11)))
check("Q7 I_{n+1} = I_n - 1/(n 2^n) (n = 1..10)", all(abs(I(N + 1) - I(N) + mp.mpf(1) / (N * 2**N)) < 1e-30 for N in range(1, 11)))
check("Q7 I_n < 1/(n 2^{n-1}) (n = 1..10)", all(I(N) < mp.mpf(1) / (N * 2 ** (N - 1)) for N in range(1, 11)))
check("Q7 d/dt[t^n/(t+1)^n] = n t^{n-1}/(t+1)^{n+1}", sp.simplify(sp.diff(t**5 / (t + 1) ** 5, t) - 5 * t**4 / (t + 1) ** 6) == 0)
check("Q7 Σ_{r=1}^3 1/(r 2^r) = 2/3 ; 5/8 + 1/12 = 17/24", sum(Fr(1, r * 2**r) for r in range(1, 4)) == Fr(2, 3) and Fr(5, 8) + Fr(1, 12) == Fr(17, 24))
check("Q7 2/3 < ln 2 < 17/24", Fr(2, 3) < math.log(2) < Fr(17, 24))

# ---------------------------------------------------------------- Q8 Bernoulli-type equation
C = sp.symbols("C")
ysq = 2 * x + C * x**2
yy = sp.sqrt(ysq)
check("Q8 y² = 2x + Cx² satisfies y' = y/x - 1/y", sp.simplify(sp.diff(yy, x) - (yy / x - 1 / yy)) == 0)
check("Q8 u = y² gives u' - 2u/x = -2 (linear)", sp.simplify(sp.diff(ysq, x) - 2 * ysq / x + 2) == 0)
check("Q8 through (1,1): C = -1 (circle (x-1)²+y²=1); (2,2): C = 0 (y²=2x); (4,4): C = 1/2",
      sp.solve(ysq.subs(x, 1) - 1, C) == [-1] and sp.solve(ysq.subs(x, 2) - 4, C) == [0] and sp.solve(ysq.subs(x, 4) - 16, C) == [sp.Rational(1, 2)])
check("Q8 C = 1/2: (x+2)² - 2y² = 4 (hyperbola), asymptote y = (x+2)/√2", sp.expand((x + 2) ** 2 - 2 * (2 * x + x**2 / 2) - 4) == 0)
sol = integrate.solve_ivp(lambda X, Y: [Y[0] / X - 1 / Y[0]], [1, 1.9], [1.0], rtol=1e-11, atol=1e-13, dense_output=True)
check("Q8 numeric ODE from (1,1) follows y = √(2x - x²)", all(abs(sol.sol(X)[0] - math.sqrt(2 * X - X * X)) < 1e-7 for X in [1.3, 1.6, 1.85]))

# ---------------------------------------------------------------- Q9 mouse in a hoop
m, g, a, th, uu_ = sp.symbols("m g a theta u", positive=True)
N_ = m * g * sp.cos(th) + m * uu_**2 / a          # radial equation for the mouse
Fr_ = m * g * sp.sin(th)                           # tangential (constant speed)
# moments about P (P = (0,a), O = (0,0), M = (a sinθ, -a cosθ)) of forces ON THE HOOP
Mx, My = a * sp.sin(th), -a * sp.cos(th)
rP = sp.Matrix([Mx, My - a])
Nvec = N_ * sp.Matrix([sp.sin(th), -sp.cos(th)])            # mouse pushes hoop outward
Fvec = -Fr_ * sp.Matrix([sp.cos(th), sp.sin(th)])           # friction on hoop opposite to that on mouse
torque = lambda F: rP[0] * F[1] - rP[1] * F[0]
tot = sp.simplify(torque(Nvec) + torque(Fvec))
check("Q9 net moment about P = a m sinθ (u²/a - g): zero iff u² = ag",
      sp.simplify(tot - a * m * sp.sin(th) * (uu_**2 / a - g)) == 0)
check("Q9 with u² = ag: N = mg(1 + cosθ), F = mg sinθ, F/N = tan(θ/2)",
      sp.simplify(N_.subs(uu_, sp.sqrt(a * g)) - m * g * (1 + sp.cos(th))) == 0 and all(abs(math.sin(T) / (1 + math.cos(T)) - math.tan(T / 2)) < 1e-12 for T in [0.2, 0.9, 1.4]))
muv = 0.4
check("Q9 friction limiting exactly at AOM = 2 arctan μ", abs(math.tan(math.atan(muv)) - muv) < 1e-15 and abs(math.sin(2 * math.atan(muv)) / (1 + math.cos(2 * math.atan(muv))) - muv) < 1e-12)
# beyond: friction capped at μN -> net moment a N (sinθ - μ(1+cosθ)) > 0 (anticlockwise: O swings towards the mouse's side)
thv = 2 * math.atan(muv) + 0.1; Nv = 1 + math.cos(thv)
check("Q9 beyond 2arctan μ with F = μN the moment a N[sinθ - μ(1+cosθ)] > 0", math.sin(thv) - muv * (1 + math.cos(thv)) > 0)

# ---------------------------------------------------------------- Q10 two elastic strings
def acc(X, a=1.0, gv=1.0):
    TA = 6 * gv * (X - 6 * a) / (6 * a) if X > 6 * a else 0.0
    TB = 6 * gv * (9 * a - X - 2 * a) / (2 * a) if 9 * a - X > 2 * a else 0.0
    return gv - TA + TB
check("Q10 ẍ = (4g/a)(7a - x) on (6a,7a), (g/a)(7a - x) on (7a,9a)",
      all(abs(acc(X) - 4 * (7 - X)) < 1e-12 for X in [6.1, 6.5, 6.9]) and all(abs(acc(X) - (7 - X)) < 1e-12 for X in [7.1, 8, 8.9]))
ev = integrate.solve_ivp(lambda T, Y: [Y[1], acc(Y[0])], [0, 5], [6.0, 0.0], rtol=1e-12, atol=1e-12, max_step=1e-3, dense_output=True)
ts = np.linspace(0, 5, 500001)
xs_ = ev.sol(ts)[0]
iB = np.argmax(xs_)
check("Q10 numeric: P first reaches x = 9a at t = (3π/4)√(a/g) ≈ 2.356 with zero speed",
      abs(ts[iB] - 3 * math.pi / 4) < 1e-3 and abs(xs_[iB] - 9) < 1e-6)
check("Q10 stage 1: SHM ω=2√(g/a), amplitude a, reaches 7a at (π/4)√(a/g) with speed 2√(ag)",
      abs(ev.sol(math.pi / 4)[0] - 7) < 1e-6 and abs(ev.sol(math.pi / 4)[1] - 2) < 1e-6)
Xs = sp.symbols("X")
check("Q10 stage 2: (1/2)v² at 7a = 2ag and ∫_{7a}^{9a} (g/a)(7a-x)dx = -2ag, so P just reaches B (amplitude 2a)",
      sp.Rational(1, 2) * 2**2 + sp.integrate(7 - Xs, (Xs, 7, 9)) == 0)

# ---------------------------------------------------------------- Q11 repelling particles
def rhs(T, Y):
    x1, x2, v1, v2 = Y
    zz = x2 - x1
    return [v1, v2, -1 / zz**3, 2 / zz**3]   # 2 x1'' = -2/z³, 1 x2'' = +2/z³
so = integrate.solve_ivp(rhs, [0, 4], [0, 1, 1, 0], rtol=1e-12, atol=1e-12, dense_output=True)
ok = all(abs((so.sol(T)[1] - so.sol(T)[0]) - math.sqrt(4 * T * T - 2 * T + 1)) < 1e-8 for T in [0.1, 0.25, 0.7, 2, 4])
check("Q11 z = √(4t² - 2t + 1) (numeric integration)", ok)
zt = sp.sqrt(4 * t**2 - 2 * t + 1)
check("Q11 z'' = 3/z³ for z = √(4t²-2t+1); z(0)=1, z'(0)=-1",
      sp.simplify(sp.diff(zt, t, 2) - 3 / zt**3) == 0 and zt.subs(t, 0) == 1 and sp.diff(zt, t).subs(t, 0) == -1)
check("Q11 v² = 4 - 3/z² from v dv/dz = 3/z³ with v=-1 at z=1", sp.simplify(sp.diff(zt, t) ** 2 - (4 - 3 / zt**2)) == 0)
x1t = (2 * t + 1 - zt) / 3; x2t = (2 * t + 1 + 2 * zt) / 3
ok = all(abs(so.sol(T)[0] - float(x1t.subs(t, T))) < 1e-8 and abs(so.sol(T)[1] - float(x2t.subs(t, T))) < 1e-8 for T in [0.3, 1, 3])
check("Q11 x1 = (2t+1-z)/3, x2 = (2t+1+2z)/3 (numeric)", ok)

# ---------------------------------------------------------------- Q12 shirts (matching problem)
ok = True
for mm in [3, 4, 5, 6]:
    perms = list(permutations(range(mm)))
    Nn = np.array([sum(1 for i in range(mm) if p[i] == i) for p in perms])
    C1 = np.array([p[0] == 0 for p in perms], dtype=float); C2 = np.array([p[1] == 1 for p in perms], dtype=float)
    ok &= abs(C1.mean() - 1 / mm) < 1e-12 and abs(C1.var() - (mm - 1) / mm**2) < 1e-12
    ok &= abs((C1 * C2).mean() - C1.mean() * C2.mean() - 1 / (mm**2 * (mm - 1))) < 1e-12
    ok &= abs(Nn.mean() - 1) < 1e-12 and abs(Nn.var() - 1) < 1e-12
check("Q12 E(C1)=1/m, Var(C1)=(m-1)/m², Cov=1/(m²(m-1)), E(N)=Var(N)=1 (m=3..6, enumeration)", ok)
der4 = sum(1 for p in permutations(range(4)) if all(p[i] != i for i in range(4)))
check("Q12 m=4: P(N=0) = 9/24 = 3/8", der4 == 9)
check("Q12 Poisson(1): e^{-1} ≈ 1/2.72 = 0.3676; relative error ≈ 2%",
      abs((0.375 - 1 / 2.72) / 0.375 - 0.0196) < 5e-4 and abs((0.375 - 1 / 2.72) / (1 / 2.72) - 0.02) < 5e-4)

# ---------------------------------------------------------------- Q13 endurance competition
p = sp.symbols("p", positive=True)
q = 1 - p
P_i = q**3 / (1 - p**3)
P_ii = lambda r: 3 * (1 - p ** (r - 1)) * p ** (2 * r - 2) * q**2
noprize = P_i + 3 * q**2 * (p**2 / (1 - p**2) - p**3 / (1 - p**3))
check("Q13 Σ_{r≥2} P(ii) = 3q²(p²/(1-p²) - p³/(1-p³))",
      sp.simplify(sp.summation(3 * (1 - p ** (sp.Symbol('r', integer=True) - 1)) * p ** (2 * sp.Symbol('r', integer=True) - 2) * q**2, (sp.Symbol('r', integer=True), 2, sp.oo)).subs(p, sp.Rational(1, 3)) - (3 * q**2 * (p**2 / (1 - p**2) - p**3 / (1 - p**3))).subs(p, sp.Rational(1, 3))) == 0)
prize = sp.factor(sp.simplify(1 - noprize))
check("Q13 P(prize) = 3p(1+p²)/((1+p)(1+p+p²))", sp.simplify(prize - 3 * p * (1 + p**2) / ((1 + p) * (1 + p + p**2))) == 0)
check("Q13 P(no prize) = (1-p)(1+2p²)/((1+p)(1+p+p²))", sp.simplify(noprize - (1 - p) * (1 + 2 * p**2) / ((1 + p) * (1 + p + p**2))) == 0)
def sim13(pv, N=200000):
    alive = np.full((N, 3), True)
    prize_ = np.zeros(N, bool); done = np.zeros(N, bool)
    first = None
    while not done.all():
        passes = rng.random((N, 3)) < pv
        newalive = alive & passes
        cnt_new = newalive.sum(1); cnt_old = alive.sum(1)
        win = (~done) & (cnt_new == 1)
        lose = (~done) & (cnt_new == 0)
        prize_ |= win
        done |= win | lose
        alive = newalive
    return prize_.mean()
for pv in [0.3, 0.7]:
    check(f"Q13 simulation p={pv}: P(prize) ≈ 3p(1+p²)/((1+p)(1+p+p²))", abs(sim13(pv) - 3 * pv * (1 + pv * pv) / ((1 + pv) * (1 + pv + pv * pv))) < 0.006)
pv = 0.6
# simulate (i) and (ii) with r = 3
def sim_rounds(pv, N=300000):
    rounds = rng.geometric(1 - pv, size=(N, 3))   # round in which each fails
    srt = np.sort(rounds, axis=1)
    same3 = np.mean((srt[:, 0] == srt[:, 2]))
    two_in_3 = np.mean((srt[:, 1] == 3) & (srt[:, 2] == 3) & (srt[:, 0] < 3))
    return same3, two_in_3
s3, t3 = sim_rounds(pv)
check("Q13(i) simulation: P(all three same round) = q³/(1-p³)", abs(s3 - float(P_i.subs(p, pv))) < 0.004)
check("Q13(ii) simulation r=3: 3(1-p^{r-1})p^{2r-2}q²", abs(t3 - float(P_ii(3).subs(p, pv))) < 0.004)

# ---------------------------------------------------------------- Q14 test for the variance
Phi = stats.norm.cdf
ok = True
for nn in [1, 4, 25]:
    s0, s1, za = 1.0, 3.0, 1.96
    c = za * s0 / math.sqrt(nn)
    alpha = 1 - (Phi(c * math.sqrt(nn) / s0) - Phi(-c * math.sqrt(nn) / s0))
    beta = Phi(c * math.sqrt(nn) / s1) - Phi(-c * math.sqrt(nn) / s1)
    ok &= abs(alpha - 0.05) < 1e-3 and abs(beta - (2 * Phi(za * s0 / s1) - 1)) < 1e-12
check("Q14 c = z_α σ0/√n gives size α; β = 2Φ(z_α σ0/σ1) - 1, independent of n", ok)
check("Q14 β < 0.05 needs z_α σ0/σ1 < 0.063; with z_α ≥ 1.96: σ1/σ0 > 1.960/0.063 ≈ 31.1",
      abs(1.960 / 0.063 - 31.11) < 0.01 and abs(2 * Phi(0.063) - 1 - 0.05) < 2e-3)
Nsim = 200000; nn = 4; s0 = 1; s1 = 32
c = 1.96 * s0 / math.sqrt(nn)
xb1 = rng.normal(0, s1 / math.sqrt(nn), Nsim)
check("Q14 simulation σ1/σ0 = 32: β ≈ 0.049 < 0.05", abs(np.mean(np.abs(xb1) < c) - (2 * Phi(1.96 / 32) - 1)) < 0.003 and 2 * Phi(1.96 / 32) - 1 < 0.05)

# ---------------------------------------------------------------- cross-checks: 2004 Hints and Answers (OCR)
al = sp.symbols("al", positive=True)
# Q4: S/T = (pi/4) cos a (2 - cos^2 a); maximum where cos^2 a = 2/3, value (pi/3) sqrt(2/3) > sqrt(2/3) > 4/5
rat = sp.pi / 4 * sp.cos(al) * (2 - sp.cos(al)**2)
amax = sp.acos(sp.sqrt(sp.Rational(2, 3)))
check("H&A Q4 d/da of ratio vanishes at cos^2 a = 2/3; max = (pi/3)sqrt(2/3) > 4/5",
      abs(float(sp.diff(rat, al).subs(al, amax))) < 1e-14 and abs(float(rat.subs(al, amax) - sp.pi / 3 * sp.sqrt(sp.Rational(2, 3)))) < 1e-14
      and sp.Rational(16, 24) > sp.Rational(16, 25))
# Q7: integration by parts: I_{n+1} = -1/(n 2^n) + I_n
tt = sp.symbols("tt", positive=True)
In = lambda n: sp.integrate(tt**(n - 1) / (tt + 1)**n, (tt, 0, 1))
check("H&A Q7 I_{n+1} = I_n - 1/(n 2^n) for n = 1..5 (exact)",
      all(sp.simplify(In(n + 1) - In(n) + sp.Rational(1, n * 2**n)) == 0 for n in range(1, 6)))
# Q8: H&A's curves through (1,1), (2,2), (4,4)
X_, Y_ = sp.symbols("X_ Y_")
check("H&A Q8 y^2+(x-1)^2=1, y^2=2x, (x+2)^2-2y^2=4 are y^2 = Cx^2 + 2x with C = -1, 0, 1/2",
      sp.expand(Y_**2 + (X_ - 1)**2 - 1 - (Y_**2 - (-X_**2 + 2 * X_))) == 0
      and sp.expand((X_ + 2)**2 - 2 * Y_**2 - 4 + 2 * (Y_**2 - (X_**2 / 2 + 2 * X_))) == 0)
# Q9: H&A says the hoop turns opposite to the mouse; the moment beyond the limit is in the mouse's sense (see scheme)
th_ = 2 * math.atan(0.4) + 0.1
mom_N = math.sin(th_); mom_F = -0.4 * (1 + math.cos(th_))    # per unit a N; anticlockwise positive, mouse moving anticlockwise
check("H&A Q9 disagreement: with F = muN the net moment (N part + friction part) is anticlockwise, the mouse's sense",
      mom_N + mom_F > 0 and mom_F < 0)
# Q12: relative error (9/24 - e^-1)/(9/24) ~ 2%
check("H&A Q12 relative error 1 - (8/3)e^-1 = 0.019 (about 2%)", abs((1 - 8 / 3 * math.exp(-1)) - 0.0190) < 5e-4)
# Q14: H&A bound 1.960/0.063 = 280/9 = 31.1 ('about 30')
check("H&A Q14 1.960/0.063 = 280/9", Fr(1960, 63) == Fr(280, 9))

print()
print(f"{len(FAILS)} failure(s)" if FAILS else "ALL CHECKS PASS")
sys.exit(1 if FAILS else 0)
