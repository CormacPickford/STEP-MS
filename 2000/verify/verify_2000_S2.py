"""Independent checks of every numerical/algebraic answer in the 2000 STEP II mark scheme.

Run:  python3 2000/verify/verify_2000_S2.py
Each check prints PASS/FAIL; the script exits non-zero if any check fails.
"""
import math
import random
import sys
from fractions import Fraction as Fr

import mpmath as mp
import numpy as np
import sympy as sp
from scipy import integrate, stats

FAILS = []
random.seed(2000)
rng = np.random.default_rng(2000)


def check(name, cond):
    print(("PASS  " if cond else "FAIL  ") + name)
    if not cond:
        FAILS.append(name)


x, y, t, th, k, lam = sp.symbols("x y t theta k lambda", real=True)

# ---------------------------------------------------------------- Q1 unit fractions
ok = all(Fr(1, N) == Fr(1, N + 1) + Fr(1, N * (N + 1)) for N in range(2, 500))
check("Q1 1/N = 1/(N+1) + 1/(N(N+1)) for N = 2..499", ok)
check("Q1 examples: 1/2 = 1/3 + 1/6, 1/3 = 1/4 + 1/12", Fr(1, 2) == Fr(1, 3) + Fr(1, 6) and Fr(1, 3) == Fr(1, 4) + Fr(1, 12))
a, b, N = sp.symbols("a b N", positive=True)
check("Q1 1/N = 1/a + 1/b  <=>  (a-N)(b-N) = N^2 (after clearing ab N)",
      sp.expand((a - N) * (b - N) - N**2 - (a * b - N * (a + b))) == 0)
check("Q1 2/N = 1/a + 1/b  <=>  (2a-N)(2b-N) = N^2 (after clearing)",
      sp.expand((2 * a - N) * (2 * b - N) - N**2 - 2 * (2 * a * b - N * (a + b))) == 0)


def reps(num, Nn):
    """All {a,b}, a<b, with num/Nn = 1/a + 1/b (exhaustive: a ranges up to 2Nn/num)."""
    out = []
    target = Fr(num, Nn)
    for aa in range(1, 2 * Nn // num + 2):
        rest = target - Fr(1, aa)
        if rest > 0 and rest.numerator == 1 and rest.denominator > aa:
            out.append((aa, rest.denominator))
    return out


primes = list(sp.primerange(2, 400))
check("Q1 N prime: exactly one representation, {N+1, N^2+N} (exhaustive, primes < 400)",
      all(reps(1, p) == [(p + 1, p * p + p)] for p in primes))
check("Q1 N = 6 (not prime) has several representations (uniqueness needs primality)", len(reps(1, 6)) > 1)
check("Q1 2/N, N odd prime: exactly one representation, {(N+1)/2, (N^2+N)/2} (exhaustive, 3 <= p < 400)",
      all(reps(2, p) == [((p + 1) // 2, (p * p + p) // 2)] for p in primes if p > 2))
check("Q1 2/2 = 1 is not a sum of two distinct unit fractions (why N > 2 is needed)", reps(2, 2) == [])

# ---------------------------------------------------------------- Q2 repeated factors
q = sp.Function("q")
p2 = (x - a) ** 2 * q(x)
check("Q2 p = (x-a)^2 q  =>  p'(a) = 0", sp.simplify(sp.diff(p2, x).subs(x, a)) == 0)
p4 = (x - a) ** 4 * q(x)
check("Q2 p = (x-a)^4 q  =>  p(a) = p'(a) = p''(a) = p'''(a) = 0",
      all(sp.simplify(sp.diff(p4, x, j).subs(x, a)) == 0 for j in range(4)))
kk = sp.symbols("kk")
P = x**6 + 4 * x**5 - 5 * x**4 - 40 * x**3 - 40 * x**2 + 32 * x + kk
P3 = sp.diff(P, x, 3)
check("Q2 p''' = 120(x+2)(x+1)(x-1)", sp.expand(P3 - 120 * (x + 2) * (x + 1) * (x - 1)) == 0)
P2 = sp.diff(P, x, 2)
check("Q2 p''(-2) = 0, p''(1) = -270, p''(-1) = 50",
      (P2.subs(x, -2), P2.subs(x, 1), P2.subs(x, -1)) == (0, -270, 50))
check("Q2 p'(-2) = 0", sp.diff(P, x).subs(x, -2) == 0)
check("Q2 p(-2) = 0 gives k = 48", sp.solve(P.subs(x, -2), kk) == [48])
check("Q2 with k = 48, p = (x+2)^4 (x-1)(x-3)", sp.expand(P.subs(kk, 48) - (x + 2) ** 4 * (x - 1) * (x - 3)) == 0)

# ---------------------------------------------------------------- Q3 small errors in a triangle
bb, cc, AA = sp.symbols("bb cc AA", positive=True)
aexpr = sp.sqrt(bb**2 + cc**2 - 2 * bb * cc * sp.cos(AA))
pt = {bb: 8, cc: 3, AA: sp.pi / 3}
check("Q3 a = 7 at b=8, c=3, A=pi/3", sp.simplify(aexpr.subs(pt)) == 7)
grads = [sp.simplify(sp.diff(aexpr, v).subs(pt)) for v in (bb, cc, AA)]
check("Q3 partial derivatives 13/14, -1/7, 12 sqrt3/7",
      [sp.simplify(g_ - h_) for g_, h_ in zip(grads, [sp.Rational(13, 14), -sp.Rational(1, 7), 12 * sp.sqrt(3) / 7])]
      == [0, 0, 0])
e1, e2, e3 = 2e-5, -3e-5, 1e-5
exact = float(aexpr.subs({bb: 8 + e1, cc: 3 + e2, AA: sp.pi / 3 + e3}))
eta = (13 * e1 - 2 * e2 + 24 * math.sqrt(3) * e3) / 14
check("Q3 a - 7 = eta to second order (numerical, eps ~ 1e-5)", abs(exact - 7 - eta) < 1e-9)
etamax = (13 * 2e-3 + 2 * 4.9e-2 + 24 * math.sqrt(3) * math.sqrt(3) * 1e-3) / 14
check("Q3 max |eta| = (0.026 + 0.098 + 0.072)/14 = 0.014", abs(etamax - 0.014) < 1e-15)
check("Q3 each bound's contribution: 13*0.002, 2*0.049, 72*0.001",
      abs(13 * 2e-3 - 0.026) < 1e-15 and abs(2 * 4.9e-2 - 0.098) < 1e-15 and abs(24 * 3 * 1e-3 - 0.072) < 1e-15)

# ---------------------------------------------------------------- Q4 de Moivre and arctan identities
z = (5 - sp.I) ** 2 * (1 + sp.I)
check("Q4 (5-i)^2 (1+i) = 34 + 14i", sp.expand(z) == 34 + 14 * sp.I)
check("Q4 arctan(7/17) + 2 arctan(1/5) = pi/4 (mpmath, 50 dp)",
      abs(mp.atan(mp.mpf(7) / 17) + 2 * mp.atan(mp.mpf(1) / 5) - mp.pi / 4) < mp.mpf(10) ** -45)
w = (4 + sp.I) ** 3 * (20 + sp.I) * (1985 + sp.I)
check("Q4 (4+i)^3 = 52 + 47i", sp.expand((4 + sp.I) ** 3) == 52 + 47 * sp.I)
check("Q4 (4+i)^3 (20+i) = 993 + 992i", sp.expand((4 + sp.I) ** 3 * (20 + sp.I)) == 993 + 992 * sp.I)
check("Q4 (4+i)^3 (20+i)(1985+i) = 1970113 (1+i)", sp.expand(w) == 1970113 * (1 + sp.I))
check("Q4 3 arctan(1/4) + arctan(1/20) + arctan(1/1985) = pi/4 (mpmath, 50 dp)",
      abs(3 * mp.atan(mp.mpf(1) / 4) + mp.atan(mp.mpf(1) / 20) + mp.atan(mp.mpf(1) / 1985) - mp.pi / 4)
      < mp.mpf(10) ** -45)
check("Q4 sum of the four angles lies in (0, pi/2), so no multiple of 2pi is lost",
      0 < 3 * math.atan(0.25) + math.atan(0.05) + math.atan(1 / 1985) < math.pi / 2)
ok = True
for n_ in range(1, 9):
    th_ = random.uniform(-3, 3)
    ok &= abs((complex(math.cos(th_), math.sin(th_))) ** n_ - complex(math.cos(n_ * th_), math.sin(n_ * th_))) < 1e-12
check("Q4 de Moivre for n = 1..8 at random angles", ok)

# ---------------------------------------------------------------- Q5 least-squares slope
f = sp.Function("f")
kap = sp.symbols("kappa", positive=True)  # kappa = pi/n
fx = sp.sin(kap * x)
lam_expr = 3 * sp.integrate(x * fx, (x, 0, 1))
J = sp.integrate((fx - lam * x) ** 2, (x, 0, 1))
check("Q5 dJ/dlambda = 0 at lambda = 3 int x f (f = sin(kappa x))",
      sp.simplify(sp.diff(J, lam).subs(lam, lam_expr)) == 0)
check("Q5 d2J/dlambda2 = 2/3 > 0 (a minimum)", sp.simplify(sp.diff(J, lam, 2)) == sp.Rational(2, 3))
check("Q5 R^2 = int f^2 - lambda^2/3 at the optimum",
      sp.simplify(J.subs(lam, lam_expr) - (sp.integrate(fx**2, (x, 0, 1)) - lam_expr**2 / 3)) == 0)
check("Q5 lambda = 3(sin k - k cos k)/k^2 with k = pi/n",
      sp.simplify(lam_expr - 3 * (sp.sin(kap) - kap * sp.cos(kap)) / kap**2) == 0)
ser = sp.series(lam_expr, kap, 0, 5).removeO()
check("Q5 lambda = k - k^3/10 + O(k^5), so lambda ~ pi/n", sp.simplify(ser - (kap - kap**3 / 10)) == 0)
I2 = sp.integrate(fx**2, (x, 0, 1))
check("Q5 int f^2 = 1/2 - sin(2k)/(4k)", sp.simplify(I2 - (sp.Rational(1, 2) - sp.sin(2 * kap) / (4 * kap))) == 0)
check("Q5 int f^2 = k^2/3 + O(k^4) (the approximations in the note)",
      sp.simplify(sp.series(I2, kap, 0, 4).removeO() - kap**2 / 3) == 0)
R2 = I2 - lam_expr**2 / 3
check("Q5 R^2 = k^6/1575 + O(k^8)", sp.simplify(sp.series(R2, kap, 0, 8).removeO() - kap**6 / 1575) == 0)
check("Q5 R -> 0: R^2 at n = 1000 below 1e-17", float(R2.subs(kap, math.pi / 1000)) < 1e-17)
check("Q5 numerical: n = 10, lambda by quadrature matches formula",
      abs(3 * integrate.quad(lambda s: s * math.sin(math.pi * s / 10), 0, 1)[0] - float(lam_expr.subs(kap, math.pi / 10)))
      < 1e-12)

# ---------------------------------------------------------------- Q6 the t substitution
tt = sp.tan(th / 2)
check("Q6 sin(theta) = 2t/(1+t^2)", sp.simplify(sp.sin(th) - 2 * tt / (1 + tt**2)) == 0)
check("Q6 cos(theta) = (1-t^2)/(1+t^2)", sp.simplify(sp.cos(th) - (1 - tt**2) / (1 + tt**2)) == 0)
ok = all(abs((1 + math.cos(v)) / math.sin(v) - math.tan(math.pi / 2 - v / 2)) < 1e-10
         for v in np.linspace(0.1, 3.0, 30))
check("Q6 (1+cos)/sin = tan(pi/2 - theta/2) (30 points)", ok)
ok = True
for al in np.linspace(0.05, math.pi / 2 - 0.05, 25):
    I = integrate.quad(lambda v: 1 / (1 + math.cos(al) * math.sin(v)), 0, math.pi / 2, epsabs=1e-13)[0]
    ok &= abs(I - al / math.sin(al)) < 1e-10
    I2n = integrate.quad(lambda v: 1 / (1 + math.sin(al) * math.cos(v)), 0, math.pi / 2, epsabs=1e-13)[0]
    ok &= abs(I2n - (math.pi / 2 - al) / math.cos(al)) < 1e-10
check("Q6 int 1/(1+cos a sin th) = a/sin a and int 1/(1+sin a cos th) = (pi/2-a)/cos a (25 values of a)", ok)
ok = True
for al in np.linspace(0.05, math.pi / 2 - 0.05, 10):
    It = integrate.quad(lambda s: 2 / (1 + 2 * s * math.cos(al) + s * s), 0, 1, epsabs=1e-13)[0]
    ok &= abs(It - al / math.sin(al)) < 1e-10
check("Q6 transformed integral int_0^1 2/(t^2 + 2t cos a + 1) dt = a/sin a", ok)

# ---------------------------------------------------------------- Q7 a line at a fixed angle
sv = sp.Matrix([sp.cos(th) + sp.sqrt(3), sp.sqrt(2) * sp.sin(th), sp.cos(th) - sp.sqrt(3)])
check("Q7 |s|^2 = 8 for all theta", sp.simplify(sv.dot(sv)) == 8)
mvec = sp.Matrix([1, 0, -1])
check("Q7 s.(1,0,-1) = 2 sqrt3 for all theta", sp.simplify(sv.dot(mvec)) == 2 * sp.sqrt(3))
check("Q7 cos(angle) = sqrt3/2, angle pi/6", sp.simplify(sv.dot(mvec) / (sp.sqrt(8) * sp.sqrt(2))) == sp.sqrt(3) / 2)
A_, B_, C_ = sp.symbols("A_ B_ C_")
dot = sp.expand(sv.dot(sp.Matrix([A_, B_, C_])))
coeffs = sp.Poly(dot.subs({sp.cos(th): sp.Symbol("cth"), sp.sin(th): sp.Symbol("sth")}),
                 sp.Symbol("cth"), sp.Symbol("sth")).as_dict()
check("Q7 s.(a,b,c) independent of theta iff a + c = 0 and b = 0",
      sp.simplify(coeffs[(1, 0)] - (A_ + C_)) == 0 and sp.simplify(coeffs[(0, 1)] - sp.sqrt(2) * B_) == 0)
lamP = sp.solve(sp.Symbol("L") * (sv[0] - sv[2]) - 4 * sp.sqrt(3), sp.Symbol("L"))
check("Q7 l meets x - z = 4 sqrt3 at lambda = 2", lamP == [2])
Pv = 2 * sv
Cc = sp.Matrix([2 * sp.sqrt(3), 0, -2 * sp.sqrt(3)])
check("Q7 centre (2sqrt3, 0, -2sqrt3) lies on m (mu = 2 sqrt3) and in the plane",
      Cc == 2 * sp.sqrt(3) * mvec and sp.simplify(Cc[0] - Cc[2] - 4 * sp.sqrt(3)) == 0)
check("Q7 |P - C|^2 = 8: radius 2 sqrt2", sp.simplify((Pv - Cc).dot(Pv - Cc)) == 8)
check("Q7 P - C perpendicular to m", sp.simplify((Pv - Cc).dot(mvec)) == 0)
check("Q7 P - C = 2sqrt2 (cos th e1 + sin th e2), e1 = (1,0,1)/sqrt2, e2 = j: whole circle traced",
      sp.simplify(Pv - Cc - 2 * sp.sqrt(2) * (sp.cos(th) * sp.Matrix([1, 0, 1]) / sp.sqrt(2)
                                              + sp.sin(th) * sp.Matrix([0, 1, 0]))) == sp.zeros(3, 1))

# ---------------------------------------------------------------- Q8 separable equations
ysol = (sp.exp(-x**2) + 2) ** 2 - 3
check("Q8(i) y = (e^{-x^2} + 2)^2 - 3 satisfies the ODE",
      sp.simplify(sp.diff(ysol, x) + 4 * x * sp.exp(-x**2) * sp.sqrt(ysol + 3)) == 0)
check("Q8(i) y(0) = 6", ysol.subs(x, 0) == 6)
check("Q8(i) y -> 1 as x -> oo", sp.limit(ysol, x, sp.oo) == 1)
sol = integrate.solve_ivp(lambda s, Y: [-4 * s * math.exp(-s * s) * math.sqrt(Y[0] + 3)], [0, 6], [6.0],
                          rtol=1e-11, atol=1e-12)
check("Q8(i) numerical solution reaches y = 1.000 at x = 6", abs(sol.y[0, -1] - 1) < 1e-8)
Cc8 = sp.symbols("C8", real=True)
y2 = sp.sqrt(sp.exp(6 * x**2) / 6 + Cc8) - 3
check("Q8(ii) k = 2: y = sqrt(e^{6x^2}/6 + C) - 3 satisfies y' = x e^{6x^2} (y+3)^{-1}",
      sp.simplify(sp.diff(y2, x) - x * sp.exp(6 * x**2) / (y2 + 3)) == 0)
check("Q8(ii) e^{-3x^2} y -> 1/sqrt6 (C = 5)", sp.limit(sp.exp(-3 * x**2) * y2.subs(Cc8, 5), x, sp.oo) == 1 / sp.sqrt(6))
check("Q8(ii) e^{-3x^2} y -> 1/sqrt6 (C = -1/10, y+3 > 0 for x >= 0)",
      sp.limit(sp.exp(-3 * x**2) * y2.subs(Cc8, -sp.Rational(1, 10)), x, sp.oo) == 1 / sp.sqrt(6))
ok = True
for kv in (1, 3, sp.Rational(1, 2)):
    yk = (kv * sp.exp(6 * x**2) / 12 + 1) ** (1 / sp.S(kv)) - 3
    ok &= sp.simplify(sp.diff(yk, x) - x * sp.exp(6 * x**2) * (yk + 3) ** (1 - kv)) == 0
    lim = sp.limit(sp.exp(-3 * x**2) * yk, x, sp.oo)
    ok &= lim in (0, sp.oo)
check("Q8(ii) k = 1, 3, 1/2 give limit 0 or infinity (only k = 2 works among k > 0)", ok)

# ---------------------------------------------------------------- Q9 free fall with resistance
g_, k_ = 9.8, 0.3
vJ = lambda s: g_ / k_ * (1 - math.exp(-k_ * s))
sol = integrate.solve_ivp(lambda s, V: [g_ - k_ * V[0]], [0, 20], [0.0], rtol=1e-12, atol=1e-12, dense_output=True)
check("Q9 Jane: v = (g/k)(1 - e^{-kt}) matches numerical solution", abs(sol.sol(7.0)[0] - vJ(7.0)) < 1e-8)
check("Q9 Jane reaches g/(3k) at t = ln(3/2)/k", abs(vJ(math.log(1.5) / k_) - g_ / (3 * k_)) < 1e-12)
vv = sp.symbols("v", positive=True)
gs, ks = sp.symbols("g k", positive=True)
check("Q9 Karen's terminal speed: g - kv - (2k^2/g)v^2 = 0 at v = g/(2k)",
      sp.simplify((gs - ks * vv - 2 * ks**2 / gs * vv**2).subs(vv, gs / (2 * ks))) == 0)
check("Q9 g - kv - 2k^2v^2/g = g(1 - 2w)(1 + w) with w = kv/g",
      sp.simplify(gs - ks * vv - 2 * ks**2 / gs * vv**2 - gs * (1 - 2 * ks * vv / gs) * (1 + ks * vv / gs)) == 0)
wv = sp.symbols("w")
check("Q9 1/((1-2w)(1+w)) = (1/3)(2/(1-2w) + 1/(1+w))",
      sp.simplify(1 / ((1 - 2 * wv) * (1 + wv)) - (2 / (1 - 2 * wv) + 1 / (1 + wv)) / 3) == 0)
TK = sp.integrate(1 / (gs - ks * vv - 2 * ks**2 / gs * vv**2), (vv, 0, gs / (3 * ks)))
check("Q9 Karen's time to g/(3k) is ln4/(3k) = (2/(3k)) ln 2", sp.simplify(TK - sp.log(4) / (3 * ks)) == 0)
evt = lambda s, V: V[0] - g_ / (3 * k_)
evt.terminal = True
solK = integrate.solve_ivp(lambda s, V: [g_ - k_ * V[0] - 2 * k_**2 / g_ * V[0] ** 2], [0, 50], [0.0],
                           events=evt, rtol=1e-12, atol=1e-12)
check("Q9 numerical: Karen reaches g/(3k) at ln4/(3k)", abs(solK.t_events[0][0] - math.log(4) / (3 * k_)) < 1e-8)
solK2 = integrate.solve_ivp(lambda s, V: [g_ - k_ * V[0] - 2 * k_**2 / g_ * V[0] ** 2], [0, 200], [0.0],
                            rtol=1e-12, atol=1e-12)
check("Q9 numerical: Karen's speed stays below g/(2k)", np.all(solK2.y[0] < g_ / (2 * k_)))

# ---------------------------------------------------------------- Q10 pulleys
aA, bR, T2 = sp.symbols("aA bR T2")
G = sp.symbols("G", positive=True)
eqs = [sp.Eq(4 * G - 2 * T2, 4 * aA), sp.Eq(2 * G - T2, 2 * (-aA + bR)), sp.Eq(G - T2, (-aA - bR))]
s10 = sp.solve(eqs, [aA, bR, T2], dict=True)[0]
check("Q10 phase 2: A down g/5, pulley up g/5, relative acceleration 2g/5, T_BC = 8g/5",
      (s10[aA], s10[bR], s10[T2]) == (G / 5, 2 * G / 5, 8 * G / 5))
check("Q10 phase 2: B down g/5, C up 3g/5", (-s10[aA] + s10[bR], -(-s10[aA] - s10[bR])) == (G / 5, 3 * G / 5))
s1 = sp.solve([sp.Eq(2 * G - T2, 2 * bR), sp.Eq(T2 - G, bR)], [bR, T2], dict=True)[0]
check("Q10 phase 1 (A held): B down g/3, C up g/3, T = 4g/3", (s1[bR], s1[T2]) == (G / 3, 4 * G / 3))
Ts, tv = sp.symbols("T t", positive=True)
dist = G * Ts**2 / 6 + (G * Ts / 3) * tv + G / 10 * tv**2
check("Q10 B's total distance 0.6 g T^2 is reached at t = T after release",
      sp.solve(sp.Eq(dist, sp.Rational(3, 5) * G * Ts**2), tv) == [Ts])
check("Q10 speed of A then g T / 5", s10[aA] * Ts == G * Ts / 5)
# energy check: work by gravity = KE gain over phase 2 (t=T), masses 4,2,1, A from rest
vA, vB, vC = G * Ts / 5, G * Ts / 3 + G * Ts / 5, -G * Ts / 3 - 3 * G * Ts / 5
dA, dB = G * Ts**2 / 10, G * Ts**2 / 3 + G * Ts**2 / 10
dC = -(G * Ts**2 / 3 + 3 * G * Ts**2 / 10)
KE0 = sp.Rational(1, 2) * (2 + 1) * (G * Ts / 3) ** 2
KE1 = sp.Rational(1, 2) * (4 * vA**2 + 2 * vB**2 + 1 * vC**2)
check("Q10 energy conserved over phase 2 (A,B,C displacements down g T^2/10, 13gT^2/30, -19gT^2/30)",
      sp.simplify(KE1 - KE0 - G * (4 * dA + 2 * dB + 1 * dC)) == 0)
check("Q10 string to A: pulley rises as A falls (lengths consistent): dB + dC = -2 dA",
      sp.simplify(dB + dC + 2 * dA) == 0)

# ---------------------------------------------------------------- Q11 elastic string
gg = 9.8
m_, lam_, l0 = 0.5, 5 * gg, 1.5
e_eq = m_ * gg * l0 / lam_
check("Q11 equilibrium extension 0.15 m", abs(e_eq - 0.15) < 1e-12)
EPE = lam_ * 0.5**2 / (2 * l0)
v2 = 2 * (EPE - m_ * gg * 0.5) / m_
check("Q11 at natural length v^2 = 2g/3 > 0, so string goes slack", abs(v2 - 2 * gg / 3) < 1e-12 and v2 > 0)
check("Q11 further rise 1/3 m; top 7/6 m below the ceiling", abs(v2 / (2 * gg) - 1 / 3) < 1e-12
      and 1.5 - v2 / (2 * gg) > 0)
w2 = lam_ / (l0 * m_)
check("Q11 omega^2 = 20g/3", abs(w2 - 20 * gg / 3) < 1e-12)
Tgiven = math.sqrt(8 / (3 * gg)) + math.sqrt(3 / (5 * gg)) * (math.pi - math.acos(3 / 7))


def rhs11(s, Y):
    xpos, vel = Y  # xpos = distance below A, down positive
    ext = xpos - l0
    tension = lam_ * ext / l0 if ext > 0 else 0.0
    return [vel, gg - tension / m_]


ev = lambda s, Y: Y[1]  # P returns to its start with zero velocity (lowest point): v changes sign + to -
ev.direction = -1
ev.terminal = False
sol11 = integrate.solve_ivp(rhs11, [0, 3], [2.0, 0.0], events=ev, rtol=1e-12, atol=1e-13, max_step=1e-3)
tret = [tv_ for tv_ in sol11.t_events[0] if tv_ > 0.1][0]
ireturn = [i for i, tv_ in enumerate(sol11.t_events[0]) if tv_ > 0.1][0]
check("Q11 simulated: P is back at its start (2 m below A) when it next comes to rest",
      abs(sol11.y_events[0][ireturn][0] - 2.0) < 1e-7)
check("Q11 simulated return time equals the given expression", abs(tret - Tgiven) < 1e-6)
check("Q11 simulated highest point 7/6 m below A (never reaches ceiling)", abs(np.min(sol11.y[0]) - 7 / 6) < 1e-6)

# ---------------------------------------------------------------- Q12 commuting
A = 1 - stats.norm.cdf(20 / 13)
B = 1 - stats.norm.cdf(2)
check("Q12 KX: total N(85,169), late if > 105: P = 1 - Phi(20/13)", abs(stats.norm.sf(105, 85, 13) - A) < 1e-15)
check("Q12 LS: total N(90,25), late if > 100: P = 1 - Phi(2)", abs(stats.norm.sf(100, 90, 5) - B) < 1e-15)
check("Q12 A > B (20/13 < 2)", A > B and 20 / 13 < 2)
sim = rng.normal(55, 5, 400000) + rng.normal(30, 12, 400000)
check("Q12 simulation of KX route late fraction ~ A", abs(np.mean(sim > 105) - A) < 0.002)
pp = sp.symbols("p")
As, Bs = sp.symbols("A B", positive=True)
check("Q12 p A/(pA + (1-p)B) = 3/5  =>  p = 3B/(2A+3B)",
      sp.solve(sp.Eq(pp * As / (pp * As + (1 - pp) * Bs), sp.Rational(3, 5)), pp) == [3 * Bs / (2 * As + 3 * Bs)])
check("Q12 numerically p ~ 0.355 (A = 0.0620, B = 0.0228)", abs(3 * B / (2 * A + 3 * B) - 0.3550) < 5e-4)

# ---------------------------------------------------------------- Q13 voles
def pN_exact(Nn):
    return Fr(math.comb(200, 11) * math.comb(Nn - 200, 189), math.comb(Nn, 200))


kconst = Fr(math.factorial(200) ** 2, math.factorial(11) * math.factorial(189) ** 2)
ok = all(pN_exact(Nn) == kconst * Fr(math.factorial(Nn - 200) ** 2, math.factorial(Nn) * math.factorial(Nn - 389))
         for Nn in (389, 400, 1000, 3636))
check("Q13 p_N = k ((N-200)!)^2 / (N!(N-389)!), k = (200!)^2/(11! (189!)^2)", ok)
check("Q13 p_N / p_{N-1} = (N-200)^2/(N(N-389)) (N = 3000, 3636, 3637)",
      all(pN_exact(Nn) / pN_exact(Nn - 1) == Fr((Nn - 200) ** 2, Nn * (Nn - 389)) for Nn in (3000, 3636, 3637)))
vals = [(float(sp.log(sp.binomial(200, 11)) + sp.log(sp.binomial(Nn - 200, 189)) - sp.log(sp.binomial(Nn, 200))), Nn)
        for Nn in range(3600, 3680)]
check("Q13 maximum at N = 3636 (scan 3600..3679)", max(vals)[1] == 3636)
check("Q13 ratio > 1 iff 11N < 40000, i.e. N <= 3636", 11 * 3636 < 40000 < 11 * 3637)
check("Q13 Vandermonde: sum_j C(389,j) C(3247,200-j) = C(3636,200)",
      sum(math.comb(389, j) * math.comb(3247, 200 - j) for j in range(201)) == math.comb(3636, 200))
check("Q13 3636 - 389 = 3247, 200 + 189 = 389", 3636 - 389 == 3247 and 200 + 189 == 389)

# ---------------------------------------------------------------- Q14 median of uniforms
n = sp.symbols("n", positive=True, integer=True)
ok = True
for nv in range(1, 8):
    kv = sp.factorial(2 * nv + 1) / sp.factorial(nv) ** 2
    ok &= sp.integrate(kv * y**nv * (1 - y) ** nv, (y, 0, 1)) == 1
    EY = sp.integrate(kv * y ** (nv + 1) * (1 - y) ** nv, (y, 0, 1))
    EY2 = sp.integrate(kv * y ** (nv + 2) * (1 - y) ** nv, (y, 0, 1))
    ok &= EY == sp.Rational(1, 2) and sp.simplify(EY2 - EY**2 - sp.Rational(1, 4 * (2 * nv + 3))) == 0
check("Q14 k = (2n+1)!/(n!)^2, E(Y) = 1/2, Var(Y) = 1/(4(2n+3)) for n = 1..7", ok)
check("Q14 E(Y^2) = (n+2)/(2(2n+3)) via the beta integral (general n)",
      sp.simplify(sp.factorial(2 * n + 1) / sp.factorial(n) ** 2 * sp.factorial(n + 2) * sp.factorial(n)
                  / sp.factorial(2 * n + 3) - (n + 2) / (2 * (2 * n + 3))) == 0)
samples = rng.random((200000, 11))
med = np.median(samples, axis=1)
check("Q14 simulation n = 5: Var(median) ~ 1/52", abs(np.var(med) - 1 / 52) < 3e-4)
check("Q14 Var(Xbar) = 1/(12(2n+1)) < Var(Y) = 1/(4(2n+3)) for all n >= 1 (24n+12 > 8n+12)",
      all(Fr(1, 12 * (2 * m + 1)) < Fr(1, 4 * (2 * m + 3)) for m in range(1, 1000)))
check("Q14 n Var(Y) -> 1/8 and n Var(Xbar) -> 1/24",
      sp.limit(n / (4 * (2 * n + 3)), n, sp.oo) == sp.Rational(1, 8)
      and sp.limit(n / (12 * (2 * n + 1)), n, sp.oo) == sp.Rational(1, 24))
d = 0.3
pY = 2 * stats.norm.cdf(d * math.sqrt(8)) - 1
pX = 2 * stats.norm.cdf(d * math.sqrt(24)) - 1
check("Q14 limiting probabilities 2Phi(d sqrt8)-1 < 2Phi(d sqrt24)-1 (d = 0.3)", pY < pX)

# ---------------------------------------------------------------- cross-checks: 2000 Hints and Answers (S. Siklos)
hx, hn, hk, hT, ht = sp.symbols("hx hn hk hT ht", positive=True)
I_ = sp.I
check("H&A Q4 (5-i)^2(1+i) = 34+14i and (4+i)^3(20+i)(1-i) = (52+47i)(21-19i) = 1985 - i",
      sp.expand((5 - I_)**2 * (1 + I_)) == 34 + 14 * I_ and sp.expand((4 + I_)**3 * (20 + I_)) == 993 + 992 * I_
      and sp.expand((52 + 47 * I_) * (21 - 19 * I_)) == 1985 - I_ and sp.expand((4 + I_)**3 * (20 + I_) * (1 - I_)) == 1985 - I_)
mp.mp.dps = 40
check("H&A Q4 3atan(1/4) + atan(1/20) - pi/4 = -atan(1/1985)",
      abs(3 * mp.atan(mp.mpf(1) / 4) + mp.atan(mp.mpf(1) / 20) - mp.pi / 4 + mp.atan(mp.mpf(1) / 1985)) < mp.mpf(10)**-35)
check("H&A Q5 int_0^1 (pi x/n)^2 dx = pi^2/(3n^2) = (1/3) lambda^2 with lambda = pi/n, so R^2 ~ 0",
      sp.simplify(sp.integrate((sp.pi * hx / hn)**2, (hx, 0, 1)) - sp.Rational(1, 3) * (sp.pi / hn)**2) == 0)
check("H&A Q5 lambda/3 = -(n/pi)cos(pi/n) + (n/pi)^2 sin(pi/n) ~ pi/(3n) to leading order",
      sp.limit((-(hn / sp.pi) * sp.cos(sp.pi / hn) + (hn / sp.pi)**2 * sp.sin(sp.pi / hn)) * hn, hn, sp.oo) == sp.pi / 3)
check("H&A Q8 y = 1 + 4e^{-x^2} + e^{-2x^2} equals (e^{-x^2}+2)^2 - 3",
      sp.expand(1 + 4 * sp.exp(-hx**2) + sp.exp(-2 * hx**2) - ((sp.exp(-hx**2) + 2)**2 - 3)) == 0)
check("H&A Q9 Karen's fall time (2/(3k)) ln 2 = ln 4/(3k)", sp.simplify(2 * sp.log(2) / (3 * hk) - sp.log(4) / (3 * hk)) == 0)
check("H&A Q10 3t^2 + 10Tt - 13T^2 = (t - T)(3t + 13T)", sp.expand((ht - hT) * (3 * ht + 13 * hT) - (3 * ht**2 + 10 * hT * ht - 13 * hT**2)) == 0)
check("H&A Q11 height reached above start 5/6 m: 0.5 g h = 5g/12", abs(5 / 12 / 0.5 - 5 / 6) < 1e-15 and abs(2 - 5 / 6 - 7 / 6) < 1e-15)
check("H&A Q14 var(Y) = 1/(8n+12) = 1/(4(2n+3))", sp.simplify(1 / (8 * hn + 12) - 1 / (4 * (2 * hn + 3))) == 0)

print()
if FAILS:
    print(f"{len(FAILS)} check(s) FAILED")
    sys.exit(1)
print("All checks passed.")
