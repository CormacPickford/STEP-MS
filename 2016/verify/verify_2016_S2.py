"""Independent checks of every answer in 2016-S2-MS.tex.  Exits non-zero on any failure."""
import itertools
import math
import random
import sys

import numpy as np
import sympy as sp
from mpmath import mp, mpf, quad, pi as mpi, sin as msin, cos as mcos, tan as mtan, log as mlog
from scipy.integrate import solve_ivp
from scipy.optimize import minimize

mp.dps = 30
RESULTS = []
random.seed(2016)


def check(name, ok):
    RESULTS.append(bool(ok))
    print(("PASS " if ok else "FAIL ") + name)


def close(a, b, tol=1e-9):
    return abs(float(a) - float(b)) <= tol * max(1.0, abs(float(b)))


x, t, p, q, a, b, c, d, e = sp.symbols('x t p q a b c d e', real=True)
Z = lambda ex: sp.simplify(ex) == 0

# ---------------- Q1
X, Y = sp.symbols('X Y')
sol = sp.solve([Y - p**3 - sp.Rational(3, 2) * p * (X - p**2), Y - q**3 - sp.Rational(3, 2) * q * (X - q**2)], [X, Y], dict=True)[0]
check("Q1 tangent intersection", Z(sol[X] - (p*p + p*q + q*q) / 3) and Z(sol[Y] - p*q*(p+q) / 2))
check("Q1 locus 4y^2=3x-1 when pq=-1", Z((4 * sol[Y]**2 - 3 * sol[X] + 1).subs(q, -1/p)))
check("Q1 meeting factorisation", Z(4*t**6 - 3*t**2 + 1 - (2*t**2 - 1)**2 * (t**2 + 1)))
s = 1 / sp.sqrt(2)
slope_c2 = sp.Rational(3, 8) / (s**3)        # 8 y y' = 3
check("Q1 contact points and common tangent", Z(s**2 - sp.Rational(1, 2)) and Z(s**3 - sp.sqrt(2)/4) and Z(sp.Rational(3, 2)*s - slope_c2))

# ---------------- Q2
F = lambda A, B, C: (A+B+C)**3 - 6*(A+B+C)*(A*A+B*B+C*C) + 8*(A**3+B**3+C**3)
check("Q2 factorisation", sp.expand(F(a, b, c) + 3*(a+b-c)*(b+c-a)*(c+a-b)) == 0)
S = a+b+d+e
G = S**3 - 6*S*(a*a+b*b+d*d+e*e) + 8*(a**3+b**3+d**3+e**3)
check("Q2 G = F(a,b,d+e)+12de(a+b-d-e)", sp.expand(G - F(a, b, d+e) - 12*d*e*(a+b-d-e)) == 0)
check("Q2 four-letter factorisation", sp.expand(G - 3*(a+b-d-e)*(a-b+d-e)*(a-b-d+e)) == 0)
eq1 = (x+1)**3 - 3*(x+1)*(2*x*x+5) + 2*(4*x**3+13)
eq2 = (x+6)**3 - 6*(x+6)*(x*x+14) + 8*(x**3+36)
check("Q2 roots of first cubic", set(sp.solve(eq1, x)) == {-2, 1, 2})
check("Q2 roots of second cubic", set(sp.solve(eq2, x)) == {0, 2, 4})

# ---------------- Q3
ok = True
for n in range(1, 17):
    f = sum(x**k / sp.factorial(k) for k in range(n + 1))
    fm = sum(x**k / sp.factorial(k) for k in range(n))
    ok &= Z(sp.diff(f, x) - fm) and Z(sp.diff(f, x) - f + x**n / sp.factorial(n))
    poly = sp.Poly(f * sp.factorial(n), x)
    ok &= poly.count_roots() == (n % 2) and poly.count_roots(0, sp.oo) == 0
check("Q3 derivative identities and number of real roots, n<=16", ok)

# ---------------- Q4
th = sp.symbols('theta', real=True)
D = x*x + x*sp.cos(th) + 1
yy = (x*x + x*sp.sin(th) + 1) / D
check("Q4 numerators", Z(yy*sp.cos(th) - sp.sin(th) - (x*x+1)*(sp.cos(th)-sp.sin(th))/D) and Z(yy - 1 - x*(sp.sin(th)-sp.cos(th))/D))
yf = lambda v: (v[0]**2 + v[0]*math.sin(v[1]) + 1) / (v[0]**2 + v[0]*math.cos(v[1]) + 1)
hi = max(-minimize(lambda v: -yf(v), [random.uniform(-3, 3), random.uniform(-3, 3)], method="Nelder-Mead", options={"xatol": 1e-11, "fatol": 1e-13, "maxiter": 4000}).fun for _ in range(30))
lo = min(minimize(yf, [random.uniform(-3, 3), random.uniform(-3, 3)], method="Nelder-Mead", options={"xatol": 1e-11, "fatol": 1e-13, "maxiter": 4000}).fun for _ in range(30))
ymax, ymin = (4 + math.sqrt(7)) / 3, (4 - math.sqrt(7)) / 3
check("Q4 range of y", close(hi, ymax, 1e-8) and close(lo, ymin, 1e-8))
check("Q4 sqrt(y^2+1)=2(y-1)", close(math.sqrt(ymax**2 + 1), 2*(ymax - 1)))
al = math.atan(1 / ymax)
check("Q4 x=1, theta=pi-alpha and x=-1, theta=-alpha attain the maximum", close(yf((1, math.pi - al)), ymax) and close(yf((-1, -al)), ymax))
check("Q4 tan theta = -(4-sqrt7)/3", close(math.tan(math.pi - al), -(4 - math.sqrt(7))/3) and close(math.tan(-al), -(4 - math.sqrt(7))/3))
check("Q4 official positive tan theta never attains the maximum",
      all(abs(yf((x0, t0)) - ymax) > 0.1 for x0 in (1, -1) for t0 in (al, al + math.pi)))

# ---------------- Q5
C = lambda P, Q: math.comb(P, Q) if P >= Q >= 0 else 0
check("Q5(i) sum identity", all(sum(C(N+j-1, j) for j in range(n+1)) == C(N+n, n) for N in range(1, 10) for n in range(13)))
check("Q5(ii) Vandermonde", all(C(m+n, r) == sum(C(m, j)*C(n, r-j) for j in range(r+1)) for m in range(1, 10) for n in range(1, 10) for r in range(m+n+1)))
check("Q5(iii) alternating identity", all(sum((-1)**j * C(N+m, n-j)*C(m+j-1, j) for j in range(n+1)) == C(N, n) for m in range(1, 10) for N in range(1, 10) for n in range(13)))
ser = sp.Poly(sp.series((1-x)**-4, x, 0, 8).removeO(), x)
check("Q5 coefficient of (1-x)^-N", all(ser.coeff_monomial(x**n) == C(4+n-1, n) for n in range(8)))

# ---------------- Q6
T = lambda k: sp.chebyshevt(k, x)
check("Q6 T_k solves (*) with y(1)=1, k<=10", all(sp.expand((1-x*x)*sp.diff(T(k), x)**2 + k*k*T(k)**2 - k*k) == 0 and T(k).subs(x, 1) == 1 for k in range(1, 11)))
check("Q6 y_2n = 2y_n^2-1", all(sp.expand(T(2*n) - 2*T(n)**2 + 1) == 0 for n in range(1, 8)))
check("Q6 y_n(y_m)=y_mn", all(sp.expand(T(n).subs(x, T(m)) - T(n*m)) == 0 for n in range(1, 8) for m in range(1, 8)))

# ---------------- Q7
h = mpi/2
check("Q7(i)", close(quad(lambda u: msin(u)/(mcos(u)+msin(u)), [0, h]), mpi/4))
check("Q7(ii)", close(quad(lambda u: msin(u)/(mcos(u)+msin(u)), [0, h/2]), mpi/8 - mlog(2)/4))
check("Q7(iii)", close(quad(lambda u: mlog(1+mtan(u)), [0, h/2]), mpi*mlog(2)/8))
check("Q7(iv)", close(quad(lambda u: u/(mcos(u)*(mcos(u)+msin(u))), [0, h/2]), mpi*mlog(2)/8))
check("Q7(ii) reflected integrand", Z(sp.expand_trig(sp.sin(sp.pi/4-x)/(sp.cos(sp.pi/4-x)+sp.sin(sp.pi/4-x))) - (1-sp.tan(x))/2))

# ---------------- Q8
r, m = sp.symbols('r m', positive=True)
check("Q8 tail integral", all(close(quad(lambda u: u**-2, [k - mpf(1)/2, mp.inf]), mpf(2)/(2*k-1)) for k in (1, 2, 3, 7)))
check("Q8 estimates", [sp.Rational(2, 1), 1 + sp.Rational(2, 3), 1 + sp.Rational(1, 4) + sp.Rational(2, 5)] == [2, sp.Rational(5, 3), sp.Rational(33, 20)])
err = sp.integrate(1/x**2, (x, r - sp.Rational(1, 2), r + sp.Rational(1, 2))) - 1/r**2
check("Q8 error term ~ 1/(4r^4)", Z(err - 1/(r**2*(4*r*r-1))) and sp.limit(err*4*r**4, r, sp.oo) == 1)
est = 1 + 1/16 + 4*(33/20 - 1.645)
check("Q8 sum r^-4", close(est, 1.0825) and round(est, 2) == 1.08 and round(math.pi**4/90, 2) == 1.08)

# ---------------- Q9
M, mb, u, A, B, Cc, v = sp.symbols('M m u a b c v', positive=True)
R = mb*u*u/(2*A)
s9 = sp.solve([mb*u - (M+mb)*v, v**2 - u**2 + 2*(R/mb)*(B+Cc), v**2 - 2*(R/M)*Cc], [v, B, Cc], dict=True)[0]
check("Q9 b and c", Z(s9[B] - M*A/(M+mb)) and Z(s9[Cc] - mb*M*A/(M+mb)**2))
# numerical integration of both bodies
mn, Mn, un, an = 0.02, 1.3, 400.0, 0.15
Rn = mn*un*un/(2*an)
ev = lambda t_, s_: s_[1] - s_[3]
ev.terminal = True
res = solve_ivp(lambda t_, s_: [s_[1], -Rn/mn, s_[3], Rn/Mn], (0, 1), [0, un, 0, 0], events=ev, rtol=1e-11, atol=1e-12, max_step=1e-5)
xb, _, xB, _ = res.y_events[0][0]
check("Q9 simulation of bullet and block", close(xb - xB, Mn*an/(Mn+mn), 1e-6) and close(xB, mn*Mn*an/(Mn+mn)**2, 1e-6))

# ---------------- Q10
ok = True
for thn in (0.1, 0.4, 0.7, 1.1):
    side = 1.0
    half = side*math.sin(thn)
    xbar = 2*side*(side*math.cos(thn)/2) / (2*side + 2*half)
    ok &= close(xbar, side**2*math.cos(thn)/(2*(half+side))) and close(half/xbar, 2*math.tan(thn)*(1+math.sin(thn)))
check("Q10 centre of mass and limiting friction", ok)

# ---------------- Q11
ok = True
n_ok = 0
while n_ok < 300:
    an, bn, un, alpha, beta = random.uniform(.5, 5), random.uniform(.5, 5), random.uniform(1, 30), random.uniform(.05, 1.5), random.uniform(.05, 1.5)
    th0 = math.atan(bn/an)
    vn = un*math.sin(th0+alpha)/math.sin(th0+beta)
    den = un*math.sin(alpha) - vn*math.sin(beta)
    if den <= 1e-6:
        continue
    n_ok += 1
    tc = bn/den
    ok &= close(an + un*tc*math.cos(alpha), vn*tc*math.cos(beta), 1e-7) and alpha > beta
    g = 9.8
    height = un*tc*math.sin(alpha) - g*tc*tc/2
    ok &= (height > 0) == (2*un*math.sin(alpha)*den > bn*g)
    ok &= close(bn + vn*tc*math.sin(beta) - g*tc*tc/2, height, 1e-7)
check("Q11 collision condition, landing inequality, alpha>beta", ok)

# ---------------- Q12
ok = True
for n in range(1, 9):
    perms = list(itertools.permutations(range(n)))
    fixed = [sum(1 for i, c_ in enumerate(pm) if i == c_) for pm in perms]
    N = len(perms)
    ok &= close(sum(f > 0 for f in fixed)/N, sum((-1)**(k+1)/math.factorial(k) for k in range(1, n+1)))
    ok &= close(sum(f == 1 for f in fixed)/N, sum((-1)**k/math.factorial(k) for k in range(n)))
    ok &= close(sum(pm[0] == 0 for pm in perms)/N, 1/n)
    if n >= 3:
        ok &= close(sum(pm[0] == 0 and pm[1] == 1 for pm in perms)/N, 1/(n*(n-1)))
        ok &= close(sum(pm[0] == 0 and pm[1] == 1 and pm[2] == 2 for pm in perms)/N, 1/(n*(n-1)*(n-2)))
check("Q12 probabilities by enumeration, n<=8", ok)
ok = True
for _ in range(200):
    sets = [set(random.sample(range(30), random.randint(0, 30))) for _ in range(4)]
    for k in (3, 4):
        tot = sum((-1)**(j+1)*sum(len(set.intersection(*c_)) for c_ in itertools.combinations(sets[:k], j)) for j in range(1, k+1))
        ok &= tot == len(set.union(*sets[:k]))
check("Q12 addition formulae for 3 and 4 events", ok)

# ---------------- Q13
exact = math.comb(16, 8)/2**16
check("Q13(i) estimate", abs(1/(2*math.sqrt(2*math.pi)) - exact) < 0.005)
ratio2 = lambda n: math.exp(math.lgamma(2*n+1) - 2*n*math.log(2) - 2*math.lgamma(n+1) + .5*math.log(n*math.pi))
ratio3 = lambda n: math.exp(math.lgamma(n+1) - .5*math.log(2*math.pi*n) + n - n*math.log(n))
check("Q13(ii) ratio -> 1", abs(ratio2(10**5) - 1) < 1e-5 and abs(ratio2(100) - 1) < 2e-3)
check("Q13(iii) ratio -> 1", abs(ratio3(10**5) - 1) < 1e-5 and abs(ratio3(100) - 1) < 2e-3)

print(f"\n{sum(RESULTS)}/{len(RESULTS)} checks passed")
sys.exit(0 if all(RESULTS) else 1)
