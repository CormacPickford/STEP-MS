"""Independent checks of every answer in 2015-S3-MS.tex.  Exits non-zero on any failure."""
import cmath
import math
import random
import sys
from fractions import Fraction

import sympy as sp
from mpmath import mp, mpf, quad, sqrt as msqrt, inf, pi as mpi, exp as mexp, log as mlog
from scipy.integrate import solve_ivp

mp.dps = 30
RESULTS = []


def check(name, ok):
    RESULTS.append(bool(ok))
    print(("PASS " if ok else "FAIL ") + name)


def close(a, b, tol=1e-9):
    return abs(float(a) - float(b)) <= tol * max(1.0, abs(float(b)))


x = sp.symbols('x')

# ---------------- Q1
I = lambda n: quad(lambda u: (1 + u*u)**-n, [0, 1, inf])
check("Q1 I_n - I_{n+1} = I_n/2n", all(abs(I(n) - I(n+1) - I(n)/(2*n)) < 1e-20 for n in range(1, 9)))
check("Q1 closed form", all(abs(I(n+1) - math.factorial(2*n)*mpi/(mpf(2)**(2*n+1)*math.factorial(n)**2)) < 1e-20 for n in range(0, 9)))
ok = True
for f in (lambda t: mexp(-t), lambda t: (1 + t)**-3):
    J = quad(lambda v: f((v - 1/v)**2), [0, 1, inf])
    J2 = quad(lambda v: f((v - 1/v)**2)/v**2, [0, 1, inf])
    K = quad(lambda u: f(u*u), [0, 1, inf])
    ok &= abs(J - J2) < 1e-15 and abs(J - K) < 1e-15
check("Q1(ii) chain for two test functions", ok)
check("Q1(iii) integral", all(abs(
    quad(lambda v: v**(2*n-2)/(v**4 - v*v + 1)**n, [0, 1, inf])
    - math.factorial(2*n-2)*mpi/(mpf(2)**(2*n-1)*math.factorial(n-1)**2)) < 1e-15 for n in range(1, 7)))

# ---------------- Q2
check("Q2(i) m=1000 valid and least", all(1000*n <= n*n for n in range(1000, 20000)) and not 1000*999 <= 999**2)
s = [1 if n % 2 else 2 for n in range(1, 200)]
t = [2 if n % 2 else 1 for n in range(1, 200)]
check("Q2(ii) counterexample", all(any(a > b for a, b in zip(s[m:], t[m:])) and any(b > a for a, b in zip(s[m:], t[m:])) for m in range(150)))
check("Q2(iv) m=4 valid and least", all(n*n <= 2**n for n in range(4, 2000)) and 3*3 > 2**3)
check("Q2(iv) induction factor", all((1 + Fraction(1, k))**2 <= Fraction(25, 16) < 2 for k in range(4, 500)))

# ---------------- Q3
a, b = 2.0, 1.0
ok = True
for i in range(1, 2000):
    th = -math.pi + 2*math.pi*i/2000
    if abs(math.cos(th)) < 1e-9:
        continue
    sec = 1/math.cos(th)
    roots = [r for r in (a*sec + b, a*sec - b) if r >= 0]
    ok &= (not roots) if sec < 0 else len(roots) == 2
check("Q3(i) sec theta > 0 when a>b", ok)
th = math.pi/5
check("Q3(i) distance b from x=a along line through O", close((2/math.cos(th) + 1) - 2/math.cos(th), 1))
area = quad(lambda v: (1/mp.cos(v) + 2)**2, [2*mpi/3, mpi])
exact = 4*mpi/3 + msqrt(3) - 4*mlog(2 + msqrt(3))
check("Q3(ii) loop area", abs(area - exact) < 1e-20)
N = 20000
pts = []
for i in range(N + 1):
    th = 2*math.pi/3 + (2*math.pi/3)*i/N           # through theta = pi to 4pi/3
    r = 1/math.cos(th) + 2
    pts.append((r*math.cos(th), r*math.sin(th)))
sh = 0.5*abs(sum(p[0]*q[1] - q[0]*p[1] for p, q in zip(pts, pts[1:] + pts[:1])))
check("Q3(ii) shoelace area of loop", abs(sh - float(exact)) < 1e-6)

# ---------------- Q4
z1, z2, z3 = sp.symbols('z1 z2 z3')
S = [z1**k + z2**k + z3**k for k in (1, 2, 3)]
A = -(z1 + z2 + z3)
B = z1*z2 + z2*z3 + z3*z1
C = -z1*z2*z3
check("Q4 a, b", sp.expand(A + S[0]) == 0 and sp.expand(2*B - (S[0]**2 - S[1])) == 0)
check("Q4 6c", sp.expand(6*C - (-S[0]**3 + 3*S[0]*S[1] - 2*S[2])) == 0)
random.seed(2)
ok = True
for _ in range(200):
    z = [complex(random.uniform(0.1, 3)), cmath.rect(random.uniform(0.1, 3), random.uniform(0.1, 3))]
    z.append(z[1].conjugate())
    ok &= all(abs(sum(v**k for v in z).imag) < 1e-9 for k in (1, 2, 3))
check("Q4(iii) positive root + conjugate pair satisfies all three conditions", ok)

# ---------------- Q5
r2 = sp.sqrt(2)
check("Q5(i) (sqrt2-1)sqrt2 = 2-sqrt2", sp.expand((r2 - 1)*r2 - (2 - r2)) == 0 and 0 < math.sqrt(2) - 1 < 1)
c = sp.cbrt(2)
tt = sp.symbols('tt')
uu = tt*(c**2 - 1)
check("Q5(ii) u*2^(1/3), u*2^(2/3)", sp.simplify(sp.expand(uu*c - (2*tt - tt*c))) == 0
      and sp.simplify(sp.expand(uu*c**2 - (2*tt*c - tt*c**2))) == 0 and 0 < 2**(2/3) - 1 < 1)

# ---------------- Q6
w, z, u, lam = sp.symbols('w z u lam')
check("Q6 w^3+z^3 factorisation", sp.expand(w**3 + z**3 - (w + z)*(w**2 + z**2 - w*z)) == 0)
check("Q6 cubic in u", sp.expand(u*(u**2 - 1) - lam*u + lam - (u - 1)*(u**2 + u - lam)) == 0)
ok = True
for lv in (0.01, 0.5, 2, 7, 100):
    for uv in (1, (-1 + math.sqrt(1 + 4*lv))/2, (-1 - math.sqrt(1 + 4*lv))/2):
        d = cmath.sqrt(uv*uv - 4/3)
        wv, zv = (uv + d)/2, (uv - d)/2
        ok &= abs(wv + zv - uv) < 1e-9 and abs(wv**2 + zv**2 - uv**2 + 2/3) < 1e-9 and abs(wv**3 + zv**3 - lv*uv + lv) < 1e-6
check("Q6 roots satisfy the original system", ok)
check("Q6 lambda=2 gives a repeated root", sorted(sp.roots((u - 1)*(u**2 + u - 2), u).items()) == [(-2, 1), (1, 2)])
check("Q6 u=1 gives non-real w", 1 - 4/3 < 0)

# ---------------- Q7
D = lambda f: sp.expand(x*sp.diff(f, x))


def Dn(f, n):
    for _ in range(n):
        f = D(f)
    return f


aa = sp.symbols('aa')
check("Q7 D^2 x^a = a^2 x^a", sp.simplify(x*sp.diff(x*sp.diff(x**aa, x), x) - aa**2*x**aa) == 0)
check("Q7(i) degree preserved", all(sp.degree(Dn(3*x**r - x + 5, n), x) == r for r in range(1, 6) for n in range(1, 6)))
check("Q7(ii) divisibility", all(sp.rem(Dn(sp.expand((1 - x)**m), n), sp.expand((1 - x)**(m - n)), x) == 0
                                 for m in range(2, 10) for n in range(1, m)))
check("Q7(iii) sum is zero", all(sum((-1)**r*math.comb(m, r)*r**n for r in range(m + 1)) == 0
                                 for m in range(2, 31) for n in range(1, m)))


# ---------------- Q8
th = sp.symbols('th')
R = sp.Function('R')(th)
X, Y = R*sp.cos(th), R*sp.sin(th)
Xd, Yd = sp.diff(X, th), sp.diff(Y, th)
e1 = (Y + X)*Yd - (Y - X)*Xd
check("Q8(i) reduces to r'+r=0", sp.simplify(e1 - R*(sp.diff(R, th) + R)) == 0)
e2 = (Y + X - X*(X**2 + Y**2))*Yd - (Y - X - Y*(X**2 + Y**2))*Xd
check("Q8(ii) reduces to r'+r-r^3=0", sp.simplify(e2 - R*(sp.diff(R, th) + R - R**3)) == 0)
A_ = sp.symbols('A_')
sol = (1 + A_*sp.exp(2*th))**sp.Rational(-1, 2)
check("Q8(ii) solution satisfies r' = r^3 - r", sp.simplify((sp.diff(sol, th) - sol**3 + sol).subs({A_: sp.Rational(3, 7), th: sp.Rational(2, 5)}).evalf(30)) < 1e-25
      and abs((sp.diff(sol, th) - sol**3 + sol).subs({A_: -sp.Rational(1, 5), th: sp.Rational(1, 3)}).evalf(30)) < 1e-25)
Av = -0.2
ts = -0.5*math.log(-Av)
dist = [(1 + Av*math.exp(2*(ts - d)))**-0.5*math.sin(d) for d in (1e-2, 1e-4, 1e-6)]
check("Q8 asymptote for A<0", dist[0] > dist[1] > dist[2] and dist[2] < 2e-3)

# ---------------- Q9
av, kv, v = 1.3, 2.0, 0.9
acc = lambda p: -kv**2*p*(math.hypot(p, av) - av)/math.hypot(p, av)
x0 = math.sqrt(v*v/kv**2 + 2*av*v/kv)
ps = sp.symbols('ps')
check("Q9 energy equation gives the equation of motion", sp.simplify(sp.diff((v**2 - kv**2*(sp.sqrt(ps**2 + av**2) - av)**2)/2, ps)
                                                             - (-kv**2*ps*(sp.sqrt(ps**2 + av**2) - av)/sp.sqrt(ps**2 + av**2))) == 0)
check("Q9 energy gives x0", close(v*v - kv**2*(math.hypot(x0, av) - av)**2 + 1, 1))
check("Q9 acceleration at x0", close(acc(x0), -kv*v*math.sqrt(v*v + 2*av*kv*v)/(v + av*kv)))


def period(vv):
    xm = msqrt(mpf(vv)**2/kv**2 + 2*av*vv/kv)
    # x = xm sin(p); factorising v^2 - k^2 s^2 removes the end-point singularity exactly
    hyp = lambda y: msqrt(y*y + mpf(av)**2)
    return 4*quad(lambda p: msqrt((hyp(xm) + hyp(xm*mp.sin(p))) / (kv*(vv + kv*(hyp(xm*mp.sin(p)) - av)))), [0, mpi/2])


def hit(_, y):
    return y[1]


hit.direction = -1
hit.terminal = True
ode = solve_ivp(lambda _, y: [y[1], acc(y[0])], (0, 100), [0, v], rtol=1e-11, atol=1e-13, events=hit)
check("Q9 period integral matches ODE", close(period(v), 4*ode.t_events[0][0], 1e-4))
K = quad(lambda s_: 1/msqrt(1 - s_**4), [0, 1])
ratios = [float(period(vv)/(msqrt(mpf(32)*av/(kv*vv))*K)) for vv in (1e-2, 1e-3, 1e-4)]
check("Q9 small-v approximation", abs(ratios[0] - 1) > abs(ratios[1] - 1) > abs(ratios[2] - 1) and abs(ratios[2] - 1) < 1e-4)

# ---------------- Q10
T_ = sp.symbols('T_')
px, py, q = sp.Function('px')(th), sp.Function('py')(th), sp.Function('q')(th)
a_ = sp.symbols('a_')
up = (px + a_*sp.sin(q), py + a_*sp.cos(q))
check("Q10 upper acceleration", sp.simplify(sp.diff(up[0], th, 2) - (sp.diff(px, th, 2) + a_*sp.diff(q, th, 2)*sp.cos(q) - a_*sp.diff(q, th)**2*sp.sin(q))) == 0
      and sp.simplify(sp.diff(up[1], th, 2) - (sp.diff(py, th, 2) - a_*sp.diff(q, th, 2)*sp.sin(q) - a_*sp.diff(q, th)**2*sp.cos(q))) == 0)
g, hv_, uvv, vvv, av2 = 9.81, None, 2.0, 0.7, 0.5
tau = math.pi*av2/uvv
h = (math.pi**2*av2**2*g - 2*math.pi*uvv*vvv*av2)/(2*uvv**2)
om = uvv/(2*av2)
heights = []
for i in range(1, 1001):
    tm = tau*i/1000
    yc = h + vvv*tm - 0.5*g*tm*tm
    heights.append((yc + av2*math.cos(om*tm), yc - av2*math.cos(om*tm)))
check("Q10 first contact is simultaneous at tau", all(p > 0 and q_ > 0 for p, q_ in heights[:-1]) and abs(heights[-1][0]) < 1e-9 and abs(heights[-1][1]) < 1e-9)

# ---------------- Q11
r, om, gg = 2.0, 3.0, 9.81


def residual(beta, masses):
    """net moment about the hinge of (m a - m g) over the particles; zero in steady rotation"""
    tot = 0.0
    for m, d in masses:
        px_, py_ = r - d*math.sin(beta), d*math.cos(beta)
        relx, rely = px_ - r, py_
        Fx, Fy = -m*om**2*px_, m*gg           # force the rod must supply: m a - weight
        tot += relx*Fy - rely*Fx
    return tot


def solve_beta(b):
    lo, hi = 1e-6, math.pi/2 - 1e-6
    for _ in range(100):
        mid = (lo + hi)/2
        if r/math.tan(mid) > gg/om**2 + b*math.cos(mid):
            lo = mid
        else:
            hi = mid
    return lo


al = solve_beta(1.1)
check("Q11(i) one mass", abs(residual(al, [(1.7, 1.1)])) < 1e-8)
F = 1.7*gg/math.cos(al)
check("Q11(i) hinge force mg sec(alpha)", close(math.hypot(-1.7*om**2*(r - 1.1*math.sin(al)), 1.7*gg), F))
m1, d1, m2, d2 = 1.0, 0.4, 2.5, 1.2
be = solve_beta((m1*d1**2 + m2*d2**2)/(m1*d1 + m2*d2))
check("Q11(ii) two masses with b", abs(residual(be, [(m1, d1), (m2, d2)])) < 1e-8)


# ---------------- Q12
def dist_mod(n, mod):
    p = [Fraction(0)]*mod
    p[0] = Fraction(1)
    for _ in range(n):
        q_ = [Fraction(0)]*mod
        for i in range(mod):
            for f in range(1, 7):
                q_[(i + f) % mod] += p[i]/6
        p = q_
    return p


check("Q12(i) uniform mod 6", all(dist_mod(n, 6) == [Fraction(1, 6)]*6 for n in range(1, 41)))
check("Q12(ii) G2", dist_mod(2, 5) == [Fraction(v_, 36) for v_ in (7, 7, 8, 7, 7)])
ok1 = ok2 = True
for n in range(1, 41):
    p = dist_mod(n, 5)
    model = [Fraction(6**n - 1, 5*6**n)]*5
    model[n % 5] += Fraction(1, 6**n)
    ok1 &= p == model
    ok2 &= p[0] == (Fraction(1, 5)*(1 + Fraction(4, 6**n)) if n % 5 == 0 else Fraction(1, 5)*(1 - Fraction(1, 6**n)))
check("Q12(ii) Gn", ok1)
check("Q12(ii) P(5 | Sn)", ok2)


# ---------------- Q13
def cdf_sum(t_):
    return float(quad(lambda s_: min(max(t_ - s_, 0), 1), [0, max(0, min(1, t_ - 1)), min(1, max(0, t_)), 1]))


check("Q13(i) cdf of X+Y", all(close(cdf_sum(t_), t_*t_/2 if t_ <= 1 else 1 - (2 - t_)**2/2) for t_ in (0.2, 0.8, 1.0, 1.3, 1.9)))
f = lambda t_: 2/t_**2 - 1/t_**3 if t_ <= 1 else 1/t_**3
check("Q13(i) density integrates to 1", abs(quad(f, [0.5, 1, inf]) - 1) < 1e-20)
check("Q13(i) density matches cdf", all(abs(quad(f, [0.5] + ([1] if t_ > 1 else []) + [t_]) - (1 - cdf_sum(1/t_))) < 1e-8 for t_ in (0.7, 1.0, 2.0, 5.0)))
check("Q13(i) E = 2 ln 2", abs(quad(lambda t_: t_*f(t_), [0.5, 1, inf]) - 2*mlog(2)) < 1e-20)
g2 = lambda t_: 1/(2*(1 - t_)**2) if t_ < 0.5 else 1/(2*t_**2)
check("Q13(ii) density integrates to 1", abs(quad(g2, [0, 0.5, 1]) - 1) < 1e-20)
check("Q13(ii) E = 1/2", abs(quad(lambda t_: t_*g2(t_), [0, 0.5, 1]) - 0.5) < 1e-20)
random.seed(3)
smp = [(random.random(), random.random()) for _ in range(400000)]
ok = True
for t_ in (0.25, 0.4, 0.6, 0.85):
    emp = sum(1 for p, q_ in smp if p/(p + q_) < t_)/len(smp)
    model = t_/(2*(1 - t_)) if t_ < 0.5 else (3 - 1/t_)/2
    ok &= abs(emp - model) < 0.004
    emp2 = sum(1 for p, q_ in smp if q_ < t_*p)/len(smp)
    ok &= abs(emp2 - t_/2) < 0.004
check("Q13(ii) Monte Carlo cdfs", ok)

print(f"\n{sum(RESULTS)}/{len(RESULTS)} checks passed")
sys.exit(0 if all(RESULTS) else 1)
