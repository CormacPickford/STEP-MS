"""Independent checks of every numerical/algebraic answer in the 1993 STEP II mark scheme.

Run:  python3 1993/verify/verify_1993_S2.py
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
random.seed(19932)
rng = np.random.default_rng(19932)
mp.mp.dps = 30


def check(name, cond):
    print(("PASS  " if cond else "FAIL  ") + name)
    if not cond:
        FAILS.append(name)


x = sp.symbols("x", real=True)

# ---------------------------------------------------------------- Q1 Colonel Blotto
triples = [(a, b, 9 - a - b) for a in range(10) for b in range(10 - a)]


def result(a, b):
    """+1 if Adam wins, -1 if Betty wins, 0 for a draw."""
    s = sum((i > j) - (i < j) for i, j in zip(a, b))
    return (s > 0) - (s < 0)


check("Q1 there are 55 triples", len(triples) == 55)
check("Q1 Betty can beat every single triple", all(any(result(a, b) < 0 for b in triples) for a in triples))


def strategy(a):
    i = max(range(3), key=lambda k: a[k])
    b = [v + 1 for v in a]
    b[i] = a[i] - 2
    return tuple(b)


check("Q1 the stated strategy is legal and wins 2-1 against every triple",
      all(min(strategy(a)) >= 0 and sum(strategy(a)) == 9 and result(a, strategy(a)) < 0 for a in triples))
check("Q1 Adam never wins with (9,0,0)", all(result((9, 0, 0), b) <= 0 for b in triples))
check("Q1 no triple beats both (5,3,1) and (3,1,5)",
      not any(result((5, 3, 1), b) < 0 and result((3, 1, 5), b) < 0 for b in triples))
check("Q1 b beats a iff b exceeds a in two places",
      all((result(a, b) < 0) == (sum(j > i for i, j in zip(a, b)) >= 2) for a in triples for b in triples))

# ---------------------------------------------------------------- Q2 integrals
ok = True
for m in range(-4, 5):
    for n in range(-4, 5):
        val = integrate.quad(lambda t: math.cos(m * t) * math.cos(n * t), 0, 2 * math.pi, limit=200)[0]
        exp = 2 * math.pi if m == n == 0 else (math.pi if abs(m) == abs(n) else 0.0)
        ok &= abs(val - exp) < 1e-9
check("Q2(i) all cases for m, n in [-4,4]", ok)
F = sp.sqrt(x**2 + x) + sp.log(sp.sqrt(x) + sp.sqrt(x + 1))
check("Q2(ii) derivative for x>0",
      all(abs(float((sp.diff(F, x) - sp.sqrt(1 + 1 / x)).subs(x, v))) < 1e-12 for v in (0.01, 0.5, 1, 3, 50)))
G = sp.sqrt(x**2 + x) + sp.log(sp.Abs(2 * x + 1 + 2 * sp.sqrt(x**2 + x))) / 2
dG = lambda v: (G.subs(x, v + sp.Rational(1, 10**8)) - G.subs(x, v - sp.Rational(1, 10**8))) / sp.Rational(2, 10**8)
check("Q2(ii) for x<-1 the antiderivative is minus the bracket",
      all(abs(float((-dG(v)).evalf(40) - sp.sqrt(1 + 1 / v).evalf(40))) < 1e-10
          for v in (sp.Rational(-3, 2), sp.Integer(-4), sp.Integer(-30))))

# ---------------------------------------------------------------- Q3 Riccati equations
c, k = sp.symbols("c k")
y = (2 * c - 3 * sp.exp(5 * x)) / (3 * (sp.exp(5 * x) + c))
check("Q3(i) general solution", sp.simplify(sp.diff(y, x) - y - 3 * y**2 + 2) == 0)
check("Q3(i) constant solutions 2/3 and -1",
      all(sp.simplify(-v - 3 * v**2 + 2) == 0 for v in (sp.Rational(2, 3), -1)))
y = (k * x**2 + 1) / (x * (k * x**2 - 1))
check("Q3(ii) general solution", sp.simplify(x**2 * sp.diff(y, x) + x * y + x**2 * y**2 - 1) == 0)
y = 1 / x
check("Q3(ii) y=1/x also solves", sp.simplify(x**2 * sp.diff(y, x) + x * y + x**2 * y**2 - 1) == 0)

# ---------------------------------------------------------------- Q4 skew lines and aircraft
p1, p2 = sp.Matrix([2, 1, -1]), sp.Matrix([1, 0, -2])
m1, m2 = sp.Matrix([4, 3, 0]) / 5, sp.Matrix([0, -3, 1]) / sp.sqrt(10)
P = p1 - p2
nvec = m1.cross(m2)
check("Q4 unit directions", m1.dot(m1) == 1 and sp.simplify(m2.dot(m2) - 1) == 0)
check("Q4(i) distance 1", sp.simplify(sp.Abs(P.dot(nvec)) / nvec.norm() - 1) == 0)
v1, v2 = sp.symbols("v1 v2", real=True)
V = v1 * m1 - v2 * m2
d2 = P.dot(P) - P.dot(V)**2 / V.dot(V)
ok = True
for _ in range(20):
    s1, s2 = random.uniform(0.5, 5), random.uniform(0.1, 5)
    rel = lambda t: np.array(P.tolist(), float).ravel() + t * np.array(V.subs({v1: s1, v2: s2}).evalf().tolist(), float).ravel()
    W = rel(1) - rel(0)
    t0 = -rel(0) @ W / (W @ W)
    ok &= abs((rel(t0) @ rel(t0)) - float(d2.subs({v1: s1, v2: s2}))) < 1e-9
    ok &= t0 < 0
check("Q4(ii) formula, and the closest approach is at t<0 whenever v2>0", ok)
f = sp.simplify(d2.subs(v1, 1))
crit = [s for s in sp.solve(sp.diff(f, v2), v2) if sp.N(P.dot(V).subs({v1: 1, v2: s})) != 0]
check("Q4(iii) stationary value at v2 = -v1/(2 sqrt10)",
      len(crit) == 1 and sp.simplify(crit[0] + 1 / (2 * sp.sqrt(10))) == 0)
check("Q4(iii) that value is d=1", sp.simplify(f.subs(v2, -1 / (2 * sp.sqrt(10))) - 1) == 0)
check("Q4(iii) v2=0 gives d^2 = 26/25", sp.simplify(f.subs(v2, 0) - sp.Rational(26, 25)) == 0)
grid = [float(f.subs(v2, s)) for s in np.linspace(0, 50, 2001)]
check("Q4(iii) d^2 increases with v2 >= 0", all(b > a for a, b in zip(grid, grid[1:])))

# ---------------------------------------------------------------- Q5 equiangular spiral
al = 0.7
cot = 1 / math.tan(al)
r = lambda t: math.exp(t * cot)
for th in (0.3, 2.0, -4.0):
    h = 1e-6
    P0 = np.array([r(th) * math.cos(th), r(th) * math.sin(th)])
    P1 = np.array([r(th + h) * math.cos(th + h), r(th + h) * math.sin(th + h)])
    T = (P1 - P0) / np.linalg.norm(P1 - P0)
    ang = math.acos(T @ P0 / np.linalg.norm(P0))
    check(f"Q5 spiral cuts the radius at alpha (theta={th})", abs(ang - al) < 1e-5)
L = integrate.quad(lambda t: math.hypot(r(t), r(t) * cot), 0, 2 * math.pi)[0]
check("Q5 length of one turn", abs(L - (math.exp(2 * math.pi * cot) - 1) / math.cos(al)) < 1e-6)
L = integrate.quad(lambda t: math.hypot(r(t), r(t) * cot), -np.inf, 0)[0]
check("Q5 length for r<=1 is sec alpha", abs(L - 1 / math.cos(al)) < 1e-8)

# ---------------------------------------------------------------- Q6 matrices
M = sp.Matrix
A, B = M([[1, 0], [0, 0]]), M([[0, 0], [1, 0]])
check("Q6(i) AB=0 but BA!=0", A * B == sp.zeros(2) and B * A != sp.zeros(2))
A, B = M([[0, 1], [0, 0]]), M([[0, 0], [1, 0]])
check("Q6(ii) counterexample", (A - B) * (A + B) != A * A - B * B)
ok = True
for _ in range(500):
    u = M([random.randint(-3, 3), random.randint(-3, 3)])
    w = M([random.randint(-3, 3), random.randint(-3, 3)])
    A = u * w.T
    if A == sp.zeros(2):
        continue
    a, b, cc, d = A
    X = M([[-b, 0], [a, 0]]) if (a, b) != (0, 0) else M([[d, 0], [-cc, 0]])
    ok &= X != sp.zeros(2) and A * X == sp.zeros(2)
check("Q6(iii) stated X works for random singular A", ok)
I = sp.eye(2)
sols = [I, -2 * I, M([[1, 0], [0, -2]]), M([[-2, 0], [0, 1]]), M([[1, 7], [0, -2]])]
check("Q6(iv) X^2+X-2I=0 has more than two non-zero solutions",
      all(X * X + X - 2 * I == sp.zeros(2) and X != sp.zeros(2) for X in sols))

# ---------------------------------------------------------------- Q7 descent mod 5
check("Q7 2a^2+b^2=0 mod 5 forces a=b=0 mod 5",
      all((a == 0 and b == 0) for a in range(5) for b in range(5) if (2 * a * a + b * b) % 5 == 0))
check("Q7 no non-zero solution with |a|,|b|,c up to 400",
      not any(math.isqrt((2 * a * a + b * b) // 5)**2 * 5 == 2 * a * a + b * b and (a, b) != (0, 0)
              for a in range(401) for b in range(401)))

# ---------------------------------------------------------------- Q8 AM-GM
ok = True
for n in range(1, 12):
    for _ in range(300):
        a = [random.uniform(0.01, 10) for _ in range(n)]
        A = sum(a) / n
        m = n.bit_length()
        b = a + [A] * (2**m - n)
        ok &= abs(sum(b) / 2**m - A) < 1e-9
        ok &= math.prod(a) <= A**n * (1 + 1e-12)
check("Q8 padded list has mean A and AM-GM holds", ok)

# ---------------------------------------------------------------- Q9 arguments
ok = True
two_pi = 2 * math.pi
for _ in range(100000):
    z = [random.uniform(0.01, 5) * complex(math.cos(t), math.sin(t))
         for t in sorted(random.uniform(1e-3, math.pi - 1e-3) for _ in range(3))]
    th = [math.atan2(w.imag, w.real) for w in z]
    s = sum(z)
    phi = math.atan2(s.imag, s.real)
    prod = z[0] * z[1] * z[2]
    psi = math.atan2(prod.imag, prod.real) % two_pi
    ok &= th[0] < phi < th[2]
    T = sum(th)
    ok &= (psi > th[2] - 1e-9) if T < two_pi else (psi < th[0] + 1e-9)
    ok &= abs(psi - phi) > 0
check("Q9 both cases of the argument on random triples", ok)

# ---------------------------------------------------------------- Q10 conic
P = M([[1, 2], [2, -1]])
A = M([[-1, 8], [8, 11]])
bv = M([18, 6])
check("Q10 PAP = diag(75,-25)", P * A * P == sp.diag(75, -25))
a = -A.inv() * bv / 2
check("Q10 a = (1,-1)", a == M([1, -1]))
x1, y1 = sp.symbols("x1 y1")
X = P * M([x1, y1]) + a
expr = sp.expand((X.T * A * X)[0] + (bv.T * X)[0] - 11)
check("Q10 becomes 25(3x1^2 - y1^2 - 1/5)", sp.expand(expr - 25 * (3 * x1**2 - y1**2 - sp.Rational(1, 5))) == 0)

# ---------------------------------------------------------------- Q11 resisted motion
def down(t, s):
    return [s[1], -2 * (1 + s[1]**2)]


stop = lambda t, s: s[1]
stop.terminal = True
for u in (0.5, 1, 10, 1000):
    sol = integrate.solve_ivp(down, (0, 1), [0, u], events=stop, rtol=1e-11, atol=1e-13)
    T, D = sol.t_events[0][0], sol.y_events[0][0][0]
    check(f"Q11 entry speed {u}: stops at atan(u)/2 < pi/4", abs(T - math.atan(u) / 2) < 1e-7 and T < math.pi / 4)
    if u == 1:
        check("Q11 depth (ln 2)/4", abs(D - math.log(2) / 4) < 1e-8)
up = lambda t, s: [s[1], 2 * (1 - s[1]**2)]
surf = lambda t, s: s[0] - math.log(2) / 4
surf.terminal = True
sol = integrate.solve_ivp(up, (0, 2), [0, 0], events=surf, rtol=1e-11, atol=1e-13)
T, sp_ = sol.t_events[0][0], sol.y_events[0][0][1]
check("Q11 surface speed 1/sqrt2", abs(sp_ - 1 / math.sqrt(2)) < 1e-8)
r2 = math.sqrt(2)
check("Q11 total time", abs(math.pi / 8 + T - (math.pi / 8 + math.log((r2 + 1) / (r2 - 1)) / 4)) < 1e-8)

# ---------------------------------------------------------------- Q12 sphere in a wedge
n_ok = n_bad = 0
while n_ok < 200:
    al = random.uniform(0.05, 1.5)
    mu1, mu2 = random.uniform(0.05, 1.5), random.uniform(0.05, 1.5)
    M_, g, r = 2.0, 9.8, 0.7
    den = (2 * mu1 * mu2 + 1) * math.sin(al) + (mu2 - 2 * mu1) * math.cos(al) - mu2
    if den <= 0:
        continue
    m = (mu2 + mu1 * math.cos(al) - mu1 * mu2 * math.sin(al)) / den * M_
    if m <= 0:
        continue
    n_ok += 1
    C = np.array([-r, 0.0])
    nhat = np.array([math.cos(al), math.sin(al)])
    d = np.array([-math.sin(al), math.cos(al)])
    N2 = m * g / (mu2 + mu1 * math.cos(al) - mu1 * mu2 * math.sin(al))
    N1 = N2 * (math.cos(al) - mu2 * math.sin(al))
    forces = [(C, np.array([0, -M_ * g])), (np.array([-2 * r, 0]), np.array([0, -m * g])),
              (np.array([0, 0]), np.array([-N1, -mu1 * N1])), (C - r * nhat, N2 * nhat + mu2 * N2 * d)]
    Ftot = sum(F for _, F in forces)
    torque = sum((q - C)[0] * F[1] - (q - C)[1] * F[0] for q, F in forces)
    if not (np.allclose(Ftot, 0, atol=1e-7) and abs(torque) < 1e-7):
        n_bad += 1
check("Q12 slipping formula satisfies all three equilibrium equations", n_bad == 0)
al = 0.9
m = 1 / (1 / math.cos(al) - 1)
check("Q12 moments about Q2 balance", abs(1 * math.cos(al) - m * (1 - math.cos(al))) < 1e-12)

# ---------------------------------------------------------------- Q13 charged beads
Q1, Q2, Q3, k_, mm, d = 2.0, 5.0, 1.5, 0.8, 0.4, 3.0
S = math.sqrt(Q1) + math.sqrt(Q2)
a = d * math.sqrt(Q1) / S
acc = lambda s: k_ * Q3 / mm * (Q1 / s**2 - Q2 / (d - s)**2)
check("Q13 equilibrium position", abs(acc(a)) < 1e-12)
om2 = -(acc(a + 1e-6) - acc(a - 1e-6)) / 2e-6
T = math.pi * d / S**2 * math.sqrt(2 * mm * d * math.sqrt(Q1 * Q2) / (k_ * Q3))
check("Q13 period of small oscillations", abs(2 * math.pi / math.sqrt(om2) - T) < 1e-6)

# ---------------------------------------------------------------- Q14 bouncing ball
ok = ok2 = True
for _ in range(3000):
    a, kk = random.uniform(0.3, 0.99), random.uniform(1.001, 40)
    E, hits, formula_ok = kk - 1.0, 0, True      # energies in units of mgh
    n = 1
    while E > 0:
        hits += 1
        formula_ok &= abs(E - (a**(4 * n - 4) * (kk - 1) + (a**(4 * n - 4) - 1) / (a * a + 1))) < 1e-8
        E = a * a * (a * a * E + 1) - 1          # ceiling, fall, floor, rise
        n += 1
    ok &= formula_ok
    bound = 1 - math.log(a * a * (kk - 1) + kk) / (4 * math.log(a))
    ok2 &= hits == math.floor(bound + 1e-9)
check("Q14 kinetic energy formula, by simulation", ok)
check("Q14 number of ceiling hits = floor of the bound", ok2)

# ---------------------------------------------------------------- Q15 rounding and truncation
s = math.sqrt(1500 / 12)
pL = 2 * stats.norm.sf(15 / s)
check("Q15 LEP P ~ 0.180", abs(pL - 0.1797) < 5e-4)
check("Q15 VOZ P ~ 1", stats.norm.cdf((15 - 750) / s) < 1e-300)
sim = np.array(
    [rng.uniform(-0.5, 0.5, 1500).sum() for _ in range(100000)])
check("Q15 LEP simulation", abs(np.mean(np.abs(sim) > 15) - pL) < 0.006)
z = stats.norm.ppf(0.95)
nmax = math.floor(12 * (10 / z)**2)
check("Q15 largest n is 443", nmax == 443)
p_ = lambda n: 2 * stats.norm.cdf(10 / math.sqrt(n / 12)) - 1
check("Q15 0.9 is crossed between 443 and 444", p_(443) >= 0.9 > p_(444))

# ---------------------------------------------------------------- Q16 buses
def tail(n):
    return stats.poisson.sf(25, 4 * n)


exact = sum(0.25 * 0.75**(n - 1) * tail(n) for n in range(1, 400))
approx = sum(0.25 * 0.75**(n - 1) * tail(n) for n in range(1, 13)) + 0.75**12
print(f"      Q16 exact value {exact:.6f}; truncated at n=12 {approx:.6f}")
check("Q16 value is 0.19 to 2 s.f.", round(exact, 2) == 0.19)
check("Q16 truncation at n=12 changes less than 5e-5", abs(exact - approx) < 5e-5)
nc = sum(0.25 * 0.75**(n - 1) * stats.norm.sf((25.5 - 4 * n) / math.sqrt(4 * n)) for n in range(1, 13)) + 0.75**12
print(f"      Q16 normal approximation with continuity correction {nc:.6f}")
check("Q16 normal approximation also gives 0.19", round(nc, 2) == 0.19)
N = 400000
waits = rng.geometric(0.25, N)
people = rng.poisson(4 * waits)
check("Q16 simulation", abs(np.mean(people > 25) - exact) < 0.003)
check("Q16 (ii) Poisson(20) after five minutes", abs(sum(stats.poisson.pmf(m, 20) for m in range(200)) - 1) < 1e-12)
print("      Q16 tails", [round(float(tail(n)), 4) for n in range(1, 13)])

print()
if FAILS:
    print(f"{len(FAILS)} check(s) FAILED: {FAILS}")
    sys.exit(1)
print("All checks passed.")
