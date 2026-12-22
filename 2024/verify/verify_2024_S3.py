#!/usr/bin/env python3
"""Independent checks of every answer and key intermediate result in 2024-S3-MS.tex."""
import itertools
import math
import random
from fractions import Fraction

import mpmath as mp
import numpy as np
import sympy as sp
from scipy.integrate import quad, solve_ivp

results = []


def check(name, cond):
    ok = bool(cond)
    results.append(ok)
    print(("PASS " if ok else "FAIL ") + name)


def close(a, b, tol=1e-9):
    return abs(a - b) <= tol * max(1.0, abs(a), abs(b))


rnd = random.Random(2024)
x, y, t, r = sp.symbols("x y t r")

# ---------------- Q1
check("Q1(i) identity", sp.simplify(1 / (r + 1) - 1 / r + 1 / r**2 - 1 / (r**2 * (r + 1))) == 0)
check("Q1(ii) decomposition", sp.simplify(sp.apart(1 / (r**2 * (r + 1) * (r + 2)), r) - (
    -sp.Rational(3, 4) / r + sp.Rational(1, 2) / r**2 + 1 / (r + 1) - sp.Rational(1, 4) / (r + 2))) == 0)
check("Q1(iii) decomposition", sp.simplify(1 / (r**2 * (r + 1) ** 2) - (-2 / r + 1 / r**2 + 2 / (r + 1) + 1 / (r + 1) ** 2)) == 0)
ok1 = ok2 = ok3 = True
S = A = B = C = Fraction(0)
for n in range(1, 41):
    S += Fraction(1, n * n)
    A += Fraction(1, n * n * (n + 1))
    B += Fraction(1, n * n * (n + 1) * (n + 2))
    C += Fraction(1, n * n * (n + 1) ** 2)
    ok1 &= A == S - 1 + Fraction(1, n + 1)
    ok2 &= B == S / 2 + Fraction(3, 4 * (n + 1)) - Fraction(1, 4 * (n + 2)) - Fraction(5, 8)
    ok3 &= C == 2 * A - 1 + Fraction(1, (n + 1) ** 2)
check("Q1(i) partial sum", ok1)
check("Q1(ii) partial sum", ok2)
check("Q1(iii) partial sum", ok3)
L = mp.nsum(lambda k: 1 / (k * k * (k + 1)), [1, mp.inf])
check("Q1(i) limit pi^2/6 - 1", close(float(L), math.pi**2 / 6 - 1))
check("Q1(ii) limit pi^2/12 - 5/8",
      close(float(mp.nsum(lambda k: 1 / (k * k * (k + 1) * (k + 2)), [1, mp.inf])), math.pi**2 / 12 - 5 / 8))
check("Q1(iii) limit", close(float(mp.nsum(lambda k: 1 / (k * (k + 1)) ** 2, [1, mp.inf])), float(2 * L - 1)))

# ---------------- Q2
root = lambda u: math.sqrt(4 * u * u - 8 * u + 64)
grid = [i / 100 for i in range(-3000, 3001)]
eps = 1e-9
check("Q2(i)(a) 0 <= x <= 8", all((root(u) <= abs(u + 8) + eps) == (0 <= u <= 8) for u in grid))
check("Q2(i)(b) x <= 0 or x >= 8", all((root(u) <= abs(3 * u - 8) + eps) == (u <= 0 or u >= 8) for u in grid))
check("Q2(ii)(a) f -> 0 like 30/x", close(60 / (root(1e6) + 2 * (1e6 - 1)) * 1e6, 15, 1e-3))
r4 = lambda u: math.sqrt(4 * u * u - 5 * u + 4)
check("Q2(iii) (2,-1) and (-2,1) give x >= 3",
      all((r4(u) <= abs(m * u + c) + eps) == (u >= 3) for u in grid for m, c in ((2, -1), (-2, 1))))
check("Q2(iv) solution set [-5,1] u [5,7]",
      all((abs(u * u - 4 * u - 15) <= -2 * u + 20 + eps) == (-5 <= u <= 1 or 5 <= u <= 7) for u in grid))

# ---------------- Q3
c = sp.symbols("c")
gexpr = sp.log(1 + 1 / x) - (x + c) / (x * (x + 1))
check("Q3(i) g'", sp.simplify(sp.diff(gexpr, x) - ((2 * c - 1) * x + c) / (x**2 * (x + 1) ** 2)) == 0)
g = lambda u, cc: math.log1p(1 / u) - (u + cc) / (u * (u + 1))
xs = [10 ** (i / 50) for i in range(-150, 201)]
check("Q3(ii)(a) c=3/4: increasing, negative", all(g(a, .75) < g(b, .75) < 0 for a, b in zip(xs, xs[1:])))
check("Q3(ii)(b) c=1/4: maximum ln3 - 1 at 1/2", close(g(.5, .25), math.log(3) - 1) and max(g(u, .25) for u in xs) <= g(.5, .25) + 1e-12)
check("Q3(ii)(b) ln3 - 1 is not ln(3/2)", abs((math.log(3) - 1) - math.log(1.5)) > 0.3)
f = lambda u, cc: (u + cc) * math.log1p(1 / u)  # ln f
check("Q3(iii)(a) decreasing for c >= 1/2", all(f(a, cc) > f(b, cc) for cc in (.5, .75, 2) for a, b in zip(xs, xs[1:])))
ok = True
for cc in (.05, .25, .4, .48):
    big = [f(10 ** (i / 100), cc) for i in range(-400, 501)]
    ok &= any(big[i - 1] > big[i] < big[i + 1] for i in range(1, len(big) - 1))
check("Q3(iii)(b) a turning point for 0 < c < 1/2", ok)
check("Q3(iii)(c) increasing for c = 0", all(f(a, 0) < f(b, 0) for a, b in zip(xs, xs[1:])))

# ---------------- Q4
p, q, a = sp.symbols("p q a")
X, Y = (p + q) / 2, p * q / (4 * a)
check("Q4(ii) intersection lies on both tangents",
      sp.expand(4 * a * Y + p**2 - 2 * p * X) == 0 and sp.expand(4 * a * Y + q**2 - 2 * q * X) == 0)
check("Q4(ii) locus", sp.expand(16 * a**2 * ((Y + 3 * a) ** 2 - 8 * a**2 - X**2)
                                - ((p * q + 4 * a**2) ** 2 - 4 * a**2 * (p - q) ** 2)) == 0)
check("Q4(iii) locus", sp.expand(16 * a**2 * ((Y + 7 * a) ** 2 - 48 * a**2 - 3 * X**2)
                                 - ((p * q + 4 * a**2) ** 2 - 12 * a**2 * (p - q) ** 2)) == 0)
ok = True
for _ in range(200):
    pv = rnd.uniform(-20, 20)
    for k2, want in ((1, 45), (3, 30)):
        for sgn in (1, -1):
            # q with (pq+4) = sgn*sqrt(k2)*2(p-q), a = 1
            s = sgn * math.sqrt(k2) * 2
            if abs(pv + s) < 1e-3:
                continue
            qv = (s * pv - 4) / (pv + s)
            ang = abs(math.degrees(math.atan(pv / 2) - math.atan(qv / 2)))
            ok &= close(min(ang, 180 - ang), want, 1e-7)
check("Q4 angles 45 and 30 degrees", ok)

# ---------------- Q5
M = sp.Matrix(2, 2, sp.symbols("a b c d"))
N = sp.Matrix(2, 2, sp.symbols("e f g h"))
check("Q5(i) trace identities", sp.expand((M * N).trace() - (N * M).trace()) == 0 and (M + N).trace() == M.trace() + N.trace())
Mt = sp.Matrix(2, 2, [sp.Function(n)(t) for n in "abcd"])
check("Q5(ii) derivative of determinant",
      sp.simplify(Mt.det().diff(t) / Mt.det() - (Mt.inv() * Mt.diff(t)).trace()) == 0)
check("Q5(iii) trace of square", sp.expand((M * M).trace() - (M.trace() ** 2 - 2 * M.det())) == 0)
A_, B_, C_, D_ = sp.symbols("A B C D")
half = sp.Rational(1, 2)
Ms = sp.Matrix([[A_ - half * C_ * t**2, B_ + half * (A_ - D_) * t**2 - C_ * t**4 / 4], [C_, D_ + half * C_ * t**2]])
Ns = sp.Matrix([[t, t], [0, t]])
check("Q5(iii) solution", (Ms.diff(t) - (Ms * Ns - Ns * Ms)).expand() == sp.zeros(2)
      and Ms.subs(t, 0) == sp.Matrix([[A_, B_], [C_, D_]]))
e = sp.exp(t)
Mc, Nc = sp.Matrix([[e, 1 + e], [e, 1 - e]]), sp.Matrix([[1, -sp.exp(-t)], [0, 1]])
check("Q5(iv) counterexample", sp.simplify(Mc.diff(t) - Mc * Nc) == sp.zeros(2) and Mc.trace() == 1
      and Nc.trace() == 2 and sp.simplify(Mc.det() + 2 * sp.exp(2 * t)) == 0)

# ---------------- Q6
ok1 = ok2 = True
for x0, T in ((1.0, 0.5), (-2.0, 1.3), (3.0, 2.0)):
    u = 2 * x0 * math.exp(2 * T) / (1 - math.exp(2 * T))
    s = solve_ivp(lambda _, v: [-v[0] + 3 * v[1] + u, v[0] + v[1] + u], (0, T), [x0, x0], rtol=1e-11, atol=1e-12)
    ok1 &= np.all(np.abs(s.y[:, -1]) < 1e-6)
    u = x0 / (1 - math.exp(T))
    s = solve_ivp(lambda _, v: [4 * v[1] - 5 * v[2] + u, v[0] - 2 * v[2] + u, v[0] - 2 * v[1] + u], (0, T),
                  [x0] * 3, rtol=1e-11, atol=1e-12)
    ok2 &= np.all(np.abs(s.y[:, -1]) < 1e-6)
check("Q6(i)(b) control reaches the origin", ok1)
check("Q6(ii)(c) control reaches the origin", ok2)
Am = sp.Matrix([[-1, 3], [1, 1]])
B3 = sp.Matrix([[0, 4, -5], [1, 0, -2], [1, -2, 0]])
w1 = sp.Matrix([[1, -1]])
w3 = sp.Matrix([[1, -2, 1]])
check("Q6 invariant combinations", w1 * Am == -2 * w1 and w3 * B3 == -w3
      and w1 * sp.ones(2, 1) == sp.zeros(1) and w3 * sp.ones(3, 1) == sp.zeros(1))
# after x - 2y + z = 0, (x - z)' = 2(x - z)
xv, zv = sp.symbols("xv zv")
v = sp.Matrix([xv, (xv + zv) / 2, zv])
d = B3 * v
check("Q6(ii)(b) x - z grows like e^{2t}", sp.expand(d[0] - d[2] - 2 * (xv - zv)) == 0)

# ---------------- Q7
mp.mp.dps = 60


def series(n, sign):
    s, term = mp.mpf(0), mp.mpf(1)
    for k in range(1, 120):
        term /= n + k
        s += term if sign > 0 or k % 2 else -term
    return s


ok1 = ok2 = ok3 = True
for n in range(1, 13):
    fn, gn = series(n, 1), series(n, -1)
    ok1 &= 0 < fn < mp.mpf(1) / n and 0 < gn < mp.mpf(1) / (n + 1)
    F = mp.factorial(2 * n)
    f2, g2 = series(2 * n, 1), series(2 * n, -1)
    a1 = F * mp.e - f2
    a2 = F / mp.e + g2
    ok2 &= abs(a1 - sum(math.factorial(2 * n) // math.factorial(k) for k in range(2 * n + 1))) < mp.mpf("1e-25")
    ok3 &= abs(a2 - sum((-1) ** k * (math.factorial(2 * n) // math.factorial(k)) for k in range(2 * n + 1))) < mp.mpf("1e-25")
check("Q7(i)-(ii) bounds", ok1)
check("Q7(iii) (2n)! e - f(2n) is the integer", ok2)
check("Q7(iii) (2n)!/e + g(2n) is the integer", ok3)
check("Q7(v) 0 < q f + p g < 1 with n = max(p,q)",
      all(0 < q_ * series(2 * max(p_, q_), 1) + p_ * series(2 * max(p_, q_), -1) < 1
          for p_ in range(1, 25) for q_ in range(1, 25)))

# ---------------- Q8
s = sp.symbols("s")
check("Q8(ii) factorisation", sp.expand((y + x + s + 1) * (y - x + s)
                                        - (y**2 - x**2 + (2 * s + 1) * y - x + s * (s + 1))) == 0)


def npoints(sv):
    roots_ = np.roots([1, 0, 2 * sv, -1, sv * (sv + 1)])  # x = x^4 + 2 s x^2 + s(s+1)
    real = sorted(z.real for z in roots_ if abs(z.imag) < 1e-6)
    out = []
    for z in real:
        if not out or z - out[-1] > 1e-4:
            out.append(z)
    return len(out)


check("Q8(iii)-(iv) four points iff s < -3/4",
      all((npoints(sv) == 4) == (sv < -0.75) for sv in [i / 100 + 0.005 for i in range(-500, 200)])
      and npoints(-0.75) < 4)

# ---------------- Q9
ok1 = ok2 = ok3 = ok4 = True
u, rr = 1.0, 1.0
for _ in range(2000):
    al = rnd.uniform(0.01, math.pi / 2 - 0.01)
    n = np.array([math.cos(al), math.sin(al)])  # from A to B
    vB, vA = np.array([-u, 0.0]), np.zeros(2)
    J = (1 + 1 / 3) / 2 * ((vB - vA) @ n)
    vB2 = vB - J * n
    ok1 &= np.allclose(vB2, [-u * (1 + 2 * math.sin(al) ** 2) / 3, 2 * u * math.sin(al) * math.cos(al) / 3])
    P0 = 2 * rr * n
    tt = -P0[0] / vB2[0]
    Yv = P0[1] + tt * vB2[1]
    beta = math.atan2(vB2[1], -vB2[0])
    ok2 &= close(Yv, 2 * rr * (math.cos(al) * math.tan(beta) + math.sin(al)))
    ok3 &= Yv < 2 * rr / math.cos(beta)
    h = 8 * rr / math.sqrt(3) + 1e-6
    C = np.array([0, h])
    dhat = vB2 / np.linalg.norm(vB2)
    tau = max(0, (C - P0) @ dhat)
    ok4 &= np.linalg.norm(P0 + tau * dhat - C) > 2 * rr
check("Q9(i) velocity of B", ok1)
check("Q9(ii) Y", ok2)
check("Q9(iv) Y < 2r sec(beta)", ok3)
check("Q9(iv) no strike when h > 8r/sqrt3", ok4)
alg = np.linspace(0, math.pi / 2, 200001)
tb = 2 * np.sin(alg) * np.cos(alg) / (1 + 2 * np.sin(alg) ** 2)
check("Q9(iv) max tan(beta) = 1/sqrt3 at alpha = 30 deg",
      close(tb.max(), 1 / math.sqrt(3), 1e-8) and abs(alg[tb.argmax()] - math.pi / 6) < 1e-4)

# ---------------- Q10
P, h, a_, rg, R, Rl, xd, yd = sp.symbols("P h a rg R Rl xd yd")
sol = sp.solve([R - rg * a_**3, P * h - R * xd, Rl - R - rg, Rl * yd - P * 1 - R * xd], [R, Rl, xd, yd], dict=True)[0]
check("Q10(i) x and y", sp.simplify(sol[xd] - P * h / (rg * a_**3)) == 0
      and sp.simplify(sol[yd] - P * (1 + h) / ((1 + a_**3) * rg)) == 0)
ok = True
for _ in range(20000):
    av = rnd.uniform(0.05, 0.999)
    hv = rnd.uniform(0.001, av)
    top_u = av**4 / (2 * hv)
    top_l = (1 + av**3) / (2 * (1 + hv))
    ok &= (top_u < top_l) == (hv * (1 + av**3 * (1 - av)) > av**4)
check("Q10(iv) condition", ok)
ok = True
for _ in range(2000):
    hv, mu = rnd.uniform(0.01, 0.99), rnd.uniform(0.01, 0.99)
    slip, topu, topl = mu, 1 / (2 * hv), 1 / (1 + hv)
    first = min(slip, topu, topl, 2 * mu)
    ok &= first != topu and (first == slip) == (mu * (1 + hv) < 1)
check("Q10(iii) a = 1", ok)
av, hv, mu = .5, 3 / 8, 3 / 4
check("Q10(v) h = 3/8, mu = 3/4: upper cube topples first",
      av**4 / (2 * hv) < min(mu * av**3, (1 + av**3) / (2 * (1 + hv)), mu * (1 + av**3)))

# ---------------- Q11
C = math.comb
check("Q11(i) identity and sum", all(
    all(k * C(2 * n, k) == (2 * n + 1 - k) * C(2 * n, 2 * n + 1 - k) for k in range(1, 2 * n + 1))
    and sum(k * C(2 * n, k) for k in range(2 * n + 1)) == 2 * sum(k * C(2 * n, k) for k in range(n + 1, 2 * n + 1))
    for n in range(1, 31)))
ok = True
for n in range(1, 9):
    tot = sum(max(sum(w), 2 * n - sum(w)) for w in itertools.product((0, 1), repeat=2 * n))
    ok &= Fraction(tot, 4**n) == n * (1 + Fraction(C(2 * n, n), 4**n))
check("Q11(ii) E(X) by enumeration", ok)
un = [Fraction(C(2 * n, n), 4**n) for n in range(1, 60)]
check("Q11(iii)-(iv) decreasing, so n = 1", all(a > b for a, b in zip(un, un[1:])))


# ---------------- Q12
def cdf(rv):
    return math.pi * rv * rv / 4 if rv <= 1 else math.sqrt(rv * rv - 1) + math.pi * rv * rv / 4 - rv * rv * math.acos(1 / rv)


area = lambda rv: quad(lambda u: min(1.0, math.sqrt(max(rv * rv - u * u, 0))), 0, min(1.0, rv), limit=200)[0]
check("Q12(i) distribution function", all(close(cdf(v), area(v), 1e-7) for v in (0.3, 0.9, 1.0, 1.1, 1.25, 1.4, math.sqrt(2))))
ER = quad(lambda u: quad(lambda v_: math.hypot(u, v_), 0, 1)[0], 0, 1)[0]
mid = 2 / 3 * quad(lambda w: math.cosh(w) ** 2, 0, math.acosh(math.sqrt(2)))[0]
check("Q12(ii) integral form", close(ER, mid))
check("Q12(iii) closed form", close(ER, (math.sqrt(2) + math.log(math.sqrt(2) + 1)) / 3))

print(f"\n{sum(results)}/{len(results)} checks passed")
raise SystemExit(0 if all(results) else 1)
