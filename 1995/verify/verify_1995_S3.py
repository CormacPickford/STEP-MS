"""Independent checks of every numerical/algebraic answer in the 1995 STEP III mark scheme.

Run:  python3 1995/verify/verify_1995_S3.py
Each check prints PASS/FAIL; the script exits non-zero if any check fails.
"""
import itertools
import math
import random
import sys
from fractions import Fraction as Fr

import mpmath as mp
import numpy as np
import sympy as sp
from scipy import integrate, optimize

FAILS = []
random.seed(1995)
rng = np.random.default_rng(1995)
mp.mp.dps = 30


def check(name, cond):
    print(("PASS  " if cond else "FAIL  ") + name)
    if not cond:
        FAILS.append(name)


x, t = sp.symbols("x t")

# ---------------------------------------------------------------- Q1 linear equations
a, b, y, z = sp.symbols("a b y z")
M = sp.Matrix([[a**2, a, 1], [a, 1, b], [a**2 * b, 1, b]])
rhs = sp.Matrix([a**2, 1, b])
check("Q1 determinant a(ab-1)^2", sp.expand(M.det() - a * (a * b - 1) ** 2) == 0)
sol = sp.Matrix([(b - 1) / (a * (a * b - 1)), b * (a**2 - 1) / (a * b - 1), a * (1 - a) / (a * b - 1)])
check("Q1 general solution", all(sp.cancel(v) == 0 for v in M * sol - rhs))


def ranks(av, bv):
    m = M.subs({a: av, b: bv})
    return m.rank(), m.row_join(rhs.subs({a: av, b: bv})).rank()


check("Q1 a=0,b=1: one-parameter family (x free, y=1, z=0)",
      ranks(0, 1) == (2, 2) and all(v == 0 for v in (M * sp.Matrix([x, 1, 0]) - rhs).subs({a: 0, b: 1})))
check("Q1 a=0,b!=1: none", all(ranks(0, v)[0] < ranks(0, v)[1] for v in (-3, 0, 2, sp.Rational(7, 3))))
check("Q1 ab=1, b!=1: none",
      all(ranks(v, 1 / v)[0] < ranks(v, 1 / v)[1] for v in map(sp.Rational, (-1, 2, -3, "1/2", "5/7"))))
check("Q1 a=b=1: plane x+y+z=1", ranks(1, 1) == (1, 1))

# ---------------------------------------------------------------- Q2 reduction formula
ok0 = okr = okc = True
for av in (0.3, 1.0, 2.5):
    I = [mp.quad(lambda s: s ** (n + mp.mpf(1) / 2) * mp.sqrt(av - s), [0, av]) for n in range(13)]
    ok0 &= abs(I[0] - mp.pi * mp.mpf(av) ** 2 / 8) < 1e-12 * I[0]
    okr &= all(abs((2 * n + 4) * I[n] - (2 * n + 1) * av * I[n - 1]) < 1e-12 * abs((2 * n + 4) * I[n]) for n in range(1, 13))
    okc &= all(abs(I[n] / (mp.pi * mp.mpf(av) ** (n + 2) * mp.factorial(2 * n + 1)
                           / (4 ** (n + 1) * mp.factorial(n) * mp.factorial(n + 2))) - 1) < 1e-10 for n in range(13))
check("Q2 I_0 = pi a^2/8", ok0)
check("Q2 recurrence", okr)
check("Q2 closed form", okc)

# ---------------------------------------------------------------- Q3 damped SHM
k = sp.symbols("k")


def ode(f, kv):
    return sp.diff(f, t, 2) + 2 * kv * sp.diff(f, t) + f


A, B = sp.symbols("A B")
r1, r2 = -k + sp.sqrt(k**2 - 1), -k - sp.sqrt(k**2 - 1)
check("Q3 (i)", sp.simplify(ode(A * sp.exp(r1 * t) + B * sp.exp(r2 * t), k)) == 0)
check("Q3 (ii)", sp.simplify(ode((A + B * t) * sp.exp(-t), 1)) == 0)
w = sp.sqrt(1 - k**2)
check("Q3 (iii)", sp.simplify(ode(sp.exp(-k * t) * (A * sp.cos(w * t) + B * sp.sin(w * t)), k)) == 0)
ok = True
for kv in (0.05, 0.3, 0.7, 0.95):
    om = math.sqrt(1 - kv**2)
    xf = lambda s: math.exp(-kv * s) * math.sin(om * s)
    df = lambda s: math.exp(-kv * s) * (om * math.cos(om * s) - kv * math.sin(om * s))
    ss = np.linspace(1e-6, 8 * math.pi / om, 4000)
    roots = [optimize.brentq(df, p, q) for p, q in zip(ss, ss[1:]) if df(p) * df(q) < 0]
    vals = [xf(s) for s in roots]
    ratios = [abs(v2 / v1) for v1, v2 in zip(vals, vals[1:])]
    al = ratios[0]
    ok &= len(vals) >= 7 and all(abs(rr / al - 1) < 1e-8 for rr in ratios)
    ok &= all(v1 * v2 < 0 for v1, v2 in zip(vals, vals[1:]))
    ok &= abs(al - math.exp(-kv * math.pi / om)) < 1e-9
    ok &= abs(math.log(al) ** 2 / (math.pi**2 + math.log(al) ** 2) - kv**2) < 1e-8
check("Q3 extrema ratio and k^2 formula", ok)

# ---------------------------------------------------------------- Q4 trig sums
okC = okS = okB = True
for _ in range(2000):
    th = random.uniform(0.01, 2 * math.pi - 0.01)
    n = random.randint(1, 60)
    C = sum(math.cos(j * th) for j in range(n + 1))
    S = sum(math.sin(j * th) for j in range(n + 1))
    h = math.sin((n + 1) * th / 2) / math.sin(th / 2)
    okC &= abs(C - math.cos(n * th / 2) * h) < 1e-8
    okS &= abs(S - math.sin(n * th / 2) * h) < 1e-8
    okB &= abs(C - 0.5) <= 1 / (2 * math.sin(th / 2)) + 1e-9
check("Q4 C_n closed form", okC)
check("Q4 S_n closed form", okS)
check("Q4 bound on |C_n - 1/2|", okB)

# ---------------------------------------------------------------- Q5 Maclaurin series
m = sp.symbols("m")
yf = sp.sin(m * sp.asin(x)) ** 2
de = (1 - x**2) * sp.diff(yf, x, 2) - x * sp.diff(yf, x) - 2 * m**2 * (1 - 2 * yf)
check("Q5 differential equation",
      all(abs(sp.N(de.subs({x: xv, m: mv}), 40)) < 1e-25
          for xv in (sp.Rational(1, 3), sp.Rational(-4, 7), sp.Rational(9, 10))
          for mv in (sp.Rational(1, 2), sp.Rational(13, 5), 4)))
ok = True
for mv in (mp.mpf("0.37"), mp.mpf("2.6"), mp.mpf(3)):
    f = lambda s: mp.sin(mv * mp.asin(s)) ** 2
    for n in range(1, 7):
        lhs = lambda s: (1 - s**2) * mp.diff(f, s, n + 2)
        s0 = mp.mpf("0.23")
        ok &= abs(lhs(s0) - ((2 * n + 1) * s0 * mp.diff(f, s0, n + 1) + (n**2 - 4 * mv**2) * mp.diff(f, s0, n))) < 1e-8 * (1 + abs(lhs(s0)))
check("Q5 recurrence for derivatives (n = 1..6)", ok)


def series(mv, xv, terms=200):
    tot, prod = mp.mpf(0), mp.mpf(1)
    for j in range(1, terms):
        tot += mp.mpf(2) ** (2 * j - 1) * mv**2 * prod / mp.factorial(2 * j) * xv ** (2 * j)
        prod *= j**2 - mv**2
    return tot


check("Q5 series equals the function",
      all(abs(series(mp.mpf(mv), mp.mpf(xv)) - mp.sin(mp.mpf(mv) * mp.asin(mp.mpf(xv))) ** 2) < 1e-20
          for mv in ("0.37", "1", "2", "2.6", "3") for xv in ("0.1", "0.5", "-0.75")))

# ---------------------------------------------------------------- Q6 loci
ok = True
for _ in range(200):
    th = random.uniform(0.01, math.pi - 0.01)
    zz = 2 * math.sin(th) * complex(math.cos(th), math.sin(th))
    ok &= abs(abs(zz - 1j) - 1) < 1e-12 and abs((1 / zz).imag + 0.5) < 1e-9 and abs((1 / zz).real - 0.5 / math.tan(th)) < 1e-9
    ww = -0.5 + 0.5 * complex(math.cos(2 * th), math.sin(2 * th))
    ok &= abs((1 / ww).real + 1) < 1e-9
check("Q6 |z|=2 sin(theta), 1/z on Im=-1/2, Re(1/w)=-1 on circle", ok)

# ---------------------------------------------------------------- Q7 groups


def is_group(S, op):
    S = list(S)
    if any(op(p, q) not in S for p in S for q in S):
        return False
    ids = [e for e in S if all(op(e, q) == q == op(q, e) for q in S)]
    return bool(ids) and all(any(op(p, q) == ids[0] for q in S) for p in S)


def orders(S, n):
    out = []
    for g in S:
        v, o = g % n, 1
        while v != 1:
            v, o = v * g % n, o + 1
        out.append(o)
    return sorted(out)


check("Q7 integers mod 4 not a group", not is_group(range(4), lambda p, q: p * q % 4))
check("Q7 {1,3,5,7} mod 8 is a group", is_group((1, 3, 5, 7), lambda p, q: p * q % 8))
check("Q7 {1,2,3,4} mod 5 is a group", is_group((1, 2, 3, 4), lambda p, q: p * q % 5))
check("Q7 element orders differ", orders((1, 3, 5, 7), 8) == [1, 2, 2, 2] and orders((1, 2, 3, 4), 5) == [1, 2, 4, 4])
p_, q_ = sp.symbols("p q")
Rm = lambda s: sp.Matrix([[sp.cos(s), -sp.sin(s)], [sp.sin(s), sp.cos(s)]])
check("Q7 M(p)M(q) = M(p+q)", all(sp.simplify(sp.expand_trig(v)) == 0 for v in Rm(p_) * Rm(q_) - Rm(p_ + q_)))

# ---------------------------------------------------------------- Q8 spheres
ok1 = ok2 = True
for trial in range(400):
    c = rng.normal(size=3)
    lamv = random.uniform(-3, 3)
    eps = 1 if trial % 2 else -1
    n1, n2 = (v / np.linalg.norm(v) for v in rng.normal(size=(2, 3)))
    # centres of the two unit circles cut from the sphere of radius sqrt(1+lam^2) about c
    rr1, rr2 = c - lamv * n1, c - eps * lamv * n2
    pp1, pp2 = rr1 @ n1, rr2 @ n2
    ok1 &= np.allclose(rr1 + lamv * n1, rr2 + eps * lamv * n2)
    ok1 &= abs((rr1 - rr2) @ np.cross(n1, n2)) < 1e-9
    ok2 &= abs((pp1 - n1 @ rr2) ** 2 - (pp2 - n2 @ rr1) ** 2) < 1e-8
    for rr, nn in ((rr1, n1), (rr2, n2)):
        e1 = np.cross(nn, [1, 0, 0])
        e1 /= np.linalg.norm(e1)
        pt = rr + math.cos(1.1) * e1 + math.sin(1.1) * np.cross(nn, e1)
        ok1 &= abs(np.linalg.norm(pt - c) - math.hypot(1, lamv)) < 1e-9
check("Q8 centre condition and coplanarity condition", ok1)
check("Q8 equal-distance condition", ok2)

# ---------------------------------------------------------------- Q9 loaded disc
al = sp.symbols("alpha")
r, mm, g, rho = sp.symbols("r m g rho", positive=True)
C = sp.Matrix([0, -r])                      # O origin, C straight below
P = C + r * sp.Matrix([sp.sin(2 * al), sp.cos(2 * al)])
Q = (C + P) / 2
for av in (0.2, 0.7, 1.3, math.pi / 2):
    q = np.array([float(v.subs({r: 1, al: av})) for v in Q])
    beta = math.acos(-q[1] / np.linalg.norm(q))
    check(f"Q9(i) tan beta (alpha={av:.2f})", abs(math.tan(beta) - math.sin(2 * av) / (2 - math.cos(2 * av))) < 1e-9)
s_ = sp.symbols("s", positive=True)
mass = sp.integrate(rho * s_ / r * 2 * sp.pi * s_, (s_, 0, r))
IC = sp.integrate(rho * s_ / r * 2 * sp.pi * s_**3, (s_, 0, r))
check("Q9(ii) I_O = 8 m r^2/5", sp.simplify((IC * mm / mass + mm * r**2) - sp.Rational(8, 5) * mm * r**2) == 0)
ok = True
for av in np.linspace(0.05, math.pi / 2, 40):
    q = np.array([float(v.subs({r: 1, al: av})) for v in Q])
    p = np.array([float(v.subs({r: 1, al: av})) for v in P])
    cc = np.array([0.0, -1.0])
    ok &= abs(np.linalg.norm(p) - 2 * math.sin(av)) < 1e-9
    # rotate so that OQ is horizontal with C lower than P, then so that P is straight below O
    drops = []
    for side in (0.0, math.pi):
        rot = side - math.atan2(q[1], q[0])
        R = np.array([[math.cos(rot), -math.sin(rot)], [math.sin(rot), math.cos(rot)]])
        if (R @ cc)[1] <= (R @ p)[1] + 1e-12:
            start = (R @ q)[1]
            rot2 = -math.pi / 2 - math.atan2(p[1], p[0])
            R2 = np.array([[math.cos(rot2), -math.sin(rot2)], [math.sin(rot2), math.cos(rot2)]])
            drops.append(start - (R2 @ q)[1])
    ok &= len(drops) >= 1 and all(abs(dr - 1.5 * math.sin(av)) < 1e-9 for dr in drops)   # two only if alpha = pi/2
    I = 1.6 + float(np.dot(p, p))
    v2 = 2 * (2 * drops[0]) / I          # g = r = m = 1
    ok &= abs(v2 - 15 * math.sin(av) / (2 * (2 + 5 * math.sin(av) ** 2))) < 1e-9
check("Q9(iii) speed from energy and coordinates", ok)
res = optimize.minimize_scalar(lambda s: -15 * s / (2 * (2 + 5 * s**2)), bounds=(0, 1), method="bounded")
check("Q9(iii) max v^2 = 3 sqrt(10) g r / 8", abs(-res.fun - 3 * math.sqrt(10) / 8) < 1e-9)

# ---------------------------------------------------------------- Q10 inclined plane
ok = True
for beta in np.linspace(0, 1.45, 30):
    def rng_up(th, beta=beta):
        T = 2 * (math.sin(th) - math.cos(th) * math.tan(beta))
        return T * math.cos(th) / math.cos(beta)
    res = optimize.minimize_scalar(lambda th: -rng_up(th), bounds=(beta, math.pi / 2), method="bounded",
                                   options={"xatol": 1e-10})
    ok &= abs(res.x - (math.pi / 4 + beta / 2)) < 1e-5 and abs(-res.fun - 1 / (1 + math.sin(beta))) < 1e-9
check("Q10 optimal angle pi/4 + beta/2 and range u^2/(g(1+sin beta))", ok)

# ---------------------------------------------------------------- Q11 ship and plane
ok = True
for kv in list(rng.uniform(1.4143, 8, 100)):
    e = np.array([-1.0, 1.0]) / math.sqrt(2)
    out = {}
    for wind in (np.array([0.0, -1.0]), np.array([0.0, 0.0])):
        ship = np.array([-1.0, 0.0])
        # |w e + ship - wind| = k
        dvec = ship - wind
        roots = np.roots([1, 2 * (e @ dvec), dvec @ dvec - kv**2]).real
        wo, wi = max(roots), -min(roots)
        T1 = 0.5 * wi / (wo + wi)
        out[bool(wind.any())] = (wo, wi, T1, wo * T1)
    wo, wi, T1, dw = out[True]
    ok &= abs(wo - (kv - math.sqrt(2))) < 1e-9 and abs(wi - (kv + math.sqrt(2))) < 1e-9
    ok &= abs(T1 * 60 - 15 * (kv + math.sqrt(2)) / kv) < 1e-9 and abs(dw - (kv**2 - 2) / (4 * kv)) < 1e-9
    dc = out[False][3]
    ok &= abs(dc - (kv**2 - 1) / (2 * math.sqrt(4 * kv**2 - 2))) < 1e-9
    ok &= abs(dw / dc - (kv**2 - 2) * math.sqrt(4 * kv**2 - 2) / (2 * kv * (kv**2 - 1))) < 1e-9
check("Q11 speeds, outward time, distances and ratio", ok)

# ---------------------------------------------------------------- Q12 radial densities
ok = True
dens = [lambda r_: math.exp(-r_**2 / 2) / (2 * math.pi), lambda r_: 1 / (2 * math.pi * (1 + r_**2) ** 1.5)]
for h in dens:
    for kk in (-3.0, -0.4, 0.0, 1.0, 2.5):
        val = integrate.dblquad(lambda r_, ph: h(r_) * r_, math.atan2(1, kk), math.pi, 0, np.inf)[0]
        ok &= abs(2 * val - (0.5 + math.atan(kk) / math.pi)) < 1e-7
check("Q12 P(U/V<k) = 1/2 + arctan(k)/pi (two radial densities)", ok)
U, V = rng.normal(size=(2, 10**6))
check("Q12 simulation", all(abs(np.mean(U / V < kk) - (0.5 + math.atan(kk) / math.pi)) < 0.003 for kk in (-2, 0, 0.5, 3)))

# ---------------------------------------------------------------- Q13 binary channel
al_, q0, q1 = sp.symbols("alpha q0 q1")
beta_ = al_ * (1 - q1) + (1 - al_) * q0
check("Q13 beta = alpha iff alpha = q0/(q0+q1)", sp.solve(beta_ - al_, al_) == [q0 / (q0 + q1)])
# Bayes by enumeration of a 3-bit message with q0 = 0.03, q1 = 0.07
qa, qb = Fr(3, 100), Fr(7, 100)
av = qa / (qa + qb)
num = den = Fr(0)
for sent in itertools.product((0, 1), repeat=3):
    pr = Fr(1)
    for s_bit in sent:
        pr *= av * qb if s_bit else (1 - av) * (1 - qa)   # joint: bit sent and received as 0
    den += pr
    if not any(sent):
        num += pr
check("Q13 all-zero message correct with probability p0^n", num / den == (1 - qa) ** 3)
qv = 1 - mp.mpf(2) ** (-mp.mpf(10) ** -6)
check("Q13 q = 6.93e-7", abs(qv - mp.mpf("6.93147e-7")) < 1e-11)
h_ = qv / 4
p_msg = (1 - 2 * h_ * (1 - h_)) ** (10**6)
check("Q13 booster probability 1/sqrt 2", abs(p_msg - 1 / mp.sqrt(2)) < 1e-6)

# ---------------------------------------------------------------- Q14 mgf
s = sp.symbols("s")
ok = all(abs(mp.quad(lambda u: mp.exp(sv * u) * u * mp.exp(-u), [0, mp.inf]) - (1 - sv) ** -2) < 1e-20
         for sv in (mp.mpf(-2), mp.mpf(0), mp.mpf("0.5")))
check("Q14 mgf of T is (1-s)^-2", ok)
u_, w_ = sp.symbols("u w", positive=True)
dens_n = w_
ok = True
for n in range(2, 7):
    dens_n = sp.integrate(sp.expand(dens_n.subs(w_, x) * (w_ - x)), (x, 0, w_))  # exponential factors e^-w cancel
    ok &= sp.simplify(dens_n - w_ ** (2 * n - 1) / sp.factorial(2 * n - 1)) == 0
check("Q14 n-fold convolution u^(2n-1) e^-u/(2n-1)!", ok)
sims = rng.gamma(2, 1, (10**6, 2)).sum(axis=1)
exact = 1 - math.exp(-4) * sum(4**j / math.factorial(j) for j in range(4))
check("Q14 simulation P(U<4)", abs(np.mean(sims < 4) - exact) < 0.003)

print(f"\n{len(FAILS)} failure(s)")
sys.exit(1 if FAILS else 0)
