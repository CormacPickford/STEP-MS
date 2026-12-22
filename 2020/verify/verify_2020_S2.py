"""Independent checks of every answer in 2020-S2-MS.tex.  Exits non-zero on any failure."""
import itertools
import math
import random
import sys
from fractions import Fraction

import numpy as np
import sympy as sp
from mpmath import mp, mpf, quad, sqrt as msqrt, pi as mpi, inf

mp.dps = 30
RESULTS = []
random.seed(2020)


def check(name, ok):
    RESULTS.append(bool(ok))
    print(("PASS " if ok else "FAIL ") + name)


def close(a, b, tol=1e-9):
    return abs(float(a) - float(b)) <= tol * max(1.0, abs(float(b)))


x, y, a, b, c, d, h, p, q, t, u, g, al, be = sp.symbols('x y a b c d h p q t u g alpha beta', real=True)


def num_zero(expr, subs_list, tol=1e-12):
    return all(abs(sp.N(expr.subs(s), 30)) < tol for s in subs_list)


# ---------------- Q1
F1 = 2 * sp.sqrt((x - 1) / x)
check("Q1(i) antiderivative", num_zero(sp.diff(F1, x) - 1 / (x**sp.Rational(3, 2) * sp.sqrt(x - 1)),
                                       [{x: v} for v in (sp.Rational(3, 2), 2, 7, 50)]))
F2 = -sp.Rational(2, 3) * sp.sqrt((x + 1) / (x - 2))
check("Q1(ii) antiderivative", num_zero(sp.diff(F2, x) - 1 / ((x - 2)**sp.Rational(3, 2) * sp.sqrt(x + 1)),
                                        [{x: v} for v in (sp.Rational(5, 2), 3, 7, 50)]))
I3 = quad(lambda s: 1 / ((s - 1) * msqrt(s - 2) * msqrt(3 * s - 2)), [2, 3, 10, inf])
check("Q1(iii) integral = pi/3", abs(I3 - mpi / 3) < mpf('1e-12'))

# ---------------- Q2
k = math.log(2)


def residual(px, py, shift):
    F = lambda X, Y: (X - Y)**2 - (X + Y)**2 + 2.0**(X + Y + shift)
    e = 1e-6
    Fx = (F(px + e, py) - F(px - e, py)) / (2 * e)
    Fy = (F(px, py + e) - F(px, py - e)) / (2 * e)
    slope = -Fx / Fy
    rhs = (k * px * py - py) / (px - k * px * py)
    return abs(F(px, py)) < 1e-8 and abs(slope - rhs) < 1e-5


def pts(shift, s):
    dd = math.sqrt(max(0.0, s * s - 2.0**(s + shift)))
    return ((s + dd) / 2, (s - dd) / 2)


check("Q2(i) C1 satisfies the ODE", all(residual(*pts(0, s), 0) for s in (2.2, 2.7, 3.1, 3.8)))
check("Q2(i) C2 satisfies the ODE", all(residual(*pts(4, s), 4) for s in (-2.3, -3, -5, -7)))
check("Q2 points (1,1), (2,2), (-1,-1)", pts(0, 2) == (1, 1) and pts(0, 4) == (2, 2) and pts(4, -2) == (-1, -1))
check("Q2(ii) s^2>=2^s exactly on [2,4] (s>0)",
      all((s * s >= 2**s - 1e-12) == (2 - 1e-9 <= s <= 4 + 1e-9) for s in [i / 100 for i in range(1, 1500)]))
check("Q2(iii) s^2>=2^(s+4) iff s<=-2 (s<0)",
      all((s * s >= 2**(s + 4) - 1e-12) == (s <= -2 + 1e-9) for s in [-i / 100 for i in range(1, 3000)]))
xf, yf = pts(4, -30)
check("Q2(iii) asymptote: one coordinate -> 0, other -> -infinity", xf > -1e-6 and yf < -29.9)

# ---------------- Q3
A, r = sp.symbols('A r', positive=True)
um, uu = sp.symbols('um uu')
check("Q3(ii) u_r^2-u_{r-1}u_{r+1} identity", sp.expand(uu**2 - um * (2 * al * uu - al**2 * um) - (uu - al * um)**2) == 0)


def closed(alpha, n_):
    return (2 - n_) * alpha**(n_ - 1) + 2 * (n_ - 1) * alpha**(n_ - 2)


ok_cf = ok_first = ok_max = True
for alpha in (Fraction(1, 3), Fraction(9, 10), Fraction(7, 4)):
    seq = [Fraction(1), Fraction(2)]
    for _ in range(3, 15):
        seq.append(2 * alpha * seq[-1] - alpha**2 * seq[-2])
    for i, v in enumerate(seq, 1):
        ok_cf &= closed(alpha, i) == v
        if i >= 2:
            ok_first &= v - alpha * seq[i - 2] == alpha**(i - 2) * (seq[1] - alpha * seq[0])
check("Q3 closed form matches recurrence", ok_cf)
check("Q3(ii) u_r - alpha u_{r-1} identity", ok_first)
for N in range(2, 61):
    alpha = 1 - Fraction(1, N)
    seq = [closed(alpha, i) for i in range(1, N + 40)]
    ok_max &= max(seq) == seq[N - 1] and seq.count(seq[N - 1]) == 1
    ok_max &= seq[N - 2] - seq[N - 1] == -2 * alpha**(N - 3) / N**2
    ok_max &= seq[N - 1] - seq[N] == alpha**(N - 2) * (N - 1) / N**2
check("Q3 maximum at r=N, and the two differences, N=2..60", ok_max)

# ---------------- Q4
rng = np.random.default_rng(2020)
S = rng.uniform(0.01, 10, size=(600000, 3))
tri = lambda v: (v[:, 0] < v[:, 1] + v[:, 2]) & (v[:, 1] < v[:, 0] + v[:, 2]) & (v[:, 2] < v[:, 0] + v[:, 1])
S = S[tri(S)][:200000]
aa, bb, cc = S[:, 0], S[:, 1], S[:, 2]
check("Q4(A) always", tri(S + 1).all())
check("Q4(B) sometimes: (1,1,1) yes, (1,2,2) no", not (Fraction(1, 2) + 1 > 2))
C = np.sort(np.abs(np.stack([aa - bb, bb - cc, cc - aa], 1)), axis=1)
check("Q4(C) never (largest = sum of others)", np.allclose(C[:, 2], C[:, 0] + C[:, 1]))
check("Q4(D) always", tri(np.stack([aa**2 + bb * cc, bb**2 + cc * aa, cc**2 + aa * bb], 1)).all())
check("Q4(iv) for f=sqrt, log(1+x), x/(1+x), x^0.9",
      all(tri(f(S)).all() for f in (np.sqrt, np.log1p, lambda v: v / (1 + v), lambda v: v**0.9)))

# ---------------- Q5
ds = lambda n_: sum(int(ch) for ch in str(n_))
check("Q5(i) x-d(x) >=0 and divisible by 9", all(n_ >= ds(n_) and (n_ - ds(n_)) % 9 == 0 for n_ in range(1, 100000)))
check("Q5(ii) x-44d(x) div 9 iff x div 9", all(((n_ - 44 * ds(n_)) % 9 == 0) == (n_ % 9 == 0) for n_ in range(1, 100000)))
check("Q5(ii) only x=792", [n_ for n_ in range(1, 10**6) if n_ == 44 * ds(n_)] == [792])
check("Q5(iii) only x=963", [n_ for n_ in range(1, 10**6) if n_ == 107 * ds(ds(n_))] == [963])

# ---------------- Q6
M = sp.Matrix([[a, b], [c, d]])
check("Q6(i) trace identity", sp.expand((M**2).trace() - M.trace()**2 + 2 * M.det()) == 0)
check("Q6(ii) M^2 = tM - dI", sp.expand(M**2 - M.trace() * M + M.det() * sp.eye(2)) == sp.zeros(2))
I2 = np.eye(2, dtype=int)
e1 = e2 = e3 = True
for v in itertools.product(range(-3, 4), repeat=4):
    N_ = np.array(v).reshape(2, 2)
    sq = N_ @ N_
    tr, det = v[0] + v[3], v[0] * v[3] - v[1] * v[2]
    isI, ismI = np.array_equal(N_, I2), np.array_equal(N_, -I2)
    e1 &= (np.array_equal(sq, I2) and not isI and not ismI) == (tr == 0 and det == -1)
    e2 &= np.array_equal(sq, -I2) == (tr == 0 and det == 1)
    e3 &= np.array_equal(sq @ sq, I2) == (np.array_equal(sq, I2) or np.array_equal(sq, -I2))
check("Q6(ii) M^2=I, M!=+-I iff tr=0, det=-1 (all entries in [-3,3])", e1)
check("Q6(ii) M^2=-I iff tr=0, det=1", e2)
check("Q6(iii) M^4=I iff M^2=+-I", e3)
ok = True
for s_ in (1, -1):
    Mx = sp.Matrix([[s_ * sp.sqrt(2), -1], [1, 0]])
    ok &= sp.simplify(Mx**4 + sp.eye(2)) == sp.zeros(2)
check("Q6(iii) det=1, tr=+-sqrt2 gives M^4=-I", ok)
Ex = sp.Matrix([[1, 1], [0, -1]])
check("Q6(iv) example: M^8=I, not orthogonal", Ex**8 == sp.eye(2) and Ex.T * Ex != sp.eye(2))

# ---------------- Q7
ok1 = ok2 = True
for _ in range(500):
    P, tt, Q_ = random.uniform(-6, 6), random.uniform(-20, 20), random.uniform(0.1, 6) * random.choice((1, -1))
    if abs(P - 2) < 0.1:
        continue
    w = 2 / (complex(P, tt) - 2)
    ok1 &= close(abs(w - 1 / (P - 2)), 1 / abs(P - 2)) and (w.imag > 0) == (tt < 0)
    w = 2 / (complex(tt, Q_) - 2)
    ok2 &= close(abs(w - complex(0, -1 / Q_)), 1 / abs(Q_)) and (w.real > 0) == (tt > 2)
check("Q7(i) circle and Im(w)>0 region", ok1)
check("Q7(ii) circle and Re(w)>0 region", ok2)

# ---------------- Q8
F = x**2 * (x - c)**2 * (x - h) / 5
check("Q8(i) F(x)+F(c-x)", sp.factor(F + F.subs(x, c - x) - x**2 * (x - c)**2 * (c - 2 * h) / 5) == 0)
F = F.subs(h, c / 2)
f = sp.diff(F, x)
check("Q8(iii) f formula", sp.expand(f - x * (x - c) * (5 * x**2 - 5 * c * x + c**2) / 5) == 0)
check("Q8(iii) f monic quartic", sp.Poly(f, x).degree() == 4 and sp.Poly(f, x).LC() == 1)
check("Q8(iii) f'' formula", sp.expand(sp.diff(f, x, 2) - sp.Rational(12, 5) * (5 * x**2 - 5 * c * x + c**2)) == 0)
roots = sorted(sp.solve(5 * x**2 - 5 * x + 1, x), key=lambda v: float(v))
ra, rb = roots
F1_ = F.subs(c, 1)
areas = [F1_.subs(x, ra) - F1_.subs(x, 0), F1_.subs(x, rb) - F1_.subs(x, ra), F1_.subs(x, 1) - F1_.subs(x, rb)]
av = [float(sp.N(v, 30)) for v in areas]
check("Q8 areas -A, 2A, -A", av[0] < 0 and close(av[1], -2 * av[0]) and close(av[2], av[0]) and sp.simplify(ra + rb - 1) == 0)

# ---------------- Q9
g_ = 9.81
ok = [True] * 5
count = 0
while count < 5000:
    H, U, V, th = random.uniform(0.5, 20), random.uniform(1, 40), random.uniform(1, 40), random.uniform(0.05, 1.5)
    T = H / (U * math.sin(th))
    height = H - g_ * T * T / 2
    if height < 0:
        continue
    count += 1
    D = (V + U * math.cos(th)) * T
    beta = math.atan2(H, D)
    ok[0] &= close(D * math.sin(th) - H * math.cos(th), V * H / U)
    ok[1] &= th > beta
    ok[2] &= U * math.sin(th) >= math.sqrt(g_ * H / 2) - 1e-9
    ok[3] &= U / V > math.sin(beta)
    ok[4] &= (height > H / 2) == (U * math.sin(th) - g_ * T > 0)
for nm, v in zip(("relation", "theta>beta", "U sin theta bound", "U/V>sin beta", "above h/2 iff rising"), ok):
    check("Q9 " + nm, v)

# ---------------- Q10
m, lam, ell, aa_ = sp.symbols('m lambda l a', positive=True)
th = sp.symbols('theta')
PE = -m * g * aa_ * sp.cos(2 * th) + lam / (2 * ell) * (2 * aa_ * sp.cos(th) - ell)**2
cosal = lam * ell / (2 * (aa_ * lam - m * g * ell))
dPE = sp.expand_trig(sp.diff(PE, th))
check("Q10(i) dPE/dtheta vanishes at cos(alpha)",
      sp.simplify(dPE.subs(sp.sin(th), 1).subs(sp.cos(th), cosal)) == 0)
cb, usq = sp.symbols('cb usq')
energy = (-m * g * aa_ * (2 * cb**2 - 1) + lam / (2 * ell) * (2 * aa_ * cb - ell)**2
          - (m * usq / 2 - m * g * aa_ + lam / (2 * ell) * (2 * aa_ - ell)**2))
claim = (cosal - cb)**2 - (1 - cosal)**2 - m * usq / (2 * aa_ * lam) * cosal
check("Q10(ii) rest equation equivalent to energy equation",
      sp.simplify(energy - claim * aa_ * lam / cosal) == 0)
ok = True
for _ in range(5000):
    radius, mass, speed, ca = (random.uniform(0.2, 5), random.uniform(0.2, 5), random.uniform(0, 8),
                               random.uniform(0.05, 0.99))
    modulus = random.uniform(0.2, 20)
    cos_beta = ca - math.sqrt((1 - ca)**2 + mass * speed**2 * ca / (2 * radius * modulus))
    ok &= (cos_beta > 0) == (speed**2 < 2 * radius * modulus / mass * (2 - 1 / ca))
check("Q10(ii) cos(beta)>0 iff u^2 < (2 a lambda/m)(2 - sec alpha)", ok)


# ---------------- Q11
def p_a_wins(pp, a_, b_):
    """Exact solve of the run-length chain. State (face, length)."""
    qq = 1 - pp
    states = [('H', i) for i in range(1, a_)] + [('T', j) for j in range(1, b_)]
    idx = {s: i for i, s in enumerate(states)}
    n_ = len(states)
    Mx = sp.zeros(n_, n_)
    rhs = sp.zeros(n_, 1)
    for s, i in idx.items():
        Mx[i, i] += 1
        face, ln = s
        for nf, pr in (('H', pp), ('T', qq)):
            nl = ln + 1 if nf == face else 1
            if nf == 'H' and nl == a_:
                rhs[i] += pr
            elif nf == 'T' and nl == b_:
                pass
            else:
                Mx[i, idx[(nf, nl)]] -= pr
    sol = Mx.LUsolve(rhs)
    return pp * sol[idx[('H', 1)]] + qq * sol[idx[('T', 1)]]


ok1 = ok2 = ok3 = True
for pp in (sp.Rational(1, 2), sp.Rational(1, 7), sp.Rational(3, 5), sp.Rational(9, 10)):
    qq = 1 - pp
    ok1 &= p_a_wins(pp, 2, 2) == pp**2 * (1 + qq) / (1 - pp * qq)
    ok2 &= p_a_wins(pp, 3, 3) == pp**2 * (1 - qq**3) / (1 - (1 - pp**2) * (1 - qq**2))
    for a_ in range(2, 6):
        for b_ in range(2, 6):
            ok3 &= p_a_wins(pp, a_, b_) == pp**(a_ - 1) * (1 - qq**b_) / (1 - (1 - pp**(a_ - 1)) * (1 - qq**(b_ - 1)))
check("Q11(i) formula", ok1)
check("Q11(ii) formula", ok2)
check("Q11(iii) general formula", ok3)

# ---------------- Q12
ok1 = ok2 = ok3 = True
for _ in range(20000):
    n_ = random.randint(2, 9)
    w = [random.random() for _ in range(n_)]
    T = sum(w)
    pr = [v / T for v in w]
    eps = [v - 1 / n_ for v in pr]
    two = sum(v * v for v in pr)
    ok1 &= close(two, 1 / n_ + sum(e * e for e in eps)) and two > 1 / n_
    lhs = sum(w[i] * w[j] for i in range(n_) for j in range(i))
    ok2 &= lhs <= (n_ - 1) / (2 * n_) * T * T * (1 + 1e-12)
    ok3 &= sum(v**3 for v in pr) > 1 / n_**2
check("Q12(i) P(same twice)", ok1)
check("Q12(ii) inequality", ok2)
check("Q12(iii) biased more likely to repeat three times", ok3)

print(f"\n{sum(RESULTS)}/{len(RESULTS)} checks passed")
sys.exit(0 if all(RESULTS) else 1)
