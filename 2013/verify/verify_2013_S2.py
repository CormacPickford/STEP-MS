"""Independent checks of every answer in the 2013 STEP II mark scheme.

Run:  python3 2013/verify/verify_2013_S2.py
Each check prints PASS/FAIL; the script exits non-zero if any check fails.
"""
import itertools
import math
import sys

import mpmath as mp
import numpy as np
import sympy as sp

FAILS = []
rng = np.random.default_rng(2013)
mp.mp.dps = 30


def check(name, cond):
    print(("PASS  " if cond else "FAIL  ") + name)
    if not cond:
        FAILS.append(name)


x, t = sp.symbols("x t", real=True)

# ---------------------------------------------------------------- Q1
m0 = mp.e ** -1
check("Q1 y=x/e touches ln x at x=e", abs(mp.log(mp.e) - m0 * mp.e) < 1e-25 and abs(1 / mp.e - m0) < 1e-25)
ok_i = True
for m in (0.1, 0.2, 0.3, 0.36):
    a = mp.findroot(lambda s: mp.log(s) - m * s, (1.0000001, mp.e), solver="bisect")
    b = mp.findroot(lambda s: mp.log(s) - m * s, (mp.e, 100), solver="bisect")
    ok_i &= a < mp.e < b and abs(b * mp.log(a) - a * mp.log(b)) < 1e-20
check("Q1(i) a < e < b and a^b = b^a", ok_i)
ok = True
for _ in range(3000):
    p, q = sorted(rng.uniform(0.05, 20, 2))
    c = math.log(p) - (math.log(q) - math.log(p)) / (q - p) * p
    if abs(c) > 1e-9:
        ok &= (q * math.log(p) > p * math.log(q)) == (c > 0)
check("Q1(ii) p^q > q^p exactly when the intercept is positive", ok)
ok = True
for _ in range(2000):
    p, q = sorted(rng.uniform(math.e, 40, 2))
    ok &= math.log(p) - (math.log(q) - math.log(p)) / (q - p) * p > 0
check("Q1(iii) intercept positive when e <= p < q", ok)
check("Q1(iii) e^pi > pi^e", mp.e ** mp.pi > mp.pi ** mp.e)
ok = True
for p in np.linspace(0.3, 2.6, 30):
    q = float(mp.findroot(lambda s: mp.log(s) - mp.log(p) - (s - p) / mp.e, (mp.e, 1000), solver="bisect"))
    ok &= q > p and p * math.log(q) > q * math.log(p)
check("Q1(iv) chord gradient 1/e gives q^p > p^q", ok)

# ---------------------------------------------------------------- Q2
I = lambda n: mp.quad(lambda s: s ** n * (1 - s) ** n, [0, 1])
ok1 = ok2 = ok3 = True
for n in range(1, 9):
    L = mp.quad(lambda s: s ** (n - 1) * (1 - s) ** n, [0, 1])
    R = mp.quad(lambda s: s ** n * (1 - s) ** (n - 1), [0, 1])
    ok1 &= abs(L - R) < 1e-20 and abs(2 * L - I(n - 1)) < 1e-20
    J = mp.quad(lambda s: s ** (n - 1) * (1 - s) ** (n + 1), [0, 1])
    ok2 &= abs(I(n) - mp.mpf(n) / (n + 1) * J) < 1e-20 and abs(I(n) - mp.mpf(n) / (2 * (2 * n + 1)) * I(n - 1)) < 1e-20
    ok3 &= abs(I(n) - mp.factorial(n) ** 2 / mp.factorial(2 * n + 1)) < 1e-20
check("Q2(i) symmetry and halving identities", ok1)
check("Q2(i) recurrence", ok2)
check("Q2(ii) closed form", ok3)
check("Q2(iii) I_1/2 = pi/8", abs(I(mp.mpf(1) / 2) - mp.pi / 8) < 1e-12)
check("Q2(iii) I_3/2 = 3pi/128", abs(I(mp.mpf(3) / 2) - 3 * mp.pi / 128) < 1e-15)

# ---------------------------------------------------------------- Q3
ok1 = ok2 = ok3 = True
count = [0, 0, 0]
for _ in range(60000):
    a, b, c = rng.uniform(-4, 4, 3)
    r = np.roots([1, 3 * a, 3 * b, c])
    if np.max(np.abs(r.imag)) > 1e-12:
        continue
    r = r.real
    pos = int((r > 0).sum())
    if c < 0:
        count[0] += 1
        ok1 &= pos in (1, 3)
    if pos == 3:
        count[1] += 1
        ok2 &= a * a > b > 0 and a < 0 and c < 0
    if a * b < 0 and c > 0:
        count[2] += 1
        ok3 &= pos == 2 and int((r < 0).sum()) == 1
check("Q3(i) c<0: one or three positive roots", ok1 and count[0] > 100)
check("Q3(ii) three positive roots imply (*)", ok2 and count[1] > 20)
check("Q3(iii) ab<0, c>0: two positive, one negative", ok3 and count[2] > 100)
r = sp.real_roots(x ** 3 - 6 * x ** 2 + 9 * x - 5)
check("Q3(iv) example has one real root and satisfies (*)", len(r) == 1 and (-2) ** 2 > 3 > 0)

# ---------------------------------------------------------------- Q4


def midpoint(a, b):
    r = np.roots([1 + b * b, -2 * a * b * b, a * a * b * b - 1])
    xm = r.mean().real
    return xm, b * (xm - a)


ok = ok2 = ok3 = True
for _ in range(500):
    a, b = rng.uniform(-1, 1), rng.uniform(-5, 5)
    xm, ym = midpoint(a, b)
    ok &= math.isclose(xm, a * b * b / (1 + b * b), abs_tol=1e-9) and math.isclose(ym, -a * b / (1 + b * b), abs_tol=1e-9)
    ok2 &= math.isclose(xm * xm + ym * ym, a * xm, abs_tol=1e-9)
    bb = rng.uniform(0.001, 1)
    xm, ym = midpoint(1 / bb, bb)
    ok3 &= math.isclose(xm * xm + ym * ym, -ym, abs_tol=1e-9) and 0 < xm <= 0.5 + 1e-12 and -1 < ym <= -0.5 + 1e-12
check("Q4 midpoint formula", ok)
check("Q4(ii)(a) circle x^2+y^2=ax", ok2)
check("Q4(ii)(b) lower right quarter of x^2+y^2=-y", ok3)
for b in (0.3, 1.4, 5.0):
    P, Q = midpoint(-1, b), midpoint(1, b)
    check(f"Q4(i) segment length, b={b}", math.isclose(math.dist(P, Q), 2 * b / math.sqrt(1 + b * b), abs_tol=1e-9))

# ---------------------------------------------------------------- Q5
f = (x ** 2 - x + 1) ** 3 / (x ** 2 - x) ** 2
check("Q5(ii) f(1/x) = f(x)", sp.simplify(f.subs(x, 1 / x) - f) == 0)
check("Q5(ii) f(1-x) = f(x)", sp.simplify(f.subs(x, 1 - x) - f) == 0)
crit = sp.real_roots(sp.numer(sp.together(sp.diff(f, x))))
crit = sorted(set(c for c in crit if c not in (0, 1)), key=float)
check("Q5 stationary points -1, 1/2, 2", crit == [-1, sp.Rational(1, 2), 2])
check("Q5 value 27/4 at each", all(f.subs(x, v) == sp.Rational(27, 4) for v in (-1, sp.Rational(1, 2), 2)))
N1 = sp.factor_list(sp.expand(4 * (x ** 2 - x + 1) ** 3 - 27 * (x ** 2 - x) ** 2))[1]
check("Q5(iii) f=27/4 has double roots -1, 1/2, 2 only",
      sorted((sp.degree(g, x), e) for g, e in N1) == [(1, 2), (1, 2), (1, 2)])
R = sp.solve(sp.expand(36 * (x ** 2 - x + 1) ** 3 - 343 * (x ** 2 - x) ** 2), x)
want = [-2, sp.Rational(-1, 2), sp.Rational(1, 3), sp.Rational(2, 3), sp.Rational(3, 2), 3]
check("Q5(iii) six roots of f=343/36", sorted(R, key=float) == want)
fn = sp.lambdify(x, f, "math")
ok = ok2 = True
for s in np.linspace(-6, 7, 5203):
    if min(abs(s - v) for v in [0, 1, -1, 0.5, 2] + [float(w) for w in want]) < 1e-3:
        continue
    ok &= fn(s) > 27 / 4
    inside = s < -2 or -0.5 < s < 0 or 0 < s < 1 / 3 or 2 / 3 < s < 1 or 1 < s < 1.5 or s > 3
    ok2 &= (fn(s) > 343 / 36) == inside
check("Q5(iii) f > 27/4 away from the listed points", ok)
check("Q5(iii) solution set of f > 343/36", ok2)

# ---------------------------------------------------------------- Q6
a, b = sp.symbols("a b", positive=True)
step = lambda u: 1 + 1 / u
# a = u_{n-2}; u_n = step(step(a)); u_{n+2} = step(step(u_n))
un = step(step(a))
check("Q6(i) identity", sp.simplify(step(step(un)) - un - (un - a) / ((1 + un) * (1 + a))) == 0)
for u1 in (1, 3):
    u = [mp.mpf(u1)]
    for _ in range(40):
        u.append(1 + 1 / u[-1])
    check(f"Q6(iii) limit is the golden ratio, u1={u1}", abs(u[-1] - (1 + mp.sqrt(5)) / 2) < 1e-14)
    check(f"Q6 1<=u_n<=2 from n=2, u1={u1}", all(1 <= v <= 2 for v in u[1:]))
    odd, even = u[0:30:2], u[1:30:2]
    s = 1 if u1 == 1 else -1
    check(f"Q6 directions of monotonicity, u1={u1}",
          all(s * (q - p) > 0 for p, q in zip(odd, odd[1:])) and all(s * (q - p) < 0 for p, q in zip(even, even[1:])))

# ---------------------------------------------------------------- Q7
p, q = sp.symbols("p q")
check("Q7(i) (3p+4q, 2p+3q) preserves x^2-2y^2", sp.expand((3 * p + 4 * q) ** 2 - 2 * (2 * p + 3 * q) ** 2 - p ** 2 + 2 * q ** 2) == 0)
check("Q7(i) solutions (3,2), (17,12)", 3 ** 2 - 2 * 2 ** 2 == 1 and 17 ** 2 - 2 * 12 ** 2 == 1)
ok = True
for bp in sp.primerange(2, 60):
    found = set()
    for c in range(1, int((bp ** 3 + 1) ** 0.5) + 2):
        d = c ** 4 - bp ** 3
        if d > 0 and math.isqrt(d) ** 2 == d:
            found.add((math.isqrt(d), c * c))
    pred = set()
    for aa, c2 in (((bp ** 3 - 1) / 2, (bp ** 3 + 1) / 2), (bp * (bp - 1) / 2, bp * (bp + 1) / 2)):
        if aa == int(aa) and c2 == int(c2) and math.isqrt(int(c2)) ** 2 == int(c2):
            pred.add((int(aa), int(c2)))
    ok &= found == pred
check("Q7(iii) two cases give every solution for primes below 60", ok)
check("Q7(iii) 28^2+8^3=6^4 and 1176^2+49^3=35^4", 28 ** 2 + 8 ** 3 == 6 ** 4 and 1176 ** 2 + 49 ** 3 == 35 ** 4)

# ---------------------------------------------------------------- Q8
ok = ok2 = ok3 = True
for tv in (0.01, 0.5, 1, 3, 10, 100):
    F = lambda s: 1 / (1 + s)
    g = lambda s: math.log(1 + s) / s
    h = 1e-6 * max(tv, 1)
    gp = (g(tv + h) - g(tv - h)) / (2 * h)
    ok &= math.isclose(tv * gp, F(tv) - g(tv), abs_tol=1e-6)
    xs = np.linspace(0, tv, 400001)
    A = float(np.max(xs * (F(xs) - F(tv))))
    x0 = math.sqrt(1 + tv) - 1
    A0 = 1 - 2 / math.sqrt(1 + tv) + 1 / (1 + tv)
    ok2 &= math.isclose(A, A0, rel_tol=1e-6) and math.isclose(x0 * (F(x0) - F(tv)), A0, rel_tol=1e-9)
    ok3 &= -tv * tv * (1 / (tv * (1 + tv)) - math.log(1 + tv) / tv ** 2) > A0
    ok3 &= math.log(math.sqrt(1 + tv)) > 1 - 1 / math.sqrt(1 + tv)
check("Q8(ii) t g' = f - g for f = 1/(1+x)", ok)
check("Q8 x0 and A0 against numerical maximisation", ok2)
check("Q8 both inequalities", ok3)

# ---------------------------------------------------------------- Q9
W, th, RS, RD, FS, FD = sp.symbols("W theta R_S R_D F_S F_D")
sol = sp.solve([2 * RS - 3 * W, FS - FD, FS + FD * sp.cos(th) - RD * sp.sin(th),
                2 * RD * sp.cos(th) + 2 * FD * sp.sin(th) - W], [RS, RD, FS, FD], dict=True)[0]
check("Q9 R_S = 3W/2", sp.simplify(sol[RS] - sp.Rational(3, 2) * W) == 0)
check("Q9 R_D = W/2", sp.simplify(sol[RD] - W / 2) == 0)
check("Q9 F = W sin/(2(1+cos))", sp.simplify(sol[FD] - W * sp.sin(th) / (2 * (1 + sp.cos(th)))) == 0)
# vertical equilibrium of a lower disc is then automatic
check("Q9 lower disc vertical equilibrium", sp.simplify(sol[RS] - W - sol[RD] * sp.cos(th) - sol[FD] * sp.sin(th)) == 0)
check("Q9 tan 15 = 2 - sqrt 3", abs(mp.tan(mp.pi / 12) - (2 - mp.sqrt(3))) < 1e-25)
check("Q9 floor contact never slips first", all(
    math.sin(v) / (2 * (1 + math.cos(v))) / 1.5 < math.sin(v) / (2 * (1 + math.cos(v))) / 0.5
    for v in np.linspace(math.pi / 6, math.pi / 2 - 0.01, 50)))

# ---------------------------------------------------------------- Q10
ok = True
g = 9.8
for al in (0.3, 0.8, 1.2):
    u = 20
    for tt in np.linspace(0.05, 2 * u * math.sin(al) / g * 0.98, 40):
        X, Y = u * math.cos(al) * tt, u * math.sin(al) * tt - g * tt * tt / 2
        tphi = (u * math.sin(al) - g * tt) / (u * math.cos(al))
        ok &= math.isclose(2 * Y / X, math.tan(al) + tphi, abs_tol=1e-9)
check("Q10(i) 2 tan theta = tan alpha + tan phi", ok)


def times(al, u=20.0):
    T = math.tan(al / 2)
    return 2 * u * math.cos(al) * (math.tan(al) - T) / g, u * math.cos(al) * (math.tan(al) + T) / g


tB, tC = times(math.pi / 3)
check("Q10(ii) B = C at alpha = 60", math.isclose(tB, tC, rel_tol=1e-12))
check("Q10(iii) B first for alpha < 60", all(times(a_)[0] < times(a_)[1] for a_ in np.linspace(0.01, math.pi / 3 - 0.01, 60)))
check("Q10 C first for alpha > 60 (converse sanity check)", all(times(a_)[0] > times(a_)[1] for a_ in np.linspace(math.pi / 3 + 0.01, 1.5, 30)))

# ---------------------------------------------------------------- Q11
u, e = sp.symbols("u e", positive=True)


def collide(v, i):
    a_, b_ = v[i], v[i + 1]
    v[i] = (a_ + b_ - e * (a_ - b_)) / 2
    v[i + 1] = (a_ + b_ + e * (a_ - b_)) / 2


v = [u, 0, 0]
collide(v, 0)
collide(v, 1)
check("Q11(i) speeds after two collisions", all(sp.simplify(p_ - q_) == 0 for p_, q_ in
      zip(v, [u * (1 - e) / 2, u * (1 - e ** 2) / 4, u * (1 + e) ** 2 / 4])))
collide(v, 0)
check("Q11(ii) v2'' factorised", sp.simplify(v[1] - u * (3 - e) * (1 - e) * (1 + e) / 8) == 0)


def ncoll(ev):
    v = [1.0, 0.0, 0.0]
    n = 0
    while n < 50:
        for i in (0, 1):
            if v[i] > v[i + 1] + 1e-12:
                a_, b_ = v[i], v[i + 1]
                v[i], v[i + 1] = (a_ + b_ - ev * (a_ - b_)) / 2, (a_ + b_ + ev * (a_ - b_)) / 2
                n += 1
                break
        else:
            return n
    return n


e0 = 3 - 2 * math.sqrt(2)
check("Q11(ii) fourth collision iff e < 3-2sqrt2",
      all((ncoll(ev) >= 4) == (ev < e0) for ev in np.linspace(0.02, 0.98, 97)) and ncoll(e0 - 1e-3) >= 4 and ncoll(e0 + 1e-3) == 3)

# ---------------------------------------------------------------- Q12
ok = ok2 = ok3 = True
for lam in (mp.mpf("0.1"), mp.mpf("0.7"), mp.mpf(2), mp.mpf(5)):
    pr = [mp.e ** -lam * mp.mpf(lam) ** k / mp.factorial(k) for k in range(80)]
    al, be = mp.cosh(lam), mp.sinh(lam)
    EX = sum(k * pr[k] for k in range(1, 80, 2))
    EY = sum(k * pr[k] for k in range(2, 80, 2))
    VX = sum(k * k * pr[k] for k in range(1, 80, 2)) - EX ** 2
    VY = sum(k * k * pr[k] for k in range(2, 80, 2)) - EY ** 2
    s = al + be
    ok &= abs(EX - lam * al / s) < 1e-20 and abs(EY - lam * be / s) < 1e-20
    ok2 &= abs(VX - ((lam * al + lam ** 2 * be) / s - (lam * al / s) ** 2)) < 1e-18
    ok2 &= abs(VY - ((lam * be + lam ** 2 * al) / s - (lam * be / s) ** 2)) < 1e-18
    ok3 &= abs(VX + VY - lam - 2 * lam ** 2 * al * be / s ** 2) < 1e-18 and VX + VY > lam
check("Q12(i) means", ok)
check("Q12(ii) variances", ok2)
check("Q12(ii) Var X + Var Y > Var(X+Y) for lambda > 0", ok3)

# ---------------------------------------------------------------- Q13


def runs(p_, L=14):
    S, A = [0.0] * (L + 1), [0.0] * (L + 1)
    for seq in itertools.product((0, 1), repeat=L):
        w = p_ ** sum(seq) * (1 - p_) ** (L - sum(seq))
        s = 1
        while s < L and seq[s] == seq[0]:
            s += 1
        al_ = 1
        while al_ < L and seq[al_] != seq[al_ - 1]:
            al_ += 1
        S[s] += w
        A[al_] += w
    return S, A


ok = ok2 = ok3 = True
for p_ in (0.1, 0.35, 0.8):
    q_ = 1 - p_
    S, A = runs(p_)
    ok &= math.isclose(A[1], p_ ** 2 + q_ ** 2) and math.isclose(S[1], 2 * p_ * q_) and S[1] < A[1]
    ok2 &= math.isclose(S[2], A[2]) and math.isclose(S[3], A[3])
    for n in range(2, 6):
        ok3 &= math.isclose(S[2 * n], p_ ** (2 * n) * q_ + p_ * q_ ** (2 * n))
        ok3 &= math.isclose(A[2 * n], p_ ** (n + 1) * q_ ** n + p_ ** n * q_ ** (n + 1))
        ok3 &= math.isclose(S[2 * n + 1], p_ ** (2 * n + 1) * q_ + p_ * q_ ** (2 * n + 1))
        ok3 &= math.isclose(A[2 * n + 1], p_ ** (n + 2) * q_ ** n + p_ ** n * q_ ** (n + 2))
        ok3 &= S[2 * n] > A[2 * n] and S[2 * n + 1] > A[2 * n + 1]
check("Q13(i) n=1", ok)
check("Q13(ii) equalities at 2 and 3", ok2)
check("Q13(iii) probabilities and inequalities by enumeration", ok3)
P, Qs = sp.symbols("p q")
ok = True
for n in range(2, 7):
    ok &= sp.expand(P ** (2 * n) * Qs + P * Qs ** (2 * n) - P ** (n + 1) * Qs ** n - P ** n * Qs ** (n + 1)
                    - P * Qs * (P ** n - Qs ** n) * (P ** (n - 1) - Qs ** (n - 1))) == 0
    ok &= sp.expand(P ** (2 * n + 1) * Qs + P * Qs ** (2 * n + 1) - P ** (n + 2) * Qs ** n - P ** n * Qs ** (n + 2)
                    - P * Qs * (P ** (n + 1) - Qs ** (n + 1)) * (P ** (n - 1) - Qs ** (n - 1))) == 0
check("Q13(iii) factorisations", ok)

print()
print("All checks passed." if not FAILS else f"{len(FAILS)} FAILED: {FAILS}")
sys.exit(1 if FAILS else 0)
