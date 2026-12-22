"""Independent checks of every numerical/algebraic answer in the 2006 STEP II mark scheme.

Run:  python3 2006/verify/verify_2006_S2.py
Each check prints PASS/FAIL; the script exits non-zero if any check fails.
"""
import math
import sys
from fractions import Fraction as Fr

import mpmath as mp
import sympy as sp

FAILS = []


def check(name, cond):
    print(("PASS  " if cond else "FAIL  ") + name)
    if not cond:
        FAILS.append(name)


mp.mp.dps = 30
x, y, t, c, k, n, N = sp.symbols("x y t c k n N", real=True)
pi = sp.pi

# ---------------------------------------------------------------- Q1
u = [None, sp.Integer(2)]
for _ in range(4):
    u.append(sp.cancel(k - 36 / u[-1]))
check("Q1(a) u2 = k - 18 = 2 iff k = 20", sp.solve(u[2] - 2, k) == [20])
check("Q1(b) u3 = (k^2-18k-36)/(k-18)", sp.simplify(u[3] - (k**2 - 18 * k - 36) / (k - 18)) == 0)
check("Q1(b) u3 = 2 iff k(k-20) = 0", sp.factor(sp.numer(sp.together(u[3] - 2))) in (k * (k - 20), -k * (20 - k)))
check("Q1(c) u4 = (k^3-18k^2-72k+648)/(k^2-18k-36)",
      sp.simplify(u[4] - (k**3 - 18 * k**2 - 72 * k + 648) / (k**2 - 18 * k - 36)) == 0)
check("Q1(c) u5 = (k^4-18k^3-108k^2+1296k+1296)/(k^3-18k^2-72k+648)",
      sp.simplify(u[5] - (k**4 - 18 * k**3 - 108 * k**2 + 1296 * k + 1296) / (k**3 - 18 * k**2 - 72 * k + 648)) == 0)
q = sp.expand(sp.numer(sp.together(u[5] - 2)))
check("Q1(c) u5 = 2 gives k^4 - 20k^3 - 72k^2 + 1440k = 0 = k(k-20)(k^2-72)",
      sp.expand(q - (k**4 - 20 * k**3 - 72 * k**2 + 1440 * k)) == 0
      and sp.expand(k * (k - 20) * (k**2 - 72) - q) == 0)
for kv in (6 * sp.sqrt(2), -6 * sp.sqrt(2)):
    seq = [sp.Integer(2)]
    for _ in range(8):
        seq.append(sp.nsimplify(sp.simplify(kv - 36 / seq[-1])))
    check(f"Q1(c) k = {kv}: exact period 4 (u2, u3 != 2; u5 = u1)",
          sp.simplify(seq[4] - 2) == 0 and sp.simplify(seq[1] - 2) != 0 and sp.simplify(seq[2] - 2) != 0
          and sp.simplify(seq[8] - 2) == 0)
v = 2.0
ok = True
for _ in range(200):
    v = 37 - 36 / v
    ok = ok and v >= 2
check("Q1(ii) k = 37: all terms >= 2 and the sequence tends to 36", ok and abs(v - 36) < 1e-9)
check("Q1(ii) l^2 - 37l + 36 = (l-1)(l-36)", sp.expand((t - 1) * (t - 36)) == t**2 - 37 * t + 36)

# ---------------------------------------------------------------- Q2
check("Q2 1+1+1/2+1/6 = 8/3 < e", Fr(8, 3) == 1 + 1 + Fr(1, 2) + Fr(1, 6) and math.e > 8 / 3)
check("Q2 n! > 2^n for 4 <= n <= 40", all(math.factorial(m) > 2**m for m in range(4, 41)))
check("Q2 sum_{n>=4} 2^-n = 1/8 and 8/3 + 1/8 = 67/24 > e",
      sp.summation(sp.Rational(1, 2)**n, (n, 4, sp.oo)) == sp.Rational(1, 8) and Fr(8, 3) + Fr(1, 8) == Fr(67, 24)
      and math.e < 67 / 24)
yp = lambda xv: 6 * mp.e**(2 * xv) - 14 / (mp.mpf(4) / 3 - xv)
check("Q2 y'(1/2) = 6e - 84/5 < 0, and 6*67/24 = 16.75 < 16.8", yp(mp.mpf(1) / 2) < 0 and Fr(6 * 67, 24) == Fr(67, 4))
check("Q2 y'(1) = 6e^2 - 42 > 0, and 6*64/9 = 42 2/3", yp(1) > 0 and Fr(6 * 64, 9) == 42 + Fr(2, 3))
check("Q2 y'(5/4) = 6e^2.5 - 168 < 0, and e^2.5 < 9*sqrt3 < 18", yp(mp.mpf(5) / 4) < 0 and mp.e**2.5 < 9 * mp.sqrt(3) < 18)
r1 = mp.findroot(yp, (0.5, 1), solver="bisect")
r2 = mp.findroot(yp, (1, 1.25), solver="bisect")
check(f"Q2 y' = 0 at x = {float(r1):.4f} in (1/2, 1) (min) and {float(r2):.4f} in (1, 5/4) (max)",
      0.5 < r1 < 1 < r2 < 1.25 and mp.diff(yp, r1) > 0 and mp.diff(yp, r2) < 0)

# ---------------------------------------------------------------- Q3
s24 = sp.sqrt(24)
check("Q3(i) 1/(5+sqrt24) = 5 - sqrt24", sp.simplify(1 / (5 + s24) - (5 - s24)) == 0)
check("Q3(i) (5+sqrt24)^4 + (5-sqrt24)^4 = 9602 = 98^2 - 2, 98 = 10^2 - 2",
      sp.expand((5 + s24)**4 + (5 - s24)**4) == 9602 and 98**2 - 2 == 9602)
check("Q3(i) 0.1 < 1/(5+sqrt24) < 2/19 < 0.11 (and 200 < 209)",
      0.1 < float(1 / (5 + s24)) < 2 / 19 < 0.11 and 2 * 100 < 11 * 19)
check("Q3(i) 0.11^4 = 0.00014641", Fr(11, 100)**4 == Fr(14641, 10**8))
val = sp.N((5 + s24)**4, 20)
check(f"Q3(i) (5+sqrt24)^4 = {val} rounds to 9601.9999", round(float(val), 4) == 9601.9999 and 9601.99985 < val < 9601.9999)
mp.mp.dps = 80
ok = True
for Nv in range(2, 21):
    r = mp.sqrt(Nv**2 - 1)
    for kv in range(1, 11):
        z = (Nv + r)**kv
        M = round(z)
        ok = ok and abs(z - M) < (2 * Nv - mp.mpf(1) / 2)**(-kv) and M == round((Nv + r)**kv + (Nv - r)**kv)
check("Q3(ii) |(N+sqrt(N^2-1))^k - nearest integer| < (2N-1/2)^-k, nearest integer = M, 2<=N<=20, 1<=k<=10", ok)
mp.mp.dps = 30
check("Q3(ii) 2N - 1/2 < N + sqrt(N^2-1) < 2N for N = 2..50",
      all(2 * Nv - 0.5 < Nv + math.sqrt(Nv * Nv - 1) < 2 * Nv for Nv in range(2, 51)))

# ---------------------------------------------------------------- Q4
quad = lambda f, a, b: mp.quad(f, mp.linspace(a, b, 9))
I1 = quad(lambda s: s * mp.sin(s) / (3 + mp.sin(s)**2), 0, mp.pi)
check("Q4(i) = (1/4) pi ln 3", abs(I1 - mp.pi * mp.log(3) / 4) < 1e-20)
check("Q4(i) int_0^pi sin/(3+sin^2) = (1/2) ln 3",
      abs(quad(lambda s: mp.sin(s) / (3 + mp.sin(s)**2), 0, mp.pi) - mp.log(3) / 2) < 1e-20)
I2 = quad(lambda s: s * mp.sin(s) / (3 + mp.sin(s)**2), 0, 2 * mp.pi)
check("Q4(ii) = -(1/2) pi ln 3", abs(I2 + mp.pi * mp.log(3) / 2) < 1e-20)
I3 = quad(lambda s: s * abs(mp.sin(2 * s)) / (3 + mp.sin(s)**2), 0, mp.pi)
check("Q4(iii) = pi ln(4/3)", abs(I3 - mp.pi * mp.log(mp.mpf(4) / 3)) < 1e-20)
ok = True
for f in (lambda s: s**2, lambda s: mp.exp(s), lambda s: 1 / (2 + s)):
    ok = ok and abs(quad(lambda s: s * f(mp.sin(s)), 0, mp.pi) - mp.pi / 2 * quad(lambda s: f(mp.sin(s)), 0, mp.pi)) < 1e-20
check("Q4 int_0^pi x f(sin x) = (pi/2) int_0^pi f(sin x) for three test f", ok)

# ---------------------------------------------------------------- Q5
ok1 = ok2 = okA = okB = True
for nv in range(1, 13):
    A_par = sp.integrate(x**2 + 3 * x - 1, (x, 1, nv))
    A_i = sum(sp.integrate(x**2 + 3 * j - 1, (x, j, j + 1)) for j in range(1, nv))
    A_ii = sum(j**2 + 3 * j - 1 for j in range(1, nv))
    ok1 = ok1 and A_par - A_i == sp.Rational(3, 2) * (nv - 1)
    ok2 = ok2 and A_par - A_ii == sp.Rational(1, 6) * (nv - 1) * (3 * nv + 11)
    okA = okA and A_par == sp.Rational(1, 6) * (nv - 1) * (2 * nv**2 + 11 * nv + 5) \
        and A_i == sp.Rational(1, 6) * (nv - 1) * (2 * nv**2 + 11 * nv - 4)
    okB = okB and A_ii == sp.Rational(1, 6) * (nv - 1) * (2 * nv**2 + 8 * nv - 6)
check("Q5(i) area between curves = (3/2)(n-1), n = 1..12", ok1)
check("Q5(i) areas (n-1)(2n^2+11n+5)/6 and (n-1)(2n^2+11n-4)/6", okA)
check("Q5(ii) area between curves = (n-1)(3n+11)/6, n = 1..12", ok2)
check("Q5(ii) step-function area (n-1)(2n^2+8n-6)/6", okB)
kk = sp.symbols("kk", integer=True, positive=True)
strip = sp.integrate(x**2 + 3 * x - 1, (x, kk, kk + 1)) - (kk**2 + 3 * kk - 1)
check("Q5(ii) Method III strip = (6k+11)/6", sp.simplify(strip - (6 * kk + 11) / sp.Integer(6)) == 0)

# ---------------------------------------------------------------- Q6
a_, b_, c_, z = sp.symbols("a b c z", real=True)
lag = (a_**2 + b_**2 + c_**2) * (x**2 + y**2 + z**2) - (a_ * x + b_ * y + c_ * z)**2
check("Q6 Lagrange identity: RHS - LHS = (bx-ay)^2 + (cy-bz)^2 + (az-cx)^2",
      sp.expand(lag - ((b_ * x - a_ * y)**2 + (c_ * y - b_ * z)**2 + (a_ * z - c_ * x)**2)) == 0)
check("Q6(i) 9(x^2+392) - (x+56)^2 = 8(x-7)^2, so x = 7",
      sp.expand(9 * (x**2 + 392) - (x + 56)**2 - 8 * (x - 7)**2) == 0)
check("Q6(i) y = z = 14: (x+28+28)^2 and 9(x^2+196+196)", 2 * 14 + 2 * 14 == 56 and 14**2 * 2 == 392)
check("Q6(ii) 243^2 = 81*729 = 3^10, 8^2+4^2+1 = 81", 243**2 == 81 * 729 == 3**10 and 8**2 + 4**2 + 1 == 81)
p_, q_, r_ = 24, 6, 1
check("Q6(ii) (24, 6, 1) satisfies both equations", p_**2 + 4 * q_**2 + 9 * r_**2 == 729 and 8 * p_ + 8 * q_ + 3 * r_ == 243)
P, Q, R = sp.symbols("P Q R", real=True)
# the minimum of p^2+4q^2+9r^2 on the plane 8p+8q+3r=243 (Lagrange multipliers) is 729 at (24,6,1) only
lagr = sp.solve([2 * P - 8 * t, 8 * Q - 8 * t, 18 * R - 3 * t, 8 * P + 8 * Q + 3 * R - 243], [P, Q, R, t], dict=True)
check("Q6(ii) the minimum of p^2+4q^2+9r^2 on the plane is 729, attained only at (24, 6, 1)",
      len(lagr) == 1 and (lagr[0][P], lagr[0][Q], lagr[0][R]) == (24, 6, 1))

# ---------------------------------------------------------------- Q7
A_, B_, al, kq = sp.symbols("a b alpha k", positive=True)
grad = sp.diff(B_ * sp.sin(al), al) / sp.diff(A_ * sp.cos(al), al)
check("Q7 tangent gradient -(b/a) cot alpha", sp.simplify(grad + B_ / A_ * sp.cot(al)) == 0)
icpt = B_ * sp.sin(al) - grad * A_ * sp.cos(al)
check("Q7 tangent intercept b cosec alpha", sp.simplify(icpt - B_ / sp.sin(al)) == 0)
mAP = (kq * B_ + B_) / (2 * A_)
xQ = sp.solve(mAP * (x + A_) - B_, x)[0]
check("Q7 Q = ((1-k)a/(1+k), b)", sp.simplify(xQ - (1 - kq) * A_ / (1 + kq)) == 0)
mPQ = sp.simplify((B_ - kq * B_) / (xQ - A_))
check("Q7 gradient PQ = -(1-k^2)b/(2ka)", sp.simplify(mPQ + (1 - kq**2) * B_ / (2 * kq * A_)) == 0)
cPQ = sp.simplify(kq * B_ - mPQ * A_)
check("Q7 intercept PQ = b(1+k^2)/(2k)", sp.simplify(cPQ - B_ * (1 + kq**2) / (2 * kq)) == 0)
sub = {kq: sp.tan(al / 2)}
check("Q7 with k = tan(alpha/2), PQ is the tangent (gradient and intercept agree)",
      all(abs(float(((mPQ - grad).subs(sub)).subs({al: av_, A_: 2, B_: 1}))) < 1e-12
          and abs(float(((cPQ - icpt).subs(sub)).subs({al: av_, A_: 2, B_: 1}))) < 1e-12 for av_ in (0.3, 0.7, 1.2, 1.5)))
check("Q7 k = 0: P = (a,0), Q = (a,b); k = 1: P = (a,b), Q = (0,b)",
      xQ.subs(kq, 0) == A_ and xQ.subs(kq, 1) == 0)

# ---------------------------------------------------------------- Q8
lam = sp.symbols("lambda", positive=True)
s1, s2 = sp.symbols("s1 s2")
av, cv = sp.Matrix([1, 0]), sp.Matrix([0, 1])  # a, c as an independent basis (coefficients)
bv = lam * av + cv
ev, fv = av / 3, (bv + cv) / 2
check("Q8 f = c + (lambda/2) a", fv == cv + lam / 2 * av)
sol = sp.solve(list(s1 * cv - ((1 - s2) * av + s2 * bv)), [s1, s2], dict=True)[0]
dv = sol[s1] * cv
check("Q8 d = c/(1-lambda)", sp.simplify(dv - cv / (1 - lam)) == sp.zeros(2, 1))
sol = sp.solve(list(s1 * bv - ((1 - s2) * ev + s2 * fv)), [s1, s2], dict=True)[0]
gv = sp.simplify(s1 * bv).subs(sol)
check("Q8 g = (2 lambda a + 2 c)/(2 + 3 lambda)", sp.simplify(gv - (2 * lam * av + 2 * cv) / (2 + 3 * lam)) == sp.zeros(2, 1))
sol = sp.solve(list(s1 * av - ((1 - s2) * dv + s2 * gv)), [s1, s2], dict=True)[0]
check("Q8 alpha6 = (2+3lambda)/(5lambda), alpha5 = 2/5: h = (2/5) a, OH:HA = 2:3",
      sp.simplify(sol[s2] - (2 + 3 * lam) / (5 * lam)) == 0 and sp.simplify(sol[s1] - sp.Rational(2, 5)) == 0)

# ---------------------------------------------------------------- Q9
Wq, aq, kk9, ll = sp.symbols("W a k lambda", positive=True)
th = sp.atan(2)
RB = sp.solve(Wq * 3 * aq * sp.cos(th) + kk9 * Wq * ll * aq * sp.cos(th) - sp.Symbol("R") * 6 * aq * sp.sin(th), sp.Symbol("R"))[0]
check("Q9(i) R_B = (3 + lambda k) W / 12", sp.simplify(RB - (3 + ll * kk9) * Wq / 12) == 0)
lam_crit = sp.solve(RB - (kk9 + 1) * Wq / 2, ll)[0]
check("Q9(i) slipping would need lambda = 6 + 3/k > 6 (ladder length 6a)", sp.simplify(lam_crit - (6 + 3 / kk9)) == 0)
RB9 = RB.subs(kk9, 9)
lam_slip = sp.solve(RB9 - 4 * Wq, ll)[0]
# table: moments about H (far leg): weights 12W at 1/4 a, F_A at height a, R_G at 1/2 a
RG = sp.solve(12 * Wq * aq / 4 - RB9 * aq - sp.Symbol("G") * aq / 2, sp.Symbol("G"))[0]
lam_tilt = sp.solve(RG, ll)[0]
check("Q9(ii) k = 9: table slips at lambda = 5, tilts at lambda = 11/3, so it tilts first",
      lam_slip == 5 and lam_tilt == sp.Rational(11, 3) and lam_tilt < lam_slip)
check("Q9(ii) 3W = (1/4) W (1 + 3 lambda) at lambda = 11/3", sp.Rational(1, 4) * (1 + 3 * sp.Rational(11, 3)) == 3)

# ---------------------------------------------------------------- Q10
uu, kq10 = sp.symbols("u k", positive=True)
V, Wv, X, Y = sp.symbols("V W X Y")
s1_ = sp.solve([uu - V - kq10 * Wv, sp.Rational(1, 2) * uu - (Wv - V)], [V, Wv], dict=True)[0]
check("Q10 v = u(2-k)/(2(k+1)), w = 3u/(2(k+1))",
      sp.simplify(s1_[V] - uu * (2 - kq10) / (2 * (kq10 + 1))) == 0 and sp.simplify(s1_[Wv] - 3 * uu / (2 * (kq10 + 1))) == 0)
w_ = s1_[Wv]
s2_ = sp.solve([kq10 * w_ - kq10 * X - 3 * Y, w_ / 4 - (Y - X)], [X, Y], dict=True)[0]
check("Q10 x = 3(4k-3)u/(8(k+1)(k+3))", sp.simplify(s2_[X] - 3 * (4 * kq10 - 3) * uu / (8 * (kq10 + 1) * (kq10 + 3))) == 0)
diff_ = sp.factor(sp.simplify((s1_[V] - s2_[X]) * 8 * (kq10 + 1) * (kq10 + 3) / uu))
check("Q10 v - x proportional to -(2k+11)(2k-3): positive iff 0 < k < 3/2",
      sp.expand(diff_ + (4 * kq10**2 + 16 * kq10 - 33)) == 0 and sp.expand((2 * kq10 + 11) * (2 * kq10 - 3)) == 4 * kq10**2 + 16 * kq10 - 33)
ok = all(((float(s1_[V].subs({kq10: kv, uu: 1})) > float(s2_[X].subs({kq10: kv, uu: 1}))) == (kv < 1.5))
         for kv in [0.1 * j for j in range(1, 40)] if abs(kv - 1.5) > 1e-9)
check("Q10 sweep k = 0.1..3.9: second A-B collision iff k < 3/2", ok)
# (ii) k = 1, u = 1, d = 1: event simulation
vA, vB, vC = 0.25, 0.75, 0.0
xA, xB, xC = 0.0, 0.0, 1.0
t1 = (xC - xB) / vB
xA += vA * t1; xB = xC
vB2 = float(s2_[X].subs({kq10: 1, uu: 1}))
t2 = (xB - xA) / (vA - vB2)
check(f"Q10(ii) k = 1: x = 3u/64 and time between A-B collisions = {t1 + t2:.6f} = 60/13",
      abs(vB2 - 3 / 64) < 1e-15 and abs(t1 + t2 - 60 / 13) < 1e-12)

# ---------------------------------------------------------------- Q11
gq, fq, th11 = sp.symbols("g f theta", positive=True)
T = 2 * uu * sp.sin(th11) / gq
OA = uu * T * sp.cos(th11) - fq * T**2 / 2
check("Q11 OA = 2u^2 sin(theta)(g cos(theta) - f sin(theta))/g^2",
      sp.simplify(OA - 2 * uu**2 * sp.sin(th11) * (gq * sp.cos(th11) - fq * sp.sin(th11)) / gq**2) == 0)
check("Q11(i) xdot = 0 before landing iff tan(theta) > g/(2f)",
      all(((math.cos(tv) / fv < 2 * math.sin(tv) / gv) == (math.tan(tv) > gv / (2 * fv)))
          for tv in (0.2, 0.5, 0.9, 1.2, 1.5) for fv in (0.5, 1, 3) for gv in (9.8, 1)))
ok = True
for gv, fv in ((9.8, 1.0), (9.8, 4.0), (1.0, 0.3), (2.0, 1.9)):
    f_ = sp.lambdify(th11, OA.subs({uu: 1, gq: gv, fq: fv}))
    mx = max(f_(j * (math.pi / 2) / 20000) for j in range(20001))
    OB = (gv - fv) / gv**2
    ok = ok and abs(mx - (math.sqrt(gv * gv + fv * fv) - fv) / gv**2) < 1e-8 \
        and abs(OB / mx - (gv - fv) / (math.sqrt(gv * gv + fv * fv) - fv)) < 1e-6 \
        and abs(float(OA.subs({uu: 1, gq: gv, fq: fv, th11: sp.pi / 4})) - OB) < 1e-12
check("Q11(ii) max OA = u^2(sqrt(f^2+g^2) - f)/g^2, OB = u^2(g-f)/g^2 and the ratio (4 cases)", ok)
check("Q11 f = g: OB = 0 (force antiparallel to the initial velocity)",
      sp.simplify(OA.subs({fq: gq, th11: sp.pi / 4})) == 0)

# ---------------------------------------------------------------- Q12
from itertools import permutations
ps = [Fr(1, 36), Fr(1, 25), Fr(1, 41)]
def binom_pmf(nn, pp, kk_):
    return math.comb(nn, kk_) * pp**kk_ * (1 - pp)**(nn - kk_)
terms = []
for i in range(3):
    pr = Fr(1)
    for j in range(3):
        pr *= binom_pmf(30, ps[j], 1 if j == i else 0)
    terms.append(pr)
check("Q12(i) P(Arthur | exactly one wicket) = 3/10 exactly", terms[0] / sum(terms) == Fr(3, 10))
check("Q12(i) 24*40 + 35*40 + 35*24 = 3200 = 40*80", 24 * 40 + 35 * 40 + 35 * 24 == 3200)
mean = 30 * sum(ps)
check(f"Q12(ii) mean = 3401/1230 = {float(mean):.4f} ~ 3", mean == Fr(3401, 1230) and abs(float(mean) - 3) < 0.25)
check("Q12(ii) Poisson(3) with e^3 = 20: 1 - 16.375/20 = 0.18 ~ 1/5",
      1 + 3 + Fr(9, 2) + Fr(27, 6) + Fr(81, 24) == Fr(131, 8) and abs(1 - 16.375 / 20 - 0.2) < 0.025)
# exact distribution of the total (convolution of three binomials)
dist = {0: Fr(1)}
for pp in ps:
    new = {}
    for w0, pw in dist.items():
        for j in range(31):
            new[w0 + j] = new.get(w0 + j, 0) + pw * binom_pmf(30, pp, j)
    dist = new
pge5 = float(1 - sum(dist[j] for j in range(5)))
lam_ = float(mean)
ppo = 1 - sum(math.exp(-lam_) * lam_**j / math.factorial(j) for j in range(5))
ppo3 = 1 - sum(math.exp(-3) * 3**j / math.factorial(j) for j in range(5))
check(f"Q12 note: exact P(W>=5) = {pge5:.3f}, Po(2.77) gives {ppo:.3f}, Po(3) gives {ppo3:.3f}",
      round(pge5, 3) == 0.144 and round(ppo, 3) == 0.147 and round(ppo3, 3) == 0.185)
check("Q12 Normal alt: 1.5/sqrt(2.9) = 0.881 (awrt 0.88)", abs(1.5 / math.sqrt(2.9) - 0.88) < 0.005)

# ---------------------------------------------------------------- Q13
def choice(order):
    first = order[0]
    for v in order[1:]:
        if v < first:  # rank: smaller number = bigger ice-cream
            return v
    return order[-1]
cnt = {}
for o in permutations(range(1, 5)):
    c_ = choice(o)
    cnt[c_] = cnt.get(c_, 0) + 1
check("Q13(i) P4 = 11/24, 7/24, 4/24, 2/24", [cnt[j] for j in range(1, 5)] == [11, 7, 4, 2])
table = {"1234": 4, "1243": 3, "1324": 4, "1342": 2, "1423": 3, "1432": 2, "2134": 1, "2143": 1, "2314": 1, "2341": 1,
         "2413": 1, "2431": 1, "3124": 1, "3142": 1, "3214": 2, "3241": 2, "3412": 1, "3421": 2, "4123": 1, "4132": 1,
         "4213": 2, "4231": 2, "4312": 3, "4321": 3}
check("Q13(i) the 24-row table in the scheme is right", all(choice(tuple(int(ch) for ch in k_)) == v_ for k_, v_ in table.items()))
ok = True
for nv in range(2, 9):
    good = sum(1 for o in permutations(range(1, nv + 1)) if choice(o) == 1)
    ok = ok and Fr(good, math.factorial(nv)) == Fr(1, nv) * sum(Fr(1, r) for r in range(1, nv))
check("Q13(ii) P_n(1) = (1/n) sum_{r=1}^{n-1} 1/r, n = 2..8 by enumeration", ok)

# ---------------------------------------------------------------- Q14
xs = sp.symbols("xs", positive=True)
check("Q14 d/dx ln(ln x) = 1/(x ln x)", sp.simplify(sp.diff(sp.log(sp.log(xs)), xs) - 1 / (xs * sp.log(xs))) == 0)
lam14 = -1 / mp.log(2)
check("Q14(i) lambda = -1/ln 2 makes the density integrate to 1 on [1/4, 1/2]",
      abs(mp.quad(lambda s_: lam14 / (s_ * mp.log(s_)), [0.25, 0.5]) - 1) < 1e-20)
av14 = mp.mpf(1.7)
check("Q14(ii) lambda = 1, a > 1: integral from a to a^e is 1 (a = 1.7)",
      abs(mp.quad(lambda s_: 1 / (s_ * mp.log(s_)), [av14, av14**mp.e]) - 1) < 1e-20)
P3 = mp.quad(lambda s_: 1 / (s_ * mp.log(s_)), [mp.e**1.5, mp.e**2])
check("Q14(iii) P = ln(4/3) and the series 1/3 - 1/18 + 1/81 - 1/324 = 31/108",
      abs(P3 - mp.log(mp.mpf(4) / 3)) < 1e-20 and Fr(1, 3) - Fr(1, 18) + Fr(1, 81) - Fr(1, 324) == Fr(31, 108)
      and mp.e**mp.e > mp.e**2)
check("Q14(iv) b = e^(e/2) < e^(3/2): probability 0", mp.e**(mp.e / 2) < mp.e**1.5)
check("Q14 sketch: max of 1/(x ln x) on (0,1) is -e at x = 1/e",
      abs(1 / (mp.exp(-1) * mp.log(mp.exp(-1))) + mp.e) < 1e-20
      and sp.solve(sp.diff(xs * sp.log(xs), xs), xs) == [sp.exp(-1)])

if FAILS:
    print(f"\n{len(FAILS)} FAILED")
    sys.exit(1)
print("\nAll checks passed.")
