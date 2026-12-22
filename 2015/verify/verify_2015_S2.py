"""Independent checks of every answer in 2015-S2-MS.tex.  Exits non-zero on any failure."""
import itertools
import math
import random
import sys

import sympy as sp
from mpmath import mp, mpf, quad, pi as mpi, sin as msin, atan as matan

mp.dps = 30
RESULTS = []


def check(name, ok):
    RESULTS.append(bool(ok))
    print(("PASS " if ok else "FAIL ") + name)


def close(a, b, tol=1e-9):
    return abs(float(a) - float(b)) <= tol * max(1.0, abs(float(b)))


x, y, t, u, a, d, k, lam = sp.symbols('x y t u a d k lam', real=True)

# ---------------- Q1
check("Q1 derivative of x-ln(1+x)", sp.simplify(sp.diff(x - sp.log(1 + x), x) - (1 - 1 / (1 + x))) == 0)
check("Q1 derivative of x+ln(1-x)", sp.simplify(sp.diff(x + sp.log(1 - x), x) - (1 - 1 / (1 - x))) == 0)
check("Q1(i) telescoping and inequality", all(
    close(sum(math.log(1 + 1 / j) for j in range(1, n + 1)), math.log(n + 1))
    and sum(1 / j for j in range(1, n + 1)) > math.log(n + 1) for n in range(1, 500)))
check("Q1(ii) telescoping", all(
    close(sum(-math.log(1 - 1 / j**2) for j in range(2, n + 1)), math.log(2) + math.log(n) - math.log(n + 1))
    for n in range(2, 500)))
d2 = -math.log(1 - 0.25) - 0.25
check("Q1(ii) strict bound", math.pi**2 / 6 - 1 <= math.log(2) - d2 and d2 > 0 and math.pi**2 / 6 < 1 + math.log(2))

# ---------------- Q2: coordinates
ok = True
for al in [0.05 + 0.07 * i for i in range(11)]:          # 2*alpha acute
    xl = 1.0
    AB = (3 - 4 * math.sin(al)**2) * xl
    A, B = (0.0, 0.0), (AB, 0.0)
    C = (B[0] - xl * math.cos(2 * al), xl * math.sin(2 * al))
    ang = lambda P, Q, R: math.acos(((Q[0]-P[0])*(R[0]-P[0]) + (Q[1]-P[1])*(R[1]-P[1])) / (math.dist(P, Q) * math.dist(P, R)))
    ok &= close(ang(A, B, C), al) and close(ang(B, A, C), 2 * al) and close(math.dist(B, C), xl)
    DE = C[0] - AB / 2
    ok &= close(DE, xl / 2)
    side = lambda P: (C[0] - A[0]) * (P[1] - A[1]) - (C[1] - A[1]) * (P[0] - A[0])
    cands = [(AB / 2, C[1] + s * math.sqrt(xl**2 - (xl / 2)**2)) for s in (1, -1)]
    good = [F for F in cands if side(F) * side(B) > 0]
    ok &= len(good) == 1 and close(ang(C, A, good[0]), ang(C, A, B) / 3)
check("Q2 AB, DE=x/2, unique F and trisection", ok)


# ---------------- Q3: brute force
def T(n):
    return sum(1 for p, q, r in itertools.combinations(range(1, n + 1), 3) if p + q >= r)


TT = {n: T(n) for n in range(2, 41)}
check("Q3 T8-T7, T7-T6, T8-T6", TT[8] - TT[7] == 12 and TT[7] - TT[6] == 9 and TT[8] - TT[6] == 21 and TT[4] == 3)
check("Q3 differences", all(TT[2*m] - TT[2*m-1] == m*(m-1) and TT[2*m] - TT[2*m-2] == (m-1)*(2*m-1) for m in range(2, 21)))
check("Q3 even formula", all(6 * TT[2*m] == m*(m-1)*(4*m+1) for m in range(1, 21)))
check("Q3 odd formula", all(6 * TT[2*m-1] == m*(m-1)*(4*m-5) for m in range(2, 21))
      and all(6 * TT[2*m+1] == m*(m+1)*(4*m-1) for m in range(1, 20)))

# ---------------- Q4
g = x / (1 + x**2)
check("Q4 stationary points of x/(1+x^2)", sorted(sp.solve(sp.diff(g, x), x)) == [-1, 1] and g.subs(x, 1) == sp.Rational(1, 2))
check("Q4 stationary values of g", close(math.pi + math.atan(g.subs(x, 1)), math.pi + math.atan(0.5)))


def h(v):
    if abs(abs(v) - 1) < 1e-12:
        return math.pi / 2 if v < 0 else 3 * math.pi / 2
    base = math.atan(v / (1 - v * v))
    return base if v < -1 else base + (math.pi if v < 1 else 2 * math.pi)


grid = [-6 + i / 1000 for i in range(12001)]
check("Q4 h continuous and increasing", all(0 < h(q) - h(p) < 0.005 for p, q in zip(grid, grid[1:])))
check("Q4 tan h = x/(1-x^2) and h(0)=pi", h(0) == math.pi and all(
    close(math.tan(h(v)), v / (1 - v*v), 1e-7) for v in (-5, -2, -0.5, 0.3, 0.9, 1.5, 4)))
check("Q4 limits of h", abs(h(-1e7)) < 1e-6 and abs(h(1e7) - 2 * math.pi) < 1e-6)
hp = sp.diff(sp.atan(x / (1 - x**2)), x)
check("Q4 h' formula", sp.simplify(hp - (1 + x**2) / ((1 - x**2)**2 + x**2)) == 0)

# ---------------- Q5
n = sp.symbols('n', positive=True)
step = (n/(n+1) + 1/(2*(n+1)**2)) / (1 - n/(n+1) / (2*(n+1)**2))
check("Q5 induction step", sp.simplify(step - (n+1)/(n+2)) == 0)
S, ok = mpf(0), True
for j in range(1, 201):
    S += matan(mpf(1) / (2 * j * j))
    ok &= abs(S - matan(mpf(j) / (j + 1))) < mpf(10)**-25
check("Q5 S_n = arctan(n/(n+1)), n<=200", ok)
check("Q5(ii) quadratic factorises", sp.expand((t + 2*n**2)*(2*n**2*t - 1) - (2*n**2*t**2 + (4*n**4 - 1)*t - 2*n**2)) == 0)
check("Q5(ii) alpha_n", all(close(0.5 * math.atan2(4*m*m, 4*m**4 - 1), math.atan(1 / (2*m*m))) for m in range(1, 100)))

# ---------------- Q6
check("Q6 identity", all(close(1 / math.cos(math.pi/4 - v/2)**2, 2 / (1 + math.sin(v))) for v in (0.1, 1.0, 2.0, 3.0)))
check("Q6 antiderivative", all(close(sp.N(sp.diff(-sp.tan(sp.pi/4 - x/2), x).subs(x, v)), 1 / (1 + math.sin(v))) for v in (0.2, 1.3, 2.9)))
I1 = quad(lambda v: 1 / (1 + msin(v)), [0, mpi])
I2 = quad(lambda v: v / (1 + msin(v)), [0, mpi])
I3 = quad(lambda v: 1 / (1 + msin(v))**2, [0, mpi])
I4 = quad(lambda v: v / (1 + msin(v))**2, [0, mpi])
I5 = quad(lambda v: (2*v**3 - 3*mpi*v**2) / (1 + msin(v))**2, [0, mpi])
check("Q6 values 2 and pi", abs(I1 - 2) < 1e-20 and abs(I2 - mpi) < 1e-20)
check("Q6 values 4/3, 2pi/3", abs(I3 - mpf(4)/3) < 1e-20 and abs(I4 - 2*mpi/3) < 1e-20)
check("Q6 final -2pi^3/3", abs(I5 + 2*mpi**3/3) < 1e-20)

# ---------------- Q7
ok = True
for aa, r in [(1, 1.2), (2, 5), (3, 3.01)]:
    c = math.sqrt(r*r - aa*aa)
    ok &= all(close(math.dist((s, 0), (0, c)), r) for s in (aa, -aa))
check("Q7(i) bisecting circle", ok)
ok = True
for dd, a1, a2, r in [(3, 1, 2, 6), (5, 4, 2, 9), (2, 1.5, 1.5, 4)]:
    X = (a2**2 - a1**2) / (4*dd)
    Y2 = r*r - (a1**2 + a2**2)/2 - dd*dd - X*X
    Y = math.sqrt(Y2)
    for centre, rad in (((-dd, 0), a1), ((dd, 0), a2)):
        vx, vy = X - centre[0], Y - centre[1]
        dist = math.hypot(vx, vy)
        ok &= close(dist**2 + rad**2, r*r)        # common chord is a diameter of the small circle
        for s in (1, -1):                          # ends of that diameter lie on D
            P = (centre[0] - s*rad*vy/dist, centre[1] + s*rad*vx/dist)
            ok &= close(math.dist(P, (X, Y)), r)
check("Q7(ii) centre of D", ok)
a1, a2, r = sp.symbols('a1 a2 r')
lhs = 16*d**2*(r**2 - (a1**2 + a2**2)/2 - d**2 - ((a2**2 - a1**2)/(4*d))**2)
rhs = 16*r**2*d**2 - (4*d**2 + (a2 - a1)**2)*(4*d**2 + (a2 + a1)**2)
check("Q7 inequality is y^2>=0", sp.simplify(lhs - rhs) == 0)

# ---------------- Q8
r1, r2, r3 = sp.symbols('r1 r2 r3', positive=True)
X = [sp.Matrix(sp.symbols(f'x{i} y{i}')) for i in (1, 2, 3)]
P = (r1*X[1] - r2*X[0])/(r1 - r2)
Q = (r1*X[2] - r3*X[0])/(r1 - r3)
R = (r2*X[2] - r3*X[1])/(r2 - r3)
W = (r3 - r2)*X[0] + (r1 - r3)*X[1] + (r2 - r1)*X[2]
check("Q8 PQ formula", sp.simplify((Q - P) - r1/((r3 - r1)*(r1 - r2))*W) == sp.zeros(2, 1))
check("Q8 QR formula", sp.simplify((R - Q) - r3/((r2 - r3)*(r3 - r1))*W) == sp.zeros(2, 1))
ok = True
for c1, c2, ra, rb in [((0, 0), (10, 1), 3, 1), ((-2, 5), (4, -3), 1, 2.5)]:
    Px = (ra*c2[0] - rb*c1[0])/(ra - rb)
    Py = (ra*c2[1] - rb*c1[1])/(ra - rb)
    # a tangent line from P to circle 1 must also touch circle 2
    d1 = math.dist((Px, Py), c1)
    base = math.atan2(c1[1] - Py, c1[0] - Px)
    for s in (1, -1):
        th = base + s*math.asin(ra/d1)
        nx, ny = -math.sin(th), math.cos(th)
        ok &= close(abs(nx*(c2[0]-Px) + ny*(c2[1]-Py)), rb)
check("Q8(i) focus lies on both common tangents", ok)
rm = sp.solve(r1*r2 + r2*r3 - 2*r1*r3, r2)[0]
check("Q8(iii) midpoint condition", sp.simplify(((Q - P) - (R - Q)).subs(r2, rm)) == sp.zeros(2, 1))

# ---------------- Q9
th = math.asin(1/7)
B = (math.sin(math.radians(30) + th), -math.cos(math.radians(30) + th))     # depth and offset, a=1
C = (-math.sin(math.radians(30) - th), -math.cos(math.radians(30) - th))
check("Q9 sides equilateral", close(math.dist(B, C), 1))
check("Q9 equilibrium: centre of mass under A", abs(3*B[0] + 5*C[0]) < 1e-12)
check("Q9 BC inclined at theta", close(abs(B[1] - C[1]), 1/7))
check("Q9 depths", close(-B[1], 11/14) and close(-C[1], 13/14) and close((3*11/14 + 5*13/14)/8, 7/8))
check("Q9 v0^2 = 7ga/2", close(0.5*8*3.5, 8*2*7/8))

# ---------------- Q10
tt = sp.symbols('tt')
V, hh = sp.symbols('V h', positive=True)
L0 = sp.symbols('L0', positive=True)
l = L0 - V*tt
xx = sp.sqrt(l**2 - hh**2)
vals = {V: 1.3, hh: 2.0, L0: 7.0, tt: 1.1}
thn = math.acos(2.0/(7.0 - 1.43))
check("Q10 speed", close(-sp.diff(xx, tt).subs(vals), 1.3/math.sin(thn)))
check("Q10 acceleration", close(abs(sp.diff(xx, tt, 2).subs(vals)), 1.3**2/2/math.tan(thn)**3))
theta = sp.acos(hh/l)
check("Q10 theta-dot", close(sp.diff(theta, tt).subs(vals), -1.3/5.57/math.tan(thn)))
T_ = 1.3**2/2.0/math.tan(thn)**3/math.sin(thn)
gval = 1.3**2/(2.0*math.tan(thn)**4)
check("Q10 leaves floor when tan^4 = V^2/gh", close(T_*math.cos(thn), gval))

# ---------------- Q11
time = sp.symbols('s')
X_, TH = sp.Function('X')(time), sp.Function('TH')(time)
av, U = sp.symbols('av U', positive=True)
Ax, Ay = X_ - av*sp.cos(TH), av*sp.sin(TH)
check("Q11(i) velocity of A", sp.simplify(sp.diff(Ax, time) - (sp.diff(X_, time) + av*sp.sin(TH)*sp.diff(TH, time))) == 0
      and sp.simplify(sp.diff(Ay, time) - av*sp.cos(TH)*sp.diff(TH, time)) == 0)
ok = True
for thv in (1.4, 1.0, 0.3, 2.0, 3.0):
    for sign in (1, -1):
        s_ = math.sin(thv)
        thd = sign*math.sqrt(1/(3 - 2*s_*s_))
        xd = (1 - 2*thd*s_)/3
        ax, ay = xd + thd*s_, thd*math.cos(thv)
        ok &= close(xd + 2*ax, 1) and close(0.5*xd*xd + (ax*ax + ay*ay), 0.5)
check("Q11(ii) momentum and energy satisfied", ok)
thd = math.sqrt(1/(3 - 2*0.5))
check("Q11(iv) v=0 at pi/4 with theta-dot>0", abs(1 - 2*thd*math.sin(math.pi/4)) < 1e-12
      and abs(1 - 2*thd*math.sin(3*math.pi/4)) < 1e-12)
check("Q11(iv) v=2u/3 at pi/4 with theta-dot<0", close((1 + 2*thd*math.sin(math.pi/4))/3, 2/3))

# ---------------- Q12: exact Markov chain
SEQ = {'A': 'HHT', 'B': 'THH', 'C': 'TTH', 'D': 'HTT'}


def win(players, who, start=''):
    states = ['', 'H', 'T', 'HH', 'HT', 'TH', 'TT']
    P_ = {s: sp.Symbol('p_' + s) for s in states}
    eqs = []
    for s in states:
        rhs_ = 0
        for c in 'HT':
            w = s + c
            winner = [p for p in players if w[-3:] == SEQ[p]]
            rhs_ += sp.Rational(1, 2)*(int(winner[0] == who) if winner else P_[w[-2:]])
        eqs.append(P_[s] - rhs_)
    return sp.solve(eqs, list(P_.values()))[P_[start]]


check("Q12(i) 1/4", win('AB', 'A') == sp.Rational(1, 4))
check("Q12(ii) all 1/4", all(win('ABCD', p) == sp.Rational(1, 4) for p in 'ABCD'))
check("Q12(iii) p,q,r, TT", [win('BC', 'C', s) for s in ('HT', 'TH', 'HH', 'TT')]
      == [sp.Rational(2, 3), sp.Rational(1, 3), sp.Rational(2, 3), 1])
check("Q12(iii) C wins 2/3", win('BC', 'C') == sp.Rational(2, 3))

# ---------------- Q13
yy, ap, kp = sp.symbols('yy ap kp', positive=True)
lp = sp.symbols('lp', positive=True)
f_ = lp*sp.exp(-lp*u)
m1 = sp.integrate(u*f_, (u, 0, sp.oo))
m2 = sp.integrate(u*u*f_, (u, 0, sp.oo))
EC = kp*yy + ap*sp.exp(-lp*yy)*m1
EC2 = kp**2*yy**2 + sp.exp(-lp*yy)*(2*ap*kp*yy*m1 + ap**2*m2)
VC = ap**2/lp**2*(2*sp.exp(-lp*yy) - sp.exp(-2*lp*yy))
check("Q13 moments", sp.simplify(m1 - 1/lp) == 0 and sp.simplify(m2 - 2/lp**2) == 0)
check("Q13 variance", sp.simplify(EC2 - EC**2 - VC) == 0)
check("Q13 minimiser", sp.simplify(sp.diff(EC, yy).subs(yy, sp.log(ap/kp)/lp)) == 0)
check("Q13 a<=k: E(C) increasing for y>0, so y=0", all(1.0 - c*math.exp(-1.5*v) > 0 for c in (0.3, 0.9, 1.0) for v in (0.01, 1, 5)))
check("Q13 variance decreasing", sp.simplify(sp.diff(VC, yy) - 2*ap**2/lp*sp.exp(-lp*yy)*(sp.exp(-lp*yy) - 1)) == 0)
random.seed(1)
lv, av_, kv, yv = 1.5, 4.0, 1.0, 0.7
samples = [kv*yv + av_*max(random.expovariate(lv) - yv, 0) for _ in range(400000)]
mean = sum(samples)/len(samples)
var = sum((s - mean)**2 for s in samples)/len(samples)
check("Q13 Monte Carlo mean and variance",
      abs(mean - (kv*yv + av_/lv*math.exp(-lv*yv))) < 0.02
      and abs(var - av_**2/lv**2*(2*math.exp(-lv*yv) - math.exp(-2*lv*yv))) < 0.1)

print(f"\n{sum(RESULTS)}/{len(RESULTS)} checks passed")
sys.exit(0 if all(RESULTS) else 1)
