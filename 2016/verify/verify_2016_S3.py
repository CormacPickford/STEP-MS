"""Independent checks of every answer in 2016-S3-MS.tex.  Exits non-zero on any failure."""
import cmath
import itertools
import math
import random
import sys

import sympy as sp
from mpmath import mp, mpf, mpc, quad, nsum, sech, sinh, cosh, exp, pi as mpi, sqrt as msqrt, log as mlog, asinh, acosh, atanh, tanh

mp.dps = 30
RESULTS = []
random.seed(2016)


def check(name, ok):
    RESULTS.append(bool(ok))
    print(("PASS " if ok else "FAIL ") + name)


def close(a, b, tol=1e-9):
    return abs(complex(a) - complex(b)) <= tol * max(1.0, abs(complex(b)))


x, y, a, b, p, q, r = sp.symbols('x y a b p q r', real=True)
Z = lambda ex: sp.simplify(ex) == 0

# ---------------- Q1
I = lambda n, A, B: quad(lambda t: (t*t + 2*A*t + B)**(-n), [-mp.inf, -A, mp.inf])
closed = lambda n, A, B: mpi * sp.binomial(2*n-2, n-1).__int__() / (mpf(2)**(2*n-2) * (B - A*A)**(n - mpf(1)/2))
check("Q1 closed form, n<=6", all(close(I(n, A, B), closed(n, A, B), 1e-12) for n in range(1, 7) for A, B in [(0, 1), (mpf('1.5'), 4), (-2, mpf('4.5'))]))
check("Q1 recurrence", all(close(2*n*(4 - mpf('1.5')**2)*I(n+1, mpf('1.5'), 4), (2*n-1)*I(n, mpf('1.5'), 4), 1e-12) for n in range(1, 6)))

# ---------------- Q2
ok = True
for pv in [3, -3.5, 4, 5.2, -7, 11, 2.9]:
    a0 = 1.7
    disc = math.sqrt(pv*pv - 8)
    qv, rv = (-pv + disc)/2, (-pv - disc)/2
    pt = lambda s: (a0*s*s, 2*a0*s)
    P, Q, R = pt(pv), pt(qv), pt(rv)
    for s, S in ((qv, Q), (rv, R)):
        ok &= close(s*P[0] + P[1], a0*s**3 + 2*a0*s)                       # normal at S through P
    cross = lambda A, B, C: (B[0]-A[0])*(C[1]-A[1]) - (B[1]-A[1])*(C[0]-A[0])
    ok &= abs(cross(Q, R, (-2*a0, 0))) < 1e-7
    T = (-a0, -2*a0/pv)
    ok &= abs(cross(Q, R, T)) < 1e-7 and abs(cross((0, 0), P, T)) < 1e-7 and abs(T[1]) < a0/math.sqrt(2)
    ok &= close(qv*rv, 2) and close(qv+rv, -pv)
check("Q2 normals, fixed point, T on x=-a, distance bound", ok)

# ---------------- Q3
check("Q3(i) antiderivative", Z(sp.diff((x*x-2*x)/(x+1)*sp.exp(x), x) - (x**3-2)/(x+1)**2*sp.exp(x)))
ok = True
for dp in range(0, 5):      # deg Q = deg P + 1
    P = sum(sp.Symbol(f'p{i}')*x**i for i in range(dp+1))
    Q = x**(dp+1) + sum(sp.Symbol(f'q{i}')*x**i for i in range(dp+1))
    eqs = sp.Poly(sp.expand((Q*(P+sp.diff(P, x)) - P*sp.diff(Q, x))*(x+1) - Q**2), x).coeffs()
    sols = sp.solve(eqs, [s for s in (P.free_symbols | Q.free_symbols) if s != x], dict=True)
    for s in sols:      # any formal solution must have a common factor (or P=0, impossible)
        Ps, Qs = sp.expand(P.subs(s)), sp.expand(Q.subs(s))
        ok &= Ps != 0 and sp.degree(sp.gcd(Ps, Qs), x) > 0
    if dp <= 1:
        ok &= all(sp.degree(sp.gcd(P.subs(s), Q.subs(s)), x) > 0 for s in sols)
check("Q3(ii) no coprime solutions for deg P <= 4", ok)

# ---------------- Q4
for xv in (mpf('0.3'), mpf('-0.6'), mpf('0.9')):
    term = lambda k: xv**k / ((1+xv**k)*(1+xv**(k+1)))
    N = 25
    fin = (1/(1+xv) - 1/(1+xv**(N+1)))/(xv-1)
    check(f"Q4(i) finite and infinite sum, x={float(xv)}", close(sum(term(k) for k in range(1, N+1)), fin, 1e-20) and close(nsum(term, [1, mp.inf]), xv/(1-xv**2), 1e-18))
for yv in (mpf('0.4'), mpf(1), mpf('2.3')):
    T = lambda k: sech(k*yv)*sech((k+1)*yv)
    one = sum(T(k) for k in range(1, 400))
    two = sum(T(k) for k in range(-400, 400))
    check(f"Q4(ii) one- and two-sided sums, y={float(yv)}", close(one, 2*exp(-yv)/sinh(2*yv), 1e-20) and close(two, 2/sinh(yv), 1e-20))

# ---------------- Q5
primes = list(sp.primerange(2, 5001))
check("Q5(i) C(2m+1,m) < 4^m, m<=2000", all(math.comb(2*m+1, m) < 4**m for m in range(1, 2001)))
ok = True
for m in range(1, 2001, 1):
    prod = math.prod(sp.primerange(m+2, 2*m+2))
    ok &= math.comb(2*m+1, m) % prod == 0 and prod < 4**m
check("Q5(ii) divisibility and bound, m<=2000", ok)
prod, it, ok = 1, iter(primes), True
ps = set(primes)
for n in range(2, 5001):
    if n in ps:
        prod *= n
    ok &= prod < 4**n
check("Q5(iv) primorial < 4^n, n<=5000", ok)

# ---------------- Q6
ok = True
for B in (2.0, 1.0, 0.4, -0.4, -1.0, -2.0):
    A = 1.0
    for xv in (-1.3, 0.2, 2.0):
        lhs = A*math.sinh(xv) + B*math.cosh(xv)
        if B > A:
            rhs = math.sqrt(B*B-A*A)*math.cosh(xv + math.atanh(A/B))
        elif B == A:
            rhs = A*math.exp(xv)
        elif B > -A:
            rhs = math.sqrt(A*A-B*B)*math.sinh(xv + math.atanh(B/A))
        elif B == -A:
            rhs = -A*math.exp(-xv)
        else:
            rhs = -math.sqrt(B*B-A*A)*math.cosh(xv + math.atanh(A/B))
        ok &= close(lhs, rhs)
check("Q6 five forms", ok)
F = lambda xv, A, B: A*math.tanh(xv) + B - 1/math.cosh(xv)
def nroots(A, B):
    xs = [-25 + 50*i/20000 for i in range(20001)]
    vals = [A*math.sinh(t) + B*math.cosh(t) - 1 for t in xs]
    return sum(1 for i in range(20000) if vals[i] * vals[i+1] < 0)
ok = True
for A, B in [(1, 1.2), (0.5, 1.0), (2, 2.1)]:
    for s in (1, -1):
        xv = s*math.acosh(1/math.sqrt(B*B-A*A)) - math.atanh(A/B)
        ok &= abs(F(xv, A, B)) < 1e-12
for A, B in [(2, 1), (1.5, 0.2)]:
    ok &= abs(F(math.asinh(1/math.sqrt(A*A-B*B)) - math.atanh(B/A), A, B)) < 1e-12
check("Q6(i),(ii) intersection formulae", ok)
ok = True
for i in range(1, 16):
    A = 0.21*i
    for j in range(-20, 30):
        B = 0.173*j + 0.0101
        want = 2 if A < B < math.sqrt(A*A+1) else None
        n = nroots(A, B)
        ok &= (n == 2) if want == 2 else n < 2
check("Q6(iii) two points iff a<b<sqrt(a^2+1)", ok)
ok = True
for A in (0.3, 1.0, 2.5):
    B = math.sqrt(A*A+1)
    xv = -math.atanh(A/B)
    ok &= abs(F(xv, A, B)) < 1e-12 and abs(A/math.cosh(xv)**2 + math.tanh(xv)/math.cosh(xv)) < 1e-12 and close(A*math.tanh(xv)+B, 1/math.sqrt(A*A+1))
check("Q6(iv) tangency and y=1/sqrt(a^2+1)", ok)

# ---------------- Q7
ok = True
for n in range(2, 13):
    w = [cmath.exp(2j*math.pi*k/n) for k in range(n)]
    z = complex(0.3, -1.1)
    ok &= close(math.prod(z - wk for wk in w), z**n - 1)
    ok &= close(math.prod(abs(1 - wk) for wk in w[1:]), n)
    for rho in (0.0, 0.5, 1.0, 1.7):
        P1 = rho*cmath.exp(1j*math.pi/n)
        for P, sign in ((P1, 1), (-P1, 1 if n % 2 == 0 else -1)):
            got = math.prod(abs(P - wk) for wk in w)
            ok &= close(got, rho**n + 1 if sign == 1 else abs(rho**n - 1))
check("Q7 factorisation and distance products, n<=12", ok)

# ---------------- Q8
f = lambda t: t
g = lambda t: 2*t/(t*t+1)
h = lambda t: sp.Rational(1, 2) - t
K = lambda t: (t+1)/(t-1)
tau = lambda t: 1/(1-t)
check("Q8(i)", Z(f(x) + (1-x)*f(-x) - x*x))
check("Q8(ii)", Z(K(K(x)) - x) and Z(g(x) + x*g(K(x)) - x))
check("Q8(iii)", Z(tau(tau(tau(x))) - x) and Z(h(x) + h(tau(x)) - (1 - x - 1/(1-x))))

# ---------------- Q9
A0, L, lam, X, m = sp.symbols('a l lambda x m', positive=True)
P = sp.Matrix([0, 2*A0/sp.sqrt(3)]); Qv = sp.Matrix([-A0, -A0/sp.sqrt(3)]); Rv = sp.Matrix([A0, -A0/sp.sqrt(3)])
V = 0
for peg in (P, Qv, Rv):
    d = sp.sqrt((peg[0])**2 + (peg[1]-X)**2)
    V += lam*(d - L)**2/(2*L)
k = sp.diff(V, X, 2).subs(X, 0)
check("Q9 equilibrium at centroid", Z(sp.diff(V, X).subs(X, 0)))
ok = True
for av, lv in [(1, 0.5), (2, 1.3), (0.7, 0.8)]:
    ok &= close(sp.N(k.subs({A0: av, L: lv, lam: 1})), 3*(4*av - math.sqrt(3)*lv)/(4*lv*av))
check("Q9 effective stiffness 3 lambda(4a - sqrt3 l)/(4la)", ok)
check("Q9 RX", Z((Rv[0])**2 + (Rv[1]-X)**2 - (4*A0**2/3 + 2*A0*X/sp.sqrt(3) + X**2)))

# ---------------- Q10
ok = True
g0 = 9.8
for _ in range(2000):
    al, be, ln, u2 = random.uniform(.02, 1.4), random.uniform(.02, 1.4), random.uniform(.3, 3), random.uniform(.01, 100)
    rad = ln*math.cos(be)
    T = (u2/rad + g0*math.sin(al))/math.cos(be)              # per unit mass, bottom
    N = g0*math.cos(al) - T*math.sin(be)
    if abs(al + be - math.pi/2) > 1e-3:
        ok &= (N > 0) == (ln*g0*math.cos(al+be) > u2*math.tan(be))
    v2 = u2 - 4*g0*rad*math.sin(al)
    Ttop = (v2/rad - g0*math.sin(al))/math.cos(be)
    ok &= (Ttop > 0) == (u2 > 5*ln*g0*math.cos(be)*math.sin(al))
    full = N > 0 and Ttop > 0
    if full:
        ok &= 6*math.tan(al)*math.tan(be) < 1
check("Q10 forces at bottom and top; full circle needs 6 tan a tan b < 1", ok)
al, be = 0.2, math.atan(0.99/(6*math.tan(0.2)))
check("Q10 a suitable u exists just inside the bound", 5*math.cos(be)*math.sin(al)*math.tan(be) < math.cos(al+be))

# ---------------- Q11
m0, U, Pw = mpf(2), mpf('1.3'), mpf(7)
lam0 = Pw/(16*m0*U**3)
k1 = Pw/(16*U*U); mu = Pw/(64*U**3)
X1 = quad(lambda v: m0*v*v/(Pw - k1*v*v), [U, 2*U])
X2 = quad(lambda v: m0*v*v/(Pw - mu*v**3), [U, 2*U])
check("Q11(i)", close(lam0*X1, 2*mlog(mpf(9)/5) - 1))
check("Q11(ii)", close(lam0*X2, mpf(4)/3*mlog(mpf(9)/8)))
check("Q11(iii) identity, bounds and X1>X2", close(lam0*(X1-X2), mpf(4)/3*mlog(24) - 2*mlog(5) - 1) and 3.17 < math.log(24) < 3.18 and 1.60 < math.log(5) < 1.61 and (4/3)*3.17 - 2*1.61 - 1 > 0 and X1 > X2)

# ---------------- Q12
ok = True
for n in range(2, 61):
    N = 100*n
    s = sum(math.comb(N, k) * 4**(N-k) for k in range(16*n, 24*n+1))
    ok &= s * n >= 5**N * (n-1)
check("Q12(i) exact binomial probability >= 1-1/n, n<=60", ok)
ok = True
for n in range(1, 201):
    lhs = sum(mpf(n)**k / mp.factorial(k) for k in range(2*n+1))
    ok &= lhs >= (1 - mpf(1)/n)*exp(n)
check("Q12(ii) partial sum bound, n<=200", ok)

# ---------------- Q13
s, t = sp.symbols('sigma t', positive=True)
E4 = 2*sp.integrate(t**4*sp.exp(-t*t/(2*s*s))/(s*sp.sqrt(2*sp.pi)), (t, 0, sp.oo))
check("Q13(i) fourth moment 3 sigma^4", Z(E4 - 3*s**4))
def moments(dist, k, c=0):
    return sum(pr*(v - c)**k for v, pr in dist)
def kurt(dist):
    mu_ = moments(dist, 1)
    return moments(dist, 4, mu_)/moments(dist, 2, mu_)**2 - 3
dist = [(sp.Integer(0), sp.Rational(1, 2)), (sp.Integer(1), sp.Rational(1, 3)), (sp.Integer(5), sp.Rational(1, 6))]
base = [(v - moments(dist, 1), pr) for v, pr in dist]
ok = True
for n in range(1, 6):
    tot = {}
    for combo in itertools.product(dist, repeat=n):
        v = sum(c_[0] for c_ in combo); pr = math.prod(c_[1] for c_ in combo)
        tot[v] = tot.get(v, 0) + pr
    ok &= kurt(list(tot.items())) == kurt(dist)/n
    e4 = sum(math.prod(c_[1] for c_ in combo)*sum(c_[0] for c_ in combo)**4 for combo in itertools.product(base, repeat=n))
    ok &= e4 == n*moments(base, 4) + 6*sp.binomial(n, 2)*moments(base, 2)**2
check("Q13(ii),(iii) by exact enumeration, n<=5", ok)
check("Q13 shift invariance", kurt([(v - 17, pr) for v, pr in dist]) == kurt(dist))

print(f"\n{sum(RESULTS)}/{len(RESULTS)} checks passed")
sys.exit(0 if all(RESULTS) else 1)
