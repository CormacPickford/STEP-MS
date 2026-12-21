"""Independent checks of the answers in the 2011 STEP III mark scheme.

Run:  python3 2011/verify/verify_2011_S3.py
Each check prints PASS/FAIL; the script exits non-zero if any check fails.
"""
import math
import sys
from fractions import Fraction as Fr
from math import comb

import mpmath as mp
import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp

FAILS = []
COUNT = 0
rng = np.random.default_rng(2011)


def check(name, cond):
    global COUNT
    COUNT += 1
    print(("PASS  " if cond else "FAIL  ") + name)
    if not cond:
        FAILS.append(name)


mp.mp.dps = 40
x, t, k, c, A, B, a, b, al, be = sp.symbols("x t k c A B a b alpha beta")

# ---------------------------------------------------------------- Q1
u = k * (x + 1) * sp.exp(x)
check("Q1(i) u = k(x+1)e^x", sp.simplify(sp.diff(u, x) - (x + 2) / (x + 1) * u) == 0)
ode = lambda y: (x + 1) * sp.diff(y, x, 2) + x * sp.diff(y, x) - y
check("Q1(ii) Ax + B e^-x solves the homogeneous equation", sp.simplify(ode(A * x + B * sp.exp(-x))) == 0)
check("Q1(iii) x^2 + 1 + Ax + Be^-x solves the full equation",
      sp.simplify(ode(x**2 + 1 + A * x + B * sp.exp(-x)) - (x + 1) ** 2) == 0)

# ---------------------------------------------------------------- Q2
check("Q2(i) x^n - 2 changes sign on (1,2), n = 2..30", all(1 - 2 < 0 and 2**n - 2 > 0 for n in range(2, 31)))
check("Q2(ii) x^3 - x + 1: f(+-1) = 1, f(-2) < 0 < f(-1)", [v**3 - v + 1 for v in (1, -1, -2)] == [1, 1, -5])
check("Q2(iii) no integer root of x^n - 5x + 7 (n <= 30, |x| <= 200) and every value odd",
      all((v**n - 5 * v + 7) % 2 == 1 for n in range(2, 31) for v in range(-200, 201)))
check("Q2(iii) divisors of 7 give nonzero values",
      all(v**n - 5 * v + 7 != 0 for n in range(2, 60) for v in (1, -1, 7, -7)))

# ---------------------------------------------------------------- Q3
p_, q_ = al * be, al * be * (al + be)
rep = -be / (al - be) * (x - al) ** 3 + al / (al - be) * (x - be) ** 3
check("Q3 a(x-alpha)^3 + b(x-beta)^3 = x^3 - 3px + q", sp.simplify(sp.together(rep - (x**3 - 3 * p_ * x + q_))) == 0)
check("Q3 alpha, beta are roots of pt^2 - qt + p^2",
      all(sp.expand(p_ * r**2 - q_ * r + p_**2) == 0 for r in (al, be)))
check("Q3 2(x-2)^3 - (x-4)^3 = x^3 - 24x + 48; q^2 - 4p^3 = 256",
      sp.expand(2 * (x - 2) ** 3 - (x - 4) ** 3 - (x**3 - 24 * x + 48)) == 0 and 48**2 - 4 * 8**3 == 256)
w = mp.expj(2 * mp.pi / 3)
rts = [2 * (2 - w**j * mp.cbrt(2)) / (1 - w**j * mp.cbrt(2)) for j in range(3)]
check("Q3 the three stated roots satisfy the cubic and are distinct",
      all(abs(r**3 - 24 * r + 48) < 1e-30 for r in rts) and min(abs(rts[i] - rts[j]) for i in range(3) for j in range(i)) > 0.1)
r_ = sp.symbols("r")
check("Q3 x^3 - 3r^2x + 2r^3 = (x-r)^2(x+2r)", sp.expand((x - r_) ** 2 * (x + 2 * r_) - (x**3 - 3 * r_**2 * x + 2 * r_**3)) == 0)

# ---------------------------------------------------------------- Q4
P = rng.uniform(1.05, 6, 3000)
aa, bb = rng.uniform(0, 3, 3000), rng.uniform(0, 3, 3000)
Q = P / (P - 1)
check("Q4(ii) ab <= a^p/p + b^q/q (3000 random cases)", np.all(aa * bb <= aa**P / P + bb**Q / Q + 1e-9))
be_ = aa ** (P - 1)
check("Q4(ii) equality when b = a^(p-1)", np.allclose(aa * be_, aa**P / P + be_**Q / Q))
yv = sp.symbols("y")
check("Q4(iii) antiderivative of arcsin",
      sp.simplify(sp.diff(yv * sp.asin(yv) + sp.sqrt(1 - yv**2), yv) - sp.asin(yv)) == 0)
sa, sb = rng.uniform(0, math.pi / 2, 5000), rng.uniform(0, 1, 5000)
rhs = sb * np.arcsin(sb) + np.sqrt(1 - sb**2) - np.cos(sa)
check("Q4(iii) inequality at random points, equality at b = sin a",
      np.all(sa * sb <= rhs + 1e-12)
      and np.allclose(sa * np.sin(sa), np.sin(sa) * sa + np.sqrt(1 - np.sin(sa) ** 2) - np.cos(sa)))
tt = np.linspace(1, 50, 20000)
check("Q4(iii) arcsin(1/t) >= t - sqrt(t^2-1) on [1,50]", np.all(np.arcsin(1 / tt) >= tt - np.sqrt(tt**2 - 1) - 1e-12))

# ---------------------------------------------------------------- Q5
X, Y = sp.Function("X")(t), sp.Function("Y")(t)
half = lambda px, py: (px * sp.diff(py, t) - py * sp.diff(px, t))
lhs = half(X - a * sp.cos(t), Y - a * sp.sin(t))
want = half(X, Y) + a**2 - a * ((X + sp.diff(Y, t)) * sp.cos(t) + (Y - sp.diff(X, t)) * sp.sin(t))
check("Q5 expansion of the integrand for [A]", sp.simplify(lhs - want) == 0)
lhsB = half(X + b * sp.cos(t), Y + b * sp.sin(t))
wantB = half(X, Y) + b**2 + b * ((X + sp.diff(Y, t)) * sp.cos(t) + (Y - sp.diff(X, t)) * sp.sin(t))
check("Q5 expansion of the integrand for [B]", sp.simplify(lhsB - wantB) == 0)


def holditch(av, bv, R, m=4000):
    """Rod of length av+bv with both ends on the circle of radius R; t = angle of AB."""
    L = av + bv
    ts = np.linspace(0, 2 * math.pi, m, endpoint=False)
    h_ = math.sqrt(R**2 - (L / 2) ** 2)
    d = np.stack([np.cos(ts), np.sin(ts)])
    nrm = np.stack([-np.sin(ts), np.cos(ts)])
    Apt = h_ * nrm - (L / 2) * d
    Ppt = Apt + av * d
    Bpt = Apt + L * d

    def area(z):
        dz = np.roll(z, -1, 1) - z
        return 0.5 * np.sum(z[0] * dz[1] - z[1] * dz[0])

    px, py = Ppt
    k_ = np.fft.fftfreq(m, 1 / m)
    dx = np.fft.ifft(1j * k_ * np.fft.fft(px)).real
    dy = np.fft.ifft(1j * k_ * np.fft.fft(py)).real
    f = 0.5 * np.sum((px + dy) * np.cos(ts) + (py - dx) * np.sin(ts)) * (2 * math.pi / m)
    return abs(area(Apt)), abs(area(Bpt)), abs(area(Ppt)), f


Aa, Ab, Ap, fv = holditch(0.7, 1.9, 3.0)
check("Q5 rod in a circle: [A] = [B] = circle area", abs(Aa - 9 * math.pi) < 1e-4 and abs(Ab - 9 * math.pi) < 1e-4)
check("Q5 rod in a circle: area between = pi a b", abs(Aa - Ap - math.pi * 0.7 * 1.9) < 1e-4)
check("Q5 rod in a circle: f = pi(a-b)", abs(fv - math.pi * (0.7 - 1.9)) < 1e-4)

# ---------------------------------------------------------------- Q6
third, hlf = mp.mpf(1) / 3, mp.mpf(1) / 2
T = mp.quad(lambda s: mp.atanh(s) / s, [third, hlf])
U = mp.quad(lambda s: s / (2 * mp.sinh(s)), [mp.log(2), mp.log(3)])
V = -mp.quad(lambda s: mp.log(s) / (1 - s**2), [third, hlf])
Xv = mp.quad(lambda s: mp.log(mp.coth(s)), [mp.log(2) / 2, mp.log(3) / 2])
check("Q6 T = U", abs(T - U) < mp.mpf(10) ** -25)
check("Q6 T = V", abs(T - V) < mp.mpf(10) ** -25)
check("Q6 T = X", abs(T - Xv) < mp.mpf(10) ** -25)
check("Q6 boundary term [artanh t ln t] vanishes",
      abs(mp.atanh(hlf) * mp.log(hlf) - mp.atanh(third) * mp.log(third)) < 1e-35)
check("Q6 substitution limits t = tanh(u/2)", abs(mp.tanh(mp.log(2) / 2) - third) < 1e-35 and abs(mp.tanh(mp.log(3) / 2) - hlf) < 1e-35)

# ---------------------------------------------------------------- Q7
ok_i = ok_ii = ok_iii = True
for av in range(1, 13):
    Ak, Bk = 2 * av + 1, 2
    evens = {0: (1, 0)}
    for n in range(2, 25, 2):
        evens[n] = (Ak, Bk)
        ok_i &= Ak * Ak - av * (av + 1) * Bk * Bk == 1 and Ak > 0 and Bk > 0
        Ak, Bk = (2 * av + 1) * Ak + 2 * av * (av + 1) * Bk, 2 * Ak + (2 * av + 1) * Bk
    base = mp.sqrt(av + 1) + mp.sqrt(av)
    mp.mp.dps = 120
    base = mp.sqrt(av + 1) + mp.sqrt(av)
    for n in range(1, 25):
        if n % 2:
            Am, Bm = evens[n - 1]
            Cn, Dn = Am + av * Bm, Am + (av + 1) * Bm
            ok_ii &= (av + 1) * Cn**2 - av * Dn**2 == 1
            ok_ii &= abs(base**n - Cn * mp.sqrt(av + 1) - Dn * mp.sqrt(av)) < mp.mpf(10) ** -60
            N = av * Dn**2
        else:
            An, Bn = evens[n]
            ok_i &= abs(base**n - An - Bn * mp.sqrt(av * (av + 1))) < mp.mpf(10) ** -60
            N = av * (av + 1) * Bn**2
        ok_iii &= abs(base**n - mp.sqrt(N + 1) - mp.sqrt(N)) < mp.mpf(10) ** -60
    mp.mp.dps = 40
check("Q7(i) recurrences and A^2 - a(a+1)B^2 = 1", ok_i)
check("Q7(ii) (a+1)C^2 - aD^2 = 1", ok_ii)
check("Q7(iii) T_n = sqrt(N+1) + sqrt(N)", ok_iii)

# ---------------------------------------------------------------- Q8
wm = lambda z: (1 + 1j * z) / (1j + z)
zr = rng.uniform(-3, 3, 500) + 1j * rng.uniform(-3, 3, 500)
xr, yr = zr.real, zr.imag
den = xr**2 + (yr + 1) ** 2
check("Q8 formulae for u and v", np.allclose(wm(zr), 2 * xr / den + 1j * (xr**2 + yr**2 - 1) / den))
s = np.concatenate([np.linspace(-200, 200, 4001), [-1e8, 1e8]])
w1 = wm(s + 0j)
check("Q8(i) unit circle, approaching but never reaching i", np.allclose(abs(w1), 1) and np.min(abs(w1 - 1j)) < 1e-6 and np.all(abs(w1 - 1j) > 0))
s2 = np.linspace(-1, 1, 2001)[1:-1]
w2 = wm(s2 + 0j)
check("Q8(ii) lower semicircle", np.allclose(abs(w2), 1) and np.all(w2.imag < 0) and w2.real.min() < -0.999 and w2.real.max() > 0.999)
w3 = wm(1j * np.linspace(-0.999999, 0.999999, 2001))
check("Q8(iii) negative imaginary axis", np.allclose(w3.real, 0) and np.all(w3.imag < 0) and w3.imag.min() < -1e5 and w3.imag.max() > -1e-6)
w4 = wm(s + 1j)
check("Q8(iv) circle centre i/2 radius 1/2", np.allclose(abs(w4 - 0.5j), 0.5) and np.all(abs(w4 - 1j) > 0))

# ---------------------------------------------------------------- Q9
th = sp.symbols("theta")
V9 = 4 * sp.cos(th) + 3 * sp.sin(th)
alpha = math.atan(0.75)
check("Q9 equilibrium at tan = 3/4, V = 5mga", abs(float(sp.diff(V9, th).subs(th, alpha))) < 1e-12 and abs(float(V9.subs(th, alpha)) - 5) < 1e-12)


def rhs9(_, y):
    q, qd = y
    return [qd, (4 * math.sin(q) - 3 * math.cos(q)) / 7]  # g = a = 1


sol = solve_ivp(rhs9, [0, 30], [alpha + 1e-6, 0], rtol=1e-11, atol=1e-13,
                events=lambda _, y: 4 * math.cos(y[0]) - 4 * y[1] ** 2)
q, qd = sol.y
keep = q <= 1.3
check("Q9 energy equation along the motion", np.max(np.abs(7 * qd[keep] ** 2 + 8 * np.cos(q[keep]) + 6 * np.sin(q[keep]) - 10)) < 1e-4)
beta = float(mp.findroot(lambda v: 15 * mp.cos(v) + 6 * mp.sin(v) - 10, 1.28))
ev = sol.y_events[0][0][0]
check("Q9(i) Q leaves at 15cos + 6sin = 10 (about 73.6 deg)", abs(ev - beta) < 1e-4 and abs(math.degrees(beta) - 73.6) < 0.1)
qs = np.linspace(alpha, beta, 200)
qd2 = (10 - 8 * np.cos(qs) - 6 * np.sin(qs)) / 7
check("Q9 P still in contact up to beta (reaction positive)", np.all(3 * np.sin(qs) - 3 * qd2 > 0))
qdd = (4 * np.sin(qs) - 3 * np.cos(qs)) / 7
check("Q9(ii) tension from both particles", np.allclose(4 * np.sin(qs) - 4 * qdd, 12 / 7 * (np.sin(qs) + np.cos(qs)))
      and np.allclose(3 * np.cos(qs) + 3 * qdd, 12 / 7 * (np.sin(qs) + np.cos(qs))))

# ---------------------------------------------------------------- Q10
uv, om, av = 2.3, 1.7, 0.9


def rhs10(_, y):
    x1, x2, v1, v2 = y
    e = max(x2 - x1, 0.0)  # x2 - x1 = extension; slack string exerts no force
    acc = 0.5 * om**2 * e
    return [v1, v2, acc, -acc]


coll = lambda _, y: (y[1] - y[0]) + av
coll.terminal = True
sol = solve_ivp(rhs10, [0, 20], [0, 0, 0, uv], rtol=1e-11, atol=1e-13, max_step=0.002, events=coll, dense_output=True)
s0 = sol.sol(math.pi / om)
check("Q10 at t = pi/omega: both moved pi u / (2 omega)", np.allclose(s0[:2], math.pi * uv / (2 * om), atol=1e-5))
check("Q10 speeds u (Q) and 0 (P)", np.allclose(s0[2:], [uv, 0], atol=1e-4))
check("Q10 collision at pi/omega + a/u", abs(sol.t_events[0][0] - (math.pi / om + av / uv)) < 1e-4)

# ---------------------------------------------------------------- Q11
ok_len = ok_cpl = True
for n, th_ in [(3, 0.6), (5, 2.0), (8, 3.0)]:
    rv, bv, m, g = 1.3, 3.1, 2.0, 9.8
    depth = math.sqrt(bv**2 - 4 * rv**2 * math.sin(th_ / 2) ** 2)
    F, M = np.zeros(3), np.zeros(3)
    Ts = m * g / (n * depth / bv)
    for j in range(n):
        ph = 2 * math.pi * j / n
        top = np.array([rv * math.cos(ph), rv * math.sin(ph), 0])
        low = np.array([rv * math.cos(ph + th_), rv * math.sin(ph + th_), -depth])
        ok_len &= abs(np.linalg.norm(top - low) - bv) < 1e-12
        force = Ts * (top - low) / bv
        F += force
        M += np.cross(low - np.array([0, 0, -depth]), force)
    want = m * g * rv**2 * math.sin(th_) / depth
    ok_cpl &= np.allclose(F, [0, 0, m * g]) and abs(abs(M[2]) - want) < 1e-10 and np.allclose(M[:2], 0)
check("Q11 string length with b sin(phi) = 2a sin(theta/2)", ok_len)
check("Q11 couple balances the tensions (3D)", ok_cpl)
aS, bS, mS, gS = sp.symbols("a b m g", positive=True)
Vd = -mS * gS * sp.sqrt(bS**2 - 4 * aS**2 * sp.sin(th / 2) ** 2)
check("Q11 couple = dV/dtheta",
      sp.simplify(sp.diff(Vd, th) - mS * gS * aS**2 * sp.sin(th) / sp.sqrt(bS**2 - 4 * aS**2 * sp.sin(th / 2) ** 2)) == 0)
w2v = 4 * 9.8 * (3.1 - math.sqrt(3.1**2 - 4 * 1.3**2 * math.sin(1.0) ** 2)) / 1.3**2
check("Q11 energy: (1/4) m a^2 w^2 = m g (b - depth)",
      abs(0.25 * 1.3**2 * w2v - 9.8 * (3.1 - math.sqrt(3.1**2 - 4 * 1.3**2 * math.sin(1.0) ** 2))) < 1e-10)

# ---------------------------------------------------------------- Q12
G = sp.Function("G")
pn = [sp.Rational(1, 6), sp.Rational(1, 3), sp.Rational(1, 2)]
px = [sp.Rational(1, 4), sp.Rational(1, 4), sp.Rational(1, 2)]
Gp = sum(p * t ** (i + 1) for i, p in enumerate(pn))
Hp = sum(p * t**i for i, p in enumerate(px))


def mv(F):
    m_ = sp.diff(F, t).subs(t, 1)
    return m_, sp.diff(F, t, 2).subs(t, 1) + m_ - m_**2


(EN, VN), (EX, VX), (EY, VY) = mv(Gp), mv(Hp), mv(sp.expand(Gp.subs(t, Hp)))
check("Q12 mean and variance identities on a test case", EY == EN * EX and VY == VN * EX**2 + EN * VX)
GY = (1 + t) / (3 - t)
ser = sp.series(GY, t, 0, 9).removeO()
check("Q12 pgf coefficients 1/3, 4/3^(r+1)",
      ser.coeff(t, 0) == sp.Rational(1, 3) and all(ser.coeff(t, r) == sp.Rational(4, 3 ** (r + 1)) for r in range(1, 9)))
check("Q12 E Y = 1, Var Y = 1", mv(GY) == (1, 1))
direct = [sum(2.0**-n * comb(n, r) * 2.0**-n for n in range(max(r, 1), 200)) for r in range(6)]
check("Q12 direct summation over N", np.allclose(direct, [1 / 3] + [4 / 3 ** (r + 1) for r in range(1, 6)]))
Ns = rng.geometric(0.5, 400000)
Ys = rng.binomial(Ns, 0.5)
check("Q12 simulation", abs(Ys.mean() - 1) < 0.01 and abs(Ys.var() - 1) < 0.02 and abs((Ys == 0).mean() - 1 / 3) < 0.005)


# ---------------------------------------------------------------- Q13
def modes(pmf):
    top = max(pmf)
    return [r for r, v in enumerate(pmf) if v == top]


ok1 = ok2 = True
for n in range(1, 31):
    for bv in range(0, n + 1):
        for kv in range(1, 16):
            p = Fr(bv, n)
            md = modes([comb(kv, r) * p**r * (1 - p) ** (kv - r) for r in range(kv + 1)])
            m_ = (kv + 1) * bv // n
            tie = (kv + 1) * bv % n == 0 and 0 < bv < n
            if 0 < bv < n:
                ok1 &= md == ([m_ - 1, m_] if tie else [m_])
            else:
                ok1 &= md == [0 if bv == 0 else kv]
            if kv <= bv:
                md2 = modes([comb(bv, r) * comb(n - bv, kv - r) for r in range(kv + 1)])
                m2 = (kv + 1) * (bv + 1) // (n + 2)
                tie2 = (kv + 1) * (bv + 1) % (n + 2) == 0
                ok2 &= md2 == ([m2 - 1, m2] if tie2 else [m2])
check("Q13(i) mode and tie condition (all n <= 30)", ok1)
check("Q13(ii) mode and tie condition (all n <= 30)", ok2)

print(f"\n{COUNT} checks, {len(FAILS)} failures")
sys.exit(1 if FAILS else 0)
