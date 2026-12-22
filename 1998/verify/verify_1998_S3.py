"""Independent checks of every numerical/algebraic answer in the 1998 STEP III mark scheme.

Run:  python3 1998/verify/verify_1998_S3.py
Each check prints PASS/FAIL; the script exits non-zero if any check fails.
"""
import itertools
import math
import sys
from fractions import Fraction as Fr

import mpmath as mp
import numpy as np
import sympy as sp
from scipy import integrate, linalg
from scipy.spatial import ConvexHull

FAILS = []
rng = np.random.default_rng(1998)


def check(name, cond):
    print(("PASS  " if cond else "FAIL  ") + name)
    if not cond:
        FAILS.append(name)


mp.mp.dps = 30
x, t, th, s = sp.symbols("x t theta s", real=True)
a, b, c, d = sp.symbols("a b c d", real=True)

# ---------------------------------------------------------------- Q1
f = sp.sin(x)**2 + 2 * sp.cos(x) + 1
fn = sp.lambdify(x, f, "numpy")
xs = np.linspace(0, 2 * np.pi, 200001)
check("Q1 f' = 2 sin x (cos x - 1)", sp.simplify(sp.diff(f, x) - 2 * sp.sin(x) * (sp.cos(x) - 1)) == 0)
check("Q1 stationary values f(0)=f(2pi)=3, f(pi)=-1", [f.subs(x, v) for v in (0, sp.pi, 2 * sp.pi)] == [3, -1, 3])
check("Q1 range [-1,3], two zeros where cos x = 1-sqrt3",
      np.isclose(fn(xs).max(), 3) and np.isclose(fn(xs).min(), -1) and int(np.sum(np.diff(np.sign(fn(xs))) != 0)) == 2
      and sp.simplify((3 - (sp.cos(x) - 1)**2) - f) == 0)
g = (a * f + b) / (c * f + d)
check("Q1 g' = (ad-bc) f'/(cf+d)^2", sp.simplify(sp.diff(g, x) - (a * d - b * c) * sp.diff(f, x) / (c * f + d)**2) == 0)
check("Q1 g(0) = (3a+b)/(3c+d), g(pi) = (b-a)/(d-c)",
      sp.simplify(g.subs(x, 0) - (3 * a + b) / (3 * c + d)) == 0 and sp.simplify(g.subs(x, sp.pi) - (b - a) / (d - c)) == 0)
check("Q1 denominator stays away from 0 when d/c < -3 or d/c > 1",
      all(np.abs(fn(xs) + r).min() > 0.09 for r in (-3.1, -5, -40, 1.1, 2, 25)))

# ---------------------------------------------------------------- Q2
I = lambda p, q: mp.quad(lambda u: u**p * (1 - u)**q, [0, 1])
pts = [(mp.mpf("0.5"), mp.mpf("2.3")), (mp.mpf("1.7"), mp.mpf("1.2")), (3, mp.mpf("4.5"))]
check("Q2 I(a,b) = I(b,a)", all(abs(I(p, q) - I(q, p)) < 1e-12 for p, q in pts))
check("Q2 I(a,b) = I(a+1,b) + I(a,b+1)", all(abs(I(p, q) - I(p + 1, q) - I(p, q + 1)) < 1e-12 for p, q in pts))
check("Q2 (a+1)I(a,b) = b I(a+1,b-1)", all(abs((p + 1) * I(p, q) - q * I(p + 1, q - 1)) < 1e-9 for p, q in pts))
u = sp.symbols("u")
check("Q2 I(a,b) = a! b!/(a+b+1)!, 1<=a,b<=8",
      all(sp.integrate(sp.expand(u**p * (1 - u)**q), (u, 0, 1)) == sp.Rational(math.factorial(p) * math.factorial(q), math.factorial(p + q + 1))
          for p in range(1, 9) for q in range(1, 9)))

# ---------------------------------------------------------------- Q3
ok = True
for cc, dd, v0 in ((Fr(1, 20), Fr(3), Fr(100)), (Fr(2, 7), Fr(5, 3), Fr(1, 2))):
    v = v0
    for N in range(1, 30):
        v = (1 + cc) * v - dd
        ok = ok and v == (v0 - dd / cc) * (1 + cc)**N + dd / cc
check("Q3 closed form satisfies the recurrence", ok)
cs, ds, V0 = sp.symbols("c d V0")
check("Q3 limit c->0 is V0 - N d (N = 0..12)",
      all(sp.limit((V0 - ds / cs) * (1 + cs)**N + ds / cs, cs, 0) == V0 - N * ds for N in range(13)))

# ---------------------------------------------------------------- Q4
check("Q4 r=cos(theta) lies on (x-1/2)^2+y^2=1/4",
      sp.simplify((sp.cos(th)**2 - sp.Rational(1, 2))**2 + (sp.cos(th) * sp.sin(th))**2 - sp.Rational(1, 4)) == 0)
ok_loop, ok_signed, ok_pos, ok_count = True, True, True, True
for m in range(1, 7):
    loop = integrate.quad(lambda w: 0.5 * math.cos(2 * m * w)**2, -math.pi / (4 * m), math.pi / (4 * m))[0]
    ok_loop &= math.isclose(loop, math.pi / (8 * m))
    w = np.linspace(0, 2 * np.pi, 400001)
    r = np.cos(2 * m * w)
    ok_signed &= math.isclose(integrate.trapezoid(0.5 * r**2, w) / 1, 4 * m * loop, rel_tol=1e-6) and math.isclose(4 * m * loop, math.pi / 2)
    ok_pos &= math.isclose(integrate.trapezoid(0.5 * np.maximum(r, 0)**2, w), math.pi / 4, rel_tol=1e-6)
    # loops = distinct tip directions
    tips = set()
    for j in range(4 * m + 1):
        ang = j * math.pi / (2 * m)
        val = math.cos(2 * m * ang)
        tips.add(round((ang + (math.pi if val < 0 else 0)) % (2 * math.pi), 8) % round(2 * math.pi, 8))
    ok_count &= len(tips) == 4 * m
check("Q4 one loop of r=cos 2n theta has area pi/(8n)", ok_loop)
check("Q4 total area pi/2 for n=1..6 (negative r plotted)", ok_signed)
check("Q4 total area pi/4 for n=1..6 (r >= 0 convention)", ok_pos)
check("Q4 4n loops", ok_count)
tips3 = {round((j * math.pi / 3 + (math.pi if math.cos(j * math.pi) < 0 else 0)) % (2 * math.pi), 8) for j in range(6)}
check("Q4 r=cos 3 theta has 3 loops", len(tips3) == 3)

# ---------------------------------------------------------------- Q5
M = np.array([[0.0, -1], [1, 0]]); N = np.array([[0.0, 1], [0, 0]])
check("Q5 M^2=-I, N^2=0", np.allclose(M @ M, -np.eye(2)) and np.allclose(N @ N, 0))
check("Q5 exp(theta M) is a rotation; exp(sN) = I+sN",
      all(np.allclose(linalg.expm(w * M), [[math.cos(w), -math.sin(w)], [math.sin(w), math.cos(w)]]) and
          np.allclose(linalg.expm(w * N), np.eye(2) + w * N) for w in (-2.1, 0.3, 1.7, 4.0)))
S_, R_ = sp.Matrix([[1, s], [0, 1]]), sp.Matrix([[sp.cos(th), -sp.sin(th)], [sp.sin(th), sp.cos(th)]])
diff = (S_ * R_ - R_ * S_).expand()
check("Q5 commutator = s sin(theta) diag(1,-1)", diff == sp.Matrix([[s * sp.sin(th), 0], [0, -s * sp.sin(th)]]))

# ---------------------------------------------------------------- Q6
tet = np.array([(0, 0, 0), (1, 1, 0), (1, 0, 1), (0, 1, 1)], float)
edges = [np.linalg.norm(p - q) for p, q in itertools.combinations(tet, 2)]
check("Q6 alternate vertices: six edges sqrt2, volume 1/3",
      np.allclose(edges, math.sqrt(2)) and math.isclose(abs(np.linalg.det(tet[1:] - tet[0])) / 6, 1 / 3))
check("Q6 unit tetrahedron volume sqrt2/12", math.isclose((1 / 3) / math.sqrt(2)**3, math.sqrt(2) / 12))
octa = np.array([(1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1)]) / math.sqrt(2)
check("Q6 unit octahedron volume sqrt2/3", math.isclose(ConvexHull(octa).volume, math.sqrt(2) / 3))
faces = np.array([(0.5, 0.5, 0), (0.5, 0.5, 1), (0.5, 0, 0.5), (0.5, 1, 0.5), (0, 0.5, 0.5), (1, 0.5, 0.5)])
dist = sorted(np.linalg.norm(p - q) for p, q in itertools.combinations(faces, 2))
check("Q6 face centres: 12 edges 1/sqrt2, volume 1/6 = half of 1/3",
      np.allclose(dist[:12], 1 / math.sqrt(2)) and np.allclose(dist[12:], 1) and math.isclose(ConvexHull(faces).volume, 1 / 6))

# ---------------------------------------------------------------- Q7
F = lambda v: mp.e**v * (v - 3) + 3
check("Q7 m = 3", F(1) < 0 and F(2) < 0 and F(3) > 0)
T = sp.symbols("T", positive=True); y = sp.symbols("y", positive=True)
bx = y**3 / (sp.exp(y / T) - 1)
fy = sp.exp(y / T) * (y / T - 3) + 3
check("Q7 b'(x) = -x^2 f(x/T)/(e^{x/T}-1)^2", sp.simplify(sp.diff(bx, y) + y**2 * fy / (sp.exp(y / T) - 1)**2) == 0)
root = mp.findroot(F, 2.8)
check("Q7 single turning point, at x ~ 2.821 T",
      abs(root - mp.mpf("2.8214393721")) < 1e-8 and sum(1 for k in range(1, 2000) if F(k / 100.0) * F((k + 1) / 100.0) < 0) == 1)
Kint = mp.quad(lambda v: v**3 / mp.expm1(v), [0, 3, 10, mp.inf])
check("Q7 K = pi^4/15 = 6.49", abs(Kint - mp.pi**4 / 15) < 1e-20)
two = 2 * mp.quad(lambda v: v**3 / mp.expm1(v), [0, 3])
check("Q7 2*int_0^3 = 5.1 (so B ~ 2 int is rough)", 5.0 < two < 5.2)
vals = [0] + [k**3 / mp.expm1(k) for k in (1, 2, 3)]
trap = 2 * (vals[1] + vals[2] + vals[3] / 2)
tri = 2 * mp.mpf("0.5") * 3 * (27 / (mp.mpf("2.7")**3 - 1))
check("Q7 estimates: triangle ~4.3, trapezium ~5.1", 4 <= tri <= 4.5 and 5 <= trap <= 5.2)

# ---------------------------------------------------------------- Q8
ok1 = ok2 = ok3 = True
for _ in range(300):
    m = rng.normal(size=3); m /= np.linalg.norm(m)
    bv = rng.normal(size=3)
    q = bv @ bv - (bv @ m)**2
    A = math.sqrt(q)
    p = bv - (bv @ m) * m
    ok1 &= math.isclose(p @ p, q) and abs(m @ p) < 1e-10
    ok1 &= np.ptp(np.roots([1, 2 * (bv @ m), bv @ bv - (A * 1.2)**2])) != 0 and np.isreal(np.roots([1, 2 * (bv @ m), bv @ bv - (A * 1.2)**2])).all()
    n = rng.normal(size=3); n /= np.linalg.norm(n); dv = rng.normal(size=3); rad = rng.uniform(0.1, 2)
    for l in (dv @ n + rad, dv @ n - rad):
        touch = dv + (l - dv @ n) * n
        ok2 &= math.isclose(np.linalg.norm(touch - dv), rad) and math.isclose(touch @ n, l, abs_tol=1e-12)
    d_ = rng.normal(size=3); d_ *= rad * math.sqrt(2) / np.linalg.norm(d_)
    w = np.cross(d_, rng.normal(size=3)); w /= np.linalg.norm(w)
    r = d_ / 2 + rad / math.sqrt(2) * w
    ok3 &= math.isclose(r @ r, rad**2) and math.isclose((r - d_) @ (r - d_), rad**2) and abs(r @ (r - d_)) < 1e-10
check("Q8(i) one-point case: p = b-(b.m)m, m.p = 0; two roots when a^2 larger", ok1)
check("Q8(ii) both planes l = d.n +/- a touch the sphere", ok2)
check("Q8(iii) d.d = 2a^2 gives perpendicular radii", ok3)

# ---------------------------------------------------------------- Q9
Y, A_, H, rho = sp.symbols("y a h rho", positive=True)
r = A_ * Y / H
m = sp.integrate(sp.pi * rho * r**2, (Y, 0, H))
Iax = sp.integrate(sp.pi * rho * r**4 / 2, (Y, 0, H))
Ip = sp.integrate(sp.pi * rho * r**4 / 4 + Y**2 * sp.pi * rho * r**2, (Y, 0, H))
check("Q9 I_axis = 3ma^2/10", sp.simplify(Iax - 3 * m * A_**2 / 10) == 0)
check("Q9 I_apex = 3ma^2/20 + 3mh^2/5", sp.simplify(Ip - m * (3 * A_**2 / 20 + 3 * H**2 / 5)) == 0)
G = sp.symbols("g", positive=True)
check("Q9 4I/(3mgh) = (4h^2+a^2)/(5gh)", sp.simplify(4 * Ip / (3 * m * G * H) - (4 * H**2 + A_**2) / (5 * G * H)) == 0)

# ---------------------------------------------------------------- Q10
ok1 = ok2 = True
for _ in range(300):
    v1, v2 = rng.normal(size=2), rng.normal(size=2)
    n = rng.normal(size=2); n /= np.linalg.norm(n)
    imp = ((v1 - v2) @ n) * n
    w1, w2 = v1 - imp, v2 + imp
    ok1 &= math.isclose(w1 @ w1 + w2 @ w2, v1 @ v1 + v2 @ v2) and math.isclose(np.linalg.norm(w1 - w2), np.linalg.norm(v1 - v2))
    V = 2.0; e = rng.uniform(0, 1)
    V0 = np.array([V, 0]); J = (1 + e) / 2 * (V0 @ n) * n
    u2, u1 = V0 - J, J                       # moving ball, struck ball
    k = 1 - (u1 @ u1 + u2 @ u2) / V**2
    v = np.linalg.norm(u2); co = u2[0] / v
    ok2 &= abs(v * v - V * co * v + 0.5 * k * V * V) < 1e-9 and k <= co**2 / 2 + 1e-12
check("Q10 elastic: relative speed conserved", ok1)
check("Q10 inelastic: v^2 - V v cos(theta) + kV^2/2 = 0 and k <= cos^2/2", ok2)

# ---------------------------------------------------------------- Q11
def period_int(gam):
    S_ = mp.sin(gam / 2)
    return 4 * mp.quad(lambda p: 1 / mp.sqrt(1 - S_**2 * mp.sin(p)**2), [0, mp.pi / 2])


def period_ode(gam, gl=1.0):
    ev = lambda _t, z: z[0]
    ev.terminal, ev.direction = True, -1
    sol = integrate.solve_ivp(lambda _t, z: [z[1], -gl * math.sin(z[0])], (0, 40), [gam, 0.0], events=ev, rtol=1e-12, atol=1e-14)
    return 4 * sol.t_events[0][0]


check("Q11 cos th - cos g = 2(sin^2(g/2) - sin^2(th/2))",
      sp.simplify(sp.expand_trig(sp.cos(th) - sp.cos(s) - 2 * (sp.sin(s / 2)**2 - sp.sin(th / 2)**2)).rewrite(sp.exp)) == 0)
check("Q11 integral for P matches the equation of motion", all(abs(float(period_int(gv)) - period_ode(gv)) < 1e-8 for gv in (0.3, 1.2, 2.5)))
err = [float(period_int(gv) - 2 * mp.pi * (1 + gv**2 / mp.mpf(16))) / float(gv)**4 for gv in (mp.mpf("0.2"), mp.mpf("0.1"))]
check("Q11 error of 2pi(1+g^2/16) is O(g^4): next term 2pi*11 g^4/3072", abs(err[1] - float(2 * mp.pi * 11 / 3072)) < 1e-4)

# ---------------------------------------------------------------- Q12
edges6 = list(itertools.combinations(range(4), 2))


def connected(open_):
    seen = {0}
    for _ in range(4):
        for i, j in open_:
            if i in seen or j in seen:
                seen |= {i, j}
    return len(seen) == 4


def P_exact(p):
    tot = Fr(0)
    for mask in itertools.product([0, 1], repeat=6):
        op = [e for e, m_ in zip(edges6, mask) if m_]
        if connected(op):
            tot += (1 - p)**len(op) * p**(6 - len(op))
    return tot


pts = [Fr(k, 11) for k in range(12)]
check("Q12 P = 1 - p^3(6p^3-12p^2+3p+4) (all 64 patterns)", all(P_exact(p) == 1 - p**3 * (6 * p**3 - 12 * p**2 + 3 * p + 4) for p in pts))
check("Q12 printed p^2 formula is wrong: 46/81 vs 208/243 at p=1/3",
      1 - Fr(1, 9) * (6 * Fr(1, 27) - 12 * Fr(1, 9) + 1 + 4) == Fr(46, 81) and P_exact(Fr(1, 3)) == Fr(208, 243))
cnt = [sum(1 for blk in itertools.combinations(edges6, j) if not connected([e for e in edges6 if e not in blk])) for j in range(7)]
check("Q12 disconnecting patterns by number blocked: 0,0,0,4,15,6,1", cnt == [0, 0, 0, 4, 15, 6, 1])

# ---------------------------------------------------------------- Q13
def mles(k, p):
    hi = int(3 * k / p) + 10
    vals = {n: math.comb(n, k) * p**k * (1 - p)**(n - k) for n in range(k, hi)}
    best = max(vals.values())
    return [n for n, v in vals.items() if v == best]


check("Q13 one head, fair: MLEs 1 and 2", mles(1, Fr(1, 2)) == [1, 2])
check("Q13 fair coin: MLEs 2k-1, 2k", all(mles(k, Fr(1, 2)) == [2 * k - 1, 2 * k] for k in range(1, 30)))
ok = True
for p in (Fr(1, 3), Fr(2, 3), Fr(3, 7), Fr(1, 5), Fr(9, 10)):
    for k in range(1, 25):
        q = Fr(k) / p
        ok &= mles(k, p) == ([int(q) - 1, int(q)] if q.denominator == 1 else [math.floor(q)])
check("Q13 biased coin: floor(k/p), or k/p-1 and k/p", ok)

# ---------------------------------------------------------------- Q14
Ns, z = sp.symbols("N z", positive=True)
ok = True
for n in range(1, 9):
    EM = sp.integrate(z * n * z**(n - 1) / Ns**n, (z, 0, Ns))
    EM2 = sp.integrate(z**2 * n * z**(n - 1) / Ns**n, (z, 0, Ns))
    ok &= sp.simplify(sp.Rational(n + 1, n) * EM - Ns) == 0
    ok &= sp.simplify(sp.Rational(n + 1, n)**2 * EM2 - Ns**2 - Ns**2 / (n * (n + 2))) == 0
check("Q14 E(Z1)=N, Var(Z1)=N^2/(n(n+2))", ok)
vx = sp.integrate(z**2 / Ns, (z, 0, Ns)) - Ns**2 / 4
check("Q14 Var(X) = N^2/12, not 2N^2/(3n)", sp.simplify(vx - Ns**2 / 12) == 0)
X = rng.uniform(0, 1, size=(10**6, 5))
Z1, Z2 = 1.2 * X.max(axis=1), 2 * X.mean(axis=1)
check("Q14 simulation n=5: means 1, Var Z1 = 1/35, Var Z2 = 1/15",
      abs(Z1.mean() - 1) < 2e-3 and abs(Z2.mean() - 1) < 2e-3 and abs(Z1.var() - 1 / 35) < 3e-4 and abs(Z2.var() - 1 / 15) < 5e-4)

print(f"\n{len(FAILS)} failed")
sys.exit(1 if FAILS else 0)
