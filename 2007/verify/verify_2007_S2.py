"""Independent checks of every numerical/algebraic answer in the 2007 STEP II mark scheme.

Run:  python3 2007/verify/verify_2007_S2.py
Each check prints PASS/FAIL; the script exits non-zero if any check fails.
"""
import math
import sys
from fractions import Fraction as Fr

import numpy as np
import sympy as sp
from scipy import integrate, optimize

FAILS = []
rng = np.random.default_rng(2007)


def check(name, cond):
    print(("PASS  " if cond else "FAIL  ") + name)
    if not cond:
        FAILS.append(name)


x, t, k = sp.symbols("x t k", real=True)
r3 = sp.sqrt(3)

# ---------------------------------------------------------------- Q1
ser = sp.series(sp.sqrt(1 + k / 100), k, 0, 4).removeO()
check("Q1 (1+k/100)^(1/2) = 1 + k/200 - k²/80000 + k³/16000000 + ...",
      sp.expand(ser - (1 + k / 200 - k**2 / 80000 + k**3 / 16000000)) == 0)
cub = lambda kk: Fr(1) + Fr(kk, 200) - Fr(kk**2, 80000) + Fr(kk**3, 16000000)
check("Q1(a) 1.08 = 3·36/100 so sqrt(1.08) = (6/10)√3; k=8 cubic = 1.039232",
      Fr(108, 100) == Fr(3 * 36, 100) and cub(8) == Fr(1039232, 1000000))
a3 = cub(8) * Fr(10, 6)
check("Q1(a) √3 ≈ 1.039232×10/6 = 1.732053..., i.e. 1.73205 (5 d.p.; true √3 = 1.7320508 also rounds to it)",
      round(float(a3), 5) == 1.73205 and round(math.sqrt(3), 5) == 1.73205)
check("Q1(b) k=-4: 0.96 = 6·16/100 so sqrt = (4/10)√6; cubic = 0.979796",
      Fr(96, 100) == Fr(6 * 16, 100) and cub(-4) == Fr(979796, 1000000))
a6 = cub(-4) * Fr(10, 4)
check("Q1(b) √6 ≈ 2.44949 (5 d.p.), agreeing with the true value 2.4494897",
      round(float(a6), 5) == 2.44949 and round(math.sqrt(6), 5) == 2.44949)
c50 = cub(50)
check("Q1(b) k=50: 1.5 = 6/4 so sqrt = √6/2; cubic 1.2265625 gives √6 ≈ 2.453125 (poor, A0)",
      c50 == Fr(12265625, 10000000) and 2 * c50 == Fr(2453125, 1000000))
check("Q1 integers |k| < 100 with 100+k = 6×square: -94, -76, -46, -4, 50; k = -4 has the smallest |k|, hence the best accuracy",
      [kk for kk in range(-99, 100) if (100 + kk) % 6 == 0 and sp.sqrt((100 + kk) // 6).is_integer] == [-94, -76, -46, -4, 50])
ser3 = sp.series((1 + k / 1000) ** sp.Rational(1, 3), k, 0, 2).removeO()
check("Q1(ii) (1+k/1000)^(1/3) ≈ 1 + k/3000", sp.expand(ser3 - (1 + k / 3000)) == 0)
check("Q1(ii) k=29: 1.029 = 3·343/1000, so cube root = (7/10)·3^(1/3); (1+29/3000)×10/7 = 3029/2100",
      Fr(1029, 1000) == Fr(3 * 343, 1000) and (1 + Fr(29, 3000)) * Fr(10, 7) == Fr(3029, 2100))
check("Q1(ii) 3029/2100 = 1.442381 vs 3^(1/3) = 1.442250 (good to 1e-4)", abs(3029 / 2100 - 3 ** (1 / 3)) < 2e-4)

# ---------------------------------------------------------------- Q2
p, q, a = sp.symbols("p q a", positive=True)
b2, c2 = 3 * (p + q), 6 * p * q
y2 = 2 * x**3 - b2 * x**2 + c2 * x
check("Q2(i) b = 3(p+q), c = 6pq gives y' = 6(x-p)(x-q)", sp.expand(sp.diff(y2, x) - 6 * (x - p) * (x - q)) == 0)
m_, n_ = y2.subs(x, p), y2.subs(x, q)
check("Q2(iii) m = (3q-p)p², n = (3p-q)q², m-n = (q-p)³",
      sp.expand(m_ - (3 * q - p) * p**2) == 0 and sp.expand(n_ - (3 * p - q) * q**2) == 0 and sp.expand(m_ - n_ - (q - p) ** 3) == 0)
area = sp.integrate(y2 - n_, (x, p, q))
check("Q2(iv) area of R = ∫_p^q (y - n) dx = ½(q-p)⁴", sp.factor(area - (q - p) ** 4 / 2) == 0)
xi = (p + q) / 2
yi = y2.subs(x, xi)
check("Q2(ii) point of inflection at x = (p+q)/2 with y = (m+n)/2; curve symmetric under rotation by π about it",
      sp.simplify(sp.diff(y2, x, 2).subs(x, xi)) == 0 and sp.simplify(yi - (m_ + n_) / 2) == 0
      and sp.expand(y2.subs(x, 2 * xi - x) - (2 * yi - y2)) == 0)
check("Q2(iv) short method: ½(q-p)(m-n) = ½(q-p)⁴", sp.expand((q - p) * (m_ - n_) / 2 - (q - p) ** 4 / 2) == 0)
aL = (3 * p - q) / 2
check("Q2 left-hand R: y = n again at x = (3p-q)/2 (double root at q)",
      sp.expand(y2 - n_ - 2 * (x - q) ** 2 * (x - aL)) == 0)
areaL = sp.integrate(y2 - n_, (x, aL, p))
check("Q2 left-hand R has area 11/32 (q-p)⁴", sp.factor(areaL - sp.Rational(11, 32) * (q - p) ** 4) == 0)
check("Q2 the conditions p > 0, n > 0 mean q < 3p, so both stationary points lie in the first quadrant (e.g. p=1, q=2)",
      m_.subs({p: 1, q: 2}) > 0 and n_.subs({p: 1, q: 2}) > 0)

# ---------------------------------------------------------------- Q3
aa = sp.symbols("aa", positive=True)
check("Q3 d/dx[(1/a) arctan(x/a)] = 1/(a²+x²)", sp.simplify(sp.diff(sp.atan(x / aa) / aa, x) - 1 / (aa**2 + x**2)) == 0)
I = integrate.quad(lambda u: math.cos(u) / (1 + math.sin(u) ** 2), 0, math.pi / 2)[0]
check("Q3(i)(a) I = π/4", abs(I - math.pi / 4) < 1e-12)
J = integrate.quad(lambda u: (1 - u**2) / (1 + 6 * u**2 + u**4), 0, 1)[0]
check("Q3(i)(b) ∫_0^1 (1-t²)/(1+6t²+t⁴) dt = I/2 = π/8", abs(J - math.pi / 8) < 1e-12)
cx = (1 - t**2) / (1 + t**2)
sx = 2 * t / (1 + t**2)
check("Q3(i)(b) with t = tan(x/2): cos x/(1+sin²x)·dx/dt = 2(1-t²)/(1+6t²+t⁴)",
      sp.simplify(cx / (1 + sx**2) * 2 / (1 + t**2) - 2 * (1 - t**2) / (1 + 6 * t**2 + t**4)) == 0)
check("Q3(ii) (1+t²)² + 3(2t)² = 1+14t²+t⁴, so the integrand is ½·cos x/(1+3sin²x) dx",
      sp.expand((1 + t**2) ** 2 + 3 * (2 * t) ** 2 - (1 + 14 * t**2 + t**4)) == 0
      and sp.simplify(cx / (1 + 3 * sx**2) * 2 / (1 + t**2) / 2 - (1 - t**2) / (1 + 14 * t**2 + t**4)) == 0)
K = integrate.quad(lambda u: (1 - u**2) / (1 + 14 * u**2 + u**4), 0, 1)[0]
check("Q3(ii) ∫_0^1 (1-t²)/(1+14t²+t⁴) dt = π/(6√3) = 0.302300", abs(K - math.pi / (6 * math.sqrt(3))) < 1e-12)

# ---------------------------------------------------------------- Q4
A, B, al, be, ga = sp.symbols("A B alpha beta gamma", real=True)
lhs = al * sp.sin(A - B) + be * sp.cos(A + B) - ga * sp.sin(A + B)
mm, nn = -(ga + al) / be, (al - ga) / be
expr = sp.expand(sp.expand_trig(lhs) / (sp.cos(A) * sp.cos(B)))
tA, tB = sp.symbols("tA tB")
expr_t = sp.expand(sp.simplify(expr.subs({sp.sin(A): tA * sp.cos(A), sp.sin(B): tB * sp.cos(B)})))
target = -be * (tA * tB) + (al - ga) * tA - (al + ga) * tB + be
check("Q4 dividing by cosA cosB: α(tA-tB) + β(1-tA tB) - γ(tA+tB)", sp.simplify(expr_t - target) == 0)
diff_ = sp.expand(target + be * (tA - mm) * (tB - nn))
check("Q4 target + β(tA-m)(tB-n) = β(1 - (α²-γ²)/β²): zero iff α² = β² + γ²",
      sp.simplify(diff_ - be * (1 - (al**2 - ga**2) / be**2)) == 0)
check("Q4 (i)-(iii) values α=2, β=√3, γ=1 satisfy α² = β² + γ²; m = -√3, n = 1/√3",
      sp.simplify(mm.subs({al: 2, be: r3, ga: 1}) + r3) == 0 and sp.simplify(nn.subs({al: 2, be: r3, ga: 1}) - 1 / r3) == 0)


def roots_on(fn, nsteps=200000):
    xs = np.linspace(0, 2 * np.pi, nsteps, endpoint=False)
    v = fn(xs)
    out = []
    for i in range(len(xs) - 1):
        if v[i] == 0:
            out.append(xs[i])
        elif v[i] * v[i + 1] < 0:
            out.append(optimize.brentq(fn, xs[i], xs[i + 1]))
    # tangential roots: local minima of |f| close to zero
    av = np.abs(v)
    for i in range(1, len(xs) - 1):
        if av[i] < av[i - 1] and av[i] < av[i + 1] and av[i] < 1e-6:
            r = optimize.minimize_scalar(lambda z: abs(fn(z)), bounds=(xs[i - 1], xs[i + 1]), method="bounded").x
            if abs(fn(r)) < 1e-10 and all(abs(r - o) > 1e-6 for o in out):
                out.append(r)
    return sorted(out)


f4i = lambda z: 2 * np.sin(z - np.pi / 4) + np.sqrt(3) * np.cos(z + np.pi / 4) - np.sin(z + np.pi / 4)
check("Q4(i) roots in [0,2π): 2π/3, 5π/3 (and no others)", np.allclose(roots_on(f4i), [2 * np.pi / 3, 5 * np.pi / 3]))
f4ii = lambda z: 2 * np.sin(z - np.pi / 6) + np.sqrt(3) * np.cos(z + np.pi / 6) - np.sin(z + np.pi / 6)
zz = np.linspace(0, 2 * np.pi, 10001)
check("Q4(ii) the equation holds for every x (identity), including x = π/2, 3π/2 where cos A = 0", np.max(np.abs(f4ii(zz))) < 1e-12)
f4iii = lambda z: 2 * np.sin(z + np.pi / 3) + np.sqrt(3) * np.cos(3 * z) - np.sin(3 * z)
check("Q4(iii) roots in [0,2π): π/4, π/3, 3π/4, 5π/4, 4π/3, 7π/4 (six, no others)",
      np.allclose(roots_on(f4iii), sorted([np.pi / 4, 3 * np.pi / 4, 5 * np.pi / 4, 7 * np.pi / 4, np.pi / 3, 4 * np.pi / 3])))

# ---------------------------------------------------------------- Q5
f = lambda z: (z + r3) / (1 - r3 * z)
f2 = sp.simplify(f(f(x)))
f3 = sp.simplify(f(f2))
check("Q5(i) f²(x) = (x-√3)/(1+√3x), f³(x) = x", sp.simplify(f2 - (x - r3) / (1 + r3 * x)) == 0 and sp.simplify(f3 - x) == 0)
check("Q5(i) 2007 = 3×669 so f^2007 = x", 2007 == 3 * 669)
th = 0.37
v = math.tan(th)
ok = True
for n in range(1, 13):
    v = (v + math.sqrt(3)) / (1 - math.sqrt(3) * v)
    ok &= abs(v - math.tan(th + n * math.pi / 3)) < 1e-8
check("Q5(ii) iterating f from tan 0.37 gives tan(θ + nπ/3), n = 1..12", ok)


def g(s):
    return math.sqrt(3) / 2 * s + 0.5 * math.sqrt(max(0.0, 1 - s * s))


def g_iter(s, n):
    for _ in range(n):
        s = g(s)
    return s


def g_true(s, n):
    """Project's closed form: sin(θ+nπ/6) while θ+nπ/6 ≤ 2π/3, then period 2."""
    th_ = math.asin(s)
    while th_ + n * math.pi / 6 > 2 * math.pi / 3 + 1e-12:
        n -= 2
    return math.sin(th_ + n * math.pi / 6)


ok = True
for s in np.linspace(-1, 1, 401):
    for n in range(1, 16):
        ok &= abs(g_iter(s, n) - g_true(s, n)) < 1e-9
check("Q5(iii) true g^n(t): sin(arcsin t + nπ/6) while arcsin t + nπ/6 ≤ 2π/3, then g^n = g^(n-2) (401 t-values, n ≤ 15)", ok)
check("Q5(iii) the official formula sin(arcsin t + nπ/6) fails in general: t = 0, n = 5 gives 1/2 but g⁵(0) = 1",
      abs(math.sin(5 * math.pi / 6) - 0.5) < 1e-12 and abs(g_iter(0.0, 5) - 1) < 1e-12)
check("Q5(iii) the official formula is right for t = 0, n ≤ 4 (sin(nπ/6))",
      all(abs(g_iter(0.0, n) - math.sin(n * math.pi / 6)) < 1e-12 for n in range(1, 5)))
check("Q5(iii) the alternative g²(t) = t holds for √3/2 ≤ t ≤ 1 only: g²(0) = √3/2 ≠ 0; g²(0.9) = 0.9",
      abs(g_iter(0.0, 2) - math.sqrt(3) / 2) < 1e-12 and abs(g_iter(0.9, 2) - 0.9) < 1e-12
      and all(abs(g_iter(s, 2) - s) < 1e-12 for s in np.linspace(math.sqrt(3) / 2, 1, 50))
      and all(abs(g_iter(s, 2) - s) > 1e-6 for s in np.linspace(-1, math.sqrt(3) / 2 - 1e-3, 50)))
check("Q5(iii) every orbit becomes 2-periodic within 7 steps", all(abs(g_iter(s, 9) - g_iter(s, 7)) < 1e-12 for s in np.linspace(-1, 1, 201)))

# ---------------------------------------------------------------- Q6
s3 = sp.sqrt(3 + x**2)
check("Q6(i) d/dx ln(x+√(3+x²)) = 1/√(3+x²)", sp.simplify(sp.diff(sp.log(x + s3), x) - 1 / s3) == 0)
check("Q6(i) d/dx x√(3+x²) = (2x²+3)/√(3+x²)", sp.simplify(sp.diff(x * s3, x) - (2 * x**2 + 3) / s3) == 0)
F6 = x * s3 / 2 + sp.Rational(3, 2) * sp.log(x + s3)
check("Q6(i) ∫√(3+x²) dx = ½x√(3+x²) + (3/2)ln(x+√(3+x²))", sp.simplify(sp.diff(F6, x) - s3) == 0)
y1 = x * s3 / 6 + sp.log(x + s3) / 2 - x**2 / 6 - sp.Rational(1, 6) - sp.log(3) / 2
y2_ = -x * s3 / 6 - sp.log(x + s3) / 2 - x**2 / 6 + sp.Rational(1, 2) + sp.log(3) / 2
ok = True
for yy in (y1, y2_):
    d = sp.diff(yy, x)
    ok &= sp.simplify(yy.subs(x, 1)) == 0
    for xv in [-2.0, -0.3, 0.5, 1.0, 3.7]:
        dv = float(d.subs(x, xv))
        ok &= abs(3 * dv**2 + 2 * xv * dv - 1) < 1e-12
check("Q6(ii) both solutions satisfy 3y'² + 2xy' = 1 and y(1) = 0", ok)
check("Q6(ii) y' = (√(3+x²)-x)/3 or -(√(3+x²)+x)/3", sp.simplify(sp.diff(y1, x) - (s3 - x) / 3) == 0 and sp.simplify(sp.diff(y2_, x) + (s3 + x) / 3) == 0)

# ---------------------------------------------------------------- Q7
check("Q7 (sin)'' = -sin < 0 on (0,π); (ln)'' = -1/x² < 0", sp.diff(sp.sin(x), x, 2) == -sp.sin(x) and sp.diff(sp.log(x), x, 2) == -1 / x**2)
best = 0
for _ in range(20000):
    u = rng.uniform(0, math.pi, 2)
    if u.sum() < math.pi:
        best = max(best, math.sin(u[0]) + math.sin(u[1]) + math.sin(math.pi - u.sum()))
check("Q7(i) max of sin A + sin B + sin C over triangles ≈ 3√3/2 (random search, never exceeded)", best <= 3 * math.sqrt(3) / 2 + 1e-12 and best > 2.59)
X = rng.uniform(0.01, 5, (100000, 3))
check("Q7(ii)(a) x⁴+y⁴+z⁴+16 ≥ 8xyz on 100000 random positive triples; equality at x=y=z=2",
      np.all(np.sum(X**4, 1) + 16 >= 8 * np.prod(X, 1) - 1e-9) and 3 * 16 + 16 == 8 * 8)
h = lambda w: np.sum(np.asarray(w) ** 5) - 5 * np.prod(w)
res = optimize.minimize(h, [0.7, 1.4, 0.9], bounds=[(1e-6, 5)] * 3)
check("Q7(ii)(b) min of x⁵+y⁵+z⁵-5xyz over positive x,y,z is -2, at (1,1,1)",
      abs(res.fun + 2) < 1e-7 and np.allclose(res.x, 1, atol=1e-3) and np.all(np.sum(X**5, 1) - 5 * np.prod(X, 1) >= -2 - 1e-9))

# ---------------------------------------------------------------- Q8
ok = True
for _ in range(200):
    bv, cv = rng.normal(size=2), rng.normal(size=2)
    beta_, gamma_ = rng.uniform(-3, 3, 2)
    if abs(beta_) < 0.1 or abs(gamma_) < 0.1 or abs(beta_ + gamma_ - 1) < 0.1 or abs(beta_ + gamma_) < 0.1 or abs(1 - beta_) < .1 or abs(1 - gamma_) < .1:
        continue
    P_ = beta_ * bv + gamma_ * cv

    def meet(P1, d1, P2, d2):
        s_ = np.linalg.solve(np.column_stack([d1, -d2]), P2 - P1)
        return P1 + s_[0] * d1

    D = meet(np.zeros(2), P_, bv, cv - bv)
    E = meet(bv, P_ - bv, np.zeros(2), cv)
    F = meet(cv, P_ - cv, np.zeros(2), bv)
    sr = lambda U, V, W: np.dot(V - U, W - V) / np.dot(W - V, W - V)  # signed UV/VW for collinear U,V,W
    ok &= abs(sr(bv, D, cv) - gamma_ / beta_) < 1e-8
    ok &= abs(sr(np.zeros(2), F, bv) * sr(bv, D, cv) * sr(cv, E, np.zeros(2)) - 1) < 1e-8
    ok &= abs(sr(np.zeros(2), F, bv) - beta_ / (1 - beta_ - gamma_)) < 1e-8
    ok &= abs(sr(cv, E, np.zeros(2)) - (1 - beta_ - gamma_) / gamma_) < 1e-8
check("Q8 random β, γ, b, c: BD:DC = γ:β, AF:FB = β:(1-β-γ), CE:EA = (1-β-γ):γ, product 1 (signed ratios)", ok)

# ---------------------------------------------------------------- Q9
M, m, u, e, alp, w, vv = sp.symbols("M m u e alpha w v", positive=True)
sol = sp.solve([sp.Eq(m * u * sp.cos(alp), M * w - m * vv * sp.cos(alp)), sp.Eq(e * u, vv + w * sp.cos(alp))], [w, vv], dict=True)[0]
check("Q9(i) w = mu(1+e)cos α/(M + m cos²α)", sp.simplify(sol[w] - m * u * (1 + e) * sp.cos(alp) / (M + m * sp.cos(alp) ** 2)) == 0)
# (ii): vector impulse model. x horizontal, z vertical; the right-hand slant face has outward normal (cos α, sin α).
Mv, mv, uv, ev, av = 3.0, 1.0, 2.0, 0.6, 0.5
nvec = np.array([math.cos(av), math.sin(av)])        # outward normal to the slant face (right-hand face)
tvec = np.array([-math.sin(av), math.cos(av)])       # unit vector along the face, up the slope
vin = np.array([0.0, -uv])
# unknowns: impulse J along normal (on particle), cone velocity W (horizontal, negative x = away from particle)
# particle after: vin + (J/m) n ; cone after: (-J n_x / M, 0) [vertical impulse taken by the table]
# NEL along n: (v_p - v_c).n = -e (vin - 0).n
Jv = sp.symbols("J")
vp_expr = [vin[0] + Jv / mv * nvec[0], vin[1] + Jv / mv * nvec[1]]
vc_expr = [-Jv * nvec[0] / Mv, 0]
rel = (vp_expr[0] - vc_expr[0]) * nvec[0] + (vp_expr[1] - vc_expr[1]) * nvec[1]
Jsol = sp.solve(sp.Eq(rel, -ev * (vin @ nvec)), Jv)[0]
wnum = float(Jsol * nvec[0] / Mv)
wform = mv * uv * (1 + ev) * math.sin(av) * math.cos(av) / (Mv + mv * math.cos(av) ** 2)
check("Q9(ii) vector impulse model (smooth contact, table absorbs vertical impulse): w = mu(1+e) sin α cos α/(M + m cos²α)", abs(wnum - wform) < 1e-12)
ok = True
for Mv_, mv_ in [(1, 1), (3, 1), (1, 5), (2.5, 0.3)]:
    wf = lambda aa_: -mv_ * (1 + 0.5) * math.sin(aa_) * math.cos(aa_) / (Mv_ + mv_ * math.cos(aa_) ** 2)
    r_ = optimize.minimize_scalar(wf, bounds=(1e-6, math.pi / 2 - 1e-6), method="bounded", options={"xatol": 1e-12})
    ok &= abs(math.cos(r_.x) - math.sqrt(Mv_ / (2 * Mv_ + mv_))) < 1e-6
check("Q9(ii) w is greatest at cos α = √(M/(2M+m)) (four (M,m) pairs)", ok)

# ---------------------------------------------------------------- Q10
rr, rho = sp.symbols("r rho", positive=True)
mcyl, mhem = sp.pi * rr**2 * 3 * rr * rho, sp.Rational(2, 3) * sp.pi * rr**3 * 3 * rho
xg = (mcyl * 3 * rr / 2 + mhem * (3 * rr + 3 * rr / 8)) / (mcyl + mhem)
check("Q10 centre of mass 9r/4 from the flat base (masses 3πr³ρ, 2πr³ρ)", sp.simplify(xg - 9 * rr / 4) == 0 and sp.simplify(mhem / (sp.pi * rr**3 * rho)) == 2)
ok = True
for alv in np.linspace(0.05, 1.5, 60):
    # base from contact A at angle α, axis perpendicular; G horizontal offset from A
    Gx = -1 * math.cos(alv) + 9 / 4 * math.sin(alv)       # r = 1
    top_h = 2 * math.sin(alv)
    Pv = Gx / top_h                                         # moments about A, mg = 1; P>0 means P acts towards the base side
    ok &= abs(Pv - (9 / 8 - 0.5 / math.tan(alv))) < 1e-12
    # equilibrium: friction = P horizontally, R = mg; need |F| ≤ μR
check("Q10 moments about A: P = mg(9/8 - ½cot α) (signed), so no slipping iff μ ≥ |9/8 - ½cot α|", ok)
check("Q10 P changes sign at tan α = 4/9 (G vertically above A)", abs(9 / 8 - 0.5 / (4 / 9)) < 1e-12)

# ---------------------------------------------------------------- Q11
tt = sp.symbols("t", positive=True)
s5 = sp.sqrt(5)
rvec = sp.Matrix([50 - 5 * tt * s5, 5 * tt * sp.sqrt(15), 5 * tt * s5 - 5 * tt**2])
check("Q11(i) initial velocity 25(2/√5) horizontal at 60° to BO, 25/√5 vertical", sp.simplify(sp.diff(rvec, tt).subs(tt, 0).norm() - 25) == 0
      and sp.simplify(sp.diff(rvec, tt).subs(tt, 0)[2] - 5 * s5) == 0)
check("Q11(i) |OP(t)|² = 25(t² - √5 t + 10)²", sp.expand(rvec.dot(rvec) - 25 * (tt**2 - s5 * tt + 10) ** 2) == 0)
check("Q11(i) t² - √5t + 10 > 0 for all t (so distance = 5(t²-√5t+10))", sp.discriminant(tt**2 - s5 * tt + 10, tt) < 0)
t0 = s5 / 2
Pp = rvec.subs(tt, t0)
check("Q11(i) minimum at t = √5/2: P = (75/2, 25√3/2, 25/4), OP = 175/4",
      sp.simplify(Pp - sp.Matrix([sp.Rational(75, 2), 25 * r3 / 2, sp.Rational(25, 4)])) == sp.zeros(3, 1)
      and sp.simplify(5 * (t0**2 - s5 * t0 + 10) - sp.Rational(175, 4)) == 0)
check("Q11(i) bearing of P from O: arctan(x/y) = arctan √3 = 60°, i.e. 060°", abs(math.degrees(math.atan2(float(Pp[0]), float(Pp[1]))) - 60) < 1e-9)
check("Q11(ii) vertical velocity 5√5 - 10t = 0 at t = √5/2 (maximum height)", sp.solve(sp.diff(rvec[2], tt), tt) == [t0])
tb = sp.Rational(175, 4) / 350
dist = (rvec.subs(tt, t0 + tb) - Pp).norm()
check("Q11(iii) bullet takes 1/8 s; particle then (5/64)√1281 = 2.796 m from P (≈ 3 m)",
      tb == sp.Rational(1, 8) and sp.simplify(dist - sp.Rational(5, 64) * sp.sqrt(1281)) == 0 and abs(float(dist) - 2.796) < 1e-3)
check("Q11(iii) speed at P is 10√5 (horizontal), so speed×time = 10√5/8 = 2.795 ≈ 3",
      sp.simplify(sp.diff(rvec, tt).subs(tt, t0).norm() - 10 * s5) == 0)

# ---------------------------------------------------------------- Q12
Q_ = sp.symbols("Q", positive=True)
check("Q12(i) P(stop at r) = (1-q^r)² - (1-q^(r-1))² = pq^(r-1)(2-q^(r-1)-q^r)  (r = 1..8, symbolic q)",
      all(sp.expand((1 - Q_**rr_) ** 2 - (1 - Q_ ** (rr_ - 1)) ** 2 - (1 - Q_) * Q_ ** (rr_ - 1) * (2 - Q_ ** (rr_ - 1) - Q_**rr_)) == 0
          for rr_ in range(1, 9)))
pv = 1 / 6
Pnum = lambda rr_: pv * (1 - pv) ** (rr_ - 1) * (2 - (1 - pv) ** (rr_ - 1) - (1 - pv) ** rr_)
check("Q12(i) probabilities sum to 1 (p = 1/6)", abs(sum(Pnum(rr_) for rr_ in range(1, 2000)) - 1) < 1e-12)
Enum = sum(rr_ * Pnum(rr_) for rr_ in range(1, 3000))
qv = 1 - pv
check("Q12(i) E = (2q+1)/(p(1+q)) = (3-2p)/(p(2-p)) (= 96/11 for p = 1/6)",
      abs(Enum - (2 * qv + 1) / (pv * (1 + qv))) < 1e-10 and abs(Enum - 96 / 11) < 1e-10)
sim = np.maximum(rng.geometric(pv, 400000), rng.geometric(pv, 400000)).mean()
check("Q12(i) simulation: mean number of throws ≈ 96/11 = 8.727", abs(sim - 96 / 11) < 0.05)
mvar = sp.symbols("m", positive=True)
pm = (mvar + 1 - sp.sqrt(mvar**2 - mvar + 1)) / mvar
check("Q12(ii) p = (m+1-√(m²-m+1))/m solves m = (3-2p)/(p(2-p))", sp.simplify((3 - 2 * pm) / (pm * (2 - pm)) - mvar) == 0)
check("Q12(ii) the + root exceeds 1 (m = 1.5, 3, 20)", all(float((mm_ + 1 + math.sqrt(mm_**2 - mm_ + 1)) / mm_) > 1 for mm_ in [1.5, 3, 20]))
check("Q12(ii) m = 96/11 recovers p = 1/6", abs(float(pm.subs(mvar, sp.Rational(96, 11))) - 1 / 6) < 1e-12)

# ---------------------------------------------------------------- Q13
check("Q13 (n-r)/n ≈ e^(-r/n) for r ≪ n (n = 365, r = 3: 0.99178 vs 0.99181)", abs((362 / 365) - math.exp(-3 / 365)) < 5e-5)
check("Q13 ∏(1-j/365) ≈ exp(-k(k-1)/730): k = 23 gives 0.4927 vs 0.5000 (exact) and 0.5000 (approx)",
      abs(np.prod([1 - j / 365 for j in range(23)]) - 0.4927) < 1e-4 and abs(math.exp(-23 * 22 / 730) - 0.5000) < 1e-3)
check("Q13 730×253/365 = 506 and k² - k - 506 = (k-23)(k+22)", 730 * 253 / 365 == 506 and sp.expand((k - 23) * (k + 22)) == k**2 - k - 506)
kmin = min(kk for kk in range(1, 100) if kk * (kk - 1) >= 506)
check("Q13 smallest k with k(k-1) ≥ 506 is 23 (also the exact birthday answer)", kmin == 23 and
      min(kk for kk in range(2, 100) if 1 - np.prod([1 - j / 365 for j in range(kk)]) >= 0.5) == 23)
check("Q13 253/365 = 0.69315 vs ln 2 = 0.69315", abs(253 / 365 - math.log(2)) < 2e-5)
check("Q13 host: 1 - (364/365)^k ≥ ½ needs k ≥ 253 (exactly, and by the approximation k ≥ 365 ln 2 ≈ 253)",
      min(kk for kk in range(1, 1000) if 1 - (364 / 365) ** kk >= 0.5) == 253)

# ---------------------------------------------------------------- Q14
kv = math.exp(1 / 3)
av_, bv_ = 2 * math.log(kv), math.log(kv) / (2 * kv)
check("Q14(ii) k = e^(1/3), a = 2 ln k = 2/3, b = ln k/(2k) = e^(-1/3)/6", abs(av_ - 2 / 3) < 1e-15 and abs(bv_ - math.exp(-1 / 3) / 6) < 1e-15)
check("Q14(ii) continuity: a - 2kb = ln k and a - 4kb = 0", abs(av_ - 2 * kv * bv_ - math.log(kv)) < 1e-15 and abs(av_ - 4 * kv * bv_) < 1e-15)


def pdf14(z):
    if z <= 1:
        return 0.0
    if z <= kv:
        return math.log(z)
    if z <= 2 * kv:
        return math.log(kv)
    if z <= 4 * kv:
        return av_ - bv_ * z
    return 0.0


tot = sum(integrate.quad(pdf14, lo, hi)[0] for lo, hi in [(1, kv), (kv, 2 * kv), (2 * kv, 4 * kv)])
check("Q14(ii) total probability 1", abs(tot - 1) < 1e-12)
kk_ = sp.symbols("kk", positive=True)
eq = sp.integrate(sp.log(x), (x, 1, kk_)) + kk_ * sp.log(kk_) + sp.integrate(2 * sp.log(kk_) - sp.log(kk_) / (2 * kk_) * x, (x, 2 * kk_, 4 * kk_)) - 1
check("Q14(ii) total-probability equation simplifies to 3k ln k - k = 0", sp.simplify(sp.expand(eq) - (3 * kk_ * sp.log(kk_) - kk_)) == 0)
c1 = integrate.quad(pdf14, 1, kv)[0]
c2 = c1 + kv * math.log(kv)
check("Q14(iii) P(X<k) = 1-(2/3)e^(1/3) = 0.0696 < ½ < P(X<2k) = 1-(1/3)e^(1/3) = 0.535",
      abs(c1 - (1 - 2 / 3 * kv)) < 1e-12 and abs(c2 - (1 - kv / 3)) < 1e-12 and c1 < 0.5 < c2)
med = optimize.brentq(lambda z: integrate.quad(pdf14, 1, z, points=[kv])[0] - 0.5, 1.01, 4 * kv)
check("Q14(iii) median = 3e^(1/3) - 3/2 = 2.6868", abs(med - (3 * kv - 1.5)) < 1e-10)

print()
print(f"{len(FAILS)} failure(s)")
sys.exit(1 if FAILS else 0)
