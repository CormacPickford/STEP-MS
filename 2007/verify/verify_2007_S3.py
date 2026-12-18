"""Independent checks of every numerical/algebraic answer in the 2007 STEP III mark scheme.

Run:  python3 2007/verify/verify_2007_S3.py
Each check prints PASS/FAIL; the script exits non-zero if any check fails.
"""
import math
import sys
from fractions import Fraction as Fr

import numpy as np
import sympy as sp
from scipy import integrate, optimize

FAILS = []
rng = np.random.default_rng(20073)


def check(name, cond):
    print(("PASS  " if cond else "FAIL  ") + name)
    if not cond:
        FAILS.append(name)


x, t = sp.symbols("x t", real=True)

# ---------------------------------------------------------------- Q1
T = sp.symbols("t1:5")
s1 = sum(T)
s2 = sum(T[i] * T[j] for i in range(4) for j in range(i + 1, 4))
s3 = sum(T[i] * T[j] * T[k] for i in range(4) for j in range(i + 1, 4) for k in range(j + 1, 4))
s4 = T[0] * T[1] * T[2] * T[3]
ok = True
for _ in range(20):
    th_ = rng.uniform(-1.2, 1.2, 4)
    sub = {T[i]: math.tan(th_[i]) for i in range(4)}
    ok &= abs(math.tan(th_.sum()) - float(((s1 - s3) / (1 - s2 + s4)).subs(sub))) < 1e-8 * (1 + abs(math.tan(th_.sum())))
check("Q1 tan(θ1+θ2+θ3+θ4) = (s1 - s3)/(1 - s2 + s4) (20 random angle sets)", ok)
a_, b_, c_, d_, e_ = sp.symbols("a b c d e")
check("Q1 Vieta: s1 = -b/a, s2 = c/a, s3 = -d/a, s4 = e/a gives (d-b)/(a-c+e)",
      sp.simplify(((-b_ / a_) - (-d_ / a_)) / (1 - c_ / a_ + e_ / a_) - (d_ - b_) / (a_ - c_ + e_)) == 0)
pp, al = sp.symbols("p alpha", real=True)
quart = sp.expand((sp.cos(al) + t * sp.sin(al)) ** 2 * (1 + t**2) - 4 * pp**2)
coeffs = sp.Poly(quart, t).all_coeffs()
check("Q1 quartic: t⁴sin²α + t³sin2α + t² + t sin2α + cos²α - 4p² (so b = d, a - c + e = -4p²)",
      sp.simplify(coeffs[0] - sp.sin(al) ** 2) == 0 and sp.simplify(coeffs[1] - sp.sin(2 * al)) == 0
      and sp.simplify(coeffs[2] - 1) == 0 and sp.simplify(coeffs[3] - sp.sin(2 * al)) == 0
      and sp.simplify(coeffs[4] - sp.cos(al) ** 2 + 4 * pp**2) == 0
      and sp.simplify(coeffs[0] - coeffs[2] + coeffs[4] + 4 * pp**2) == 0)
cnt = 0
ok = True
for _ in range(1500):
    pv, av = rng.uniform(-2, 2), rng.uniform(0, 2 * math.pi)
    fn = lambda z: pv * np.cos(2 * z) + np.cos(z - av) + pv
    zs = np.linspace(0, 2 * math.pi, 4001)
    vs = fn(zs)
    roots = [optimize.brentq(fn, zs[i], zs[i + 1]) for i in range(len(zs) - 1) if vs[i] * vs[i + 1] < 0]
    if len(roots) == 4:
        cnt += 1
        S = sum(roots) / math.pi
        ok &= abs(S - round(S)) < 1e-8
check(f"Q1 whenever p cos2θ + cos(θ-α) + p = 0 has four roots in [0,2π), their sum is a multiple of π ({cnt} random (p,α) cases)", ok and cnt >= 40)

# ---------------------------------------------------------------- Q2
check("Q2(i) 1·3·5···(2n-1) = (2n)!/(2ⁿ n!) for n = 1..30",
      all(math.prod(range(1, 2 * n, 2)) == math.factorial(2 * n) // (2**n * math.factorial(n)) for n in range(1, 31)))
ser = sp.series(1 / sp.sqrt(1 - 4 * x), x, 0, 9).removeO()
check("Q2(i) (1-4x)^(-1/2) = 1 + Σ (2n)!/(n!)² xⁿ (to x⁸)", sp.expand(ser - 1 - sum(sp.factorial(2 * n) / sp.factorial(n) ** 2 * x**n for n in range(1, 9))) == 0)
S2 = math.fsum(math.exp(math.lgamma(2 * n + 1) - math.lgamma(n + 1) - math.lgamma(n) + n * math.log(6 / 25)) for n in range(1, 3000))
check("Q2(ii) Σ (2n)!/(n!(n-1)!) (6/25)ⁿ = 60 (partial sum to n = 2999; terms shrink like (24/25)ⁿ√n)", abs(S2 - 60) < 1e-9)
check("Q2(ii) 2x(1-4x)^(-3/2) at x = 6/25 equals 60", sp.Rational(12, 25) * (sp.Rational(1, 25)) ** sp.Rational(-3, 2) == 60)
S3 = sum(Fr(2 ** (n + 1) * math.factorial(2 * n), 3 ** (2 * n) * math.factorial(n + 1) * math.factorial(n)) for n in range(1, 400))
check("Q2(iii) Σ 2^(n+1)(2n)!/(3^(2n)(n+1)! n!) = 1 (partial sum to n = 399)", abs(float(S3) - 1) < 1e-9)
check("Q2(iii) -½√(1-8/9) + ½ - 2/9 = 1/9, and 9 × 1/9 = 1", sp.Rational(-1, 2) * sp.sqrt(sp.Rational(1, 9)) + sp.Rational(1, 2) - sp.Rational(2, 9) == sp.Rational(1, 9))

# ---------------------------------------------------------------- Q3
Fb = [0, 1, 1]
while len(Fb) < 80:
    Fb.append(Fb[-1] + Fb[-2])
check("Q3(i) F3..F8 = 2, 3, 5, 8, 13, 21", Fb[3:9] == [2, 3, 5, 8, 13, 21])
check("Q3(ii) F_{2k+3}F_{2k+1} - F_{2k+2}² = -F_{2k+2}F_{2k} + F_{2k+1}², k = 1..35",
      all(Fb[2 * kk + 3] * Fb[2 * kk + 1] - Fb[2 * kk + 2] ** 2 == -Fb[2 * kk + 2] * Fb[2 * kk] + Fb[2 * kk + 1] ** 2 for kk in range(1, 36)))
check("Q3(iii) F_{2n+1}F_{2n-1} - F_{2n}² = 1, n = 1..38", all(Fb[2 * n + 1] * Fb[2 * n - 1] - Fb[2 * n] ** 2 == 1 for n in range(1, 39)))
check("Q3(iii) F_{2n+1} | F_{2n}² + 1 and (iv) F_{2n+1} | F_{2n-1}² + 1, n = 1..38",
      all((Fb[2 * n] ** 2 + 1) % Fb[2 * n + 1] == 0 and (Fb[2 * n - 1] ** 2 + 1) % Fb[2 * n + 1] == 0 for n in range(1, 39)))
check("Q3(iv) F_{2n-1}² + 1 = F_{2n+1}(F_{2n+1} - 2F_{2n} + F_{2n-1}) with quotient F_{2n+1}-2F_{2n}+F_{2n-1} = F_{2n-3}, n = 2..38",
      all(Fb[2 * n - 1] ** 2 + 1 == Fb[2 * n + 1] * (Fb[2 * n + 1] - 2 * Fb[2 * n] + Fb[2 * n - 1]) and Fb[2 * n + 1] - 2 * Fb[2 * n] + Fb[2 * n - 1] == Fb[2 * n - 3]
          for n in range(2, 39)))

# ---------------------------------------------------------------- Q4
a = sp.symbols("a", positive=True)
tt = sp.symbols("t", positive=True)
X = a * (sp.cos(tt) + sp.log(sp.tan(tt / 2)))
Y = a * sp.sin(tt)
Xd, Yd = sp.diff(X, tt), sp.diff(Y, tt)
check("Q4 ẋ = a(cosec t - sin t) = a cos t cot t, dy/dx = tan t (t = 0.1, 0.5, 1.0, 1.4)",
      all(abs(float((Xd - a * sp.cos(tt) ** 2 / sp.sin(tt)).subs({a: 1.3, tt: tv}))) < 1e-12
          and abs(float((Yd / Xd - sp.tan(tt)).subs({a: 1.3, tt: tv}))) < 1e-12 for tv in [0.1, 0.5, 1.0, 1.4]))
Qx = X - Y / sp.tan(tt)
check("Q4 tangent meets the x-axis at Q = (a ln tan(t/2), 0); PQ = a",
      sp.simplify(Qx - a * sp.log(sp.tan(tt / 2))) == 0 and sp.simplify((X - Qx) ** 2 + Y**2 - a**2) == 0)
Xdd, Ydd = sp.diff(Xd, tt), sp.diff(Yd, tt)
rho = (Xd**2 + Yd**2) ** sp.Rational(3, 2) / (Xd * Ydd - Yd * Xdd)
check("Q4 ρ = a cot t (0 < t < π/2)", all(abs(float((rho - a * sp.cot(tt)).subs({a: 1.7, tt: tv}))) < 1e-12 for tv in [0.1, 0.5, 1.0, 1.4]))
Cx = X - a * sp.cot(tt) * sp.sin(tt)
Cy = Y + a * sp.cot(tt) * sp.cos(tt)
check("Q4 C = (x - ρ sin t, y + ρ cos t) = (a ln tan(t/2), a cosec t): same x as Q, so CQ ∥ y-axis",
      sp.simplify(Cx - Qx) == 0 and sp.simplify(Cy - a / sp.sin(tt)) == 0)
check("Q4 the unit normal (-sin t, cos t) points upwards (cos t > 0) for t in (0, pi/2), so C is above the curve",
      all(math.cos(0.01 + 1.55 * k / 50) > 0 for k in range(51)))
xs_ = [float(X.subs({a: 1, tt: tv})) for tv in np.linspace(0.01, math.pi / 2, 50)]
check("Q4 sketch: x increases from -∞ to 0 and y from 0 to a as t runs over (0, π/2); x = 0 at t = π/2",
      np.all(np.diff(xs_) > 0) and abs(float(X.subs({a: 1, tt: math.pi / 2}))) < 1e-15 and xs_[0] < -4)

# ---------------------------------------------------------------- Q5
th = sp.symbols("theta", positive=True)
xx = sp.coth(th)
r = 1 / sp.sinh(th)
check("Q5 with x = coth θ (θ > 0): r = √(x²-1) = cosech θ", sp.simplify(sp.sqrt(xx**2 - 1) - r) == 0 or abs(float((sp.sqrt(xx**2 - 1) - r).subs(th, 0.7))) < 1e-14)
y = sp.log(x**2 - 1)
ok = True
for n in range(1, 8):
    dn = sp.diff(y, x, n)
    form = 2 * (-1) ** (n - 1) * sp.factorial(n - 1) * sp.cosh(n * th) / r**n
    for thv in [0.3, 0.9, 1.7]:
        ok &= abs(float(dn.subs(x, xx.subs(th, thv))) - float(form.subs(th, thv))) < 1e-9 * max(1, abs(float(form.subs(th, thv))))
check("Q5 dⁿy/dxⁿ = 2(-1)^(n-1)(n-1)! cosh(nθ)/rⁿ for n = 1..7 (n=1: 2cosh θ/r; n=2: -2cosh2θ/r²; n=3: 4cosh3θ/r³)", ok)
check("Q5 dθ/dx = -sinh²θ and dr/dx = cosh θ", abs(float((1 / sp.diff(xx, th) + sp.sinh(th) ** 2).subs(th, 0.8))) < 1e-14
      and abs(float((sp.diff(r, th) / sp.diff(xx, th) - sp.cosh(th)).subs(th, 0.8))) < 1e-14)
check("Q5 inductive step: d/dx[cosh(nθ) sinhⁿθ] = -n cosh((n+1)θ) sinh^(n+1)θ",
      all(abs(float((sp.diff(sp.cosh(n * th) * sp.sinh(th) ** n, th) / sp.diff(xx, th) + n * sp.cosh((n + 1) * th) * sp.sinh(th) ** (n + 1)).subs(th, 0.6))) < 1e-12
          for n in range(1, 6)))

# ---------------------------------------------------------------- Q6
ok = True
for _ in range(200):
    R = rng.uniform(0.5, 3)
    p_, q_ = R * np.exp(1j * rng.uniform(0, 2 * np.pi, 2))
    ok &= abs(p_ * q_ + R**2 * (p_ - q_) / (np.conj(p_) - np.conj(q_))) < 1e-9
check("Q6 pq = -a²(p-q)/(p*-q*) for points on |z| = a (200 random pairs)", ok)
ok = True
for _ in range(200):
    R = 1.3
    p_, q_, r_ = R * np.exp(1j * rng.uniform(0, 2 * np.pi, 3))
    # choose s so that RS ⟂ PQ: s = -pq/r
    s_ = -p_ * q_ / r_
    ok &= abs(abs(s_) - R) < 1e-12 and abs(((p_ - q_) / (r_ - s_)).real) < 1e-9
check("Q6 pq + rs = 0 ⟺ PQ ⟂ RS (s = -pq/r lies on the circle and makes the chords perpendicular)", ok)


def chords_perp(A, Bs):
    n = len(A)
    return all(abs(((A[(i + 1) % n] - A[i]) / (Bs[(i + 1) % n] - Bs[i])).real) < 1e-8 for i in range(n))


def build_B(A, b1):
    Bs = [b1]
    for i in range(len(A) - 1):
        Bs.append(-A[i] * A[i + 1] / Bs[-1])
    return Bs


ok3 = ok4 = ok5 = ok6 = True
for _ in range(50):
    A3 = np.exp(1j * np.sort(rng.uniform(0, 2 * np.pi, 3)))
    for sgn in (1j, -1j):
        ok3 &= chords_perp(A3, build_B(A3, sgn * A3[0]))
    bad = build_B(A3, np.exp(1j * 0.3) * A3[0])
    ok3 &= not chords_perp(A3, bad)
    A4 = np.exp(1j * np.sort(rng.uniform(0, 2 * np.pi, 4)))
    ok4 &= all(chords_perp(A4, build_B(A4, np.exp(1j * rng.uniform(0, 2 * np.pi)))) for _ in range(5))
    A5 = np.exp(1j * np.sort(rng.uniform(0, 2 * np.pi, 5)))
    ok5 &= chords_perp(A5, build_B(A5, 1j * A5[0])) and chords_perp(A5, build_B(A5, -1j * A5[0])) and not chords_perp(A5, build_B(A5, np.exp(0.5j) * A5[0]))
    A6 = np.exp(1j * np.sort(rng.uniform(0, 2 * np.pi, 6)))
    ok6 &= chords_perp(A6, build_B(A6, np.exp(1j * rng.uniform(0, 2 * np.pi))))
check("Q6 n = 3: exactly the two choices b1 = ±i a1 work (others fail)", ok3)
check("Q6 n = 4: every choice of B1 on the circle works", ok4)
check("Q6 n = 5 behaves like n = 3 (two choices), n = 6 like n = 4 (any B1)", ok5 and ok6)

# ---------------------------------------------------------------- Q7
tf = lambda z: integrate.quad(lambda u: 1 / (1 + u * u), 0, z)[0]
sf = lambda z: integrate.quad(lambda u: 1 / math.sqrt(1 - u * u), 0, z)[0]
p_val = 2 * integrate.quad(lambda u: 1 / (1 + u * u), 0, np.inf)[0]
check("Q7(i) t(x) = ∫_{1/x}^∞ dv/(1+v²) and t(1/x) + t(x) = p/2 (x = 0.3, 2.7)",
      all(abs(tf(xv) - integrate.quad(lambda v: 1 / (1 + v * v), 1 / xv, np.inf)[0]) < 1e-10 and abs(tf(xv) + tf(1 / xv) - p_val / 2) < 1e-10 for xv in [0.3, 2.7]))
check("Q7(i) 2t(1) = p/2", abs(2 * tf(1) - p_val / 2) < 1e-10)
yy = sp.symbols("y", positive=True)
uu = yy / sp.sqrt(1 - yy**2)
check("Q7(ii) u = y/√(1-y²) inverts y = u/√(1+u²), and du/dy = (1-y²)^(-3/2)",
      all(abs(float(((uu / sp.sqrt(1 + uu**2)) - yy).subs(yy, yv))) < 1e-14
          and abs(float((sp.diff(uu, yy) - (1 - yy**2) ** sp.Rational(-3, 2)).subs(yy, yv))) < 1e-12 for yv in [0.1, 0.5, 0.9]))
check("Q7(ii) t(x) = s(x/√(1+x²)) (x = 0.4, 1, 5) and s(1/√2) = p/4",
      all(abs(tf(xv) - sf(xv / math.sqrt(1 + xv * xv))) < 1e-10 for xv in [0.4, 1, 5]) and abs(sf(1 / math.sqrt(2)) - p_val / 4) < 1e-10)
z = sp.symbols("z", real=True)
uz = (z - 1 / sp.sqrt(3)) / (1 + z / sp.sqrt(3))
check("Q7(iii) u = (z-1/√3)/(1+z/√3) gives du/(1+u²) = dz/(1+z²)", sp.simplify(sp.diff(uz, z) / (1 + uz**2) - 1 / (1 + z**2)) == 0)
check("Q7(iii) u = 0 ↦ z = 1/√3, u = 1/√3 ↦ z = √3; t(1/√3) = ∫_{1/√3}^{√3} dz/(1+z²); 3t(1/√3) = p/2",
      sp.simplify(uz.subs(z, 1 / sp.sqrt(3))) == 0 and sp.simplify(uz.subs(z, sp.sqrt(3)) - 1 / sp.sqrt(3)) == 0
      and abs(tf(1 / math.sqrt(3)) - integrate.quad(lambda w: 1 / (1 + w * w), 1 / math.sqrt(3), math.sqrt(3))[0]) < 1e-12
      and abs(3 * tf(1 / math.sqrt(3)) - p_val / 2) < 1e-10)

# ---------------------------------------------------------------- Q8
af, bf = x / (1 + x), -1 / (1 + x)
L = lambda u: sp.diff(u, x, 2) + af * sp.diff(u, x) + bf * u
check("Q8(i) a = x/(1+x), b = -1/(1+x): u = x and u = e^(-x) both solve", sp.simplify(L(x)) == 0 and sp.simplify(L(sp.exp(-x))) == 0)
uf = sp.Function("u")(x)
yy8 = sp.diff(uf, x) / (3 * uf)
lhs = sp.diff(yy8, x) + 3 * yy8**2 + x / (1 + x) * yy8 - 1 / (3 * (1 + x))
check("Q8(i) y = u'/(3u) turns (*) into u'' + x/(1+x) u' - u/(1+x) = 0 (×3u)",
      sp.simplify(3 * uf * lhs - (sp.diff(uf, x, 2) + x / (1 + x) * sp.diff(uf, x) - uf / (1 + x))) == 0)
ysol = (1 - sp.exp(-x)) / (3 * (x + sp.exp(-x)))
check("Q8(i) y = (1-e^(-x))/(3(x+e^(-x))) solves (*) with y(0) = 0",
      sp.simplify(sp.diff(ysol, x) + 3 * ysol**2 + x / (1 + x) * ysol - 1 / (3 * (1 + x))) == 0 and ysol.subs(x, 0) == 0)
y2 = (1 + sp.exp(x)) / (x + sp.exp(x))
check("Q8(ii) y = (1+eˣ)/(x+eˣ) solves y' + y² + x/(1-x) y = 1/(1-x) with y(0) = 2",
      sp.simplify(sp.diff(y2, x) + y2**2 + x / (1 - x) * y2 - 1 / (1 - x)) == 0 and y2.subs(x, 0) == 2)
L2 = lambda u: sp.diff(u, x, 2) + x / (1 - x) * sp.diff(u, x) - u / (1 - x)
check("Q8(ii) y = u'/u gives u'' + x/(1-x) u' - u/(1-x) = 0, solved by u = x and u = eˣ", sp.simplify(L2(x)) == 0 and sp.simplify(L2(sp.exp(x))) == 0)

# ---------------------------------------------------------------- Q9


def bead_period(alpha, beta, k=1.0):
    """Integrate the two-bead system in terms of φ = angle AOB ∈ (0, 2π), θ = min(φ, 2π-φ)/2.
    Beads move symmetrically (momentum about O conserved, start at rest), each with angular speed φ'/2.
    Energy: m a² φ'²/4 + m k² a² (θ-α)² = const  ⇒  φ'' = -dV/dφ·2/(m a²) with V = m k² a² (θ-α)²."""
    def acc(ph):
        thv = min(ph, 2 * math.pi - ph) / 2
        dth = 0.5 if ph < math.pi else -0.5
        return -4 * k * k * (thv - alpha) * dth   # φ'' = -(2/(m a²))·dV/dφ with V/(m a²) = k²(θ-α)²
    ph, w, dt, tcur = 2 * beta, 0.0, 1e-5, 0.0
    hist = [(0.0, ph)]
    while tcur < 40:
        # velocity Verlet
        a0 = acc(ph)
        ph += w * dt + 0.5 * a0 * dt * dt
        w += 0.5 * (a0 + acc(ph)) * dt
        tcur += dt
        hist.append((tcur, ph))
    arr = np.array(hist)
    # period of φ(t): first return to a local minimum near 2β after leaving it
    phs = arr[:, 1]
    idx = [i for i in range(1, len(phs) - 1) if phs[i] <= phs[i - 1] and phs[i] <= phs[i + 1] and abs(phs[i] - 2 * beta) < 1e-3]
    return arr[idx[0], 0] if idx else None, phs.max()


alpha = 1.2   # π/4 < α < π/2
ok = True
b1 = 1.1       # > 2α - π/2 = 0.829: plain SHM
P1, mx = bead_period(alpha, b1)
ok &= P1 is not None and abs(P1 - 2 * math.pi) < 1e-3 and mx < math.pi
check("Q9 β > 2α - π/2: simple harmonic, period 2π/k (k = 1, α = 1.2, β = 1.1; beads never reach opposite ends)", ok)
b2 = 0.5       # < 2α - π/2
Pnum, mx = bead_period(alpha, b2)
Pform = 4 / 1.0 * math.acos((math.pi / 2 - alpha) / (b2 - alpha))
check("Q9 β < 2α - π/2: beads pass the diametric position; period (4/k) arccos((π/2-α)/(β-α)) (α = 1.2, β = 0.5)",
      Pnum is not None and abs(Pnum - Pform) < 2e-3 and mx > math.pi)
check("Q9 as β → 2α - π/2 from below the period formula → 4π/k: twice the SHM period, since the beads go to the mirror-image position and back",
      abs(4 * math.acos((math.pi / 2 - alpha) / ((2 * alpha - math.pi / 2 - 1e-9) - alpha)) - 4 * math.pi) < 1e-3)
check("Q9 β = 2α - π/2: θ = α + (β-α)cos kt reaches π/2 exactly when θ' = 0 (cos kt = -1); no oscillation",
      abs(alpha - (2 * alpha - math.pi / 2 - alpha) - math.pi / 2) < 1e-15)

# ---------------------------------------------------------------- Q10
ok = True
for ph in np.linspace(0.1, 1.4, 14):
    thv = math.atan(1 / (2 * math.tan(ph)))
    V, g = 3.0, 9.8
    tf_ = 2 * V * math.sin(thv) / (g * math.cos(ph))
    xd = V * math.cos(thv) - g * math.sin(ph) * tf_
    Rng = V * tf_ * math.cos(thv) - 0.5 * g * tf_**2 * math.sin(ph)
    ok &= abs(xd) < 1e-12 and ph + thv < math.pi / 2
    ok &= abs(Rng - V**2 * math.cos(thv) ** 2 / (2 * g * math.sin(ph))) < 1e-12
    ok &= abs(2 * V**2 / (g * Rng) - (3 * math.sin(ph) + 1 / math.sin(ph))) < 1e-10
check("Q10 with 2 tan φ tan θ = 1 the particle lands with ẋ = 0 (so it retraces its path after bouncing), R = V²cos²θ/(2g sin φ), 2V²/(gR) = 3 sin φ + cosec φ (14 values of φ)", ok)
res = optimize.minimize_scalar(lambda s: 3 * s + 1 / s, bounds=(1e-6, 1), method="bounded", options={"xatol": 1e-12})
check("Q10 3s + 1/s on (0,1] is least at s = 1/√3, value 2√3, so R_max = V²/(√3 g)", abs(res.x - 1 / math.sqrt(3)) < 1e-6 and abs(res.fun - 2 * math.sqrt(3)) < 1e-9)
check("Q10 φ + θ < π/2 holds automatically (tan φ tan θ = ½ < 1), for 40 values of φ",
      all(f + math.atan(0.5 / math.tan(f)) < math.pi / 2 for f in [0.03 + 1.5 * k / 40 for k in range(40)]))

# ---------------------------------------------------------------- Q11
g, aa, u, th_ = sp.symbols("g a u theta", positive=True)
thd2 = (u**2 + 2 * g * aa * (1 - sp.cos(th_))) / aa**2          # from energy, case (i)
thdd = sp.diff(thd2, th_) / 2                                      # θ'' = ½ d(θ'²)/dθ
check("Q11(i) differentiating the energy equation gives a θ'' = g sin θ", sp.simplify(aa * thdd - g * sp.sin(th_)) == 0)
m = sp.symbols("m", positive=True)
F1 = m * g * sp.sin(th_) - m * aa * thdd
N1 = m * g * sp.cos(th_) - m * aa * thd2
check("Q11(i) F = mg sin θ - m a θ'' = 0", sp.simplify(F1) == 0)
cos_sol = sp.solve(sp.Eq(N1, 0), sp.cos(th_))
check("Q11(i) N = 0 at cos θ = (u² + 2ag)/(3ag); fall a(1-cos θ) = (ag - u²)/(3g)",
      len(cos_sol) == 1 and sp.simplify(cos_sol[0] - (u**2 + 2 * aa * g) / (3 * aa * g)) == 0
      and sp.simplify(aa * (1 - cos_sol[0]) - (aa * g - u**2) / (3 * g)) == 0)
thd2b = (u**2 + aa * g * (1 - sp.cos(th_))) / aa**2               # case (ii): (m/4)(2u)² + mga = (m/4)(2a)²θ'² + mga cos θ
thddb = sp.diff(thd2b, th_) / 2
check("Q11(ii) 2a θ'' = g sin θ", sp.simplify(2 * aa * thddb - g * sp.sin(th_)) == 0)
F2 = m * g * sp.sin(th_) - (m / 2) * 2 * aa * thddb
N2 = m * g * sp.cos(th_) - (m / 2) * 2 * aa * thd2b
check("Q11(ii) F = ½ mg sin θ ≠ 0 for θ > 0", sp.simplify(F2 - m * g * sp.sin(th_) / 2) == 0)
cs2 = sp.solve(sp.Eq(N2, 0), sp.cos(th_))
check("Q11(ii) N = 0 at cos θ = (u² + ag)/(2ag) (< 1 since u² < ag): F/N → ∞, so slipping first",
      len(cs2) == 1 and sp.simplify(cs2[0] - (u**2 + aa * g) / (2 * aa * g)) == 0)
# rigid-body check of (ii): system = particle at the pivot (at rest) + particle at distance 2a; moments about the pivot
check("Q11(ii) moments about the pivot: (m/2)g·2a sin θ = (m/2)(2a)²θ''", sp.simplify((m / 2) * g * 2 * aa * sp.sin(th_) - (m / 2) * (2 * aa) ** 2 * thddb) == 0)

# ---------------------------------------------------------------- Q12
n, mu, sg = sp.symbols("n mu sigma", positive=True)
i_ = sp.symbols("i", integer=True, positive=True)
EN = sp.summation(i_, (i_, 1, 2 * n - 1)) / (2 * n - 1)
EN2 = sp.summation(i_**2, (i_, 1, 2 * n - 1)) / (2 * n - 1)
check("Q12 E(N) = n, E(N²) = n(4n-1)/3", sp.simplify(EN - n) == 0 and sp.simplify(EN2 - n * (4 * n - 1) / 3) == 0)
EY = mu * EN
EYN = mu * EN2
EY2 = (sg**2 + mu**2) * EN + mu**2 * (EN2 - EN)
check("Q12 E(Y) = nμ, Cov(Y,N) = n(n-1)μ/3, Var(Y) = nσ² + n(n-1)μ²/3",
      sp.simplify(EY - n * mu) == 0 and sp.simplify(EYN - EY * EN - n * (n - 1) * mu / 3) == 0
      and sp.simplify(EY2 - EY**2 - (n * sg**2 + n * (n - 1) * mu**2 / 3)) == 0)
nn_, muv, sgv = 4, 1.5, 0.7
Nn = rng.integers(1, 2 * nn_, 400000)
Ys = np.array([rng.normal(muv, sgv, k_).sum() for k_ in Nn[:60000]])
Ns = Nn[:60000]
check("Q12 simulation (n = 4, μ = 1.5, σ = 0.7): E(Y) ≈ 6, Cov ≈ 6, Var(Y) ≈ 4(0.49) + 4·(3/3)·2.25 = 10.96",
      abs(Ys.mean() - 6) < 0.05 and abs(np.cov(Ys, Ns)[0, 1] - 6) < 0.15 and abs(Ys.var() - (4 * 0.49 + 4 * 3 / 3 * 2.25)) < 0.3)

# ---------------------------------------------------------------- Q13
q = sp.symbols("q", positive=True)
p = 1 - q


def u_exact(nmax):
    u_ = {-1: 0, 0: 0}
    for k_ in range(1, nmax + 1):
        u_[k_] = sp.expand(1 + p * u_[k_ - 1] + q * u_[k_ - 2])
    return u_


ue = u_exact(12)
check("Q13(ii) u1 = 1, u2 = 2 - q, u3 = 3 - 2q + q² (recurrence u_n = 1 + p u_(n-1) + q u_(n-2))",
      ue[1] == 1 and sp.expand(ue[2] - (2 - q)) == 0 and sp.expand(ue[3] - (3 - 2 * q + q**2)) == 0)
check("Q13(i),(ii) p2(1) = q, p2(2) = p; p3(2) = 1 - p² = 2q - q², p3(3) = p²",
      sp.expand(1 - p**2 - (2 * q - q**2)) == 0)
A_, B_, C_ = (q / (q + 1)) ** 2, q / (q + 1) ** 2, 1 / (1 + q)
check("Q13(iii) u_n = A(-q)^(n-1) + B + Cn with A = q²/(1+q)², B = q/(1+q)², C = 1/(1+q) for n = 1..12",
      all(sp.simplify(A_ * (-q) ** (k_ - 1) + B_ + C_ * k_ - ue[k_]) == 0 for k_ in range(1, 13)))
check("Q13(iii) C = 1/(1+q) = 1/(p+2q) (mean jump length p + 2q = 1 + q)", sp.simplify(1 / (p + 2 * q) - C_) == 0)
sim = []
qv = 0.35
for _ in range(20000):
    dist, j = 40 - 0.5, 0
    while dist > 0:
        dist -= 2 if rng.random() < qv else 1
        j += 1
    sim.append(j)
check("Q13 simulation n = 40, q = 0.35: mean jumps ≈ u_40 ≈ 40/1.35 + q/(1+q)² ≈ 29.82", abs(np.mean(sim) - float((A_ * (-q) ** 39 + B_ + 40 * C_).subs(q, qv))) < 0.05)

# ---------------------------------------------------------------- Q14
for n_ in (2, 3, 7):
    pts = rng.uniform(-1, 1, (200000, n_, 2))
    r2_ = np.sum(pts**2, axis=2)
    inside = np.all(r2_ <= 1, axis=1)
    rr = np.sort(r2_[inside], axis=1)
    ex = np.pi * rr[:, -1].mean()
    ey = np.pi * rr[:, -2].mean()
    sq = 4 * np.max(np.abs(pts), axis=(1, 2)) ** 2
    circ_sq = np.pi * r2_.max(axis=1)
    okn = abs(ex - n_ * np.pi / (n_ + 1)) < 0.02 and abs(ey - (n_ - 1) * np.pi / (n_ + 1)) < 0.02 and abs(sq.mean() - 4 * n_ / (n_ + 1)) < 0.02
    check(f"Q14 n = {n_}: E(area) = nπ/(n+1), (n-1)th nearest (n-1)π/(n+1), square 4n/(n+1) (Monte Carlo)", okn)
    check(f"Q14(iii) n = {n_}: circle centre Q on the square board has larger expected area ({circ_sq.mean():.3f} > {n_ * np.pi / (n_ + 1):.3f})",
          circ_sq.mean() > n_ * np.pi / (n_ + 1) + 0.05)
xs = sp.symbols("xs", positive=True)
nn = sp.symbols("nn", positive=True, integer=True)
check("Q14 exact: ∫_0^π x·n(x/π)^(n-1)/π dx = nπ/(n+1) and the (n-1)th order statistic gives (n-1)π/(n+1) (n = 2..6)",
      all(sp.simplify(sp.integrate(xs * k_ * (xs / sp.pi) ** (k_ - 1) / sp.pi, (xs, 0, sp.pi)) - k_ * sp.pi / (k_ + 1)) == 0
          and sp.simplify(sp.integrate(xs * k_ * (k_ - 1) * (xs / sp.pi) ** (k_ - 2) * (1 - xs / sp.pi) / sp.pi, (xs, 0, sp.pi)) - (k_ - 1) * sp.pi / (k_ + 1)) == 0
          for k_ in range(2, 7)))
check("Q14(iii) single dart: P(R ≤ r) = πr²/4 < r² on the square board for 0 < r ≤ 1, so R is stochastically larger", np.pi / 4 < 1)

print()
print(f"{len(FAILS)} failure(s)")
sys.exit(1 if FAILS else 0)
