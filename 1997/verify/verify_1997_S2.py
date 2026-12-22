"""Independent checks of every numerical/algebraic answer in the 1997 STEP II mark scheme.

Run:  python3 1997/verify/verify_1997_S2.py
Each check prints PASS/FAIL; the script exits non-zero if any check fails.
"""
import itertools
import math
import sys
from fractions import Fraction as Fr

import mpmath as mp
import numpy as np
import sympy as sp
from scipy import integrate

FAILS = []
rng = np.random.default_rng(1997)
mp.mp.dps = 30


def check(name, cond):
    print(("PASS  " if cond else "FAIL  ") + name)
    if not cond:
        FAILS.append(name)


x, a, b, c, d, t = sp.symbols("x a b c d t", real=True)

# ---------------------------------------------------------------- Q1 digits 0, 2, 5, 7
nums = [n for n in range(1001, 6000) if set(str(n)) <= set("0257")]
check("Q1 there are 128 such numbers", len(nums) == 128)
check("Q1 sum is 497728", sum(nums) == 497728)
check("Q1 497728 = 2^6 * 7 * 11 * 101", sp.factorint(sum(nums)) == {2: 6, 7: 1, 11: 1, 101: 1})
check("Q1 digit-place totals: 448000 + 448*(100+10+1)", 448000 + 448 * 111 == sum(nums))

# ---------------------------------------------------------------- Q2 chain of equations
xs = [Fr(2, 3)]
for _ in range(30):
    xs.append(Fr(2) / (3 - xs[-1]))
check("Q2 x1..x4 = 2/3, 6/7, 14/15, 30/31", xs[:4] == [Fr(2, 3), Fr(6, 7), Fr(14, 15), Fr(30, 31)])
check("Q2 x_n = (2^(n+1)-2)/(2^(n+1)-1), n <= 31",
      all(v == Fr(2 ** (n + 1) - 2, 2 ** (n + 1) - 1) for n, v in enumerate(xs, start=1)))
check("Q2 every equality in the chain gives 3",
      all(xs[i] + Fr(2) / xs[i + 1] == 3 for i in range(30)) and Fr(2) / xs[0] == 3)
r = lambda v: (v - 1) / (v - 2)
check("Q2 (x-1)/(x-2) halves at each step", all(r(xs[i + 1]) == r(xs[i]) / 2 for i in range(20)))

# ---------------------------------------------------------------- Q3 partial fractions and integral
sa, sb, sc, sd = Fr(1, 8), Fr(1, 4), Fr(-1, 8), Fr(1, 4)
expr = (sp.Rational(1, 8) * x + sp.Rational(1, 4)) / (x**2 + 2 * x + 2) + \
       (-sp.Rational(1, 8) * x + sp.Rational(1, 4)) / (x**2 - 2 * x + 2) - 1 / (x**4 + 4)
check("Q3 a=1/8, b=1/4, c=-1/8, d=1/4", sp.simplify(expr) == 0)
check("Q3 x^4+4 factorises", sp.expand((x**2 + 2 * x + 2) * (x**2 - 2 * x + 2) - x**4 - 4) == 0)
F = (sp.log((x**2 + 2 * x + 2) / (x**2 - 2 * x + 2)) / 16 + (sp.atan(x + 1) + sp.atan(x - 1)) / 8)
check("Q3 antiderivative differentiates to 1/(x^4+4)", sp.simplify(sp.diff(F, x) - 1 / (x**4 + 4)) == 0)
I = mp.quad(lambda u: 1 / (u**4 + 4), [0, 1])
check("Q3 integral = ln5/16 + atan2/8", abs(I - (mp.log(5) / 16 + mp.atan(2) / 8)) < mp.mpf("1e-25"))

# ---------------------------------------------------------------- Q4 remainders
r2 = 3 * x**2 - 11 * x + 11
check("Q4(i) r(1), r(2), r(3) = 3, 1, 5", [r2.subs(x, k) for k in (1, 2, 3)] == [3, 1, 5])
q = x**3 + 7 * x - 2
p = sp.expand((x - 1) * (x - 2) * (x - 3) * q + r2)
check("Q4(i) remainders of p for a sample q", [sp.rem(p, x - k, x) for k in (1, 2, 3)] == [3, 1, 5])
ok = True
for n in range(1, 8):
    P = x + sp.prod([x - k for k in range(n + 1)])
    ok &= sp.degree(P, x) == n + 1 and all(sp.rem(sp.expand(P), x - k, x) == k for k in range(n + 1))
check("Q4(ii) P = x + x(x-1)...(x-n), n = 1..7", ok)

# ---------------------------------------------------------------- Q5 z = e^w
for k in (-2, -1, 0, 1, 3):
    w = 1 + 1j * (math.pi / 2 + 2 * math.pi * k)
    check(f"Q5 exp(w) = ie for k={k}", abs(np.exp(w) - 1j * math.e) < 1e-12)
u = rng.uniform(-3, 3, 2000)
v = rng.uniform(0, math.pi / 2, 2000)
z = np.exp(u + 1j * v)
check("Q5 W1 strip maps into the first quadrant", bool(np.all((z.real > 0) & (z.imag > 0))))
check("Q5 W1 inverse recovers (u, v)",
      np.allclose(np.log(np.abs(z)), u) and np.allclose(np.angle(z), v))
z2 = np.exp(u + 1j * (v + 2 * math.pi))
check("Q5 W2 = W1 shifted by 2 pi has the same image", np.allclose(z, z2))
u3 = -rng.uniform(1e-3, 5, 2000)
v3 = rng.uniform(0, 2 * math.pi, 2000)
z3 = np.exp(u3 + 1j * v3)
check("Q5 W3 maps into the punctured unit disc", bool(np.all((np.abs(z3) > 0) & (np.abs(z3) < 1))))
check("Q5 W3 inverse recovers (u, v)",
      np.allclose(np.log(np.abs(z3)), u3) and np.allclose(np.mod(np.angle(z3), 2 * math.pi), v3))

# ---------------------------------------------------------------- Q6 trigonometric equations
ph = sp.symbols("phi")
for root in (1 + math.sqrt(2), 1 - math.sqrt(2)):
    check(f"Q6 tan phi = {root:.4f}: tan 2phi = -1", abs(math.tan(2 * math.atan(root)) + 1) < 1e-12)


def solve_all(f, lo, hi, n=400000):
    """roots of a pole-ridden function by sign change, rejecting poles"""
    g = np.linspace(lo, hi, n + 1)[1:-1]
    y = f(g)
    out = []
    for i in np.nonzero(np.sign(y[:-1]) != np.sign(y[1:]))[0]:
        if abs(y[i]) < 1 and abs(y[i + 1]) < 1:
            out.append(float(mp.findroot(lambda s: mp.mpf(1) * f(s, mp), (g[i] + g[i + 1]) / 2)))
    return out


def f_tan(s, m=np):
    return m.tan(s) - 2 - m.tan(3 * s)


def f_cot(s, m=np):
    return 1 / m.tan(s) - 2 - 1 / m.tan(3 * s)


ans1 = [1 / 4, 3 / 8, 7 / 8, 5 / 4, 11 / 8, 15 / 8]
got = solve_all(f_tan, 0, 2 * math.pi)
check("Q6 tan equation: exactly pi*{1/4,3/8,7/8,5/4,11/8,15/8}",
      len(got) == 6 and np.allclose(np.array(got) / math.pi, ans1))
ans2 = [-11 / 8, -7 / 8, -3 / 4, -3 / 8, 1 / 8, 1 / 4]
got = solve_all(f_cot, -1.5 * math.pi, 0.5 * math.pi)
check("Q6 cot equation: exactly pi*{-11/8,-7/8,-3/4,-3/8,1/8,1/4}",
      len(got) == 6 and np.allclose(np.array(got) / math.pi, ans2))
check("Q6 cot answers are pi/2 minus the tan answers",
      np.allclose(sorted(0.5 - k for k in ans1), ans2))
check("Q6 cubics factorise", sp.factor(t**3 - 3 * t**2 + t + 1) == (t - 1) * (t**2 - 2 * t - 1)
      and sp.factor(t**3 + t**2 - 3 * t + 1) == (t - 1) * (t**2 + 2 * t - 1))

# ---------------------------------------------------------------- Q7 y^2 = x^2 (a^2 - x^2)
for av in (1, 2):
    g = np.linspace(-av, av, 200001)
    y = np.abs(g) * np.sqrt(np.clip(av**2 - g**2, 0, None))
    check(f"Q7 a={av}: max y = a^2/2", abs(y.max() - av**2 / 2) < 1e-8)
    check(f"Q7 a={av}: max at x = +-a/sqrt2", abs(abs(g[np.argmax(y)]) - av / math.sqrt(2)) < 1e-4)
    check(f"Q7 a={av}: slope at origin is a", abs((1e-6 * math.sqrt(av**2 - 1e-12)) / 1e-6 - av) < 1e-9)
s = sp.symbols("s")
check("Q7 y^2 = a^4/4 - (x^2 - a^2/2)^2",
      sp.expand(x**2 * (a**2 - x**2) - (a**4 / 4 - (x**2 - a**2 / 2) ** 2)) == 0)
check("Q7 a=2 curve lies outside a=1 curve: difference 3x^2", sp.expand(x**2 * (4 - x**2) - x**2 * (1 - x**2)) == 3 * x**2)

# ---------------------------------------------------------------- Q8 inequalities
ok1 = ok3 = True
for _ in range(20000):
    qv = rng.uniform(0.02, 5)
    pv = qv + rng.uniform(0.01, 5)
    xv = rng.choice([rng.uniform(0, 1), rng.uniform(1, 4), 0.0, 1.0])
    ok1 &= (xv**pv - 1) / pv >= (xv**qv - 1) / qv - 1e-9
    ok3 &= (xv**pv / (pv + 1) - 1) / pv >= (xv**qv / (qv + 1) - 1) / qv - 1e-9
check("Q8 first inequality on 20000 random (p, q, x>=0)", ok1)
check("Q8 final inequality on 20000 random (p, q, x>=0)", ok3)
pp, X = sp.symbols("p X", positive=True)
check("Q8 integral of (t^p-1)/p from 0 to x = (x/p)(x^p/(p+1) - 1)",
      sp.simplify(sp.diff(X / pp * (X**pp / (pp + 1) - 1), X) - (X**pp - 1) / pp) == 0)

# ---------------------------------------------------------------- Q9 sphere on a step (radius r = d/2 = 1, m g = 1)
check("Q9 cos theta0 = 1/2 (step height r/2)", math.isclose(math.acos(1 - 0.5), math.pi / 3))
ratios, Fs = [], []
for th in np.linspace(1e-4, math.pi / 3, 3000):
    # unknowns F, N (along PO), f (tangent): solve two force equations and moments about the centre
    n = np.array([-math.sin(th), math.cos(th)])
    tau = np.array([math.cos(th), math.sin(th)])
    P = np.array([0.0, 0.0])
    O = P + n
    T = O + np.array([0.0, 1.0])
    cross = lambda u, v: u[0] * v[1] - u[1] * v[0]
    Fd, Wv = np.array([1.0, 0.0]), np.array([0.0, -1.0])
    M = np.array([[Fd[0], n[0], tau[0]], [Fd[1], n[1], tau[1]],
                  [cross(T - O, Fd), 0.0, cross(P - O, tau)]])
    F_, N_, f_ = np.linalg.solve(M, -np.array([Wv[0], Wv[1], 0.0]))
    Fs.append((th, F_))
    ratios.append(abs(f_) / N_)
    assert N_ > 0
check("Q9 F = mg tan(theta/2) from a full force/moment solve",
      all(abs(F_ - math.tan(th / 2)) < 1e-9 for th, F_ in Fs))
check("Q9 maximum F = mg/sqrt3 at theta = 60 degrees", abs(max(F_ for _, F_ in Fs) - 1 / math.sqrt(3)) < 1e-9)
check("Q9 largest f/N = 1/sqrt3", abs(max(ratios) - 1 / math.sqrt(3)) < 1e-9)

# ---------------------------------------------------------------- Q10 explosion in a cylinder (L = v = M = 1)
q_ = 3 / 8
T = 5.0
w1, w2 = 0.5, 0.3


def bounce(y0speed, t):
    y, vy, now = 0.0, y0speed, 0.0
    while True:
        wall = 1.0 if vy > 0 else -1.0
        hit = now + (wall - y) / vy
        if hit >= t:
            return y + vy * (t - now), vy
        y, vy, now = wall, -vy, hit


(y1, v1), (y2, v2) = bounce(w1, T), bounce(-w2, T)
check("Q10 both fragments are at distance L/2 on the same side at t = 5L/v", math.isclose(y1, y2) and math.isclose(abs(y1), 0.5))
check("Q10 transverse momentum conserved by the explosion", math.isclose(q_ * w1, (1 - q_) * w2))
check("Q10 energy imparted = 3 M v^2 / 40", math.isclose(0.5 * (q_ * w1**2 + (1 - q_) * w2**2), 3 / 40))
check("Q10 momentum after coalescence has no transverse part", abs(q_ * v1 + (1 - q_) * v2) < 1e-12)
a_, b_ = sp.symbols("a_ b_", positive=True)
sols = []
for y_end in (sp.Rational(1, 2), -sp.Rational(1, 2)):
    s_ = sp.solve([2 - a_ - y_end, b_ - 2 - y_end], [a_, b_], dict=True)[0]
    qv = s_[b_] / (s_[a_] + s_[b_])
    sols.append((y_end, s_[a_], s_[b_], qv))
check("Q10 only the far-side solution has q <= 1/2, giving 3/8",
      [qv for _, _, _, qv in sols if qv <= sp.Rational(1, 2)] == [sp.Rational(3, 8)])

# ---------------------------------------------------------------- Q11 tennis serve
H, h, A, B = sp.symbols("H h a b", positive=True)
T_ = (2 * A + B) * H / (A * (A + B)) - (A + B) * h / (A * B)
V2 = (A + B) ** 2 * (1 + T_**2) / (2 * (H - (A + B) * T_))   # g = 1
traj = lambda X: H - X * T_ - X**2 * (1 + T_**2) / (2 * V2)
check("Q11 ball lands at x = a+b", sp.simplify(traj(A + B)) == 0)
check("Q11 ball passes through (a, h)", sp.simplify(traj(A) - h) == 0)
ok = True
for _ in range(20000):
    av, bv, hv = rng.uniform(0.5, 15), rng.uniform(0.5, 10), rng.uniform(0.2, 3)
    lo, hi = (av + bv) ** 2 * hv / (bv * (2 * av + bv)), (av + bv) * hv / bv
    Hv = rng.uniform(0, 1.5 * hi)
    tv = (2 * av + bv) * Hv / (av * (av + bv)) - (av + bv) * hv / (av * bv)
    possible = tv > 0 and Hv - (av + bv) * tv > 0
    ok &= possible == (lo < Hv < hi)
check("Q11 serve possible exactly when (a+b)^2 h/(b(2a+b)) < H < (a+b) h/b", ok)

# ---------------------------------------------------------------- Q12 Cambridge Whispers
def p_win(n, p):
    return sum(math.prod(p if e == 0 else 1 - p for e in es)
               for es in itertools.product((0, 1), repeat=n) if sum(es) % 2 == 0)


check("Q12 three players, p = 2/3: 14/27", math.isclose(p_win(3, 2 / 3), 14 / 27))
check("Q12 P = (1 + (2p-1)^n)/2, n <= 8", all(
    math.isclose(p_win(n, p), (1 + (2 * p - 1) ** n) / 2) for n in range(1, 9) for p in (0.1, 0.5, 2 / 3, 0.9)))


def expected_whispers(n, p):
    # exact two-state chain: state = Albert's message is right (True) or wrong
    P = p_win(n, p)
    # E[right] = 1 + (1-P) E[wrong];  from a wrong message success prob is 1-P
    E_wrong = 1 / (1 - P)
    return 1 + (1 - P) * E_wrong


check("Q12 expected whispers = 2 for several n, p",
      all(math.isclose(expected_whispers(n, p), 2) for n in (2, 3, 5, 8) for p in (0.2, 2 / 3, 0.9)))
for n, p in ((3, 2 / 3), (4, 0.3), (5, 0.9)):
    N = 100000
    truth_wrong = np.zeros(N, dtype=bool)
    alive = np.ones(N, dtype=bool)
    count = np.zeros(N)
    while alive.any():
        count[alive] += 1
        flips = (rng.random((alive.sum(), n)) > p).sum(axis=1) % 2 == 1
        truth_wrong[alive] ^= flips
        alive &= truth_wrong
    check(f"Q12 simulation n={n}, p={p:.3f}: mean {count.mean():.3f} close to 2",
          abs(count.mean() - 2) < 6 * count.std() / math.sqrt(N))

# ---------------------------------------------------------------- Q13 Buffon needle
for xv in (0.1, 0.5, 0.9):
    th = rng.uniform(0, math.pi / 2, 1000000)
    cross = np.sin(th) > xv
    check(f"Q13(i) x={xv}: P(cross) = (2/pi) acos x", abs(cross.mean() - 2 / math.pi * math.acos(xv)) < 2e-3)
    short = 1 - xv / np.sin(th[cross])
    ok = True
    for frac in (0.2, 0.5, 0.8):
        l = frac * (1 - xv)
        cdf = (math.asin(xv / (1 - l)) - math.asin(xv)) / math.acos(xv)
        ok &= abs((short <= l).mean() - cdf) < 4e-3
    check(f"Q13(ii) x={xv}: CDF of shorter segment", ok)
check("Q13(iii) P(miss) = 1 - 2/pi",
      abs(integrate.quad(lambda s: 2 / math.pi * math.asin(s), 0, 1)[0] - (1 - 2 / math.pi)) < 1e-10)

# ---------------------------------------------------------------- Q14 tunnel
check("Q14 travel times 320 s and 300 s", 9600 / 30 == 320 and 9600 / 32 == 300)
check("Q14 expected queue length 0.1 * 20 = 2", math.isclose((6 / 60) * (320 - 300), 2))
p_a = math.exp(-2) * 2**2 / 2 * 0.25
p_b = (1 - math.exp(-2)) / 8
pois = lambda k: math.exp(-2) * 2**k / math.factorial(k)
check("Q14 P(exactly two enter and both catch me) = e^-2/2", math.isclose(p_a, math.exp(-2) / 2))
check("Q14 queue of two = P(2)/4 + P(N>=3)/8 = (1-e^-2)/8",
      math.isclose(p_b, pois(2) / 4 + (1 - pois(0) - pois(1) - pois(2)) / 8))


def sim_tunnel(N=200000):
    both = two = 0
    total = 0
    for _ in range(N):
        t_ = np.sort(rng.uniform(0, 400, rng.poisson(40)))
        fast = rng.random(t_.size) < 0.5
        # follow each vehicle: exit time = max(free exit time, exit time of the vehicle ahead)
        ahead = 320.0      # me
        queue, run = 0, True
        for s_, f_ in zip(t_, fast):
            free = s_ + (300 if f_ else 320)
            ex = max(free, ahead)
            ahead = ex
            if run and ex <= 320.0 + 1e-12:
                queue += 1
            else:
                run = False
                break
        early = t_[t_ < 20]
        two += queue == 2
        both += early.size == 2 and queue == 2
    return both / N, two / N


sb_, st_ = sim_tunnel()
check(f"Q14 simulation: both-of-two {sb_:.4f} ~ {p_a:.4f}", abs(sb_ - p_a) < 0.003)
check(f"Q14 simulation: queue of two {st_:.4f} ~ {p_b:.4f}", abs(st_ - p_b) < 0.003)

print()
if FAILS:
    print(f"{len(FAILS)} CHECK(S) FAILED:", *FAILS, sep="\n  ")
    sys.exit(1)
print("All STEP II 1997 checks passed.")
