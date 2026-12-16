# 1989

| Paper | Question paper (official database) | Mark scheme | Checks |
|---|---|---|---|
| STEP II | [PDF](https://step.maths.org/sites/default/files/stepdbquestions/89/89-S2.pdf) · [LaTeX](https://step.maths.org/sites/default/files/stepdbquestions/89/89-S2.tex) · [mirror PDF](https://maths.org/step/sites/maths.org.step/files/stepdbquestions/89/89-S2.pdf) | [1989-S2-MS.pdf](1989-S2-MS.pdf) ([source](1989-S2-MS.tex)) | [verify_1989_S2.py](verify/verify_1989_S2.py): 94 checks, all pass |
| STEP III | [PDF](https://step.maths.org/sites/default/files/stepdbquestions/89/89-S3.pdf) · [LaTeX](https://step.maths.org/sites/default/files/stepdbquestions/89/89-S3.tex) · [mirror PDF](https://maths.org/step/sites/maths.org.step/files/stepdbquestions/89/89-S3.pdf) | [1989-S3-MS.pdf](1989-S3-MS.pdf) ([source](1989-S3-MS.tex)) | [verify_1989_S3.py](verify/verify_1989_S3.py): 80 checks, all pass |

## Grade boundaries

**Not published.** No grade boundaries for STEP II or III of this year were found in any official or secondary source searched (Cambridge Assessment / OCR documents, examiners' reports, the Hints and Answers booklets, Mathsaurus). None are invented here. See [GRADE-BOUNDARIES.md](../GRADE-BOUNDARIES.md); the CSV row says "not found".

## Sources searched

- **Official mark schemes:** none published for 1989, and no Freedom of Information release of them was found.
- **Expert solutions:** no 1989 question appears in S. Siklos, *Advanced Problems in Mathematics* (Open Book
  Publishers, 2016 and 2019 editions, CC BY); its contents list was searched for "1989".
- The STEP database's per-question pages for 1989 carry tags only, no hints or solutions.
- So **every 1989 scheme is self-generated** and labelled as such.

## How the questions were read

Unlike 1988, the papers were read from the database's **full LaTeX source** (`89-S2.tex`, `89-S3.tex`), so no
reading depends on a flattened text extraction. That source is a retyped copy of the 1989 paper, and it contains
the slips below. Each is explained in the errata section of the PDF, and the mark scheme says how to mark
candidates who follow the printed text.

| Paper | Q | As printed in the database | Used in the scheme |
|---|---|---|---|
| II | 4 | condition "a + d ≠ c + d" | a + b ≠ c + d (the printed form only repeats a ≠ c) |
| II | 7 | "the substitution x^α" | t = x^α (the variable is missing) |
| II | 11 | fall time √(2(M−m)h/(Mg)) | **Wrong as printed.** Correct: √((2M−m)h/(Mg)) = √(2(M−½m)h/(Mg)); the printed value ignores the counterweight's inertia. The other two results of the question are right. Checked symbolically. |
| II | 16 | formula "for k ≤ N" | true for 1 ≤ k ≤ N+1 but not k = 0 (corrected batches also end with no faults); checked by exact enumeration |
| III | 1 | circle (x−c)² + y² = c² | (x−c)² + y² = a² (a is otherwise unused; radius c puts O on the circle) |
| III | 4 | (iii) 4z²(z−5)² = (z−4)²(z+1) | 4z(z−5)² = (z−4)²(z+1), which is (ii) with z = x² (3 roots). The printed quartic has 4 real roots; the scheme marks both. |
| III | 5 | a₂ = (−1)ᵏ 2(k−1)k(k+2)(2k+1)/15 | **Wrong as printed** (missing factor k+1; gives 16/3 instead of 16 for k = 2). Correct: (−1)ᵏ 2(k−1)k(k+1)(k+2)(2k+1)/15, checked for k = 0..9. |
| III | 12 | initial speed (a + 2√(ab))Ω | read as aΩ (A's speed) plus 2√(ab)Ω for P relative to the plane, i.e. bφ̇(0) = 2√(ab)Ω: the only reading that gives a closed-form φ̇ and makes "P never crosses OA" true for all b > a. Taken literally in a fixed frame, P would go over the top when b > 16a. |
| III | 14 | "axis through C" | through O (the disc's centre) |
| III | 16 | "arrow-headed", "fair-headed", "hazel-haired" | narrow-headed, fair-haired, hazel-eyed |

Typing slips with no effect on the mathematics: II Q8 "four point", II Q14 "inextrnsible", III Q11 "unifom",
III Q13 "beging".

## Per-question index

### STEP II

| Q | Topic | Provenance | Key answer |
|---|---|---|---|
| 1 | Cubic equations by trigonometry | self | $x=1+\frac{1}{\sqrt3}\cos(\frac{\pi}{18}+\frac{2r\pi}{3})$: 1.57, 0.629, 0.803 |
| 2 | Power series for tan, cot and cosec | self | $a_{n-1}=(1-2^n)b_n$; $a_{n-1}+b_n=2^nc_n$ |
| 3 | Ellipses and hyperbolas from sinh | self | confocal (foci $(0,\pm1)$), orthogonal at $(\sinh a\cos b,\cosh a\sin b)$ |
| 4 | A rational function and its range | self | range is $\mathbb R$ only when $c<b<d$ |
| 5 | The parabolic mirror | self | $r=2k/(1+\cos\theta)$ |
| 6 | Integrating an inverse function | self | L-shaped area; shells + discs = two cylinders |
| 7 | A differential equation and its initial conditions | self | unique iff $-\frac12<b\le0$ |
| 8 | Two transformations generating a group of order 12 | self | $A_4$; odd permutations unobtainable |
| 9 | A matrix integrating factor | self | $\mathbf F=\mathbf I\cosh t+\mathbf A\sinh t$ |
| 10 | Lines and planes | self | $b=\pm1$; line $(1,1,1)+\lambda(1,-1,0)$; $d\ne-1$ and ($c=1$ or $b=\pm1$) |
| 11 | A tile falling in a lift | self | $t=\sqrt{(2M-m)h/(Mg)}$; loss $mgh$ |
| 12 | A rectangular lamina on two pegs | self | $p=d\sin\theta$, $q=d\cos\theta$ |
| 13 | Dynamically equivalent systems | self | square about a diagonal $\frac13Ma^2$; $\frac23m$, $\frac13m$ |
| 14 | A string over the edge of a table | self | $T=3mg\sin\theta$; max force $8mg/\sqrt3$ at $\cos\theta=-\frac13$ |
| 15 | A random triangle in a semicircle | self | $\mathrm E(A)=1/(2+\pi)$ |
| 16 | Quality control of widgets | self | $[N+n+pN(n-1)]p(1-p)^{n-1}$ |

### STEP III

| Q | Topic | Provenance | Key answer |
|---|---|---|---|
| 1 | A zone of a sphere, and a cone with a cap | self | $\pi a(a+c)^2/c$ |
| 2 | Locating a coal seam | self | $\cos^{-1}\frac45$; bearing $\tan^{-1}\frac{30}{31}\approx044^\circ$ |
| 3 | Rotation matrices and a finite group | self | $\mathbf X_i*\mathbf X_j=\mathbf X_{i+j}$; cyclic of order $m$ |
| 4 | A curve sketch used to count roots | self | 2, 6, 3 real roots (printed (iii): 4) |
| 5 | The polynomial $\cosh(n\cosh^{-1}x)$ | self | $a_0=(-1)^k(2k+1)$; corrected $a_2$; $\sum a_r=1$ |
| 6 | Chords and tangents of a conic in polar form | self | $ST$ meets $LM$ at $r=a\cos\delta/(1+e\cos\gamma\cos\delta)$ |
| 7 | A shear and the matrices that commute with it | self | $t-p=2q\tan\alpha=-2r\cot\alpha$ |
| 8 | A pair of differential equations | self | $x=(24t^2+12t-3)e^{2t}+3e^{-2t}$ |
| 9 | Sums of three series | self | $4$, $2\ln2$, $3\sqrt3-4$ |
| 10 | Sums of fifth powers and $\int_0^a x^5\,dx$ | self | $\frac16a^6$ by squeezing |
| 11 | A falling sphere strikes a suspended one | self | $U=\frac74V$; $\frac{125}{127}U$ |
| 12 | A rod pivoted on a rotating plane | self | $\dot\phi=2\Omega\sqrt{a/b}\cos\frac\phi2$ |
| 13 | A particle held by five elastic strings | self | $k=16$ |
| 14 | A disc pulley and a sudden stop | self | impulse $\frac{10M(2M-m)gt}{20M+17m}$ |
| 15 | The median of a uniform sample | self | $\mathrm{Var}\,Z=c^2/(2n+3)$ |
| 16 | Hair, eyes and heads in Ruritania | self | $\frac3{10}$; $0.118$; $0.071$ |
