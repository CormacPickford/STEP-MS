# 2003

| Paper | Question paper (official database) | Mark scheme | Checks |
|---|---|---|---|
| STEP II | [PDF](https://step.maths.org/sites/default/files/stepdbquestions/03/03-S2.pdf) · [LaTeX](https://step.maths.org/sites/default/files/stepdbquestions/03/03-S2.tex) · [mirror PDF](https://maths.org/step/sites/maths.org.step/files/stepdbquestions/03/03-S2.pdf) | [2003-S2-MS.pdf](2003-S2-MS.pdf) ([source](2003-S2-MS.tex)) | [verify_2003_S2.py](verify/verify_2003_S2.py): 82 checks, all pass |
| STEP III | [PDF](https://step.maths.org/sites/default/files/stepdbquestions/03/03-S3.pdf) · [LaTeX](https://step.maths.org/sites/default/files/stepdbquestions/03/03-S3.tex) · [mirror PDF](https://maths.org/step/sites/maths.org.step/files/stepdbquestions/03/03-S3.pdf) | [2003-S3-MS.pdf](2003-S3-MS.pdf) ([source](2003-S3-MS.tex)) | [verify_2003_S3.py](verify/verify_2003_S3.py): 81 checks, all pass |

Each 2003 paper has **14 questions** (8 pure, 3 mechanics, 3 probability and statistics).

## Sources searched

- **Official mark schemes:** none published for 2003 (the earliest Cambridge solutions material publicly available is the
  2004 "Hints and Answers"), and no Freedom of Information release of them was found. The STEP database's per-question pages
  for 2003 link to no solutions.
- **Expert solutions:** S. Siklos, *Advanced Problems in Mathematics* (Open Book Publishers, 2016, CC BY) has no 2003
  question: its sources stop at 2002, apart from one 2015 problem.
- So **every 2003 scheme is self-generated** and labelled as such.

## How the questions were read

The build environment's network policy blocks `step.maths.org`, and no browser was available, so the database's **LaTeX
source** (`03-S2.tex`, `03-S3.tex`) was read through a web-reading tool: every formula verbatim, the instructions closely
paraphrased, and the key sentences of III Q10, Q13 and Q14 verbatim. The key data of II Q1, Q3, Q6, Q9, Q10 and III Q1, Q6,
Q9, Q10, Q12 were also compared with a text extraction of a copy of the original paper; they agree. No transcription error
affecting the mathematics was found.

Points a marker should know:

| Paper | Q | Point | Used in the scheme |
|---|---|---|---|
| II | 6 | The integrand is in round brackets; with them the stated value also holds for odd n. | "n even" is what makes h ≥ gₙ; noted, no effect on marking. |
| II | 9 | The database source has a second result (a formula for p) commented out; the original also ends after the friction result. | Only the friction result is marked. |
| II | 10 | No diagram in the source. | P hangs below the wire (APB equilateral); the given answers confirm it. |
| III | 1 | (ii) needs the arcsin derivative with a = −1, where the stated condition x + a > 0 fails for −1 < x < 1. | The formula still holds there; E1 for saying so. |
| III | 4 | "A second value" of t₀: there are two, tan(π/18) and tan(5π/18). | Either earns the marks. |
| III | 10 | The limit is asked "in terms of d and U", but it is −√(d² − 2U/k), which also involves k (same wording in the original). | Full marks for the correct limit. |

## Per-question index

### STEP II

| Q | Topic | Provenance | Key answer |
|---|---|---|---|
| 1 | Three linear equations | self | $a=2$: minimum at $(1,0,-1)$; e.g. $a=10^{-6}$ |
| 2 | Two formulae for π | self | $\theta=\frac\pi3$; $\sin(\frac\pi4+\arctan\frac34)=\frac{7\sqrt2}{10}$ |
| 3 | Irrational cube roots | self | e.g. $m-1+5^{1/3^n}\to m$ |
| 4 | Area of a minor segment | self | replace $d$ by $\lvert ma-b+c\rvert/\sqrt{1+m^2}$ |
| 5 | Midpoints in a tetrahedron | self | $S=\frac14(a+l,b+m,n)$; $d=\frac n2$ |
| 6 | Iterating \|x − 1\| | self | $\int_0^n g_n=\frac n2$, $\int_0^n h=\frac{2n}\pi$ |
| 7 | An integral bound for Σ1/n² | self | $\int_{e^{1/n}}^\infty\frac{\ln x}{x^{n+1}}dx=\frac2{n^2e}$ |
| 8 | A separable differential equation | self | $y=A(t+1)^{-6k}e^{-k(t^2/2-4t)}$ |
| 9 | Rod against a fixed cylinder | self | $F=W\sin\lambda_1\sin(\alpha-\lambda_2)/\sin(\alpha+\lambda_1-\lambda_2)$ |
| 10 | Bead, string and particle | self | $\lvert a_P\rvert=g/18$; $R=\frac73mg$ |
| 11 | Projectile with a speed boost | self | $2T_2/T_1=1+\cot\alpha+\sqrt{1+3\cot^2\alpha}$ |
| 12 | A branching process | self | $p=\frac14$ or $\frac34$; $E(X_n)=(2p)^n$ |
| 13 | Zero-truncated Poisson | self | $\mu=\lambda/(1-e^{-\lambda})$; P(X = 100) ≈ 0.04 |
| 14 | Testing a die with a geometric count | self | $K=\ln(1-A)/\ln(1-B)$ |

### STEP III

| Q | Topic | Provenance | Key answer |
|---|---|---|---|
| 1 | Inverse sine and cosh integrals | self | $-\frac1{\sqrt2}\operatorname{arcosh}\frac{x+5}{x+1}$; $\frac1{\sqrt2}\arcsin\frac{x-1}{x+3}$ |
| 2 | Central binomial series | self | $\sum(2r+1)\binom{2r}ru^r=(1-4u)^{-3/2}$ |
| 3 | A tanh-like rational function | self | $f'=4m(1-x^2)^{m-1}/(\dots)^2$; asymptote $y=x/5$ |
| 4 | Repeated tangents to a cubic curve | self | $t_0=\tan\frac{5\pi}{18}$ or $\tan\frac\pi{18}$ |
| 5 | Conditions for positive roots | self | $\lvert c\rvert<2b^3$, $a>b$, $c<a^3-3ab^2$ |
| 6 | Zeros of a cosine sum | self | $\theta=\frac{(2n+1)\pi}{a+b-1}$ or $\frac{2n\pi}{b-a}$, $(b-a)\nmid n$ |
| 7 | The Simson line | self | P on the circumcircle of OAB |
| 8 | Homogeneous equations by implicit curves | self | $(y-5x)^2(y-2x)=C$ |
| 9 | Elastic string on a vertical hoop | self | $\cos\frac\theta2=\frac\alpha{2(\alpha-1)}$; SHM about $\frac\pi2$ |
| 10 | The equation ẍ = kxẋ | self | $x=d\tan(\frac\pi4+\frac12kdt)$; limit $-\sqrt{d^2-2U/k}$ |
| 11 | Hitting an accelerating target | self | $s^2-2s(d\cos\beta+v^2/a)+d^2=0$ |
| 12 | Waiting for a quiet half-hour | self | $e^3-1$ interruptions; wait $10e^3-40\approx161$ min |
| 13 | A rabbit in a burrow | self | $p_A=\frac7{15}$; $\frac{45}{49}$ |
| 14 | Relabelled dice | self | {1,2,2,3} with {1,3,3,5} |
