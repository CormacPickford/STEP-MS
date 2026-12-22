# 1994

| Paper | Question paper (official database) | Mark scheme | Checks |
|---|---|---|---|
| STEP II | [PDF](https://step.maths.org/sites/default/files/stepdbquestions/94/94-S2.pdf) · [LaTeX](https://step.maths.org/sites/default/files/stepdbquestions/94/94-S2.tex) · [original scan](https://pmt.physicsandmathstutor.com/download/Admissions/STEP/Papers/1994%20STEP%202.pdf) | [1994-S2-MS.pdf](1994-S2-MS.pdf) ([source](1994-S2-MS.tex)) | [verify_1994_S2.py](verify/verify_1994_S2.py): 96 checks, all pass |
| STEP III | [PDF](https://step.maths.org/sites/default/files/stepdbquestions/94/94-S3.pdf) · [LaTeX](https://step.maths.org/sites/default/files/stepdbquestions/94/94-S3.tex) · [original scan](https://pmt.physicsandmathstutor.com/download/Admissions/STEP/Papers/1994%20STEP%203.pdf) | [1994-S3-MS.pdf](1994-S3-MS.pdf) ([source](1994-S3-MS.tex)) | [verify_1994_S3.py](verify/verify_1994_S3.py): 99 checks, all pass |

## Grade boundaries

**Not published.** No grade boundaries for STEP II or III of this year were found in any official or secondary source
searched. None are invented here. See [GRADE-BOUNDARIES.md](../GRADE-BOUNDARIES.md); the CSV row says "not found".

## Provenance

No official mark scheme for 1994 has been published or found, and the official "Hints and Answers" booklets on the
STEP Support Programme's Drive folder start at 1998. **All 28 schemes are self-generated.** Siklos, *Advanced Problems
in Mathematics*, was not consulted for this year.

## Transcription notes

The database LaTeX was compared, page by page, with scans of the original printed papers.

| Paper | Q | Database | Original / used in the scheme |
|---|---|---|---|
| II | 4 | first two regions defined with "=1" | "$\le1$" (regions); used |
| II | 7, 14 | small wording slips ("centres of"; "with" for "within"; "that a good sport"; "values") | cosmetic |
| III | 10 | city called "Alphabet" | "Alphaport" |

No error was found in the mathematics of either original paper.

## Per-question index

### STEP II

| Q | Topic | Key answer |
|---|---|---|
| 1 | Forcing the digits of a multiple | multiply by 1, 7, 3, 9; strip 2s and 5s; concatenate $N,2N,\ldots,9N$ |
| 2 | Derivatives of $(x^2-1)^n$ | $\int x^nP_n=2^{2n+1}(n!)^3/(2n+1)!$ |
| 3 | A functional equation | $\cos x$; $\cos(\pi x/4)$ |
| 4 | Areas of crossed ellipses | $4ab\arcsin\big(b/\sqrt{a^2+b^2}\big)$ |
| 5 | Counting roots | (iii) infinitely many when $c=2$; (iv) always one |
| 6 | A tangent series | $1/\theta-\cot\theta$ |
| 7 | Flagpoles and Apollonius circles | centres collinear |
| 8 | Stock control | best order $X=pr/b$ |
| 9 | Rod on two strings | $T_A=3mgb/\sqrt{9b^2-8a^2}$ |
| 10 | Truck and trailer | $\pi\sqrt{lm/\lambda}+l/u$ |
| 11 | Exploding firework | $2uv/g$ or $(u^2+v^2)/g$ |
| 12 | Craps | $2/9$; conditional probability as a ratio of three-term sums |
| 13 | Collecting cards | about $n\ln n$ packets |
| 14 | Darts | $m=2$ |

### STEP III

| Q | Topic | Key answer |
|---|---|---|
| 1 | Integrals of sech | $(n-1)I_n=(n-2)I_{n-2}+\mathrm{sech}^{n-2}x\tanh x$ |
| 2 | Two quartics | $-2\pm\sqrt3,\,-3\pm2\sqrt2$; $\tfrac12(1\pm\sqrt{17}),\,-1\pm\sqrt5$ |
| 3 | Linked circles | linked |
| 4 | $(y')^2=4y$ | parabolas $(x-c)^2$; singular solution $y=0$ |
| 5 | Series for $\arcsin x$ | $\sum\binom{2n}{n}x^{2n+1}/(4^n(2n+1))$ |
| 6 | Composing rotations | equilateral $ABC$, $\theta=\pm2\pi/3$ |
| 7 | $S_3$, $Z_6$, $C_6$ | $S_3\not\cong Z_6$ |
| 8 | Four-square identity | $L_1,\ldots,L_4$ |
| 9 | Tautochrone bowl | $\pi\sqrt{k/2g}$; infinitely many collisions |
| 10 | Pilot in a wind | $\frac{v+w}{v-w}t$; $t+\frac{\sqrt2wd}{v^2-w^2}$ |
| 11 | Step-ladder with elastic tie | height $(9-\sqrt3)a/4$ |
| 12 | Two kinds of tennis | $p_Ap_B/(p_Ap_B+q_Aq_B)$ |
| 13 | Trapeze ropes | $\tanh(\lambda h/2)$ |
| 14 | Random triangle angles | $3k(2-3k)$ on $[1/3,1/2]$ |

## Rebuilding

```
make YEAR=1994
```
