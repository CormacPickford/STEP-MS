# 1991

| Paper | Question paper (official database) | Mark scheme | Checks |
|---|---|---|---|
| STEP II | [PDF](https://step.maths.org/sites/default/files/stepdbquestions/91/91-S2.pdf) · [LaTeX](https://step.maths.org/sites/default/files/stepdbquestions/91/91-S2.tex) · [mirror PDF](https://maths.org/step/sites/maths.org.step/files/stepdbquestions/91/91-S2.pdf) | [1991-S2-MS.pdf](1991-S2-MS.pdf) ([source](1991-S2-MS.tex)) | [verify_1991_S2.py](verify/verify_1991_S2.py): 106 checks, all pass |
| STEP III | [PDF](https://step.maths.org/sites/default/files/stepdbquestions/91/91-S3.pdf) · [LaTeX](https://step.maths.org/sites/default/files/stepdbquestions/91/91-S3.tex) · [mirror PDF](https://maths.org/step/sites/maths.org.step/files/stepdbquestions/91/91-S3.pdf) | [1991-S3-MS.pdf](1991-S3-MS.pdf) ([source](1991-S3-MS.tex)) | [verify_1991_S3.py](verify/verify_1991_S3.py): 90 checks, all pass |

## Grade boundaries

**Not published.** No grade boundaries for STEP II or III of this year were found in any official or secondary source searched (Cambridge Assessment / OCR documents, examiners' reports, the Hints and Answers booklets, Mathsaurus). None are invented here. See [GRADE-BOUNDARIES.md](../GRADE-BOUNDARIES.md); the CSV row says "not found".

## Sources searched

- **Official mark schemes:** none published for 1991, and no Freedom of Information release of them was found.
- **Expert solutions:** S. Siklos, *Advanced Problems in Mathematics* (Open Book Publishers, 2016, CC BY 4.0) solves
  **II Q5** as Problem 22, "Gregory's series (1991 Paper II)". Our scheme follows that solution's method (reduction
  formula, iteration, limit) and is labelled **adapted**; the marks, the explicit bound for $I_k\to0$ and the notes are
  ours. The book's only other 1991 problem (P21, "Melting snowballs") is from Paper I, which is out of scope.
  No 1991 Paper III question is in the book.
- So **II Q5 is adapted and every other 1991 scheme is self-generated**, each labelled as such.

## How the questions were read

This thread ran in a build environment whose network policy blocks `step.maths.org` and `maths.org`, with no browser
available. The papers were read from the database's **LaTeX source** (`91-S2.tex`, `91-S3.tex`) through a web-reading
tool. It returns each question's mathematics verbatim, as LaTeX fragments, and its wording in close paraphrase. Most
questions were also read sentence by sentence in verbatim quotation (II Q2, 10–13, 15, 16; III Q2–6, 9–14, 16), and
every doubtful formula was re-read. Every formula, condition and given answer the schemes use was checked against the
source text, but the prose was not compared character by character with the PDF.

The source is a retyped copy of the 1991 paper. Paper II has only cosmetic slips. Paper III has two misprints that
change the mathematics and two places where information is missing. Each is explained in the errata section of the
PDF, and the scheme says how to mark candidates who follow the printed text.

| Paper | Q | As printed in the database | Used in the scheme |
|---|---|---|---|
| II | 2, 15, 16 | "the equations of the asymptote"; "expection"; "instanetaneously", "The engineers decides" | cosmetic, no effect |
| III | 2 | condition $\frac{z_1-z_2}{z_2-z_3}=\frac{w_1-w_2}{w_1-w_3}$ (different denominators) | **False as printed** (fails for $w_i=z_i$). Correct: $\frac{z_1-z_2}{z_1-z_3}=\frac{w_1-w_2}{w_1-w_3}$, which is the stated determinant condition. |
| III | 10 | "Prove that $S_p=p^q$" | $S_p=q^p$ |
| III | 11 | diagram not available; label $P$ lost; "would round" | string leaves the **upper** side of the groove and runs up the slope to $Q$, the only geometry giving the stated $\mu\ge\frac13\tan\alpha$ (the lower side gives $\tan\alpha$) |
| III | 14 | spring on the ring $B$: other end not stated | the given reaction angle $\tan^{-1}\frac{13}{21}$ is possible only if the spring joins $B$ to the particle at $A$ (to $O$ it would be $\tan^{-1}\frac13$ for every $k$); this gives $k=6$. $OB$ is the same either way. |
| III | 6, 13, 16 | "not necessary through", "a room with has", "when $y$ is off" | cosmetic (necessarily; which; odd) |

Features a marker should know about, none a misprint: **II Q12**'s condition $pb<(n-p)c$ is sufficient but not
necessary for the string to stay taut; **II Q16** needs a whole-number $k$ ($k=9$ by normal approximation and exactly),
and in the half-day model the required $k$ is higher in the continuous sense but still 9 as a whole number; **III Q3**
has no maxima or minima at all (the function is strictly decreasing); **III Q4**'s path meets one sight line from $O_1$
on its backward extension.

## Per-question index

### STEP II

| Q | Topic | Provenance | Key answer |
|---|---|---|---|
| 1 | Quadratics that are multiples of squares | self | $\lambda=-1,-2$; $f=4(x+1)^2-(x+2)^2$, $g=2(x+1)^2-(x+2)^2$; $\alpha=-\frac{16}9$ |
| 2 | Tangents and asymptotes of a hyperbola | self | asymptotes via $t\approx3s-4$, $\frac13s-\frac43$; axes $x+y=0$, $y=x-2$ |
| 3 | A cyclic system of equations | self | $xyz+k=(k^2-1)z$ cyclically, so $k=\pm1$ |
| 4 | $\cos\frac{2\pi}5$ and $\cos\frac{2\pi}{17}$ | self | $y=-\frac12$; $z+z'=-\frac12$, $zz'=-1$ |
| 5 | Gregory's series | **adapted** (Siklos P22) | $I_{k+2}+I_k=\frac1{k+1}$; $\frac12\ln2$ and $\frac\pi4$ |
| 6 | Bounding integrals | self | bounds from exact integrals of $\frac{x}{(3-x^2/2)^2}$, $\frac{x^2}{(1-x^3/6)^2}$ |
| 7 | Two functional equations | self | $g=A\ln\frac u{u+1}$ ($B=0$, $A$ free); $f=C\ln x$ |
| 8 | Differential equations quadratic in $y'$ | self | $y=1-e^{-x}$; $y=2\ln\cosh\frac x2$ |
| 9 | A group of matrices mod 5 | self | order 80, non-abelian; 12 elements of order $\le2$, not a subgroup |
| 10 | The shadow of a vertical stick | self | line from Sun through tip meets $\mathbf r\cdot\mathbf n=a$ |
| 11 | Shells that explode on the way down | self | $\tan\alpha=\sqrt2$; distance increases throughout, so never nearer |
| 12 | Elastic string with an oscillating support | self | taut iff $c+\frac{bp}{n^2-p^2}(p\sin pt-n\sin nt)>0$ |
| 13 | A ring on a falling rod | self | (i) $N\equiv0$: slides at once; (ii) $\mu\tan\theta=\frac{3\alpha x^2+k^2+2xd}{xd-k^2}$ |
| 14 | Crossing a river aiming at $B$ | self | time $\frac{h}{v(1-\alpha^2)}$ |
| 15 | Expected walking distance | self | $\frac{(r-1)(m^2-1)}{3m}$; invigilator as given |
| 16 | Will the reservoir overflow? | self | $u=\frac{p^2V}{p^2+Q}$; $k=9$; half-days: higher (still 9 as a whole number) |

### STEP III

| Q | Topic | Provenance | Key answer |
|---|---|---|---|
| 1 | A telescoping sum and two series | self | $\frac76-\frac2{n+1}+\frac1{n+2}+\frac1{n+3}$; $-\frac3kx^k$ when $4\mid k$; $1+x^2-\frac12x^3+\frac56x^4$ |
| 2 | Similar triangles in the Argand diagram | self (corrected condition) | Vandermonde; $(z_1+z_2+z_3)\times$Vandermonde |
| 3 | A function built from moduli | self | strictly decreasing; inflection $(0,1)$; corner at $x=1$; $f^{-1}=2-\sqrt{5+x}$ etc. |
| 4 | A straight path observed from two points | self | $\frac{x-2a}2=\frac y{24}=\frac{z-3a}{35}$ |
| 5 | A closed loop from an ODE | self | $r=\sin2\theta-\sin3\theta$ |
| 6 | A hyperbolic rotation | self | $v'=v+u$; angle kept iff $v_1+v_2=-u$ |
| 7 | The log-sine integral | self | $-\frac\pi2\ln2$; $\int_0^{\pi/2}x\cot x=\frac\pi2\ln2$ |
| 8 | Binomial sums of cosines and sines | self | telescoping $2^kI_k$ |
| 9 | Two descriptions of an ellipse | self | origin of $E_2$ at the focus $(ae,0)$; $\frac\pi{64}(64-16e^2-3e^4)$ |
| 10 | Power sums of roots | self (corrected $q^p$) | $S_{n+m}=q^{n+m}-(n+m)q^mr$, $0\le m<n$ |
| 11 | A grooved cylinder held by a string | self (geometry inferred) | $\mu\ge\frac13\tan\alpha$; $\frac{39}{58}$ |
| 12 | A particle inside an elliptic tube | self | $5\sin^3\theta+12\sin\theta-8=0$, $\sin\theta\approx0.584$ |
| 13 | Bouncing off the ceiling | self | $D=4h\cos\alpha(1-2\sin\alpha+\sqrt{4\sin^2\alpha-1})$, max $4h(\sqrt2-1)$ at $\frac\pi4$ |
| 14 | Rotating rod, ring and spring | self (spring $B$–$A$ inferred) | $k=6$, $OB=\frac43a$, reaction on $B$ is $mg$ |
| 15 | Pairs in a hand of cards | self | $\frac{12(n-2)}{(2n-1)(2n-3)}$; $\binom nr\binom{n-r}{k-2r}2^{k-2r}/\binom{2n}k$ |
| 16 | A discrete joint distribution | self | $E(Y)=\frac{6a^2+4a+1}{8a+5}$ |

## Rebuilding

```
make YEAR=1991
```
