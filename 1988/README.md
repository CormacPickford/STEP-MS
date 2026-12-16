# 1988

| Paper | Question paper (official database) | Mark scheme | Checks |
|---|---|---|---|
| STEP II | [PDF](https://step.maths.org/sites/default/files/stepdbquestions/88/88-S2.pdf) · [LaTeX](https://step.maths.org/sites/default/files/stepdbquestions/88/88-S2.tex) · [mirror PDF](https://maths.org/step/sites/maths.org.step/files/stepdbquestions/88/88-S2.pdf) | [1988-S2-MS.pdf](1988-S2-MS.pdf) ([source](1988-S2-MS.tex)) | [verify_1988_S2.py](verify/verify_1988_S2.py): 74 checks, all pass |
| STEP III | [PDF](https://step.maths.org/sites/default/files/stepdbquestions/88/88-S3.pdf) · [LaTeX](https://step.maths.org/sites/default/files/stepdbquestions/88/88-S3.tex) · [mirror PDF](https://maths.org/step/sites/maths.org.step/files/stepdbquestions/88/88-S3.pdf) | [1988-S3-MS.pdf](1988-S3-MS.pdf) ([source](1988-S3-MS.tex)) | [verify_1988_S3.py](verify/verify_1988_S3.py): 54 checks, all pass |

## Grade boundaries

**Not published.** No grade boundaries for STEP II or III of this year were found in any official or secondary source searched (Cambridge Assessment / OCR documents, examiners' reports, the Hints and Answers booklets, Mathsaurus). None are invented here. See [GRADE-BOUNDARIES.md](../GRADE-BOUNDARIES.md); the CSV row says "not found".

## Sources searched

- **Official mark schemes:** none published for 1988. A web search found no Freedom of Information release of
  1988 schemes (the Cambridge University archive lists the 1970-1994 papers, not schemes).
- **Expert solutions:** S. Siklos, *Advanced Problems in Mathematics: Preparing for University* (Open Book
  Publishers, 2016 and 2019 editions, CC BY) has one 1988 question: Problem 75, "Random quadratics", which is
  II Q16 ([web chapter](https://books.openbookpublishers.com/10.11647/obp.0075/Chapters/P75.html)). Our scheme was
  written independently; its three answers (0.317, 0.485, 3.05) agree with that solution. No 1988 Paper III
  question appears in the book.
- So **every 1988 scheme is self-generated** and labelled as such.

## How the questions were read (please check)

`step.maths.org` and `maths.org` are blocked in the cloud environment this year was written in, so the papers'
LaTeX source could not be downloaded. The questions were read from a **text extraction of the database PDF on the
`maths.org/step` mirror**, which flattens fractions and superscripts. Every reading used is the only one consistent
with the rest of its question, and the answers are checked by computer, but the wording has **not** been compared
character by character with the PDF. The readings that needed judgement are listed below; if you have the PDF open,
a quick look at these would settle them.

| Paper | Q | Text as extracted | Reading used |
|---|---|---|---|
| II | 4 | "w² − 2x is real" | $w^2-2w$ is real (parallel to "$t^2-2t$ is imaginary"; $x$ is undefined at that point). The scheme notes how to mark the literal reading. |
| II | 6 | "f(x) = x(cosh x) 1 3 sinhx" | $x(\cosh x)^{1/3}/\sinh x$ (exactly what the third inequality is needed for) |
| II | 15 | "6mn − 4m² − 2n² + 3m + 2 over 2(m+1)²" | **Wrong as printed.** Correct: $(6mn-3m^2-2n^2+3m+2)/\bigl(2(m+1)^3\bigr)$; checked exhaustively |
| II | 16 | (i) "greater than 1/5" | $\tfrac15$, confirmed by Siklos P75 |
| III | 4 | "x = 1/2a (a² − x²)" | height $z$; hill a surface of revolution $z=(a^2-r^2)/(2a)$ (needed for a horizontal semicircular road) |
| III | 6 | "ε ≈ 3−1988 √3 2" | correct value $3^{-1988}/(2\sqrt3)=\tfrac12\sqrt3\cdot3^{-1989}$; the reading $3^{-1988}\sqrt3/2$ would be 3× too big |
| III | 8 | "show that A3 = (t1+t2+t3)² A1" | $A_2$ (no $A_3$ is defined) |
| III | 10 | "(n > 3)" | $n\ge3$ (extraction turns ⩾ into >); the result holds for all $n\ge3$ |
| III | 14 | "4a²θ̇² cos⁶θ + 2ga(1 − tan²θ) = V²" | $4a^2\dot\theta^2/\cos^6\theta+\dots$ (derived independently) |

## Per-question index

### STEP II

| Q | Topic | Provenance | Key answer |
|---|---|---|---|
| 1 | Partial fractions and series | self | $\lvert x\rvert>2$: $\sum_{n\ge2}(2^{n-1}-1)x^{-n}$ |
| 2 | A system of equations | self | $x+y+z=a$; with $y=z$ the last equation holds iff $x=y$ or $x=4y$ |
| 3 | Reciprocal and complementary roots | self | $c=1$ or $(b,c)=(0,-1)$; both: $b=-1,c=1$; cubic roots $-1,\tfrac12,2$ |
| 4 | Loci in the Argand diagram | self | parabola $y^2=4(1-x)$ plus half-line; $4q^2=p^3(p-4)$ |
| 5 | Products of tangents | self | $\sqrt7$; $n=9$: $3$; $n=11$: $-\sqrt{11}$ |
| 6 | Hyperbolic inequalities | self | $f'<0$; $f$ falls from 1 to 0 |
| 7 | Equal integrals | self | both final integrals $=\tfrac12 I$ |
| 8 | Aardvarks and buffaloes | self | ratios $1,\tfrac32$; regions split by $3b=2a$ |
| 9 | Covering a group by subgroups | self | Klein four-group |
| 10 | A paraboloid | self | $\mathbf q=-a^2\mathbf p/(2ap-a^2)$; area $ap^2/(2p-a)$ |
| 11 | String winding round a post | self | $t=L^2/(2av)$ |
| 12 | String through a hole | self | $t=\sqrt{l/g}\,\mathrm{arcosh}\,\frac{l}{l-d}$ |
| 13 | Lifting a row of books | self | $\lfloor 2\min(P,\mu Q)/W\rfloor$ |
| 14 | Rod on a rotating axle | self | $\omega^2=\frac{M-m}{M+m}\frac{g}{l\cos\alpha}$ |
| 15 | Totals of uniform marks | self | three-paper middle range $\frac{6mn-3m^2-2n^2+3m+2}{2(m+1)^3}$ |
| 16 | A random quadratic | self (Siklos P75 exists; answers agree) | 0.317, 0.485, 3.05 |

### STEP III

| Q | Topic | Provenance | Key answer |
|---|---|---|---|
| 1 | Curve sketch and integral bound | self | turning points $0,\pm\sqrt2$; $I\approx0.596$ |
| 2 | Difference equations | self | $v_n=\tfrac23(n+1)[(\tfrac12)^n-(-\tfrac14)^n]$ |
| 3 | A Möbius map | self | circle $\lvert w-1\rvert=1$; unit circle; real axis (minus $w=1$) |
| 4 | The king's road | self | $b=0$: straight over the summit |
| 5 | Financing a tunnel | self | $S_{T+m}=\{c[(1+k)^T-1](1+k)^m-d[(1+k)^m-1]\}/k$ |
| 6 | The 1988th derivative | self | $\tfrac12(3^{1988}\sin3x+\sin x)$; $\epsilon\approx3^{-1988}/(2\sqrt3)$ |
| 7 | Orthogonal functions | self | $\lambda=\omega/2$ |
| 8 | Tangent and normal triangles | self | normals concurrent iff $t_1+t_2+t_3=0$ |
| 9 | Element orders | self | $o(h)=31$ |
| 10 | Four greyhounds | self | $r=\lambda e^{-\theta\tan(\pi/n)}$ |
| 11 | Ladder against a smooth ramp | self | $1/\sqrt3$; $3\sqrt3/5$ |
| 12 | Oblique impact | self | $\sin^{-1}\frac{1+e}{3-e}$ |
| 13 | Goal kick into the wind | self | straight-line return to the goal-line |
| 14 | Bead on a parabolic wire | self | $V=2\sqrt{ag}$ |
| 15 | Shelf and trolley | self | $M(n)=\frac{n}{1+p}+\frac{p^2((-p)^n-1)}{(1+p)^2}$ |
| 16 | Drawing without replacement | self | $\mathrm{Var}\,X=\frac{nm(M-m)(M-n)}{M^2(M-1)}$ |
