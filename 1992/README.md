# 1992

| Paper | Question paper (official database) | Mark scheme | Checks |
|---|---|---|---|
| STEP II | [PDF](https://step.maths.org/sites/default/files/stepdbquestions/92/92-S2.pdf) · [LaTeX](https://step.maths.org/sites/default/files/stepdbquestions/92/92-S2.tex) · [mirror PDF](https://maths.org/step/sites/maths.org.step/files/stepdbquestions/92/92-S2.pdf) | [1992-S2-MS.pdf](1992-S2-MS.pdf) ([source](1992-S2-MS.tex)) | [verify_1992_S2.py](verify/verify_1992_S2.py): 55 checks, all pass |
| STEP III | [PDF](https://step.maths.org/sites/default/files/stepdbquestions/92/92-S3.pdf) · [LaTeX](https://step.maths.org/sites/default/files/stepdbquestions/92/92-S3.tex) · [mirror PDF](https://maths.org/step/sites/maths.org.step/files/stepdbquestions/92/92-S3.pdf) | [1992-S3-MS.pdf](1992-S3-MS.pdf) ([source](1992-S3-MS.tex)) | [verify_1992_S3.py](verify/verify_1992_S3.py): 56 checks, all pass |

## Grade boundaries

**Not published.** No grade boundaries for STEP II or III of this year were found in any official or secondary source
searched. None are invented here. See [GRADE-BOUNDARIES.md](../GRADE-BOUNDARIES.md); the CSV row says "not found".

## Sources searched

- **Official mark schemes, hints or solutions:** none found for 1992. The STEP Support Programme's "Mark schemes etc"
  folder starts at 1998.
- **Expert solutions:** S. Siklos, *Advanced Problems in Mathematics*: its contents list shows no 1992 question.
- **Cross-check only:** K. McNulty, *Beyond STEP* 1992 worked solutions (single author, not reviewed). Its answers and
  its reading of the misprints agree with ours. No text or method was taken from it.
- So **every 1992 scheme is self-generated**, and each is labelled as such.

The questions were read in full from the database's LaTeX source and compared with its PDFs.

## Errata in the database papers

| Paper | Q | As printed | Used in the scheme |
|---|---|---|---|
| II | 5 | matrix with rows $(w, x)$, $(y, x)$ | rows $(w, x)$, $(y, z)$ |
| II | 6 | $k_0x_0=\ln(2\sec x)$ | $\ln(2\sec x_0)$ |
| II | 10 | $0<x\le\frac12\pi$ | $0<\alpha\le\frac12\pi$ |
| III | 10 | $-\frac14\pi<\theta<\frac14\theta$ | upper limit $\frac14\pi$ |
| III | 14 | "find $\dot\theta$ in terms of $\theta$, $\lambda$ and $a$" | the answer also needs $V$ |
| III | 15 | second formula "if $r\ge a$" | valid for $a\le r\le a\sqrt2$ |

## Per-question index

### STEP II

| Q | Topic | Provenance | Key answer |
|---|---|---|---|
| 1 | Six limits | self | $1,0,0,1,\frac2\pi,\frac12$ |
| 2 | A Clairaut equation | self | $y=mx-\cosh m$; $y=x\,\mathrm{arsinh}\,x-\sqrt{1+x^2}$ |
| 3 | A circle rolling inside a circle | self | astroid; area $6\pi$ |
| 4 | An operator obeying the product rule | self | it is differentiation |
| 5 | The group of determinant-1 matrices (misprint corrected) | self | only $-I$ has order 2; order 3 iff trace $-1$ |
| 6 | $kx=\ln(2\sec x)$ | self | $x_0\approx0.91$, $k_0\approx1.30$ |
| 7 | Cubics with a repeated root | self | shift $x=y+p/3$ |
| 8 | Three integrals | self | see PDF |
| 9 | A plane and the triple product | self | cyclic symmetry |
| 10 | Argand loci and a cyclic quadrilateral | self | arcs of one circle; $w$ real and negative |
| 11 | Throwing a wallet up a cliff | self | $V^2\ge g(2h+d)$ |
| 12 | Wheels and an elastic string | self | 0, 1 or 2 equilibria, never more |
| 13 | Particles on a table | self | $\mu<b/(2d-b)$ |
| 14 | Three pulleys | self | $T=\frac{4m_1m_2m_3g}{m_2m_3+m_1m_3+4m_1m_2}$ |
| 15 | A symmetric random walk | self | greatest at $s=6,8$ ($21/64$) |
| 16 | Toffees and mints | self | ratio of two binomial terms |

### STEP III

| Q | Topic | Provenance | Key answer |
|---|---|---|---|
| 1 | Two series expansions | self | $\ln2+\frac x2+\frac{x^2}8-\frac{x^4}{192}$; $1-\frac{13}6x^2+\frac{1327}{360}x^4$ |
| 2 | Powers of $I+aJ$ | self | $p_k=\frac12[(1+2a)^k-1]$ |
| 3 | A circle and $x=t^2$, $y=t^3$ | self | no other real intersections |
| 4 | Orthogonal trajectories | self | $3x^2=2y^3-3y^2+8$ |
| 5 | A tetrahedron | self | $D=(-6,-2,4)$ or $(10,2,0)$ |
| 6 | Integrals of $x\sin^2nx/\sin^2x$ | self | $I_n=n\pi^2/2$ |
| 7 | Concurrency in a parallelogram | self | proof |
| 8 | Sums of $\cot^2$, $\tan^2$, $\mathrm{cosec}^2$ | self | proof |
| 9 | Tangents and diameters of an ellipse | self | proof |
| 10 | A rose loop and an ellipse (misprint corrected) | self | areas $2\pi a^2$ |
| 11 | A particle and a moving barrier | self | speed $\frac{11}4V$ |
| 12 | A particle in a sliding bowl | self | $R=\frac{2mg\sin\theta(9-\sin^2\theta)}{(3-\sin^2\theta)^2}$ |
| 13 | Disc, string and particle | self | proof |
| 14 | String unwinding from a disc | self | $T(\pi)=\frac{mV^2}{\pi a}e^{-3\lambda\pi^2/2}$ |
| 15 | A goat in a square field | self | median $a\sqrt{2/\pi}$; $\frac23-\frac{\sqrt3}{2\pi}$ |
| 16 | Misprints | self | unspotted count is Poisson |

## Rebuilding

```
make YEAR=1992
```
