# 1995

| Paper | Question paper | Mark scheme | Checks |
|---|---|---|---|
| STEP II | [PDF](https://step.maths.org/sites/default/files/stepdbquestions/95/95-S2.pdf) · [LaTeX](https://step.maths.org/sites/default/files/stepdbquestions/95/95-S2.tex) · [mirror PDF](https://maths.org/step/sites/maths.org.step/files/stepdbquestions/95/95-S2.pdf) · [printed paper scan](https://pmt.physicsandmathstutor.com/download/Admissions/STEP/Papers/1995%20STEP%202.pdf) | [1995-S2-MS.pdf](1995-S2-MS.pdf) ([source](1995-S2-MS.tex)) | [verify_1995_S2.py](verify/verify_1995_S2.py): 59 checks, all pass |
| STEP III | [PDF](https://step.maths.org/sites/default/files/stepdbquestions/95/95-S3.pdf) · [LaTeX](https://step.maths.org/sites/default/files/stepdbquestions/95/95-S3.tex) · [mirror PDF](https://maths.org/step/sites/maths.org.step/files/stepdbquestions/95/95-S3.pdf) · [printed paper scan](https://pmt.physicsandmathstutor.com/download/Admissions/STEP/Papers/1995%20STEP%203.pdf) | [1995-S3-MS.pdf](1995-S3-MS.pdf) ([source](1995-S3-MS.tex)) | [verify_1995_S3.py](verify/verify_1995_S3.py): 45 checks, all pass |

## Grade boundaries

**Not published.** No grade boundaries for STEP II or III of this year were found in any official or secondary source searched. None are invented here. See [GRADE-BOUNDARIES.md](../GRADE-BOUNDARIES.md); the CSV row says "not found".

## Sources searched

- **Official mark schemes, hints or solutions:** none found for 1995, and no Freedom of Information release of any.
- **Expert solutions:** S. Siklos, *Advanced Problems in Mathematics* (Open Book Publishers, CC BY 4.0): its only 1995 question (P15) is from Paper I.
- **Cross-check only:** K. McNulty, *Beyond STEP* 1995 worked solutions (unvetted, single author). The answers compared agree; nothing was taken from it.
- **All 28 schemes are self-generated.** The mark allocations are our judgement, not Cambridge Assessment's.

## The papers and their errata

The database LaTeX was compared page by page with scans of the original printed papers. The schemes follow the printed papers.

| Paper | Q | Database (or first printing) | Used in the scheme |
|---|---|---|---|
| II | 6 | "$\alpha$ is a root of $z^6-1=0$" (false) | $z^7-1=0$, as printed |
| II | 9 | "explain why we must have $l\le d$" (false) | $l\ge d$, as printed |
| II | 7(ii) | the paper as first printed omitted $\frac1{16}$; a correction slip was issued | corrected formula (the database has it) |
| II | 1, 3, 9, 12 | "is $n$ is even", "states", "bards", missing "hits", "changes" | cosmetic |
| III | 13 | "wold" | cosmetic |

## Per-question index

### STEP II

| Q | Topic | Provenance | Key answer |
|---|---|---|---|
| 1 | Alternating sums from a geometric series | self | $A=B=\frac12$ |
| 2 | Painting fence posts | self | $r_{n+1}+r_n=2^{n-1}$; circle: $2^n+2(-1)^n$ |
| 3 | The Tour de Clochemerle | self | totals 24, 15, 13, 12, 11; Barthes last in stage 5 |
| 4 | Integrals of powers of sine | self | $nu_nu_{n-1}=\frac\pi2$, $nu_n^2\to\frac\pi2$ |
| 5 | Swim or run round a pool | self | swim if $k<\frac\pi2$, run if $k>\frac\pi2$, never both |
| 6 | Seventh roots of unity | self | $z^2+z+2=0$; sine sum $\frac{\sqrt7}2$ |
| 7 | Heron and a sphere in a hole | self | height $\sqrt{R^2-(s-a)(s-b)(s-c)/s}$ |
| 8 | Logistic growth with harvesting | self | $x\to2K$; harvested $x\to K+\alpha$ |
| 9 | A rod between two bars | self | $\mu\ge\frac{d\tan\alpha}{2l-d}$ |
| 10 | Three colliding spheres | self | $m_1=\frac{m_2(m_2+m_3)}{em_2-(1+e+e^2)m_3}$; velocity $u$ |
| 11 | Two particles with drag | self | separation $\to d+u/k$ |
| 12 | Duels with bread rolls | self | miss deliberately; $\frac{226}{475}$ |
| 13 | Overbooking | self | least $k$ with $P(R\le k)\ge A/B$ |
| 14 | Testing a hypothesis | self | both results should shake faith |

### STEP III

| Q | Topic | Provenance | Key answer |
|---|---|---|---|
| 1 | Three linear equations | self | unique iff $a(ab-1)\ne0$ |
| 2 | A reduction formula | self | $I_n=\frac{\pi a^{n+2}(2n+1)!}{4^{n+1}n!(n+2)!}$ |
| 3 | Damped oscillations | self | $\alpha=e^{-k\pi/\sqrt{1-k^2}}$ |
| 4 | Sums of cosines and sines | self | closed forms and bound |
| 5 | Maclaurin series | self | general term for $\sin^2(m\sin^{-1}x)$ |
| 6 | Loci of $z$ and $1/z$ | self | line $\mathrm{Im}=-\frac12$; circle $\lvert w+\frac12\rvert=\frac12$ |
| 7 | Which sets are groups? | self | (i), (iii), (iv), (vi); only (i) $\cong$ (iii) |
| 8 | A sphere through two circles | self | two necessary conditions |
| 9 | A loaded disc | self | $v^2_{max}=\frac{3\sqrt{10}}8gr$ |
| 10 | Range up an inclined plane | self | $\frac{u^2}{g(1+\sin\beta)}$ |
| 11 | A patrolling aircraft | self | $15(k+\sqrt2)/k$ minutes |
| 12 | Radially symmetric densities | self | Cauchy density |
| 13 | A noisy binary channel | self | $q\approx6.9\times10^{-7}$; $1/\sqrt2$ |
| 14 | Moment generating functions | self | $\frac{u^{2n-1}e^{-u}}{(2n-1)!}$ |

## Rebuilding

```
make YEAR=1995
```
