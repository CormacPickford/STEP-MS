# 2001

| Paper | Question paper (official database) | Mark scheme | Checks |
|---|---|---|---|
| STEP II | [PDF](https://step.maths.org/sites/default/files/stepdbquestions/01/01-S2.pdf) · [LaTeX](https://step.maths.org/sites/default/files/stepdbquestions/01/01-S2.tex) · [mirror PDF](https://maths.org/step/sites/maths.org.step/files/stepdbquestions/01/01-S2.pdf) | [2001-S2-MS.pdf](2001-S2-MS.pdf) ([source](2001-S2-MS.tex)) | [verify_2001_S2.py](verify/verify_2001_S2.py): 84 checks, all pass |
| STEP III | [PDF](https://step.maths.org/sites/default/files/stepdbquestions/01/01-S3.pdf) · [LaTeX](https://step.maths.org/sites/default/files/stepdbquestions/01/01-S3.tex) · [mirror PDF](https://maths.org/step/sites/maths.org.step/files/stepdbquestions/01/01-S3.pdf) | [2001-S3-MS.pdf](2001-S3-MS.pdf) ([source](2001-S3-MS.tex)) | [verify_2001_S3.py](verify/verify_2001_S3.py): 77 checks, all pass |

Each 2001 paper has **14 questions** (8 pure, 3 mechanics, 3 probability and statistics).

## Grade boundaries

Minimum raw mark for each grade (out of 120: the six best answers count). Shown in each PDF too (box on the first page).

| Paper | S | 1 | 2 | 3 | Cumulative % at S / 1 / 2 / 3 | Source |
|---|---|---|---|---|---|---|
| II (9470) | 85 | 62 | 47 | 32 | not found | **unverified**: secondary source only (Mathsaurus) |
| III (9475) | 77 | 59 | 46 | 32 | not found | **unverified**: secondary source only (Mathsaurus) |

No official document with these figures could be reached for this year, so they come from one secondary table and are not independently checked. See [GRADE-BOUNDARIES.md](../GRADE-BOUNDARIES.md) for the sources and caveats and `data/grade-boundaries.csv` for the data.

## Sources searched

- **Official mark schemes:** none published for 2001, and no Freedom of Information release of them was found.
- **Hints and Answers (UCLES/OCR, by S. Siklos, dated 11 November 2001):** brief hints and final answers for STEP I, II and III,
  **no mark allocations**. Scanned copy (page images in a Word file, `2001.docx`) in the STEP Support Programme's public
  ["Mark schemes etc" folder](https://drive.google.com/drive/folders/1VSS27_SnSPK4-waM9CG3LGONno_hyZPt)
  ([file](https://drive.google.com/file/d/1gFVD8Th4KksGw1f25NngwdDC14FUYzTi/view)), linked from step.maths.org/questions. It was
  found after these schemes were written (December 2026), read from the page images, and every Paper II and III answer compared:
  - **Paper II:** all 14 answers agree. The scan's page 2 is cut off at the bottom, losing part of Q5 (the C₁ sketch); what
    survives agrees. Its calculus route to the Q10 minimum was added to that question's notes, now labelled **adapted**; the rest
    stay **self-generated** (agreement noted). Two slips in the booklet that do not affect answers: Q7 says "i.e. −arctan(2+√3)"
    for the angle π − arctan(2+√3) = 7π/12 that it actually uses, and Q14's last line has b for p.
  - **Paper III:** all 14 answers agree; nothing in it changes the marking, so all stay **self-generated**. Slips: Q3(ii) says
    "greater than 1 in magnitude" for "less" (corrected by hand on the scan); Q10 also lists u = 0, which the question excludes.
  - The booklet's key steps have their own checks in the verify scripts (lines marked "H&A").
- **Expert solutions:** S. Siklos, *Advanced Problems in Mathematics* (Open Book Publishers, 2016, CC BY) solves
  **II Q5** (Problem 50, "More curve sketching") and **II Q12** (P69, "Lottery"). Our schemes were written independently;
  every answer agrees with the book's. The book's other 2001 problems (P17, P18, P20, P51, P64, P68) are from Paper I. No
  2001 Paper III question is in the book.

## How the questions were read

The build environment's network policy blocks `step.maths.org`, and no browser was available, so the database's **LaTeX
source** (`01-S2.tex`, `01-S3.tex`) was read through a web-reading tool: verbatim sentences for II Q1–3 and Q8–11, and
every formula verbatim (with equation tags) plus close paraphrase of the instructions for the rest. The key data of every
question were also compared with a text extraction of a copy of the original paper; they agree. No transcription error
affecting the mathematics was found.

Points a marker should know (not misprints):

| Paper | Q | Point | Used in the scheme |
|---|---|---|---|
| II | 1 | The "first neglected term" gives an error of 2.08×10⁻⁷ in √11; the true error is 2.10×10⁻⁷. | Both are 2×10⁻⁷ to 1 s.f., as intended. |
| II | 4 | The second part's g has P = Q = 1, R = −1, for which the first part's condition fails. | By design: that is why g has other roots. |
| II | 9 | "Energy expended in reaching this height" is the work against the total force F. | A candidate who reads it as work against air resistance only, and says so, keeps the marks. |
| III | 4 | f is asked for only on [−1, 1] and x ≥ 1. | The sketch also needs f = −π − 2 tan⁻¹x for x ≤ −1 (oddness). |
| III | 8 | The image of the circle (*) under w = 2/z is a line (the circle passes through 0). | Line u − v = 1; (**) maps to the half-line v < 0. |

## Per-question index

### STEP II

| Q | Topic | Provenance | Key answer |
|---|---|---|---|
| 1 | Binomial approximations to surds | self (agrees with Hints and Answers) | error ≈ 2×10⁻⁷; √1111 ≈ 799959999/24000000 |
| 2 | Sums with integer parts | self (agrees with Hints and Answers) | $S_N=1-2^{2-N}+3\cdot2^{-2N}\to1$ |
| 3 | Diagonals of a cuboid | self (agrees with Hints and Answers) | $R=\lambda/(2+3\lambda)$; $R\ge\frac14\iff\lambda\ge2$ |
| 4 | Zeros of trigonometric sums | self (agrees with Hints and Answers) | largest root $\frac\pi2-\frac\pi{3n}$ ($n$ even), $\frac\pi2-\frac\pi{6n}$ ($n$ odd) |
| 5 | Two curves from their gradients | self (agrees with Hints and Answers; Siklos P50) | $y=\frac12x^2e^{-x^2}$; other point $(-1,\frac12e^{-1})$; $k\approx0.203$ |
| 6 | Integrals with inverse tangents | self (agrees with Hints and Answers) | (i) $\frac\pi{16}-\frac16$; (ii) $\frac\pi{32}-\frac1{12}$ |
| 7 | A regular 12-gon in the Argand diagram | self (agrees with Hints and Answers) | $S=(3+\sqrt3)(1+i)$; rotation $\frac{7\pi}{12}$ |
| 8 | A periodic coefficient | self (agrees with Hints and Answers) | $y(n)=e^{-nF(1)}\to0$ |
| 9 | Air resistance from an energy law | self (agrees with Hints and Answers) | resistance $\frac12\beta v^2$; downward $g(1-e^{-\beta y})$ |
| 10 | Two particles and a wall | adapted (2001 Hints and Answers) | KE − mu²/27 = mu²(k−5)²/(54(1+k)²) |
| 11 | A two-stage missile | self (agrees with Hints and Answers) | condition equivalent to $v_e>(c^2-v^2)/2c$, $c=gD/u-v$ |
| 12 | A lottery syndicate | self (agrees with Hints and Answers; Siklos P69) | most probable 3 winning tickets; share $\frac{5(1-e^{-2.8})}{14}W$ |
| 13 | Lifetimes of light bulbs | self (agrees with Hints and Answers) | $\alpha\approx2$, $k\approx1/2400$; probability $\frac12$ |
| 14 | Combining two coins | self (agrees with Hints and Answers) | min Var T $=\frac{p(1-p)(1-2p)}{3-4p}$ |

### STEP III

| Q | Topic | Provenance | Key answer |
|---|---|---|---|
| 1 | Maclaurin series of arsinh x | self (agrees with Hints and Answers) | next term $-\frac5{112}x^7$ |
| 2 | Area between two hyperbolas | self (agrees with Hints and Answers) | $\frac{72}5\ln2$ |
| 3 | Roots of a quadratic and the (b, c) plane | self (agrees with Hints and Answers) | (ii) $c\le\frac14b^2$, $c>\lvert b\rvert-1$ |
| 4 | The function $\sin^{-1}\frac{2x}{1+x^2}$ | self (agrees with Hints and Answers) | range of g $[-1,1]$; corners at $(\pm1,\pm\frac\pi2)$ |
| 5 | Normals to a parabola | self (agrees with Hints and Answers) | $27ak^2=4(h-2a)^3$, $h>2a$ |
| 6 | Orthocentre, centroid and circumcentre | self (agrees with Hints and Answers) | $HG:GK=2:1$ |
| 7 | Orthogonal trajectories | self (agrees with Hints and Answers) | $y^2=\ln x-\frac12x^2+\frac32$ |
| 8 | Loci and an inversion | self (agrees with Hints and Answers) | line $u-v=1$; (**) → half-line $v<0$ |
| 9 | A plank slipping over two beams | self (agrees with Hints and Answers) | SHM, time $\pi\sqrt{d/(g(\mu_2-\mu_1)\cos\alpha)}$ |
| 10 | Relative velocity of three ships | self (agrees with Hints and Answers) | $u=v_1+v_2$ in the special case |
| 11 | A cylinder with a particle and a hanging weight | self (agrees with Hints and Answers) | $\max\frac{1-\cos\theta}\theta=\sin\alpha$, $\alpha\approx2.331$ |
| 12 | Drawing balls from a bag | self (agrees with Hints and Answers) | $\frac{bw}{w+1}$; $b\sum_{r=1}^w\frac1r$ |
| 13 | Races between coin sequences | self (agrees with Hints and Answers) | $\frac23$, $\frac34$, $\frac23$, $\frac34$ (non-transitive) |
| 14 | Sample variance of two uniforms | self (agrees with Hints and Answers) | $\frac2{\sqrt3}-\frac13\approx0.8$ |
