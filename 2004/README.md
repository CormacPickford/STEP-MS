# 2004

| Paper | Question paper (official database) | Mark scheme | Checks |
|---|---|---|---|
| STEP II | [PDF](https://step.maths.org/sites/default/files/stepdbquestions/04/04-S2.pdf) · [LaTeX](https://step.maths.org/sites/default/files/stepdbquestions/04/04-S2.tex) · [mirror PDF](https://maths.org/step/sites/maths.org.step/files/stepdbquestions/04/04-S2.pdf) | [2004-S2-MS.pdf](2004-S2-MS.pdf) ([source](2004-S2-MS.tex)) | [verify_2004_S2.py](verify/verify_2004_S2.py): 93 checks, all pass |
| STEP III | [PDF](https://step.maths.org/sites/default/files/stepdbquestions/04/04-S3.pdf) · [LaTeX](https://step.maths.org/sites/default/files/stepdbquestions/04/04-S3.tex) · [mirror PDF](https://maths.org/step/sites/maths.org.step/files/stepdbquestions/04/04-S3.pdf) | [2004-S3-MS.pdf](2004-S3-MS.pdf) ([source](2004-S3-MS.tex)) | [verify_2004_S3.py](verify/verify_2004_S3.py): 84 checks, all pass |

Each 2004 paper has **14 questions** (8 pure, 3 mechanics, 3 probability and statistics).

## Grade boundaries

Minimum raw mark for each grade (out of 120: the six best answers count). Shown in each PDF too (box on the first page).

| Paper | S | 1 | 2 | 3 | Cumulative % at S / 1 / 2 / 3 | Source |
|---|---|---|---|---|---|---|
| II (9470) | 82 | 60 | 49 | 36 | not found | **unverified**: secondary source only (Mathsaurus) |
| III (9475) | 75 | 56 | 43 | 33 | not found | **unverified**: secondary source only (Mathsaurus) |

No official document with these figures could be reached for this year, so they come from one secondary table and are not independently checked. See [GRADE-BOUNDARIES.md](../GRADE-BOUNDARIES.md) for the sources and caveats and `data/grade-boundaries.csv` for the data.

## Sources searched

- **Official mark schemes:** none published for 2004, and no Freedom of Information release of them was found.
- **Hints and Answers (OCR, 2004):** the first year with a published solutions booklet (STEP I, II and III), on Physics & Maths
  Tutor's STEP page (`.../download/Admissions/STEP/Solutions-and-Reports/2004 Hints and Answers.pdf`). It is a 36-page **scanned
  image**; it was downloaded and read by OCR (tesseract), with every disputed formula checked against the page images. It gives
  worked hints and final answers for every Paper II and III question, but **no mark allocations** (despite OCR's generic "mark scheme"
  cover text).
  - **Paper II:** all 14 answers agree with these schemes. Its methods, warnings and marking points were added to the notes of
    Q1–5, 7–10, 12 and 14, which are now labelled **adapted**; Q6, Q11 and Q13 stay **self-generated** (agreement noted).
  - **Paper III:** every numerical and algebraic answer agrees. **One disagreement:** for Q9 the booklet says the hoop starts to turn
    in the *opposite* sense to the mouse; a moment calculation (in the scheme and `verify_2004_S3.py`) shows it turns in the *same*
    sense, and the scheme keeps that. Q2, 4, 7, 8 and 14 are labelled **adapted**; the rest stay **self-generated** (agreement noted).
  - Every point taken from the booklet has its own check in the verify scripts (lines marked "H&A").
- **Expert solutions:** S. Siklos, *Advanced Problems in Mathematics* (Open Book Publishers, 2016, CC BY) has no 2004 question.

## How the questions were read

The build environment's network policy blocks `step.maths.org`, and no browser was available, so the database's **LaTeX
source** (`04-S2.tex`, `04-S3.tex`) was read through a web-reading tool: every formula verbatim (three long displays in III Q1
and Q3 as faithful restatements, all confirmed by the checks), the instructions closely paraphrased, and the key phrases of
II Q9, Q10, Q13, Q14 and III Q4, Q9, Q10, Q12, Q13, Q14 verbatim. The copies of the original papers found online are scans, so
they could not be text-compared when the schemes were written. Later the database `.tex` files were fetched directly and the
scanned original papers were read by OCR; that settled the Q10 and Q14 points below.

Points a marker should know:

| Paper | Q | Point | Used in the scheme |
|---|---|---|---|
| II | 10 | **Transcription error:** the database prints the collision time as "(3 − √6)b + 1"; no b is defined. | The original paper prints (3 − √6)T + 1 (verified). |
| II | 14 | The original paper asks for P(at least one pudding has no sixpence); the database asks for the complement. | Either form accepted. |
| II | 9 | Hints and Answers proves it as tan(α + β) with β measured the other way. | The paper asks for tan(α − β); either stated convention accepted. |
| III | 9 | Hints and Answers gives the opposite direction of rotation to this scheme. | Scheme keeps its direction (moment argument); see the Q9 notes. |
| II | 10 | (ii) asks for "the energy lost due to friction" without saying whose. | 24 J for both particles (as Hints and Answers); 20 J for P alone accepted if labelled. |
| II | 14 | The model (each sixpence independently in each pudding with probability 1/3) is not stated. | Assumed; B1 for stating it. |
| II | 4, 9 | Diagrams are not in the source. | Geometry chosen to reproduce every printed result. |
| III | 9 | "What happens to the hoop" past 2 arctan μ: the mouse's subsequent motion is not specified. | Equilibrium lost and the hoop turns (plus direction). |
| III | 12 | e ≈ 2 72/100 means 2.72. | — |

## Per-question index

### STEP II

| Q | Topic | Provenance | Key answer |
|---|---|---|---|
| 1 | Three surd equations | adapted (2004 Hints and Answers) | (i) 0, 1, 4; (ii) 0, 1; (iii) 1, 4 |
| 2 | An inequality with \|x\| | adapted (2004 Hints and Answers) | α = 3: 1 < \|x\| < 2; $S=2\sqrt{\alpha^2-8}$ |
| 3 | Curve sketching | adapted (2004 Hints and Answers) | $y'=(x-2)^3(2x-1)(3x+2)$; max $(\frac12,\frac{243}{64})$ |
| 4 | A rod and a table round a corner | adapted (2004 Hints and Answers) | $\min(a\operatorname{cosec}\theta+b\sec\theta)$ at $\tan^3\theta=a/b$ |
| 5 | An integral equation | adapted (2004 Hints and Answers) | $f(t)=t-2\sin t$ |
| 6 | Resolving vectors | self (agrees with Hints and Answers) | $\mathbf p=4\mathbf a$; $\mathbf P=2\mathbf a$, $\mathbf R=\mathbf c+\frac72\mathbf a-\frac12\mathbf b$ |
| 7 | Interval bisection | adapted (2004 Hints and Answers) | $I_3=[\frac{9\pi}{16},\frac{5\pi}8]$ |
| 8 | $\dot x=(1-x^n)^{1/n}$ | adapted (2004 Hints and Answers) | $1-e^{-t}$; $\sin t$; $n=3$ reaches 1 before $\frac\pi2$ |
| 9 | A loaded hemisphere | adapted (2004 Hints and Answers) | $\tan\alpha=\frac{Mq+mr}{Mp}$, $\tan\beta=\frac{Mq-mr}{Mp}$ |
| 10 | Two particles on a rough slope | adapted (2004 Hints and Answers) | collide at $(3-\sqrt6)T+1$; 24 J |
| 11 | Two trains | self (agrees with Hints and Answers) | $v_A=\frac{64P^2}{81k^2}$, $v_B=\frac{16P^2}{9k^2}$ |
| 12 | A truncated density | adapted (2004 Hints and Answers) | $h=\sqrt{-\frac1a\ln\frac{1+e^{-a}}2}$; threshold ≈ 1.546 |
| 13 | Drawing balls for a reward | self (agrees with Hints and Answers) | $r=1$: $b/4$ (even), $(b^2-1)/(4b)$ (odd) |
| 14 | Sixpences in puddings | adapted (2004 Hints and Answers) | $r\ge6$; $\frac16$ |

### STEP III

| Q | Topic | Provenance | Key answer |
|---|---|---|---|
| 1 | Hyperbolic integrals | self (agrees with Hints and Answers) | $\int_1^\infty\frac{du}{1+u^4}=\frac{\pi-2\ln(1+\sqrt2)}{4\sqrt2}$ |
| 2 | A curve with a tangent asymptote | adapted (2004 Hints and Answers) | double root $x=-2$; tangent at $(-\frac12,-\frac92)$ |
| 3 | Bounds for Σ1/n² | self (agrees with Hints and Answers) | $\frac32<\sum\frac1{n^2}<\frac74$ |
| 4 | A chain of circles in a triangle | adapted (2004 Hints and Answers) | ratio $\frac{\pi}{4}(1+\sin^2\alpha)\cos\alpha$; α = π/4 gives 0.833 |
| 5 | Trigonometric equations | self (agrees with Hints and Answers) | (a) $\pi+\omega$, $\frac{3\pi}2+\omega$; (b) $\omega$, $2\omega$ |
| 6 | A quadratic recurrence | self (agrees with Hints and Answers) | $v_1=2$; period 4: 1, 2, 7, 2, … |
| 7 | An integral giving ln 2 | adapted (2004 Hints and Answers) | $\frac23<\ln2<\frac{17}{24}$ |
| 8 | A Bernoulli-type equation | adapted (2004 Hints and Answers) | $y^2=2x+Cx^2$, $C=-1,0,\frac12$ |
| 9 | A mouse in a hoop | self (disagrees with Hints and Answers on direction) | $u=\sqrt{ag}$; limit $\tan\frac\theta2=\mu$ |
| 10 | Two elastic strings | self (agrees with Hints and Answers) | $\frac{3\pi}4\sqrt{a/g}$ |
| 11 | Two repelling particles | self (agrees with Hints and Answers) | $z=\sqrt{4t^2-2t+1}$, $x_1=\frac{2t+1-z}3$ |
| 12 | Shirts and the Poisson approximation | self (agrees with Hints and Answers) | $P(N=0)=\frac38$ vs $e^{-1}$ (2%) |
| 13 | An endurance competition | self (agrees with Hints and Answers) | $P(\text{prize})=\frac{3p(1+p^2)}{(1+p)(1+p+p^2)}$ |
| 14 | Testing a standard deviation | adapted (2004 Hints and Answers) | $\sigma_1/\sigma_0\gtrsim31$ |

## Open work

- None for the Hints and Answers. The scanned original papers are now readable by OCR, so a full word-by-word comparison of the
  database `.tex` with the originals is possible; only II Q9, Q10 and Q14 and III Q12 were compared.
