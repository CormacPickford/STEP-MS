# 2009

| Paper | Question paper (official database) | Mark scheme | Checks |
|---|---|---|---|
| STEP II | [PDF](https://step.maths.org/sites/default/files/stepdbquestions/09/09-S2.pdf) · [LaTeX](https://step.maths.org/sites/default/files/stepdbquestions/09/09-S2.tex) · [mirror PDF](https://maths.org/step/sites/maths.org.step/files/stepdbquestions/09/09-S2.pdf) | [2009-S2-MS.pdf](2009-S2-MS.pdf) ([source](2009-S2-MS.tex)) | [verify_2009_S2.py](verify/verify_2009_S2.py): 69 checks, all pass |
| STEP III | [PDF](https://step.maths.org/sites/default/files/stepdbquestions/09/09-S3.pdf) · [LaTeX](https://step.maths.org/sites/default/files/stepdbquestions/09/09-S3.tex) · [mirror PDF](https://maths.org/step/sites/maths.org.step/files/stepdbquestions/09/09-S3.pdf) | [2009-S3-MS.pdf](2009-S3-MS.pdf) ([source](2009-S3-MS.tex)) | [verify_2009_S3.py](verify/verify_2009_S3.py): 54 checks, all pass |

Each paper has **13 questions** (8 pure, 3 mechanics, 2 probability and statistics); the six best answers count.

## Grade boundaries

Minimum raw mark for each grade (out of 120). Shown in each PDF too (box on the first page).

| Paper | S | 1 | 2 | 3 | Cumulative % at S / 1 / 2 / 3 | Source |
|---|---|---|---|---|---|---|
| II (9470) | 98 | 71 | 61 | 39 | 9.1 / 29.6 / 47.3 / 80.9 | primary: Cambridge Assessment, STEP Examiners' Report 2009 |
| III (9475) | 95 | 67 | 55 | 38 | 14.2 / 45.8 / 62.9 / 89.2 | primary: Cambridge Assessment, STEP Examiners' Report 2009 |

See [GRADE-BOUNDARIES.md](../GRADE-BOUNDARIES.md) and `data/grade-boundaries.csv`.

## Sources

All four are in the STEP Support Programme's public Google Drive folder of past schemes
(<https://drive.google.com/drive/folders/1VSS27_SnSPK4-waM9CG3LGONno_hyZPt>), and none is on Cambridge's website:

- **"STEP 2 2009 Mark Scheme.pdf"**: the official Paper II mark scheme (17 typed pages, text PDF). Every mark, mark type,
  alternative and marker note in the Paper II scheme comes from it, so **all 13 Paper II questions are labelled official**.
  The scheme gives outline working; the full working shown was written for this project and checked by computer.
- **"STEP 3 2009 Mark Scheme.pdf"**: the official Paper III mark scheme (21 pages). Every mark comes from it, so **all 13 Paper III
  questions are labelled official**. Every page was read as an image, because the equations do not all survive text extraction.
- **"STEP 2009 Solutions.pdf"** and **"STEP 2009 Examiners Report.pdf"** (22 pages): cross-checks. **Every final answer in both
  schemes agrees with the Solutions booklet.** The report's comments are summarised in the notes to each question.

## Errata and slips

- **Paper II Q11, misprint on the paper sat:** a late change left (n+1) out of the denominator of the given formula for X. The
  database source is corrected. The report says how markers treated it (recorded in the scheme).
- **Paper III Q12, slip in the official scheme:** P(Yᵢ = r) printed as (1/2)^(r−1); it is (1/2)^(r+1). Corrected.
- **Paper III Q9:** the official scheme's last range argument is incomplete; a complete one is given.
- Minor points in the Paper III scheme (Q3, Q5, Q6, Q8) are noted under those questions.
- No transcription slip that matters was found in either database source.

## Per-question provenance

| Q | STEP II topic | STEP II | STEP III topic | STEP III |
|---|---|---|---|---|
| 1 | A rectangle from two curves | official | Two chords of a circle | official |
| 2 | Stationary points of a^sin(πe^x) | official | A series solution of a differential equation | official |
| 3 | Exact values of tangents | official | The function t/(e^t − 1) | official |
| 4 | A polynomial with repeated factors | official | Laplace transforms | official |
| 5 | Nested square roots | official | Power sums of three numbers | official |
| 6 | Sum of reciprocal Fibonacci numbers | official | Ptolemy's theorem from complex numbers | official |
| 7 | Integrals by recognising a derivative | official | Derivatives of 1/(1+x²) | official |
| 8 | A line through a fixed point | official | Integrals of x^m (ln x)^n and x^x | official |
| 9 | Centre of mass of a tank | official | Two trajectories through the same point | official |
| 10 | Simultaneous collisions on two axes | official | A particle dropped onto a spring | official |
| 11 | A train at maximum power | official | A comet gathering dust | official |
| 12 | A half-normal distribution | official | Coin-tossing chains and a generating function | official |
| 13 | Repair costs for two rockets | official | Random points on a circle | official |

The official scheme's marks for Paper II Q6(ii) are given there as "suggested".
