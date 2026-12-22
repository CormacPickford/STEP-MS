# 2011

| Paper | Question paper (official database) | Mark scheme | Checks |
|---|---|---|---|
| STEP II | [PDF](https://step.maths.org/sites/default/files/stepdbquestions/11/11-S2.pdf) · [LaTeX](https://step.maths.org/sites/default/files/stepdbquestions/11/11-S2.tex) · [mirror PDF](https://maths.org/step/sites/maths.org.step/files/stepdbquestions/11/11-S2.pdf) | [2011-S2-MS.pdf](2011-S2-MS.pdf) ([source](2011-S2-MS.tex)) | [verify_2011_S2.py](verify/verify_2011_S2.py): 56 checks, all pass |
| STEP III | [PDF](https://step.maths.org/sites/default/files/stepdbquestions/11/11-S3.pdf) · [LaTeX](https://step.maths.org/sites/default/files/stepdbquestions/11/11-S3.tex) · [mirror PDF](https://maths.org/step/sites/maths.org.step/files/stepdbquestions/11/11-S3.pdf) | [2011-S3-MS.pdf](2011-S3-MS.pdf) ([source](2011-S3-MS.tex)) | [verify_2011_S3.py](verify/verify_2011_S3.py): 54 checks, all pass |

Each paper has 13 questions (8 pure, 3 mechanics, 2 probability and statistics); the six best answers count.

## Grade boundaries

Minimum raw mark for each grade (out of 120). Shown in each PDF too (box on the first page).

| Paper | S | 1 | 2 | 3 | Cumulative % at S / 1 / 2 / 3 | Source |
|---|---|---|---|---|---|---|
| II (9470) | 83 | 62 | 49 | 29 | 10.0 / 30.9 / 52.8 / 85.3 | primary: Cambridge Assessment, STEP Examiners' Report 2011 |
| III (9475) | 91 | 65 | 52 | 30 | 14.9 / 39.7 / 57.8 / 85.6 | primary: Cambridge Assessment, STEP Examiners' Report 2011 |

See [GRADE-BOUNDARIES.md](../GRADE-BOUNDARIES.md) for caveats and `data/grade-boundaries.csv` for the data.

## Sources searched

- **Official mark scheme, Paper II: found and used.** *STEP 2 2011 Mark Scheme* (14 typed pages), in the STEP Support
  Programme's public Google Drive folder of past schemes
  (<https://drive.google.com/drive/folders/1VSS27_SnSPK4-waM9CG3LGONno_hyZPt>). Read page by page as images. Every mark and
  mark type in the Paper II scheme comes from it, so all 13 questions are labelled **official**. The scheme gives outline
  working; the full working shown was written for this project.
- **Official mark scheme, Paper III: none found.** The same folder (complete listing checked) and the Drive's "Step 3 papers to
  2018" folder have none. A web search turned up only a private tuition site's pages titled "mark scheme" (nextstepmaths.com);
  the two opened are recent retypings of the solutions booklet with no marks, and were not used. Paper III is therefore
  **adapted** from the official Solutions booklet, and its mark allocations are this project's.
- **Official STEP Solutions 2011 (Cambridge Assessment, 62 pages):** Paper II hints and answers on pp. 46–55, Paper III on
  pp. 56–61. In the Drive folder ("Final STEP solutions.pdf") and on Physics & Maths Tutor:
  `https://pmt.physicsandmathstutor.com/download/Admissions/STEP/Solutions-and-Reports/2011 Solutions.pdf`.
  All 26 final answers agree with these schemes.
- **Official STEP Examiners' Report 2011:** comments on every question and the grade boundaries. In the Drive folder and on
  Physics & Maths Tutor (`.../2011 Examiners' Report.pdf`).

## How the questions were read

The database's LaTeX source (`11-S2.tex`, `11-S3.tex`) was downloaded directly from step.maths.org. No transcription slip that
matters was found.

## Points a marker should know

| Paper | Q | Point | Used in the scheme |
|---|---|---|---|
| II | 2 | **Official scheme slip:** for z = 6 it lists (4z³ − k²)/3 as 88; it is 464/3. | Corrected. |
| II | 4 | The scheme gives α = 6°, 66° (and 45°). 42° and 78° also follow from the same "hence" argument. | Project note: accept any two of 6°, 42°, 66°, 78°. |
| II | 5 | **Official scheme slip:** "2ab cos θ = −3a²" should be −3b². | Corrected. |
| II | 8 | **Official scheme slip:** its final sum adds the area under the lower arc instead of subtracting it; π³/6 is right. A sign slip in one by-parts term has no effect. No marks are given for the sketch. | Corrected. |
| II | 9 | The case ½ < e < 1 omits e = 1. | Included. |
| III | 13 | The mode is non-unique when n divides (k+1)b **and** 0 < b < n; the booklet omits the second condition. | Condition added; not penalised if absent. |
| III | 7 | (iii) needs A, B, C, D > 0 before writing A = √(A²). | One E mark. |

## Per-question index

### STEP II

| Q | Topic | Provenance | Key answer |
|---|---|---|---|
| 1 | Graphs and surd equations | official | x = 1; x = −(2/5)(1 + √11) |
| 2 | Sums of two cubes | official | 20 = (1/7)³ + (19/7)³; 19 = (1/3)³ + (8/3)³ = (3/2)³ + (5/2)³ |
| 3 | Increasing functions and inequalities | official | tan x arctan x ≥ x² |
| 4 | Trigonometric equations | official | α = 6°, 66° (also 42°, 78°) |
| 5 | Reflections with vectors | official | μ = λ + 1; cos AOB = −√(3/8) |
| 6 | A family of integrals | official | f′fⁿ⁺¹/(n+1) − kfⁿ⁺³/((n+1)(n+3)) |
| 7 | Sequences built from 1 ± √2 | official | difference 2 (n even), 0 (n odd) |
| 8 | The involute of a circle | official | t₀ = π/2; area swept π³/6 |
| 9 | Two particles and a wall | official | v_A = (1 − e)u, v_B = (1 + 2e)u |
| 10 | Two linked projectiles | official | tan θ = 2 |
| 11 | A particle on three strings | official | T = W/√3, U = √6W/5, V = W/5 |
| 12 | A match of three-point games | official | w = (1 − p²)/(2 − p); k = 7/5 |
| 13 | Measures of skewness | official | D = 2 − √5; P = 6√2 − 9 |

### STEP III

| Q | Topic | Provenance | Key answer |
|---|---|---|---|
| 1 | Linear differential equations | adapted (2011 Solutions) | y = x² + 1 + Ax + Be⁻ˣ |
| 2 | Rational roots of monic polynomials | adapted (2011 Solutions) | roots must be integers |
| 3 | Solving a cubic as a sum of two cubes | adapted (2011 Solutions) | x = 2(2 − c)/(1 − c), c³ = 2 |
| 4 | Young's inequality | adapted (2011 Solutions) | equality iff b = f(a) |
| 5 | Areas traced by a moving rod | adapted (2011 Solutions) | πab |
| 6 | Four equal integrals | adapted (2011 Solutions) | T = U = V = X |
| 7 | Powers of √(a+1) + √a | adapted (2011 Solutions) | √(N+1) + √N |
| 8 | A Möbius map | adapted (2011 Solutions) | circles, a semicircle and a half-line |
| 9 | Two particles on a cylinder | adapted (2011 Solutions) | 15 cos β + 6 sin β = 10 |
| 10 | An elastic string | adapted (2011 Solutions) | π/ω + a/u |
| 11 | A disc on vertical strings | adapted (2011 Solutions) | a²ω²/4g = b − √(b² − 4a² sin²(θ/2)) |
| 12 | A random sum | adapted (2011 Solutions) | (1 + t)/(3 − t); 4/3^(r+1) |
| 13 | Most probable number of black balls | adapted (2011 Solutions) | ⌊(k+1)b/n⌋; ⌊(k+1)(b+1)/(n+2)⌋ |

## Open work

- If an official 2011 Paper III mark scheme turns up (e.g. through an FOI request to Cambridge University Press & Assessment),
  replace the Paper III allocations with it and relabel it official.
