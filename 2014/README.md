# 2014

| Paper | Question paper (official database) | Mark scheme | Checks |
|---|---|---|---|
| STEP II | [PDF](https://step.maths.org/sites/default/files/stepdbquestions/14/14-S2.pdf) · [LaTeX](https://step.maths.org/sites/default/files/stepdbquestions/14/14-S2.tex) · [mirror PDF](https://maths.org/step/sites/maths.org.step/files/stepdbquestions/14/14-S2.pdf) | [2014-S2-MS.pdf](2014-S2-MS.pdf) ([source](2014-S2-MS.tex)) | [verify_2014_S2.py](verify/verify_2014_S2.py): 55 checks, all pass |
| STEP III | [PDF](https://step.maths.org/sites/default/files/stepdbquestions/14/14-S3.pdf) · [LaTeX](https://step.maths.org/sites/default/files/stepdbquestions/14/14-S3.tex) · [mirror PDF](https://maths.org/step/sites/maths.org.step/files/stepdbquestions/14/14-S3.pdf) | [2014-S3-MS.pdf](2014-S3-MS.pdf) ([source](2014-S3-MS.tex)) | [verify_2014_S3.py](verify/verify_2014_S3.py): 38 checks, all pass |

Each paper has 13 questions (8 pure, 3 mechanics, 2 probability and statistics); the six best answers count.

**The official STEP II scheme has a wrong final answer in Q5(ii).** Do not mark from the printed Cambridge answer; use
the corrected one (see Errata).

## Grade boundaries

Minimum raw mark for each grade (out of 120). Shown in each PDF too (box on the first page).

| Paper | S | 1 | 2 | 3 | Cumulative % at S / 1 / 2 / 3 | Source |
|---|---|---|---|---|---|---|
| II (9470) | 95 | 74 | 64 | 30 | 6.7 / 22.9 / 33.6 / 82.2 | primary: Cambridge Assessment, STEP Examiners' Report 2014 |
| III (9475) | 81 | 59 | 48 | 28 | 11.0 / 35.4 / 52.2 / 84.5 | primary: Cambridge Assessment, STEP Examiners' Report 2014 |

See [GRADE-BOUNDARIES.md](../GRADE-BOUNDARIES.md) and `data/grade-boundaries.csv`.

## Sources

All are in the STEP Support Programme's public Google Drive folder of past mark schemes
(<https://drive.google.com/drive/folders/1VSS27_SnSPK4-waM9CG3LGONno_hyZPt>).

- **Official mark scheme, Paper II** ("STEP 2 2014 Mark Scheme.pdf", 36 pages; "STEP II Mark Scheme 2014 all questions.pdf"
  has the same text): all 13 questions labelled **official**.
- **Official mark scheme, Paper III** ("STEP 3 2014 Mark Scheme.pdf", 22 pages; "STEP3 2014 mark-scheme.pdf" has the same
  text): all 13 questions labelled **official**.
- **Official STEP Solutions 2014** and **Examiners' Report 2014**: used as cross-checks and for marker notes.

The questions were read from the database's LaTeX source. Full working was written out for this project from the schemes.

## Errata

No transcription slip was found in the database papers. These are errors in the official schemes.

| Paper | Q | Point | Changes an answer? |
|---|---|---|---|
| II | 5 | Final curve in (ii) is wrong. Correct: (y+1)² + 4(x−2)(y+1) − (x−2)² = −5. The printed one does not pass through (1,1). | **yes** |
| II | 1 | Discriminant given as 8 sin α sin β; it is 4(1 − (sin α − sin β)²). | no |
| II | 2 | The counterexample algebra in (i) drops a factor n. f(x) = x is a direct counterexample. | no |
| II | 3 | Ends x² + y² = 1 for x² + y² = a². | typo |
| II | 7 | (iii) replaces the equation by \|2x−a−b\| = \|2x−c−d\|, a different equation. The count is still right. | no |
| II | 9 | The printed marks add to 19; one project mark (force diagram) makes 20. | marks |
| II | 12 | "F(t) = 0" for F(a) = 0; x for t in (v). | typo |
| III | 1, 2, 5, 7, 10 | Typos in the working (listed in the PDF). | no |
| III | 12 | Wrong limits of integration in (ii) and the substitution written backwards in (iii). | no |

## Per-question index

### STEP II

| Q | Topic | Provenance | Key answer |
|---|---|---|---|
| 1 | Three equal lengths in a triangle | official | linear iff α + β = 120°; x = √2 ± 1; 1/√3 |
| 2 | An integral inequality and π | official | π² ≤ 10; π ≤ 22/7 |
| 3 | Tangents at a fixed distance from O | official | lines y = mx ± a√(1+m²) or the circle |
| 4 | Substitutions u = k/x | official | 0; (π/2) ln b; π/(4a³) |
| 5 | Homogeneous differential equations | official | x² − 4xy − y² − 8x + 6y + 6 = 0 |
| 6 | A sine series that is never negative | official | Sₙ(x) ≥ 0 on [0, π] |
| 7 | Equations involving moduli | official | one solution, or infinitely many iff a + b = c + d |
| 8 | The greatest binomial coefficient | official | 7, 6; greatest value n iff b ≥ n |
| 9 | A lamina against a rough wall | official | d > (a + b tan φ)/(tan θ + tan φ) |
| 10 | The envelope of projectile paths | official | greatest distance u²/g |
| 11 | A ring on a rail | official | ẍ = −g tan α |
| 12 | Hazard functions | official | a/t²; Weibull density |
| 13 | The first repeated random integer | official | two series identities |

### STEP III

| Q | Topic | Provenance | Key answer |
|---|---|---|---|
| 1 | Power sums of the roots | official | S₂S₇ ≠ S₉ when r ≠ 0 |
| 2 | An integral by two substitutions | official | (π + 2 ln(√2+1))/(4√2) |
| 3 | Shortest distances to a parabola | official | p, or 2√(a(p−a)) |
| 4 | Two integral inequalities | official | J ≥ 0 for a < π/2 |
| 5 | Squares on a quadrilateral | official | square iff parallelogram |
| 6 | Inequalities by integrating twice | official | 1/cosh x < sin x / x < x / sinh x |
| 7 | A cyclic quadrilateral and vectors | official | a₁a₃(P₁P₃)² = a₂a₄(P₂P₄)² |
| 8 | Thinning the harmonic series | official | σ(n) < 80 |
| 9 | A projectile with linear resistance | official | β > α |
| 10 | Two particles and three springs | official | Y never returns |
| 11 | A particle on two rotating strings | official | mg < T_A ≤ mgh/√(h² − d²) |
| 12 | The exponential of a random variable | official | mode < median < mean |
| 13 | A game and its generating function | official | μⁿ/(1+μ)ⁿ⁺¹ |
