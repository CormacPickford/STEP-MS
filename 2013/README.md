# 2013

| Paper | Question paper (official database) | Mark scheme | Checks |
|---|---|---|---|
| STEP II | [PDF](https://step.maths.org/sites/default/files/stepdbquestions/13/13-S2.pdf) · [LaTeX](https://step.maths.org/sites/default/files/stepdbquestions/13/13-S2.tex) · [mirror PDF](https://maths.org/step/sites/maths.org.step/files/stepdbquestions/13/13-S2.pdf) | [2013-S2-MS.pdf](2013-S2-MS.pdf) ([source](2013-S2-MS.tex)) | [verify_2013_S2.py](verify/verify_2013_S2.py): 63 checks, all pass |
| STEP III | [PDF](https://step.maths.org/sites/default/files/stepdbquestions/13/13-S3.pdf) · [LaTeX](https://step.maths.org/sites/default/files/stepdbquestions/13/13-S3.tex) · [mirror PDF](https://maths.org/step/sites/maths.org.step/files/stepdbquestions/13/13-S3.pdf) | [2013-S3-MS.pdf](2013-S3-MS.pdf) ([source](2013-S3-MS.tex)) | [verify_2013_S3.py](verify/verify_2013_S3.py): 46 checks, all pass |

Each paper has 13 questions (8 pure, 3 mechanics, 2 probability and statistics); the six best answers count.

## Grade boundaries

Minimum raw mark for each grade (out of 120). Shown in each PDF too (box on the first page).

| Paper | S | 1 | 2 | 3 | Cumulative % at S / 1 / 2 / 3 | Source |
|---|---|---|---|---|---|---|
| II (9470) | 100 | 79 | 67 | 32 | 8.0 / 24.8 / 38.3 / 85.4 | primary: Cambridge Assessment, STEP Examiners' Report 2013 |
| III (9475) | 85 | 63 | 48 | 27 | 12.3 / 36.6 / 56.7 / 85.4 | primary: Cambridge Assessment, STEP Examiners' Report 2013 |

The report prints the same cumulative percentage (85.4) for grade 3 on both papers, which may be a slip.
See [GRADE-BOUNDARIES.md](../GRADE-BOUNDARIES.md) and `data/grade-boundaries.csv`.

## Sources

All four are in the STEP Support Programme's public Google Drive folder of past mark schemes
(<https://drive.google.com/drive/folders/1VSS27_SnSPK4-waM9CG3LGONno_hyZPt>).

- **Official mark scheme, Paper II** ("STEP_II_2013_MS.pdf", 31 pages): every page read; all 13 questions labelled **official**.
- **Official mark scheme, Paper III** ("STEP3 2013 - MSfinal.pdf", 20 pages): every page read; all 13 questions labelled
  **official**.
- **Official STEP Solutions 2013** ("STEP hints and solutions 2013.pdf") and **Examiners' Report 2013** ("STEP examiner_s
  report 2013.pdf"): used as cross-checks and for marker notes.

The questions were read from the database's LaTeX source. Full working was written out for this project from the schemes' outlines.

## Errata

No transcription slip was found in the database papers. These are slips in the official schemes; none changes a final answer.

| Paper | Q | Point |
|---|---|---|
| II | 2 | The integrated term in the integration by parts has the wrong sign (it vanishes). |
| II | 3 | "√(a² − b) < a" should be √(a² − b) < −a. |
| II | 4 | The midpoint is called P in places; (ii)(a) does not say that (a, 0) is not on the locus. |
| II | 6 | For u₁ = 3 the odd and even terms swap their directions of monotonicity; the scheme only says the reasoning holds. |
| II | 7 | The restated question prints a⁴ for a². |
| II | 9 | "θ ≥ μ/6" should be θ ≥ π/6. |
| II | 12 | Infinite sums written with upper limit n. |
| III | 2 | Stray x⁴ in the last series line. |
| III | 5 | Concludes "p = 1" for a prime p; the point is that d has no prime factor. |
| III | 10 | Second term of the "two rods" alternative should use a + x. |
| III | 11 | One intermediate line of the energy calculation drops +4√3. |

## Per-question index

### STEP II

| Q | Topic | Provenance | Key answer |
|---|---|---|---|
| 1 | Lines meeting y = ln x | official | e^π > π^e |
| 2 | A beta-type integral | official | (n!)²/(2n+1)!; 3π/128 |
| 3 | Signs of the roots of a cubic | official | one negative, two positive |
| 4 | Loci of midpoints of chords | official | segment, circle, quarter circle |
| 5 | A function with two symmetries | official | roots −2, −½, ⅓, ⅔, 3/2, 3 |
| 6 | The sequence u = 1 + 1/u | official | (1 + √5)/2 |
| 7 | x² − 2y² = 1 | official | (a, b, c) = (28, 8, 6) |
| 8 | Largest rectangle under a curve | official | an inequality for ln √(1+t) |
| 9 | Three discs | official | μ < 2 − √3 impossible |
| 10 | Angles along a trajectory | official | B reached first |
| 11 | Three colliding particles | official | e < 3 − 2√2 |
| 12 | Odd and even Poisson parts | official | no non-zero λ |
| 13 | Straight and alternating runs | official | P(S = 2n+1) > P(A = 2n+1) |

### STEP III

| Q | Topic | Provenance | Key answer |
|---|---|---|---|
| 1 | t-substitution | official | (9/4 − 8/(3√3))π − 2 |
| 2 | Maclaurin series | official | 2π/(3√3) |
| 3 | Tetrahedron in a sphere | official | 64/3 |
| 4 | Factorising z²ⁿ + 1 | official | cosine products |
| 5 | Irrationality proofs | official | r^r rational forces r integral |
| 6 | Complex-number inequality | official | holds inside and outside |
| 7 | Energy-function bounds | official | 1, 5/3, 5/4 |
| 8 | Focal chords | official | (2 − k²)n/(4kd) |
| 9 | Floating sphere | official | (π/3)√(10R/g) |
| 10 | Struck rod | official | x = −a/3 |
| 11 | Triangle on springs | official | V² = 4ag(6 + √3)/3 |
| 12 | Counting BA pairs | official | a(a−1)b(b+1)/(n²(n−1)) |
| 13 | Moment inequalities | official | k = 2 |
