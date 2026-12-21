# 2012

| Paper | Question paper (official database) | Mark scheme | Checks |
|---|---|---|---|
| STEP II | [PDF](https://step.maths.org/sites/default/files/stepdbquestions/12/12-S2.pdf) · [LaTeX](https://step.maths.org/sites/default/files/stepdbquestions/12/12-S2.tex) · [mirror PDF](https://maths.org/step/sites/maths.org.step/files/stepdbquestions/12/12-S2.pdf) | [2012-S2-MS.pdf](2012-S2-MS.pdf) ([source](2012-S2-MS.tex)) | [verify_2012_S2.py](verify/verify_2012_S2.py): 42 checks, all pass |
| STEP III | [PDF](https://step.maths.org/sites/default/files/stepdbquestions/12/12-S3.pdf) · [LaTeX](https://step.maths.org/sites/default/files/stepdbquestions/12/12-S3.tex) · [mirror PDF](https://maths.org/step/sites/maths.org.step/files/stepdbquestions/12/12-S3.pdf) | [2012-S3-MS.pdf](2012-S3-MS.pdf) ([source](2012-S3-MS.tex)) | [verify_2012_S3.py](verify/verify_2012_S3.py): 50 checks, all pass |

Each paper has 13 questions (8 pure, 3 mechanics, 2 probability and statistics); the six best answers count.

## Grade boundaries

Minimum raw mark for each grade (out of 120). Shown in each PDF too (box on the first page).

| Paper | S | 1 | 2 | 3 | Cumulative % at S / 1 / 2 / 3 | Source |
|---|---|---|---|---|---|---|
| II (9470) | 91 | 72 | 60 | 31 | 9.0 / 25.7 / 41.9 / 85.2 | primary: Cambridge Assessment, STEP Examiners' Report 2012 |
| III (9475) | 84 | 65 | 53 | 32 | 12.7 / 39.2 / 59.6 / 85.2 | primary: Cambridge Assessment, STEP Examiners' Report 2012 |

The report prints the same cumulative percentage (85.2) for grade 3 on both papers, which may be a slip.
See [GRADE-BOUNDARIES.md](../GRADE-BOUNDARIES.md) and `data/grade-boundaries.csv`.

## Sources

All four are in the STEP Support Programme's public Google Drive folder of past mark schemes
(<https://drive.google.com/drive/folders/1VSS27_SnSPK4-waM9CG3LGONno_hyZPt>).

- **Official mark scheme, Paper II** ("STEP 2 2012 Mark Scheme.pdf", 16 pages): every page read; all 13 questions labelled **official**.
- **Official mark scheme, Paper III** ("STEP3 2012 - MS - Final.pdf", 23 pages): every page read; all 13 questions labelled
  **official**. Where it gives a group of marks without saying which line earns which, the placing is this project's.
- **Official STEP Solutions 2012** ("STEP Hints and Solutions 2012.pdf") and **Examiners' Report 2012** ("STEP Examiners Report
  2012.pdf"): used as cross-checks and for marker notes.

The questions were read from the database's LaTeX source. Full working was written out for this project from the schemes' outlines.

## Errata

| Paper | Q | Point | Used in the scheme |
|---|---|---|---|
| III | 1 | The paper **as sat** had a printing error in Q1 (Examiners' Report); the scheme was adjusted and affected scripts reviewed. The database version reads correctly; the misprint itself was not seen. | Database version. |
| II | 5 | Scheme slip: "+" for "−" in the stationary-point equation. | Corrected. |
| II | 8 | Scheme writes u₂ − u₁ > 0 where the induction starts with u₁ − u₀ > 0. The step also needs u_n > 0. | Corrected; note added. |
| II | 10 | Scheme slip: moments about O uses R₁ − R₂ on the left; it is R₁ + R₂. | Corrected. |
| II | 13 | Scheme sign slips in the integrated terms (which vanish). | Corrected. |
| III | 6 | Scheme does not exclude the origin from the circle \|z + 1\| = 1. | Excluded. |
| III | 13 | Scheme's last line for m drops σ. | Corrected. |

No slip changes a final answer the schemes award marks for, except the III Q6 origin, which is a point of the sketch.

## Per-question index

### STEP II

| Q | Topic | Provenance | Key answer |
|---|---|---|---|
| 1 | Coefficients in power series | official | 15; 55, 55, 650 |
| 2 | Polynomial functional equations | official | x + b, −2x + b; 2 − x², (x² + 1)/2 |
| 3 | A substitution for integrals | official | 2/3, 7/15 |
| 4 | The limit defining e | official | (1 + 1/n)ⁿ < e < (1 + 1/n)^(n+½) |
| 5 | Sketching two rational functions | official | x = (a+b)/2, (a+b ± √((b−a)² + 4))/2 |
| 6 | Area of a cyclic quadrilateral | official | Brahmagupta, Heron |
| 7 | Chords through a centroid | official | sum = 3 |
| 8 | A recurrence relation | official | p = (α² + β² − q²)/αβ |
| 9 | A tennis serve | official | tan α < h(b² − 2a²)/(ab(b − a)) |
| 10 | A rod in a cylinder | official | tan θ = μr²/(r² − a²(1 + μ²)) |
| 11 | Particles fired into a block | official | N collisions |
| 12 | Light switches | official | ¼ < p < 5/14 |
| 13 | Nearest supermarket | official | E(Y) = 1/(2√k) |

### STEP III

| Q | Topic | Provenance | Key answer |
|---|---|---|---|
| 1 | Exact differentials | official | (3x²/8 + 1)^(2/3); e^(x²/2) |
| 2 | Infinite products and series | official | identities |
| 3 | Two touching parabolas | official | a = 1, (−1 ± √13)/2 |
| 4 | Series related to e | official | 21e + 1; 12 − 16 ln 2 |
| 5 | Rational points on conics | official | (7/5, 1/5) and others |
| 6 | Root loci | official | axis, circles, x³ + xy² + 1 = 0 |
| 7 | A drug in blood and brain | official | c = 2e(e⁵ − 1)/((e − 1)(e⁶ − 1)) |
| 8 | Fibonacci and arctan | official | π/4 |
| 9 | A rough pulley | official | C < (m₁ − m₂)rg |
| 10 | Ring on a hoop | official | λ = 3mg |
| 11 | Falling rope | official | acceleration > g |
| 12 | Distance to the nearest face | official | 1/9, 1/16 |
| 13 | Truncated and folded normals | official | μ² + σ² − m² |
