# 2017

| Paper | Question paper (official database) | Mark scheme | Checks |
|---|---|---|---|
| STEP II | [PDF](https://step.maths.org/sites/default/files/stepdbquestions/17/17-S2.pdf) · [LaTeX](https://step.maths.org/sites/default/files/stepdbquestions/17/17-S2.tex) · [mirror PDF](https://maths.org/step/sites/maths.org.step/files/stepdbquestions/17/17-S2.pdf) | [2017-S2-MS.pdf](2017-S2-MS.pdf) ([source](2017-S2-MS.tex)) | [verify_2017_S2.py](verify/verify_2017_S2.py): 55 checks, all pass |
| STEP III | [PDF](https://step.maths.org/sites/default/files/stepdbquestions/17/17-S3.pdf) · [LaTeX](https://step.maths.org/sites/default/files/stepdbquestions/17/17-S3.tex) · [mirror PDF](https://maths.org/step/sites/maths.org.step/files/stepdbquestions/17/17-S3.pdf) | [2017-S3-MS.pdf](2017-S3-MS.pdf) ([source](2017-S3-MS.tex)) | [verify_2017_S3.py](verify/verify_2017_S3.py): 44 checks, all pass |

Each paper has **13 questions** (8 pure, 3 mechanics, 2 probability and statistics); the six best answers count.

## Grade boundaries

Minimum raw mark for each grade (out of 120). Shown in each PDF too (box on the first page).

| Paper | S | 1 | 2 | 3 | Source |
|---|---|---|---|---|---|
| II | 101 | 80 | 69 | 34 | secondary (Mathsaurus); the 1 mark of 80 is confirmed by the 2017 Examiners' Report |
| III | 95 | 69 | 57 | 28 | secondary (Mathsaurus) only; no primary document found |

See [GRADE-BOUNDARIES.md](../GRADE-BOUNDARIES.md) for caveats and `data/grade-boundaries.csv` for the data.

## Sources

Both papers are labelled **official**. All three documents are in the STEP Support Programme's public Google Drive folder
<https://drive.google.com/drive/folders/1VSS27_SnSPK4-waM9CG3LGONno_hyZPt>:

- **Mark scheme:** *STEP Mark Schemes 2017*, file "STEP mark schemes 2017.pdf" (80 pages; Paper II on PDF pp. 32–53,
  Paper III on pp. 54–79). Every Paper II and III page was read. Every mark and mark type comes from it; the working was
  written out in full for this project.
- **STEP Hints and Solutions 2017** ("STEP hints and solutions 2017.pdf"): consulted in part (hints only, no marks).
- **STEP Examiners' Report 2017** ("STEP examiners report 2017.pdf"): question comments used in the markers' notes.

The questions were read from the database's LaTeX source. The database says **II Q12 has been redrafted** to make its meaning
clearer, so it is not exactly the paper candidates sat.

## Slips and gaps in the official scheme

No wrong final answer was found, except that II Q12(i) omits the time factor relative to the database's wording.

| Paper | Q | Point |
|---|---|---|
| II | 12(i) | Writes Po(λ+μ); with the database's wording it is Po((λ+μ)T). |
| II | 3(i), (ii) | The isolated points (−π, π) and (π, −π) are missing from the sketches. |
| II | 2 | Alternative route prints +b³ for −b³ in x_{n+3}. |
| II | 5 | x for y in the normal; p³ for p⁵ in the factorised derivative. |
| II | 8 | A minus sign is missing in the last factorisation. |
| III | 4(iv) | Takes ln(ln f), so only covers b > 1. |
| III | 8(ii) | p and q attached to the wrong sines in one line; stated values are right. |
| III | 9 | The alternative solves a differential equation, which the question rules out. |

## Per-question index

All 26 questions are official.

| Q | STEP II | Key answer | STEP III | Key answer |
|---|---|---|---|---|
| 1 | Integrals of xⁿ arctan x | A = π/4 − ½ ln 2 | Reciprocal binomials, Σn⁻³ | 115/96 < Σn⁻³ < 116/96 |
| 2 | Periodic sequence | a² + b² = 2, a + b ≠ 0 | Composing rotations | RS = SR iff a = b or θ or φ ∈ 2πℤ |
| 3 | Graphs of sin y = k sin x | sketches | Quartic via resolvent cubic | −1 ± 2i, 1 ± i |
| 4 | Schwarz inequality | proofs | Geometric mean | f = bˣ |
| 5 | Normals to a parabola | min at p² = 2, Q = O | Orthogonal polar curves | 2(1 − sin θ) |
| 6 | Bounds for Σr^(−1/2) | C = 3/2 | arctan without trigonometry | ⅔T∞, ¼T∞ |
| 7 | xˣ and x^(xˣ) | x = 1/e | Tangents to an ellipse | X²/a² + Y/b = 1 |
| 8 | Altitudes by vectors | CP ⊥ AB | Summation by parts | p = −n/4, q = (n+1)/4 |
| 9 | Plank on two cylinders | r ≤ 5a | Masses and a spring | √(2ag/3) |
| 10 | Work against resistance | 2Aad² + 2Rd | Particle on a falling rod | tan θ = μa(2a−l)/(2(l²+al+a²)) |
| 11 | Projectile over two walls | 45°, distance a | Guns on a truck | uₙ < u, Kₙ < K |
| 12 | Two Poisson processes | 1/λ + 1/μ − 1/(λ+μ) | Joint distribution | Cov = −(n−1)²/144 |
| 13 | Trying keys | n, (n+1)/2, ∞ | V(x) = E((X−x)²) | σ² + (x−μ)² |
