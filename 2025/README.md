# 2025

| Paper | Question paper | Mark scheme | Checks |
|---|---|---|---|
| STEP 2 | `STEP 2 2025 Question paper.pdf` in the OCR zip below | [2025-S2-MS.pdf](2025-S2-MS.pdf) ([source](2025-S2-MS.tex)) | [verify_2025_S2.py](verify/verify_2025_S2.py): 84 checks, all pass |
| STEP 3 | `STEP 3 2025 Question paper.pdf` in the OCR zip below | [2025-S3-MS.pdf](2025-S3-MS.pdf) ([source](2025-S3-MS.tex)) | [verify_2025_S3.py](verify/verify_2025_S3.py): 69 checks, all pass |

Both papers have **12 questions** (8 pure, 2 mechanics, 2 probability and statistics); the six best answers count. The
STEP database stops at 2018, so `scripts/fetch_papers.py` does not fetch these two.

## Grade boundaries

Minimum raw mark for each grade (out of 120). Shown in each PDF too (box on the first page).

| Paper | S | 1 | 2 | 3 | Source |
|---|---|---|---|---|---|
| 2 | 92 | 75 | 61 | 35 | official (Cambridge / OCR, Explanation of Results STEP 2025) |
| 3 | 86 | 61 | 49 | 27 | official (Cambridge / OCR, Explanation of Results STEP 2025) |

See [GRADE-BOUNDARIES.md](../GRADE-BOUNDARIES.md) and `data/grade-boundaries.csv`.

## Sources

Both papers are labelled **official**. The question papers and the *Examiners' Report and Mark Scheme* for each paper
(STEP 2: 98 pages; STEP 3: 115 pages) are all in OCR's official archive
[2025-past-papers.zip](https://www.ocr.org.uk/Images/750486-2025-past-papers.zip), linked from OCR's
[Preparing for STEP](https://www.ocr.org.uk/students/step-mathematics/preparing-for-step/) page.

The marks are the official ones (the official G marks are shown as B). The working was written out for this project; the
guidance column summarises the official guidance in our own words.

## Errors and gaps in the official documents

None of these changes a mark.

| Paper | Q | Point |
|---|---|---|
| 2 (question paper) | 10(i) | "Show that that". |
| 2 | 1(iv) | Local maximum (1, −3) is concluded as "(−1, 3)"; guidance gives the intercept (√(5/2), 0) for (5/2, 0). |
| 2 | 8(iii), (iv) | "Σaₖ + c" for Σ(aₖ + c); "n+n+8" for n+8. |
| 2 | 9(iv) | Says the product of the roots is −1; the two other roots have sum −4/3 and product 1/9. |
| 2 | 12(iii) | The inequality is written for r instead of λ. |
| 3 | 1(v) alt. | 2cos 2θ printed for 4cos 2θ. |
| 3 | 4(ii)(b), (iii) | Sketch label "x=0 asymptote" for y=0; "y = sin(2x−y)" for sin(x−2y). |
| 3 | 5(ii), 6(ii), 6(iii) | Misprinted ratios, a term 3ab² for 3a²b, and a missing x in a quadratic. |
| 3 | 8(i) | Sign error in two lines of the second induction. |
| 3 | 9(i) alt. | Wrong exponent in a divisor and a missing factor 2. |
| 3 | 10(ii), 11(iv) | ẍ printed for ÿ; λU(α) has the wrong sign. |

No final answer was found to be wrong.

Project notes (additions, not errors in the answers):

- **Paper 2 Q5(iv):** the alternative substitution x = uᵏ accepted by the guidance makes both integrals diverge.
- **Paper 3 Q3(ii):** the guidance accepts f(x) = (a+b−x)ⁿ, which is not positive for all x > 0.
- **Paper 3 Q9(iii):** besides the three positions asked for, the solid can also balance on its rim.

## Per-question index

All 24 questions are official.

| Q | STEP 2 | Key answer | STEP 3 | Key answer |
|---|---|---|---|---|
| 1 | Min function | turning points | Beta function | 3π/256 |
| 2 | Equations with \|z+b\| | 0, ω, ω², −2ω, −2ω² | Iterating 7−2\|x\| | eight solutions of fff(x)=x |
| 3 | ln x / x | 8^∛3 larger | Chords and means | c < m |
| 4 | Floor function | ⌊x⌋ or ⌊x⌋+1 | Matrices and graphs | tangent points |
| 5 | Integral substitutions | r = s + p/2 − 2 | Vectors in a tetrahedron | midpoints |
| 6 | Circles and parabola | p² = 2kc + 3k² | Power sums | a = −1 ± √3 |
| 7 | ẍ = 2xẋ | three cases | arctan and √(x²+1)−x | (3π − 2 ln 2)/8 |
| 8 | Balanced partitions | 16-element split | z²ⁿ − z⁻²ⁿ | trig sums |
| 9 | Colliding pendulums | U² = (2 + 3√2/2) rg | Solid of revolution | 3r/35 |
| 10 | Rod and elastic strings | cos θ + sin θ = 2λ/mg | Particle on a plank | slips before α |
| 11 | Dice games | ratio → e/2 | Largest of n exponentials | width ≈ 4/λ |
| 12 | Poisson differences | 1 < λ < 2+√2 | Random chain | 1 − 2⁻ⁿ |
