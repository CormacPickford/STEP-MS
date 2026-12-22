# 2023

| Paper | Question paper | Mark scheme | Checks |
|---|---|---|---|
| STEP 2 | `0623_STEP_2_QP.pdf` in the OCR zip below | [2023-S2-MS.pdf](2023-S2-MS.pdf) ([source](2023-S2-MS.tex)) | [verify_2023_S2.py](verify/verify_2023_S2.py): 69 checks, all pass |
| STEP 3 | `0623_STEP_3_QP.pdf` in the OCR zip below | [2023-S3-MS.pdf](2023-S3-MS.pdf) ([source](2023-S3-MS.tex)) | [verify_2023_S3.py](verify/verify_2023_S3.py): 43 checks, all pass |

Both papers have **12 questions** (8 pure, 2 mechanics, 2 probability and statistics); the six best answers count. The
STEP database stops at 2018, so `scripts/fetch_papers.py` does not fetch these two.

## Grade boundaries

Minimum raw mark for each grade (out of 120). Shown in each PDF too (box on the first page).

| Paper | S | 1 | 2 | 3 | Source |
|---|---|---|---|---|---|
| 2 | 90 | 65 | 50 | 28 | official (Cambridge / OCR, Explanation of Results STEP 2023) |
| 3 | 85 | 63 | 54 | 32 | official (Cambridge / OCR, Explanation of Results STEP 2023) |

See [GRADE-BOUNDARIES.md](../GRADE-BOUNDARIES.md) and `data/grade-boundaries.csv`.

## Sources

Both papers are labelled **official**. The question papers and the *Examiners' Report and Mark Scheme* for each paper
(STEP 2: 32 pages; STEP 3: 45 pages) are all in OCR's official archive
[2023-past-papers.zip](https://www.ocr.org.uk/Images/707102-2023-past-papers.zip), linked from OCR's
[Preparing for STEP](https://www.ocr.org.uk/students/step-mathematics/preparing-for-step/) page.

The marks are the official ones (STEP 3's G graph marks are shown as B). The working was written out for this project,
and so was the guidance column (almost all of it: the official schemes print little or none).

## Errors and gaps in the official documents

No misprint was found in either question paper.

| Paper | Q | Point |
|---|---|---|
| 2 | 2(i) | Solutions printed as tan(α/7) etc; should be tan(π/7) etc. |
| 2 | 7(vi) | "also 38² + 211²" is wrong (it is 5 × 9193); the other representation is 48² + 83². |
| 2 | 10(ii) | Only shows nothing outside the paraboloid is reached; the converse is added. |
| 2 | 11(iii) | Says "heads" where "sixes" is meant. |
| 3 | 1(i), 1(iii), 7(iv) | Misprints in a line of working. |
| 3 | 5(ii) | Alternative II has the discriminant as (n−3)² + 12 instead of (n−3)² − 12. |
| 3 | 6(ii)(d) | "g′ is increasing" is false; it is cosh²x/(1+x²) that increases. |

No other final answer was found to be wrong.

## Per-question index

All 24 questions are official.

| Q | STEP 2 | Key answer | STEP 3 | Key answer |
|---|---|---|---|---|
| 1 | Integrals by x = 1/t | 1/√5, 4/√5, 0 | Parabola and circle | proofs |
| 2 | Cyclic simultaneous equations | 7, 25, 8 solutions | Polar areas | R/S → 2π/(3π+8) |
| 3 | Sum of p and its derivatives | proofs | Isosceles root triangles | p³/q² > −27/4 |
| 4 | Surd roots | x⁸ − 40x⁶ + 352x⁴ − 960x² + 576 | Chebyshev-type polynomial | coefficients |
| 5 | Iterations for √2 | proofs | Equations in integers | (p,q) = (3,5), (5,3) |
| 6 | Fibonacci and matrices | identities | arctan and tanh | two stationary points |
| 7 | Sums of two squares | 92² + 27² = 9193 | Integral equalities | a = 2, k = e^(−2x) |
| 8 | Isosceles tetrahedra | no right angles | ODEs with \|y′\| | e^(2π−x) sin x |
| 9 | Truck and trailer | proofs | Particles on a string | θ = ut/r |
| 10 | Safety paraboloid | A = u²/2g, B = g/2u² | Beam and pulley | μ ≥ 1/√3 |
| 11 | Mixture of distributions | limits 1 and 0 | Poisson and dice | E(D) = (n+1−e^(−n))/2 |
| 12 | Maximum of n variables | μ(2) = 5π/8 < m(2) | Socks | k(2k−1)/(2n−1) |
