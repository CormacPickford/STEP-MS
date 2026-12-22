# 2024

| Paper | Question paper | Mark scheme | Checks |
|---|---|---|---|
| STEP 2 | `STEP 2 2024 Question Paper.pdf` in the OCR zip below | [2024-S2-MS.pdf](2024-S2-MS.pdf) ([source](2024-S2-MS.tex)) | [verify_2024_S2.py](verify/verify_2024_S2.py): 53 checks, all pass |
| STEP 3 | `STEP 3 2024 Question Paper.pdf` in the OCR zip below | [2024-S3-MS.pdf](2024-S3-MS.pdf) ([source](2024-S3-MS.tex)) | [verify_2024_S3.py](verify/verify_2024_S3.py): 55 checks, all pass |

Both papers have **12 questions** (8 pure, 2 mechanics, 2 probability and statistics); the six best answers count. The
STEP database stops at 2018, so `scripts/fetch_papers.py` does not fetch these two.

## Grade boundaries

Minimum raw mark for each grade (out of 120). Shown in each PDF too (box on the first page).

| Paper | S | 1 | 2 | 3 | Source |
|---|---|---|---|---|---|
| 2 | 93 | 69 | 51 | 26 | official (Cambridge / OCR, Explanation of Results STEP 2024) |
| 3 | 93 | 70 | 57 | 34 | official (Cambridge / OCR, Explanation of Results STEP 2024) |

See [GRADE-BOUNDARIES.md](../GRADE-BOUNDARIES.md) and `data/grade-boundaries.csv`.

## Sources

Both papers are labelled **official**. The question papers and the *Examiners' Report and Mark Scheme* for each paper
(STEP 2: 34 pages; STEP 3: 48 pages) are all in OCR's official archive
[2024-past-papers.zip](https://www.ocr.org.uk/Images/725753-2024-past-papers.zip), linked from OCR's
[Preparing for STEP](https://www.ocr.org.uk/students/step-mathematics/preparing-for-step/) page.

The marks are the official ones (the official G marks are shown as B). The working was written out for this project, and
so was the guidance column (the official schemes print no marker guidance).

## Errors and gaps in the official documents

No misprint was found in either question paper.

| Paper | Q | Point |
|---|---|---|
| 2 | 1(ii)(b) | Says n can be any odd value; n = 1 gives c = 0, so n must be at least 3. |
| 2 | 6(i) | Induction step labelled T_k where T_{k+1} is meant. |
| 3 | 3(ii)(b) | Gives ln 3 − 1 = ln(3/2). This is wrong: ln 3 − 1 ≈ 0.099. |
| 3 | 5(iv) | The product MN is printed as N. |
| 3 | 8(iv) | Does not show that the line and parabola intersections lie on C₁; the step is added. |

No other final answer was found to be wrong.

## Per-question index

All 24 questions are official.

| Q | STEP 2 | Key answer | STEP 3 | Key answer |
|---|---|---|---|---|
| 1 | Consecutive integer sums | (k,n) = (288,204) | Partial fractions | π²/12 − 5/8 |
| 2 | Series of 1/(8+x³) | π√3 − ln 3 | Modulus inequalities | p,q,m,c = −4,−15,−2,20 |
| 3 | Unit circle parameter | reflections | (1+1/x)^(x+c) | max ln 3 − 1 |
| 4 | Bisecting vectors | XB:BY = \|x\|:\|y\| | Parabola tangents | 30° |
| 5 | Ranges on integers | {2}, {−11, 10} | Trace and determinant | counterexample |
| 6 | Central binomials | b_r = (2r+1)a_r | Controlled systems | u = z₀/(1−e^T) |
| 7 | Circles and quartic | 0, 2, 3, 4 points | e² irrational | proof |
| 8 | AGM integral | π/(2M) | Line pairs | s < −3/4 |
| 9 | Projectile and trench | proofs | Oblique collision | h > 8r/√3 |
| 10 | Particle on prism | range of P | Stacked cubes | h = 3/8, μ = 3/4 |
| 11 | Pooled testing | p = 1 − 3^(−1/3) | Heads or tails | n = 1 |
| 12 | Number games | n = 7 | Random point distance | (√2 + ln(1+√2))/3 |
