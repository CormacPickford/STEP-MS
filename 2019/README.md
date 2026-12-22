# 2019

| Paper | Question paper (copy on Physics & Maths Tutor) | Mark scheme | Checks |
|---|---|---|---|
| STEP 2 | [PDF](https://pmt.physicsandmathstutor.com/download/Admissions/STEP/Papers/2019%20STEP%202.pdf) | [2019-S2-MS.pdf](2019-S2-MS.pdf) ([source](2019-S2-MS.tex)) | [verify_2019_S2.py](verify/verify_2019_S2.py): 52 checks, all pass |
| STEP 3 | [PDF](https://pmt.physicsandmathstutor.com/download/Admissions/STEP/Papers/2019%20STEP%203.pdf) | [2019-S3-MS.pdf](2019-S3-MS.pdf) ([source](2019-S3-MS.tex)) | [verify_2019_S3.py](verify/verify_2019_S3.py): 39 checks, all pass |

From 2019 the papers have **12 questions** (8 pure, 2 mechanics, 2 probability and statistics); the six best answers
count. The STEP database stops at 2018, so `scripts/fetch_papers.py` does not fetch these two.

## Grade boundaries

Minimum raw mark for each grade (out of 120). Shown in each PDF too (box on the first page).

| Paper | S | 1 | 2 | 3 | Source |
|---|---|---|---|---|---|
| 2 | 90 | 68 | 55 | 30 | official (Cambridge / OCR, Explanation of Results STEP 2019) |
| 3 | 77 | 57 | 48 | 27 | official (Cambridge / OCR, Explanation of Results STEP 2019) |

See [GRADE-BOUNDARIES.md](../GRADE-BOUNDARIES.md) and `data/grade-boundaries.csv`.

## Sources

Both papers are labelled **official**. The Cambridge Assessment documents read, all on
<https://pmt.physicsandmathstutor.com/download/Admissions/STEP/Solutions-and-Reports/>:

- "2019 STEP 2 Mark Scheme" (16 pages) and "2019 STEP 3 Mark Scheme" (30 pages)
- the matching Examiners' Reports and Solutions

Every mark comes from the official scheme (its G graph marks are shown as B); the working was written out for this
project, and so was most of the guidance column, as the official schemes print little. The examiners' report comments are
used in the markers' notes. The wording of the STEP 2 and STEP 3 questions was read from the official papers and checked
against the LaTeX files `19_S2.tex` and `19_S3.tex` in the STEP Support Programme's public Drive folder.

## Errors in the official documents

| Paper | Q | Point |
|---|---|---|
| 2 | 3(ii) | **Wrong final answer:** the scheme gives x = 1 as the only integer root; it is **x = −1**. |
| 2 | 10(iii) | **Missing factor:** 3μ tan θ − 1 < 4 sin θ − 1 should end (4 sin θ − 1)(1 − μ tan θ). Final result is right. |
| 2 | 8(iv) | The working stops at f(P) ≠ 0 without stating f(P) = 1. |
| 2 | 3, 5, 6, 7, 9, 11 | Misprints that change no answer (listed in the PDF). |
| 3 | 5(ii) | **Misprint in the question paper:** the substitution should be y = cx/√(x² + p), not bx/√(x² + p). |
| 3 | 8(ii) | Ends with φ ≤ θ; the question asks for φ < θ. Also one wrong letter in a Pythagoras line. |
| 3 | 11(iii) | S(1 − k)ʳ printed for kS(1 − k)ʳ. |

## Per-question index

All 24 questions are official.

| Q | STEP 2 | Key answer | STEP 3 | Key answer |
|---|---|---|---|---|
| 1 | Tangents to a cubic | gradient −A(r − q)²/4 | Coupled differential equations | e^(−t)(cos t, sin t) |
| 2 | Inverse functions and areas | 5/4, 51/4 | Functional equations | e^(kx), tanh kx |
| 3 | Triangle inequality and roots | x = −1 | Invariant points and lines | (a − 1)(d − 1) = bc |
| 4 | Products of cosines | 1/8, 4/π | Reflexive polynomials | xʳ(x − a), xʳ(x + 1)²(x − 1) |
| 5 | Period-2 sequences | p > 3 or p < −1 | Integration by substitution | π/(3√3), π/4 |
| 6 | Qualitative differential equations | y = x − 2 ± √2 | Inverting circles | (ii): no |
| 7 | Unit vectors | rectangle; edge 2√(2/3) | The Devil's Curve | sketches |
| 8 | Multiplicative matrix functions | f(P) = 1 | Rectangular pyramid | φ < θ |
| 9 | Distance from projection point | sin α < 2√2/3 | Movable hemisphere | cos α > 2/3 |
| 10 | Ring, rod and string | μ < 2cos θ/(1 + 2sin θ) | Oblique impact | max tan θ = (1 + e)/(2√(2(1 − e))) |
| 11 | Rods forming triangles | (n − 1)/(2n − 1) | Free sand and a golden grain | greatest at k = 1/(pλ) |
| 12 | Power-law density | LQ < μ < median | Random subsets | ((m + 1)/2^m)ⁿ |
