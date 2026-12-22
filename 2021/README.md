# 2021

| Paper | Question paper (copy on Physics & Maths Tutor) | Mark scheme | Checks |
|---|---|---|---|
| STEP 2 | [PDF](https://pmt.physicsandmathstutor.com/download/Admissions/STEP/Papers/2021%20STEP%202.pdf) | [2021-S2-MS.pdf](2021-S2-MS.pdf) ([source](2021-S2-MS.tex)) | [verify_2021_S2.py](verify/verify_2021_S2.py): 76 checks, all pass |
| STEP 3 | [PDF](https://pmt.physicsandmathstutor.com/download/Admissions/STEP/Papers/2021%20STEP%203.pdf) | [2021-S3-MS.pdf](2021-S3-MS.pdf) ([source](2021-S3-MS.tex)) | [verify_2021_S3.py](verify/verify_2021_S3.py): 71 checks, all pass |

Both papers have **12 questions** (8 pure, 2 mechanics, 2 probability and statistics); the six best answers count. The
STEP database stops at 2018, so `scripts/fetch_papers.py` does not fetch these two.

## Grade boundaries

Minimum raw mark for each grade (out of 120). Shown in each PDF too (box on the first page).

| Paper | S | 1 | 2 | 3 | Source |
|---|---|---|---|---|---|
| 2 | 92 | 67 | 54 | 28 | official (Cambridge / OCR, Explanation of Results STEP 2021) |
| 3 | 89 | 67 | 54 | 29 | official (Cambridge / OCR, Explanation of Results STEP 2021) |

See [GRADE-BOUNDARIES.md](../GRADE-BOUNDARIES.md) and `data/grade-boundaries.csv`.

## Sources

Both papers are labelled **official**. The documents read:

- *STEP 2 2021* (34 pages) and *STEP 3 2021* (43 pages) *Examiner's Report and Mark Scheme*, Cambridge Assessment
  Admissions Testing, with Cambridge's cover and back page. The copies read are on a third-party site, not Cambridge's:
  [STEP 2](https://mathsaurus.com/wp-content/uploads/2024/05/STEP-2-2021-Examiners-Report-and-Mark-Scheme.pdf),
  [STEP 3](https://mathsaurus.com/wp-content/uploads/2024/05/STEP-3-2021-Examiners-Report-and-Mark-Scheme.pdf).
- Physics & Maths Tutor has the mark scheme pages on their own, under the file name "Solutions"
  ([folder](https://pmt.physicsandmathstutor.com/download/Admissions/STEP/Solutions-and-Reports/)). They were compared
  with the combined documents (STEP 2 by text, STEP 3 by page image) and match.
- The questions were read from the papers above.

Every mark comes from the official scheme (its G graph marks are shown as B). The working was written out for this
project, and so was most of the guidance column, as the official schemes print little or none. The split of the six
sketch marks in STEP 3 Q5(ii) is this project's; the official scheme gives only the total.

## Errors and gaps in the official documents

No misprint was found in either question paper.

| Paper | Q | Point |
|---|---|---|
| 3 | 8(ii) | **Wrong conclusion:** prints "iff \|a\| ≥ 2"; it should be \|a\| > 2. |
| 3 | 4(iii) | Degenerate case (c along a + b) where the equivalence the question states fails, because m₁ = 0. |
| 3 | 2(ii) | An expansion omits yz; both final inequalities print (a+b+c) for (a+b+2c). |
| 3 | 3 | A missing factor ½ in (ii); (i)'s first alternative needs sec x > 1, not sec x > 0. |
| 3 | 7(i), 12(iii) | Gaps: arg z is undefined when z = 0; disjoint pairs are not mentioned. |
| 2 | 10(iv) | Sign error: prints 2(ax+gy) for 2(ax−gy). |
| 2 | 6(iii), (iv) | ">" for "≥"; an intermediate line has an extra 1/R. |
| 2 | 7(ii) | The case a+d = 1 is not dealt with. |

Smaller misprints are listed in the PDFs. No other final answer was found to be wrong.

## Per-question index

All 24 questions are official.

| Q | STEP 2 | Key answer | STEP 3 | Key answer |
|---|---|---|---|---|
| 1 | Product-to-sum equations | six roots; eight roots | Normals and envelopes | x² + y² = 1 |
| 2 | Power sums and cubics | 1, 1 ± i | Determinants and inequalities | proofs |
| 3 | Integer and fractional parts | (1.1, 2.2, 3.8) and others | Integrals of (sec x + tan x)ⁿ | proofs |
| 4 | x eˣ and its inverse | x = e^g(ln 10) | Projections onto a plane | proofs |
| 5 | A tangent property | y = x − (x−1) ln\|x−1\| | Touching polar curves | a = ½, 1, 5 |
| 6 | A circular road | d = w(2R+w) / 2(R − (R+w) cos α) | arctan and hyperbolic graphs | sketches |
| 7 | Rotation matrices | 120°, 240° | Orthocentres on the unit circle | half-turn |
| 8 | Integrals approximating e | proofs | x → x² − 2 | a = √(A²+4), limit 1 |
| 9 | Three hanging particles | (m₁² + m₂²) : m₁m₂ | Ball in a triangular frame | proofs |
| 10 | Bead on a wire in a train | a√(k/2g) | String round a cylinder | proofs |
| 11 | Train seating | ½ and ⅔ | Exponential: integer and fractional parts | independent |
| 12 | Games and matches | p³/(p²+q²), p² | Pairs of equal dice scores | n(n²−1)/36 |
