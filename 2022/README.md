# 2022

| Paper | Question paper (copy on Physics & Maths Tutor) | Mark scheme | Checks |
|---|---|---|---|
| STEP 2 | [PDF](https://pmt.physicsandmathstutor.com/download/Admissions/STEP/Papers/2022%20STEP%202.pdf) | [2022-S2-MS.pdf](2022-S2-MS.pdf) ([source](2022-S2-MS.tex)) | [verify_2022_S2.py](verify/verify_2022_S2.py): 75 checks, all pass |
| STEP 3 | [PDF](https://pmt.physicsandmathstutor.com/download/Admissions/STEP/Papers/2022%20STEP%203.pdf) | [2022-S3-MS.pdf](2022-S3-MS.pdf) ([source](2022-S3-MS.tex)) | [verify_2022_S3.py](verify/verify_2022_S3.py): 63 checks, all pass |

Both papers have **12 questions** (8 pure, 2 mechanics, 2 probability and statistics); the six best answers count. The
STEP database stops at 2018, so `scripts/fetch_papers.py` does not fetch these two.

## Grade boundaries

Minimum raw mark for each grade (out of 120). Shown in each PDF too (box on the first page).

| Paper | S | 1 | 2 | 3 | Source |
|---|---|---|---|---|---|
| 2 | 81 | 62 | 52 | 30 | official (Cambridge / OCR, Explanation of Results STEP 2022) |
| 3 | 82 | 63 | 51 | 29 | official (Cambridge / OCR, Explanation of Results STEP 2022) |

See [GRADE-BOUNDARIES.md](../GRADE-BOUNDARIES.md) and `data/grade-boundaries.csv`.

## Sources

Both papers are labelled **official**. The documents read:

- *STEP 2 2022* (32 pages) and *STEP 3 2022* (49 pages) *Examiners' Report and Mark Scheme*, Cambridge Assessment
  Admissions Testing, with Cambridge's cover. The copies read are on Physics & Maths Tutor, not a Cambridge site (a web
  search found no Cambridge-hosted copy):
  [STEP 2](https://pmt.physicsandmathstutor.com/download/Admissions/STEP/Solutions-and-Reports/2022%20STEP%202%20Examiners%27%20Report%20and%20Mark%20Scheme.pdf),
  [STEP 3](https://pmt.physicsandmathstutor.com/download/Admissions/STEP/Solutions-and-Reports/2022%20STEP%203%20Examiners%27%20Report%20and%20Mark%20Scheme.pdf).
- The questions were read from the papers above.

The marks are the official ones (G graph marks are shown as B). One exception: the official STEP 2 table gives Q4(iii)
5 marks but lists only 3, so the other 2 are this project's allocation. The working was written out for this project, and
so was most of the guidance column, as the official schemes print little or none.

## Errors and gaps in the official documents

No misprint was found in either question paper. STEP 3 Q6(ii)(c) has a degenerate case at n = 3.

| Paper | Q | Point |
|---|---|---|
| 3 | 6(ii)(c) | For n = 3 the limit is infinite (vertical tangent), not tan θ₀; the scheme does not mention it. |
| 2 | 4(iii) | 2 of the 5 marks have no rows. |
| 2 | 1(iii)(c) | Short argument: pairs of negative integers are not explicitly excluded. |
| 2 | 2(iii), 3(i), 5(iii)(b) | Misprints in a line of working. |
| 3 | 2(iii) | Prints c² = 3(3p² + 3q²) for c² = 3(p² + q²). |
| 3 | 4(i) | The induction step divides by sinh(x/2ᵏ), which excludes x = 0. |
| 3 | 6(ii)(a) | The labels C₁ and C₂ are swapped. |
| 3 | 10(ii) | The alternative method prints tan θ = 0 (it is 1) and "minimum" for maximum. |
| 3 | 5(i), 7(iii), 11(i)(c) | Misprints in a line of working. |

No other final answer was found to be wrong.

## Per-question index

All 24 questions are official.

| Q | STEP 2 | Key answer | STEP 3 | Key answer |
|---|---|---|---|---|
| 1 | Integration by parts | a = ln 2 | Hyperbola meets circle | centre on y = ±x |
| 2 | Degree of a sequence | vₙ = p(n−1)(n−2) | Infinite descent | proofs |
| 3 | Fibonacci sums | 1/9899 | Stationary points | proofs |
| 4 | Modulus functions | x² − \|x(x−5)\| − 5\|x−5\| + 25 | Infinite products | products for 1/ln 2, 2/π |
| 5 | Distances to the sides | least sum 2Δ/a | A symmetric integral | 2 |
| 6 | Orthogonal trajectories | y² = x²/2 − x² ln x + C | Limits and a rolling circle | tan θ₀ |
| 7 | Roots on the unit circle | four roots | Cross products | rotation; reflection |
| 8 | Invariant lines | b + c = 0 | Irrational angles | proofs |
| 9 | Plank, prism and wall | proofs | Collisions and a wall | e = ½ |
| 10 | Projectiles on a slope | length 2u² sec θ / g | Particle on two springs | p = 0.7 |
| 11 | Testing a batch | Dq^T − (N−T+D)q^N | Mean deviation | (2n+1) C(2n,n) / 2^(2n+1) |
| 12 | Mean, median, mode | mean < median < mode | Random chords | 4a/π, 16a/(3π) |
