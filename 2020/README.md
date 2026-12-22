# 2020

| Paper | Question paper (copy on Physics & Maths Tutor) | Mark scheme | Checks |
|---|---|---|---|
| STEP 2 | [PDF](https://pmt.physicsandmathstutor.com/download/Admissions/STEP/Papers/2020%20STEP%202.pdf) | [2020-S2-MS.pdf](2020-S2-MS.pdf) ([source](2020-S2-MS.tex)) | [verify_2020_S2.py](verify/verify_2020_S2.py): 50 checks, all pass |
| STEP 3 | [PDF](https://pmt.physicsandmathstutor.com/download/Admissions/STEP/Papers/2020%20STEP%203.pdf) | [2020-S3-MS.pdf](2020-S3-MS.pdf) ([source](2020-S3-MS.tex)) | [verify_2020_S3.py](verify/verify_2020_S3.py): 37 checks, all pass |

Both papers have **12 questions** (8 pure, 2 mechanics, 2 probability and statistics); the six best answers count. The
STEP database stops at 2018, so `scripts/fetch_papers.py` does not fetch these two.

## Grade boundaries

Minimum raw mark for each grade (out of 120). Shown in each PDF too (box on the first page).

| Paper | S | 1 | 2 | 3 | Source |
|---|---|---|---|---|---|
| 2 | 77 | 54 | 42 | 25 | official (Cambridge / OCR, Explanation of Results STEP 2020) |
| 3 | 88 | 67 | 53 | 30 | official (Cambridge / OCR, Explanation of Results STEP 2020) |

See [GRADE-BOUNDARIES.md](../GRADE-BOUNDARIES.md) and `data/grade-boundaries.csv`.

## Sources

Both papers are labelled **official**. The documents read:

- *STEP 2 2020 Mark Scheme* (26 pages) and *STEP 3 2020 Mark Scheme* (32 pages), Cambridge Assessment Admissions Testing.
  These are **not** hosted by Cambridge or on Physics & Maths Tutor (which has no 2020 scheme) and were not in the STEP
  Support Programme's Drive folder. The copies read are in a third-party website's file store:
  [STEP 2](https://cdn.prod.website-files.com/647b5b55f3f42fc50b2f6e4e/647b5b55f3f42fc50b2f7057_STEP%202%202020%20Mark%20Scheme.pdf),
  [STEP 3](https://cdn.prod.website-files.com/647b5b55f3f42fc50b2f6e4e/647b5b55f3f42fc50b2f705b_STEP%203%202020%20Mark%20Scheme.pdf).
  Both carry Cambridge branding and name Cambridge Assessment Admissions Testing as author in the file metadata.
- The Examiners' Reports (the Solutions documents published beside them were not used), from
  <https://pmt.physicsandmathstutor.com/download/Admissions/STEP/Solutions-and-Reports/>.
- The questions were read from the papers above and from `20-S2.tex` and `20-S3.tex` in the STEP Support Programme's
  public Drive LaTeX folder.

Every mark comes from the official scheme (its G graph marks are shown as B). The working was written out for this
project, and so was most of the guidance column, as the official schemes print little or none.

## Errors and gaps in the official documents

No misprint was found in either question paper, and no final answer in either scheme was found to be wrong.

| Paper | Q | Point |
|---|---|---|
| 2 | 4(iv) | **Wrong line of the proof:** af(a)/(a+b) + bf(b)/(a+b) = f(a+b) should have f(a+b) in both terms. |
| 2 | 2(iii) | "y → 0 as x → ∞" should be x → −∞. |
| 2 | 3(iii), 4(iii)(C), 5 | Misprints that change no answer (listed in the PDF). |
| 3 | 3(iii) | The alternative method concludes that ABC is equilateral; it is the triangle of centroids. |
| 3 | 8(iii), (iv) | Gaps: equal consecutive terms not treated; co-primality of the new pair not shown. |
| 3 | 2(iii) | Six sketch marks with no breakdown; the split used is this project's. |

## Per-question index

All 24 questions are official.

| Q | STEP 2 | Key answer | STEP 3 | Key answer |
|---|---|---|---|---|
| 1 | Integration by substitution | π/3 | A reduction formula | proofs |
| 2 | Curves from a differential equation | sketches | sinh x + sinh y = 2k | sketch |
| 3 | Unimodal sequences | maximum at r = N | Centroids and complex numbers | proofs |
| 4 | Triangle inequality | always, sometimes, never, always | Reflections and half-turns | 3x − 4y − 5z = 0 |
| 5 | Digit sums | 792, 963 | Partial fractions | 17/8 − 3 ln 2 |
| 6 | 2×2 matrices | det 1, trace ±√2 | Polar curves | π/(2√2) |
| 7 | The map w = 2/(z − 2) | circles | Factorised differential equations | y = x² + (7 − 3e^(1−x))/x² |
| 8 | A quartic with balanced areas | c = a + b = 2h | A sequence listing the rationals | proofs |
| 9 | Colliding particles | proofs | Rod between inclined planes | proofs |
| 10 | Bead, wire and spring | proofs | Particle on an oscillating platform | h ≤ a(1 + 1/k) + b |
| 11 | Runs of heads and tails | p^(a−1)(1−q^b)/(1−(1−p^(a−1))(1−q^(b−1))) | A self-inverse function of a uniform variable | inequality |
| 12 | A biased die | biased repeats more often | Two geometric variables | U, W independent |
