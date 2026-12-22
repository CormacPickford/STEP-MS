# 2015

| Paper | Question paper (official database) | Mark scheme | Checks |
|---|---|---|---|
| STEP II | [PDF](https://step.maths.org/sites/default/files/stepdbquestions/15/15-S2.pdf) · [LaTeX](https://step.maths.org/sites/default/files/stepdbquestions/15/15-S2.tex) · [mirror PDF](https://maths.org/step/sites/maths.org.step/files/stepdbquestions/15/15-S2.pdf) | [2015-S2-MS.pdf](2015-S2-MS.pdf) ([source](2015-S2-MS.tex)) | [verify_2015_S2.py](verify/verify_2015_S2.py): 55 checks, all pass |
| STEP III | [PDF](https://step.maths.org/sites/default/files/stepdbquestions/15/15-S3.pdf) · [LaTeX](https://step.maths.org/sites/default/files/stepdbquestions/15/15-S3.tex) · [mirror PDF](https://maths.org/step/sites/maths.org.step/files/stepdbquestions/15/15-S3.pdf) | [2015-S3-MS.pdf](2015-S3-MS.pdf) ([source](2015-S3-MS.tex)) | [verify_2015_S3.py](verify/verify_2015_S3.py): 51 checks, all pass |

Each paper has **13 questions** (8 pure, 3 mechanics, 2 probability and statistics); the six best answers count.

## Grade boundaries

Minimum raw mark for each grade (out of 120). Shown in each PDF too (box on the first page).

| Paper | S | 1 | 2 | 3 | Cumulative % at S / 1 / 2 / 3 | Source |
|---|---|---|---|---|---|---|
| II (9470) | 94 | 68 | 60 | 30 | 7.9 / 27.9 / 37.9 / 85.5 | primary: Cambridge Assessment, STEP Examiner's Report 2015 |
| III (9475) | 88 | 65 | 54 | 29 | 11.8 / 37.3 / 51.4 / 85.5 | primary: Cambridge Assessment, STEP Examiner's Report 2015 |

See [GRADE-BOUNDARIES.md](../GRADE-BOUNDARIES.md) for caveats and `data/grade-boundaries.csv` for the data.

## Sources

Both papers are labelled **official**. All three documents are in the STEP Support Programme's public Google Drive folder
<https://drive.google.com/drive/folders/1VSS27_SnSPK4-waM9CG3LGONno_hyZPt>:

- **Mark scheme:** *UCLES, STEP Mark Scheme 2015 (9465/9470/9475)*, file "STEP 2015 Mark Scheme.pdf" (71 pages; Paper II on PDF
  pp. 18–44, Paper III on pp. 45–70). Every Paper II and III page was read. Every mark and mark type comes from it; the working
  was written out in full for this project.
- **STEP Solutions 2015** ("HINTS AND SOLUTIONS 2015.pdf") and **STEP Examiner's Report 2015** ("EXAMINERS REPORT 2015.pdf"):
  used as cross-checks and for marker notes. No disagreement in any final answer.

The questions were read from the database's LaTeX source.

## Slips found

| Paper | Q | Point |
|---|---|---|
| II | 11 | **Database question slip:** the two equations in (ii) print `v` on the right; it must be `u`, the initial speed of B. |
| II | 1 | The official scheme's limit step in (ii) only gives ≤; the PDF shows how to keep the inequality strict. |
| II | 5 | Official scheme prints the quadratic with 4n² for 4n⁴. |
| II | 9 | Official scheme has 3 and 5 swapped in one moment equation. |
| II | 2, 4, 10, 13 | Small wording slips in the official scheme (listed in the PDF). |
| III | 11 | Official scheme describes the force X_i with the wrong direction; its equations need the opposite sense. |

## Per-question index

All 26 questions are official.

| Q | STEP II | Key answer | STEP III | Key answer |
|---|---|---|---|---|
| 1 | Logarithm inequalities and series | Σ1/k² < 1 + ln 2 | Reduction formula and substitution | (2n−2)!π / (2^(2n−1)((n−1)!)²) |
| 2 | Triangle with angles α, 2α | DE = x/2 | Eventual inequality of sequences | only (ii) false |
| 3 | Triangles from rods | T₈ − T₆ = 21 | Conchoids of Nicomedes | area 4π/3 + √3 − 4 ln(2+√3) |
| 4 | Branches of arctangent | h rises from 0 to 2π | Cubics and power sums | θ₂ = −θ₃ |
| 5 | Sum of arctangents | π/4 | Irrationality by least element | ∛2, ∛4 irrational |
| 6 | Integrals with 1 + sin x | −2π³/3 | Complex numbers and reality | exception λ = 2 |
| 7 | Circles bisecting circles | x = (a₂² − a₁²)/4d | The operator x d/dx | sum = 0 |
| 8 | Foci of circles | r₁r₂ + r₂r₃ = 2r₁r₃ | Polar differential equations | r² = 1/(1 + Ae^(2θ)) |
| 9 | Rotating triangle of rods | v₀² = 7ga/2 | Particle on a rail | x₀ = √(v²/k² + 2av/k) |
| 10 | String through the ceiling | tan⁴θ = V²/gh | Rotating rod, two particles | 2hu² = π²a²g − 2πuva |
| 11 | Three particles on a string | second collision θ = π | Rod on a rotating disc | b = Σmd²/Σmd |
| 12 | Coin-toss sequences | C wins with 2/3 | Dice sums mod 6 and 5 | (1 − 6⁻ⁿ)/5 or (1 + 4·6⁻ⁿ)/5 |
| 13 | Cost of flood defence | y = max(0, ln(a/k)/λ) | Two uniform variables | 2 ln 2 and 1/2 |
