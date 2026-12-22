# 2016

| Paper | Question paper (official database) | Mark scheme | Checks |
|---|---|---|---|
| STEP II | [PDF](https://step.maths.org/sites/default/files/stepdbquestions/16/16-S2.pdf) · [LaTeX](https://step.maths.org/sites/default/files/stepdbquestions/16/16-S2.tex) · [mirror PDF](https://maths.org/step/sites/maths.org.step/files/stepdbquestions/16/16-S2.pdf) | [2016-S2-MS.pdf](2016-S2-MS.pdf) ([source](2016-S2-MS.tex)) | [verify_2016_S2.py](verify/verify_2016_S2.py): 41 checks, all pass |
| STEP III | [PDF](https://step.maths.org/sites/default/files/stepdbquestions/16/16-S3.pdf) · [LaTeX](https://step.maths.org/sites/default/files/stepdbquestions/16/16-S3.tex) · [mirror PDF](https://maths.org/step/sites/maths.org.step/files/stepdbquestions/16/16-S3.pdf) | [2016-S3-MS.pdf](2016-S3-MS.pdf) ([source](2016-S3-MS.tex)) | [verify_2016_S3.py](verify/verify_2016_S3.py): 35 checks, all pass |

Each paper has **13 questions** (8 pure, 3 mechanics, 2 probability and statistics); the six best answers count.

## Grade boundaries

Minimum raw mark for each grade (out of 120). Shown in each PDF too (box on the first page).

| Paper | S | 1 | 2 | 3 | Cumulative % at S / 1 / 2 / 3 | Source |
|---|---|---|---|---|---|---|
| II (9470) | 95 | 74 | 65 | 31 | 8.0 / 26.5 / 37.3 / 81.6 | primary: Cambridge Assessment, STEP Examiners' Report 2016 |
| III (9475) | 88 | 64 | 55 | 32 | 11.0 / 36.6 / 50.1 / 85.1 | primary: Cambridge Assessment, STEP Examiners' Report 2016 |

See [GRADE-BOUNDARIES.md](../GRADE-BOUNDARIES.md) for caveats and `data/grade-boundaries.csv` for the data.

## Sources

Both papers are labelled **official**. All three documents are in the STEP Support Programme's public Google Drive folder
<https://drive.google.com/drive/folders/1VSS27_SnSPK4-waM9CG3LGONno_hyZPt>:

- **Mark scheme:** *STEP Mark Schemes 2016 (9465/9470/9475)*, file "MARK SCHEMES STEP 2016.pdf" (72 pages; Paper II on PDF
  pp. 18–44, Paper III on pp. 45–70). Every Paper II and III page was read. Every mark and mark type comes from it; the working
  was written out in full for this project.
- **STEP Solutions 2016** ("SOLUTIONS STEP 2016.pdf"): used as a cross-check (hints only, no marks).
- **STEP Examiners' Report 2016** ("EXAMINERS REPORT STEP 2016.pdf"): grade boundaries only; it has no comments on the questions.

The questions were read from the database's LaTeX source.

## Errors found in the official scheme

**Do not mark Paper II from the official scheme without these corrections.**

| Paper | Q | Point |
|---|---|---|
| II | 4(ii) | **Wrong final answer:** gives tan θ = (4−√7)/3; it is **−(4−√7)/3**. |
| II | 4(i) | **Wrong working:** x²−1 printed for x²+1, then (x−1/x)² ≥ 4, which is false. |
| II | 9(ii) | **Wrong final answer:** gives b = Ma/(M+m)²; it is **Ma/(M+m)**. |
| II | 3 | Case a = 0 missed in (ii); the reason for no roots when n is even is insufficient. |
| II | 2, 6, 8, 10 | Small slips in working or guidance (listed in the PDF). |
| III | 5, 6, 8, 12 | Small gaps or wording slips; no wrong final answer found. |

## Per-question index

All 26 questions are official.

| Q | STEP II | Key answer | STEP III | Key answer |
|---|---|---|---|---|
| 1 | Tangents to a semicubical parabola | 4y² = 3x − 1 | A reduction formula | Iₙ = π C(2n−2, n−1) / (2^(2n−2) (b−a²)^(n−1/2)) |
| 2 | A symmetric cubic | x = −2, 1, 2 and 0, 2, 4 | Normals to a parabola | T lies on x = −a |
| 3 | Truncated exponential series | 1 root (n odd), 0 (n even) | Integrals of the form (P/Q)eˣ | P = x² − 2x |
| 4 | Range of a trigonometric quotient | x = ±1, tan θ = −(4−√7)/3 | Series by differences | two-sided sum 2 cosech y |
| 5 | Binomial identities | proofs | Product of primes | < 4ⁿ |
| 6 | Chebyshev differential equation | y₂ₙ = 2yₙ² − 1 | sech x = a tanh x + b | two points iff a < b < √(a²+1) |
| 7 | Integrals by reflection | π/4, π/8 − ¼ln 2, (π/8)ln 2 twice | Roots of unity | product of chords n |
| 8 | Sums estimated by integrals | Σr⁻⁴ ≈ 1.08 | Functional equations | x, 2x/(x²+1), ½ − x |
| 9 | Bullet and block | b = Ma/(M+m), c = mMa/(M+m)² | Particle on three springs | period 2π√(4mla / (3(4a−√3 l)λ)) |
| 10 | Wire triangle on a peg | μ ≥ 2 tan θ (1 + sin θ) | Circle on an inclined plane | 6 tan α tan β < 1 |
| 11 | Collisions | u sin(θ+α) = v sin(θ+β) | Car at constant power | X₁ > X₂ |
| 12 | Matching cards | Σ(−1)^(k+1)/k! | Chebyshev's inequality | proofs |
| 13 | Normal approximations | Stirling's formula | Kurtosis | κ/n |
