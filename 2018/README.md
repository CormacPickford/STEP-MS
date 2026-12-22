# 2018

| Paper | Question paper (official database) | Mark scheme | Checks |
|---|---|---|---|
| STEP II | [PDF](https://step.maths.org/sites/default/files/stepdbquestions/18/18-S2.pdf) · [LaTeX](https://step.maths.org/sites/default/files/stepdbquestions/18/18-S2.tex) · [mirror PDF](https://maths.org/step/sites/maths.org.step/files/stepdbquestions/18/18-S2.pdf) | [2018-S2-MS.pdf](2018-S2-MS.pdf) ([source](2018-S2-MS.tex)) | [verify_2018_S2.py](verify/verify_2018_S2.py): 56 checks, all pass |
| STEP III | [PDF](https://step.maths.org/sites/default/files/stepdbquestions/18/18-S3.pdf) · [LaTeX](https://step.maths.org/sites/default/files/stepdbquestions/18/18-S3.tex) · [mirror PDF](https://maths.org/step/sites/maths.org.step/files/stepdbquestions/18/18-S3.pdf) | [2018-S3-MS.pdf](2018-S3-MS.pdf) ([source](2018-S3-MS.tex)) | [verify_2018_S3.py](verify/verify_2018_S3.py): 40 checks, all pass |

Each paper has **13 questions** (8 pure, 3 mechanics, 2 probability and statistics); the six best answers count.

## Grade boundaries

Minimum raw mark for each grade (out of 120). Shown in each PDF too (box on the first page).

| Paper | S | 1 | 2 | 3 | Source |
|---|---|---|---|---|---|
| II | 100 | 77 | 65 | 36 | secondary (Mathsaurus) only; no primary document found |
| III | 87 | 59 | 49 | 27 | secondary (Mathsaurus) only; no primary document found |

See [GRADE-BOUNDARIES.md](../GRADE-BOUNDARIES.md) for caveats and `data/grade-boundaries.csv` for the data.

## Sources

Both papers are labelled **official**. The documents are in the STEP Support Programme's public Google Drive folder
<https://drive.google.com/drive/folders/1VSS27_SnSPK4-waM9CG3LGONno_hyZPt>. For 2018 each paper has one combined file
holding the examiner's report, hints and solutions, and mark scheme:

- "STEP 2_Examiners Report_Hints _ Solutions_Mark Schemes 2018.pdf" (62 pages; mark scheme on pp. 33–61)
- "STEP 3_Examiners Report_Hints _ Solutions_Mark Schemes 2018.pdf" (62 pages; mark scheme on pp. 33–61)

Every mark scheme page was read. Every mark comes from the scheme (its G graph marks are shown as B); the working was
written out in full for this project. The examiner's report comments are used in the markers' notes. The Paper III scheme
prints no marker guidance, so that column is this project's.

The questions were read from the database's LaTeX source. II Q8 calls its solutions y(x) although the equations are in t.

## Slips and gaps in the official scheme

| Paper | Q | Point |
|---|---|---|
| II | 3(i) | **Wrong range:** prints −1 ≤ f′(x) ≤ ½; it is −1 ≤ f′(x) ≤ −½. |
| II | 8(iii) | **Wrong description:** says both curves have decreasing gradient; both are S-shaped. Also prints 0 > e^(−βx/3) for 1 > e^(−βx/3). |
| II | 1 | c for a in the first substitution. |
| II | 2 | The argument that f″ < 0 implies concavity is incomplete. |
| II | 6(ii) | Says two factors of 7 where there are three (n = 6). |
| III | 2(ii) | The n = 1 step uses (i) at n = 0, which (i) does not state. |
| III | 7(i) | (cot θ − 1) for (cot θ − i); does not say the n roots are distinct. |
| III | 8(i) | Subtracts two divergent integrals (the question says to ignore convergence). |
| III | 13(ii) | t² for t⁴ in the series. |

## Per-question index

All 26 questions are official.

| Q | STEP II | Key answer | STEP III | Key answer |
|---|---|---|---|---|
| 1 | Palindromic quartic | (b+2)² = 4a², a² > 2b+4 | Two curves and a quadratic | greatest value 3 |
| 2 | Concave functions | 3√3/2, 3√3/8 | Derivatives of e^(−x²) | y² > product of neighbours |
| 3 | Rotational symmetry | π/12 | Factorised differential operator | two cases each |
| 4 | Trigonometric equations | x = y = π/3 | Tangents to a hyperbola | x² + y² = a² − b² |
| 5 | Series and integrals | ln((1+p)/(1+q)) | AM–GM by induction | equality iff all equal |
| 6 | Factorial equations | (n, m) = (4, 10) and three smaller | Chords of the unit circle | p(q+q*) = 2 |
| 7 | Vectors in a triangle | λ = μν | Sum of 1/m² | π²/6 |
| 8 | Two growth equations | y₁ above y₂ | Periodic integrands | 1 − ln 2, 2 − ln(16/3) |
| 9 | Beads on a wire | e = ⅓ | Repeated collisions | A = 3v₀−17u₀, B = 18u₀−3v₀ |
| 10 | Ant on a string | return time Te^k | Disc and particle | 3π√(3a/5g) |
| 11 | Motorbike | μdg/(b−μh) | String going slack | sin²α = (1+√3)/4 |
| 12 | Coin game | h = N; about £3 | Order statistics | k/(n+1) |
| 13 | Pass the parcel | Aₙ = ¼ + 2^(−n−1) | Poisson pgfs | E(Z) < λ fails at 3π/2 |
