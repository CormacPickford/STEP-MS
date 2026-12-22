# 2010

| Paper | Question paper (official database) | Mark scheme | Checks |
|---|---|---|---|
| STEP II | [PDF](https://step.maths.org/sites/default/files/stepdbquestions/10/10-S2.pdf) · [LaTeX](https://step.maths.org/sites/default/files/stepdbquestions/10/10-S2.tex) · [mirror PDF](https://maths.org/step/sites/maths.org.step/files/stepdbquestions/10/10-S2.pdf) | [2010-S2-MS.pdf](2010-S2-MS.pdf) ([source](2010-S2-MS.tex)) | [verify_2010_S2.py](verify/verify_2010_S2.py): 49 checks, all pass |
| STEP III | [PDF](https://step.maths.org/sites/default/files/stepdbquestions/10/10-S3.pdf) · [LaTeX](https://step.maths.org/sites/default/files/stepdbquestions/10/10-S3.tex) · [mirror PDF](https://maths.org/step/sites/maths.org.step/files/stepdbquestions/10/10-S3.pdf) | [2010-S3-MS.pdf](2010-S3-MS.pdf) ([source](2010-S3-MS.tex)) | [verify_2010_S3.py](verify/verify_2010_S3.py): 45 checks, all pass |

Each paper has 13 questions (8 pure, 3 mechanics, 2 probability and statistics); the six best answers count.
**All 26 questions are labelled official.**

## Grade boundaries

Minimum raw mark for each grade (out of 120). Shown in each PDF too.

| Paper | S | 1 | 2 | 3 | Cumulative % at S / 1 / 2 / 3 | Source |
|---|---|---|---|---|---|---|
| II (9470) | 105 | 79 | 64 | 40 | 9.6 / 30.2 / 48.1 / 82.4 | primary: Cambridge Assessment, STEP Examiners' Report 2010 |
| III (9475) | 78 | 56 | 46 | 29 | 15.3 / 41.7 / 60.1 / 88.7 | primary: Cambridge Assessment, STEP Examiners' Report 2010 |

See [GRADE-BOUNDARIES.md](../GRADE-BOUNDARIES.md) for caveats and `data/grade-boundaries.csv` for the data.

## Sources

All are in the STEP Support Programme's public Google Drive folder of past schemes
(<https://drive.google.com/drive/folders/1VSS27_SnSPK4-waM9CG3LGONno_hyZPt>):

- **Official mark scheme, Paper II:** "STEP 2 Final m-s Qs1-8 2010.pdf" (9 pages) and "... Qs9-13 2010.pdf" (7 pages).
- **Official mark scheme, Paper III:** "STEP Mathematics 3 2010 MS.pdf" (25 pages).
- **STEP Solutions 2010** (Paper II hints pp. 43-52, Paper III solutions pp. 53-59) and **STEP Examiners' Report 2010**, used
  as cross-checks and for the grade boundaries.

Every page of the mark schemes was read as an image. Marks and mark types are Cambridge's. The schemes give outline working;
the fuller working in the PDFs was written for this project. Questions were read from the database's LaTeX source.

## Points a marker should know

| Paper | Q | Point | Used in the scheme |
|---|---|---|---|
| II | 2 | The restriction 0 < α < π was lost in printing (Examiners' Report), so (ii) asks for *all* α. The official scheme lists 0, 2π/3 and cos⁻¹(−1/6) and says to ignore general solutions. | Official marks kept; the full solution set is given in a note. |
| II | 6 | **Official scheme slip** (also in the Solutions booklet): x² = 1/12 + (√6/3 − x)² should be 1/3 + (√6/3 − x)². As printed it does not give the stated x = √6/4. The final answer √6/12 is right. | Corrected and flagged. |
| II | 9 | Official scheme typo: dy₂/dt = 0 should be dy₁/dt = 0. | Corrected. |
| III | 3 | The official reason for n = 8 ("x⁸ = 1 so n is a multiple of 8") is incomplete: the roots have order exactly 8. | Note added. |
| III | 4 | "Does the result hold if a = c is allowed?" Yes for complex common roots; not if only real roots are meant. | Note added. |
| III | 7 | The inverse-cosine route is only locally valid; the degree is \|m\|. | Note added. |

## Per-question index

### STEP II

| Q | Topic | Provenance | Key answer |
|---|---|---|---|
| 1 | Osculating circle | official | centre (π/4 − 1/2, 5/2 − π/4), radius 1/√2 |
| 2 | Eustace's integrals | official | right iff cos α = 1, −1/2, −1/6 |
| 3 | A Fibonacci formula | official | F₆ = 8; sum = 1 |
| 4 | A symmetric integral | official | a/2; 1/2; √2π/4; ln 2 |
| 5 | Vectors and a cone | official | cos 2α = 1/3; (4, 1, 1); double cone |
| 6 | Regular tetrahedron | official (one slip corrected) | PD = √(2/3); r = √6/12 |
| 7 | A cubic with one real root | official | x = q^(1/3) + q^(2/3) |
| 8 | Damped sine areas | official | sum = e^(−π/2)/2 |
| 9 | Colliding projectiles | official (one typo corrected) | 2h cot β < b < 4h cot β |
| 10 | Chain of elastic collisions | official | n = 7 |
| 11 | A supported rod | official | cot α = 3 tan θ + 2 cot β; α = 15° |
| 12 | A two-step density | official | M = 1/(2a) or 1 − 1/(2b) |
| 13 | Chess challenge | official | play Pardeep twice |

### STEP III

| Q | Topic | Provenance | Key answer |
|---|---|---|---|
| 1 | Adding a value to a data set | official | D = n[(n+1)B + (x − A)²]/(n+1)² |
| 2 | Hyperbolic integrals | official | a/(2 sinh a); (a + ln coth(a/2))/(2 cosh a); π/(4 cosh(a/2)) |
| 3 | Primitive roots of unity | official | n = 8 for x⁴ + 1 |
| 4 | Common roots | official | b = 1, (1 ± √5)/4 |
| 5 | A straight-edge construction | official | T on x + y = 0 |
| 6 | Rotations of a sphere | official | axis (0, −sin λ, sin φ cos λ) |
| 7 | cos(m arcsin x) | official | degree \|m\| polynomial in sin θ |
| 8 | Quotient-rule integration | official | y = 4 + 5 sin x + k(1 + cos x + 2 sin x) |
| 9 | Particles on a curved block | official | m/M ≥ (π − 1)/3 |
| 10 | Bead and elastic string | official | period 2π√(mac(b−a)/(λb(b−a−c))) |
| 11 | Bullet and block | official | total distance muv/(2(M+m)μg) |
| 12 | Shooting contest | official | E = α/a + β/b |
| 13 | Correlated variables | official | a = ρ₁₃, b = (ρ₂₃ − ρ₁₂ρ₁₃)/√(1 − ρ₁₂²) |
