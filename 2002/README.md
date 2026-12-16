# 2002

| Paper | Question paper (official database) | Mark scheme | Checks |
|---|---|---|---|
| STEP II | [PDF](https://step.maths.org/sites/default/files/stepdbquestions/02/02-S2.pdf) · [LaTeX](https://step.maths.org/sites/default/files/stepdbquestions/02/02-S2.tex) · [mirror PDF](https://maths.org/step/sites/maths.org.step/files/stepdbquestions/02/02-S2.pdf) | [2002-S2-MS.pdf](2002-S2-MS.pdf) ([source](2002-S2-MS.tex)) | [verify_2002_S2.py](verify/verify_2002_S2.py): 93 checks, all pass |
| STEP III | [PDF](https://step.maths.org/sites/default/files/stepdbquestions/02/02-S3.pdf) · [LaTeX](https://step.maths.org/sites/default/files/stepdbquestions/02/02-S3.tex) · [mirror PDF](https://maths.org/step/sites/maths.org.step/files/stepdbquestions/02/02-S3.pdf) | [2002-S3-MS.pdf](2002-S3-MS.pdf) ([source](2002-S3-MS.tex)) | [verify_2002_S3.py](verify/verify_2002_S3.py): 79 checks, all pass |

Each 2002 paper has **14 questions** (8 pure, 3 mechanics, 3 probability and statistics).

## Grade boundaries

Minimum raw mark for each grade (out of 120: the six best answers count). Shown in each PDF too (box on the first page).

| Paper | S | 1 | 2 | 3 | Cumulative % at S / 1 / 2 / 3 | Source |
|---|---|---|---|---|---|---|
| II (9470) | 90 | 65 | 40 | 32 | not found | **unverified**: secondary source only (Mathsaurus) |
| III (9475) | 77 | 56 | 43 | 32 | not found | **unverified**: secondary source only (Mathsaurus) |

No official document with these figures could be reached for this year, so they come from one secondary table and are not independently checked. See [GRADE-BOUNDARIES.md](../GRADE-BOUNDARIES.md) for the sources and caveats and `data/grade-boundaries.csv` for the data.
The 2002 Paper II grade 2 figure (40) looks unusually low but is the only one found.

## Sources searched

- **Official mark schemes:** none published for 2002, and no Freedom of Information release of them was found.
- **Hints and Answers (UCLES/OCR; Paper II by R. Norden, Paper III by M. Davies, dated 27 October 2002):** brief hints and final
  answers for STEP I, II and III, **no mark allocations**. Scanned copy (page images in a Word file, `2002.docx`) in the STEP Support
  Programme's public ["Mark schemes etc" folder](https://drive.google.com/drive/folders/1VSS27_SnSPK4-waM9CG3LGONno_hyZPt)
  ([file](https://drive.google.com/file/d/12iJJtyba0iOocj2oxQqK4eCq8bptpxX7/view)), linked from step.maths.org/questions. It was
  found after these schemes were written (December 2026), read from the page images, and every Paper II and III answer compared:
  - **Paper II:** all 14 answers agree. For Q8 the booklet says a sketch with zero gradient at x = 0, or one that assumes a = b
    before continuity is imposed, is wrong; this scheme had expected a sketch with a = b, so its sketch marks and figure now follow
    the booklet and Q8 is labelled **adapted**. The rest stay **self-generated** (agreement noted). In Q4(ii) the booklet integrates
    over [0, π] rather than [0, π/2]; both give 4b < (a + 2c)π.
  - **Paper III:** all 14 answers agree; nothing in it changes the marking, so all stay **self-generated**.
  - The booklet's key steps have their own checks in the verify scripts (lines marked "H&A").
- **Expert solutions:** S. Siklos, *Advanced Problems in Mathematics* (Open Book Publishers, 2016, CC BY) solves
  **II Q3** (Problem 28, "Fermat numbers") and **II Q11** (P59, "Equilibrium of rod of non-uniform density"). Our schemes
  were written independently; every answer agrees with the book's. The book's other 2002 problems (P23–P26, P57, P67) are
  from Paper I. No 2002 Paper III question is in the book.

## How the questions were read

The build environment's network policy blocks `step.maths.org`, and no browser was available, so the database's **LaTeX
source** (`02-S2.tex`, `02-S3.tex`) was read through a web-reading tool: verbatim sentences for II Q5, Q6, Q10, Q11 and
III Q9, Q10, and every formula verbatim plus close paraphrase of the instructions for the rest. The key data of every
question were also compared with a text extraction of a copy of the original paper; they agree. No transcription error
affecting the mathematics was found.

Points a marker should know (not misprints unless stated):

| Paper | Q | Point | Used in the scheme |
|---|---|---|---|
| II | 1 | The database source prints the third integrand with √(y² − 1²). | Harmless (1² = 1). |
| II | 5 | No range is given for a or k in the last two parts. | General answer k = (1 ± √((1+3a)/(1−a)))/(2a); only + if 0 < a < 1. |
| II | 7 | AQ and BP are coplanar at λ = 2/3 as well as λ = 0, but are then parallel. | A full answer must rule out λ = 2/3. |
| II | 12 | The approximation is poor for the given numbers (≈ 0.18 vs exact ≈ 0.23): h ≈ 2.7 is too small for a normal approximation. | "Not accurate" is the expected verdict. |
| III | 5 | The quartic has no factorisation over the rationals. | Factors have surd coefficients (from t = 1). |
| III | 6 | Arcs can be joined to the line y = 1 where they touch it, giving further solutions. | Credited, not required. |
| III | 11 | No diagram in the source; every impact is at angle θ to the wall. | Needs 30° < θ for the path to exist. |

## Per-question index

### STEP II

| Q | Topic | Provenance | Key answer |
|---|---|---|---|
| 1 | Three related integrals | self (agrees with Hints and Answers) | third integral = √3 − 1 − π/6 (substitute y = 1/x) |
| 2 | Equations reduced by w = z − 1/z | self (agrees with Hints and Answers) | z = −1 ± √2, (−3 ± √13)/2; octic: (±1 ± √5)/2, 1 ± √2, (−1 ± √17)/4 |
| 3 | Fermat numbers | self (agrees with Hints and Answers; Siklos P28) | F₀…F_{k−1} = F_k − 2; pairwise coprime; infinitely many primes |
| 4 | Inequalities from positive integrands | self (agrees with Hints and Answers) | integrate over [0,1], [0,π/2], and f(1/x) over [p,q] |
| 5 | The logistic map | self (agrees with Hints and Answers) | k = 1/(1−a); k = (1 ± √((1+3a)/(1−a)))/(2a) |
| 6 | Lines in an inclined plane | self (agrees with Hints and Answers) | sin α sin β = 1/√2, β = π/3; sin²φ = (5 − √13)/8 |
| 7 | Lines at 45° to two given lines | self (agrees with Hints and Answers) | directions i, i+2j+2k; cos = 1/3; λ = 1 ± √(2/3) |
| 8 | A differential equation with \|eˣ − 1\| | adapted (2002 Hints and Answers) | a = b; y = exp(eˣ − x + 1) (x ≥ 0), exp(x − eˣ + 3) (x ≤ 0); limits 0, e³ |
| 9 | A projectile over two walls | self (agrees with Hints and Answers) | tan α = h(a+b)/(ab); δV > 0 iff h > ab/(a+b) |
| 10 | Marathon runners | self (agrees with Hints and Answers) | min T = 3 at t = 3/4; max gap 81/40 = 2.025 km |
| 11 | A non-uniform beam against a wall | self (agrees with Hints and Answers; Siklos P59) | greatest μ = 1/3 |
| 12 | Coins, days and normal approximations | self (agrees with Hints and Answers) | not accurate (h ≈ 2.7) |
| 13 | A transformed distribution function | self (agrees with Hints and Answers) | G′ = 2F′/(2 − F)²; bounds by comparing integrands |
| 14 | Accidents on a circular island | self (agrees with Hints and Answers) | P(R₂ \| X = 2) = 48/(48 + 45e^{1/3} + 25e^{−1/3}) ≈ 0.373 |

### STEP III

| Q | Topic | Provenance | Key answer |
|---|---|---|---|
| 1 | Area and volume for y = ln x / x | self (agrees with Hints and Answers) | area ½(ln a)² → ∞; volume → 2π |
| 2 | Telescoping inverse tangents | self (agrees with Hints and Answers) | sums π/4 and π/2 |
| 3 | Solutions of a√x − √(x−b) = c | self (agrees with Hints and Answers) | min √(b(a²−1)); x = 9/4; x = 4, 49/16 |
| 4 | Cubes differing by the sum of squares | self (agrees with Hints and Answers) | (0,0), (0,1), (−1,0), (−1,1) |
| 5 | Factorising a quartic | self (agrees with Hints and Answers) | (x² + (3−√2)x + 1 − 2√2)(x² + (3+√2)x + 1 + 2√2) |
| 6 | y⁴(y′)⁴ = (y² − 1)² | self (agrees with Hints and Answers) | circles (x ± ½)² + y² = 1; hyperbolas y² − (x ± ½)² = 1; y = ±1 |
| 7 | A cos² identity and a distance inequality | self (agrees with Hints and Answers) | (a − c)² ≤ 2b² ≤ (a + c)² |
| 8 | Ptolemy's theorem by complex numbers | self (agrees with Hints and Answers) | equal arguments; modulus identity |
| 9 | Fluid in a tilted container | self (agrees with Hints and Answers) | k < ½tan θ: x/a = ⅓√(2k/tan θ), y/a = ⅓√(2k tan θ) |
| 10 | A cylinder with two particles | self (agrees with Hints and Answers) | F/R = (sin θ + cos θ)/(2(2cos θ + sin θ − 1)) reaches μ at 60° |
| 11 | Bouncing into a 30° corner | self (agrees with Hints and Answers) | e = tan(θ−30°)/tan θ; v₁/u₁ = cos θ / cos(θ−30°) |
| 12 | Tossing until two tails | self (agrees with Hints and Answers) | E = (2−p)/(1−p)²; winnings p(2−p)/(1−p)² |
| 13 | Minimum of exponential variables | self (agrees with Hints and Answers) | median 10 ln 2 ≈ 6.9 min |
| 14 | Wins, losses and draws | self (agrees with Hints and Answers) | Cov(W,L) = −m/9; ratio −½ |
