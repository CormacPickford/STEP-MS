# 2008

| Paper | Question paper (official database) | Mark scheme | Checks |
|---|---|---|---|
| STEP II | [PDF](https://step.maths.org/sites/default/files/stepdbquestions/08/08-S2.pdf) · [LaTeX](https://step.maths.org/sites/default/files/stepdbquestions/08/08-S2.tex) · [mirror PDF](https://maths.org/step/sites/maths.org.step/files/stepdbquestions/08/08-S2.pdf) | [2008-S2-MS.pdf](2008-S2-MS.pdf) ([source](2008-S2-MS.tex)) | [verify_2008_S2.py](verify/verify_2008_S2.py): 69 checks, all pass |
| STEP III | [PDF](https://step.maths.org/sites/default/files/stepdbquestions/08/08-S3.pdf) · [LaTeX](https://step.maths.org/sites/default/files/stepdbquestions/08/08-S3.tex) · [mirror PDF](https://maths.org/step/sites/maths.org.step/files/stepdbquestions/08/08-S3.pdf) | [2008-S3-MS.pdf](2008-S3-MS.pdf) ([source](2008-S3-MS.tex)) | [verify_2008_S3.py](verify/verify_2008_S3.py): 68 checks, all pass |

From 2008 each paper has **13 questions** (8 pure, 3 mechanics, 2 probability and statistics); the six best answers count.

## Grade boundaries

Minimum raw mark for each grade (out of 120: the six best answers count). Shown in each PDF too (box on the first page).

| Paper | S | 1 | 2 | 3 | Cumulative % at S / 1 / 2 / 3 | Source |
|---|---|---|---|---|---|---|
| II (9470) | 94 | 69 | 58 | 35 | 12.2 / 36.0 / 50.3 / 81.8 | primary: Cambridge Assessment, STEP Examiners' Report 2008, p. 18 |
| III (9475) | 82 | 63 | 52 | 34 | 13.0 / 38.0 / 56.9 / 82.1 | primary: Cambridge Assessment, STEP Examiners' Report 2008, p. 18 |

See [GRADE-BOUNDARIES.md](../GRADE-BOUNDARIES.md) for caveats and `data/grade-boundaries.csv` for the data.

## Sources searched

- **Official mark scheme, Paper II: found and used.** *UCLES, S II 2008 Marking Version* (22 typed pages, a Word document, so
  the text is exact). It is not on Cambridge's website. A copy is in the STEP Support Programme's public Google Drive folder of
  past schemes (<https://drive.google.com/drive/folders/1VSS27_SnSPK4-waM9CG3LGONno_hyZPt>, file "2008 SII mark scheme.pdf").
  Every page was read. Every mark, mark type and marker note in the Paper II scheme comes from it, so all 13 questions are
  labelled **official**. In Q13(ii) the scheme gives only "M1 for a correct listing of all cases" and two section totals of 6;
  the split of the other marks there is this project's and is marked "project split" in the PDF. The scheme gives outline
  working; the full working shown was written for this project.
- **Official mark scheme, Paper III: none found.** The same Drive folder has no 2008 Paper III scheme. Its complete listing
  (68 files, read through `https://drive.google.com/embeddedfolderview?id=1VSS27_SnSPK4-waM9CG3LGONno_hyZPt`, which does not
  lazy-load) has four 2008 files: the SII mark scheme, the Examiners' Report, "STEP Solutions 2008.pdf" and STEP I solutions.
  A web search found no Paper III scheme either. Paper III is therefore
  **adapted** from the official Solutions booklet below. The mark allocations are this project's, in the style of the official
  2008 Paper II scheme.
- **Official STEP Solutions 2008 (Cambridge Assessment, 60 pages, text PDF):** full or outline worked solutions to every question
  of all three papers; Paper II on pp. 37–48, Paper III on pp. 49–59. On Physics & Maths Tutor:
  `https://pmt.physicsandmathstutor.com/download/Admissions/STEP/Solutions-and-Reports/2008 Solutions.pdf`.
  **All 26 final answers agree** with these schemes (III Q12: see below).
- **Official STEP Examiners' Report 2008 (18 pages):** comments on every question (Paper II pp. 11–15, Paper III pp. 16–17) and the
  grade boundaries (p. 18). On Physics & Maths Tutor (`.../2008 Examiners' Report.pdf`) and in the Drive folder.
- **Expert solutions:** S. Siklos, *Advanced Problems in Mathematics* (Open Book Publishers, 2016, CC BY) has no 2008 question.

## How the questions were read

The database's LaTeX source (`08-S2.tex`, `08-S3.tex`) was downloaded directly from step.maths.org. The official Paper II scheme
and the Solutions booklet confirm the reading of every question. No transcription slip that matters was found.

Points a marker should know:

| Paper | Q | Point | Used in the scheme |
|---|---|---|---|
| II | 6 | **Official scheme slip:** it lists the fourth zero in [−π, π] as −41π/42. The zero is +41π/42 (n = 2 in x = 4nπ/7 − π/6); the Solutions booklet has it right and f(−41π/42) ≠ 0. | Corrected to +41π/42. |
| II | 8 | **Official scheme slip:** for Q it writes "AP : PB = 1 − λ : λ"; it means AQ : QB = λ : 1 − λ. The formula for **q** is right. | Corrected wording. |
| II | 13 | The scheme writes "since n > 2"; n ≥ 2 is enough. Its (ii) marks are given only as totals. | Project split, labelled. |
| II | 3 | The examiners gave 5/6 for the direct "w.l.o.g. a ≤ b ≤ c" argument instead of a proof by contradiction. | Reproduced. |
| III | 12 | The booklet's n ≈ 78 uses 1.96² ≈ 4. With 1.96, n ≈ 81.4, so the least n is 82; the exact (non-normal) probability crosses 5% between n = 81 (0.0498) and n = 82 (0.0512). | Accept 78 to 82. |
| III | 13 | With the given approximations E ≈ 2 ln 20 ≈ 6; the true value for n = 40 000 is 6.28 (Euler's constant is dropped). | 6 expected; note added. |
| III | 5 | The booklet divides by T_n ("provided that neither denominator is zero"); the scheme's induction avoids this. | Booklet route credited if the zero case is addressed. |
| III | 7 | "Can be chosen" in (i): the triangles must alternate in orientation; with all four the same way PQRS is not a parallelogram in general. | Noted. |

## Per-question index

### STEP II

| Q | Topic | Provenance | Key answer |
|---|---|---|---|
| 1 | An iterated map of the plane | official | (0, 1), (1, −1); a = 0, b = −1 |
| 2 | Partial fractions and a nine-figure decimal | official | A = ½, B = 1, C = ½, D = −½; 11000/8181 ≈ 1.34457890 |
| 3 | Proof by contradiction | official | x²(1 − x) ≤ 4/27; at least one ≤ 4/27; at least one ≤ ¼ |
| 4 | The angle between radius and normal | official | tan θ = a\|y² − x²\|; tan θ = a/√(1 − a²) |
| 5 | Comparing two integrals | official | ln 2 > (1/√2) ln(1 + √2) |
| 6 | A sum of two sinusoids | official (one slip corrected) | period 4π; zeros −31π/42, −π/6, 17π/42, 41π/42; f = 2 at 11π/6 |
| 7 | A family of first-order differential equations | official | y = (n+1)(1+xⁿ)^(1/n) / ((n+2) − (1+xⁿ)^(1+1/n)) |
| 8 | The angle bisector | official | λ = b/(a + b); OQ² − OP² = (b − a)² |
| 9 | A fast bowler | official | tan α = 8 − √(63 + 4h/5); h > 5/4; 3.6° below horizontal |
| 10 | A billiards shot | official | tan α tan β = e, γ = α; KE lost 1 − e² |
| 11 | A particle on a rough wedge | official | tan θ = k/(k + 1); a = 5(3 − 4μ)g / (3(7 − μ)) |
| 12 | Three judges | official | p = 2/3; t = ½ |
| 13 | Counters between two bags | official (part (ii) split by the project) | n/(n + k), k = 0; 2k(n − 1)/((n + k)(n + k − 1)), k = n − 1 or n |

### STEP III

| Q | Topic | Provenance | Key answer |
|---|---|---|---|
| 1 | Four simultaneous equations | adapted (2008 Solutions) | x, y = 3/7 ± (2/35)√30; a, b = ½ ∓ √30/36 |
| 2 | Sums of powers | adapted (2008 Solutions) | S₃ = n²(n+1)²/4; S₄ = n(n+1)(2n+1)(3n²+3n−1)/30 |
| 3 | An ellipse, its focus and a circle | adapted (2008 Solutions) | y_T = b sin θ/(1 + e cos θ); ST = a |
| 4 | Inequalities for arcosh x | adapted (2008 Solutions) | three inequalities by repeated integration |
| 5 | A recurrence and an invariant | adapted (2008 Solutions) | T_n = rⁿT₀, r = x ± √(x² − 1) |
| 6 | Differential equations solved through p = y′ | adapted (2008 Solutions) | y = −¾x²; y = −½e^(−2x−½) |
| 7 | Equilateral triangles in the Argand diagram | adapted (2008 Solutions) | 2c = (a+b) + i√3(a − b) clockwise; Napoleon |
| 8 | Sums of recurrent series | adapted (2008 Solutions) | S = 2x/(3(2 − x)); T = (4 + 6x)/((2 − x)(1 − 2x)) |
| 9 | Friction and a periodic force | adapted (2008 Solutions) | μ = sin πT₀; μ₀ ≈ 0.7246; period-2 motion |
| 10 | Hanging elastic strings | adapted (2008 Solutions) | L = L₀(1 + Mg/2λ); energy 2λ(L − L₀)²/(3L₀) |
| 11 | A wheel, a falling mass and a resisting couple | adapted (2008 Solutions) | ½ω₀T = 2πn₂; I formula |
| 12 | A Laplace-distributed frog | adapted (2008 Solutions) | Var X = 2; n ≈ 82 (booklet 78) |
| 13 | Tying string ends | adapted (2008 Solutions) | E = Σ 1/(2k − 1) ≈ 2 ln 20 ≈ 6 |

## Open work

- If an official 2008 Paper III mark scheme turns up (e.g. through an FOI request to Cambridge University Press & Assessment),
  replace the Paper III allocations with it and relabel it official.
