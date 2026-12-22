# 1999

| Paper | Question paper (official database) | Mark scheme | Checks |
|---|---|---|---|
| STEP II | [PDF](https://step.maths.org/sites/default/files/stepdbquestions/99/99-S2.pdf) · [LaTeX](https://step.maths.org/sites/default/files/stepdbquestions/99/99-S2.tex) · [mirror PDF](https://maths.org/step/sites/maths.org.step/files/stepdbquestions/99/99-S2.pdf) | [1999-S2-MS.pdf](1999-S2-MS.pdf) ([source](1999-S2-MS.tex)) | [verify_1999_S2.py](verify/verify_1999_S2.py): 51 checks, all pass |
| STEP III | [PDF](https://step.maths.org/sites/default/files/stepdbquestions/99/99-S3.pdf) · [LaTeX](https://step.maths.org/sites/default/files/stepdbquestions/99/99-S3.tex) · [mirror PDF](https://maths.org/step/sites/maths.org.step/files/stepdbquestions/99/99-S3.pdf) | [1999-S3-MS.pdf](1999-S3-MS.pdf) ([source](1999-S3-MS.tex)) | [verify_1999_S3.py](verify/verify_1999_S3.py): 35 checks, all pass |

Each 1999 paper has **14 questions** (8 pure, 3 mechanics, 3 probability and statistics).

## STEP III's missing booklet

An official *Hints and Answers* booklet for STEP III 1999 existed: its title ("STEP Mathematics III 1999: hints and
answers") shows through page 5 of the Paper II booklet in the scan `1999.docx`. No copy of it was found (the STEP Support
Programme's public folder, Physics & Maths Tutor and web search, December 2026). Cormac chose to finish Paper III without it
(22 December 2026). If a copy turns up, check the Paper III schemes against it and relabel as needed.

## Grade boundaries

**Not published / not found** for either paper. See [GRADE-BOUNDARIES.md](../GRADE-BOUNDARIES.md).

## Sources

- **Official mark schemes:** none found.
- **Hints and Answers** (S. Siklos, dated 20 December 1999): outline solutions and final answers for every Paper II
  question, **no mark allocations**. Scanned copy (`1999.docx`) in the STEP Support Programme's public
  [folder](https://drive.google.com/file/d/1bvpwioTQuHugypH5790nltCq7YsEz0Va/view), read from the page images. All 14
  Paper II schemes are **adapted** from it. The mark allocations are this project's own.
- **S. Siklos, *Advanced Problems in Mathematics*** (CC BY 4.0): III Q1 and Q2 are **adapted** from it (Problems 35, 36).
  It also solves II Q6, Q7, Q8, Q10, Q11 and Q13, used as a second check: all agree. The other 12 Paper III schemes are
  **self-generated**.
- **Question papers:** database LaTeX source, compared with a second typeset copy on Physics & Maths Tutor (typeset 2006,
  so not a scan of the 1999 printing).

## Errors found

| Where | Q | Note |
|---|---|---|
| Paper II | 2(ii) | The hypotheses force q < 0, so the square root is not real for small n; the result assumes pn² + q ≥ 0. |
| Paper II | 11 | The final distance needs modulus signs. |
| Paper III | 6 | n must be a positive odd integer. |
| Paper III | 8 | "y(t)" should read y(x). |
| Paper III | 11 | Idealisation: with finite friction the hoop would slip before losing contact. |
| Hints and Answers II | 9 | 4v² for 2v²; k₁ for k₂ in the outer equation of motion. |

## Per-question index

### STEP II

| Q | Topic | Provenance | Key answer |
|---|---|---|---|
| 1 | Ordering very large numbers | adapted (1999 Hints and Answers) | a₆ < a₁ < a₃ < a₂ < a₄ < a₇ < a₅ |
| 2 | Discriminants | adapted (1999 Hints and Answers) | n = 6, 7, 8, 9 |
| 3 | Derivatives of e^(−x³) | adapted (1999 Hints and Answers) | degree 2n, leading coefficient (−3)ⁿ |
| 4 | Binomial identities | adapted (1999 Hints and Answers) | proofs |
| 5 | 5 cos x + 12 sin x = 7 | adapted (1999 Hints and Answers) | cos α = (35 ∓ 12√120)/169 |
| 6 | Möbius substitutions | adapted (1999 Hints and Answers) | (19/12)ln 3 − (29/12)ln 2 − 1/6 |
| 7 | Curve sketching | adapted (1999 Hints and Answers) | one stationary point, x = a |
| 8 | A sum of sines | adapted (1999 Hints and Answers) | (n+1)²/4 + cot²(π/2n)/4 |
| 9 | Fragments of a star | adapted (1999 Hints and Answers) | max distance ∛(2k₂/(3(b²−u²))) |
| 10 | A chain of collisions | adapted (1999 Hints and Answers) | N−1 impacts |
| 11 | A rotating target | adapted (1999 Hints and Answers) | 2R·\|sin(ω√(V²−Rg)/g)\| |
| 12 | Three manufacturers | adapted (1999 Hints and Answers) | p = 1/3 and p = 0 |
| 13 | Breaking a stick | adapted (1999 Hints and Answers) | mean 2 ln 2 − 1, variance 2 − 4 ln² 2 |
| 14 | When to stop throwing | adapted (1999 Hints and Answers) | stop on 5 or 6 (4 either way); value 4 |

### STEP III

| Q | Topic | Provenance | Key answer |
|---|---|---|---|
| 1 | Roots of a cubic | adapted (Siklos P35) | AP iff 2p³ − 9pq + 27r = 0 |
| 2 | Counting roots | adapted (Siklos P36) | one root; two roots |
| 3 | Limits of sums | self-generated | ln 2; π/4 |
| 4 | Regular polyhedra | self-generated | five solids |
| 5 | Fibonacci identities | self-generated | proofs |
| 6 | x^(2/n) + y^(2/n) = a^(2/n) | self-generated | area 3πa²/8 |
| 7 | A group | self-generated | excluded −1/a; {0, −2/a} |
| 8 | A piecewise oscillator | self-generated | y = sin(nx)/n |
| 9 | Ring and shell attraction | self-generated | zero force inside the shell |
| 10 | A collapsing chain | self-generated | ≈ (2/3)m√(2gl) |
| 11 | A hoop leaving a table | self-generated | cos θ = ½ + v²/(2ag) |
| 12 | Endless cricket | self-generated | λ = ½; E = 2e |
| 13 | Currants in a cake | self-generated | 8/3; 63/64 |
| 14 | The game of Horizons | self-generated | given formulae |
