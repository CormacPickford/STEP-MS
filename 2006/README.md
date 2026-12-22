# 2006

| Paper | Question paper (official database) | Mark scheme | Checks |
|---|---|---|---|
| STEP II | [PDF](https://step.maths.org/sites/default/files/stepdbquestions/06/06-S2.pdf) · [LaTeX](https://step.maths.org/sites/default/files/stepdbquestions/06/06-S2.tex) · [mirror PDF](https://maths.org/step/sites/maths.org.step/files/stepdbquestions/06/06-S2.pdf) | [2006-S2-MS.pdf](2006-S2-MS.pdf) ([source](2006-S2-MS.tex)) | [verify_2006_S2.py](verify/verify_2006_S2.py): 79 checks, all pass |
| STEP III | [PDF](https://step.maths.org/sites/default/files/stepdbquestions/06/06-S3.pdf) · [LaTeX](https://step.maths.org/sites/default/files/stepdbquestions/06/06-S3.tex) · [mirror PDF](https://maths.org/step/sites/maths.org.step/files/stepdbquestions/06/06-S3.pdf) | [2006-S3-MS.pdf](2006-S3-MS.pdf) ([source](2006-S3-MS.tex)) | [verify_2006_S3.py](verify/verify_2006_S3.py): 46 checks, all pass |

In 2006 each paper has **14 questions** (8 pure, 3 mechanics, 3 probability and statistics); the six best answers count.

## Grade boundaries

Minimum raw mark for each grade (out of 120). From `data/grade-boundaries.csv`.

| Paper | S | 1 | 2 | 3 | Cumulative % at S / 1 / 2 / 3 | Source |
|---|---|---|---|---|---|---|
| II (9470) | 85 | 60 | 49 | 31 | 12.9 / 41.4 / 57.2 / 82.4 | primary: OCR, STEP Hints and Answers June 2006, Report on the Components, "Unit Threshold Marks" (report p. 15) |
| III (9475) | 80 | 60 | 49 | 31 | 12.2 / 38.6 / 59.2 / 78.7 | primary: same page (Mathsaurus has 80/60/48/34; the OCR figures are used) |

Re-read on the booklet's text layer for this year: the figures above are exactly as printed.

## Sources found (all read in full text, not scans)

- **Official mark scheme, Paper II: found, covers all 14 questions.** Three typed PDFs in the STEP Support Programme's public
  Drive folder (<https://drive.google.com/drive/folders/1VSS27_SnSPK4-waM9CG3LGONno_hyZPt>):
  "2006 SII MS1.pdf" (8 pp: Q1, Q2, Q9–Q13), "2006 SII MS2.pdf" (9 pp: Q14, Q6, Q8, Q7, Q5, Q4) and "2006 SII MS3.pdf"
  (2 pp: Q3). Paper II is labelled **official** throughout.
- **Official mark scheme, Paper III: none found.** The folder's complete listing (68 files, via
  `drive.google.com/embeddedfolderview?id=1VSS27_SnSPK4-waM9CG3LGONno_hyZPt`) has only the three SII files and the booklet below
  for 2006. Paper III is therefore **adapted** from the booklet (all 14 questions), with this project's mark allocations in the style of the official Paper II scheme.
- **OCR, STEP Hints and Answers June 2006 (52 pp, Word PDF, text extracts cleanly).** Drive files "2006 Hints and Answers.pdf"
  and "STEP 2006 Solutions.pdf" are byte-identical. Contents: STEP I, II and III hints and answers, the Report on the Components
  (examiners' comments) and the Unit Threshold Marks. Also on PMT:
  `https://pmt.physicsandmathstutor.com/download/Admissions/STEP/Solutions-and-Reports/2006 Hints and Answers.pdf`.
- Copies of all four files: project files `2006/working/`.

## Points a marker should know (Paper II)

| Q | Point | Used in the scheme |
|---|---|---|
| 6 | **Database text missing a sub-task.** The official MS gives 3 marks in (i) for y = z = 14, (x+56)² = 9(x²+392), x = 7; the H&A answer is "(i) x = 7". The database .tex and PMT copy of (i) ask only for the inequality. | Marked as the official scheme; note says (i) is worth 2 on the database text. |
| 6 | **Official MS slip:** (ii) printed total 10, but 9 marks listed (question would total 21). | 9 listed marks used. |
| 4, 13 | Official MS slips: limits "(0, π/2)" for (0, π); "P₄(1) = 2/24" for P₄(4). | Corrected. |
| 5 | H&A answer line reads "3/2 n(n−1)" (checked on the page image, printed p. 17); correct is 3/2 (n−1). | MS answer used. |
| 12 | "≈ 1/5" rests on mean ≈ 3 and e³ ≈ 20; exact P(W ≥ 5) = 0.144. Normal approximation loses 1 mark. | Noted. |
| 11 | MS says resultant "in the direction of the initial velocity" when f = g; it is along that line, backwards. | Noted. |

## Points a marker should know (Paper III)

| Q | Point | Used in the scheme |
|---|---|---|
| 4(iii) | **Flaw in the question:** c arctan x satisfies the identity only when xy < 1; for all xy ≠ 1 the only continuous solution is t ≡ 0. | Intended answer marked; note explains. |
| 4(i), 5 | g ≡ 0 also solves (i); a² = 3b allows a triple root (degenerate triangle). | Noted. |
| 2, 5, 6, 7, 10, 12, 13, 14 | Slips in the H&A working (limits, a missing i, a stray r, "first"/"second", a missing square, a missing minus sign, a missing case, E(A²)). No final answer is affected. | Corrected; listed on page 1 of the PDF. |
