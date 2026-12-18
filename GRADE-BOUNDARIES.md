# STEP grade boundaries, STEP II and STEP III, 1987 to 2025

Raw marks needed for each grade, collected for the grade-boundaries box in every mark scheme.
The data are in [`data/grade-boundaries.csv`](data/grade-boundaries.csv) (one row per year and paper, 78 rows).
Each PDF shows the figures for its own year (box on the first page, built by the `\gradeboundaries` macro in
`tex/stepms.sty`); years without figures print **Not published**.

## What the numbers mean

- A STEP paper has 12 or 13 or 14 questions, each marked out of 20, and **only the six best answers count**,
  so the maximum is 120 for every paper that has published figures (2005 to 2025 in the official documents).
- Grades: S (outstanding), 1 (very good), 2 (good), 3 (satisfactory), U. A boundary is the **minimum raw mark**
  for that grade. U is anything below the grade 3 mark.
- `cum_pct_*` columns are the **cumulative** percentage of candidates at that grade or higher, as published
  (so the share at grade 1 alone is `cum_pct_1 - cum_pct_S`).
- How the boundaries are set (Cambridge University Press & Assessment, FOI reply of 5 March 2024,
  <https://www.whatdotheyknow.com/request/grade_boundaries_for_step>): grade 1 is set using the sub-cohort of
  Cambridge maths offer holders who sat both papers; grade 2 about the same number of marks below grade 1 as in past
  years; grade 3 so that the proportion at 3 or above stays about the same; S so that about the same number of
  offer holders get it. So boundaries move from year to year with the difficulty of the paper.
  (An old forum post, 2001, adds that the number of questions done well may also have counted. That is unconfirmed.)

## Coverage

| Year | STEP II (S / 1 / 2 / 3) | STEP III (S / 1 / 2 / 3) | Basis |
|---|---|---|---|
| 1987 | not found | not found | none found |
| 1988 | not found | not found | none found |
| 1989 | not found | not found | none found |
| 1990 | not found | not found | none found |
| 1991 | not found | not found | none found |
| 1992 | not found | not found | none found |
| 1993 | not found | not found | none found |
| 1994 | not found | not found | none found |
| 1995 | not found | not found | none found |
| 1996 | not found | not found | none found |
| 1997 | 81 / 53 / 37 / 20 | 81 / 59 / 38 / 22 | forum post only (low authority) |
| 1998 | not found | not found | none found |
| 1999 | not found | not found | none found |
| 2000 | 91 / 65 / 48 / 32 | 88 / 66 / 50 / 39 | secondary only |
| 2001 | 85 / 62 / 47 / 32 | 77 / 59 / 46 / 32 | secondary only |
| 2002 | 90 / 65 / 40 / 32 | 77 / 56 / 43 / 32 | secondary only |
| 2003 | 95 / 70 / 55 / 37 | 77 / 56 / 43 / 33 | secondary only |
| 2004 | 82 / 60 / 49 / 36 | 75 / 56 / 43 / 33 | secondary only |
| 2005 | 89 / 64 / 49 / 31 | 80 / 59 / 47 / 35 | official (Cambridge Assessment / OCR) |
| 2006 | 85 / 60 / 49 / 31 | 80 / 60 / 49 / 31 | official (Cambridge Assessment / OCR) |
| 2007 | 95 / 67 / 56 / 35 | 86 / 64 / 52 / 35 | official (Cambridge Assessment / OCR) |
| 2008 | 94 / 69 / 58 / 35 | 82 / 63 / 52 / 34 | official (Cambridge Assessment / OCR) |
| 2009 | 98 / 71 / 61 / 39 | 95 / 67 / 55 / 38 | official (Cambridge Assessment / OCR) |
| 2010 | 105 / 79 / 64 / 40 | 78 / 56 / 46 / 29 | official (Cambridge Assessment / OCR) |
| 2011 | 83 / 62 / 49 / 29 | 91 / 65 / 52 / 30 | official (Cambridge Assessment / OCR) |
| 2012 | 91 / 72 / 60 / 31 | 84 / 65 / 53 / 32 | official (Cambridge Assessment / OCR) |
| 2013 | 100 / 79 / 67 / 32 | 85 / 63 / 48 / 27 | official (Cambridge Assessment / OCR) |
| 2014 | 95 / 74 / 64 / 30 | 81 / 59 / 48 / 28 | official (Cambridge Assessment / OCR) |
| 2015 | 94 / 68 / 60 / 30 | 88 / 65 / 54 / 29 | official (Cambridge Assessment / OCR) |
| 2016 | 95 / 74 / 65 / 31 | 88 / 64 / 55 / 32 | official (Cambridge Assessment / OCR) |
| 2017 | 101 / 80 / 69 / 34 | 95 / 69 / 57 / 28 | secondary only; II grade 1 confirmed by report |
| 2018 | 100 / 77 / 65 / 36 | 87 / 59 / 49 / 27 | secondary only |
| 2019 | 90 / 68 / 55 / 30 | 77 / 57 / 48 / 27 | official (Cambridge Assessment / OCR) |
| 2020 | 77 / 54 / 42 / 25 | 88 / 67 / 53 / 30 | official (Cambridge Assessment / OCR) |
| 2021 | 92 / 67 / 54 / 28 | 89 / 67 / 54 / 29 | official (Cambridge Assessment / OCR) |
| 2022 | 81 / 62 / 52 / 30 | 82 / 63 / 51 / 29 | official (Cambridge Assessment / OCR) |
| 2023 | 90 / 65 / 50 / 28 | 85 / 63 / 54 / 32 | official (Cambridge Assessment / OCR) |
| 2024 | 93 / 69 / 51 / 26 | 93 / 70 / 57 / 34 | official (Cambridge Assessment / OCR) |
| 2025 | 92 / 75 / 61 / 35 | 86 / 61 / 49 / 27 | official (Cambridge Assessment / OCR) |

"not found" means that no figure was found in any source searched; nothing was estimated or interpolated.

## Sources, in order of authority

1. **Official, 2019 to 2025:** Cambridge / OCR "Explanation of Results" PDFs, one per year
   (`https://www.ocr.org.uk/Images/<id>-explanation-of-results-for-step-<year>.pdf`; listed at
   <https://www.ocr.org.uk/students/step-mathematics/scoring-and-results/>). They give boundaries and cumulative
   percentages to one or two decimals, but **no candidate numbers**. Only II and III are used here (STEP I is out of scope). The 2024 document is v1.1 ("updated 15/8/2024 to include additional
   candidate data"). The 2026 document also exists but is outside this project's range.
2. **Official, 2008 to 2016:** the "Explanation of Results" / grade boundaries pages at the end of Cambridge Assessment
   Admissions Testing's *STEP Examiners' Report* for each year, read from copies hosted by Physics & Maths Tutor
   (`https://pmt.physicsandmathstutor.com/download/Admissions/STEP/Solutions-and-Reports/YYYY%20Examiners'%20Report.pdf`;
   the same reports are in the STEP Support Programme's Drive folder). 2008 to 2011, 2015 and 2016 were also seen in the
   Drive copies. Identical to the Mathsaurus table in every case.
3. **Official, 2005 to 2007:** the "Report on the Components" ("Unit Threshold Marks") at the end of OCR's *Hints and
   Answers* booklet for 2005 (booklet p. 56) and 2006 (p. 15 of the report), and of OCR's *STEP Solutions, June 2007*
   booklet (p. 53; `.../Solutions-and-Reports/2007%20Solutions.pdf` on Physics & Maths Tutor, and "2007 STEP Solutions.pdf"
   in the Drive folder). 2005 and 2007 were read from the page images, 2006 from the text layer.
4. **Secondary: Mathsaurus**, <https://mathsaurus.com/step-grade-boundaries/> (table of STEP I, II and III boundaries
   2000 to 2025, says it is compiled from the papers, mark schemes and reports; it does not say which document each figure
   came from). Used **only** where no official document was found: 2000 to 2004, 2017, 2018. Everywhere an official
   document was found, it agrees with Mathsaurus except 2006 III (see below), which is evidence that the table is
   usually accurate, but these years are **unverified**. Another site (`maths.arijasad.com`) copies the Mathsaurus table
   and says so; it is not an independent source.
5. **Forum, 1997 only:** Michael Dore's post of 27 June 2001 on the nrich discussion board ("STEP borderlines",
   <https://nrich.maths.org/content/id/4284deleted/index__ttm.html>) gives 1997 boundaries for "Mathematics 2" and
   "Mathematics 3" (out of 120). Single unofficial source: shown in the CSV, flagged low authority, and not used in any PDF
   because no 1997 mark scheme exists yet.

Checked and found to hold **no** boundaries: the official Hints and Answers for 1998 to 2003 and 2004 (read by OCR for
2004), the stand-alone 2007 Examiners' Report (the 2007 figures are in the Solutions booklet instead), the 2017 Examiners' Report (it gives only the grade 1 mark, 80, and the
Paper II entry, 1330), the 2018 STEP 2 and STEP 3 reports and mark schemes, the Cambridge Maths Faculty STEP page, and
Cambridge University Reporter Table 5 of 2000-01 (acceptances by STEP grade, no marks).

## Gaps and caveats

- **1987 to 1996, 1998, 1999: nothing found.** The earlier, scanned Hints and Answers (1998 to 2003) contain no grade
  tables, and no Cambridge document with 1980s or 1990s boundaries turned up (the OCR/Cambridge pages start at 2019).
  A Freedom of Information request on the same subject (2023 to 2024) gave only the method, not figures.
- **2000 to 2004, 2017, 2018: secondary source only.** Shown as unverified in the CSV and in each PDF.
  Their maximum mark (120) is not stated by that source; it follows from the format (six best answers at 20 marks).
  The only independent check is 2017 Paper II grade 1 = 80, confirmed in the 2017 Examiners' Report.
- **2002 Paper II grade 2 = 40** is odd (25 marks below grade 1; every other year it is 7 to 17 below). It is the only
  figure found and may be a slip in the secondary source; it is not corrected.
- **Conflict, 2006 Paper III:** OCR's 2006 booklet gives 80 / 60 / 49 / 31; Mathsaurus gives 80 / 60 / 48 / 34. The
  official figures are used and the Mathsaurus values are in the CSV notes. (The official 2006 grade 1, 2 and 3 for
  Paper III are very close to Paper II's: 60 / 49 / 31.)
- **Odd cumulative percentages, as printed:** the grade 3 cumulative % is identical in the Paper II and Paper III tables
  for 2012 (85.2), 2013 (85.4) and 2015 (85.5); possibly a slip in the reports. The raw boundaries are unaffected.
- **Candidate numbers are rarely published.** The official grade documents give none. Reports give only prose
  statements: the only exact figure is 2017 Paper II, **1330 candidates** (in the `candidates` column). Approximate
  Paper II entries are in the `notes` column for 2006 (nearly 700), 2007 (about 800), 2008 (around 850),
  2009 (1000+ entries, about 920 scripts), 2010 and 2011 (just under 1000) and 2012 (just over 1000). The 2006 and 2008
  reports differ a little on the 2006 and 2007 entries. No candidate numbers were found for Paper III.
- The Physics & Maths Tutor copies are third-party hosts of Cambridge Assessment documents (no official URL for the
  2008 to 2016 reports was found); the 2019 to 2025 PDFs are on ocr.org.uk. Not reachable from the build environment (so
  nothing could be confirmed from them): `pastpapercache.blob.core.windows.net` (proxy 502) and web.archive.org
  (connection reset).

## Maintaining this

- Add a year by editing `data/grade-boundaries.csv`, then call `\gradeboundaries{max}{S}{1}{2}{3}{cum}{source}` in
  that year's PDF (right after the provenance box); copy the pattern from any existing year. Leave the five numbers
  empty for a year with none; the box then says "Not published".
- Source notes: primary = an official document actually read; secondary = a table copied from another site; say which.
