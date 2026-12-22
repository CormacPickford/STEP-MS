# STEP-MS: mark schemes for STEP II and III, 1987 to 2025

Worked solutions and full mark schemes (20 marks per question) for every STEP Mathematics Paper II and
Paper III (STEP 2 and STEP 3 from 2019), built one year at a time.

Each scheme is a typeset PDF with, for every question: a provenance label (official, adapted from a named
source, or self-generated), a paraphrase of what the question asks, a full solution laid out as a mark table
(M/A/B/E marks with guidance), notes for markers on alternative methods and common errors, and a note of
the computer checks that confirm the answers.

The question papers themselves are not copied here (they are Cambridge Assessment's copyright). Each PDF
links to the official paper, and `scripts/fetch_papers.py` downloads them into a local, git-ignored
`papers/` folder:

```
python3 scripts/fetch_papers.py 1987             # official papers only
python3 scripts/fetch_papers.py 1987 --combine   # also paper + mark scheme in one PDF (needs: pip install pypdf)
```

`--combine` writes `papers/1987/1987-S2-paper-and-MS.pdf` and `1987-S3-paper-and-MS.pdf`: the official
questions first, then our mark scheme, with a bookmark at the start of each part. These files stay on
your machine because `papers/` is git-ignored.

Grade boundaries (S, 1, 2, 3, where published) for every STEP II and III paper from 1987 to 2025 are in
[`data/grade-boundaries.csv`](data/grade-boundaries.csv); [GRADE-BOUNDARIES.md](GRADE-BOUNDARIES.md) lists the sources, gaps
and caveats. Each PDF shows its own year's boundaries in a box on the first page.

## Status

| Year | STEP II | STEP III | Provenance | Checks |
|---|---|---|---|---|
| 1987 | [PDF](1987/1987-S2-MS.pdf) | [PDF](1987/1987-S3-MS.pdf) | self-generated (no official scheme exists) | 76 checks, all pass |
| 1988 | [PDF](1988/1988-S2-MS.pdf) | [PDF](1988/1988-S3-MS.pdf) | self-generated (no official scheme exists; II Q16 agrees with Siklos P75) | 128 checks, all pass |
| 1989 | [PDF](1989/1989-S2-MS.pdf) | [PDF](1989/1989-S3-MS.pdf) | self-generated (no official scheme exists; no Siklos problem) | 174 checks, all pass |
| 1990 | [PDF](1990/1990-S2-MS.pdf) | [PDF](1990/1990-S3-MS.pdf) | self-generated (no official scheme exists; II Q7 agrees with Siklos P44) | 181 checks, all pass |
| 1991 | [PDF](1991/1991-S2-MS.pdf) | [PDF](1991/1991-S3-MS.pdf) | self-generated (no official scheme exists), except II Q5 adapted from Siklos P22 | 196 checks, all pass |
| 1992 | [PDF](1992/1992-S2-MS.pdf) | [PDF](1992/1992-S3-MS.pdf) | self-generated (no official scheme exists; no Siklos problem) | 111 checks, all pass |
| 1993 | [PDF](1993/1993-S2-MS.pdf) | [PDF](1993/1993-S3-MS.pdf) | self-generated (no official scheme exists; no Siklos problem); flags errors in the original III Q11, III Q13 and II Q4 | 126 checks, all pass |
| 1994 | [PDF](1994/1994-S2-MS.pdf) | [PDF](1994/1994-S3-MS.pdf) | self-generated (no official scheme exists) | 195 checks, all pass |
| 1995 | [PDF](1995/1995-S2-MS.pdf) | [PDF](1995/1995-S3-MS.pdf) | self-generated (no official scheme exists; no Siklos problem for II or III) | 104 checks, all pass |
| 1996 | [PDF](1996/1996-S2-MS.pdf) | [PDF](1996/1996-S3-MS.pdf) | self-generated (no official scheme exists), except II Q2 and Q4 adapted from Siklos P16, P39 | 100 checks, all pass |
| 1997 | [PDF](1997/1997-S2-MS.pdf) | [PDF](1997/1997-S3-MS.pdf) | self-generated (no official scheme exists), except II Q2, Q6, Q9 and III Q4, Q7 adapted from Siklos; the database misprints III Q4 | 161 checks, all pass |
| 1998 | [PDF](1998/1998-S2-MS.pdf) | [PDF](1998/1998-S3-MS.pdf) | adapted from the official 1998 Hints and Answers (no marks in it); no official mark scheme. The III Q12 formula is misprinted in the paper (p² for p³) | 108 checks, all pass |
| 1999 | [PDF](1999/1999-S2-MS.pdf) | [PDF](1999/1999-S3-MS.pdf) | STEP II adapted from the official 1999 Hints and Answers (no marks in it); STEP III: Q1, Q2 adapted from Siklos, the rest self-generated (its booklet existed but no copy was found) | 86 checks, all pass |
| 2000 | [PDF](2000/2000-S2-MS.pdf) | [PDF](2000/2000-S3-MS.pdf) | no official scheme; checked against the official 2000 Hints and Answers (no marks in it): II Q4, Q5 and III Q6 adapted from it, the rest self-generated; all answers agree (its III Q7 remark that the limit is e is wrong: 2.384…); II Q1, Q6, Q7, Q12, Q13 and III Q6 also agree with Siklos | 192 checks, all pass |
| 2001 | [PDF](2001/2001-S2-MS.pdf) | [PDF](2001/2001-S3-MS.pdf) | no official scheme; checked against the official 2001 Hints and Answers: II Q10 adapted from it, the rest self-generated; all answers agree; II Q5, Q12 also agree with Siklos P50, P69 | 161 checks, all pass |
| 2002 | [PDF](2002/2002-S2-MS.pdf) | [PDF](2002/2002-S3-MS.pdf) | no official scheme; checked against the official 2002 Hints and Answers: II Q8 adapted from it (sketch marks), the rest self-generated; all answers agree; II Q3 and Q11 also agree with Siklos P28, P59 | 172 checks, all pass |
| 2003 | [PDF](2003/2003-S2-MS.pdf) | [PDF](2003/2003-S3-MS.pdf) | no official scheme; checked against the official 2003 Hints and Answers: II Q1 and Q14 adapted from it, the rest self-generated; all answers agree; no 2003 question in Siklos | 193 checks, all pass |
| 2004 | [PDF](2004/2004-S2-MS.pdf) | [PDF](2004/2004-S3-MS.pdf) | 16 adapted from the 2004 Hints and Answers (read by OCR; no marks in it), 12 self-generated; all answers agree with it except the direction in III Q9 | 177 checks, all pass |
| 2005 | [PDF](2005/2005-S2-MS.pdf) | [PDF](2005/2005-S3-MS.pdf) | STEP II **official** (the 2005 Paper 2 mark scheme, with the examiners' amendments); STEP III adapted from the 2005 Hints and Answers (no official Paper III scheme found); every answer agrees with the Hints and Answers | 150 checks, all pass |
| 2006 | [PDF](2006/2006-S2-MS.pdf) | [PDF](2006/2006-S3-MS.pdf) | STEP II **official** (the 2006 Paper II mark scheme, three files); STEP III adapted from the 2006 Hints and Answers (no official Paper III scheme found); every final answer agrees with the booklet except one slip in it (II Q5) | 125 checks, all pass |
| 2007 | [PDF](2007/2007-S2-MS.pdf) | [PDF](2007/2007-S3-MS.pdf) | STEP II **official** (the 2007 Paper II marking scheme, pure and applied parts); STEP III adapted from the official 2007 STEP Solutions booklet (no official Paper III scheme found); every answer agrees with the booklet | 152 checks, all pass |
| 2008 | [PDF](2008/2008-S2-MS.pdf) | [PDF](2008/2008-S3-MS.pdf) | STEP II **official** (the 2008 Paper II mark scheme; two slips corrected); STEP III adapted from the official STEP Solutions 2008 booklet (no official Paper III scheme found); every answer agrees with the booklet | 137 checks, all pass |
| 2009 | [PDF](2009/2009-S2-MS.pdf) | [PDF](2009/2009-S3-MS.pdf) | STEP II and STEP III **official** (the 2009 Cambridge mark schemes); every answer agrees with the official Solutions booklet | 123 checks, all pass |
| 2010 | [PDF](2010/2010-S2-MS.pdf) | [PDF](2010/2010-S3-MS.pdf) | STEP II and III both **official** (Cambridge's 2010 mark schemes; one slip and one typo in Paper II corrected) | 94 checks, all pass |
| 2011 | [PDF](2011/2011-S2-MS.pdf) | [PDF](2011/2011-S3-MS.pdf) | STEP II **official** (the 2011 Paper II mark scheme; slips in its working corrected); STEP III adapted from the official STEP Solutions 2011 booklet (no official Paper III scheme found); every answer agrees with the booklet | 110 checks, all pass |
| 2012 | [PDF](2012/2012-S2-MS.pdf) | [PDF](2012/2012-S3-MS.pdf) | STEP II and STEP III both **official** (the 2012 STEP 2 and STEP 3 mark schemes; a few slips in them corrected) | 92 checks, all pass |
| 2013 | [PDF](2013/2013-S2-MS.pdf) | [PDF](2013/2013-S3-MS.pdf) | STEP II and STEP III both **official** (the 2013 STEP 2 and STEP 3 mark schemes; a few slips in their working noted) | 109 checks, all pass |
| 2014 | [PDF](2014/2014-S2-MS.pdf) | [PDF](2014/2014-S3-MS.pdf) | STEP II and STEP III both **official** (the 2014 STEP 2 and STEP 3 mark schemes); the official II Q5 final answer is wrong and is corrected | 93 checks, all pass |
| 2015 | [PDF](2015/2015-S2-MS.pdf) | [PDF](2015/2015-S3-MS.pdf) | STEP II and III both **official** (the 2015 STEP mark scheme); small slips in the scheme corrected and listed in the year's errata | 106 checks, all pass |
| 2016 | [PDF](2016/2016-S2-MS.pdf) | [PDF](2016/2016-S3-MS.pdf) | STEP II and III both **official** (the 2016 STEP mark scheme); three errors in its Paper II (Q4 twice, Q9) corrected and listed in the year's errata | 76 checks, all pass |
| 2017 | [PDF](2017/2017-S2-MS.pdf) | [PDF](2017/2017-S3-MS.pdf) | STEP II and III both **official** (the 2017 STEP mark scheme); no wrong final answer found beyond a missing time factor in II Q12(i) against the database's redrafted wording | 99 checks, all pass |
| 2018 | [PDF](2018/2018-S2-MS.pdf) | [PDF](2018/2018-S3-MS.pdf) | STEP II and III both **official** (the 2018 STEP mark schemes); slips and gaps in them corrected and listed in the year's index | 96 checks, all pass |
| 2019 | [PDF](2019/2019-S2-MS.pdf) | [PDF](2019/2019-S3-MS.pdf) | **official** for both papers (2019 STEP 2 and STEP 3 mark schemes); official errors corrected, including the answer to STEP 2 Q3(ii) | 91 checks, all pass |
| 2020 | [PDF](2020/2020-S2-MS.pdf) | [PDF](2020/2020-S3-MS.pdf) | **official** for both papers (2020 STEP 2 and STEP 3 mark schemes, read from third-party-hosted copies); slips in them corrected, no final answer changed | 87 checks, all pass |
| 2021 | [PDF](2021/2021-S2-MS.pdf) | [PDF](2021/2021-S3-MS.pdf) | STEP 2 and STEP 3 **official** (Cambridge's 2021 Examiner's Report and Mark Scheme; one wrong conclusion, STEP 3 Q8, and smaller slips corrected) | 147 checks, all pass |
| 2022 | [PDF](2022/2022-S2-MS.pdf) | [PDF](2022/2022-S3-MS.pdf) | STEP 2 and STEP 3 **official** (Cambridge 2022 Examiners' Report and Mark Scheme; slips corrected) | 138 checks, all pass |
| 2023 | [PDF](2023/2023-S2-MS.pdf) | [PDF](2023/2023-S3-MS.pdf) | STEP 2 and STEP 3 **official** (Cambridge 2023 Examiners' Report and Mark Scheme from OCR; slips corrected) | 112 checks, all pass |
| 2024 | [PDF](2024/2024-S2-MS.pdf) | [PDF](2024/2024-S3-MS.pdf) | STEP 2 and STEP 3 **official** (Cambridge 2024 Examiners' Report and Mark Scheme from OCR; slips corrected) | 108 checks, all pass |
| 2025 | [PDF](2025/2025-S2-MS.pdf) | [PDF](2025/2025-S3-MS.pdf) | STEP 2 and STEP 3 **official** (Cambridge 2025 Examiners' Report and Mark Scheme from OCR; slips corrected) | 153 checks, all pass |

See each year's README ([1987](1987/README.md), [1988](1988/README.md), [1989](1989/README.md), [1990](1990/README.md), [1991](1991/README.md), [1992](1992/README.md), [1993](1993/README.md), [1994](1994/README.md), [1995](1995/README.md), [1996](1996/README.md), [1997](1997/README.md), [1998](1998/README.md), [1999](1999/README.md), [2000](2000/README.md), [2001](2001/README.md), [2002](2002/README.md), [2003](2003/README.md), [2004](2004/README.md), [2005](2005/README.md), [2006](2006/README.md), [2007](2007/README.md), [2008](2008/README.md), [2009](2009/README.md), [2010](2010/README.md), [2011](2011/README.md), [2012](2012/README.md), [2013](2013/README.md), [2014](2014/README.md), [2015](2015/README.md), [2016](2016/README.md), [2017](2017/README.md), [2018](2018/README.md), [2019](2019/README.md), [2020](2020/README.md), [2021](2021/README.md), [2022](2022/README.md), [2023](2023/README.md), [2024](2024/README.md), [2025](2025/README.md)) for its per-question index, sources searched and errata.

Official *Hints and Answers* booklets (final answers and hints, no mark allocations) exist for 1998 (II, III), 1999 (II; a III booklet also existed, but no copy has been found)
and 2000 to 2003 (II, III); scans are in the STEP Support Programme's public
["Mark schemes etc" folder](https://drive.google.com/drive/folders/1VSS27_SnSPK4-waM9CG3LGONno_hyZPt). Nothing official was
found for 1987 to 1997.

## Building and checking

Requires a TeX Live installation (`latexmk`, `pdflatex`, packages tcolorbox, pgfplots, enumitem) and
Python 3 with `sympy`, `mpmath`, `numpy` and `scipy`.

```
make              # verify every answer, then build every PDF
make YEAR=1987    # one year
make verify       # only the verification scripts
```

The build fails if any question's marks do not add up to 20.

## Conventions

[CONVENTIONS.md](CONVENTIONS.md) describes the scope, file layout, provenance rules, mark-scheme template,
accuracy requirements and sources. Follow it for every new year.

## Mark allocations

No official mark schemes have been found for the papers before 2005. Where a scheme is self-generated or adapted
from a solutions booklet, the mark allocation is our judgement in the style of recent official STEP schemes, not
Cambridge Assessment's. Where a scheme is labelled official (from 2005 STEP II), the marks are Cambridge's.
