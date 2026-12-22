# Conventions for STEP-MS

These rules keep every year consistent. Follow them for each new year; change them only deliberately,
and update this file (and the shared style) when you do.

## Scope

- **Papers:** STEP II and STEP III (STEP 2 and STEP 3 from 2019) for every year 1987 to 2025.
  STEP I is out of scope.
- **One year at a time.** Each year is one pull request containing both papers.

## Repository layout

```
tex/stepms.sty                 shared LaTeX style: every mark scheme uses it
data/grade-boundaries.csv        grade boundaries for every year and paper, 1987-2025 (sources and caveats in GRADE-BOUNDARIES.md)
scripts/fetch_papers.py        downloads the official question papers into papers/ (git-ignored);
                               --combine also joins each paper to its mark scheme in one local PDF
YYYY/
  README.md                    index for the year: links, per-question provenance, errata
  YYYY-S2-MS.tex / .pdf        STEP II mark scheme (source and compiled PDF, both committed)
  YYYY-S3-MS.tex / .pdf        STEP III mark scheme
  verify/verify_YYYY_S2.py     independent checks of every answer in the S2 scheme
  verify/verify_YYYY_S3.py     the same for S3
```

`make` builds every PDF and runs every verification script; `make YEAR=1987` does one year.

## Copyright: question text

The question papers are Cambridge Assessment's copyright. **Do not copy question text into this
repository.** Each scheme links to the official paper and gives a short paraphrase of what each question
asks (`\qsummary{...}`), written in our own words and much shorter than the original. Results that a
question asks candidates to prove may appear in the working, since they are mathematics, not prose.

## Provenance labels (required on every question)

Use exactly one of:

| Label | Use when | Command |
|---|---|---|
| Official | an official Cambridge Assessment / OCR mark scheme exists for the question | `\provenance{official}{source + URL}` |
| Adapted | the scheme is built on a named published solution (e.g. Siklos, *Advanced Problems in Mathematics*, CC BY 4.0; an official "hints and solutions" booklet) | `\provenance{adapted}{source + what was changed}` |
| Self-generated | written for this project | `\provenance{self}{...}` |

If a published solution exists but was not used, say so in the self-generated note (as 1987 II Q5 does).
Never label something official unless the official document was actually read.

## Mark scheme format

Each question is marked out of **20**. Inside a question:

```latex
\question{5}{Short topic title}
\provenance{self}{Written for this project.}
\qsummary{Paraphrase of what the question asks.}
\begin{marktable}
\mpart{(i)}
Working, in full sentences and displayed maths & \mk{M}{1}\mk{A}{1} & guidance for markers \\
...
\end{marktable}
\qtotal                       % prints the total and STOPS THE BUILD unless it is exactly 20
\begin{examnotes}
\item alternative methods, common errors, partial-credit rules
\end{examnotes}
\verified{what verify_YYYY_Sn.py checked for this question}
```

Mark types (printed in each PDF's legend): **M** method, **dM** dependent method, **A** accuracy (depends on
M), **B** independent, **E** explanation/proof step, with AG (answer given), ft, oe, cao in the guidance column.
Allocate marks in the style of recent official STEP schemes: method marks for the key ideas, A marks for the
results they lead to, E marks wherever the question says "show", "prove", "explain" or "justify".

Every PDF starts with: links to the official paper, a provenance statement, a grade-boundaries box, the mark-type legend, a
summary table of key answers, any transcription errata, and a contents list.

### Grade boundaries

Every scheme has a box from `\gradeboundaries{max}{S}{1}{2}{3}{cum}{source}` (in `tex/stepms.sty`) straight after the
provenance box. Take the figures from `data/grade-boundaries.csv`, which already has a row for every year and paper. Use only
figures from a document you can cite, and say in the source argument whether it is official or a secondary table. If the
CSV row says nothing was found, leave the five numbers empty: the box then prints "Not published". Never estimate or
interpolate a boundary. If you find a better source for a year, update the CSV, `GRADE-BOUNDARIES.md`, the year's README
and the box together. The year's README has a "Grade boundaries" section too.

## Accuracy

- Every final answer and every key intermediate result is checked in `verify/verify_YYYY_Sn.py`
  (sympy for algebra/calculus, numerical integration or simulation for mechanics and probability,
  exhaustive search for finite problems). The script prints PASS/FAIL per check and exits non-zero on
  any failure. All checks must pass before a year is merged.
- Check "show that" results too: a printed answer can contain a typo.
- Use high precision (mpmath) when a check involves quantities below double precision.

## Sources

- **Question papers, 1987 to 2018:** STEP Support Programme database, LaTeX and PDF per paper:
  `https://step.maths.org/sites/default/files/stepdbquestions/YY/YY-S2.tex` (and `.pdf`, `-S3`),
  `YY` = last two digits of the year. Per-question pages: `https://step.maths.org/questions/87-s2-q1`.
  These are **retyped** versions; they contain occasional slips. Record any slip that matters in the
  year's README and the PDF's errata section.
  The same files are mirrored at `https://maths.org/step/sites/maths.org.step/files/stepdbquestions/YY/YY-S2.pdf`;
  `fetch_papers.py` falls back to it. Both hosts are blocked in the Default cloud environment: work in an
  environment that allows `step.maths.org` and `maths.org`. If the papers could only be read some other way
  (e.g. a text extraction, as for 1988), say so in the PDF and README and list every reading that needed judgement.
  Reading the `.tex` file in a browser that can reach `step.maths.org` (as for 1989) gives the exact source and is
  much better than a PDF text extraction; prefer it when the build environment is blocked.
  With no browser either (as for 1990), a web-reading tool pointed at the `.tex` URL will not return the whole
  file, but gives each question's mathematics verbatim if asked for every expression verbatim, in short fragments,
  and verbatim sentences if asked for them one at a time. Cross-check anything that looks wrong this way.
  (1991: the most reliable request was "quote only the formulas (the content between $ signs or in displayed
  equations), verbatim as LaTeX, one per bullet" for two or three questions at a time; long displays come back
  if asked for in consecutive fragments of at most 80 characters.) Diagrams are not in the `.tex` files: when a
  question depends on one, infer the geometry from the given answers and say so in the errata.
- **2019 onwards:** not in that database (checked Dec 2026). Use the OCR / Cambridge Assessment STEP
  pages, which also publish official mark schemes and examiner reports for recent years.
- **Expert solutions:** S. Siklos, *Advanced Problems in Mathematics: Preparing for University*
  (Open Book Publishers, 2016, doi:10.11647/obp.0181, CC BY 4.0) solves selected questions; the
  "hints and solutions" and examiner reports published for many years are also authoritative.
  Community solutions (forums) may be used only as a cross-check, never as a source.
- **Official hints, answers and mark schemes:** the STEP Support Programme's public Google Drive folder
  ["Mark schemes etc"](https://drive.google.com/drive/folders/1VSS27_SnSPK4-waM9CG3LGONno_hyZPt) (linked from
  step.maths.org/questions) has scanned *Hints and Answers* for 1998 (II, III), 1999 (II; a III booklet existed but is not there) and 2000 to 2003 (II, III),
  and official mark schemes, hints and examiners' reports from 2004. Read the page images (OCR garbles the
  mathematics). Nothing official was found for 1987 to 1997. If such a document exists for a year but cannot be
  read, stop and report rather than finishing with self-generated schemes.

## Workflow for a new year

1. Fetch the two papers' LaTeX source; read every question in full.
2. Look for an official mark scheme, hints and solutions, or examiner's report for that year.
3. Solve each question; write `verify/verify_YYYY_S2.py` and `..._S3.py` and make them pass.
4. Write the two `.tex` files using the template above; build with `make YEAR=YYYY`.
5. Look at the rendered PDF pages; fix layout problems.
6. Write `YYYY/README.md`, then open one pull request for the year.
