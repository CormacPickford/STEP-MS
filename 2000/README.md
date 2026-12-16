# 2000

| Paper | Question paper (official database) | Mark scheme | Checks |
|---|---|---|---|
| STEP II | [PDF](https://step.maths.org/sites/default/files/stepdbquestions/00/00-S2.pdf) · [LaTeX](https://step.maths.org/sites/default/files/stepdbquestions/00/00-S2.tex) · [mirror PDF](https://maths.org/step/sites/maths.org.step/files/stepdbquestions/00/00-S2.pdf) | [2000-S2-MS.pdf](2000-S2-MS.pdf) ([source](2000-S2-MS.tex)) | [verify_2000_S2.py](verify/verify_2000_S2.py): 109 checks, all pass |
| STEP III | [PDF](https://step.maths.org/sites/default/files/stepdbquestions/00/00-S3.pdf) · [LaTeX](https://step.maths.org/sites/default/files/stepdbquestions/00/00-S3.tex) · [mirror PDF](https://maths.org/step/sites/maths.org.step/files/stepdbquestions/00/00-S3.pdf) | [2000-S3-MS.pdf](2000-S3-MS.pdf) ([source](2000-S3-MS.tex)) | [verify_2000_S3.py](verify/verify_2000_S3.py): 83 checks, all pass |

Each 2000 paper has **14 questions** (8 pure, 3 mechanics, 3 probability and statistics), where the 1987–1990 papers had 16.

## Grade boundaries

Minimum raw mark for each grade (out of 120: the six best answers count). Shown in each PDF too (box on the first page).

| Paper | S | 1 | 2 | 3 | Cumulative % at S / 1 / 2 / 3 | Source |
|---|---|---|---|---|---|---|
| II (9470) | 91 | 65 | 48 | 32 | not found | **unverified**: secondary source only (Mathsaurus) |
| III (9475) | 88 | 66 | 50 | 39 | not found | **unverified**: secondary source only (Mathsaurus) |

No official document with these figures could be reached for this year, so they come from one secondary table and are not independently checked. See [GRADE-BOUNDARIES.md](../GRADE-BOUNDARIES.md) for the sources and caveats and `data/grade-boundaries.csv` for the data.

## Sources searched

- **Official mark schemes:** none published for 2000, and no Freedom of Information release of them was found.
- **Hints and Answers (UCLES/OCR, by S. Siklos, dated 8 February 2001):** brief hints and final answers for STEP I, II and III,
  **no mark allocations**. Scanned copy (page images in a Word file, `2000.docx`) in the STEP Support Programme's public
  ["Mark schemes etc" folder](https://drive.google.com/drive/folders/1VSS27_SnSPK4-waM9CG3LGONno_hyZPt)
  ([file](https://drive.google.com/file/d/1yfBCHjJNebDkBiNNNc2_v_Jg7y-yWFLi/view)), linked from step.maths.org/questions. It was
  found after these schemes were written (December 2026), read from the page images, and every Paper II and III answer compared:
  - **Paper II:** all 14 answers agree. Its shorter product for Q4 and its approximate-the-integrand shortcut for Q5 were added to
    those questions' notes, which are now labelled **adapted**; the rest stay **self-generated** (agreement noted).
  - **Paper III:** all 14 answers agree. **One error in the booklet:** its Q7 closes "(The limit is in fact e.)", but the product
    converges to 2.38423…, well below e (checked in exact arithmetic); the scheme keeps the correct value and tells markers not to
    credit L = e. Q6 is labelled **adapted** (an alternative argument for the non-negative root and a quick "otherwise"
    factorisation); the rest stay **self-generated**.
  - Every point taken from the booklet has its own check in the verify scripts (lines marked "H&A").
- **Expert solutions:** S. Siklos, *Advanced Problems in Mathematics* (Open Book Publishers, 2016, CC BY) solves
  **II Q1** (Problem 11, "Egyptian fractions"), **II Q6** (P43, "The t substitution"), **II Q7** (P47, "Vector
  geometry"), **II Q12** (P72, "Commuting by train"), **II Q13** (P73, "Collecting voles") and **III Q6** (P48,
  "Solving a quartic"). Our schemes were written independently; every answer agrees with the book's.
  The book also attributes P71 ("Choosing keys") to 2000 Paper II, but no such question is on that paper (checked against
  both the database copy and a copy of the original); it presumably comes from another paper.

## How the questions were read

The build environment's network policy blocks `step.maths.org`, so the papers were read by opening the database's
**LaTeX source** (`00-S2.tex`, `00-S3.tex`) in a browser, which returns the file verbatim. Every formula, condition
and given answer was compared with the source character by character. A few details were also compared with a text
extraction of a copy of the original paper.

| Paper | Q | Point | Used in the scheme |
|---|---|---|---|
| II | 8 | The database copy ends with a note allowing $\sin\theta\approx\theta$, $\cos\theta\approx1-\frac12\theta^2$. **Not on the original paper** (a stray copy of the kind of note that ends Q5). | Ignored; nothing in Q8 uses it. |
| II | 3 | "$4\cdot9\times10^{-2}$" | The old British decimal point: $4.9\times10^{-2}$. |
| III | 4 | **Flaw in the question:** "the line $y=x+c$ meets the curve if $\lvert a\rvert\ge1$" is false at $a=\pm1$. At $a=1$ the curve is $y=\frac{x(x-2)}{x+1}$ with $x=1$ removed, and $y=x-\frac32$, $y=x-3$ miss it; at $a=-1$, $y=x-\frac12$ and $y=x-1$ miss it. | The standard discriminant argument gets full marks; a candidate who spots the exception loses nothing. True for $\lvert a\rvert>1$. |

Two Paper II features a marker should know (not misprints): in **Q5**, $R\to0$ follows at once from $\int f^2\to0$,
and the scheme accepts that; in **Q8(ii)**, with $k=2$ there are also solutions with $y<-3$, for which the limit is
$-1/\sqrt6$ (the expected answer, for $y>-3$, is $1/\sqrt6$).

## Per-question index

### STEP II

| Q | Topic | Provenance | Key answer |
|---|---|---|---|
| 1 | Unit fractions | self (agrees with Hints and Answers; Siklos P11) | $\frac1N=\frac1{N+1}+\frac1{N(N+1)}$; $\frac2N=\frac1{(N+1)/2}+\frac1{(N^2+N)/2}$, unique for prime $N$ |
| 2 | Repeated factors of a polynomial | self (agrees with Hints and Answers) | $a=-2$, $k=48$; $(x+2)^4(x-1)(x-3)$ |
| 3 | Small errors in a triangle | self (agrees with Hints and Answers) | $a=7$; $-0.014\le\eta\le0.014$ |
| 4 | De Moivre and arctan identities | adapted (2000 Hints and Answers) | $(5-i)^2(1+i)=34+14i$; $(4+i)^3(20+i)(1985+i)=1970113(1+i)$ |
| 5 | Best linear approximation | adapted (2000 Hints and Answers) | $\lambda=3(\sin\kappa-\kappa\cos\kappa)/\kappa^2\approx\pi/n$; $R^2\approx\kappa^6/1575$ |
| 6 | The t substitution | self (agrees with Hints and Answers; Siklos P43) | $\alpha/\sin\alpha$; $(\frac12\pi-\alpha)/\cos\alpha$ |
| 7 | A line at a fixed angle | self (agrees with Hints and Answers; Siklos P47) | $m$: $\mathbf r=\mu(\mathbf i-\mathbf k)$; centre $(2\sqrt3,0,-2\sqrt3)$, radius $2\sqrt2$ |
| 8 | Separable differential equations | self (agrees with Hints and Answers) | $y=(e^{-x^2}+2)^2-3\to1$; $k=2$, limit $1/\sqrt6$ |
| 9 | Free fall with air resistance | self (agrees with Hints and Answers) | Karen $v<g/(2k)$; time $\frac{\ln 4}{3k}$ |
| 10 | A double pulley system | self (agrees with Hints and Answers) | phase 2: $A\downarrow\frac g5$, $B\downarrow\frac g5$, $C\uparrow\frac{3g}5$; speed $\frac{gT}5$ |
| 11 | An elastic string that goes slack | self (agrees with Hints and Answers) | top $\frac76$ m below $A$; return time as given |
| 12 | Henry the commuter | self (agrees with Hints and Answers; Siklos P72) | $L=M(pA+(1-p)B)$; $p\approx\frac{3B}{2A+3B}$ |
| 13 | Capture–recapture of voles | self (agrees with Hints and Answers; Siklos P73) | $\hat N=3636$ |
| 14 | Median of uniform variables | self (agrees with Hints and Answers) | $\mathrm{Var}\,Y=\frac1{4(2n+3)}$ vs $\mathrm{Var}\,\bar X=\frac1{12(2n+1)}$ |

### STEP III

| Q | Topic | Provenance | Key answer |
|---|---|---|---|
| 1 | Two hyperbolas and a square | self (agrees with Hints and Answers) | $M=(-b,a)$, $N=(b,-a)$ |
| 2 | An integral by substitution | self (agrees with Hints and Answers) | $\frac{\pi+3\sqrt3-6}6$; general $\frac{(b-a)(\pi+3\sqrt3-6)}{12}$ |
| 3 | Equilateral triangles on a triangle | self (agrees with Hints and Answers) | $L=\alpha(p+q)$, $M=-(q+r)$; length $p+q+r$ |
| 4 | Lines meeting a rational curve | self (agrees with Hints and Answers) | asymptote $y=x-a-2$; claim fails at $a=\pm1$ |
| 5 | Images under a 2×2 matrix | self (agrees with Hints and Answers) | $\Delta(\mathbf{Ma},\mathbf{Mb})=\det\mathbf M\,\Delta(\mathbf a,\mathbf b)$ |
| 6 | Factorising a quartic | adapted (2000 Hints and Answers) | $(y^2-7y+13)(y^2-y+3)$ |
| 7 | $(1+\frac1n)^n$ and a product | self (Hints and Answers wrongly says $L=e$) | $P(3)=\frac{135}{64}>2$; $L\approx2.384$ |
| 8 | A nonlinear recurrence | self (agrees with Hints and Answers) | $a_n=3a_{n-1}-a_{n-2}$ ($a_n=F_{2n-1}$) |
| 9 | An elastic collision of discs | self (agrees with Hints and Answers) | $\cos\phi=\frac{1+\mu}{2\sqrt{2\mu}}$ |
| 10 | A beam resting on a sphere | self (agrees with Hints and Answers) | $\mu_1=\frac1{\sqrt3}$, $\mu_2=\frac{\sqrt3}5$ |
| 11 | A rod tipping over a beam | self (agrees with Hints and Answers) | $\mu_{\min}=\frac1{\sqrt2}$ |
| 12 | Sharing a lottery prize | self (agrees with Hints and Answers) | $5e^{-2}\approx\frac23$; $3-\frac1N$ |
| 13 | First and last dice to show a six | self (agrees with Hints and Answers) | $E(R)=\frac{36}{11}$, $E(S)=\frac{96}{11}$ |
| 14 | Uncorrelated but dependent | self (agrees with Hints and Answers) | example $B=SA$, $S=\pm1$ |
