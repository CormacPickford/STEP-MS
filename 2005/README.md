# 2005

| Paper | Question paper (official database) | Mark scheme | Checks |
|---|---|---|---|
| STEP II | [PDF](https://step.maths.org/sites/default/files/stepdbquestions/05/05-S2.pdf) · [LaTeX](https://step.maths.org/sites/default/files/stepdbquestions/05/05-S2.tex) · [mirror PDF](https://maths.org/step/sites/maths.org.step/files/stepdbquestions/05/05-S2.pdf) | [2005-S2-MS.pdf](2005-S2-MS.pdf) ([source](2005-S2-MS.tex)) | [verify_2005_S2.py](verify/verify_2005_S2.py): 83 checks, all pass |
| STEP III | [PDF](https://step.maths.org/sites/default/files/stepdbquestions/05/05-S3.pdf) · [LaTeX](https://step.maths.org/sites/default/files/stepdbquestions/05/05-S3.tex) · [mirror PDF](https://maths.org/step/sites/maths.org.step/files/stepdbquestions/05/05-S3.pdf) | [2005-S3-MS.pdf](2005-S3-MS.pdf) ([source](2005-S3-MS.tex)) | [verify_2005_S3.py](verify/verify_2005_S3.py): 67 checks, all pass |

Each 2005 paper has **14 questions** (8 pure, 3 mechanics, 3 probability and statistics).

## Grade boundaries

Minimum raw mark for each grade (out of 120: the six best answers count). Shown in each PDF too (box on the first page).

| Paper | S | 1 | 2 | 3 | Cumulative % at S / 1 / 2 / 3 | Source |
|---|---|---|---|---|---|---|
| II (9470) | 89 | 64 | 49 | 31 | 15.0 / 45.0 / 65.5 / 86.9 | primary: OCR 2005 Hints and Answers booklet, p. 56 |
| III (9475) | 80 | 59 | 47 | 35 | 14.7 / 40.5 / 61.9 / 81.6 | primary: OCR 2005 Hints and Answers booklet, p. 56 |

See [GRADE-BOUNDARIES.md](../GRADE-BOUNDARIES.md) for caveats and `data/grade-boundaries.csv` for the data.

## Sources searched

- **Official mark scheme, Paper II: found and used.** *UCLES, STEP Mathematics Paper 2 (9470), July 2005: Mark Scheme*. It is
  a 14-page scan: a typed scheme with the examiners' handwritten amendments from the marking meeting. It is not on Cambridge's
  website. A copy is in the STEP Support Programme's public Google Drive folder of past schemes
  (<https://drive.google.com/drive/folders/1VSS27_SnSPK4-waM9CG3LGONno_hyZPt>, file "SII 2005 MS.pdf"). Every page was read
  from the scan. Every mark, mark type and marker note in the Paper II scheme comes from it, including the amendments, so all
  14 questions are labelled **official**. The scheme gives only outline working. The full working shown was written for this
  project and checked against the scheme and the Hints and Answers.
- **Official mark scheme, Paper III: none found.** The same folder has no 2005 Paper III scheme, a web search found none, and no
  Freedom of Information release was found. Paper III is therefore **adapted** from the Hints and Answers. The mark allocations
  are this project's, in the style of the official Paper II scheme.
- **Hints and Answers and Report on the Components (OCR, 2005):** one 64-page **scanned** booklet on Physics & Maths Tutor
  (`.../download/Admissions/STEP/Solutions-and-Reports/2005 Hints and Answers.pdf`; also in the Drive folder above), read by OCR
  (tesseract) with disputed formulas checked against the page images. Paper II hints are on pp. 15–21, Paper III on pp. 23–37
  (full worked solutions), the reports on pp. 42–55 and grade boundaries on p. 56. **All 28 final answers agree** with these
  schemes.
- **Expert solutions:** S. Siklos, *Advanced Problems in Mathematics* (Open Book Publishers, 2016, CC BY) has no 2005 question.

## How the questions were read

The database's LaTeX source (`05-S2.tex`, `05-S3.tex`) was read through a web-reading tool. Every formula was read verbatim,
the instructions were closely paraphrased, and the key sentences of II Q1, Q7, Q9–Q13 and III Q2, Q10–Q12 were read verbatim.
The Hints and Answers and the official Paper II scheme confirm the reading of every question.

Points a marker should know:

| Paper | Q | Point | Used in the scheme |
|---|---|---|---|
| II | 5 | The bound R ≤ 1/(π(π−1)) is true but **not attained**: the quadratic peaks at q = π/(π−1) ≈ 1.467 > √2, the largest q for a right-angled triangle. The true maximum is R = 2√2 − 3 + 1/π ≈ 0.1467 (bound 0.1486). | Noted; not required. |
| II | 9 | The examiners' report summary line says the least force in (a) is "parallel to the slope"; its own working, the Hints and Answers and the official scheme give π/3 to the horizontal. | π/3 to the horizontal (verified). |
| II | 11 | **Official scheme slips:** λ = 4 for 1/4, "motion of B" for A, and T² missing from one side of the key equation. The Hints and Answers' "g/10" should be g/5. | Corrected; final ratio 3 : 5 unaffected. |
| II | 12 | Fresh draw of the twin for each e-mail (the report counts "same twin both times" as an error), but the results hold under either reading. | Either reading accepted if stated. |
| II | 14 | The paper's Φ(2/3 + (2/3)√7) = 0.9921 is a slip (true value 0.99246). | 0.8307 (printed value); 0.8308 accepted. |
| II | 2 | 146411 = 41 × 3571 is not prime, so p = 11, m = 5 is unique. | Checked exhaustively. |
| III | 11 | No diagram in the source; the booklet measures θ from the upward vertical. | Downward vertical; the equilibrium equation is the same in every convention. |
| III | 12 | "Estimate an interval" gives no confidence level. | ±k standard errors, any sensible stated k; k = 2 gives [219.7, 220.5]. |
| III | 3 | The OCR of the booklet's sufficiency value s is garbled. | s = (4b − a²)/8 (checked). |

## Per-question index

### STEP II

| Q | Topic | Provenance | Key answer |
|---|---|---|---|
| 1 | Stationary points of P(x)e^(−x²) | official | $x=0,\pm1$; $P(x)=-\frac12x^4+(\frac{a^2+b^2}2-1)x^2+\frac{a^2+b^2-a^2b^2}2-1$ |
| 2 | A product over prime factors | official | $f(12)=4$, $f(180)=48$; false, true, false; $p=11$, $m=5$ |
| 3 | An integral inequality for π | official | $\int y=2-\frac\pi2$, $\int y^2=\frac{\pi^3}{48}-\frac\pi8$; $\pi^3+18\pi<96$ |
| 4 | Sums of arctangents | official | $p=7$, $q=1$, $r=50$, $s=5$, $t=13$, $u=25$, $v=130$ |
| 5 | Incircle and circumcircle | official | $2r=b+c-a$; $\pi R\le\frac1{\pi-1}$ (not attained) |
| 6 | Binomial series sums | official | 2, 6; $\sqrt{3/2}$, $\frac14\sqrt{3/2}$ |
| 7 | Two particles on circles | official | radii 1 and 3; total time $\frac{3\pi}2$ |
| 8 | A separable differential equation | official | $y\approx3-\frac9x$; $z=\pm\sqrt y$, asymptotes $\pm\sqrt3$ |
| 9 | Two particles on a rough slope | official | $\frac{11\sqrt3}8mg$ at $\frac\pi3$ to horizontal; $\frac{\sqrt3}8mg$ horizontal |
| 10 | Missile and anti-missile | official | $T=1$ |
| 11 | Connected particles, string breaks | official | time to top $\frac{2m_2T}{m_1+m_2}$; $m_1:m_2=3:5$ |
| 12 | Twins answering e-mails | official | $P(H\mid\text{yes})=ap+bq$; $\frac12$; $\frac12$ |
| 13 | Misprints and the binomial | official | $q\approx\frac12\lambda^2$; $n\approx2/\lambda$; $1-n(\lambda^2/2)^{n-1}$ |
| 14 | A normal–uniform mixture | official | $\mu=\frac{\lambda^2}{2(1+\lambda)}$; 0.8307 |

### STEP III

| Q | Topic | Provenance | Key answer |
|---|---|---|---|
| 1 | sin(sin x) = cos(cos x) | adapted (2005 Hints and Answers) | no solutions; $\sin(2\sin x)$ has a minimum at $\frac\pi2$ |
| 2 | Nearest points to the origin | adapted (2005 Hints and Answers) | $(0,\pm\frac ca)$; $(\pm\sqrt{c-a^2},\pm\sqrt c)$ |
| 3 | Quartics of the form f(g(x)) | adapted (2005 Hints and Answers) | $a^3-4ab+8c=0$; roots $1\pm\sqrt{\sqrt5-2}$, $1\pm i\sqrt{\sqrt5+2}$ |
| 4 | A non-linear recurrence | adapted (2005 Hints and Answers) | geometric $ak=2b$; period 2 $a^2+b^2=kab$; period 4 $b^2-a^2=kab$ |
| 5 | Common tangents of parabolas | adapted (2005 Hints and Answers) | one common tangent iff touching ($a_1\ne a_2$) or $b_1\ne b_2$ ($a_1=a_2$) |
| 6 | Cubics by cosh | adapted (2005 Hints and Answers) | $x^3-6x=6$: $2^{2/3}+2^{1/3}$, … |
| 7 | A substitution for integrals | adapted (2005 Hints and Answers) | $\frac1{n-1}\ln\lvert\frac{x^{n-1}-1}{x^{n-1}}\rvert$ |
| 8 | Complex numbers and circles | adapted (2005 Hints and Answers) | right angle at A iff $2aa^*=ac^*+ca^*$ |
| 9 | Repeated collisions with a wall | adapted (2005 Hints and Answers) | equal intervals $\frac d{ev}$ |
| 10 | Discs joined by an elastic band | adapted (2005 Hints and Answers) | $\frac23<\mu<1$; rest once if $\frac5{27}<\mu^2<\frac49$ |
| 11 | Three rods on a spindle | adapted (2005 Hints and Answers) | $\tan\theta=-\frac{(b-c)\sqrt3}{2a-b-c}$ |
| 12 | Combining timers | adapted (2005 Hints and Answers) | $\operatorname{Var}X=\frac45\sigma^2$; about [219.7, 220.5] |
| 13 | Drawing cards until zero | adapted (2005 Hints and Answers) | mean $w$; without replacement $\frac w2$ |
| 14 | Speeds and times of molecules | adapted (2005 Hints and Answers) | $C=\frac{(2a+1)!}{a!\,a!}$; $E(T)E(V)>s$ |

## Open work

- If an official 2005 Paper III mark scheme turns up (e.g. through an FOI request to Cambridge University Press & Assessment),
  replace the Paper III allocations with it and relabel it official.
