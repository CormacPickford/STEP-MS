# 2007

| Paper | Question paper (official database) | Mark scheme | Checks |
|---|---|---|---|
| STEP II | [PDF](https://step.maths.org/sites/default/files/stepdbquestions/07/07-S2.pdf) · [LaTeX](https://step.maths.org/sites/default/files/stepdbquestions/07/07-S2.tex) · [mirror PDF](https://maths.org/step/sites/maths.org.step/files/stepdbquestions/07/07-S2.pdf) | [2007-S2-MS.pdf](2007-S2-MS.pdf) ([source](2007-S2-MS.tex)) | [verify_2007_S2.py](verify/verify_2007_S2.py): 81 checks, all pass |
| STEP III | [PDF](https://step.maths.org/sites/default/files/stepdbquestions/07/07-S3.pdf) · [LaTeX](https://step.maths.org/sites/default/files/stepdbquestions/07/07-S3.tex) · [mirror PDF](https://maths.org/step/sites/maths.org.step/files/stepdbquestions/07/07-S3.pdf) | [2007-S3-MS.pdf](2007-S3-MS.pdf) ([source](2007-S3-MS.tex)) | [verify_2007_S3.py](verify/verify_2007_S3.py): 71 checks, all pass |

Each 2007 paper has **14 questions** (8 pure, 3 mechanics, 3 probability and statistics).

## Grade boundaries

Minimum raw mark for each grade (out of 120: the six best answers count). Shown in each PDF too (box on the first page).

| Paper | S | 1 | 2 | 3 | Cumulative % at S / 1 / 2 / 3 | Source |
|---|---|---|---|---|---|---|
| II (9470) | 95 | 67 | 56 | 35 | 12.89 / 38.10 / 53.50 / 83.19 | primary: OCR *STEP Solutions, June 2007* booklet, "Unit Threshold Marks", p. 53 |
| III (9475) | 86 | 64 | 52 | 35 | 12.63 / 38.30 / 57.56 / 85.09 | primary: OCR *STEP Solutions, June 2007* booklet, "Unit Threshold Marks", p. 53 |

These were listed as secondary (Mathsaurus only) before this year was done; the official table agrees with Mathsaurus and
adds the cumulative percentages. See [GRADE-BOUNDARIES.md](../GRADE-BOUNDARIES.md) and `data/grade-boundaries.csv`.

## Sources searched

- **Official mark scheme, Paper II: found and used.** Cambridge's *STEP II 2007 Marking Scheme*, in two typed parts:
  "2007 SII MS pure.pdf" (Q1–Q8, 12 pp.) and "2007 SII MS applied.pdf" (Q9–Q14, 12 pp.), in the STEP Support Programme's
  public Google Drive folder of past schemes (<https://drive.google.com/drive/folders/1VSS27_SnSPK4-waM9CG3LGONno_hyZPt>).
  Every mark, mark type and marker note in the Paper II scheme comes from it, so all 14 questions are labelled **official**.
  The full working shown was written for this project and checked against the scheme and the booklet below.
- **Official mark scheme, Paper III: none found.** The complete listing of the same Drive folder has no 2007 Paper III scheme,
  and no web page or Freedom of Information release with one was found. Paper III is therefore **adapted** from the
  Solutions booklet. The mark allocations are this project's, in the style of the official Paper II scheme.
- **STEP Solutions and Report (OCR, June 2007):** one 56-page **scanned** booklet ("2007 STEP Solutions.pdf" in the Drive
  folder; identical to Physics & Maths Tutor's `.../Solutions-and-Reports/2007 Solutions.pdf`), read by OCR (tesseract) with
  every formula checked against the page images. Paper II hints are on pp. 21–27, Paper III **full worked solutions** on
  pp. 29–40, the Paper II and III reports on pp. 45–51 and the grade boundaries on p. 53. **All 28 final answers agree** with
  these schemes (see the errata below for the booklet's own slips).
- **Examiners' report (stand-alone, 11 pp.):** two copies in the Drive folder, identical to the report pages of the booklet.
- **Expert solutions:** S. Siklos, *Advanced Problems in Mathematics* (Open Book Publishers, 2016, CC BY) has no 2007 question.

## How the questions were read

The database's LaTeX source (`07-S2.tex`, `07-S3.tex`) was downloaded directly and read in full. The official Paper II scheme
and the booklet's Paper III solutions confirm the reading of every question.

Points a marker should know:

| Paper | Q | Point | Used in the scheme |
|---|---|---|---|
| II | 2 | The region R is ambiguous (two regions are bounded by the curve, x = p and y = n). The examiners apologised; the left-hand region (area 11(q−p)⁴/32, verified) also earns marks. | Both regions, as the official scheme. |
| II | 5 | **Project note:** gⁿ(t) = sin(arcsin t + nπ/6) holds only while arcsin t + nπ/6 ≤ 2π/3; after that gⁿ = gⁿ⁻² (e.g. g⁵(0) = 1, not ½). The official alternative "g²(t) = t" holds only for √3/2 ≤ t ≤ 1. The examiners knew ("g is even weirder than that") and gave full marks for either approach. | Official marks kept; the true answer is given and verified. |
| II | 10 | The force P can act either way; the official scheme gives 4 of the 20 marks for the second case. | As official. |
| II | 11 | **Official scheme slip:** speed at P written 5√5·√(1²+3²); it means 5√5·√(1+3) = 10√5, the value used. | Corrected. |
| III | 9 | For β < 2α − π/2 the beads pass through diametrically opposite positions to the mirror image and back. The booklet's period (4/k) arccos((π/2 − α)/(β − α)) is that of the beads' motion; the acute angle θ repeats twice as often. At β = 2α − π/2 the beads stop at opposite ends of a diameter and stay there. | Booklet's period, either accepted if stated; verified by integrating the equations of motion. |
| III | 14 | Part (iii) asks for a conclusion "without detailed calculations". The booklet argues with one dart; the scheme gives a cleaner stochastic-dominance argument. | Either argument. |
| III | 3, 8, 13 | **Booklet slips:** Q3(i) "F₆ = 5" for F₅; Q8(ii) "A = B" for its constants C = D; Q13(iii) mean jump "q + 2p" for p + 2q (its formula uses p + 2q). | Corrected. |

## Per-question index

### STEP II

| Q | Topic | Provenance | Key answer |
|---|---|---|---|
| 1 | Binomial approximations to surds | official | $\sqrt3\approx1.73205$ ($k=8$); $\sqrt6\approx2.44949$ ($k=-4$); $k=29$ gives $\frac{3029}{2100}$ |
| 2 | A cubic and its symmetry | official | $b=3(p+q)$, $c=6pq$; area $\frac12(q-p)^4$ |
| 3 | Integrals by t = tan(x/2) | official | $I=\frac\pi4$; $\frac{\pi}{6\sqrt3}$ |
| 4 | A factorised trigonometric equation | official | (i) $\frac{2\pi}3,\frac{5\pi}3$; (ii) all $x$; (iii) $\frac\pi4,\frac{3\pi}4,\frac{5\pi}4,\frac{7\pi}4,\frac\pi3,\frac{4\pi}3$ |
| 5 | Iterated functions | official (project note) | $f^3(x)=x$, $f^{2007}(x)=x$; $g^n$ see note |
| 6 | ∫√(3+x²) and a quadratic ODE | official | $y=\pm\bigl(\frac16x\sqrt{3+x^2}+\frac12\ln(x+\sqrt{3+x^2})\bigr)-\frac16x^2+C$ |
| 7 | Jensen's inequality | official | $\sin A+\sin B+\sin C\le\frac{3\sqrt3}2$; minimum $-2$ |
| 8 | Ceva's theorem by vectors | official | $BD:DC=\gamma:\beta$; product of ratios 1 |
| 9 | A particle hits a cone | official | $w=\frac{mu(1+e)\cos\alpha}{M+m\cos^2\alpha}$; greatest at $\cos\alpha=\sqrt{M/(2M+m)}$ |
| 10 | Cylinder and hemisphere on a rough plane | official | centre of mass $\frac94r$ from the base; $\mu\ge\lvert\frac98-\frac12\cot\alpha\rvert$ |
| 11 | Projectile and marksman | official | $P=(\frac{75}2,\frac{25\sqrt3}2,\frac{25}4)$, bearing 060°; misses by about 2.8 m |
| 12 | Throwing two dice until both show 6 | official | $E=\frac{3-2p}{p(2-p)}$; $p\approx\frac{m+1-\sqrt{m^2-m+1}}m$ |
| 13 | The birthday problem | official | $k=23$; 253 guests |
| 14 | A piecewise density | official | $k=e^{1/3}$, $a=\frac23$; median $3e^{1/3}-\frac32\approx2.687$ |

### STEP III

| Q | Topic | Provenance | Key answer |
|---|---|---|---|
| 1 | tan of a sum of four angles | adapted (2007 Solutions booklet) | $\tan(\sum\theta_i)=\frac{d-b}{a-c+e}=0$, so $\sum\theta_i=n\pi$ |
| 2 | Series from (1−4x)^(−1/2) | adapted (2007 Solutions booklet) | 60; 1 |
| 3 | Fibonacci identities | adapted (2007 Solutions booklet) | $F_{2n+1}F_{2n-1}-F_{2n}^2=1$; $F_{2n+1}\mid F_{2n-1}^2+1$ |
| 4 | The tractrix | adapted (2007 Solutions booklet) | $PQ=a$; $\rho=a\cot t$; $C=(a\ln\tan\frac t2,\,a\operatorname{cosec}t)$ |
| 5 | Higher derivatives of ln(x²−1) | adapted (2007 Solutions booklet) | $\frac{d^ny}{dx^n}=\frac{2(-1)^{n-1}(n-1)!\cosh n\theta}{r^n}$ |
| 6 | Perpendicular chords in a circle | adapted (2007 Solutions booklet) | $pq+rs=0$; $n=3$: two choices of $B_1$; $n=4$: any $B_1$ |
| 7 | π without π | adapted (2007 Solutions booklet) | $t(x)+t(1/x)=\frac p2$; $3t(\frac1{\sqrt3})=\frac p2$ |
| 8 | Riccati equations via linear ones | adapted (2007 Solutions booklet) | $y=\frac{1-e^{-x}}{3(x+e^{-x})}$; (ii) $y=\frac{1+e^x}{x+e^x}$ |
| 9 | Two beads and a spring on a hoop | adapted (2007 Solutions booklet) | period $\frac{2\pi}k$ or $\frac4k\arccos\frac{\pi/2-\alpha}{\beta-\alpha}$; none at $\beta=2\alpha-\frac\pi2$ |
| 10 | Bouncing back along the same path | adapted (2007 Solutions booklet) | $2\tan\phi\tan\theta=1$; $R_{\max}=\frac{V^2}{\sqrt3g}$ |
| 11 | A wheel and a hoop rolling off a table | adapted (2007 Solutions booklet) | (i) $F=0$, drop $\frac{ag-u^2}{3g}$; (ii) $F=\frac12mg\sin\theta\ne0$ |
| 12 | A random number of experiments | adapted (2007 Solutions booklet) | $\operatorname{Var}Y=n\sigma^2+\frac{n(n-1)}3\mu^2$ |
| 13 | A frog jumping into a pond | adapted (2007 Solutions booklet) | $A=\frac{q^2}{(1+q)^2}$, $B=\frac q{(1+q)^2}$, $C=\frac1{1+q}$; $u_n\approx\frac n{p+2q}$ |
| 14 | Darts and enclosing circles | adapted (2007 Solutions booklet) | $\frac{n\pi}{n+1}$, $\frac{(n-1)\pi}{n+1}$, $\frac{4n}{n+1}$; larger on the square board |

## Open work

- If an official 2007 Paper III mark scheme turns up (e.g. through an FOI request to Cambridge University Press & Assessment),
  replace the Paper III allocations with it and relabel it official.
