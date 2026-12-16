# 1990

| Paper | Question paper (official database) | Mark scheme | Checks |
|---|---|---|---|
| STEP II | [PDF](https://step.maths.org/sites/default/files/stepdbquestions/90/90-S2.pdf) · [LaTeX](https://step.maths.org/sites/default/files/stepdbquestions/90/90-S2.tex) · [mirror PDF](https://maths.org/step/sites/maths.org.step/files/stepdbquestions/90/90-S2.pdf) | [1990-S2-MS.pdf](1990-S2-MS.pdf) ([source](1990-S2-MS.tex)) | [verify_1990_S2.py](verify/verify_1990_S2.py): 86 checks, all pass |
| STEP III | [PDF](https://step.maths.org/sites/default/files/stepdbquestions/90/90-S3.pdf) · [LaTeX](https://step.maths.org/sites/default/files/stepdbquestions/90/90-S3.tex) · [mirror PDF](https://maths.org/step/sites/maths.org.step/files/stepdbquestions/90/90-S3.pdf) | [1990-S3-MS.pdf](1990-S3-MS.pdf) ([source](1990-S3-MS.tex)) | [verify_1990_S3.py](verify/verify_1990_S3.py): 95 checks, all pass |

## Grade boundaries

**Not published.** No grade boundaries for STEP II or III of this year were found in any official or secondary source searched (Cambridge Assessment / OCR documents, examiners' reports, the Hints and Answers booklets, Mathsaurus). None are invented here. See [GRADE-BOUNDARIES.md](../GRADE-BOUNDARIES.md); the CSV row says "not found".

## Sources searched

- **Official mark schemes:** none published for 1990, and no Freedom of Information release of them was found.
- **Expert solutions:** S. Siklos, *Advanced Problems in Mathematics* (Open Book Publishers, CC BY) solves
  **II Q7** as Problem 44, "A differential-difference equation (1990 Paper II)". Our scheme was written
  independently; its answers agree with that solution (in particular the double root at $p=-2$, $k=-e^{-2}$).
  No 1990 Paper III question is in the book.
- So **every 1990 scheme is self-generated** and labelled as such (II Q7's label cites Siklos P44).

## How the questions were read

This thread ran in a build environment whose network policy blocks `step.maths.org` and `maths.org`, with no
browser available. The papers were read from the database's **LaTeX source** (`90-S2.tex`, `90-S3.tex`) through
a web-reading tool. It returns each question's mathematics verbatim, as LaTeX fragments, and its wording in close
paraphrase; the questions with delicate wording (II Q12, Q14, Q15; III Q3, Q4, Q13, Q15) and every doubtful
formula were also read in verbatim quotation. Every formula, condition and given answer the schemes use was
checked against the source text, but the prose was not compared character by character with the PDF.

The source is a retyped copy of the 1990 paper. Paper II is clean apart from two cosmetic slips. Paper III has
three slips that change the mathematics. Each is explained in the errata section of the PDF, and the scheme says
how to mark candidates who follow the printed text.

| Paper | Q | As printed in the database | Used in the scheme |
|---|---|---|---|
| II | 8 | misplaced brace in the markup of $(y^2-1)y'$ | renders correctly; the van der Pol equation $y''+(y^2-1)y'+y=0$ |
| II | 15 | "within a distance $t$ from $O$ it $t^2$" | "is $t^2$" |
| III | 5 | "if $y=\sin^{-1}y$" | $y=\sin^{-1}x$ |
| III | 7 | sketch $y=4x^4-4a^3-a^4$ | $y=4x^4-4a^3x-a^4$, the quartic of the inequality just proved (an $x$ is lost) |
| III | 8 | right-hand side $(x^3+3x)e^x$ | **Not solvable in elementary terms as printed** (the second integration needs $\int e^x/x\,dx$). The scheme gives that answer, with $\int_2^x e^t/t\,dt$, and the answer for $(x^3+3x^2)e^x=(x^3e^x)'$, almost certainly what was set. Same method marks for both. |
| III | 9 | (iv) first term $\frac{du}{d\theta}\frac{d^2u}{d\theta^2}$ | **False as printed** (the left side is $\sec^2\theta\tan\theta+1$). Correct: $\frac{du}{d\theta}\frac{d^2v}{d\theta^2}$, which makes it $\frac{d}{d\theta}(u'v')+u'^2=0$. Checked numerically at 30 points. |
| III | 14 | "moves … a distance in the direction of this line" | the symbol for the distance is lost; work $3\sqrt{17}\,d$ for distance $d$ |
| III | 16 | "$3-2\sqrt{2.}$" | $3-2\sqrt2$ (stray full stop) |

Three Paper II questions have features a marker should know about, none a misprint: in **Q8** the only solution
satisfying all the stated conditions is $y\equiv0$, so the identities are true but empty; in **Q11** the given
initial speed is exactly the critical one, so the particle approaches the centre without reaching it; and the
equilibrium in **Q13** is unstable.

## Per-question index

### STEP II

| Q | Topic | Provenance | Key answer |
|---|---|---|---|
| 1 | Quartics with no real roots | self | $x^2(x-1)^2+17-8x$ on $(0,2]$; $x^3(x-2)+(x-4)^2+1$ for $x>2$ |
| 2 | A trigonometric identity and Ptolemy's theorem | self | $PQ\cdot RS+QR\cdot PS=PR\cdot QS$ from chords $2R\sin(\text{half arc})$ |
| 3 | Sketching a cubic and $y^2=$ cubic | self | stationary points iff $2b\ge c\sqrt3$; seven cubic and three $y^2$ sketches |
| 4 | Lines dividing the plane | self | $n^2$ segments, $\frac12(n^2+n+2)$ regions |
| 5 | Perpendicular chords in the Argand diagram | self | $lm+pq=0$; three points close iff $a_1'=\pm ia_1$; four always |
| 6 | Fractions between two fractions | self | $\frac{17}{19}$ is the only one with denominator $<20$ |
| 7 | A differential-difference equation | self (Siklos P44) | solutions iff $k\ge-e^{-2}$; decay iff $-e^{-2}\le k<1$, $k\ne0$ |
| 8 | Integral identities for the van der Pol equation | self | $x(1)=0$; $\int y^2=\frac13\int y^4$; $\int y'^2=\int y^2$ |
| 9 | A parabola inside a cardioid | self | boundary $18\sqrt3+\ln(2+\sqrt3)$ |
| 10 | Matrices with $AB=0$ | self | $a,b\in\{-1,2,-3\}$; $c$ free if $a\ne b$, $c=0$ if $a=b$ |
| 11 | A particle in a groove of a rotating disc | self | $r\sinh(\theta+\alpha)=k$ |
| 12 | Bouncing down a staircase | self | $d_n\to U\sqrt{2h/g}\sqrt{(1+e)/(1-e)}=L$ |
| 13 | A non-uniform rod hung over a peg | self | $OP=b(a+d)/a$; needs $d<a^2/b$ |
| 14 | Elastic marbles in a trough | self | $v_n=\frac{1-\lambda}{1+\lambda}u$, $v_{n+1}=\frac{2u}{1+\lambda}$; (iii) $A_0$ rebounds |
| 15 | Shots at a circular target | self | $\frac{n\pi}{n+1}$; $\frac{(n-1)\pi}{n+1}$ |
| 16 | Ties, trousers and a photograph | self | $\frac{11}{68}$; $\frac{11}{63}$ |

### STEP III

| Q | Topic | Provenance | Key answer |
|---|---|---|---|
| 1 | $\tan9\theta$ and $\tan\frac{k\pi}{9}$ | self | product $\sqrt3$; $\sum\tan^6=33273$ |
| 2 | Points on a twisted cubic | self | $\det=\pm abc(a-b)(b-c)(c-a)$; $\cos A\hat OB=3/(a^2+1+a^{-2})\in(0,1)$ |
| 3 | Elements of a group | self | $ab=ba$; $c^{-n}b^sc^n=b^{sr^n}$ |
| 4 | Sums of cosines | self | $\frac{\sin(n+1)\beta\cos(\alpha+n\beta)}{\sin\beta}$; $2^n\cos^n\beta\cos(\alpha+n\beta)$ |
| 5 | Leibniz's rule and $\sin^{-1}x$ | self | $(1-x^2)y^{(n+2)}-(2n+1)xy^{(n+1)}-n^2y^{(n)}=0$ |
| 6 | A linear map and an ellipse | self | $8X^2+12XY+17Y^2=80$; area $8\pi$; tangent $13X+21Y=50$ |
| 7 | The curve $xy^2+x^3+a^2y=a^3$ | self | $-0.246a\le x\le1.072a$; asymptote $x=0$ |
| 8 | An exact second-order equation | self | corrected: $(1-x^3)y=e^x(x^2-2x+2)-16e^2-56e^2\ln\frac x2$ |
| 9 | The substitution $\tan\theta=\sinh u$ | self | $v=\cos\theta$; corrected (iv) |
| 10 | Roots of $kx=\sin x$ | self | $\delta\approx\frac1X+\frac2{3X^3}$, $X=(4n+5)\frac\pi2$ |
| 11 | A lamina struck by a particle | self | $\omega_0=\frac{9\sqrt2V}{26a}$; $V^2>\frac{26\sqrt2}{3}ag$ |
| 12 | A particle on a wedge, then a bounce | self | $s^2=\frac{200}{19}ga$; $DE=\frac{192}{19}a$ |
| 13 | Leaving the inside of a sphere | self | $\theta>30^\circ$ |
| 14 | Forces on a cube | self | $\lambda=4,\mu=3,\nu=4$; couple $(-7a,0,4a)$; work $3\sqrt{17}$ per unit distance |
| 15 | A twelve-sided die | self | $\frac{12}{13}$, $\frac3{52}$, $\frac1{52}$ |
| 16 | Broken rods and obtuse triangles | self | $3-2\sqrt2$; $3-4\ln2$ |
