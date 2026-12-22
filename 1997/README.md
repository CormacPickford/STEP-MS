# 1997

| Paper | Question paper | Mark scheme | Checks |
|---|---|---|---|
| STEP II | [PDF](https://step.maths.org/sites/default/files/stepdbquestions/97/97-S2.pdf) · [LaTeX](https://step.maths.org/sites/default/files/stepdbquestions/97/97-S2.tex) · [mirror PDF](https://maths.org/step/sites/maths.org.step/files/stepdbquestions/97/97-S2.pdf) · [printed scan](https://pmt.physicsandmathstutor.com/download/Admissions/STEP/Papers/1997%20STEP%202.pdf) | [1997-S2-MS.pdf](1997-S2-MS.pdf) ([source](1997-S2-MS.tex)) | [verify_1997_S2.py](verify/verify_1997_S2.py): 73 checks, all pass |
| STEP III | [PDF](https://step.maths.org/sites/default/files/stepdbquestions/97/97-S3.pdf) · [LaTeX](https://step.maths.org/sites/default/files/stepdbquestions/97/97-S3.tex) · [mirror PDF](https://maths.org/step/sites/maths.org.step/files/stepdbquestions/97/97-S3.pdf) · [printed scan](https://pmt.physicsandmathstutor.com/download/Admissions/STEP/Papers/1997%20STEP%203.pdf) | [1997-S3-MS.pdf](1997-S3-MS.pdf) ([source](1997-S3-MS.tex)) | [verify_1997_S3.py](verify/verify_1997_S3.py): 88 checks, all pass |

## Grade boundaries

| Paper | Max | S | 1 | 2 | 3 |
|---|---|---|---|---|---|
| STEP II | 120 | 81 | 53 | 37 | 20 |
| STEP III | 120 | 81 | 59 | 38 | 22 |

**Low authority.** The only source found is a single forum post (Michael Dore, 27 June 2001, nrich discussion board
"STEP borderlines"). No official 1997 document was found. See [GRADE-BOUNDARIES.md](../GRADE-BOUNDARIES.md).

## Sources searched

- **Official mark schemes, hints, examiners' reports:** none found for 1997, and no Freedom of Information release of
  them. The STEP Support Programme's "Mark schemes etc" folder has nothing before 1998.
- **Expert solutions:** S. Siklos, *Advanced Problems in Mathematics*, 2nd ed. (Open Book Publishers, 2019, CC BY 4.0)
  solves **II Q2** (Problem 7), **II Q6** (Problem 8), **II Q9** (Problem 63), **III Q4** (Problem 27, three of the five
  parts) and **III Q7** (Problem 37). Those five schemes follow the book's method and are labelled **adapted**; marks
  and notes are ours.
- The book also labels Problem 66 ("Harry the calculating horse") as 1997 Paper II, but that question is **not** on the
  printed 1997 Paper II, so it is not used here.
- *Beyond STEP* (K. McNulty, CC0) has unofficial worked solutions to the whole year. It was not a source; it was only
  used to cross-check II Q12, II Q14 and III Q12, where its answers agree.

So **II Q2, Q6, Q9 and III Q4, Q7 are adapted and the other 23 schemes are self-generated**.

## How the questions were read, and errata

The database LaTeX (`97-S2.tex`, `97-S3.tex`) was compared page by page with scans of the printed papers.

| Paper | Q | Database | Printed paper / effect |
|---|---|---|---|
| III | 4 | $f(x)=x^3-4ax^2+6b^2x^2-4c^3x+d^4$ | $x^4-4ax^3+6b^2x^2-4c^3x+d^4$. **The database version cannot be answered.** |
| III | 2 | "How many positive values of $t$ correspond to a given value of $f(t)$?" | "How many values of $t$ correspond to a given positive value of $f(t)$?" |
| II | 4 | $P_n(x)$ in the remainder sentence | $P(x)$ |
| II | 6 | instruction about undefined tan/cot missing; "the equation" repeated | ignore values where tan or cot is undefined |
| II | 11 | "find upper and lower bounds on $H$" | adds "in terms of $a$, $b$ and $h$" |
| III | 1, 11 | "or otherwise" missing; "can both swung" | cosmetic |

One judgement a marker should know about: in **II Q14** "exactly two vehicles enter … and catch me up" is read as
"two enter and both catch me" ($\frac12e^{-2}$); the other reading would repeat the following question.

## Per-question index

### STEP II

| Q | Topic | Provenance | Key answer |
|---|---|---|---|
| 1 | Numbers with digits 0, 2, 5, 7 | self | $2^6\cdot7\cdot11\cdot101$ |
| 2 | A chain of equations | **adapted** (Siklos P7) | $x_n=\frac{2^{n+1}-2}{2^{n+1}-1}$ |
| 3 | Partial fractions and an integral | self | $a=\frac18$, $b=\frac14$, $c=-\frac18$, $d=\frac14$ |
| 4 | The remainder theorem | self | $r=3x^2-11x+11$; $P=x+x(x-1)\cdots(x-n)$ |
| 5 | The map $z=e^u(\cos v+i\sin v)$ | self | $w=1+i(\frac\pi2+2k\pi)$; horizontal strips |
| 6 | Tangent and cotangent equations | **adapted** (Siklos P8) | six roots in each part |
| 7 | The curve $y^2=x^2(a^2-x^2)$ | self | $\pm\frac12a^2$ |
| 8 | Inequalities by integration | self | proofs |
| 9 | Sphere drawn onto a step | **adapted** (Siklos P63) | $F_{max}=mg/\sqrt3$ |
| 10 | Explosion inside a cylinder | self | $q=\frac38$; $\frac3{40}Mv^2$; velocity $v$ |
| 11 | A tennis serve | self | $\frac{(a+b)^2h}{b(2a+b)}<H<\frac{(a+b)h}{b}$ |
| 12 | Cambridge Whispers | self | $\frac{14}{27}$; $\frac12(1+(2p-1)^n)$; expected number 2 |
| 13 | Buffon's needle | self | miss probability $1-\frac2\pi$ |
| 14 | A queue in a tunnel | self | 2; $\frac12e^{-2}$; $\frac18(1-e^{-2})$ |

### STEP III

| Q | Topic | Provenance | Key answer |
|---|---|---|---|
| 1 | Series for multiples of $e$ | self | $15e$ |
| 2 | $\ln t/t$ and $x^y=y^x$ | self | one or two values of $y$ |
| 3 | Roots of unity and a regular polygon | self | $2r^2n$ |
| 4 | Coefficient inequalities for a quartic | **adapted** (Siklos P27) | $a>b>c>d$ |
| 5 | A rolling wheel | self | $\pi:4$ |
| 6 | Chebyshev's equation | self | $y_n=\cos n\theta$ |
| 7 | Irrationality of $e$ | **adapted** (Siklos P37) | $b_n=1/n$ |
| 8 | Rotating a symmetric matrix | self | diag$(\cot^2\theta,\tan^2\theta)$ |
| 9 | A rod hung by two springs | self | $l_1:l_2=n_1:n_2$ |
| 10 | A marble with backspin | self | $\frac25$; $\frac13$ |
| 11 | A bell and its clapper | self | separation where the contact force vanishes |
| 12 | First heads; collecting 52 cards | self | $52H_{52}\approx234$ |
| 13 | Moment generating functions | self | $a^2+b^2=1$; lognormal moments |
| 14 | Rectangular plates | self | covariance $2(\mu_2\sigma_1^2+\mu_1\sigma_2^2)>0$ |
