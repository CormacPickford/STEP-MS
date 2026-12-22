# 1993

| Paper | Question paper (official database) | Mark scheme | Checks |
|---|---|---|---|
| STEP II | [PDF](https://step.maths.org/sites/default/files/stepdbquestions/93/93-S2.pdf) · [LaTeX](https://step.maths.org/sites/default/files/stepdbquestions/93/93-S2.tex) · [scan of the original](https://pmt.physicsandmathstutor.com/download/Admissions/STEP/Papers/Old-Format/1993%20STEP%202%20-%20Further%20A.pdf) | [1993-S2-MS.pdf](1993-S2-MS.pdf) ([source](1993-S2-MS.tex)) | [verify_1993_S2.py](verify/verify_1993_S2.py): 59 checks, all pass |
| STEP III | [PDF](https://step.maths.org/sites/default/files/stepdbquestions/93/93-S3.pdf) · [LaTeX](https://step.maths.org/sites/default/files/stepdbquestions/93/93-S3.tex) · [scan of the original](https://pmt.physicsandmathstutor.com/download/Admissions/STEP/Papers/Old-Format/1993%20STEP%203%20-%20Further%20B.pdf) | [1993-S3-MS.pdf](1993-S3-MS.pdf) ([source](1993-S3-MS.tex)) | [verify_1993_S3.py](verify/verify_1993_S3.py): 67 checks, all pass |

## Grade boundaries

**Not published.** No grade boundaries for STEP II or III of this year were found in any official or secondary source
searched. None are invented here. See [GRADE-BOUNDARIES.md](../GRADE-BOUNDARIES.md); the CSV row says "not found".

## Sources searched

- **Official mark schemes, hints or solutions:** none found for 1993. The STEP Support Programme's "Mark schemes etc"
  folder starts at 1998.
- **Expert solutions:** S. Siklos, *Advanced Problems in Mathematics*: its contents list one 1993 question, from
  Paper I, and none from Paper II or III.
- **Cross-check only:** K. McNulty, *Beyond STEP* 1993 worked solutions (single author, not reviewed), consulted after
  solving, on II Q4 and III Q11 and Q13 only. It agrees with our readings of those three. No text or method was taken.
- So **every 1993 scheme is self-generated**, and each is labelled as such.

The questions were read from the database's LaTeX source and checked against scans of the original printed papers.

## Errors in the original papers

| Paper | Q | As set | What is true | Marking suggested in the PDF |
|---|---|---|---|---|
| III | 13 | tension $\dfrac{5\pi-2}{\pi+7}mg$ | $\dfrac{5(\pi+2)}{\pi+7}mg$; the printed value leaves out the momentum of the chain arriving at $Q$ | deduct 2 marks at most for reaching the printed value |
| III | 11(i) | frame pivoted at $O$ starts to turn about $(1,1,2)$ | $(1,1,2)$ is the direction of the moment; the initial axis is $(25,25,32)$ | full marks for either |
| II | 4(iii) | closest approach over the speed $v_2$ | the intended value 1 needs $v_2<0$; with $v_2\ge0$ the infimum is $\sqrt{26}/5$ | see the PDF |

## Errata in the database copy

| Paper | Q | Database | Original |
|---|---|---|---|
| II | 8 | $b_1=a_2$ | $b_1=a_1$ |
| II | 13 | between $P_1$ and $P_3$ | between $P_1$ and $P_2$ |
| III | 3 | $e=1$ | $e=-1$ |
| III | 11 | (sentence missing) | the frame is initially at rest with no other forces acting |

## Per-question index

### STEP II

| Q | Topic | Provenance | Key answer |
|---|---|---|---|
| 1 | Colonel Blotto | self | $(9,0,0)$ never wins |
| 2 | Two integrals | self | $\sqrt{x^2+x}+\ln(\sqrt x+\sqrt{x+1})$ |
| 3 | Two Riccati equations | self | $y=\frac{kx^2+1}{x(kx^2-1)}$ in (ii) |
| 4 | Skew lines and two aircraft | self | 1 (see errors above) |
| 5 | Equiangular spiral | self | $\sec\alpha(e^{2\pi\cot\alpha}-1)$, $\sec\alpha$ |
| 6 | Matrix assertions | self | false, false, true, false |
| 7 | $2a^2+b^2=5c^2$ | self | only zero |
| 8 | AM–GM by induction | self | proof |
| 9 | Arguments of complex numbers | self | proof |
| 10 | Reducing a conic | self | $c=\frac15$ |
| 11 | Motion in a liquid | self | proofs |
| 12 | Sphere in a wedge | self | proofs |
| 13 | Charged beads | self | proofs |
| 14 | Ball in a room | self | proof |
| 15 | Rounding and truncation | self | 0.180, 1, 443 |
| 16 | Passengers and buses | self | method (value 0.19) |

### STEP III

| Q | Topic | Provenance | Key answer |
|---|---|---|---|
| 1 | Parametric parabola | self | volume $64\pi/15$ |
| 2 | Folium of Descartes | self | area $3/2$ |
| 3 | LU factorisation | self | $(4,-1,3)$ |
| 4 | Four series | self | $\ln3$, $\frac{x^2+x+2}{(1+x)(1+x^2)}$, 4, $\frac12$ |
| 5 | Quaternion group | self | cyclic subgroup of order 4 |
| 6 | Loci under $z/(z-1)$ | self | $\lvert w+i\rvert=1$; $z=0,\,1+i$ |
| 7 | Hyperbolic equations | self | $x=0.5470$, $y=0.7865$ |
| 8 | Section of a pyramid | self | proof |
| 9 | Inequalities | self | proof |
| 10 | A linear map | self | $\det=-1$ |
| 11 | Cubical frame | self | $\ddot\theta=\frac{2\sqrt3 g}{7a}$ |
| 12 | Elastic string | self | $k=2$ |
| 13 | Chain over a disc | self | $T=\frac{5(\pi+2)}{\pi+7}mg$ |
| 14 | Rebounding particle on a string | self | nearer $B$ |
| 15 | Two heads and two tails | self | proof |
| 16 | Truncated normal | self | 0.0051, 0.426 |

## Rebuilding

```
make YEAR=1993
```
