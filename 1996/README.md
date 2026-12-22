# 1996

| Paper | Question paper | Mark scheme | Checks |
|---|---|---|---|
| STEP II | [PDF](https://step.maths.org/sites/default/files/stepdbquestions/96/96-S2.pdf) · [LaTeX](https://step.maths.org/sites/default/files/stepdbquestions/96/96-S2.tex) · [mirror PDF](https://maths.org/step/sites/maths.org.step/files/stepdbquestions/96/96-S2.pdf) · [printed paper scan](https://pmt.physicsandmathstutor.com/download/Admissions/STEP/Papers/1996%20STEP%202.pdf) | [1996-S2-MS.pdf](1996-S2-MS.pdf) ([source](1996-S2-MS.tex)) | [verify_1996_S2.py](verify/verify_1996_S2.py): 47 checks, all pass |
| STEP III | [PDF](https://step.maths.org/sites/default/files/stepdbquestions/96/96-S3.pdf) · [LaTeX](https://step.maths.org/sites/default/files/stepdbquestions/96/96-S3.tex) · [mirror PDF](https://maths.org/step/sites/maths.org.step/files/stepdbquestions/96/96-S3.pdf) · [printed paper scan](https://pmt.physicsandmathstutor.com/download/Admissions/STEP/Papers/1996%20STEP%203.pdf) | [1996-S3-MS.pdf](1996-S3-MS.pdf) ([source](1996-S3-MS.tex)) | [verify_1996_S3.py](verify/verify_1996_S3.py): 53 checks, all pass |

## Grade boundaries

**Not published.** No grade boundaries for STEP II or III of this year were found in any official or secondary source searched. None are invented here. See [GRADE-BOUNDARIES.md](../GRADE-BOUNDARIES.md); the CSV row says "not found".

## Sources searched

- **Official mark schemes, hints or solutions:** none found for 1996, and no Freedom of Information release of any.
- **Expert solutions:** S. Siklos, *Advanced Problems in Mathematics* (Open Book Publishers, CC BY 4.0, doi:10.11647/obp.0181) solves II Q2 (Problem 16) and II Q4 (Problem 39). Those two schemes are adapted from it.
- **Cross-check only:** K. McNulty, *Beyond STEP* 1996 worked solutions (unvetted, single author). The key answers compared agree; nothing was taken from it.
- **The other 26 schemes are self-generated.** All mark allocations are our judgement, not Cambridge Assessment's.

## The papers and their errata

The database LaTeX was compared with scans of the original printed papers. The schemes follow the printed papers.

| Paper | Q | Database (or printed paper) | Used in the scheme |
|---|---|---|---|
| III | 11 | database: weight term $mg\sin\theta$ and no mass for the ring | $mg\sin2\theta$ and mass $m$, as printed |
| III | 7(i) | database: $A\alpha^3+B\alpha\beta+C$ | $C\gamma$, as printed |
| III | 10(i) | database: $W_1\ge W_2$ | $W_1>W_2$, as printed |
| II | 11 | printed paper: $y$ is the extension "from its equilibrium length", but its equation needs the extension from the natural length | $y$ from the natural length |
| III | 13 | printed paper: lower bound stated for $k\ge\lambda$ | needs $k>\lambda$ |

## Per-question index

### STEP II

| Q | Topic | Provenance | Key answer |
|---|---|---|---|
| 1 | Coefficients in a cube | self | 369; 462 |
| 2 | Three equations in $yz$, $zx$, $xy$ | adapted (Siklos P16) | $\pm(2,1,3)$ |
| 3 | Fibonacci identities | self | $(-1)^n$; addition formula |
| 4 | An integral by two substitutions | adapted (Siklos P39) | $4\sqrt2-\pi-2$ |
| 5 | Fifth roots of unity | self | surd forms of $\sin$, $\cos$ of $2\pi/5$ |
| 6 | Proper factors | self | 192; 120 |
| 7 | A locus in a square | self | the diagonals and the circumcircle |
| 8 | An equation with $f(-x)$ | self | $2\cos x-\cos 2x-x$ |
| 9 | Cone and hemisphere toy | self | $\lambda=\sqrt3$ is critical |
| 10 | Letting go of a wheel | self | $\omega_0=\sqrt{g/a}$ |
| 11 | Elastic string in a lift | self | $\frac{2af}{g}\lvert\sin\frac12\omega T\rvert$ |
| 12 | Maximum of uniforms; first failure | self | $\lambda/n$ |
| 13 | Meeting on a grid | self | $\binom{2n}{n}/4^n$; $\frac14$ |
| 14 | A truncated uniform variable | self | $K\approx120067$ |

### STEP III

| Q | Topic | Provenance | Key answer |
|---|---|---|---|
| 1 | Powers of hyperbolic functions | self | $\cosh^nx$ as a sum of $\cosh kx$ |
| 2 | Linear equations with parameters | self | unique iff $a\ne0,1$ |
| 3 | $\int dx/(1-a\cos x)$ | self | arctan formula |
| 4 | Largest product with a given sum | self | $4\times3^{332}$ |
| 5 | $\tan7\theta$ | self | $\sqrt7$; 5 |
| 6 | Groups of matrices | self | multiples of the all-ones matrix |
| 7 | Symmetric functions; Heron | self | $\{0,\frac{1\pm\sqrt5}{2}\}$; area 8 |
| 8 | Möbius transformations | self | involution iff $a=d$ (or the identity) |
| 9 | Particle leaving a sphere | self | leaves at $\cos\theta=\frac23$ |
| 10 | Two cylinders on a slope | self | three friction conditions |
| 11 | Ring on a wire | self | $10\pi\sqrt{a/91g}$ |
| 12 | A Markov chain | self | $(\frac16,\frac13,\frac12)$ |
| 13 | Chebyshev's inequality | self | upper and lower bounds |
| 14 | Punctures | self | $\alpha T/2$ and $\alpha/(\alpha+\beta)$ |

## Rebuilding

```
make YEAR=1996
```
