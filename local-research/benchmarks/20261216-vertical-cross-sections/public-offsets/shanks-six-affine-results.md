# Six linked elliptic fibres with a shared slope and intercept

The six-fibre section split **68/210** exhaustive small products. Nine of those splits survived all tested two-fibre, four-fibre, single-coordinate and wrong-registration controls. A fresh holdout produced a tenth exclusive split, **666,137 = 751 × 887**, with no individual rational two-torsion sheet at either prime. The six-fibre section split **0/28 historical, 0/28 generated size-matched and 0/28 hard** inputs. This run closed all 870 frozen rows in 30.26 wall seconds, including 3.88 process seconds for the hard panel. [Protocol](shanks-six-affine-protocol.md) · [Freeze](shanks-six-affine-freeze.json) · [Input-only records](shanks-six-affine-rows.jsonl)

## The added equation

At a written origin use the three matched two-torsion pairs $(a,a^2)$ in the two elliptic models of the [original experiment](shanks-paired-results.md). In the same cubic algebra, $A=2U^eV^e$ and $B=U^{2e}+1$. Use their coefficients in the fixed basis $1,a,a^2$. The new scalar is
$$ D=B_1A_2-B_2A_1.$$
The discriminant is a checked unit. The Vandermonde comparison identifies this scalar, up to a unit, with the affine collinearity determinant of all three points $(B(a_i),A(a_i))$ on the six physical fibres. If $B$ is nonconstant modulo $r$, then $D=0\bmod r$ gives $A=\lambda B+\mu$ with uniquely determined $\lambda,\mu\in\mathbb F_r$. This holds for split and inert cubics alike. Test $\gcd(D,n)$ directly. In the same row measure whether $A$ or $B$ is constant through their two nonconstant coefficients, and whether $A,B$ are proportional via all three minors. The strict physical comparison requires $\lambda\mu\ne0$ at the prime giving the split.

## Complete counts

| Cohort | Inputs | True determinant | Rotated sheet | Wrong origin | True split with nonzero slope and intercept | Exclusive after lower-arity and scalar controls |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| All distinct primes from 11 to 97 | 210 | 68 | 30 | 36 | 47 | 9 |
| Both primes in [128,256) | 96 | 6 | 4 | 4 | 3 | 0 |
| Both primes in [512,1024) | 96 | 3 | 2 | 1 | 2 | 1 |
| Both primes in [4096,8192) | 96 | 0 | 0 | 0 | 0 | 0 |
| Both primes in [65536,131072) | 96 | 0 | 0 | 1 | 0 | 0 |
| Two further prime dyads starting at $2^{24},2^{32}$ | 192 | 0 | 0 | 0 | 0 | 0 |
| Historical solved | 28 | 0 | 0 | 0 | 0 | 0 |
| Generated size-matched | 28 | 0 | 0 | 0 | 0 | 0 |
| Hard RSA | 28 | 0 | 0 | 0 | 0 | 0 |

The exclusive count requires every competing variant to miss the **entire input**, including any lower-arity, nuisance, setup or wrong-registration test. It also removes any one-coordinate gcd from the 96 signed/conjugated/inverted checks per fully viable input. The original lower clocks $n+2,n^2+2$ were additionally run at every remaining nominee. The independent native grader reconstructed both coordinate functions at the actual prime factors and checked 18,584 exact determinant and nuisance records. All reported proper divisors were verified by integer division from the original modulus. [Native grade source](shanks-six-affine-grade.py) · [Native grade receipt](shanks-six-affine-grade.json)

On the exclusive holdout $n=666137$, the registered values are $t=503271,c=429877,e=n$. At 887 the public basis gives $A=(60,102,202)$ and $B=(200,209,640)$. Direct substitution gives $A=879B+773$. The cubic is irreducible, so this nonconstant $B$ takes three distinct conjugate values. At 751 the cubic is also irreducible and the determinant is nonzero. The origin yields $D=5322\bmod n$ and $\gcd(5322,666137)=887$. Each of the three nuisance gcds is one. This witness uses a nonzero intercept and slope, and all earlier registered equalities and one-coordinate returns miss.

For comparison, hold a nonconstant $B$ fixed and let $A$ be independent uniform in any three-dimensional algebra over $\mathbb F_r$. Exactly $r^2$ of its $r^3$ elements are of the form $\lambda B+\mu$; $(r-1)^2$ give a nonzero slope and intercept. For an inert cubic this raises generic collinearity to $1/r$ from the $1/r^2$ generic chance of a base-field ratio. The actual transported $A,B$ are correlated; the finite benchmarks measure that correlation. The new comparison yields verified exclusive examples at small size and leaves the hard-input score unchanged.

The input-only stream SHA-256 is `35f1b1a7bce74c4c0c87f1dc79243b7cb68a563c49325f73ef237e587c5954fe`. The post-seal native grade is `fceca2c9b10ae04ea10aadd6b618303dc417d4bb652a9d35ba3312fc0db38d93`.

