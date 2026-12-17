# Matched scalar portfolio for the three-curve diagonal

On identical inputs and chart parameters the genus-two quotient and two unrelated elliptic curves found different proper divisors. The three-curve construction uses both the determinant and a joint gcd of the first row of the same coefficient matrix. The comparison uses the union of scalar elliptic hits on j=0 and j=1728. It loads no input factors.

| Cohort | Inputs | Determinant | First row | Either | Two CM scalars | Shared | Quotient only | Scalars only | Quotient CPU | Fixed scalar CPU |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Frozen mod-5 strata | 55 | 46 | 18 | 52 | 43 | 40 | 12 | 3 | 1.285 s | 1.256 s |
| Frozen mod-6 strata | 40 | 16 | 22 | 32 | 35 | 27 | 5 | 8 | 3.270 s | 3.174 s |

For the determinant alone the exclusive split counts were 9 versus 6 on the first panel and 1 versus 20 on the repeat. The scalar counts on the individual curves were 31 and 30 on the first panel and 25 and 21 on the repeat. Both panels were reused after grading their original three source curves. The first favored the rank difference of the mod-5 geometry; the second selected its strata modulo 6. The panels share exactly three moduli, 9,797, 10,403 and 10,807. Together they contain 95 panel entries and 92 distinct moduli.

At matched per-input CPU, counting a pair of completed scalar evaluations only when both fit in the time allowed by that modulus's genus-two matrix, the scalar portfolio split exactly the same inputs as with the four fixed charts. Three or four full paired evaluations fit on each modulus. All additionally attempted random quadratic charts were timed; their last overrun was excluded from the matched score. The wall clock and implementation may affect this last included evaluation on other machines. The full scalar time including overrun and the fixed four charts was 1.596 and 4.093 CPU seconds on the two panels.

All 95 panel entries had the same dense genus-two matrix entries as the earlier completed three-curve calculations. The native grader verified 880 numerical scalar coefficients over both primes (1,760 native matrix entries), including every additional attempted chart. These finite results document a gain on one stratified cohort and a lower total yield against the two scalar curves on the other. No deep formal coefficient was evaluated on the large challenges. [Frozen protocol](tensor-diagonal-cm-portfolio-protocol.md) · [Verified per-input outcomes and times](tensor-diagonal-cm-portfolio-grade.json)
