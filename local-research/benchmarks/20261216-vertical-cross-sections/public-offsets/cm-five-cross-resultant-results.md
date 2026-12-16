# A planted 986-bit cross-center split and its integer comparator

The frozen degree-five vertical solver recovered a 493-bit prime from the 986-bit product of two proven 493-bit primes. At scale 1 only the pair of centers 3 and 7 split it, once at each of the two prewritten clocks. All setup tests, single-center trace tests, and same-center sheet comparisons missed. Scale 3 had no hit. The input was deliberately constructed from a cross-center resultant. It contributes one structured control, outside every ordinary or challenge denominator. The full input and both primes are in the [construction and isolated solver receipt](cm-five-cross-resultant.json).

## Producing the control

Write h²=5, w=10+6h, and U_c=(c+√w)/(c−√w). The trace U_c+1/U_c is Y_c=(2(c⁴+80)+24c²h)/D_c, with D_c=c⁴−20c²−80. For V_0=2, V_1=X, V_k=XV_{k−1}−V_{k−2}, the trace of U_c^k equals V_k(Y_c). The bar denotes h↦−h. A prewritten pair c<d has a public integer

    R_k = Norm[ D_c^k D_d^k (V_k(Y_c) − V_k(bar(Y_d))) ].

These integers are nonzero. In a complex embedding in which √w is real and √bar(w) purely imaginary, the unit at a positive center on the first sheet has modulus different from one and the second unit has modulus one. Equality of traces would force the units raised to k to be equal or inverse, contradicting their differing moduli.

The [frozen protocol](cm-five-cross-resultant-protocol.md) considered odd primes k≤251, then the 28 pairs c<d in 1,…,8. It removed denominator factors, the immediate degree-one factor and small primes from candidate sources. Its first qualifying target was the 213th resultant, at k=23. The 927-bit raw norm and its 887-bit quotient by R_1 have the same proper gcd with the final input. The search inspected 25 probable-prime candidates and took 1.15 process CPU seconds. Trial stripping sufficed. PARI confirmed both selected primes with isprime. The other prime came from the first deterministic hash proposal. [Generator](cm-five-cross-resultant.py)

## Independent comparisons

| Input to the clean solver | Tests | First verified divisor |
|---|---|---|
| Decimal n and frozen vertical solver | 16 setup, 64 single-trace, 144 sheet-pair comparisons across both clocks and scales | p at scale 1 and (3,7), at both clocks |
| Decimal n and public raw integer norms | Odd-prime/center portfolio in the frozen order | Same p on probe 213, 0.0045 process CPU seconds in the paired scan |
| Decimal n and public norms divided by R_1 | Same probes | Same p on probe 213 |

Both solvers ran with workspace reads, writes and network access denied. The integer comparator expanded (c+√w)^(2k)+(c−√w)^(2k) by the binomial theorem and cleared its denominator. Its computation is independent of the recurrence used for planting. The frozen vertical solver took 1.15 process CPU seconds on this input. The comparison establishes a working cross-center read under the imposed arithmetic condition. The direct integer portfolio is already sufficient to find that condition on this control. [Integer comparator](cm-five-cross-resultant-comparator.py)

An after-key check evaluated both square roots of 5 and both signs of each square root of w and bar(w) directly in the prime field. Two of the eight ratios U_3/U_7 are reciprocal elements of exact order 23. Neither the other sign choices nor the other square-root orientation gives another ratio killed by the smooth clock. Removing its single factor of 23 eliminates all eight equalities. At the independent cofactor, the original traces have no cross-center equality at either clock or scale. [Native verification code](cm-five-cross-resultant-grade.py) and [exact grading record](cm-five-cross-resultant-grade.json)
