# A full integer-resultant sweep through prime exponent 4093

The odd-prime library found no divisor on the 28 historical inputs with supplied splits, the 28 hard challenges, the 28 independently generated size-matched controls, or the four smooth-successor controls. The one separately constructed 986-bit diagnostic split at exponent 23 and centers 3 and 7. No other exponent or pair split the diagnostic. These counts come from a sandboxed GMP process receiving one decimal modulus, with network and workspace reads disabled. [Frozen protocol](cm-five-cross-prime-sweep-protocol.md), [decimal inputs and source hashes](cm-five-cross-prime-sweep-freeze.json), [per-input records](cm-five-cross-prime-sweep-rows.jsonl)

| Cohort | Inputs split | Pairs at prime k≤251 | Pairs at prime 257≤k≤4093 | Worker CPU seconds |
|---|---:|---:|---:|---:|
| Historical | 0/28 | 41,552 | 399,840 | 1.508 |
| Hard challenges | 0/28 | 41,552 | 399,840 | 4.767 |
| Size-matched generated | 0/28 | 41,552 | 399,840 | 4.791 |
| Smooth-successor structured | 0/4 | 5,936 | 57,120 | 1.422 |
| Resultant-planted diagnostic | 1/1 | 1,484 | 14,280 | 0.102 |

Every input also received eight denominator checks and 28 immediate comparisons at k=1. The 563 odd primes and 28 distinct center pairs gave 1,402,996 prime-exponent comparisons in total. The worker recurred in the quadratic ring over the given modulus, multiplying 28 norms before each batch gcd. Whenever that gcd exceeded one, it tested the individual norms. All batches on the first 88 inputs had gcd one. For four predeclared probes per modulus, the grader used direct binary power in the integer quartic ring to reconstruct the denominator-cleared norm. All 356 congruences agreed, including a 196,832-bit norm at the largest exponent. [GMP solver](cm-five-cross-prime-sweep.c), [runner and independent grader](cm-five-cross-prime-sweep.py), [verified counts](cm-five-cross-prime-sweep-grade.json)

## How many primes can this fixed portfolio reach?

The candidates are divisors of fixed public integers. Let R_k(c,d) be the norm in the [construction](cm-five-cross-resultant-results.md). Each of its two real embeddings compares a non-torsion real Cayley unit with a unit of complex modulus one, so R_k(c,d) is nonzero. Both choices of w=10±6√5 have |w|<24 and |√w|<5. At c≤8 the denominator-cleared numerator of V_k(Y_c) has absolute value at most 2·((c+5)²(c²+24))^k < 2·2^(14k) under either embedding. Also |D_c|<2^12. Taking the difference over two centers and multiplying embeddings gives |R_k(c,d)|<2^(4+52k). Hence

    log₂ product_{k,c<d} |R_k(c,d)| < 28 ∑_k (4+52k) = 1,558,112,640.

At most 3,365,254 distinct primes of at least 464 bits can divide this entire fixed library, uniformly over all conceivable input moduli. Setup denominators here are smaller than 4,096. The bound concerns the 563 listed prime exponents; the separate experiment using the full smooth or modulus-dependent clock has different candidates.
