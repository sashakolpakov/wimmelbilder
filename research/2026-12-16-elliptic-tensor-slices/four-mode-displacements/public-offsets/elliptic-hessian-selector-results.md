# Choosing the pairing of four marked elliptic curves

On **480 new balanced semiprimes**, the frozen Jacobi choice split **199**, against **196** for one public hashed section and **213** for the fixed \(01\mid23\) section. Trying all three partitions split **307**, at three section evaluations per input. At the same one-section cost the arithmetic selector did not show a reproducible advantage.

| Prime bits, 96 fresh inputs per row | Fixed 01 versus 23 | Public hash choice | Jacobi choice | Any of the three |
|---|---:|---:|---:|---:|
| 23 | 88 | 85 | 86 | 95 |
| 25 | 63 | 55 | 55 | 89 |
| 26 | 48 | 45 | 47 | 83 |
| 28 | 13 | 11 | 11 | 38 |
| 32 | 1 | 0 | 0 | 2 |
| All | 213 | 196 | 199 | 307 |

Each input received four independently seeded public curves and a width of 64 on each raw Hessian trajectory. The only change between the sections was which two numerical lanes went on either side of a product equality. Their individual counts were 213, 203 and 202. The prime pairs were produced by independent primality rejection draws in each written bit band, then shuffled. The generator's secret grading table was opened only for the independently coded post-solve verification. The canonical section on the 140 repeated controls reproduced every saved witness, including the originating indices and factors. [Frozen protocol](elliptic-hessian-selector-protocol.md) · [All new moduli](elliptic-hessian-selector-fresh.tsv)

The Jacobi selector computes \((B_i/N)\) on each marked model \(y^2=x^3+B_i\). It chooses a partition minimizing the absolute difference between the sums of these signs on the two sides; one modulus-only hash order resolves ties. The reference hash policy takes the first partition in the very same order. The arithmetic selection changed 65 decisions, gaining 10 factors and losing 7 against the hash. The two-sided exact paired-test probability under equal discordant win rates is 0.629. Against the fixed choice it gained 30 and lost 44 (0.130). On the 169 rows with two signs of each kind, the two balanced partitions pooled gave 157 hits in 338 trials while the unbalanced partition gave 78 in 169 trials. Multiple partitions of a single input share their curves. Aggregate preparation plus the one paid section used 20.10 CPU seconds for the fixed rule and 20.14 for the Jacobi rule. Computing all three and the symbol tags used 59.89 CPU seconds.

On the 56 earlier generated controls the counts were respectively 19 fixed, 16 hash, 16 Jacobi and 23 from all three. The same three numerical partitions were tested at width 32 on the 28 corrected RSA challenges, 28 historically solved RSA inputs and 28 new challenge-size semiprimes. Every one of these three panels returned zero factors, including the entire three-section portfolio. The hard-panel requirement of 12 actual splits remains unmet.

The independent grader counted all local equalities at both primes and all whole-modulus equalities, using multiplicity histograms of the actual products instead of polynomial batches. It reconstructed each orbit with the rational lift \(x\mapsto-(x^3+4B)/(3x^2)\). The number of proper-gcd tuples in a partition equals the two local counts summed minus twice the count over the full modulus. All 1,440 fresh partition decisions agreed. All submitted divisors passed exact integer division and all fresh witnesses matched the graded operands. There were no whole-modulus matching tuples or factor-bearing guards in the 480-input cohort. [Per-input section choices and counts](elliptic-hessian-selector-by-input.tsv) · [Full grade](elliptic-hessian-selector-grade.json)

For random initial marks, the partner's native quadratic symbol masks the tag at either prime almost completely. For this sign-reflection-invariant rule, conditional on all four origins at \(p\), the discrepancy from fair folded bits in total variation is exactly \((6\epsilon^2+\epsilon^4)/8\), where \(\epsilon=1/(q-2)\). Repeating the quadratic tag along a unit Hessian orbit only multiplies it by the public Jacobi symbol of \(-3\) per step. The marginal calculation leaves the correlation between the two primes' aggregate success events open, and the measured paired comparison records the actual effect of that correlation. [Masking argument and scope](elliptic-hessian-selector-masking.md)
