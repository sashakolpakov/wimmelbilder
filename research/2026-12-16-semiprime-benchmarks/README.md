# Semiprime factoring benchmarks, 16 December 2026

**The modulus-only searches reported here returned zero proper divisors on the 28 corrected RSA Challenge inputs.** The target was at least 12 distinct challenge inputs. A split counts once per method and input when a returned integer \(d\) satisfies \(1<d<N\) and exact division gives remainder zero. The [per-input table](input-results.tsv) records the complete integers, official names, caps, match counts, divisors, and CPU measurements for both class-form searches. The two 309-digit inputs and two 617-digit inputs are distinct. Each hard-input decimal was checked against the [pinned public RSA list](https://github.com/Hermann-SW/RSA_numbers_factored/blob/3922792b880e4b31cf9132bd991733784da53cea/python/RSA_numbers_factored.py). Solved RSA names were matched using the entire integer. The historical factors used for that name check stayed outside the solver inputs.

All 25 digit-named inputs matched the [RSA challenge administrator’s October 1997 decimal list and checksums](https://www.ontko.com/pub/rayo/primes/rsa_fact.html). The three bit-named inputs matched the [archived RSA Laboratories list](https://web.archive.org/web/20060616060143/http://www.rsasecurity.com/rsalabs/node.asp?id=2093). On 16 December 2026 a separate lookup of all 28 integers returned FactorDB status C and the input as its only factor entry. [RSA-280 record](https://factordb.com/index.php?id=1100000000104374164) · [RSA-2048 record](https://factordb.com/index.php?id=1100000000094940043)

| Modulus-only method | Corrected challenge inputs | Previously solved RSA | Fresh balanced controls | Structured norm-30 controls |
|---|---:|---:|---:|---:|
| Signed words in 18 prime-ideal classes | 0/28 | 0/28 | 3/16 | 3/3 |
| Three prime-ideal classes, signed exponent box | 0/28 | 0/28 | 2/16 | 3/3 |
| Direct norm reconstruction, base 30 | — | — | — | 3/3 |

A dash denotes a cohort outside the scheduled run. The zero challenge result concerns these finite budgets. Each historical RSA control was treated as a modulus-only input by the two class-form solvers.

## Class computations

Both searches use the odd part \(E\) of \(\mathrm{lcm}(1,\dots,4096)\). At discriminant \(D=-kN\), each split prime ideal gives a reduced class \(F\) and a residual class \(F^{E2^J}\), with \(J\) the bit length of \(|D|\).

- The 18-class search takes \(k=1\) when admissible, otherwise the first qualifying prime from the public ordered list in [the runner](receipts/class-prime-form-ternary.py). It uses the first 18 split primes through 1,000 and tests signed exponents in \(\{-1,0,1\}^{18}\), omitting the zero vector. Two nine-generator tables count every matching word by support, totaling 387,420,488 candidate words per input and 10,847,773,664 per 28-input cohort. At most 64 stored examples per input enter extraction. The hard and solved inputs produced zero nonzero matches in 135.831 and 58.821 CPU seconds, respectively. The fresh positive inputs had 39, 39 and 79 bits. The four minimal-support words on the 79-bit input returned numerical square roots; larger retained words produced proper factors. A post-run audit of all 364 matches found 180 direct splits, 184 root outputs and 12 factor-bearing dependencies among the roots. Both support-seven words split the modulus, which makes seven the smallest successful support. [Full post-run extraction](receipts/class-prime-form-ternary-complete-79-extracted.json) [Extraction receipt](receipts/class-prime-form-ternary-fresh-extracted.json)
- The three-class search chooses \(k=1\), or the first eligible prime through 10,000 with Jacobi symbol \(-1\), so the discriminant splits at 2, 3 and 5. It compares \(Z_2^aZ_3^b=Z_5^r\) at \(|a|,|b|\le32,\ 0\le r\le4096\). Its 17,309,824 nonzero vectors per input gave no matches on the 28 challenges in 25.543 CPU seconds. Each structured input gave exactly 32 multiples of one signed vector and a verified divisor. All nine individual untwisted residual classes on those three inputs cleared the order bound 1,048,576. [Class box](receipts/class-prime-form-box.gp) · [Individual residuals](receipts/class-three-prime-norm-individual.json)
- The three planted moduli have 1,032, 2,077 and 4,128 bits and \(4\cdot30^e=pu^2+qv^2\). Across the 563 odd prime exponents through 4,096, the independent integer solver examined all eight square-root orbits per eligible exponent for \(X^2+NY^2=4\cdot30^{2e}\). It recovered one bounded fraction on each input and verified a proper factor at \(e=131,257,479\), taking 7.100 CPU seconds in total. The structured inputs were accepted by primality under the frozen generation protocol. Only their labels and public moduli went to the solvers. All six prime factors have verified ECPP certificates. [Public inputs](receipts/class-three-prime-norm-public.json) · [Direct solver receipt](receipts/class-three-prime-norm-cornacchia.json) · [Grading witnesses](grading/structured-witnesses.json)

The geometric wheel comparison on the corrected 28 gave 28 unit gcds. The tested local-order threshold was 8,053,002,240 on every input and 257,697,792,000 in the expanded runs for RSA-280 and RSA-2048. The stage-one scalar was \(3^{(N-1)S}\), with \(S=30^{\operatorname{bitlength}(N)}\,\mathrm{lcm}(1,\ldots,B_1)\). The files give per-modulus parameters and the exact products modulo each input. [Interior products](receipts/user-rsa-geometric-interior-panel.jsonl) · [RSA-280](receipts/user-rsa-geometric-expanded-0.jsonl) · [RSA-2048](receipts/user-rsa-geometric-expanded-27.jsonl)

## Reproduced historical factorizations

The [historical split table](historical-splits.json) contains exact inputs, factors, companion integers, algorithms and times. RSA-100 was factored by the general-purpose self-initializing quadratic sieve in 3,331.13 wall seconds on the recorded run. The factors were 37975227936943673922808872755445627854565536638199 and 40094690950920881030683735292761468389214899724061. The same [pinned SIQS implementation](https://github.com/danaj/msiqs/tree/ea71cbe75b5c9dd2b8a3677baa7e575f0a14ca29) split the 276-bit Cunningham cofactor \(\Phi_{49}(95)\) in 428.376 wall seconds. PARI independently factored Fermat 7 and Fermat 8 from their moduli. The geometric wheel also split Fermat 8 (a training case) and Fibonacci 293 and 353. Wall and CPU times are identified separately in the table. [RSA-100 solver log](receipts/rsa100-siqs-run.log) · [Fermat and Cunningham primality proofs](receipts/historical-modulus-prime-proofs.json)

## Elliptic curves and conditional measurements

The [elliptic and tensor tables](elliptic/README.md) distinguish proper divisors at a setup guard, Euclidean pivot, or final tensor calculation, along with the matched one-curve comparator. The opposite-symbol two-curve trace returned 0/28 hard and 0/64 ordinary inputs (60 eligible). A related trace returned 107 on 14,659 with individual guards clear. An actual coupled Kummer resultant returned 229 on 24,503. The rational squared-doubling quotient gave 44/64 on its separate ordinary cohort and 0/28 hard. The matched shifted single-generator comparator gave 47/64 and 0/28.

In a separate [conditional RSA-250 decoder test](grading/conditional-rsa250.json), known factors generated the indexed third-window decisions. Both native panels recovered the numerical divisor after eight candidate checks; the matched public-unit substitute also reached eight candidates and returned zero divisors. These observations were provided by a factor-aware supplier. They contribute no modulus-only challenge splits.

## Recheck

Run the following commands from this directory. The first two require Python 3 only. The optional replay of the signed-word search also requires PARI/GP.

```sh
python3 verify.py
python3 receipts/historical-modulus-only-runs.py verify receipts/historical-modulus-prime-proofs.json
python3 receipts/class-prime-form-ternary.py receipts/class-inputs.json /tmp/ternary-hard.json hard
```

The [receipt manifest](SHA256SUMS) covers published data, protocols and code. The elliptic source data are archived under [their input directory](elliptic/source-data/). Recompute the five tables with the included renderer using that directory as its first argument and an empty output directory as its second. Grading witnesses and published factors are identified separately from modulus-only solver outputs.
