# Signed square dependencies on a fixed sample of shared prime rows

Alexander Kolpakov — Thanksgiving 2026

Across 28 lower prime triples at three specified moduli, 351 extensions gave 702 primitive conic points. A coordinate exposed a proper divisor at 76 of those points. A separate test of signed square-product relations used all 625 points with three unit coordinates. Their signed rational squareclasses were linearly independent within each modulus.

## Input and protocol

The input was the entire earlier exhaustive census. Its 28 eligible rectangles supplied 28 distinct lower rows. All lower rows entered the extension study, irrespective of their previous gcd results. This was a follow-up using fixed seeds, with a protocol frozen before the extensions were run. The new counts describe those seeds and the stated search window. [Earlier exhaustive census](https://github.com/sashakolpakov/wimmelbilder/blob/494925d6c4a674fb2208e5ecd6433a2a48f85a2f/research/2026-12-12-034420-885038Z-hourly-33b9f171fe9f/finite-ordinary-conic-tests-on-six-prime-rectangles.md) · [Frozen protocol](protocol.txt) · [Exact input](source_census.json)

For each lower triple and every integer \(4\le k\le8192\), add \(144Nk^2\) to each of its three primes. The extension search used no original \(T=131072N\) height ceiling. Of the 351 prime upper rows, 350 extended beyond that ceiling, and the largest displacement allowed by the protocol was \(73728T\). Test all three entries for primality and check their congruences and common quadratic character. For every accepted triple, use PARI to solve both outer conics with the upper prime first. For lower prime \(P\), upper prime \(P'\) and row character \(\kappa\), the equation is \(P'x^2-Py^2=\kappa z^2\). Divide common content, verify the equation, and take the gcd of each coordinate with \(N\). The code retains failed extensions and every point returned. No solver errors occurred. [Main verifier](shared_row_dependencies.py) · [Complete output](shared_row_results.json)

| Modulus | Lower rows | Extension trials | Prime extensions | Points | Proper-gcd points | Extensions with a proper gcd | All-unit points | Pooled squareclass rank |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 4,087 | 14 | 114,646 | 183 | 366 | 39 | 37 | 326 | 326 |
| 21,353 | 5 | 40,945 | 45 | 90 | 7 | 7 | 83 | 83 |
| 3,127 | 9 | 73,701 | 123 | 246 | 30 | 29 | 216 | 216 |
| **Total** | **28** | **229,292** | **351** | **702** | **76** | **73** | **625** | |

One further point at \(N=4087\) had a coordinate divisible by the full modulus and no proper gcd. This accounts for the difference between 702 and the sum of 625 and 76. Some extensions exposed a divisor at both endpoints, so the point and extension counts differ.

## Joint square-product test

For each all-unit point form \(D=\kappa P(x-y)(x+y)\), which satisfies \(D\equiv z^2\pmod N\). A binary relation among its signed rational squareclasses would give a positive integer square \(\prod D=R^2\). The product of the corresponding \(z\)'s would furnish the second root for comparison with \(R\). The sign is one coordinate of the binary matrix. Shared primes supply repeated factors, and the ranks in the last column test whether all remaining factors also cancel.

The main verifier used exact factorization. A second verifier recovered the same dependency spaces using pairwise coprime integer bases and exact square recognition. Each of the 56 fixed-lower-prime groups and each of the three pooled modulus groups had nullity zero. The second verifier also returned the factors 7 and 11 on a constructed signed relation at \(N=77\). Both frozen outputs reproduced byte for byte from the fixed inputs. The experiment measures the two outer, high-first points per extension. The crossed conics and other rational points on the same conics remain outside this sample. [Factorization-free verifier](gcd_free_replay.py) · [Verifier output](gcd_free_replay.json) · [Independent replay receipt](independent-replay-receipt.json)
