# One fixed odd-order test on twelve fresh semiprimes

This experiment checks two operations separately. First, does a single fixed exponent annihilate the odd-order key of a sampled class? Second, when that relation is present, does its terminal involution give a factor? The prime-twist arm acquired the relation on 36 of 144 draws and recovered a factor on 26, splitting three of the twelve inputs. The control acquired the relation on 24 of 144 draws and recovered a factor on 22, splitting two inputs. The two arms split disjoint inputs. Their paired input counts were three prime-twist only, two control only, zero both and seven neither.

## Inputs and procedure

The [protocol](protocol.txt) was frozen at SHA-256 18895acbe8fcd3aa29e0ab005c91f9e57cbdc61d24d739463f29f5436c63646a before obtaining any metrics. A separate deterministic generator made six fresh balanced 48-bit semiprimes and six fresh balanced 64-bit semiprimes. The scanner read their product integers only. It used no precomputed class order, structure or factor key. Code and all sampled forms are included. [Generator](fixtures.py) · [Public inputs](fixtures.json) · [Scanner](pilot.py) · [All draws and witnesses](data.json).

The prime-twist arm used the smallest prime helper greater than three satisfying the three-residue rule and the negative Jacobi test, then took the fundamental discriminant of the negative product of the helper and the input. The helper search found primes from 5 through 59 on this panel. The control used discriminant \(-8N\). Each arm used 12 canonical reduced forms per input. Its dyadic proposal sampled the leading coefficient with weight proportional to its divisor count and used a uniform integer ticket to select among the admissible roots, discarding excess tickets. This gives an exact uniform class under independent random bits. The run used pinned pseudorandom seeds. The finite implementation factored proposed smaller integers directly. The protocol uses one helper per input in this arm and does not implement the theoretical worst-case two-helper race.

For each form \(g\) of discriminant \(\Delta\), the scanner computed the public key \(h=g^{2^B}\), \(B=2\,\operatorname{bitlength}(|\Delta|)+8\). Its only candidate relation was \(h^E=1\), where \(E\) is the odd part of \(\operatorname{lcm}(1,2,\ldots,1000)\), identical across all 288 draws. When it passed, the scanner squared \(g^E\) to find its terminal involution, then tested the two sides of the ambiguous reduced form against \(N\) by gcd. The three possible reduced-form equalities give sides \(a,c\) when \(b=0\), \(a,4c-a\) when \(|b|=a\), or \(2a-b,2a+b\) when \(a=c\). It kept all subsequent draws after a split. A PARI adapter was corrected before the full run to access the form coefficients through a vector and square by composition. The sampling law, fixtures, exponent and stopping rules were unchanged.

| Input | Bits | Prime helper | Prime twist, relations / splits on 12 draws | Control, relations / splits on 12 draws |
|---:|---:|---:|---:|---:|
| 175674564248723 | 48 | 5 | 12 / 11 | 0 / 0 |
| 209477389952009 | 48 | 59 | 0 / 0 | 0 / 0 |
| 184578607050307 | 48 | 5 | 0 / 0 | 12 / 11 |
| 197135467717351 | 48 | 11 | 0 / 0 | 0 / 0 |
| 259857296668243 | 48 | 5 | 12 / 10 | 0 / 0 |
| 194371673179553 | 48 | 5 | 0 / 0 | 0 / 0 |
| 12221923525298337127 | 64 | 5 | 0 / 0 | 0 / 0 |
| 16811179393341315443 | 64 | 5 | 0 / 0 | 12 / 11 |
| 13237336019365085533 | 64 | 7 | 0 / 0 | 0 / 0 |
| 12976013480875952737 | 64 | 5 | 0 / 0 | 0 / 0 |
| 14545589449231660627 | 64 | 5 | 12 / 5 | 0 / 0 |
| 14309684676357286589 | 64 | 11 | 0 / 0 | 0 / 0 |
| **Total** | | | **36 / 26** | **24 / 22** |

No preprocessing gcd split an input. Among the 36 verified prime-twist relations, three gave the identity and seven gave a synchronized nonidentity involution. Of the 24 verified control relations, two yielded a synchronized involution and 22 gave a factor. A 64-bit prime-twist example was \(14545589449231660627=3730890299\cdot3898691273\). The leading-coefficient sampler required 21,659 raw proposals across both arms.

Within every single field, either all 12 relation tests passed or all 12 failed. The 144 draws in one arm therefore cannot be counted as 144 independent observations of the probability of success of a random field. For independent uniform classes in a fixed field, the population probability that this exponent succeeds is \(1/|G_{\mathrm{odd}}^E|\), by the homomorphism theorem on the odd part. The experiment does not estimate that probability uniformly over inputs or prove an advantage for either arm. It does exercise a concrete relation on fresh inputs, including actual 64-bit factorizations. In the prospective asymptotic algorithm, the cost and probability of acquiring an odd-order relation on each required input remain to be proved. [One-relation theorem](https://github.com/sashakolpakov/wimmelbilder/blob/4ce8aa1ea66c199d18b0d8bf624ba57a4a7ff41e/research/2026-12-12-051607-613134Z-hourly-f22c64c9d8fa/one-public-odd-order-relation-after-an-effective-prime-twist.md).

The independent verifier used ideal lattices and square-and-multiply without PARI powering or composition. It reproduced the keys, terminal chain lengths, identities and native gcds on all 288 draws. An independent prime-power root and CRT calculation also reproduced the seeded form choices and proposal counts. The publisher replayed the final generator and scanner and obtained byte-identical data.
