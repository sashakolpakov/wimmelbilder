# Comparing four to twenty elliptic curves at equal search width

The five selected product sections each received 4,096 products per side on ordinary balanced inputs and 1,024 per side on the three high-bit panels. The arity determines how many positions each curve contributes. Four-curve searches on the small cohorts use 64 positions on each curve. With twenty curves the first two on each side supply four positions and the remaining eight supply two. Every one of the 724 inputs was evaluated at all five arities. The blind scans verified 1,360 section witnesses on the small cohorts by replaying the elliptic group law at both prime factors. The corresponding high-bit score was 0/28 on each panel. [Frozen protocol](elliptic-higher-arity-protocol.md) · [Independent grading and timings](elliptic-higher-arity-grade.json)

| Curves | Previously generated balanced, 480 | Disjoint balanced holdout, 160 | Historical RSA, 28 | New challenge-sized balanced, 28 | Hard RSA challenges, 28 |
|---:|---:|---:|---:|---:|---:|
| 4 | 213 | 69 | 0 | 0 | 0 |
| 6 | 205 | 72 | 0 | 0 | 0 |
| 8 | 194 | 69 | 0 | 0 | 0 |
| 12 | 202 | 73 | 0 | 0 | 0 |
| 20 | 196 | 67 | 0 | 0 | 0 |
| All five scans | 339 | 113 | 0 | 0 | 0 |

Twenty curves found seventeen inputs in the 480 and two in the holdout that the four smaller arities all missed. For example, on the disjoint holdout the two products 44,174,844,689,422,075 and 11,034,067,811,530,132 have difference with gcd 240,264,803 against \(N=51,370,448,342,111,693=240,264,803\cdot213,807,631\). The native prime sizes across these two cohorts were 23, 25, 26, 28 or 32 bits. The 28 new high-bit controls were independently generated to match the challenge bit lengths exactly. There were no proper arithmetic guards on any panel.

## Comparing the five scans with five fresh four-curve starts

Both portfolios used the same twenty modulus-derived starting points. One spent its five searches on increasing arities. The other took the twenty points in five disjoint consecutive groups of four, with the same product count per search. On the holdout they split 113 and 112 of the 160 integers, respectively. Both split 103, the varying arities alone split ten and the four-curve restarts alone split nine. The respective total CPU times were 33.86 and 30.60 seconds. On the hard panel both split zero, in 44.94 and 25.78 CPU seconds. Each total includes point generation. This comparison tests whether additional distinct wins from larger sections translate to an advantage over repeated use of the original construction. [Matched restarts and native witness verification](elliptic-higher-arity-restarts-grade.json)

For the twenty-curve hard benchmark each lane has just two possible positions. With independent uniform regular beginnings, the chance of hitting a fixed native prime \(r\) is at most \((2^{20}+2)/(r-2)\). More generally the binary search on \(m\) independent axes has probability asymptotic to \(2^m/r\) when \(m\) grows and \(2^m=o(r)\). The proof compares pairs of different section tests on the same origins and allows complementary words. This constrains the incidence achievable by adding independent two-position axes to this section. It leaves open a different geometry or a modulus-dependent correlation of the starting points. [Incidence bounds and finite verification](elliptic-higher-arity-incidence.md)
