# Same-parity agreement on a pair of elliptic curves

On 160 ordinary generated semiprimes, comparing the rational point stream with the correctly rescaled twist stream split 74 inputs. Omitting the rescaling on the same two numerical tables split 63. The splits comprised 51 shared inputs, 23 specific to the rescaled test, and 12 specific to the unscaled test. On the 28 hard challenges, the 28 historical controls and the 28 newly generated balanced products of hard-challenge size, both comparisons returned zero factors at both starts. The hard challenge qualification remains 12 verified splits.

| Cohort | Inputs | Registered from 1 | Registered from N | Either | Unscaled from 1 | Unscaled from N | Either | Total search CPU seconds |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Generated holdout, 23–32-bit primes | 160 | 52 | 60 | 74 | 41 | 42 | 63 | 15.32 |
| Historical known splits | 28 | 0 | 0 | 0 | 0 | 0 | 0 | 2.85 |
| Hard challenges | 28 | 0 | 0 | 0 | 0 | 0 | 0 | 9.14 |
| Size-matched random balanced | 28 | 0 | 0 | 0 | 0 | 0 | 0 | 9.17 |

Each large panel had 3,670,016 candidate pairs per comparison pooled over both starts. The small panel had 1,339,680,769 per comparison. The search used modulus-only abscissas with an explicit unit-ordinate check. Two ladder guards and two ordinate guards occurred on the small panel; the table counts only proper gcds of the reported pairs. All small-panel returned registered pairs had distinct multipliers. By factor size the registered either-start results were 32, 21, 16, 5, 0 on five cohorts of 32 ordered by 23-, 25-, 26-, 28- and 32-bit primes; the corresponding unscaled figures were 32, 15, 13, 3, 0. The finite difference shrinks away at the largest tested small size. Equal-case success at the 40% threshold on the pooled small panel carries no weight towards qualification on the hard panel.

Independent affine arithmetic over both graded prime fields checked all 320 complete small searches. The short registered search had 220 regular local index pairs and the modulus-scale search 177. All 397 occurred at the prime where D was a square. The unscaled control had 61 pairs at the square prime and 69 at the other. The same 160 moduli at both starts shared their curves and point origins. Counts per pair and counts per independently generated modulus answer different questions.

For example, N=50613790470938579 gives 189395431 × 267238709. At u=N+1044 and v=N+1175, the reported regular values were 46888827226294769 and 23812653252315760. Their difference shares the factor 189395431 with N. Both elliptic multipliers were found without supplying a factor. The equivalent direct twist calculation uses those same points and produces the same gcd.

The registered construction concentrates every regular match at one native prime. A match at that prime still requires the two point orbits to meet inside the search rectangle. These experiments provide a checked way to select the native sign and locate true finite matches; none located a factor at historical RSA scale. [Frozen setup and search](bielliptic-eigen-cross-protocol.md) · [Per-input independent grading](bielliptic-eigen-cross-grade.json)
