# Choosing a section with 256 distinct roots at exactly one prime

Every one of the 28 challenge inputs, 28 historical controls, and 28 fresh size-matched inputs passed a modulus-only certificate for the same geometric distinction. Conditional only on the stated two-distinct-odd-prime input class, the section polynomial has **256 distinct rational abscissas at one prime and zero at the other**. All three searches then completed all 1,024 positions on every large input. Each finished 0/28 in each panel.

| Search through the same section | Ordinary balanced, 160 | CPU seconds for the 160 scans | Hard challenges |
|---|---:|---:|---:|
| Sum of two moving elliptic abscissas | 18 | 4.04 | 0/28 |
| Sum of four moving elliptic abscissas | 19 | 4.08 | 0/28 |
| Sum of four public hash residues | 20 | 4.09 | 0/28 |

Each ordinary search had at most 4,096 positions. Common preparation took 9.61 CPU seconds on these inputs. The polynomial had 512 certified distinct abscissas on 157/160. On the remaining three, a repeated-root check itself gave a proper factor. Including those setup factors once per input gives 20, 19 and 23 total successes, respectively. For example, the four-curve rule alone found 186,910,231 dividing 35,525,722,381,762,777, with cofactor 190,068,367. Its moving indices were (3,8,3,8) and the conjugate target index was 73. Both other search rules missed this input.

## The section and the certificate

Write N=pq. Choose a unit D of Jacobi symbol −1 by successive trial. Use the public prescribed-row construction h=x₀² and k a unit, f(u)=(u−h)²(u−D)+k²u²=u³+au²+bu+c. On E₂ with equation W²=T³+bT²+acT+c² put s²=D and Z=(−hD+khs,kh²s). It lies on E₂ over the quadratic algebra. Conjugation sends s to −s. For unit denominators let x([m]Z)=aₘ+bₘs. On the product of the chosen elliptic curves take the section with equation H(Σx(Pᵢ))=0, where

    H(T) = ∏ₘ ((T−aₘ)²−Dbₘ²).

The product and H are computed with N alone. At one native prime s has two values, and at the other it is a quadratic field generator. Test the units 2bₘ and, for every i<j, the norms of both x([i]Z)−x([j]Z) and x([i]Z)−x([j]conj Z). If all are units, all 2m roots are distinct on the split side. On the inert side each quadratic is irreducible since bₘ is a unit. The statement concerns rational values of T. Whether a chosen elliptic trajectory supplies one is a separate measurement. A nonunit check is retraced to an individual proper divisor when possible.

The two-curve search uses the two elliptic quotient points from the same genus-two point. The four-curve search uses the same first two points and a point on each of two further deterministically generated elliptic models. Indices and caps are specified in the [frozen protocol](bielliptic-conjugate-multisection-protocol.md). An independent PARI group-law replay searched all positions on all 216 factor-known inputs. It verified every reported index, divisor, and absence. The [per-panel grade](bielliptic-conjugate-multisection-grade.json) records the native witness counts. On the challenges the modulus-only replay supplies the root certificate and a complete scan; it requires no grading key.

## What a random additional coordinate buys

Fix the native prime r at which the polynomial has M distinct roots. If one additive coordinate is uniform in the field and independent of the others and of H, the probability of a hit is exactly M/r. Sharing coordinates across a tensor grid preserves the expected count by linearity. If instead one coordinate is the abscissa of an independent uniform finite point on an elliptic curve E over that field, each abscissa has at most two preimages. This gives a probability at most 2M/(#E(Fᵣ)−1). These are comparisons for a random coordinate. The deterministic multiples used in the measurements need a separate incidence argument.

On the 157 squarefree ordinary rows the uniform-coordinate model predicts 14.95 incidences summed over complete grids. The independent grades counted 19 incidences for two curves, 18 for four and 25 for the hashed scalar grid. These counts include all matches, whereas the benchmark table scores each input once. For balanced high inputs with r of order √N, quarter-exponentially many positions and roots still give vanishing hit probability under the random-coordinate hypothesis. A faster section search needs a specific dependence between the generated point and the roots, together with a way to compute it from N.

## Conjugating both moving points

A second experiment compared the abscissas of even multiples of Z with odd multiples of its conjugate, followed by exactly the same pairs after doubling. It obtained 1/160 and 2/160 splits on the ordinary panel. Each method completed 458,752 pairs on each large panel with 0/28 successes. On the 160 ordinary inputs the two searches together with setup took 15.49 CPU seconds. On the hard panel they took 3.86. At the inert prime a point and its conjugate have equal order. Even order precludes an opposite-parity equality there, and when the order is odd the rational trace and quadratic twist give two exact divisibility tests. The [independent PARI reconstruction](bielliptic-conjugate-opposite-independent-grade.md) grades both embeddings, both signs, and the integer-order obstruction.
