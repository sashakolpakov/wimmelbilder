# Two marked elliptic curves under the Hessian map

The depth-2048 search found a proper divisor on 21 of 56 fresh balanced controls, up from 12 at depth 64. All 21 had primes of at most 26 bits. On the 28 corrected RSA challenges both searches found zero factors. The deeper search also returned a factor of M67 from a single orbit. Both RSA-100 and RSA-250 were negative under the same protocol.

| Cohort | Inputs | Any factor, depth 64 | Any factor, depth 2048 | Distinct inputs with a cross-orbit factor, depth 2048 |
|---|---:|---:|---:|---:|
| Corrected RSA challenges | 28 | 0 | 0 | 0 |
| RSA-100 and RSA-250 | 2 | 0 | 0 | 0 |
| Fresh balanced, 12 bits per prime | 8 | 8 | 8 | 7 |
| Fresh balanced, 18 bits per prime | 8 | 4 | 8 | 5 |
| Fresh balanced, 26 bits per prime | 8 | 0 | 5 | 1 |
| Fresh balanced, 40, 64, 128 or 256 bits per prime | 32 | 0 | 0 | 0 |
| Small historical curve controls | 36 | 36 | 36 | See per-input TSV |
| M67, M71, M103, M109 | 4 | 1 | 2 | 0 |

An input counts once per entry even if several divisors or several scalar preparations succeeded. “Any factor” includes curve guards and returns of an individual orbit to a previously seen value. The 56 fresh controls and the named inputs were generated or published before this search. The four Mersenne examples were selected retrospectively from earlier work. The count on fresh controls with primes of at least 40 bits was 0/32.

## What the paired sections measure

For each modulus, SHAKE-256 deterministically supplies two independent-seed coordinate pairs. For a pair (x,y), set (B=y^2-x^3), (E_B:y^2=x^3+B), and start at (P=(x,y)). The two seeds and all four scalar preparations were frozen before either test. After multiplying each point by the same written scalar, use the marked-point invariant (z(P)=-1728x(P)^3/B). The curve's own elliptic j-invariant is zero. The new section on the product of the two marked curves is the diagonal determinant (U_iV'_j-U'_jV_i) for projective coordinates (z_i=(U_i:V_i)). The benchmark inspects it at every regular pair of coordinates generated through the depth cap.

Over a good residue field of characteristic greater than 3 the cubic root of unity action is (omega(x,y)=(omega x,y)). Direct addition gives (x((1-omega)P)=-omega^2(x^3+4B)/(3x^2)), hence (z((1-omega)P)=H(z(P))) with (H(z)=(6912-z)^3/(27z^2)). In particular ((1-omega)^2=-3omega), so two iterations are tripling on this quotient. For two good marked points their (z)'s agree exactly when their pointed curves are isomorphic over the algebraic closure. Indeed choose a sixth root (u) of (B'/B); equality of the invariants permits the choice (x'=u^2x), and the equation then gives (y'=pm u^3y). The invariant packages the six allowed unit changes. The same local agreement at one prime and disagreement at another gives a proper gcd. For background on the classical map see [Mula, Pintore and Taufer, The Hessian of elliptic curves](https://arxiv.org/abs/2407.17042).

## Two passes and their arithmetic cost

1. At scalars (1,N^2-1,L,L(N^2-1)), (L=\operatorname{lcm}(1,\ldots,256)), compute the two public Kummer point multiples. Test for nonunits at initialization, each primary ladder denominator and the two orbit denominators. At depth 64 compare every regular cross pair and every distinct pair on each individual orbit. This gave 473,200 regular cross comparisons across the 28 challenges, taking 12.53 CPU seconds and 101.13 summed wall seconds across their four arms.
2. Keep seeds and scalars. Increasing the depth to 2048 gives 2,049 sites on each regular arm. Along a fixed difference diagonal a local equality persists under every simultaneous application of (H). Each boundary unit certifies its whole diagonal. Otherwise binary search the first nonunit and first full equality on the diagonal. The segment between them has a proper gcd at every position. Unit boundary tests are batched in products of at most 256, and regular projective denominators are batch-inverted. At a nonunit orbit denominator the solver records the guard and ends the regular prefix. On the hard inputs every prefix reached its cap.

On those 28 inputs the deep pass certified 470,220,912 regular cross cells and 469,991,424 single-orbit cells. These are implied cells. The cross comparison used 458,864 boundary differences and 1,904 batch gcds; all were units. It took 17.75 CPU seconds, 108.48 summed wall seconds, including regenerating both orbit lists, scanning all guards and reproducing the short checks. Sharing the machine affected wall time. This computational improvement concerns the price of searching these sections. A bound on the chance of obtaining a mixed local equality on large unstructured inputs remains open. The hard-panel 40% threshold is 12 verified splits.

## Positive controls and matched comparison

* **Same-scalar cross-only example.** On fresh input 018-03, (N=59,399,954,791), (m=N^2-1), the values at ((419,0)) were 14,654,034,325 and 52,665,879,402. Their difference with (N) has gcd **259,823** and quotient **228,617**. Neither point yielded a proper guard or self-return through depth 2048 at that preparation. The smooth scalar did yield a self-return on this input. On all 56 controls this was the only input/preparation where a cross factor survived both matched comparisons.
* On fresh input 026-08, (N=2,022,470,225,686,243), the smooth preparation and cells ((1918,0)) gave the factor 46,291,871 and quotient 43,689,533. The same scalar also split this input by a self-return.
* For M67, (2^{67}-1=193,707,721\cdot761,838,257,287). The smooth scalar gave a self-return at indices 0 and 268 of the first orbit. Its two numerical values were 56,569,731,789,368,071,301 and 47,454,477,073,770,851,180. M71 contributed a factor through both a pre-existing smooth guard and a deep self-return. No cross-orbit factor occurred on the four named Mersenne inputs.

The factor-free solver saved the 126 depth-64 and depth-2048 results before the native-field grading pass. The compressed procedure reproduced the cell counts, proper-gcd counts and full-equality counts of every depth-64 brute-force computation on all 126 inputs and all four scalar preparations. After solving, an independent affine point-group reconstruction tested 648 recorded nontrivial cross/self witnesses, with 2,600 separate native-value comparisons. Each reported divisor was also checked by exact division. The grader used 1.46 CPU seconds.

Each protocol, solver, sealed result file and the per-input measurements share the prefix `elliptic-hessian-` in this directory. `elliptic-hessian-orbit-by-input.tsv` separates guards, cross-orbit hits and self-returns at each scalar and depth. `elliptic-hessian-orbit-grade.json` contains counts, timings, comparisons and within-arm gains.
