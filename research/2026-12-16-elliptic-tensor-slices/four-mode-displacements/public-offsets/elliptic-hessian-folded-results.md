# Two elliptic product sections in one folded scan

One folded ratio scan split **269 of 480** independently generated balanced controls in **17.63 CPU seconds**. One constituent section split 203 in 18.67 CPU seconds. Running the second on every miss found the same 269 in 30.60 CPU seconds. None of these comparisons split a corrected RSA challenge, a historical RSA control or a newly generated challenge-sized control.

| Prime bits (96 new inputs each) | Section 02 versus 13 | Section 03 versus 12 | One folded scan |
|---|---:|---:|---:|
| 23 | 79 | 81 | 90 |
| 25 | 56 | 63 | 78 |
| 26 | 49 | 44 | 71 |
| 28 | 18 | 14 | 29 |
| 32 | 1 | 0 | 1 |
| Total | 203 | 202 | 269 |

Set \(u=z_0/z_1,\;v=z_2/z_3,\;F(t)=t+t^{-1}\). For unit slice coordinates,
\[
F(u)-F(v)=\frac{(u-v)(uv-1)}{uv}.
\]
Consequently one folded comparison bank covers both \(z_0z_3=z_1z_2\) and \(z_0z_2=z_1z_3\). Batch inversion gives the individual inverse lanes and the two Cartesian lists of folded ratios. A nontrivial folded gcd is resolved by gcds of the original two product differences. Each reported factor comes with the orientation, both integer operands and all four original slice indices. The separate canonical section 01 versus 23 yielded 213 splits; all three sections together yielded 307. [Initial inputs and selector experiment](elliptic-hessian-selector-results.md)

If an integer folded value is exactly equal across the two lists, retain up to two distinct global inversion classes \(\{u,u^{-1}\}\) on each side and check both raw orientations. Distinct classes across a pair with identical folded values must reveal a proper gcd because the product is zero at the full modulus and neither individual branch is globally zero. If just one class is shared, both branches still need testing: \(u=v\) globally can coincide with \(u^2-1\) being a proper nonunit. Inverting a representative merely exchanges branches. The ordinary derivative correction at a shared simple root then handles comparisons to every other folded value. Six repeated-control runs found a factor in a whole folded cell. Tests on 602 small instances included crossed CRT orientations and a shared global ratio whose square reveals a divisor.

| Fresh 480, width 64 | Splits | Total CPU s | Inputs completed at 17.629014 CPU s | Divisors credited |
|---|---:|---:|---:|---:|
| One folded scan | 269 | 17.629 | 480 | 269 |
| First orientation | 203 | 18.670 | 454 | 194 |
| First, then second on a miss | 269 | 30.604 | 286 | 158 |
| Both explicit, on every input | 269 | 37.143 | 231 | 130 |

All three implementations were timed in the same process on the same held input, in hash-selected order. Every policy pays the common preparation cost once. The shared budget is the smallest complete aggregate bill for the folded, single, and first-then-second-on-miss policies. The last columns replay the original frozen input order and count only completed inputs. CPU results depend on this implementation and hardware; agreement of the folded and two-explicit Boolean decisions is exact. The 1,240 explicit outcomes matched their sealed witnesses from the previous study, all 620 folded results agreed with the explicit union, and all 480 new decisions matched independent finite-field counts.

The folded union split 21 of the 56 earlier generated controls. The corrected, historical and size-matched large panels each gave 0/28 at width 32. On the corrected challenges one folded search consumed 5.82 CPU seconds, one explicit 5.15, and both explicit 10.17. On the size-matched controls the same bills were 5.78, 5.11 and 10.05 seconds. The target of 12 hard splits remains unmet. [Per-input arithmetic](elliptic-hessian-folded-by-input.tsv) · [Full grade](elliptic-hessian-folded-grade.json)
