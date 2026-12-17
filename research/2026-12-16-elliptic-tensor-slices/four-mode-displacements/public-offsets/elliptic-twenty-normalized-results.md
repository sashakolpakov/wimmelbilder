# Twenty normalized Hessian slices on 244 modulus-only inputs

Dividing each moved coordinate by its own starting coordinate increased the verified split count from 67 to 94 on the 160 fresh balanced controls at the same size of the two product lists. Among the 49 inputs where the two decisions differed, 38 favored normalization and 11 favored the raw section (exact two-sided paired sign probability .00014197). At 28 bits per prime these curves have 13 successes versus 3, with no intersection. No tested section split a 32-bit-per-prime input or a modulus on any of the three high-bit panels. The independent ordinary scalar recurrence gave 94/160 and ordinary scalar powers gave 98/160.

| Inputs | Raw Hessian | Normalized Hessian | Independent scalar recurrence | Ordinary powers, then cube |
|---|---:|---:|---:|---:|
| 23-bit primes, 32 inputs | 29 | 32 | 32 | 32 |
| 25-bit primes, 32 inputs | 19 | 28 | 31 | 29 |
| 26-bit primes, 32 inputs | 16 | 21 | 22 | 24 |
| 28-bit primes, 32 inputs | 3 | 13 | 9 | 13 |
| 32-bit primes, 32 inputs | 0 | 0 | 0 | 0 |
| Corrected 28 RSA challenges | 0 | 0 | 0 | 0 |
| 28 historical RSA challenges with grading splits | 0 | 0 | 0 | 0 |
| 28 independently generated high-bit balanced controls | 0 | 0 | 0 | 0 |

The 160 fresh inputs used 4,096 products per half (16,777,216 index pairs). The three high panels used 1,024 products per half (1,048,576 index pairs). No generation guard split any input. On every normalized input exactly the empty word gave a full-modulus cube equality. Consequently the optional cube-root orientation check yielded no additional benchmark divisor. A production-path sanity check on 91 separates the two roots 29 and 1 of the same cube and returns 7 and 13. The test is in the solver's self-test.

**One genuinely high-dimensional numerical collision.** On arity-28-29 the normalized section returned 39,034,970,005,740,979 = 194,702,561 × 200,485,139. Any proper collision on this particular finite section requires at least fourteen moved curves. All 13 successes at 28 bits require at least eight. For each modulus the grader distributes the half-product multiplicities by residue and Hamming weight over the two native prime fields and the full modulus. At each weight the proper count is the sum on both fields less twice the full-modulus count, which tests all 16,777,216 tuples. The full witness, including its two numerical operands, appears in the sealed JSONL. This is a lower bound on support in the written section only.

## Why scalar products reproduce this gain

For a regular marked point on y²=x³+B, write z=−1728x³/B and H(z)=(6912−z)³/(27z²). Then H(z)/z = U³ with U=(6912/z−1)/3=(3x³−4y²)/(3x³). Substitution into H gives the exact next scalar (1+3U−U³)/(3U³). At depth j the normalized coordinate is the cube of the product of the first j scalars. The solver verified this identity on every one of the 11,040 recorded coordinates and checked the original prefix lengths. The formula reproduces all normalized high-dimensional comparisons from the same scalar starts. Independent regular x,y modulo a prime r>3 give uniform y²/x³ in the units since the homomorphism is surjective. Excluding B=0 removes 1, so z is uniform off 0 and 1728 and U uniform off 1 and −1/3. The independent recurrence control samples this last law directly, independently of the curve starts. The per-input comparison shows 13 successes exclusive to each recurrence. The ordinary-powers control gives 11 unique successes for the normalized section and 15 exclusive to ordinary powers. At binary depth the two independent scalar methods coincide exactly.

Here is an elementary incidence bound. In the ideal binary experiment take each starting scalar uniform among nonzero elements of the native prime field. Its cube is uniform on the subgroup of size g=(r−1)/gcd(3,r−1). Every nonempty binary signed choice of lanes gives a uniform subgroup product. Distinct nonempty masks have a two-by-two exponent minor of determinant ±1, by choosing a differing coordinate and a coordinate occupied by the other mask. The fixed half-lane signs multiply columns by units. Thus every two products are independent. For m independently prepared binary lanes, the number Z of nonempty masks yielding the identity has mean λ=(2^m−1)/g and variance at most λ. The elementary second moment bound gives Pr(Z>0)≥λ/(1+λ). Subtract 2m/(r−1) to allow the true independent regular-start law, by the one-lane total-variation distance of 2/(r−1). This is a native incidence bound; an equality on both primes gives the whole modulus.

At the wider 4,096-product budget, condition on the four width-four lanes and take the set T of all their eligible target ratios. The other sixteen binary lanes give the same second moment with λ=(2^16−1)|T|/g and a correction of 32/(r−1). On 319/320 graded native fields the normalized section attained all 256 wide target values. The remaining field attained 255. The independent recurrence's target-count sum was 81,915 out of 81,920 and the powers control attained all 81,920. The size dependence of λ explains why moving more curves at this budget stopped helping as the hidden primes grew. Reaching constant native incidence by this uniform-cube model calls for half lists on the order of the square root of a native prime (the fourth root of a balanced modulus). This benchmark provides no hard-panel gain at the 12-out-of-28 qualifying threshold.

## Verification and time

| Cohort | Raw replay CPU seconds | Normalized CPU seconds | Independent recurrence CPU seconds | Powers CPU seconds |
|---|---:|---:|---:|---:|
| Fresh 160 | 6.808 | 7.504 | 7.367 | 7.401 |
| Hard 28 | 6.596 | 7.142 | 6.546 | same run |
| Historical 28 | 2.425 | 2.600 | 2.399 | same run |
| High fresh 28 | 6.624 | 7.182 | 6.568 | same run |

Times are summed process CPU seconds from the same implementation and include preparation for each reported method. The raw and normalized replay each charge the shared validation/preparation in full. Whole-cube optional checks added at most .002 seconds per cohort. The earlier raw implementation's independently measured CPU times in the same order were 7.980, 17.672, 4.947 and 17.623. The raw replay agreed with the earlier sealed witnesses and guard records on all 244 inputs. The post-run native count grade checked 640 method/input combinations using an independent affine elliptic group implementation on the 160 fresh controls, and reconstructed 706 individual operands. The modulus-only program never loads factor files. The per-input TSV, literal JSONL outputs, support grade, input SHA-256s and comparator sources accompany this note.
