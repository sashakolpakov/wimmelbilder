# Independent whole-file review

Reviewer: arithmetic_support_structure, 12 December 2026.

**PASS.** Whole-read source `native-frobenius-curves-from-binary-elliptic-addition.md`, 15,696 bytes, SHA-256 `6366566f38d3e815c38e748bdbc5e15538b41e76b9818ef6130064f0cdab8745`. No substantive correction is required. This receipt and the two previously authorized evidence inventories are public-clear for the coordinated archive checkpoint.

The binary slope circuit and its three rational identities specialize at every native characteristic greater than three. The pole argument excludes descent of the third coordinate through multiplication by the characteristic, so the image field is precisely the relative Frobenius subfield. Precomposition with the remaining multiplier preserves that image even when the native prime divides the cofactor. The native invariant receiver and its norm/gcd separation require only reduction modulo native primes; repeated powers cause no additional promise.

The identity chart has the plus sign `b+y/x`. Its divided-derivative expression is `y phi_n'/(n phi_n)`. The piecewise extension law handles opposite points and doubling nonzero two-torsion. Over a composite ring, an encountered nonzero nonunit supplies a proper gcd; a value divisible by every native prime but nonzero modulo the full modulus still does so. Thus the pointwise statement is an actual test on supplied base-ring points, with the stated possibility of obtaining a factor before completing the test.

The coefficientwise divisions by odd n are valid also for repeated prime factors. Cassels's congruence for the derivative of psi_n squared, primitivity of psi_n at every odd prime, and the integral ordinate identity imply divisibility by n of both psi_n' and phi_n'. Computing before division modulo n squared retains the quotient modulo n and makes it independent of the chosen coefficient/input lifts. This does not assert any extra vanishing of the divided quotient at supersingular sites.

The final coordinate bound `ceil(r/4) <= d <= (r-1)/2` passes in both ordinary and supersingular cases. An invariant derivation preserves the projected coefficient field. Its derivative of the third coordinate belongs to that field; in the supersingular case the addition formula and zero differential of Verschiebung make it constant. After a target fractional-linear change and choosing the pole as group origin, a degree-two function satisfies a smooth cubic equation with its invariant derivative. Clearing the fourth denominator power gives degree at most 4d in the third coordinate. A relation of degree below r would give a nonconstant rational map from a projective line to a genus-one curve, also impossible in the inseparable case. The upper bound follows from the displayed r+1-element dependence. These are numerical representation-degree bounds, not general arithmetic-circuit or running-time lower bounds.

The two supplied-torsion examples match the finite outputs. The weighted Fermat qualification is correctly charged: if p divides an order over F_q, the Hasse bound gives |kp-q| <= 2 sqrt(q)+1, so kp+q-2 sqrt(kn) < 7 for q>3. A constant candidate interval for each k costs O((1+q/p) poly(log n)). For curves descending to F_q the F_q-squared extension order factors into the curve and twist orders, giving the same qualification. The examples do not acquire the required torsion from arbitrary bare inputs.

## Fresh exact replays

Each command was rerun with Python 3, `-B`, from its evidence directory, and its complete stdout compared byte for byte with the named frozen JSON. All comparisons passed.

| Directory under /tmp | Script | Output | SHA-256 |
| --- | --- | --- | --- |
| 20261212-division-derivative-audit | check.py | results.json | f1f99614f98d086fc1a4938a46e733a2819f50d3fac8a408106cb877e5c6e494 |
| 20261212-division-derivative-audit | chart_check.py | chart-results.json | 989938c61085ff9ca2b48b63d2da4e15b73726139d1dd4fddf354a32f235d7fa |
| 20261212-hasse-log-derivative-audit | check.py | results.json | 4cc35476a3c595809457bb60dc8b30abc4853d07a64fb2032cc8c558b4c9ec1c |
| 20261212-elliptic-differential-offset | check.py | results.json | 65ff1beb5505b19328aab775a828713cb1a81fbfb72217a8f8f5f796b175ff7e |
| 20261212-elliptic-differential-offset | quadratic_check.py | quadratic-results.json | 12b9bbaf61f315ec7ded7c3843a5d8fbe662415b5a5317e8f159b92cc64fbd70 |

The division suite includes 60 symbolic/dual comparisons, 10,896 lift checks, 1,860 composite/native comparisons and 222 separate prime-power-index evaluations. The chart suite includes 18,094 associativity triples, 1,674 affine grades and 118 genuine infinity outputs. The Hasse suite grades 24 native reductions and 126 bounded-jet coefficients across 13 inputs. Their historical protocols and scope remain unchanged. Known factors occur in grading and in the explicitly planted fixture construction, not as hidden inputs to the public extraction routine. These finite controls do not establish an arbitrary-input factor supplier or a native Hasse evaluator.

The preexisting public manifest hashes are `f75daf57f913c79b2f5aff43172f33b0a5a497f736ce0959e16c0fe518d33b15` for `20261212-division-derivative-audit/manifest.json` and `acb8abdd93ae6e9d5d79e5079b05f099489bb3434225df9b3c9a132381d631c2` for `20261212-hasse-log-derivative-audit/manifest.json`. This receipt is an additional standalone review file, not a silent revision to either frozen inventory.
