# Independent whole-manuscript review

Reviewed all 71 lines and 14829 bytes of `haar-ideal-samples-private-norm-primes-and-odd-order-relations.md`, SHA-256 `c697960c999ef7ab21558e6dd5deb1142e7ab07c580ba4e04434d697fe146812`. The repaired Rankin estimate and signed-subset section render the prime-set cardinality, group product, two-torsion bound, and principal-row formulas correctly.

I checked the raw proposal against the archived reduced-ideal sampler, the indicator-only race, and the class-group generation probability. In the private-prime proof the Rankin exponent is (-Q/(16d)+o(Q)), and two independent proposals share a prime above (Z) with probability (O(1/Z)). Discarding a winner with exponentially small acceptance pays for both uses of conditioning on the winning order. Two distinct signed subset rows up to inversion have a nonzero minor of magnitude one or two. Their joint law therefore costs an index of at most eight. Including the singleton inputs makes the private-prime columns of the recorded nonsingleton relations a signed identity minor, which proves the stated saturation claim.

For the positive reader I checked conditional independence of the two-primary coordinates, the integral saturation and surjection, the (21/64) success bound for three relations, and the order-lowering generator update. The ramified witness yields opposite signs at the two prime divisors. Native-unit representatives exist among the three tested form values because each native prime excludes at most one. The guarantee depends on the odd-key relation procedure keeping the original lifts private. Its cost and success probability remain open.

Whole-file mathematical review passes. I found no remaining correction.
