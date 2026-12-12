# Exhaustive checks for the modular-power posterior

Bound source before enumeration: conditioning-polynomial-observations-at-modular-powers.md, SHA256 7789c2b302e505b61444757aae0da9fe5165297d9c54dd7733bc436b36fec9b2.

1. For each pair of distinct odd primes in {3,5,7,11,13} and exponent in {1,2,3,4,6,12,18,36,120,2^127−1}, enumerate every pair of unit coordinates. Count initial double selections and later ladder separation, including cases where both prime groups are in the kernel. Compare double selection with the product formula and require separation probability at least half the larger local inclusion rate.
2. Independently for primes 3,5,7, arities 2,3 and exponents 1,2,3,6,2^127−1, enumerate all labeled parent units and all monic polynomials. For each possible prescribed sign word compare its integer weighted count, separately at each number of occupied addresses, with the partition sum using the falling factorial of the power-image size. The direct side looks up individual evaluations and their physical output likelihood. Generate the set of labeled partitions on the prediction side independently of the parent loop.
3. Verify the uniform kernel generation formula by exact multiplicity counts at primes 3,5,7,11,13 for every exponent in stage 1. Replays shall fail on a mismatch. These are finite regression checks and do not measure large-input runtime.
