# Exact finite protocol for positive multiples and native operands

Alexander Kolpakov — Thanksgiving 2026

Freeze before implementation and execution. Directly enumerate the complete physical factor pairs in each named finite box. Separately compute every oriented proposal, the number of compatible orientations from divisors of the cofactor w/n, and the exact one-attempt rational mass contributed to each modulus. Check equality for the fixed rectangle and the endpoint-weighted short-list proposal, including empty intervals, singleton squares, nonsquares with both orientations, and uniform unordered eligible witnesses given the modulus. Use the fixed-width logic at all finite sizes for the rectangular law. The short-list algorithm will explicitly discard all squares in any small fixture where a step may exceed twice the square root of its start, so that empty-support diagnosis is independent of asymptotic thresholds. Compare enumeration with the sharper one-square-among-two version wherever the adjacent-step guard holds.

Fixtures use t in {128,257,513}, h=floor(t²/80), W=t²−h, B in {max(1,h//4),h}; n in {1,3,5,9,15,35,77,t|1}; moduli/residues (M,c)=(1,0),(4,1),(4,3),(5,1),(7,3). Skip incompatible n and unit classes immediately. Report population, multiplicity, hidden square exclusions and classified empty cases.

Additionally, use all 28 two-prime products with repetitions formed from the first seven primes exceeding 100000. For t=floor(n/2), W=floor(99t²/100), B=floor(t²/200), choose d≤floor(255t/256) largest with p|d and d=1 mod4, and e the corresponding q-multiple congruent 3 mod4. Check the full physical inequalities, primality by trial division, nonsquare parity, empty native-operand interval, and proper gcd of both witnesses with n. These injected witnesses are proof controls and are not factoring inputs supplied to the sampler.

Print deterministic JSON. Finite tests check the support and rational absolute laws; the asymptotic short-interval sampling, lattice and expected-time results are cited or proved.
