# Frozen finite checks for stripped operand intervals

Alexander Kolpakov — Thanksgiving 2026

This protocol precedes implementation and execution of the author checks. Use integer square roots and exact division throughout. The executable checks interval arithmetic and divisor correspondence. It can scan short integer blocks instead of calling LLL and supplies no timings for the asymptotic listing theorem.

1. On all odd nonsquare w from 3 through 399, use every positive B dividing w, including 1 and w. Compute the jump list up to floor(sqrt(2w−1)) by the clipped, dyadically blocked divisor prescription. Query all integer cutoffs from 0 through that endpoint. Independently compute the original mean by grouping signed indices by their square mod w and summing squared signed multiplicities. Count how many cases have B sharing a prime with w/B and how many cutoffs are jumps.
2. Use (B,r)=(3^251,77), (3^250,3·77), (5^173,3·7·11) and (3^251,1). Compare jump lists against enumerating every full divisor from the fixture factorization; also compare means at entries, their predecessors, and the extreme cutoffs. Report integer bit-lengths.
3. For native residuals 15,35,63,77,99,225,323 and each pair from 1009,1013,1031,1061, compare auxiliary-interval ranks with direct full-pair ranks throughout the first-alias range. Test nested strips on dyadic-spaced increments and at all jumps and predecessors. Test reuse of native divisor tables across different auxiliary ratios. For each jump of the separate auxiliary fixtures with the same seven residuals and prime pair 1000003,1000033, check the last-multiple bracket at distances 0, floor(T/2), and T−1 after the jump, clipped at the shell end, for T=floor(10^12/(1000·ceil(sqrt(w)))). Check that the larger operand at entry is among the two last multiples and that the accompanying smaller operand verifies by division. This exercises the bracket arithmetic of the separate exceptional-cutoff reduction. It does not introduce corrupted readings.

Print deterministic JSON with counts and assert each equality. Any correction to fixtures or protocol after starting the run will be recorded separately.
