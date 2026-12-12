# Independent first-deviation protocol

Declared before execution. This tests the exact identities and conditional receiver, not acquisition of the full mean at target cost.

1. For odd m=3,5,...,81, all multipliers t, and all 0<=j<=floor(sqrt(2m-1)), compare the physical shifted trace at b*+j to its short centered expression. Use integer coefficient histograms in Z[X]/(X^m-1), so equality is exact without floating point.
2. For every odd m=3,5,...,255 and all j in the same range, compute A_m(j) by grouping signed square residues. Compare to1+4j minus8 times the enumerated factor-pair count and the separate square correction. Include square moduli and j below threshold.
3. Check the conditional padded receiver on n=35,55,77,91,125,143,221,245,505,539,665,1001,1477. Its scalar oracle is emulated by the signed-square-residue count, with deterministic alternating errors +/-1. The receiver knows no factors, scans the prescribed powers of3, subtracts only the explicit gcd-trivial pairs, and binary-searches the first positive useful count. Verify each resulting gcd. This is a receiver test using a numerical exact-mean emulator, not a fast arithmetic mean algorithm.
4. Compute the exact variance of the literal iid multiplier energy estimator from its Fourier coefficient histogram. Verify Var>=16j^2-8j for every declared m,j with2j^2<m. Record, without an asymptotic inference, mean and variance at j=floor(sqrt m) and floor(sqrt(2m-1)) for m=35,55,77,91,143.
5. Test the padding-gap statement on fixed prime pairs (101,199),(1009,1999) only after deterministic trial-primality checks. For every3^s<=pq, enumerate the structurally possible nontrivial pairs3^r p,3^(s-r)q and check max/min>=3/2 exactly. These checks concern the ratio statement only; existence of arbitrarily large pairs in the written intervals uses the prime number theorem.

Standard-library Python only. All identities and inequalities use integers or exact rational arithmetic. Freeze and report JSON and artifact hashes after successful execution.
