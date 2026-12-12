# Real cyclic resolvent: finite grading

Registered 12 December 2026 before the following computations.

For odd n and odd k, M=2nk, grade the constant coefficient of `n/(n-(T-1)^M)` modulo `T^n-1` against its full real spectral mean. Use n in {3,5,9,15,35,77,101,239}, k in {1,3,n^2}, and requested absolute precisions b in {16,40}. Independently evaluate all n spectral weights with Arb. Compare with a sparse boundary computation that starts at `(1+2 floor(n/6))/n` and corrects only indices within an integer radius `ceil((b+2 bitlen(n)+8)/(4k))` of n/6 or 5n/6. Verify the difference, including interval radii, is less than 2^(-b). The band routine must form the finite near-boundary index list directly, without traversing all n addresses.

For exact rational checks take n in {3,5,7,9,15} and k=n^2. Compute the cyclic integer power by binary convolution, invert the resulting polynomial over Q by extended polynomial gcd, and read its constant coefficient. Check that the reduced denominator is coprime to n, that the rational is not exactly the step limit, that the full real mean encloses the exact rational, and that the measured denominator bit length exceeds the elementary bound derived from an error at most exp(-n^2/2).

The exact rational branch is deliberately small and explicitly pays its integer polynomial sizes. It does not assert an exact rational evaluator at binary-sized n. The Arb band branch is a real approximation and supplies no native or n-adic coefficient. Results will record exact rational denominator bit lengths and certified comparisons, not unwieldy expanded numerators. Final replay must be byte-identical; no runtime floats appear in saved JSON.
