# Exact controls for padded terminal-gap bisection

Registered before executing the checker. These controls grade public constructions with supplied small factors; they do not implement the proposed exceptional-address supplier.

1. For every odd modulus N from 5 through 65, every x in 1,...,N-1 and every multiplier a modulo N, compare the two half-interval membership bits at a and a+1. Check that their exact mismatch mean is 2 min(x,N-x)/N.
2. On native inputs n in {9,15,25,45,77} and auxiliary primes r in {67,131,257} with r>n, determine p and q=n/p by independent trial enumeration. For all paths whose offsets are always -floor(r/64), always zero, or always +floor(r/64), run the integer bracketing algorithm with the exact terminal classifier at r*q. Check every query stays legal, every update retains the threshold, contraction is at most 5/8 before stopping, the cap 2 bitlength(n)+8 suffices, and the unique r-multiple in the final bracket gives q. Separately enumerate every integer bracket of width floor(r/4) containing the threshold and check uniqueness and rounding.
3. For those same fixtures, place a fixed set of at most three bad addresses at and immediately beside the threshold. For every queried center in the preceding paths, count bad offsets directly and compare with the universal bound |bad|/(2b+1). Check 2b+1>=r/64 and the algebraic ratio |bad|/r. This is an exact one-step contamination check, not an empirical success-probability claim at asymptotically small exceptional density.
4. On N in {19^2,19*23,23^2,19^2*23}, enumerate native divisors and use the exact triangular partial-sum formula to compute mismatch means on every divisor gap. Check every nonterminal mean is at most 2/p and the terminal mean exceeds 2/5. Cross-check the partial-sum formula by direct summation for N<=65.
5. For every odd composite N<=301 and every cutoff B in {1,2,3,5,11,19}, check the public terminal classifier: if trial division through B finds the least prime, use its exact threshold; otherwise return positive. Count errors and check they are at most floor(N/B). Also check the direct strict reciprocal test for all t>=ceil(N/B).

The checker uses only the standard library and exact integers or fractions. The output records counts and extrema. All files and results are public-clear.

## Registered extension before the second run

After the initial checks, the parent proposed the pooled modulus-address version. Add three native inputs {15,25,45}, all primes r in [64,128], and three synthetic bad-count profiles: one per modulus, a count 50 concentrated on the first two primes, and the residue of the prime's list index modulo 9. Verify injectivity of r->nr, containment in at most two dyadic modulus bands, and the exact average bound min(1,b_(nr)/(2 floor(r/64)+1)) <= 64 sum b_(nr)/(R times number of primes). These are inventory controls, not a statistical test of an actual supplier. The earlier fixture scope remains unchanged.
