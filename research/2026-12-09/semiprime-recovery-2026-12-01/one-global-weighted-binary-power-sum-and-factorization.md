# One weighted binary-power sum suffices for complete factorization

Let N>1 be odd, L its bit length, and Q_N=L^(1/4)(log(L+2))^(3/4). Use exactly the rational bank Phi_N from [Binary powers of affine factors and product concentration](/Users/sasha/rumor/semiprime-recovery-2026-12-01/binary-powers-of-affine-factors-and-product-concentration.md), whose source has SHA256 `07cdab93f65911af8ed56060e878da92db5eacad487cb81a5369285ba42ec944`. Its nine quartic bases, at most 36 complex-affine factors, and binary integer powers are constructed in polynomial bit work from N. The numerical powers are exponential in L.

The same bank satisfies, on 0<=X,Y<2^L,

    log Phi_N(X,Y) = -96(L+1)(XY-N)^2 + e(X,Y),
    0 <= e(X,Y) <= epsilon_L := (L+1)2^(-2L-22).

Define the single global scalar

    S_N = sum_{1<=X,Y<=N} X Phi_N(X,Y)^2.

Both trivial factor pairs are included. The sum of the weights X over exact product pairs is exactly sigma(N)=sum_{d|N}d. Their additional Phi_N^2 weights produce the small error bounded below. No interval-prefix evaluation is needed for the reduction below.

## Uniform absolute error

At true pairs Phi_N^2 lies between 1 and exp(2 epsilon_L). At false integer pairs it is at most exp(-192(L+1)+2 epsilon_L). Hence

    0 <= S_N-sigma(N)
       <= [exp(2 epsilon_L)-1] sigma(N)
          + 2^(3L) exp(-192(L+1)+2 epsilon_L).             (1)

Here the second term charges at most 2^(2L) pairs, each with weight X<2^L. Also

    sigma(N) = N sum_{d|N} 1/d <= N H_N
             < 2^L(1+L log 2) <= 2^L(L+1).

Since L>=2, exp(2 epsilon_L)-1<=3 epsilon_L. Thus the first error in (1) is at most

    3(L+1)^2 2^(-L-22) <= 27*2^(-24) < 1/32.

The middle inequality uses that (L+1)^2/2^L decreases for integer L>=2 and equals 9/4 at L=2. For the false term, 2 epsilon_L<1 and 2<exp(1)<3 give the upper bound 3*2^(-189L-192)<1/32. Consequently

    0 <= S_N-sigma(N) < 1/16.                            (2)

Any certified approximation to S_N with absolute error at most 1/4 is therefore within 5/16 of the integer sigma(N), so nearest-integer rounding recovers it uniquely. The answer has O(L+log L) integer-part bits; the requested absolute precision is constant.

## Recovery and its invoice

Bach, Miller and Shallit's Theorem 2 gives an unconditional randomized polynomial-time reduction from complete factorization to the single supplied value sigma(N). Section 4 treats repeated prime factors and reuses the original value through coprime refinement, rather than querying divisor sums on new indices. Exact gcd, integer-root and primality checks allow verified complete output with expected polynomial bit work. [Primary paper, Theorem 2, p.1143; Section 4, pp.1148–1150](https://www.cs.cmu.edu/~glmiller/Publications/Papers/BMS86.pdf#page=6). The [existing weighted-divisor note](/Users/sasha/rumor/semiprime-recovery-2026-12-01/weighted-divisor-coefficients-and-singleton-primes.md:3) records this same single-coefficient receiver.

Therefore a uniform supplier which always returns the stated certified approximation to S_N, in expected exp(O(Q_N)) bit work for every odd input N, would give complete Las Vegas factorization at that scale: construct the bank, acquire one scalar, round, then run the verified randomized reduction. For general positive inputs, first remove powers of two; N=1 is immediate. All construction and recovery overhead is polynomial in L. No averaging over inputs is assumed.

The additional X is an ordinary degree-one polynomial weight. It changes neither the binary-size construction nor the unresolved numerical-power invoice of the [current complex-affine supplier](/Users/sasha/rumor/semiprime-recovery-2026-12-01/complex-affine-reciprocal-measurements-on-lattice-polygons.md:17). This note supplies no new modular coefficient algorithm or scalar evaluator. Prime-index Frobenius computations and composite-index algorithms given the factorization do not acquire S_N or sigma(N) on an unfactored input. The improvement is the removal of the prefix-query requirement from this particular bank's receiver.

No arithmetic target run, fixture or numerical simulation is used.
