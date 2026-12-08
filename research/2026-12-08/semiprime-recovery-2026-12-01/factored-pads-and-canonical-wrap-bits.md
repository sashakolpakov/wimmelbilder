# Factored pads and canonical wrap bits

The existing prescribed-residue sampler supplies fully factored padding for the [average-error receiver](random-padding-and-average-canonical-bit-errors.md) in polynomial expected bit work. Its law is different from the receiver's original short progression, but it preserves the required bit and the quarter-exponent cost calculation. It does not factor a previously chosen pad or supply a canonical-bit source.

## An available factored padding law

Let N>=3 be odd, and let d_0 be the positive odd representative of 2^(-j) modulo N with d_0<2N. Apply the [prescribed-residue factored-offset theorem](two-factored-offsets-in-a-prescribed-residue-class.md) with B=2N, prescribed residue d_0 modulo B, and Y=B^20. Its input B is composite and d_0 is a unit. No factorization of B is assumed. Set d=D-B for the returned D.

The output includes complete factorizations of d and d+4N, with d=d_0 modulo 2N. Its law is uniform on the eligible subset E of

    3B^20-B <= d < 6B^20-B,       d=d_0 modulo B.

The progression contains exactly H=3B^19 points, and E has density greater than 0.019 for every such input. The sampler's expected polynomial bit cost includes all its rejections. Draw its randomness independently of alpha in the canonical-bit trial.

Both d and N are odd and coprime. For the lift A=alpha modulo N and A=1 modulo d, the same canonical identity holds:

    e_(dN)(A) = d [2^j e_N(alpha)]_N.

Thus the requested digit is unchanged, while N^21<dN<6*2^20*N^21. The extra factorization list is available data; the canonical-bit source is still invoked under its original (M,A) input promise.

## Average error and work survive this law

Before conditioning on E, a divisor m of d must be coprime to B and then selects one residue class among the H progression indices. For K=floor(sqrt(6B^20)), divisor pairing gives

    E 2^(omega(d)) <= 2 H_K + 2K/H
      <= 20 log N+20 log 2+log 6+2+(2 sqrt(6)/3)B^(-9)
      < 40 log N.

All logarithms are natural. Conditioning on E increases this bound by at most 1/0.019. This is an analytic conditioning bound, not another rejection charge added to the sampler's already complete work estimate.

Square blinding again gives the marginal U_N x U_d^2, whose density in U_(dN) is 2^(-omega(d)). Under the average source promises of the preceding note, with c=1/1000, log M>21 log N and k=ceil(log_2 N)<=3 log N imply

    sum_j Pr(wrong digit j) <= 120c/(0.019*21^2) < 0.015.

The expected work of each call is at most (40 log N/0.019) times the uniform source-cost maximum for M<6*2^20*N^21, plus polynomial padding overhead. The earlier scheduled-call, fresh-trial and recursive arguments therefore still give the conditional L_N[1/4,O(1)] conclusion. The source promises must hold uniformly at every odd modulus and with fresh invocation laws. No independence between a trial's cost and outcome is assumed.

Kalai's [uniform factored-integer sampler](https://mit6875.github.io/FA23HANDOUTS/adam-kalai-generating-factored-numbers.pdf) alone does not provide this progression law. Filtering uniform integers up to d_0+2N^2 for membership in the original N-point pad progression has acceptance Theta(1/N). The prescribed-offset theorem instead samples its own eligible long progression by a paid inverse construction. These are different distributions and costs. The current source file is 9,667 bytes, SHA256 baf55c3e6514431916c390b14c886ad7ff4402bf9f9b028420b465ac3c39c97c; its [existing receiving review](prescribed-residue-factored-offsets-root-review.md) records the complete law and its limitations.

## What the factor list permits, and the remaining carry

For arbitrary A_d in U_d, the supplied factorization of d permits exact polynomial-bit computation of t=e_d(A_d): evaluate each local Legendre sign and combine the resulting zero/one values modulo the prime powers. If the N-coordinate is A_N, set

    r=[2^j e_N(A_N)]_N,       u=[2^j t]_N.

Canonical CRT gives, as an integer in [0,dN),

    e_(dN)(A) = t+d[r-u]_N.

Because d and N are odd, its parity is

    t+r-u+1{r<u} modulo 2.

Equality r=u has no wrap. The saved square auxiliary input gives t=u=0 and recovers the original digit. For a general auxiliary input, subtracting the known t and u parities still leaves the comparison r<u. Thus knowing the pad's factors does not by itself justify replacing the square-conditioned auxiliary query by an arbitrary uniform auxiliary unit while claiming the same digit. This identity identifies the missing term in that correction; it is not an impossibility result for other decoders or additional readings.

Root and independent reviewers checked this corollary, including finite constants and the wrap equality case. No numerical fixtures or target runs were performed. The all-input quarter-exponent factorization goal remains unproved because the canonical-bit source remains unresolved.
