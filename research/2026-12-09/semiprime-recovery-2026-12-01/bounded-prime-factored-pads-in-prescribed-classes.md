# Bounded-prime factored pads in prescribed classes

For every sufficiently large integer B and every unit residue r modulo B, the progression

    3B^20-B <= d < 6B^20-B,       d=r modulo B

contains a set of density Omega(1/log B) on which d has a supplied complete factorization with at most 100 distinct prime factors. There is an exact uniform sampler on that set using polynomial expected bit work in log B, including every rejected proposal. The sampler generates a new integer together with its factors; it does not factor a preselected integer.

Applied with B=2N to the existing canonical-bit receiver, this gives a constant square-class density loss. Uniform-unit average source error c/log M for a sufficiently small absolute c, together with uniform average expected L_M[1/4,O(1)] source work, then suffices conditionally for the all-input receiver. No canonical-bit evaluator is constructed. The requested unconditional factoring bound remains unproved. Logarithms are natural unless marked otherwise.

## An ambient progression population

Let B>=6, gcd(r,B)=1, and H=3B^19, the exact number of progression points. Let R require both:

* a prime ell with B^11<=ell<=B^16 divides d;
* every prime factor p of d satisfies p^10>B.

Such an ell is unique and has exponent one, since B^22>6B^20>d. Write c=d/ell. Then c<6B^9<=B^10. Its distinct prime factors all exceed B^(1/10), so c has at most 99 of them, and omega(d)<=100. Complete factorization of c together with ell supplies complete factorization of d.

There exist absolute constants a>0 and B_* such that

    |R| >= a H/log B                 for every B>=B_*

and every unit residue r. This is a uniform asymptotic statement; a numerical B_* is not asserted here.

To prove it, fix an ordinary prime ell in the displayed interval. The d divisible by ell have cofactors c=a_ell+Bv in one unit class modulo B, with v ranging over an interval of real length X_ell=H/ell. For every squarefree q supported on primes not dividing B,

    #{v: q divides a_ell+Bv} = X_ell/q + r_ell(q),
    |r_ell(q)| <= 1.

Take z=2B^(1/10), D=z^3, and sieve the cofactor by primes p<z not dividing B. Iwaniec's bounded lower Rosser weights, from [Lemmas 2-3, printed p.313](https://matwbn.icm.edu.pl/ksiazki/aa/aa37/aa37127.pdf#page=4), have absolute value at most one, support q<D, and yield

    S_ell >= X_ell V_B(z)(f(3)-o(1))-O(D),
    V_B(z)=product_(p<z, p not dividing B)(1-1/p),
    f(3)=2 exp(gamma_E) log 2/3 > 0.

The one-sided dimension product hypothesis (1), printed p.308, holds with one absolute constant: omitting primes dividing B decreases the inverse product from the full-prime Mertens product. The lower-sieve range z<=D^(1/2) holds. The small-o term is uniform in B, ell and r. The counting errors contribute O(D), since the weights are bounded and have that support.

The full-prime Mertens product gives V_B(z)>>1/log B. The ordinary reciprocal-prime sum on [B^11,B^16] tends to log(16/11)>0. Summing over ell therefore gives

    sum_ell S_ell >> H/log B - O(B^16 D)
                   = Omega(H/log B),

because B^16 D=8B^16.3=o(H/log B). No prime distribution in a prescribed progression is used. Every counted cofactor is free of primes at most B^(1/10), including the boundary, because z is twice that threshold. Each resulting d belongs to R, and uniqueness of ell prevents double counting.

The sieve and prime sums establish this population estimate. They are not enumerations performed by the sampler.

## Exact inverse sampling with a supplied factor list

Put C=6B^9 and F=1+floor(log_2 C). One fresh proposal proceeds as follows.

1. Choose i uniformly in {0,...,F-1}, and choose a uniformly distributed fully factored integer c in [2^i,2^(i+1)). This bin is obtained by interval rejection from the [uniform factored-integer sampler](https://mit6875.github.io/FA23HANDOUTS/adam-kalai-generating-factored-numbers.pdf), with at most two expected draws. Reject c>C as an outer proposal rejection. For every remaining c, its unconditioned proposal probability is exactly nu(c)=1/(F 2^i).
2. Reject unless gcd(c,B)=1. Among the H progression points, count exactly the B_0 values divisible by c. This is one class of the progression index modulo c, obtained by a modular inverse and integer division. For c=1 the congruence is vacuous. Reject if B_0=0; otherwise choose one of those d uniformly.
3. Test that ell=d/c is prime and lies in [B^11,B^16]. Test p^10>B for every prime p in the supplied factorization of c. Reject on failure. The accepted prime ell already exceeds the roughness threshold.
4. Accept the remaining proposal with the exact rational probability

       B_0 2^i/(2H).

This last coin is valid: B_0<=H/c+1 and 2^i<=c, while C<=H, so B_0 2^i/(2H)<=1. All tests use integers of O(log B) bits and the already supplied factor list. Exact rational coins, uniform interval draws and certified primality tests have polynomial expected bit cost.

Every d in R determines exactly one ell and one c. Its proposal probability is nu(c)/B_0, and multiplying by the final coin gives precisely

    [nu(c)/B_0] [B_0 2^i/(2H)] = 1/(2HF).

Thus the output law is exactly uniform on R. The acceptance probability is |R|/(2HF)=Omega(1/(F log B)); since F=O(log B), the mean number of proposals is O(log^2 B). Every unsuccessful c proposal, interval draw, primality test and final coin is charged. Fresh renewal costs the one-trial expected work divided by acceptance probability even when that trial's runtime and outcome are dependent.

This is a single-offset generation law. Its proof uses the ambient population R directly, with no assumed intersection with the earlier two-offset sampler's eligibility event. Its output includes the factorization of d. All constants are uniform in the prescribed unit residue. The guarantee is for B>=B_*; below that fixed range the receiver uses complete exact trial division on its own input instead of invoking this sampler.

## Conditional canonical-bit receiver

At an odd splitting node N, put B=2N and use the prescribed odd unit residue d_0=2^(-j) modulo N, represented modulo B. For N above the fixed cutoff, draw the pad from R using fresh randomness independent of alpha. Oddness, coprimality and the saved canonical identity persist:

    e_(dN)(A)=d [2^j e_N(alpha)]_N

when A=alpha modulo N and A=1 modulo d. Uniform alpha in U_N and fresh square blinding have law U_N x U_d^2. Its density in U_(dN) is at least 2^(-100), uniformly over every retained pad. The moduli remain in the same range

    N^21 < M=dN < 6*2^20*N^21.

Assume fresh canonical-bit source invocations at every odd M have uniform-unit average error at most c/log M and uniform-unit average expected total work C(M)<=exp(O(Q_M)), with uniform constants and Q_M=(log M)^(1/4)(log log M)^(3/4). Include all internal unsuccessful work in C(M).

Restriction of the nonnegative error and work bounds to the actual query law loses at most 2^100. For k=ceil(log_2 N)<=3 log N scheduled digits,

    sum_j Pr(wrong digit j) <= 3*2^100*c/21 = 2^100*c/7.

For example c=2^(-110) makes the bound at most1/7168, below1/8. Mixed local signs occur with probability at least1/2 at an odd splitting node. The union bound therefore gives a correct mixed transcript with probability at least3/8, without assuming independence between the digit errors.

All k calls cost exp(O(Q_N)) in expectation: 2^100 is an absolute constant, the pads have O(log N) bits, the uniform modulus range has a fixed power of N, and the entire pad-generation cost is polynomial. The [existing reconstruction, proper-factor verification, fresh-trial renewal and recursion](random-padding-and-average-canonical-bit-errors.md) preserve the conditional all-input expected L_N[1/4,O(1)] conclusion. Inputs below the fixed sieve cutoff are completely factored by exact trial division; the finite cost changes the overall constant. Powers of two, prime and perfect-power cases retain their existing treatment.

The source promises remain promises about (M,A); the pad factorization is used for generation and filtering, not silently added as a new source input. Small error on the resulting marginal laws is sufficient. Mere average advantage, or an unpriced source producing a desired label, is not supplied by this result. No numerical fixtures or target runs were performed. The missing canonical-bit evaluator remains the obstacle to an unconditional quarter-exponent theorem.
