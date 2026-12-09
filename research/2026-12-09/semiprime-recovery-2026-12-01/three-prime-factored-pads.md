# Three-prime factored pads

The [bounded-prime pad construction](bounded-prime-factored-pads-in-prescribed-classes.md) can be specialized so that every returned pad has at most three prime factors, even counting multiplicity. The sampler still has polynomial expected bit cost, is exact on its specified population, and does not factor a preselected integer. Its guarantee is uniform in the prescribed unit residue for every sufficiently large B.

Use the same H=3B^19-point progression

    3B^20-B <= d < 6B^20-B,       d=r modulo B,

with gcd(r,B)=1. Require a prime ell in [B^11,B^12] dividing d and require all prime factors of its cofactor c=d/ell to be at least z=2B^3. The distinguished prime ell is unique and has exponent one, since B^22>6B^20. Also ell>z and

    c<6B^9<z^3=8B^9.

Thus c has at most two prime factors counting multiplicity, and d has at most three. Equality at the roughness threshold causes no difficulty: three factors each at least z already have product at least z^3. All acceptance tests use integers.

For the population estimate, use the same lower linear sieve on each cofactor progression, now with

    D=z^(9/4),       s=log D/log z=9/4.

The lower-sieve range holds, and its fixed main coefficient is

    f(9/4)=2 exp(gamma_E) log(5/4)/(9/4)>0.

The uniform dimension-product condition and the per-divisor counting error at most one are unchanged. The full-prime product gives V_B(z)>>1/log B. The ordinary reciprocal-prime sum on [B^11,B^12] tends to log(12/11)>0. The sum of sieve remainders is at most

    O(B^12 D)=O(B^(75/4))=o(H/log B).

Consequently this new eligible population has density Omega(1/log B), uniformly for all unit residues once B exceeds one absolute cutoff. This is an application of the same [lower-weight lemmas](https://matwbn.icm.edu.pl/ksiazki/aa/aa37/aa37127.pdf#page=4); it does not assert a finite bound for every B>=6 or use a theorem on primes in a prescribed progression.

The exact inverse sampler is unchanged except for its prime window and roughness test. It proposes a fully factored c<=C=6B^9 with unconditioned probability nu(c)=1/(F 2^i), where F=1+floor(log_2 C) and 2^i<=c<2^(i+1). It chooses uniformly among the B_0 progression points divisible by c and tests the prime quotient and the supplied cofactor factors. The final coin remains B_0 2^i/(2H), giving accepted mass exactly 1/(2HF) to every eligible d. Uniqueness of ell gives uniqueness of the cofactor representation. The mean proposal count is O(log^2 B), with all failed proposals and interval draws charged as in the parent proof.

At B=2N, choose the unique odd representative d_0 in [1,2N) of the desired inverse multiplier modulo N and prescribe r=d_0 modulo B. The pad is odd, coprime to N, has its complete factorization available, and satisfies omega(d)<=3. For the canonical-bit receiver, restriction from uniform units modulo dN to U_N x U_d^2 therefore costs at most eight. The modulus range remains

    N^21<dN<6*2^20*N^21.

For the scheduled binary-digit receiver, source error 1/(100 log M) averaged over uniform units at every odd modulus gives total digit error at most

    3 log N * 8/[100*21 log N] = 8/700 < 1/8.

The existing fresh-call, expected-work, verification, renewal and recursion arguments retain the conditional all-input L_N[1/4,O(1)] conclusion. Complete exact trial division handles the fixed finite input range below the sieve cutoff. This note improves the padding constant; it supplies no canonical-bit source. No numerical fixture or target run was performed.
