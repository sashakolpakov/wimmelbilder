# Uniform complement classes and their missing normalizer

9 December 2026. Publication manuscript. The acquired relative masses give an exact uniform ISOMETRY-CLASS sampler in polynomial expected bit work. Two stronger operations, a uniform vector draw inside a prescribed marked class and a fine absolute probability of a prescribed class, each give all-input factoring. Their converses are polynomial-bit given the factorization. Independent random-class collisions still have numerical N^(3/2+o(1)) inventory. No useful correlated selection is supplied here.

The fixed dependency is [Relative masses of real Hurwitz complement classes](relative-masses-of-real-hurwitz-complement-classes.md),9450 bytes,SHA256 `a8933f4f90274456448f5f64988f556d78650bf89ccebca74da26750e7f81756`. Use its notation: N odd, L=O^2 with B=2 Re H, scalar-primitive norm-N vector v, rank-seven real K_v, and order-two gluing mark eta_v. Write a_L=|Aut(L)|, a(K,eta)=|Aut(K,eta)|, and

    S_N=48 psi_3(N), psi_3(N)=N^3 product_(p|N)(1+p^(-3)). (1)

The exact marked class probability is a_L 2^omega(N)/[S_N a(K,eta)]. All laws here are scalar-primitive, not the order-primitive quaternion companion law. No arithmetic experiment was used.

## 1. An exact uniform class sampler is acquired

The intrinsic shortest-vector/projected-basis procedure has at most

    B_7=product_(j=1)^7 (3^j-1)2^(j-1)                  (2)

candidate bases in rank7. Hence every Aut(K,eta) and Aut(K) has at most B_7 elements, an absolute constant independent of N.

Draw the acquired uniform scalar-primitive sphere vector, compute its marked complement and automorphism group, and accept with exact probability a(K,eta)/B_7. The prior class probability is proportional to1/a(K,eta), so all accepted marked classes have equal mass. Acceptance is at least1/B_7. The expected bit cost is polynomial, and conditional on the randomly selected class the returned vector remains uniform within it.

For unmarked classes compute the dependency's finite count1<=c_2(K)<=31 and accept with probability |Aut(K)|/[B_7 c_2(K)]. Accepted class masses are again equal, with expected overhead at most31B_7. Neither sampler targets a class specified in advance.

Exact class keys are paid: enumerate the intrinsic candidate bases, record the Gram matrix and the half-open rational coordinates of eta modulo the basis lattice, and take the lexicographically least pair. This is an equivariant marked key; omit eta for an unmarked key. Fixed-rank inventories and heights are polynomial-bit.

## 2. Prescribed marked-class vector sampling is factor-equivalent

Consider the stronger contract: given N and a supplied scalar-primitive v_0, draw uniformly among ALL scalar-primitive norm-N vectors whose marked complement is isometric to (K_0,eta_0). The output includes the vector, not merely a class key.

Perform primality and perfect-power preprocessing. For a remaining odd composite with at least two distinct prime divisors, acquire v_0 by the sphere source, or take v_0=(1,a) from a four-square representation of N-1. Enumerate Aut(K_0,eta_0). A mixed action on the cyclic order-N discriminant already gives a proper gcd.

Otherwise the automorphism image is contained in the two global signs. The dependency realizes every root r^2=1 modulo N as a gluing. A uniform conditional vector makes these roots uniform modulo the automorphism image: all gluings have a_L ambient identifications, and all forgetting fibers have the same size. Compare K_0 with the returned marked complement using the complete fixed-rank isometry algorithm. Any comparison differs only by a global-sign automorphism. Thus its synchronized-action probability is at most

    2/2^omega(N),                                      (3)

and its proper-factor probability is at least1/2. Repeating and recursing factors fully. Polynomially many calls and polynomial overhead preserve an expected all-input exp(O((log N)^(1/4)(loglog N)^(3/4))) invoice if the hypothetical conditional supplier has that uniform invoice. Section1 does not acquire this conditional.

Conversely, supplied factors let us choose independent signs modulo all prime powers and combine them to a root r. Lift r to the odd residue u modulo2N and replace the known gluing generator gamma_0 by u gamma_0. Oddness and u^2=1 modulo N imply u^2=1 modulo4N, so the whole quadratic gluing and eta are preserved. Integer normal forms build the corresponding even overlattice Gamma of K_0 perpendicular <2N>. The dependency makes Gamma isometric to D4 perpendicular D4. Acquire one fixed-rank-eight isometry, compose with a uniform ambient automorphism, and output the distinguished vector. Constant fibers give the exact requested law, with polynomial work and no2^omega(N) inventory.

## 3. Absolute class probability contains the normalizer

Suppose a supplier returns pi_N(K,eta) within requested absolute error2^(-b), for a supplied actual class. Compute a=a(K,eta) and

    c=pi_N(K,eta)a/a_L=2^omega(N)/(48 psi_3(N)).          (4)

A request with b=O(log N) suffices for factoring. Strip primes at most100L, where L is the bit length before preprocessing, and handle prime or perfect-power residuals directly. Reuse N for the remaining residual; its bit length is at most L. There are at most L prime divisors, each exceeding100L, so

    1<=psi_3(N)/N^3<=exp(sum_(p|N)p^(-3))<1.01.         (5)

Thus W=48N^3c lies just below2^omega(N). With b>=4L+ceil(log_2(10000B_7))+20, its additive error is less than1/1000, and the unique nearby power of two is determined by exact rational comparisons.

Now form2^omega(N)/(48c). Since N^3<=psi_3(N)<2N^3 and c>=1/(48N^3), error delta_c<=c/2 causes output error at most192N^6 delta_c. The input error gives delta_c<=B_7 2^(-b). Therefore the single guard

    b>=7L+ceil(log_2(10000B_7))+20                      (6)

supports both stages and rounding to the EXACT integer psi_3(N). This is ordinary O(L) absolute fractional-bit accuracy, not a consequence of a pairwise ratio or constant relative precision.

At p^a exactly dividing N the local factor of psi_3 is p^(3a-3)(p^3+1). Hence every p+1 divides the recovered integer. Here is the remaining randomized splitting argument, without a factor oracle.

Let M be a written positive multiple of every p+1. If every p-1 also divides M, use the ordinary square-root-of-one ladder from a uniform unit x: take the odd part of M, then successive squarings, testing gcds. At two distinct primes the two-primary orders differ with probability at least1/2, giving a proper gcd. Prime powers were preprocessed. The number of stages is O(bitlen M).

Otherwise choose, for analysis, a prime ell with ell-1 not dividing M and another prime p. Draw a uniform unit a modulo N and use the written quadratic algebra (Z/NZ)[X]/(X^2-a). Draw z uniformly until its norm is a unit, and put y=z/conjugate(z). A proper gcd during either rejection is already a split. With probability1/4, a is nonsquare at p and square at ell. At p the norm-one group has order p+1, so y^M=1. At ell it is the split cyclic group of order ell-1; its Mth-power image has at least two elements, so y^M!=1 with probability at least1/2. The gcd with N of both coefficients of y^M-1 is then proper. These are correctness events, not instructions to identify p or ell.

The norm-unit probability is at least product_(p|N)(1-1/p)^2. Ordering the distinct primes gives N/phi(N)<=1+omega(N)<=1+L, so rejection is polynomial. The map z/conjugate(z) is onto the norm-one group with constant fibers, both in the field and split cases. Alternating the quadratic trial and the ordinary ladder therefore gives a verified split with constant probability per polynomial-cost round, in every remaining case. Apply this to M=psi_3(N) and recurse. Conversely, supplied factors evaluate(4) exactly by(1); the other group orders are fixed-rank computations.

## 4. Independent random-class collisions remain numerical

Let H_N be the number of marked classes in the scalar-primitive sphere. The mass formula and1<=a(K,eta)<=B_7 give

    H_N=Theta(N^3/2^omega(N)),                          (7)

with absolute constants at fixed rank. Unmarked classes have the same order because1<=c_2(K)<=31. Also2^omega(N)=N^o(1), from the factorial lower bound on the product of distinct primes.

Independent uniform marked classes from Section1 have collision probability1/H_N and birthday inventory Theta(sqrt(H_N))=N^(3/2+o(1)). In the original inverse-automorphism law all class probabilities are within fixed constant factors of1/H_N, so the order is the same. Canonical keys make this a hashing or balanced-tree inventory, not an all-pairs scan.

Conditional on any class sequence, independent points retained by class-only correction remain independent uniform points within their classes. A repeated marked class therefore gives the factor probability in(3), unless its automorphism test already factored. Doubling batch sizes prices the birthday algorithm without knowing H_N. Conversely the union bound gives O(T^2/H_N) class-match probability in T independent samples. This bounds that collision mechanism only: it does not bound all automorphism readouts, correlated sources, internal sampler information, or other factoring algorithms.

Class uniformization does not remove the numerical inventory. Prescribed-class conditioning and fine absolute normalization would, but they are additional factor-equivalent operations. Useful correlation at the all-input quarter-exponent remains unresolved.

Review receipt: ROOT proposed the held conditional and absolute-normalizer receivers. The structured-frame reviewer derived the bounded automorphism correction, supplied the conditional converse and precision/splitting details, and wrote the proof. Author, ROOT and the independent primary-supplier reviewer read the complete9834-byte draft, SHA2562af0fa00ee25b7b7fb9904e312fd236c08f3e1e35ef8a114bc04ae1a53d0ee24. Publication changes only the opening status and this receipt. The complete final bytes were read back and all local links checked; the relative-mass source remains unchanged.
