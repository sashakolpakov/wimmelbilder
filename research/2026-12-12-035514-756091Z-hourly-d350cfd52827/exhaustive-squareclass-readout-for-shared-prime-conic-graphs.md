# Exhaustive squareclass readout for shared-prime conic graphs

Alexander Kolpakov — Thanksgiving 2026

Suppose an odd integer N and a written collection of integer pairs (R_e,z_e), indexed by e=1,...,m, satisfy

\[
                z_e^2\equiv R_e\pmod N,\qquad \gcd(z_e,N)=1.
 \tag{1}
\]

The R_e may be negative. From these records one can find a proper factor of N whenever **any product of the written records whose integer values multiply to a rational square** gives a nontrivial square-root comparison. The work is polynomial in the total written bit length. It needs neither a factorization of the R_e nor an enumeration of dependency words. More precisely, a basis of the exact rational-square dependency space suffices, and the resulting gcd partition distinguishes every pair of native prime supports distinguishable by any such word.

This is a complete readout for a supplied collection. It does not assert that the actual conic sampler produces a useful dependency with any given probability. The method was developed for the [shared-prime rectangle source](https://github.com/sashakolpakov/wimmelbilder/blob/494925d6c4a674fb2208e5ecd6433a2a48f85a2f/research/2026-12-12-034144-513875Z-hourly-1820f8783c43/prime-rectangles-with-two-square-gaps-for-an-unfactored-modulus.md), but the arithmetic theorem depends only on (1).

## The actual conic records, including crossed channels

For a direct edge written with the larger prime first,

\[
 P'_e x_e^2-P_e y_e^2=\kappa_e z_e^2,\qquad
 P'_e=P_e+4Nv_e^2,\qquad\kappa_e\in\{1,-1\},
\]

take the signed integer

\[
                   R_e=\kappa_e P_e(x_e^2-y_e^2).             \tag{2}
\]

Then \(R_e=z_e^2-4\kappa_e N v_e^2x_e^2\), so (1) holds. Test the content and coordinate gcds before using a record. A proper gcd is already a factor. A record with gcd(z_e,N)=N is not a unit record and is omitted from the theorem below; it is not counted as a proper-factor success. If z_e is a native unit, R_e is nonzero and is also a native unit. Unit conditions on x_e and y_e are harmless additional filters, but are not needed for the algebraic readout.

The same normalization works across different conic types. For any verified point

\[
 A_e x_e^2-B_e y_e^2=\epsilon_e z_e^2,\qquad
 A_e\equiv B_e\equiv K_e\pmod N,
\]

use \(R_e=\epsilon_e K_e(x_e^2-y_e^2)\), with any explicitly chosen integer representative \(K_e\). On a rectangle with lower outer primes P,Q and upper primes P',Q', the crossed high-first coefficients are A=QP' and B=PQ'. Their common native coefficient is PQ, so the canonical lower-row normalization uses K=PQ. The reversed ordering uses its correspondingly reversed epsilon. All these records can be placed in one dependency matrix, and the sign of every R_e is retained.

The normalization K_e is part of the supplied record definition. Different representatives congruent modulo N can have different rational squareclasses. The exhaustion theorem covers the records actually included; it does not optimize over every unwritten representative. One may include several explicitly priced normalizations as additional records if desired.

## Exact dependencies without factoring residuals

Maintain pairwise distinct positive integer bases b_j>1 and nonnegative integer exponent columns a_ej satisfying

\[
                         |R_e|=\prod_j b_j^{a_{ej}}.
 \tag{3}
\]

Start with the distinct absolute values greater than one. Whenever two bases a,b have a nontrivial gcd g, replace them by g,a/g,b/g, dropping ones and merging equal bases. If their old exponent columns are u,v, the new columns are u+v,u,v, respectively, with columns added when bases merge. This preserves (3), including the case where one base divides the other. Repeat until all remaining bases are pairwise coprime.

This elementary refinement has polynomial bit cost. The potential sum_j log_2 b_j decreases by at least log_2 g>=1 at each nontrivial pair refinement, and also decreases under duplicate merging. Its initial value is at most the total input bit length. The number of bases, their sizes, and their representation exponents are polynomially bounded by that same length. Ordinary gcds and polynomially many integer updates therefore suffice. No prime factors of a remaining base are required.

For each final b_j, test whether it is an exact integer square, using an integer square root. A square base contributes no rational squareclass. Every nonsquare base contributes one independent class: pairwise coprimality prevents its odd prime valuations from cancelling against another base, and a nonsquare positive integer has at least one odd prime valuation. Thus a binary vector v=(v_e) is an exact square-product dependency if and only if

\[
 \sum_{e:R_e<0}v_e=0\pmod2,\qquad
 \sum_e a_{ej}v_e=0\pmod2
 \quad\text{for every nonsquare }b_j.
 \tag{4}
\]

Gaussian elimination over F_2 gives a basis v_1,...,v_d of this exact kernel. The negative-sign row in (4) is essential. The positive product

\[
                  R(v)=\prod_{e:v_e=1}R_e
\]

is then an integer square. Its positive square root T(v) can be computed either by an exact integer square root of the product or from (3). Both methods have polynomial bit cost: a subset product has at most the total number of input bits. Since every R_e is a native unit, so is T(v).

## Why a basis exhausts every comparison

For a dependency v put

\[
 Z(v)=\prod_{e:v_e=1}z_e\pmod N,\qquad
 \rho(v)=Z(v)T(v)^{-1}\pmod N.
\]

Equation (1) gives \(\rho(v)^2=1\). Test gcd(Z(v)-T(v),N) and gcd(Z(v)+T(v),N) on each basis vector. Over an odd prime power a unit square root of one is exactly +1 or -1. Therefore a proper gcd occurs precisely when rho(v) has different signs on two native prime supports. The gcd contains the full prime powers belonging to one sign, not merely their radicals.

The function rho with positive square-root convention need not itself be a homomorphism. If I is the overlap of the supports of v and w, then

\[
 \rho(v)\rho(w)
   =\operatorname{sgn}\!\left(\prod_{e\in I}R_e\right)
      \rho(v+w)\pmod N,                                    \tag{5}
\]

where v+w is the symmetric difference. Indeed the repeated factors in Z(v)Z(w) are z_e^2=R_e modulo N, while the positive square roots contribute the absolute value of their product. The discrepancy in (5) is a **global** sign. Consequently

\[
        v\longmapsto [\rho(v)]\quad\text{in}\quad
        (\mathbb Z/N\mathbb Z)^\times[2]/\{1,-1\}
\]

is a homomorphism on the dependency space. If any dependency yields a mixed local sign, at least one vector of every kernel basis does. Conversely every basis vector is itself a permitted dependency. This proves the exhaustive success statement.

The argument also covers words with arbitrary positive or negative integer exponents. Clearing their rational denominators and removing even exponents leaves exactly the parity vector in (4). The removed factors change the root comparison only by a global sign, since z_e^2=R_e modulo N. Thus longer multiplicative words introduce no additional sign partition.

Optionally refine the factor partition of N by every gcd produced from the basis vectors. Two native prime powers remain in the same block exactly when no square-product dependency of the supplied records distinguishes their signs. This computes the maximal partition available to this readout. It need not be the full prime factorization: the input records may fail to distinguish some or all supports.

## A two-record example and the work bound

For an elementary signed example take N=91, (R_1,z_1)=(-3,19), and (R_2,z_2)=(-12,66). Both congruences (1) hold and all four values are native units. The two-record product is 36, with positive root 6. Hence

\[
 \gcd(19\cdot66-6,91)=13,\qquad
 \gcd(19\cdot66+6,91)=7.
\]

Neither single record is a rational square. The example illustrates the joint signed readout only; it is not a claim that this pair was acquired by the prime-rectangle sampler, nor an estimate of that sampler's success probability.

Write \(Q_N=(\log N)^{1/4}(\log\log(3N))^{3/4}\). Let S be the total bit length of the written N, points, coefficients, and records. Gcd-free refinement, exact-square recognition, kernel computation, the at most m basis comparisons, and gcd partition refinement all use poly(S) bit operations. If an acquired graph has exp(O(Q_N)) vertices and every dense collection of its edges or crossed channels is written with exp(O(Q_N)) total size, this readout also costs exp(O(Q_N)). In particular polynomial overhead in the number of edges preserves the quarter-scale target. The cost is charged to the actual written collection, not to an implicitly supplied graph of unbounded size.

The theorem supplies the entire rational-square readout of those actual records without residual factorization. To turn the rectangle source into an all-input factoring algorithm, one still needs a lower bound for obtaining a nonzero image in the displayed quotient within the target work. Counting graph cycles or merely generating many records is not that lower bound.
