# Fixed-prime padding for errors below the square-root scale

LOCAL symbolic corollary of the [fixed half-integral coefficient identity](/tmp/rumor-one-fixed-half-integral-coefficient-and-native-class-annihilators-discussion.md), 7637 bytes, SHA256 9439642a2a9bfedb84da49b76123745f80c7cfe1166bc3674a7e052340056a5f. The coefficient supplier remains an assumption. No arithmetic experiment or archive action is involved.

Let a_n be the coefficients of the single fixed holomorphic weight-3/2, level16 form specified there. Fix constants 0<epsilon<1/2 and C>=1. Suppose a routine returns, on every odd input X, a complex number a_tilde_X with

    |a_tilde_X-a_X| <= C X^(1/2-epsilon).                       (1)

Then a randomized algorithm completely factors N with polynomially many calls on O_epsilon(log N)-bit inputs and polynomial additional work. In particular a uniform L_X[1/4,O(1)] runtime for (1) would give the requested all-input quarter bound. This conclusion does not follow from an average-case accuracy or runtime promise.

First remove powers of2 and17 by division. On a remaining odd n coprime to17, compute the Jacobi symbol eta=(17/n). For every integer b>=0 put

    C_b = 17^b + (1-eta)(17^b-1)/16.

This is a known positive integer with 17^b<=C_b<=(9/8)17^b. The local square-divisor factor in the source proof gives the exact identity

    a_(n*17^(2b)) = C_b a_n.                                  (2)

Indeed17 is absent from n, chi_8(17)=1, and the local z equals (17/n). The squarefree kernel is unchanged, and the public phase xi_n is unchanged because17=1 modulo16. This is valid for all prime multiplicities in n. There is no auxiliary field contribution or remainder in (2).

Choose fixed integer K>=1/epsilon and known C_0>=C, let L=ceil(log_2(2n)), c=ceil(log_2(64C_0)), and take b=K(L+c). The padded X=n17^(2b) has O_epsilon(log(2n)) bits. Dividing the supplied value at X by C_b leaves error at most

    C n^(1/2-epsilon)17^(-2epsilon b) < 1/64.                 (3)

For example17>=2 and epsilon K>=1 make the left side at most C_0 2^(L/2)2^(-2L-2c). All divisions and fixed algebraic phase computations require only O_epsilon(log n) working bits to recover the Gaussian integer T_n=a_n/(2i^(5/2)xi_n) by rounding. Equation (5) of the source then supplies a maximal odd-class annihilator. Use its verified strict-maximal-match square-divisor branch and ordinary sign readout, together with primality and perfect-power preprocessing, exactly as stated there. All accepted factors and the final product are checked.

For contrast, the source bound |a_X|<=C_1 sqrt(X) log^2(2X) shows that returning zero already meets an O_epsilon(X^(1/2+epsilon)) error promise. This only compares the two fixed power exponents. No claim is made here about the precise boundary at exponent1/2, relative errors, exceptional input sets, or a lower bound for some other coefficient algorithm.

The related [midpoint-count precision reduction](/tmp/recovering-exact-midpoint-counts-from-sub-square-root-errors-discussion.md) motivated this test. Its auxiliary-prime error terms are not used in (2): the fixed-form multiplier is exact and uses only the known prime17. The unresolved operation is an all-input coefficient estimate satisfying (1) within the requested resource bound.
