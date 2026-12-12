# Cyclic coefficients of deformed binomial inverses

Alexander Kolpakov — Thanksgiving 2026

Let \(S^n=1\), with \(n>1\) odd and given in binary. Consider a written sum of translated products of at most \(k\) factors per summand. A factor is either a finite geometric sum \(G_L(uS^a)=\sum_{0\le j<L}(uS^a)^j\), or a deformed inverse
\[
                     \bigl(1-u(1+z)S^a\bigr)^{-1}.                 \tag{1}
\]
The shifts, strides, lengths and integer coefficients are binary, and the integer twists \(u\) are units modulo \(n\). The deformation \(z\) is common to the inverse factors. Take the coefficient of \(S^b\) in the cyclic algebra \(\mathbb Q(z)[S]/(S^n-1)\), followed by its Laurent constant at \(z=0\).

**Theorem.** For fixed \(k\), a deterministic algorithm computes this rational constant modulo \(n\) whenever its reduced denominator is prime to \(n\), certifies failure of that integrality condition, or returns a verified proper factor of \(n\). Its bit cost is polynomial in the total written size. The integrality condition is on the requested coefficient of the *sum*. Individual summands can have poles or nonintegral constant terms. When every inverse is regular at zero, the answer is the ordinary cyclic coefficient at \(z=0\).

For example, with a unit stride, \(j=[ba^{-1}]_n\), the Laurent constant in \(n[S^b](1-(1+z)S^a)^{-1}\) is the integer \((n-1)/2-j\). For many summands with the same pole, the method keeps all cancellations. The theorem also applies with signed monomial numerators and with any fixed-dimensional bounded rational-polytope sum of monomials substituted for the finite geometric factors, counting each lattice point with its multiplicity.

## The scalar denominators

Let \(N=n/\gcd(a,n)\). A proper stride gcd already gives a factor. On the continuing branch \(N=n\) or \(N=1\), the latter covering constant strides. The exact finite cyclic identity for (1) has numerator \(G_N(u(1+z)S^a)\) and scalar denominator
\[
                            d(z)=1-u^N(1+z)^N.                     \tag{2}
\]
Exponential *integer value* of \(u^N\) never has to be written.

Let \(p\) be the least prime divisor of \(n\). Since all prime divisors of \(p-1\) are less than \(p\), \(\gcd(n,p-1)=1\). Hence \(u^N=1\bmod p\) forces \(u=1\bmod p\). For \(u\ne1\) as an integer, first test \(\gcd(n,u-1)\). A proper gcd splits. When it is 1, test \(\gcd(n,1-u^N)\) by modular powering. It cannot be \(n\), so gives either a split or a unit constant. When \(u\equiv1\bmod n\), write exactly
\[
               1-u^N=N(1-u)c,\qquad c=G_N(u)/N\equiv1\bmod n.      \tag{3}
\]
This is immediate for \(N=1\). For \(N=n\), expand \(u^j\equiv1+j(u-1)\bmod n^2\) and use that \(n\) is odd to get \(G_n(u)\equiv n\bmod n^2\). Finally \(u=1\) as an integer gives one simple zero in (2), with leading coefficient \(-N\).

Thus for each leading scalar, all factors supported on primes dividing \(n\) occur in an explicit integer of bit length \(O(\log n+\log(2+|u|))\), or its leading scalar is a proven unit. In the first case extract the positive supported part by repeatedly dividing out the gcd of that integer with \(n\) until the remaining signed integer is a unit. This also gives the signed unit residue of the leading scalar via (3). Inputs with prime powers require no change.

## Taking the coefficient before division

Use the product of all the written denominators (2) as a common denominator, retaining repetitions. After removing the power \(z^s\) coming from the \(s\) numerically unit twists \(u=1\), write this product \(z^s D(z)\). Put \(D_0=D(0)\ne0\). The preceding calculation gives the positive \(n\)-supported part \(d\) of \(D_0\), and \(v=D_0/d\bmod n\) is a known unit. Compute the selected cyclic coefficient \(C(z)\) of the common numerator, retaining degrees \(0,\dots,s\). It is a sum of coefficients of bounded-dimensional geometric boxes times scalar denominator polynomials from the other summands. All scalar powers and Taylor polynomials are computed by binary powering. For a factor \(u=1\), computing \(d(z)/z\bmod z^{s+1}\) uses one extra Taylor coefficient.

Write \(D_i=[z^i]D\), \(C_i=[z^i]C\). The desired constant is \(B_s/D_0^{s+1}\), where the integer recurrence is
\[
           B_j=D_0^j C_j-\sum_{i=1}^j D_iD_0^{i-1}B_{j-i},
                        \qquad 0\le j\le s.                       \tag{4}
\]
Indeed \(B_j=D_0^{j+1}[z^j](C/D)\). All arithmetic in (4) needs only modulus \(M=n d^{s+1}\). The bit length of \(d\) is bounded by the sum of the bit lengths of the explicit factors in (3) and the singular leading slopes. Thus the bit length of \(M\) is polynomial, including when \(s\) grows with the written sum. The divisibility test \(d^{s+1}\mid B_s\) is exact on the residue modulo \(M\). If it holds, divide the nonnegative representative by \(d^{s+1}\), then multiply by \(v^{-s-1}\bmod n\). Otherwise the reduced denominator has a prime factor in common with \(n\).

Here are details of the finite lattice sum at this lifted precision. For one geometric product, constrain the indices to their binary boxes and impose
\[
             \sum_i a_i j_i+\text{translation}=b+ny
\]
with an extra integer \(y\). Its possible range is bounded with polynomial bit length. The weights are monomials in units of \(R=(\mathbb Z/M)[z]/(z^{s+1})\), including \(u(1+z)\). In fixed dimension use the short signed unimodular-cone generating function in the intrinsic affine lattice. This is the fixed-dimensional generating-function algorithm applied to a bounded polytope. [Barvinok and Woods, *Short rational generating functions for lattice point problems*](https://arxiv.org/abs/math/0211146)

For completeness, specialize each variable as its unit weight times \((1+t)^{w_i}\), with one common auxiliary \(t\). In intrinsic dimension \(d_1>0\), choose \(w=(1,h,\ldots,h^{d_1-1})\) with every dot product \(w\cdot e\) a unit modulo \(n\) for the finitely many primitive denominator directions \(e\). For \(B\) such directions, first try small prime divisors up to \(2+d_1(B+1)\), using the small-prime specialization below if \(n\) itself is that small. Scan \(h=0,\dots,(d_1-1)B\) with gcd guards. At any single prime divisor of \(n\) each primitive direction gives a nonzero polynomial with at most \(d_1-1\) roots. Therefore a scan containing no proper gcd must find a common unit candidate. Empty or zero-dimensional sums can be read directly.

If the preliminary prime test identifies \(n\) itself as a small prime, use a finite coefficient extension in the specialization. Find a monic irreducible of degree \(d_1\) over \(\mathbb F_n\) by enumeration and lift it monically to \(\mathbb Z/M\), writing \(Y\) for its root. This costs polynomial work because \(d_1\) is fixed and \(n\) in this branch is numerically polynomial. Replace the \(i\)-th perturbation by \(1+Y^{i-1}t\). For each primitive vector \(v\), the resulting perturbation product has linear coefficient \(\sum v_iY^{i-1}\), nonzero in the residue field and hence a unit in the extension. In (5) below take \(A\) to be one minus that perturbation product; the same calculation returns a constant in the embedded base ring.

A cone denominator in the main branch now has form \(1-\eta(1+t)^e\), with \(e\) a unit modulo \(n\) and \(\eta\in R^\times\). If \(1-\eta|_{z=0}\) is a unit modulo \(n\), the denominator is a unit series. A proper gcd gives a factor. Otherwise \(1-\eta\) belongs to the ideal \((n,z)\) of \(R\). This ideal is nilpotent of index at most \(h_0=s+2+\lceil\log_2 M\rceil\), since the primes of \(M\) all divide \(n\). Put \(A=1-(1+t)^e\), whose linear coefficient is a unit, and \(E=(\eta-1)(1+t)^e\). The exact inverse as a Laurent series over \(R\) is
\[
                      (A-E)^{-1}=A^{-1}\sum_{j=0}^{h_0-1}(E/A)^j. \tag{5}
\]
Every cone has at most \(d_1\) denominator factors, hence total pole order at most \(d_1 h_0\). Truncation through a polynomial number of coefficients suffices for its Laurent constant. The identities use only inverses of units and truncated binary powers, including negative exponents. Summing the constants specializes the original finite generating polynomial. This treats denominators that vanish modulo \(n\) while having **nonzero nilpotent** constant modulo \(M\). It extends the degree-zero specialization for marked cyclic sums to the precision needed in (4). [The single local residue and marked cyclic sums](https://github.com/sashakolpakov/wimmelbilder/blob/0e64a8d6d13c6fbd54266cc4ecad3b3afeb86536/research/2026-12-12-210920-401648Z-hourly-7f682abbac1e/a-single-local-residue-and-a-cyclic-linear-system-for-integer-factorization.md)

## A certificate for short spectral annihilators

There is a complementary spectral test for a separately written regular polynomial. Suppose \(n=pq\), \(p<q\) odd primes, and modulo \(p\) an identity \(N(S)=D(S)P(S)\) holds in the cyclic algebra. Integral Laurent polynomials suffice. Suppose that \(P(1)\ne0\), and that the vanishing order of \(D\) at 1 is less than \(p\). Supply the numerator \(N\) as \(H\) or fewer monomials after grouping exponents modulo \(n\). For a primitive \(q\)th root \(\zeta\) in characteristic \(p\), suppose \(P\) vanishes at \(H\) consecutive members of a geometric progression \(\zeta^{c+jd}\), \(0\le j<H\), \(q\nmid d\).

A proper factor is found by taking gcds with \(n\) of the grouped coefficients and the pairwise exponent differences, in \(O(H^2\operatorname{poly}(\log n))\) modular work after grouping. Indeed \(N\) cannot be the zero cyclic polynomial in characteristic \(p\), since \(S^n-1=(S^q-1)^p\) has multiplicity \(p\) at 1. Discard zero coefficients modulo \(n\). If no gcd splits, all remaining coefficients survive at \(p\), and their exponents \(b_i\) are distinct modulo \(q\). With \(h\le H\) remaining terms the first \(h\) vanishing equations for \(N\) give a Vandermonde matrix on the distinct nonzero values \(\zeta^{d b_i}\), multiplied by invertible column scalars \(\zeta^{c b_i}\). Its determinant is nonzero. This contradicts the surviving coefficients even if the denominator vanishes at some progression points.

For example, consider \(T\) written terms of at most \(k\) finite geometric factors each with only \(J\) distinct nonconstant denominator strides \(a\) in total. Clear their endpoint denominators \(1-uS^a\) as polynomial identities, reducing strides modulo \(n\) first and evaluating constant-stride sums by binary addition. On a branch with no proper stride gcd each nonconstant denominator has order at most one at 1 in characteristic \(p\). The common denominator has order at most \(kT\); trial division through \(kT\) covers the small least-prime case. Each numerator term has at most \(2^k\) choices of the geometric endpoints and at most \((kT+1)^J\) distinct exponents from the remaining denominator products, since each stride has an integer multiplicity between 0 and \(kT\). Thus \(H=T2^k(kT+1)^J\) suffices; obtain its coefficients by grouped multiplication modulo \(n\). For fixed \(k,J\) this is polynomial in the written size. A separator of **all** nonidentity \(q\)th roots satisfies the progression condition whenever \(H<q\). The native cyclic projector has this separation property. A representation of just its constant coefficient would instead be evaluated directly by the first theorem; for squarefree \(n=pq\), the inverse of that coefficient modulo \(n\) gives \(p+q\). These tests do not construct such a representation for \(n/(n-(S-1)^{2n^3})\).

One primitive point alone has different behavior. Over \(\mathbb F_5\), \(S^3+S-1\) is irreducible, and the norm of a root is 1. Its roots have order 31, yet its value at 1 is 1, and all its exponent differences are coprime to \(155=5\cdot31\). In this example low ordinary degree gives a different public test. Modulo the cubic, \(S^{155}=96+10S+100S^2\bmod155\); the gcd of its difference from 1 with 155, taken over the three coordinates, is 5.

## Numerical scope

The standard-library replay compares 1,648 coefficients with separate rational Laurent computations on six odd moduli, including prime powers. It obtains 1,448 integral answers and 200 failures of integrality, with 206 checks of genuinely cancelling nonintegral summands. Fifteen further queries on a 127-bit composite exercise the binary one-inverse path, including its singular specialization. The finite multi-inverse controls enumerate the remaining geometric indices after solving the final congruence; they do not benchmark general fixed-dimensional cone software. The other controls include 307 scalar classifications, 101 proper gcd exits, 23,172 Vandermonde exponent checks, 2,200 cleared-numerator gcds and the cubic computation above.

A separate check computed both signed cone Laurent constants for 768 translated segments over truncated rings with a nonzero nilpotent denominator constant. Formula (5) recovered all 768 direct finite sums. Retaining only its first term changed 741 answers.
