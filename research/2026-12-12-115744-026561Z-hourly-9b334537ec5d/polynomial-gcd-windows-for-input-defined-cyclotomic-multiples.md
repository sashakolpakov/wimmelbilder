# Polynomial gcd windows for input-defined cyclotomic multiples

Alexander Kolpakov — Thanksgiving 2026

Let \(n=pq\) with \(p,q\) distinct primes of comparable size. A deterministic search can combine several **partially correct polynomial congruences at the same unknown factor**. The moduli may be functions of the entire integer \(n\), including its binary expansion. The routine receives no list of successful rows, local gcds, or factorizations of auxiliary integers. For example, if \(M_1,M_2\) each have size at most \(n^4\), and almost all of \(p^2-p+1\) occurs in \(M_1\) and almost all of \(p^2+p+1\) occurs in \(M_2\), the two rows together suffice at the quarter scale. Here “almost all” permits a missing cofactor of size \(\exp(O(Q))\), with \(Q=(\ln n)^{1/4}(\ln(2+\ln n))^{3/4}\).

The linear partial-gcd window already charges shared prime powers by an lcm. The mixed-degree polynomial window already combines full congruences without enumerating their modular roots. Here each polynomial constraint can hold modulo an unknown part of its written modulus. We put the input-divisor condition inside the same lcm, optimize the multiplicities without a good-row oracle, and give a separate elementary quotient search for quadratic input policies. The lattice uses the univariate Coppersmith construction and the degree-dependent determinant from simultaneous modular equations. [Partial gcd scores in a single divisor-window lattice](https://github.com/sashakolpakov/wimmelbilder/blob/dcced784cc6a398debe5cba07bfc67cc9da9e2ff/research/2026-12-11-210935-836811Z-hourly-37bb3ab4ceef/partial-gcd-scores-in-a-single-divisor-window-lattice.md) · [Divisor windows for polynomial residue rows](https://github.com/sashakolpakov/wimmelbilder/blob/36870eab39d738d7896ddc854b207df0f7d289d4/research/2026-12-09/divisor-windows-for-polynomial-residue-rows.md) · [May and Ritzenhofen, Theorem 3](https://www.iacr.org/archive/pkc2008/49390038/49390038.pdf#page=7)

## The score and the computation

Use binary logarithms in the proof. Supply a positive integer interval \(I\subseteq[2,n-1]\), an integer block width \(W\ge2\), moduli \(M_i\ge2\), and monic integer polynomials \(G_i\) of numerical degrees \(k_i\ge1\), for \(1\le i\le r\). Include the additional row \(M_0=n,\ G_0(X)=X,\ k_0=1\). Set \(a_i=\log_2 M_i\). For a divisor \(x\in I\) of \(n\), put \(g_i=\gcd(M_i,G_i(x))\), so \(g_0=x\).

Assign each prime dividing at least one \(g_i\) to one row. For an assignment, let \(t_i\) be the logarithm of the part of \(g_i\) supported on the primes assigned to \(i\), with their full multiplicities in that row. Define
\[
 \mathcal C(x)=\max_{\rm assignments}\sum_{i=0}^r\frac{t_i^2}{k_i a_i}.                 \tag{1}
\]
This is the optimized score for the determinant bound below. In particular, if the \(g_i\) are pairwise coprime, use all of them to get the additive sum with \(t_i=\log_2 g_i\). An assignment is only used in the proof.

**Window theorem.** The algorithm lists verified proper divisors, including every \(x\in I\) for which \(\mathcal C(x)\ge\log_2 W+8\). Its bit work is bounded by
\[
 O(1+|I|/W)\,\prod_{i=0}^r(1+B_i)\ \operatorname{poly}(S),
 \qquad B_i=\left\lceil\sqrt{(r+1)\operatorname{bitlen}(M_i)/k_i}\right\rceil .       \tag{2}
\]
Here \(S\) includes all coefficient bit lengths, numerical degrees, the interval, width, and the moduli. Integer square roots and comparisons compute each ceiling. This bound includes unsuccessful profiles and blocks. There is a polynomial cost per block for fixed \(r\); growing row counts incur the displayed profile cost.

For a block start \(c\) put \(z=x-c\). Take the dimension \(m=16(10+\sum_i k_i\operatorname{bitlen}(M_i))^2\). Try each profile
\[
 \lambda_i=\frac{j_i}{k_iB_i},\quad 0\le j_i\le B_i,\qquad v_i=\lfloor m\lambda_i\rfloor .
\]
In the degree-below-\(m\) polynomials impose membership in \((M_i,G_i(c+Z))^{v_i}\) for all \(i\). In the monic-base expansion \(\sum_j A_j(Z)G_i(c+Z)^j\), \(\deg A_j<k_i\), require every coefficient of \(A_j\) to be divisible by \(M_i^{(v_i-j)_+}\). These linear constraints are computable by integer division by a monic polynomial. The basis \(Z^eG_i(c+Z)^j\), \(0\le e<k_i\), ordered by degree and truncated below \(m\), is unitriangular. Since \(k_iv_i\le m\), this row's index is exactly \(M_i^{k_iv_i(v_i+1)/2}\). The full intersection has index at most the product of the indices. Hermite or Smith form computes it even if the moduli overlap. All input matrix entries have polynomial bit length in \(S\): degrees are below \(m\), and translation, powers and modulus exponents grow at most polynomially in the written parameters.

For any assigned prime power, evaluating at \(z\) gives divisibility by its \(v_i\)-th power in row \(i\). Thus an intersection polynomial at \(z\) is divisible by \(\operatorname{lcm}_i(g_i^{v_i})\) and hence by an integer of log size \(\sum_i v_i t_i\). For arbitrary nonnegative weights \(w_i\), the weighted logarithmic lcm is \(\sum_\ell\max_i w_i v_\ell(g_i)\log_2\ell=\max_{\rm assignments}\sum_i w_i t_i\). Maximizing twice the latter expression minus \(\sum_i k_i a_i w_i^2\) gives (1) by completing the square for each assignment. The optimizing weights for a maximizing assignment are \(w_i^*=t_i/(k_i a_i)\), in \([0,1/k_i]\).

Take a grid point within \(1/(k_iB_i)\) of each \(w_i^*\). With \(w_i=v_i/m\), the rounding and \(B_i\) bounds give
\[
 \sum_i k_i a_i(w_i-w_i^*)^2\le 2\sum_i a_i/(k_i B_i^2)+2\sum_i k_i a_i/m^2\le3.
\]
Scale coefficient \(j\) by \(W^j\). LLL and Cauchy–Schwarz give a nonzero polynomial \(P\) with
\[
 \log_2 |P(z)|\le \tfrac12\log_2 m+(m-1)/4+(m-1)\log_2 W/2
                    +\sum_i k_i a_i v_i(v_i+1)/(2m)
\]
whenever the value is nonzero. Subtract \(\sum_i v_i t_i\). The result is at most
\[
 \tfrac12\log_2 m+(m-1)/4+\tfrac m2(\log_2 W-\mathcal C(x)+3)+\tfrac12\sum_i a_i,
\]
which is negative under the theorem's hypothesis. Therefore \(P(z)=0\) over the integers. Factor \(P\) over the rationals and test its integral roots in the block by division of \(n\). The algorithm uses the same width for every multiplicity profile, including the all-zero one.

## Balanced operands and input-defined rows

Put \(X=\sqrt n\) and assume \(p\in[cX,CX]\), with fixed balance constants. The native row alone gives \((\log_2 p)^2/\log_2 n=\tfrac12\log_2 X+O(1)\). For shared support a convenient computable bound is
\[
 R_{ij}=\gcd(M_i,M_j,|\operatorname{Res}(G_i,G_j)|),\quad
 \mathcal C(p)\ \ge\ \sum_{i=0}^r\frac{(\log_2 g_i)^2}{k_i a_i}
                          -2\sum_{0\le i<j\le r}\log_2 R_{ij}.                     \tag{3}
\]
The integer resultant is a polynomial combination of the two monic rows, including after specialization at \(p\); a zero resultant gives the ordinary modulus gcd in this bound. Use the unpenalized weights \(w_i=\log_2 g_i/(k_i a_i)\le1\). At each prime the sum of the weighted valuations exceeds their maximum by at most the sum of the pairwise minima. Each minimum is bounded by the common unweighted valuation and therefore charged to the corresponding \(R_{ij}\). Equation (1) makes no degree or resultant-size assumption beyond the input accounting of (2).

For fixed pairwise coprime polynomials \(G_1,\ldots,G_r\) with \(G_i(0)\ne0\), the last loss is \(O(1)\). It is \(O(Q)\) for fixed row count and degrees with nonzero resultants of size \(\exp(O(Q))\), including the resultants with row zero. Under that latter bound, for any positive public \(M_i\le n^{d_i}\exp(O(Q))\), if
\[
 \log_2 g_i\ge k_i\log_2 X-O(Q)
 \quad\hbox{and}\quad \sum_{i=1}^r k_i/d_i\ge1,                                  \tag{4}
\]
then \(\mathcal C(p)\ge\log_2 X-O(Q)\). The \(d_i>0\) are fixed size bounds; the \(M_i\) may be supplied directly or computed from \(n\). Cover the balanced interval by width \(X\exp(-C_0Q)\) blocks for a sufficiently large constant \(C_0\), taking an integer width or directly checking small inputs. This proves deterministic quarter-scale recovery including equality in (4), provided computation of the written inputs fits the budget. When the implicit deficit constant is unspecified, use successively smaller widths with geometrically increasing numbers of blocks and verified termination on the promised input. A fixed time cap requires a deficit bound. For growing designs (1) and (2) expose the cost of profile selection, overlaps and the written data.

An elementary special case avoids LLL. Suppose \(G(P)=P^2+jP+1,\ j\in\{-1,0,1\}\), and \(F(n)=a n^2+b n+c_0\) with \(a\ne0\). For \(1/2\le q/p\le2\), let \(D\) be the allowed bound on \(u=G(p)/\gcd(G(p),F(n))\). Then
\[
 p^{-2}F(pq)\equiv R(p,q)=a q^2-b(p+j)q+c_0(jp+j^2-1)\pmod{G(p)}.                \tag{5}
\]
Indeed \(p^{-1}\equiv-p-j\) and \(p^{-2}\equiv jp+j^2-1\). Consequently \(uR(p,q)=vG(p)\) for some \(|v|\le8u(|a|+|b|+|c_0|)\). Try all such ratios for \(1\le u\le D\), in reduced form if desired. Substituting \(q=n/P\) and multiplying by \(P^2\) gives a polynomial of degree at most four with nonzero constant coefficient \(ua n^2\). Check every integral root by division of \(n\). This gives a deterministic \(O(D^2(1+|a|+|b|+|c_0|))\)-trial procedure, each trial polynomial in the written lengths. The reduced-height identity permits the search even when \(|F(n)|\) is of order \(n^2\). A native cubic norm-one order is one motivation for testing \(G(P)=P^2+P+1\).

For fixed-degree primitive exponent policies \(M_i=|F_i(n)|\ne0\) of coefficient heights \(\exp(O(Q))\), the substantial gcds in (4) are a restricted input condition. Fix \(p\) in a balanced prime interval of scale \(X\) and a monic positive-degree \(G\) of fixed degree with coefficients bounded in magnitude by \(\exp(O(Q))\) and \(G(0)\ne0\). For large \(X\), \(G(p)\ne0\), \(p\nmid G(p)\), and \(G(p)\) has \(X^{o(1)}\) divisors. For \(d=\deg F\ge1\), primitivity and multiplicativity of the nonarchimedean Gauss norm give, on \(\mathbb Z_\ell\), the identity \(|F(y)|_\ell=\prod_{|\alpha|_\ell\le1}|y-\alpha|_\ell\), with roots counted with multiplicity. Indeed the product of the leading coefficient's norm and the norms of the nonintegral roots is the Gauss norm \(1\). If \(\ell^e\mid F(y)\), \(y\) is within \(\ell^{-e/d}\) of at least one of the integral algebraic roots. Any two integers in such a ball agree modulo \(\ell^{\lceil e/d\rceil}\). For \(h\mid G(p)\), the condition \(h\mid F(pq)\) restricts \(q\) to at most \(d^{\omega(h)}\) classes modulo \(\prod_{\ell^e\parallel h}\ell^{\lceil e/d\rceil}\ge h^{1/d}\). Counting integers per class and using the prime number theorem for an independent prime in an interval of length comparable to \(X\) gives probability at most \(X^{-\min(\epsilon/d,1)+o(1)}\) that \(\gcd(G(p),F(n))\ge X^\epsilon\), by summing over \(h\). This holds for fixed \(\epsilon>0\), including repeated factors of \(F\). A content of size \(\exp(O(Q))\) or a predeclared menu of \(\exp(O(Q))\) bounded-degree policies changes only the \(o(1)\) exponent. Arbitrary integer computations of \(M_i\) from \(n\) lie outside this estimate. [Related population bounds for polynomial exponent banks](https://github.com/sashakolpakov/wimmelbilder/blob/cced42c6526555d1f2daee6a180720776b7072d0/research/2026-12-12-024043-561416Z-hourly-e7654c0c8259/polynomial-exponent-banks-and-cyclotomic-orders-at-balanced-primes.md)

## Reproducible arithmetic

The three direct-exit fixtures were selected after an exploratory search. Using only their public integers and specified policies, (5) recovered \(191\) from \(71243\) with cyclotomic index \(3\) and missing-cofactor budget \(13\), \(2861\) from \(9901921\) with index \(4\) and budget \(41\), and \(1297\) from \(2092061\) with index \(6\) and budget \(43\). The test used \(F=G=\Phi_j\) with these indices. All 1,404 ordered small-prime and ordered quadratic-index congruences agreed with direct modular arithmetic.

On \(n=3713\), take \(M_1=n-5,\ G_1(X)=X^2-X+1\) and \(M_2=n+8,\ G_2(X)=X^2+X+1\). Their individual gains at \(p=47\) were 2.885233 and 1.482684 bits. Each is below \(\log_2(n)/4=2.964592\); their sum is 4.367917. This pair was selected by grading the finite census with known factors. For the selected inputs a factor-blind, degree-below-eight integer lattice search covered the balanced interval and found \(47\). A supplementary run given just \(n=3713\) generated all 48 public rows and tried pairs in a fixed order. It first returned \(47\) on pair 14 after 756 block/profile calls, with shifts \(-8,+8\). These small controls can return divisors outside the sufficient window bound. On a separate overlapping-modulus block at \(n=35\), the dual-lattice intersection, index and all monic-base divisibility checks passed and the search returned no root. The equality endpoint follows from the dimension and width estimates above.
