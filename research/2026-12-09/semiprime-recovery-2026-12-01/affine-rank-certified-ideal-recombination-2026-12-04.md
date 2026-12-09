# Exact recombination in the affine rank of a supplied ideal pool

The certified-cone minimum can be computed in the affine rank of the relations instead of the number of ideals in the pool. Given the written input below, the deterministic cost is
\[
\exp(O(r\log(r+2)))\operatorname{poly}(L),
\]
where \(r\) is the affine rank and \(L\) is the full binary input length. The norm-one endpoint can be decided in polynomial written work at any rank. This uses the existing ideal refinement and keeps its exact certificates. It adds no source probability estimate.

## Input and scope

Let \(\mathcal O\) be a written order, and let \(K_0,\ldots,K_{q-1}\) be integral invertible ideals in HNF. Use the refinement of [certified block reduction, §1](../wimmelbilder/notes/certified-block-ideal-reduction.md) to represent them as
\[
K_i=\prod_{j=1}^s B_j^{E_{ji}},\qquad E_{ji}\ge0,
\]
with integral invertible proper basis ideals \(B_j\). Norms are determinants of the HNFs. Given only the HNFs, the operations of §1 that build the matrix still work: sums, invertibility tests, quotients, merging, and exponent updates do not consume any rational prime-factor list. Their original decreasing log-norm potential bounds all successful refinements, and the same polynomial scan bound pays the failed tests. The output here includes exact norms and HNFs.

Alternatively, use the already acquired [factor-free ideal matrix, §2](../wimmelbilder/notes/factor-free-ideal-and-norm-point-reduction.md) in its accepted overorder. In that case all results below refer to the extended ideals. A norm-one certificate in that overorder need not hold in the original order.

The problem is to minimize the integer norm of \(\prod_iK_i^{e_i}\) over signed integer vectors \(e\) with
\[
\sum_i e_i=1,\qquad Ee\ge0.
\]
The candidate \(e=(1,0,\ldots,0)\) is a baseline. The certified cone can be a proper subset of the integral combinations in a fixed nonmaximal order.

## Exact image lattice

Write \(v_i=E_{\bullet i}\), \(D=[v_1-v_0\ \cdots\ v_{q-1}-v_0]\), and \(r=\operatorname{rank}_{\mathbb Q}D\). The attainable valuation vectors with coefficient sum one are exactly
\[
\mathcal V=v_0+D\mathbb Z^{q-1}.
\]
Compute a basis matrix \(U\in\mathbb Z^{s\times r}\) of \(D\mathbb Z^{q-1}\), with its lift \(T\in\mathbb Z^{(q-1)\times r}\) satisfying \(DT=U\). Polynomial integer normal-form algorithms furnish both matrices. One can project onto any set of \(r\) independent rows of \(D\), compute the column Hermite basis and its lifts there, and apply those lifts to \(D\). The projection is injective on the rational column space, so this recovers the exact lattice even when the lattice has proper index in its saturation. [Kannan and Bachem, polynomial Smith and Hermite normal forms](https://doi.org/10.1137/0208040)

Each attainable \(v\) has a unique coordinate \(z\in\mathbb Z^r\) with \(v=v_0+Uz\). Recover the witness by setting \((e_1,\ldots,e_{q-1})^t=Tz\) and \(e_0=1-\sum_{i>0}e_i\). There is no numerical exponent bound in this parametrization. The output witness is a binary integer vector of polynomial encoding length. No expansion of signed field-element powers is part of the algorithm.

## Exact norm minimization

Put \(\rho=\max(1,\operatorname{bitlength}\operatorname{Nm}(K_0))\) and \(b_j=\operatorname{Nm}(B_j)\ge2\). The optimum is at most the baseline norm, which is below \(2^\rho\). Thus the constraints
\[
0\le v_0+Uz\le\rho\mathbf1
\]
contain an optimum and are genuine sufficient integrality certificates. When \(r=0\), the baseline is the only attainable valuation vector. Otherwise, the box bounds every real coordinate of \(z\) by a number of polynomial bit length: invert any nonsingular \(r\times r\) row minor of \(U\) and apply it to the corresponding entries of \(v-v_0\), all between \(-\rho\) and \(\rho\).

Choose a common dyadic denominator and rational numbers \(\ell_j\) satisfying
\[
|\ell_j-\log_2 b_j|\le\frac{2^{-\rho-4}}{\max(1,s)\rho}.
\]
The series for \(\log\) on \([1,2]\), with the dyadic part split off, gives these approximations in polynomial bit work. The parameter \(\rho\) is bounded by the written HNF input length up to a polynomial factor. The rational objective \(\ell\cdot(v_0+Uz)\) differs from the logarithm of the actual integer norm by at most \(2^{-\rho-4}\) on the whole box. If the minimum integer norm is \(M<2^\rho\), every larger integer norm has log gap at least \(\log_2(1+1/M)\ge 1/(2M)>2^{-\rho-1}\). Hence every minimizer of the rational objective has the exact minimum integer norm. The gap argument does not require the norm of each nonoptimal candidate to be below \(2^\rho\).

After clearing the objective denominator the objective values have polynomial bit length. Binary search calls bounded integer programming feasibility in the \(r\) variables. If the feasibility implementation supplies only a yes/no decision, fix the coordinates one by one by binary search within their proved bounds to recover an integer optimizer. Both searches take polynomially many calls. The dimension-dependent cost bound comes from the standard Kannan integer programming algorithm. [Kannan, *Minkowski’s Convex Body Theorem and Integer Programming*](https://doi.org/10.1287/moor.12.3.415)

Return the original witness and the HNF of \(\prod_j B_j^{v_j}\) for the resulting \(v\). All these exponents are nonnegative and at most \(\rho\). Each intermediate product in reconstruction has norm at most the chosen minimum, so HNF reconstruction takes polynomial written work. The number of columns enters only the polynomial factor. The bound does not charge a search over subsets of the columns.

## Norm one at arbitrary rank

Norm one in the cone means exactly \(v=0\), so test \(-v_0\in D\mathbb Z^{q-1}\) by Hermite membership and use the same lift to produce a witness. No integer programming call is needed. Equivalently, compute an integral kernel basis of \(E\) and take the gcd of the coefficient sums of that basis. The target exists precisely when this gcd is one.

For a pairwise comaximal proper invertible basis, its already proved faithfulness makes the norm-one test complete for signed ideal identities in the chosen order. A terminal matrix from fixed-order refinement need not have this property. In \(\mathbb Z[8i]\), take \(K_0=4\mathcal O\) and \(K_1=8i\mathcal O\). Their sum \(H=(4,8i)\) has \((\mathcal O:H)=\mathbb Z[2i]\) and \(H(\mathcal O:H)=H\neq\mathcal O\), so the fixed-order refinement stops at the identity exponent matrix. Yet \(K_0^3K_1^{-2}=\mathcal O\) with coefficient sum one. That relation is outside the certified cone.

## Quarter-scale consequence and remaining arithmetic

For \(n=\operatorname{bitlength}(N)\), put \(Q_n=n^{1/4}(\log(n+2))^{3/4}\). A supplied whole pool of written length \(\exp(O(Q_n))\) can now be minimized in the quarter budget whenever its affine rank satisfies \(r\log(r+2)=O(Q_n)\). The norm-one test fits that budget at any rank. This reduces the worst-case computation on such supplied pools and removes residual norm factorization from this optimization interface. If a later worker requires the prime-factor lists, their acquisition remains a separate cost.

There is an exact size range in which the existing short ideal probes also pay for those lists. In the original anchor field the degree \(D_0\) and the logarithm \(h\) of the coefficient height satisfy \(D_0=\Theta(\sqrt n)\) and \(h=O(\sqrt n)\). Section 6 of the [short lattice probe](../wimmelbilder/notes/short-lattice-ideal-probes.md) gives a norm bit bound of order
\[
\sqrt{D_0(D_0+2h)\log_2 S}+(D_0+2h)+D_0\log_2(BD_0),
\]
where \(S\) is the input ideal norm and \(B\) the coefficient box parameter. In particular, \(\log_2 S=O(\sqrt{n\log n})\) and \(\log_2 B=O((n\log n)^{1/4})\) give child bit length \(s_0=O(n^{3/4}(\log n)^{1/4})\), with the probe's degree and literal norm guards retained. The exact log power matters because \(s_0^{1/3}(\log(s_0+2))^{2/3}=O(Q_n)\). Thus the existing complete \(L[1/3]\) theorem, with its retained inputs, can pay for a fully factored residual at this size. For a fixed cap of \(\exp(O(Q_n))\) adaptive probe positions with these uniform bounds, conditioning on the history immediately before each reached child call gives quarter-scale total expected work over all positions. This calculation pays the probe and child calls, including rejected outputs. It supplies no cap on the number of positions needed to obtain a norm drop.

This callback calculation starts with an already eligible retained ideal. The original anchor half-ideal itself has index \(Nz\ge N\), which is outside the stated input size range. The dimension of the probe's coefficient space also gives no general bound on the affine rank of the ideal exponent vectors. For instance, principal ideals generated by distinct rational primes lie on one coefficient line in a number field, while the corresponding exponent columns in their comaximal basis have affine rank \(q-1\).

No current source bound in this note ensures that a useful retained state enters the required range or that the pool has low affine rank, a smaller representative, or a norm-one endpoint with sufficient probability. This subroutine alone does not yield a complete \(L_N[1/4]\) factoring bound.
