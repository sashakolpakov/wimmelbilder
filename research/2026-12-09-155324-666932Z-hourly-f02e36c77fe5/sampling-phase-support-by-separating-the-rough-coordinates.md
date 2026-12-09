# Sampling phase support by separating the rough coordinates

Let \(n>1\) be odd, \(r\ge1\), and \(e_n(z)=\exp(2\pi i z/n)\). Supply \(S\ge1\) affine quadratic polynomials \(P_j\) on \((\mathbb Z/n)^r\) and Gaussian-rational coefficients \(a_j\), and set \(H(x)=\sum_j a_j e_n(P_j(x))\). Support means the set of inputs with \(H(x)\ne0\). Trial division through \(64S^2\) gives \(n=bM\), where \(b\) contains the full powers of the primes found, and \((b,M)=1\). Write \(k=\omega(b)\).

On nonempty support, its uniform law is obtained by conditioning a product law whose rejection probability is less than \(1/64\). Its \(M\)-component before rejection is uniform in every rank. For \(r=1\) the entire product law can be sampled in \((1+4S^2)^k\operatorname{poly}(\text{input length})\) expected bit work, including the decision of emptiness. The factorization of \(M\) is unnecessary. The general support sampler gives a complementary bound in terms of \(S\) alone. [A support bound and a uniform sampler for sums of quadratic phases](support-bounds-for-sums-of-quadratic-phases.md)

## A product law close to uniform support

Write \(x=(x_b,x_M)\) in CRT coordinates. The additive character \(e_n(P_j(x))\) factors with exponents \(f_j=m_bP_j\bmod b\) and \(g_j=m_MP_j\bmod M\), where \(m_b=M^{-1}\bmod b\) and \(m_M=b^{-1}\bmod M\). On a modulus-one component use the constant phase one. Group indices by their full formal polynomial \(g_j\), including constant terms and collecting equal monomials modulo \(M\). Write \(g_G\) for the common polynomial of a group \(G\), let \(s\le S\) be the number of groups, and put
\[
 h_G(x_b)=\sum_{j\in G}a_j e_b(f_j(x_b)),\qquad
 A=\{x_b:\text{some }h_G(x_b)\ne0\}.
\]
Then \(H(x)=\sum_G h_G(x_b)e_M(g_G(x_M))\), so its support is contained in \(A\times(\mathbb Z/M)^r\).

For \(M>1\) let \(p_0\) be its least prime divisor. At a uniform \(x_M\), the probability of any collision between the \(s\) rough polynomial values is at most \(\eta=s(s-1)/p_0\). Indeed, for each pair divide the difference polynomial and \(M\) by the gcd of \(M\) with all its coefficients. The reduced modulus exceeds one, and modulo any prime dividing it the reduced polynomial is nonzero of degree at most two. A collision therefore has probability at most \(2/p_0\) by the finite-field polynomial zero bound. Summing over pairs proves the estimate.

On the complement of those collisions, the \(s\) rough roots are linearly independent over \(\mathbb Q(i,\zeta_b)\). Each \(t=1,\ldots,s\) is coprime to \(M\). The automorphism with exponent \(t\bmod M\) and \(1\bmod 4b\) sends each rough root to its \(t\)-th power while fixing the coefficients \(h_G(x_b)\). Applying these automorphisms to any vanishing relation gives an invertible Vandermonde system. Thus for every \(x_b\in A\) the conditional probability under uniform \(x_M\) of \(H(x)\ne0\) is at least \(1-\eta\). For \(M=1\) set \(\eta=0\). The unique group has coefficient \(H(x_b)\). In both cases \(\eta<1/64\). [Rough-cofactor independence and exact affine phase identity testing](identity-testing-and-witnesses-for-affine-quadratic-phase-sums.md)

It follows that empty support is equivalent to \(A=\varnothing\). Otherwise let \(\nu=\operatorname{Unif}(A)\otimes\operatorname{Unif}((\mathbb Z/M)^r)\), let \(E=\{x:H(x)\ne0\}\), and denote the uniform law on \(E\) by \(\mu\). Since \(\nu\) assigns equal masses on its whole product set,
\[
       \mu=\nu(\,\cdot\mid E),\qquad
       d_{\rm TV}(\mu,\nu)=\nu(E^{\rm c})\le\eta .
\]
The equality follows by summing the lost mass on \(E^{\rm c}\) and the corresponding gain on \(E\). In particular the \(M\)-marginal of \(\mu\) is within \(\eta\) of uniform. An exact sampler for \(A\) now supplies \(\mu\) by fresh product proposals and an exact pointwise phase zero test, with at most \(64/63\) proposals in expectation.

## Sampling the small component in one variable

Assume \(r=1\). For \(D=p^e\parallel b\), partition its cyclic grid by testing each pair of indices within a group \(G\) for equality at two precisions,
\[
        f_i(x)-f_j(x)\equiv0\bmod p^{e-1},\qquad
        f_i(x)-f_j(x)\equiv0\bmod p^e .
\]
For each of the two precisions the roots of a univariate quadratic congruence form at most two balls, meaning residue classes modulo a power of \(p\). Precision zero gives the entire grid. At positive precision strip common coefficient powers of \(p\). A unit quadratic coefficient reduces the problem by square completion to a square-root congruence with either zero, one or two balls. With a nonunit quadratic coefficient, a unit linear coefficient gives one simple Hensel lift, and a remaining unit constant with nonunit linear coefficient gives none. In this application \(p\le64S^2\), so all required roots in the residue field can also be found deterministically by scanning its elements. [Computing collision sets at both precisions](counting-the-support-of-univariate-quadratic-phases-at-a-prime-power.md#computing-the-collision-sets)

There are at most \(4\binom S2\) proper balls before deduplication at each \(D\). Adjoin the whole grid. Distinct balls are nested or disjoint. From each listed ball remove its maximal proper listed subballs and discard empty remainders. This gives at most \(1+4\binom S2\le1+4S^2\) cells in which all the predicates are constant. Cardinalities are differences of ball sizes. To draw uniformly inside any cell, order residues by reversing their \(e\) base-\(p\) digits, including leading zeros. Every ball becomes an ordinary integer interval. Deleting the disjoint child intervals gives an explicit list of intervals in which a uniform rank can be located by exact lengths. Reversing digits returns the residue. This costs polynomial bit work even for a singleton cell.

For a fixed \(x_b\), the test \(h_G(x_b)\ne0\) is constant on each product of these local cells. To verify this define \(R_D(c)\) by
\[
 R_D(c)=
 \frac{p^e{\bf1}_{p^e\mid c}-p^{e-1}{\bf1}_{p^{e-1}\mid c}}{\varphi(D)} .
\]
It is the mean of \(e_D(uc)\) over the units \(u\bmod D\) and is unchanged by unit scaling of \(c\). Averaging the squared modulus of \(h_G(x_b)\) over its Galois conjugations fixing \(\mathbb Q(i)\) gives the exact rational number
\[
             \sum_{i,j\in G}a_i\overline{a_j}
                 \prod_{D\parallel b} R_D(f_i(x_D)-f_j(x_D)).
\]
Here and below \(D\parallel b\) in a product denotes the whole prime-power components. CRT gives the formula, since local unit averages are independent and absorb the CRT multipliers. The number is nonnegative and vanishes exactly when \(h_G(x_b)=0\). Only the two displayed predicates enter each factor. Denominators from the local factors divide \(\varphi(b)\) after multiplication over \(D\), and the given coefficients can be cleared before this computation.

Enumerate the product cells, keeping those on which at least one group has a positive test. Their exact integer sizes are products of the local cell sizes. Summation decides whether \(A\) is empty and gives \(|A|\). Otherwise choose a retained cell proportionally to its size, then draw each coordinate uniformly in its local cell and combine by CRT. This produces \(\operatorname{Unif}(A)\) with the claimed \((1+4S^2)^k\) bound on the number of products inspected. For \(b=1\) there is a single empty product of size one. When \(M>1\) the exact count obtained in this step is the small-coordinate count \(|A|\). The final rejection handles the possibly colliding rough sites.

## A consequence for a replica lag in any rank

Let \(W_n=2(J_1-J_2)\bmod n\) be the globally normalized all-low lag at replica power one. Its CRT description uses independent \(\delta_D\bmod D\) over the whole prime powers of \(n\) with
\[
 W_n=\sum_{D\parallel n}(n/D)\delta_D\bmod n,\qquad
 \mathbb E e_D(a\delta_D)=
 \begin{cases}
  1,&a=0\bmod D,\\
  1/4,&a=\pm1\bmod D,\\
  0,&\text{otherwise}.
 \end{cases}
\]
In particular \(b^{-1}W_n\bmod M\) has the law of \(W_M\). Components dividing \(b\) drop out, and for \(D\parallel M\) the multiplier reduces to \(M/D\). [All-low replica characteristics](all-low-replicas-and-their-folded-binomial-characteristics.md#exact-aliases-and-the-unit-subtraction) · [The related weighted affine quadratic lift](extracting-a-factor-from-an-affine-quadratic-lift-of-a-replica-lag.md#fourier-coefficients-preserved-by-removing-known-primes)

Suppose \(x\) is uniform on the nonempty support of \(H\) in any rank and \(Q_0(x)\bmod n\), for one fixed affine quadratic polynomial \(Q_0\), has total variation distance at most \(1/50\) from \(W_n\). Then **every prime divisor of \(n\) is at most \(64S^2\)**. Trial division through that bound therefore gives the complete factorization.

Indeed, if \(M>1\), the reduced readout \(Q=b^{-1}Q_0\bmod M\) depends only on \(x_M\). Under uniform \(x_M\) it is within \(1/50+\eta\) of \(W_M\) by the product comparison and contraction of total variation. Choose any \(D\parallel M\) and the frequency \(a=1\bmod D,\ 0\bmod M/D\). The preceding CRT law gives \(\mathbb E e_M(aW_M)=1/4\). The uniform average of \(e_M(aQ(x_M))\) has magnitude either one or at most \(p_0^{-1/2}\). A nonconstant pure linear phase has mean zero. If its symmetric quadratic matrix \(B\) is nonzero modulo \(M\), orthogonality after differencing bounds the squared magnitude by \(1/|\operatorname{im}(2B)|\le1/p_0\). A constant phase has magnitude one. Since \(p_0>64S^2\), the two ranges are separated from \(1/4\) by at least \(1/8\), whereas total variation bounds the difference of characteristic values by \(2(1/50+1/64)<1/8\). This contradiction proves the assertion.

The product comparison, cell sampler and fixed-output consequence were developed with ROOT. The conclusion uses a uniform law on nonzero sites and a single fixed polynomial readout throughout the support.
