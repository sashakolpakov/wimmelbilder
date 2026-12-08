# Weighted residue tags on APR grids

Independent naming tags of different prime orders can describe one weighted product of the input primes. Its support does not have to match across the tags. Gauss sums supply explicit columns for the corresponding prime-order residues on the original squarefree APR grids. The steps below construct these columns and price the remaining tag extensions.

## Weighted products and the grids 5, 7 and 13

Write \(N=\prod_{\ell\mid N}\ell^{e_\ell}\) and take representatives \(0\le c_\ell<m\). Put \(S=\prod\ell^{c_\ell}\). Given exact \(S\), remove the highest power of \(N\) dividing it. The result \(T\) has a proper gcd with \(N\) whenever \(T>1\), because a prime of \(T\) divides \(N\) and \(N\nmid T\). The only exceptions are \(S=N^j\), including \(S=1\). There are exactly \(1+\lfloor(m-1)/\max e_\ell\rfloor\) such vectors. For a uniform vector, the failure probability is at most \(m^{1-r}\), where \(r\) is the number of distinct input primes.

For \(m=6\), combine the quadratic local exponents and cubic local exponents by CRT. With the supplied columns at 5, 7 and 13, this gives \(S^2\bmod5\), \(S^2\bmod7\), and both \(S^4,S^6\bmod13\). At 13 their quotient gives \(S^2\bmod13\). The cubic reciprocity identities hold for the weighted product even when the quadratic and cubic supports differ. Grid primes dividing \(N\) can be handled by gcd before using the unit classes. [Cubic columns and reciprocity](cubic-naming-tables-and-reciprocity-grids.md)

With fixed independent basis tags, guessing the missing column values independently on these grids gives \(2\cdot3\cdot2\cdot3=36\) extensions. Each assignment gives a different triple of unit-square residues, and there are exactly 36 such triples. Hence this enumeration by itself furnishes the full public possibility set. A certificate that singles out the extension would add information.

## A Gauss-sum column for a prime order

Fix a prime \(d\mid B-1\) for an auxiliary prime \(B\), and assume \(\gcd(dB,N)=1\). Let \(K=\mathbb Q(\zeta_d)\). For any unit at the primes of \(K\) over \(\ell\mid N\), define \(\Xi_{\ell,d}(x)=\prod_{\mathfrak p\mid\ell}(x/\mathfrak p)_d\). The symbol is represented in the common roots \(\mu_d\subset K\) using the usual norm exponent. Choose a public order-\(d\) character \(\chi\) of \(\mathbb F_B^*\). In \(\mathbb Q(\zeta_d,\zeta_B)\), form
\[
 G=\sum_{u\in\mathbb F_B^*}\chi(u)^{-1}\zeta_B^u,\qquad J=G^d.
\]
The automorphism taking \(\zeta_B\) to \(\zeta_B^t\) and fixing \(K\) multiplies \(G\) by \(\chi(t)\), so \(J\) is integral in \(K\). The usual Gauss-sum identity \(G\bar G=B\) gives \(J\bar J=B^d\), making \(J\) a unit wherever \(B\) is a unit.

If \(f\) is the order of \(\ell\) modulo \(d\), the residue field at each prime \(\mathfrak p\) of \(K\) over \(\ell\) has size \(\ell^f\). In the residue field of an extension prime, raising \(G\) to \(\ell^f\) acts on \(\zeta_B\) as the automorphism just described and fixes \(\zeta_d\). Thus \(G^{\ell^f-1}=\chi(\ell)^f\) there. This evaluates \((J/\mathfrak p)_d\) by raising \(J\) to \((\ell^f-1)/d\). There are \((d-1)/f\) primes in this product, so
\[
 \Xi_{\ell,d}(J)=\chi(\ell)^{d-1}=\chi(\ell)^{-1}.
\]
The factor \(d-1\) is essential. The argument includes \(d=2\), where \(K=\mathbb Q\) and inversion is trivial. It does not carry over unchanged to prime powers, as \(\varphi(d)\) would then fail to be a unit modulo \(d\). The definitions and Gauss construction agree with the original APR setup. [APR, §5](https://math.dartmouth.edu/~carlp/PDF/paper37.pdf#page=22) · [Power-symbol normalization](https://public.websites.umich.edu/~asnowden/teaching/2019/776/cft-04.pdf#page=3)

The column \(J\bmod N\) is computable in polynomial bit work in the numerical \(d,B\) and in \(\log N\). Evaluate the explicit sum and its power in the two cyclotomic coefficient bases and retain the constant \(\zeta_B\)-coefficient, since the exact power lies in \(K\). A generator of \(\mathbb F_B^*\) and its character table can be obtained by exhaustive small-field computation in polynomial time in \(B\). The fact that \(J\) is a public unit supplies a table column without first knowing any of its local exponents.

## A kernel sampler for the prime-order columns

Work in \(A_d=(\mathbb Z/N)[\zeta_d]\). Choose a generator \(a\) of \((\mathbb Z/d)^*\) and let \(\sigma_a\) take \(\zeta_d\) to \(\zeta_d^a\). For independent uniform units \(u,v\), the image of
\[
 (u,v)\longmapsto u^d\sigma_a(v)v^{-a}
\]
is the joint kernel of the \(\Xi_{\ell,d}\). At each \(\ell\), the individual residue exponent rows are uniform in \(\mathbf F_d^{(d-1)/f}\). The automorphism acts on these rows as multiplication by \(a\) followed by a cyclic permutation of the primes over \(\ell\). Its difference with multiplication by \(a\) has image the sum-zero subspace. The \(d\)-th powers supply the kernel of the individual exponent rows, including all principal units at higher powers of \(\ell\). Thus the image is exactly the declared kernel, and uniform input gives uniform output by the homomorphism law. For \(d=2\) this is the ordinary square-unit sampler.

Units can be sampled by testing that their multiplication determinant is coprime to \(N\). The unit density at \(\ell\) is \((1-\ell^{-f})^{(d-1)/f}\). The logarithm of its reciprocal is at most \((d-1)/(f(\ell^f-1))\). Grouping primes with a given \(f\), the integers \(\ell^f-1\) are distinct positive multiples of \(d\), so their contribution is at most \(H_r/f\), with \(H_j=\sum_{i=1}^j1/i\). Summing over \(f\mid d-1\) bounds the logarithmic reciprocal density by \(H_rH_{d-1}\). This verifies affordable rejection uniformly in \(N\) for the APR-sized levels below. The norm determinant and ring operations have polynomial bit cost in \(d,\log N\).

Using \(r\) independent ring columns as a basis, full row rank has probability \(\prod_{i=1}^r(1-d^{-i})\). Conditional on this event, a uniform basis tag selects a uniform exponent vector modulo \(d\). Across different prime orders, independent uniform tags give a uniform vector modulo their product, so no common support restriction enters. The rank conditions of all these independent tables have joint probability at least inverse polynomial in that product. For \(d=2\) use its absolute positive rank bound, and for \(d\ge3\) use \(1-\sum_{i\ge1}d^{-i}=1-1/(d-1)\) and the lower bound \(\prod_{j=2}^{m-1}(1-1/j)=1/(m-1)\) for their product. Including an order-2 basis gives joint rank probability at least \(9/(32(m-1))\). When \(r\) is unknown, guess it once from 1 through the bit length of \(N\).

## What the APR level provides

The original APR shifted-prime bound gives a squarefree \(m\le(\log N)^{O(\log\log\log N)}\) with an auxiliary prime product \(P>N\) over \(B-1\mid m\), by applying it with argument \((2N)^2\) and omitting 2. Search levels in numerical order and enumerate all the primes \(B\le m+1\). Screen \(\gcd(B,N)\) for each grid and \(\gcd(d,N)\) for each prime order used, returning any proper gcd. Primality testing handles the case that one of these primes equals \(N\). These screens enforce \(\gcd(dB,N)=1\). The search, screens, independent kernel sampling, and Gauss-sum column compilation all fit \(\exp(O(Q_N))\) bit work. [APR, Theorem 3](https://math.dartmouth.edu/~carlp/PDF/paper37.pdf#page=24)

Fix one primitive root at each grid and use its reduction to orient all the order-\(d\) characters there. If the selected labels on all the Gauss-sum columns for odd \(d\mid B-1\) have been obtained, their values give the discrete logarithm of \(S\) modulo the odd part of \(B-1\), by CRT on the logarithm. Since \(B-1\) is squarefree, this determines \(S\bmod B\) up to sign. The quadratic column is unnecessary for this particular choice of grids. All such finite reconstruction work is polynomial in the numerical level and in \(\log N\).

For \(N=pq\) with distinct primes, these labels suffice with CRT target \(P>N\), without reconstructing the original large weighted product. If \(c_p-c_q\) is a unit modulo \(m\), apply a common affine transformation \(c_\ell\mapsto uc_\ell+v\pmod m\). One of the choices gives exponent 1 at the smaller prime and 0 at the other. It acts on each square residue as \(S^2\mapsto(S^2)^u(N^2)^v\), since \(B-1\mid m\). Enumerate at most \(m^2\) such transforms, reconstruct least nonnegative square-residue integers modulo \(P\), and check integer square roots by division into \(N\). The unit-difference event has probability \(\varphi(m)/m\ge1/m\) for independent uniform exponents. This is a conditional reconstruction with the specified supplied labels on all the grids.

The size distinction matters. Even using all odd prime grids with \((B-1)/2\mid m\), their product has logarithm at most \(\tau(m)\log(2m+1)\). This cannot guarantee direct exact reconstruction of \(S^2<N^{2(m-1)}\) at quarter-size level \(m\), since \(\tau(m)\le m\) and \(\log(2m+1)=o(\log N)\). On a balanced semiprime, the positive least-residue CRT criterion \(S^2<P\) itself forces \(c_p+c_q<\log P/(2\log\min(p,q))\). For uniform exponents its probability is at most \(m^{-2}(1+\log P/(2\log\min(p,q)))^2\). The affine step applies specifically to two factors and avoids this criterion for the original weighted product.

## Cost of separate tag guesses

Each Gauss-sum column has one correct extension coordinate for the fixed basis tag. Guessing all of them independently, taking only the odd orders needed above, gives exactly \(\prod_B\bigl((B-1)/2\bigr)\) extensions. Via the two CRT steps these amount to every unit-square residue modulo \(P\). The count is \(P^{1-o(1)}\) as \(P\) grows: its logarithm is \(\log P-O(k)\) for \(k\) distinct odd grid primes, and \(k=o(\log P)\) since their product is at least \((k+1)!\). This accounts for separate guesses and does not constrain a procedure exploiting arithmetic relations among columns.

The public whole-input grid character alone supplies no selected coordinate in the semiprime unit-difference case. For a prime order \(d\mid B-1\), let \(x_p,x_q\in\mathbf F_d\) denote the two local column exponents. Knowing their sum \(t\) from the public value at \(N\) leaves the selected value \(c_qt+(c_p-c_q)x_p\) free over all of \(\mathbf F_d\) if \(c_p-c_q\) is a unit modulo the level. This is a statement about the single sum constraint. It does not treat actual cross-grid arithmetic constraints as independent. The [separate-grid list analysis](simultaneous-local-labelled-grid-bound.md#what-a-more-informative-label-would-buy) also distinguishes per-grid possibilities from a joint arithmetic law. The Gauss construction acquires the numerical columns and a public random kernel source. A paid evaluation of the new columns for the fixed selected tags remains missing, so the target factoring bound is still open.
