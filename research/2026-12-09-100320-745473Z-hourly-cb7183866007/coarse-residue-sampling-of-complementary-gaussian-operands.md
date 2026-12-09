# Coarse residue sampling of complementary Gaussian operands

Let \(n=pq\) with distinct odd primes \(p<q\le Rp\), where \(R\) is fixed. Put \(H=n^{1/4}\), \(L=\lceil\log_2(2n)\rceil\), \(M=4\lceil\sqrt n/4\rceil\), and \(\ell(x,y)=x+My\). Two operands \(v,w\in\mathbb Z^2\) are **complementary** when their label gcds with \(n\) are \(p,q\) in either order. We give an algorithm that returns either a verified factor or an exact draw of coarse observations under this restriction. The observations can include the centers of both Gaussians and both operand residues.

Fix an integer \(k\ge1\) coprime to \(n\), a positive rational width \(S\), and \(V=(S/k)^2\). Write \(G[x]=x^{\mathsf T}Gx\), where \(G\) is the identity or a supplied positive metric of determinant one with effective absolute upper and lower eigenvalue bounds and rational entries up to a common square root of a rational. A public prior proposes a record containing centers \(\alpha_1,\alpha_2\in\mathbb Q^2\) and residues \(a_1,a_2\in(\mathbb Z/k)^2\). Its target weight is multiplied by
\[
 Z=\sum_{\substack{v\equiv a_1,\ w\equiv a_2\ (k)\\ v,w\ {\rm complementary}}}
     e^{-\pi(G[v-\alpha_1]+G[w-\alpha_2])/S^2}.                         \tag{1}
\]
In particular, uniform proposed residue pairs with a prior on centers give the joint marginal of centers and residues in the complementary law. Centers and residue proposals may also be correlated. A restriction such as a nonzero center digit can be imposed by supplying the prior directly on that set. We charge the expected proposal cost and use only a constant expected number of such proposals. This formulation also covers a single specified record as a mass-coin query.

Supply \(1\le D\le H\), integral, and a precision parameter \(b\ge0\), integral, with
\[
                       V\ \ge\ C_R n (L+b)/D^2.                        \tag{2}
\]
Constants below can absorb the fixed metric bounds. The algorithm first spends \(O_R((1+D)\operatorname{poly}(L))\) bit operations on a gcd search. On a hit it returns the factor. On a miss each exact marginal draw costs, in expectation, a constant multiple of the expected proposal cost plus
\[
          O_R\!\left(\left[1+\frac{D^2}{H(L+b)}\right]
                    \operatorname{poly}(\mathcal B+b)\right),          \tag{3}
\]
where \(\mathcal B\) bounds the written lengths of the inputs and of a proposed record, including the centers. The sum of preprocessing and single-draw work is \(O_R((1+D)\operatorname{poly}(\mathcal B+b))\) plus the proposal work for every \(D\le H\). At \(D\le\sqrt H\) the post-search cost is polynomial. During rare evaluation branches the algorithm may learn the factors and still returns the marginal draw. Its output consists of the proposed observations.

## Lattice masses after the gcd search

Let \(\Lambda_d=\{v:d\mid\ell(v)\}\) for \(d\mid n\). Its covolume is \(d\). Write \(\lambda_r\) for the least nonzero Euclidean length in \(\Lambda_r\) for \(r=p,q\). The horizontal-row gcd search with the smallest dyadic radius at least \(D\) returns a factor whenever \(\min(\lambda_p,\lambda_q)\le D\). It checks \(O(1+D)\) rows, with a bounded number of translated linear approximate-divisor tiles per row since \(D\le H\). Bounded small inputs depending on \(R\) can be split directly. Doubling the search radius in a fresh fallback gives verified factors in \(O_R(H\operatorname{poly}(L))\) bit operations since \(\lambda_r^2\le 2r\). [Horizontal-row search and tile bounds](primitive-direction-lengths-in-a-gaussian-determinant-sampler.md)

For one site \(i=(\alpha_i,a_i)\), define
\[
 F_{d,i}=\sum_{x\in\Lambda_d,\ x\equiv a_i\ (k)}e^{-\pi G[x-\alpha_i]/S^2},
 \qquad E_i=F_{n,i}.
\]
For every \(d\mid n\) the domain is a nonempty coset of \(k\Lambda_d\), since multiplication by \(k\) is invertible modulo \(d\). Poisson summation gives \(F_{d,i}\) as \(V/d\) times a sum on \(\Lambda_d^*\), with summands of magnitude \(\exp(-\pi V G^{-1}[\xi])\) and unit shift phases. In dimension two \(\Lambda_d^*\) is the quarter-turn of \(\Lambda_d\) divided by \(d\), as follows by taking the inverse transpose of a basis matrix. After the search misses, its first minimum for \(d=r\in\{p,q\}\) exceeds \(D/r\). Packing disjoint disks of half that radius bounds the number inside radius \(jD/r\) by \(O((1+j)^2)\). Summing in these shells, using \(r^2\asymp_R n\), proves uniformly in the site that
\[
          F_{r,i}=\frac Vr(1+O_R(\varepsilon)),\qquad
          \varepsilon=2^{-L-b},\quad r=p,q,                            \tag{4}
\]
on choosing \(C_R\) large enough in (2).

The endpoint mass is known without the factors and satisfies \(E_i\le C(1+V/n)\). Indeed \(\Lambda_n=T\mathbb Z^2\) for
\[
                  T=\begin{pmatrix}-M&n-M^2\\1&M\end{pmatrix}.
\]
The two columns have labels divisible by \(n\) and their determinant is \(-n\). Both singular values are comparable to \(\sqrt n\), using \(|M-\sqrt n|<4\). A translate of \(k\Lambda_n\) thus has \(O((1+A/(k\sqrt n))^2)\) sites in any disk of radius \(A\). Gaussian shell summation gives the asserted bound and also bounds the mass without a residue restriction by \(C(1+S^2/n)\). [The semiprime label lattices](sampling-gaussian-pairs-with-vanishing-determinant-on-a-semiprime.md)

Since \(\Lambda_p\cap\Lambda_q=\Lambda_n\), the exact mass is
\[
 Z=(F_{p,1}-E_1)(F_{q,2}-E_2)+(F_{q,1}-E_1)(F_{p,2}-E_2).
\]
Equations (2) and (4) imply \(E_i=O_R(V/\sqrt n)\). On expanding,
\[
 Z=\frac{2V^2}{n}-V(1/p+1/q)(E_1+E_2)+2E_1E_2
                      +O_R(\varepsilon V^2/n).                         \tag{5}
\]
Consequently the relative difference from \(2V^2/n\) is bounded in absolute value by
\[
 C_R\left(\varepsilon+\frac{\sqrt n}{V}(E_1+E_2)\right)
      \ \le\ C'_R\left(\varepsilon+\frac{\sqrt n}{V}+\frac1{\sqrt n}\right).
                                                                         \tag{6}
\]
These bounds use only effective disk counts and Gaussian tails. Increasing (2)'s constant and handling finitely many small inputs directly makes the last relative bound at most \(1/2\).

## Exact marginal and uniform-residue refinement

Retain a proposed record with probability \(P=Z/(4V^2/n)\). By (6), \(1/4\le P\le3/4\). Compare a uniform binary real to a public dyadic interval about \(1/2\) enclosing \(P\) with width \(O_R(\varepsilon+\sqrt n/V+1/\sqrt n)\). Outside this interval the decision is exact. Inside it, find the factors by the fallback search, construct the known lattice cosets and evaluate the exact formula for \(Z\) to successive absolute precision, continuing the same comparison. Thus each accepted record has the normalized law (1). The prior on an already restricted menu can be used in this procedure regardless of that menu's probability under a larger prior.

All polynomial-precision operations here use the fixed-rank shifted Gaussian sum algorithm. The input bases and coset representatives follow by integer linear equations with polynomial bit length. The individual masses are bounded by \(C(1+V)\) from the unit lattice spacing after scaling by \(k\), and the products and the division by \(4V^2/n\) require only polynomially many guard bits in \(\mathcal B+b\) beyond the requested absolute precision. Enlarge rounded guard intervals by \(O(\varepsilon)\) if needed. The probability that the comparison is unresolved at absolute precision \(2^{-j}\) is \(O(2^{-j})\) for a uniform real and a fixed threshold. This bounds expected evaluation work even when the fallback uses the same real. Its expensive factor search is charged only with the guard probability in (6), at most \(O_R(\varepsilon+D^2/(\sqrt n(L+b))+1/\sqrt n)\). Multiplying by \(O_R(H\operatorname{poly}(L))\) proves (3). [Shifted Gaussian evaluation and exact comparisons](paired-period-centers-of-the-semiprime-determinant-gaussian.md)

If each operand residue is marginally uniform conditional on the two centers, their mutual dependence is allowed. Use the first, site-dependent guard in (6). The endpoint masses entering this guard are available on the known lattice \(k\Lambda_n\). Compute outward upper estimates with absolute excess at most \(\varepsilon V/\sqrt n\). For each coordinate, averaging over its \(k^2\) residues partitions the full endpoint lattice, so
\[
       \mathbb E(E_i\mid\alpha_1,\alpha_2)\le C k^{-2}(1+S^2/n).
\]
The mean probability of entering fallback is then \(O_R(\varepsilon+\sqrt n/S^2+1/\sqrt n)\). Under (2), the \(D^2/[H(L+b)]\) in (3) improves to \(D^2/[H k^2(L+b)]\). This averaged improvement still allows any restriction on the centers with the stated proposal. Restrictions on the residues require the indicated conditional uniformity, or the uniform invoice (3).

## A computable mixed difference

Take two choices of site on each side, indexed by \(i,j\in\{0,1\}\), at common \(S,k\). Denote their endpoint masses by \(E_i,E'_j\) and the four complementary masses by \(Z_{ij}\). Subtracting (5) gives
\[
 Z_{11}-Z_{10}-Z_{01}+Z_{00}
   =2(E_1-E_0)(E'_1-E'_0)+O_R(\varepsilon V^2/n).
\]
The unknown coefficient \(1/p+1/q\) cancels. After the pretest misses, the right-hand endpoint expression can be evaluated deterministically on the public lattice to any requested arithmetic precision. With the scale in (2) it gives the displayed additive accuracy for the actual signed combination. The marginal sampler uses the wider guard (6) for each positive acceptance probability separately.
