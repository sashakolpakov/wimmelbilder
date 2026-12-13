# Exact sampling of projected arithmetic intervals and Cartesian boxes

Alexander Kolpakov — Thanksgiving 2026

Given an odd composite integer and a Cartesian box of arithmetic intervals, a classical randomized algorithm draws a physical site with probability proportional to its squared amplitude after orthogonal projection onto simultaneous zero residue-class margins. It can also return the sign of that amplitude. Its expected bit cost is polynomial in the dimension and the input bit length, even for a singleton or a box whose complement has very small density. The sampler retains one proposal and one random threshold while it tests trial divisors. At the first stage where the full factorization is known it samples the exact residual distribution. For a semiprime, numerical evaluation of the same projection on a short family of centered step functions at a prescribed site recovers the factors.

For a single physical coordinate, these margins have a divisor interpretation. The translate \((X-a)(X-a-1)\) has simple zeros at \(a,a+1\) and a double pole at infinity. At a residue field of odd characteristic \(r\), an integer array with margins \(M_i\) contributes \(M_i+M_{i-1}\) at each finite point \(i\). All coefficients vanish exactly when the margins do, since the cycle has odd length. For several coordinates the theorem below uses the full residue vector modulo each prime as one margin. This differs from applying a separate one-dimensional projection in each coordinate. For that latter operator and a product-box input, independent one-dimensional draws already give the product law.

## Exact samples from the projection of an arithmetic interval

Assume \(n=pq\) with distinct odd primes. The input is \(n\) together with an interval \(I=\{a+vt\bmod n:0\le t<H\}\), where \(v\) is a unit and \(0<H<n\). We give a classical sampler for
\[
 \Pr(X=x)=\frac{|F(x)|^2}{n\|F\|_2^2},\qquad F=\Pi{\bf1}_I,
 \qquad \|F\|_2^2=n^{-1}\sum_x|F(x)|^2 .
\]
It takes expected \(\operatorname{poly}(\log n)\) bit operations, for a binary \(H\) of any size. The vector \(nF\) is an integer divisor relation. Affine unit changes permute the rows and columns, and complementing the interval negates \(F\). Work first in the index coordinate with \(I=[0,H)\), replacing it by its complement and translating when necessary to have \(H\le n/2\). Return to the original coordinate after drawing a site. At \(H=0,n\) the projection is zero and a squared-amplitude law is undefined.

Let \(A_p\) average a function over the \(q\) sites in a fixed residue class modulo \(p\), and define \(A_q\) conversely. Put \(\alpha=H/n\), \(S={\bf1}_I-\alpha\), \(V=\alpha(1-\alpha)\). Then \(F={\bf1}_I-A_p{\bf1}_I-A_q{\bf1}_I+\alpha\), and \(\|F\|_2^2\le V\). Each row count is either \(\lfloor H/p\rfloor\) or \(\lceil H/p\rceil\). Hence \(|F(x)-S(x)|\le1/p+1/q\) at every site. If \(r=H\bmod p,\ s=H\bmod q\), summing the squares of the two row-count levels in each component gives
\[
 E=\|F\|_2^2=V-\frac{r(p-r)+s(q-s)}{n^2}.
\]
In particular \(E\ge\alpha/5\). For \(H\le n/4\) the subtracted term is at most \(\alpha(1/p+1/q)\le8\alpha/15\). For \(n/4\le H\le n/2\), use \(V\ge3/16\) and subtract at most \((p^{-2}+q^{-2})/4\le(3^{-2}+5^{-2})/4\).

**The public draw.** Sample \(x\) from \(Q(x)=S(x)^2/(nV)\): with probability \(1-\alpha\) draw uniformly inside \(I\), and otherwise draw uniformly outside. Retain this \(x\) and one independent uniform binary ticket \(U\) throughout the following stages. At radii \(R=2,4,8,\ldots\), trial-divide through \(R\), testing each new integer once. If no divisor is found, define
\[
 L_R(x)=\frac{(|S(x)|-2/R)_+^2}{nV}.
\]
Return \(x\) if \(UQ(x)\le L_R(x)\); otherwise advance. Each \(L_R\) is pointwise bounded by both \(Q\) and the target law \(P(x)=F(x)^2/(nE)\), and increases with the cleared radius. The unconditional mass already delivered at each cleared radius is exactly \(L_R\). On a delivered site \(|S(x)|>2/R\) except on a ticket event of probability zero, so the true sign of \(F(x)\) can be supplied too. Undo the sign if the interval was complemented.

The chance \(\rho_R\) of continuing after a cleared stage satisfies
\[
 \rho_R=1-\sum_xL_R(x)
 \le \frac{4}{RV}\mathbb E_{\mathrm{unif}}|S(x)|=\frac8R .
\]
This uses \(\mathbb E|S|=2V\); the estimate also covers intervals of length one. There are \(O(\log n)\) possible stages, and the next stage costs \(O(R)\) divisions of \(O(\log n)\)-bit integers. Thus their total expected cost is polynomial in \(\log n\). To compare a reused uniform ticket with the rational threshold \(L_R(x)/Q(x)\), refine binary prefixes and compare by integer cross-multiplication. For each fixed site and cutoff the probability of needing more than \(b\) bits is at most \(2^{1-b}\). Summing over all cutoffs bounds the unconditional bit cost even though the cutoffs use the same ticket. A dyadic threshold and the cases zero and one are handled directly.

**The correction when a divisor is found.** The first divisor gives \(p,q\). The last cleared cutoff \(R_0\) is determined by \(n\); write \(L=L_{R_0}\), or \(L=0\) if no cutoff cleared. Conditional on this branch, sample the residual probability proportional to \(P-L\). The preliminary draw and ticket are discarded here. It would give an incorrect mass in general simply to take a fresh unconditional draw from \(P\).

With known components, put \(f={\bf1}_I\). One proposal uses the envelope
\[
 F(x)^2\le4\{f(x)^2+(A_pf(x))^2+(A_qf(x))^2+\alpha^2\}.
\]
Its uniform mean is at most \(16\alpha\) by contraction of each averaging operator. Choose among the four positive terms in proportion to their known masses. The indicator and constant give uniform sites on the interval and circle. For the \(A_p\) term, choose a row with weight equal to its squared count, then choose a uniform member of that row. The two groups of row counts are consecutive in the index coordinate; their sizes are \(r,p-r\). The column term is identical with the primes exchanged. All weights are rational and have polynomial bit length. Rejection using \(F^2\) yields \(P\) with probability at least \(E/(16\alpha)\ge1/80\) per proposal. Reject a draw from \(P\) with probability \(L(x)/P(x)\) and otherwise return it. Equivalently, combine the two tests into one rational comparison. This second acceptance probability averages to \(\rho=1-\sum_xL(x)\). Its expected \(1/\rho\) cost is paid by the probability \(\rho\) of entering this branch. The returned site has law \(P\) on the whole experiment. The true amplitude sign is also directly computable here. None of the comparisons requires a numerical tolerance.

**Precision of a prescribed projector value.** One can encode the prime bits in centered step vectors that vanish at the requested site. For \(b\ge1\) define \(\beta_b(t)=\lfloor t/2^b\rfloor-2\lfloor t/2^{b+1}\rfloor\), \(h=\lfloor n/2^{b+1}\rfloor\), and \(k=\lfloor n/2^b\rfloor\). In canonical coordinates take
\[
 g_b=2{\bf1}_{[1,h]}-{\bf1}_{[1,k]}+\beta_b(n){\bf1}_{\{n-1\}} .
\]
Intervals here are inclusive, with an empty interval if its upper endpoint is zero. One has \(|g_b|\le1,\ g_b(0)=0\), and \(\sum g_b=0\). Among the multiples of \(p\) its sum is \(2\lfloor q/2^{b+1}\rfloor-\lfloor q/2^b\rfloor=-\beta_b(q)\); the correcting site \(n-1\) is a unit. Consequently
\[
 n(\Pi g_b)(0)=p\beta_b(q)+q\beta_b(p).
\]
At a bit where the primes differ this gives a prime. Since both are odd, some such bit is nonleast. With additive error strictly below \(1/(2n)\), rounding and testing the \(O(\log n)\) predetermined answers factors \(n\). The exact sampler above returns a site; this high-precision value is a different observable.

**Finite checks.** A registered standard-library implementation on \(n=15,35,77,143,323\) checked every proper interval length. For 588 lengths it compared all 131,564 projected sites with direct native row averages, checked 491,236 cutoff-site minorization inequalities, and checked the exact residual identity on every site. All 29 centered dyadic readings matched the bit formula. Across small and larger \(n=1009\cdot1013\) fixtures the operational sampler made 1,328 fixed-seed draws, of which 839 used the positive residual. On the larger fixture 127 of 128 draws cleared without discovering a divisor. The longest observed residual took 1,368 envelope proposals. These operational counts describe the registered streams; the preceding mass identity proves exactness of the law.

## Exact Cartesian boxes on every odd composite

There is an exact signed-site sampler in every dimension for the indicator of a Cartesian product of nonempty arithmetic intervals, with independently prescribed invertible strides. Let the ambient group be \((\mathbb Z/n)^d\), with normalized counting measure, for any odd composite \(n\). Write \(\mathcal P\) for the set of distinct primes dividing \(n\), let \(s=\omega(n)\), and for \(r\in\mathcal P\) let \(A_r\) average over points with fixed coordinatewise reduction modulo \(r\). These are the base-field margins also for repeated prime factors. For \(r\ne r'\), \(A_rA_{r'}=A_0\), the global mean. Therefore the projection onto simultaneous zero margins is
\[
 \Pi f=f-\sum_{r\in\mathcal P} A_r f+(s-1)A_0 f.
\]
The result concerns divisors after reduction to the residue fields. Invertible affine changes in each physical coordinate preserve all these margins.

Write \(B=\prod I_i\), \(\alpha_i=|I_i|/n\), \(\alpha=\prod\alpha_i\), \(V=\alpha(1-\alpha)\), and assume \(0<\alpha<1\). Set \(b_i=A_r1_{I_i}\) in one coordinate. Then \(A_r1_B=\prod b_i\) and \(|b_i-\alpha_i|\le r/n\). Moreover
\[
 \operatorname{Var}(b_i)\le \eta_r\alpha_i(1-\alpha_i),
 \qquad \eta_r=(r-1)/(n-1).
\]
For \(H=|I_i|\) and \(t=H\bmod r\), the ratio of these variances for \(H<n\) is \(t(r-t)/[H(n-H)]\). The concavity of \(H(n-H)\) along \(H\equiv t\bmod r\) reduces the bound to the endpoints \(H=t,n-r+t\) if \(0<t<r\); they give \((r-t)/(n-t)\) and \(t/(n-r+t)\), each at most \(\eta_r\). The other cases have zero variance. Independence across coordinates now gives
\[
 \mathbb E(A_r1_B)^2\le\alpha\prod_i[\alpha_i+\eta_r(1-\alpha_i)]
 \le\alpha[\alpha+\eta_r(1-\alpha)] .
\]
For the last inequality expand the product. Its terms of positive degree in \(\eta_r\) sum to at most \(\eta_r(1-\alpha)\). By orthogonality of centered margins,
\[
 E=\|\Pi1_B\|_2^2\ge V\left(1-\sum_r\frac{r-1}{n-1}\right)\ge V/2 .
\]
If there are two or more distinct primes, the last bound follows by merging factors via \((a-1)+(b-1)\le ab-1\) and then \(2[(a-1)+(b-1)]\le ab-1\) for \(a,b\ge3\); a single prime divisor gives \(n\ge r^2\).

Use the centered-box proposal \(S=1_B-\alpha\) and the same ticket as for one interval. Sample uniformly in the complement by first drawing the first failing coordinate with weights \((1-\alpha_i)\prod_{j<i}\alpha_j\). At each dyadic stage trial-divide the remaining cofactor through \(R\), fully removing discovered primes, and use a primality/perfect-power test to see whether its remaining prime divisors are all known. Those elementary tests have polynomial bit cost (one may use deterministic polynomial-time primality testing). While the factorization is incomplete, at least two distinct primes remain above \(R\). In particular the penultimate distinct prime \(t\) satisfies \(t>R\) and
\[
 \sum_{r\in\mathcal P} r/n\le s/(3^{s-2}t)\le2/R .
\]
Each factor \(r/n\) is at most \(1/(3^{s-2}t)\), taking the product of the other primes and using the two largest. Consequently \(|\Pi1_B-S|\le 2d/R\) everywhere, from the difference of products of numbers in \([0,1]\). Thus the lower subdensity \((|S|-2d/R)_+^2/(n^d V)\) is valid and its missing mass is at most \(8d/R\), regardless of any smaller primes already found. Here the cofactor check uses exact integer roots up to the binary length of the remaining integer, with primality tested for exact roots. This allows uninterrupted use of the same proposal and ticket until all factors are available, including highly unbalanced inputs.

For the final residual correction take \(g=1_B\) or \(1_{B^c}\) to use the minority side, of density \(\beta\le1/2\). The squared-amplitude envelope \((s+2)[g^2+\sum_r(A_rg)^2+(s-1)^2\beta^2]\) has mean at most \(O((1+s)^3)\beta\), while \(E\ge\beta/4\). For \(g=1_B\) the row squares are products of known one-coordinate tables. For the complement use
\[
 1-\prod_i b_i=\sum_i (1-b_i)\prod_{j<i} b_j.
\]
Its square is a positive sum of at most \(d^2\) product measures, each sampled by choosing independent coordinates from two-level local tables. Thus this entire mixture and its exact weights have polynomial complexity in \(d,\log n\), even for a complement of extremely small density. The residual acceptance uses the true amplitude squared less the exact delivered lower mass as in one dimension. Its extra inverse-reach cost is canceled by its reach probability. On both branches the sign is recovered as well. The total expected bit cost is polynomial in \(d,\log n\).

**Numerical controls for the all-composite algorithm.** The second registered standard-library suite compared 826 single-prime variance bounds, the full projections of 25,466 physical sites on ten two-dimensional grids, and 37,010 lower-mass inequalities with direct local counts. It also checked the masses of the positive row-square expansions, including dense complements. On three larger moduli, \(3\cdot101\cdot103\), \(7\cdot101^2\), and \(3\cdot1009\cdot1013\), the factor-blind interface made 72 three-coordinate signed draws. Forty-two cleared after discovering a small prime while the remaining cofactor was still unresolved, and 30 used the exact residual law. Every returned sign agreed with the separate known-factor grade. The finite program uses deterministic bounded-range primality tests for inputs below \(2^{64}\). The proof for arbitrary bit lengths instead uses deterministic polynomial-time primality and tests exact powers by integer roots.

The rejection step uses the standard composition and rejection principles. See [Luc Devroye, *Non-Uniform Random Variate Generation*, Chapter II, Springer, 1986](https://doi.org/10.1007/978-1-4613-8643-8). Deterministic polynomial-time primality testing is proved by [Manindra Agrawal, Neeraj Kayal and Nitin Saxena, “PRIMES is in P,” *Annals of Mathematics* 160 (2004), 781–793](https://doi.org/10.4007/annals.2004.160.781).
