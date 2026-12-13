## Exact Cartesian boxes on every odd composite

There is an exact signed-site sampler in every dimension for the indicator of a Cartesian product of nonempty arithmetic intervals, with independently prescribed invertible strides. Let the ambient group be \((\mathbb Z/n)^d\), with normalized counting measure, for any odd composite \(n\). Write \(r\) for a distinct prime dividing \(n\), let \(s=\omega(n)\), and let \(A_r\) average over points with fixed coordinatewise reduction modulo \(r\). These are the base-field margins also for repeated prime factors. For \(r\ne r'\), \(A_rA_{r'}=A_0\), the global mean. Therefore the projection onto simultaneous zero margins is
\[
 \Pi f=f-\sum_{r\mid n}^{\rm prime} A_r f+(s-1)A_0 f.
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
 \sum_{r\mid n}^{\rm prime} r/n\le s/(3^{s-2}t)\le2/R .
\]
Each factor \(r/n\) is at most \(1/(3^{s-2}t)\), taking the product of the other primes and using the two largest. Consequently \(|\Pi1_B-S|\le 2d/R\) everywhere, from the difference of products of numbers in \([0,1]\). Thus the lower subdensity \((|S|-2d/R)_+^2/(n^d V)\) is valid and its missing mass is at most \(8d/R\), regardless of any smaller primes already found. This allows uninterrupted use of the same proposal and ticket until all factors are available, including highly unbalanced inputs.

For the final residual correction take \(g=1_B\) or \(1_{B^c}\) to use the minority side, of density \(\beta\le1/2\). The squared-amplitude envelope \((s+2)[g^2+\sum_r(A_rg)^2+(s-1)^2\beta^2]\) has mean at most \(O((1+s)^3)\beta\), while \(E\ge\beta/4\). For \(g=1_B\) the row squares are products of known one-coordinate tables. For the complement use
\[
 1-\prod_i b_i=\sum_i (1-b_i)\prod_{j<i} b_j.
\]
Its square is a positive sum of at most \(d^2\) product measures, each sampled by choosing independent coordinates from two-level local tables. Thus this entire mixture and its exact weights have polynomial complexity in \(d,\log n\), even for a complement of extremely small density. The residual acceptance uses the true amplitude squared less the exact delivered lower mass as in one dimension. Its extra inverse-reach cost is canceled by its reach probability. On both branches the sign is recovered as well. The total expected bit cost is polynomial in \(d,\log n\).

