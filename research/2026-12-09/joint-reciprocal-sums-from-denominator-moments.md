# Joint reciprocal sums from denominator moments

Suppose each occupied or empty unit residue \(r\bmod M\) has two real profile values \(U_r\ge0\) and \(D_r>0\). We want \(Z=\sum_r U_r/D_r\). Weighted polynomial moments of the denominators give a certified interval for \(Z\). The interval reaches a prescribed accuracy if the denominators take few values, or if they occupy a fixed number of intervals of bounded relative width. The calculation needs neither the values nor the interval endpoints. Separate fits on ternary residue classes also permit an unknown partition with different intervals in each part.

The general relation between moments and inverse quadratic forms is classical. Here the computational input consists of sums of polynomials on a modular product graph, with absolute errors. [Golub and Meurant, *Matrices, moments and quadrature*, §§2 and 5](https://www.gerard-meurant.fr/mmq_1993.pdf)

## Data and a verifiable error interval

Let \(d_0\) be a supplied positive dyadic lower bound on every \(D_r\). Write \(x_r=D_r/d_0\), \(\omega_r=U_r/d_0\), and supply \(K,W\ge1\) with \(1\le x_r\le K\) and \(\sum_r\omega_r\le W\). On the full graph or on a queried subset of residues, acquire
\[
                   m_j=\sum_r\omega_r x_r^j,\qquad 0\le j\le 2k ,
\]
each to absolute error \(\xi\), for a numerical integer \(k\ge1\). For polynomial \(U_r,D_r\) in eligible compact profiles these are polynomial sums. One can use the same source on any ternary residue ball. The actual numerical Fourier cutoff at the required precision, intermediate degrees, coefficient bounds and work for the queries all enter the cost. The moment integer parts need at most \(O(1+\log W+2k\log K)\) bits. [Full-residue polynomial source](semiprime-recovery-2026-12-01/polynomial-operations-on-full-residue-profiles.md)

Use the Hankel matrix \(G=(m_{i+j})_{0\le i,j\le k}\). Let \(\widetilde G\) use the same real dyadic estimate for each occurrence of a given moment. Choose powers of two \(0<\alpha\le1\) and \(0<\xi\le\alpha/[2(k+1)]\) and form \(B=\widetilde G+\alpha I\). The entrywise error gives
\[
                 G+\alpha I/2\preceq B\preceq G+3\alpha I/2.
\]
Minimize \(c^TBc\) subject to \(c_0=1\), by solving a positive definite rational linear system. Write \(E=c^TBc\) at this minimizer, \(P(x)=\sum_{i=0}^k c_i x^i\), and \(Q(x)=(1-P(x)^2)/x\). The numerator has zero constant coefficient, so \(Q\) is a polynomial of degree at most \(2k-1\). Compute \(\widetilde L\) by integrating its coefficients against the same approximate moments. The exact quantities satisfy
\[
    0\le Z-\sum_r\omega_r Q(x_r)
       =\sum_r\frac{\omega_r P(x_r)^2}{x_r}
       \le c^TGc\le E .
\]
Consequently
\[
  [\,\widetilde L-\xi\|Q\|_{\mathrm{coeff},1},\
     \widetilde L+\xi\|Q\|_{\mathrm{coeff},1}+E\,]
                                                               \tag{1}
\]
contains the requested sum. This interval is valid for every denominator distribution. Its width is at most \(3E\), since \(\|Q\|_{\mathrm{coeff},1}\le(k+1)\|c\|_2^2\) and \(E\ge\alpha\|c\|_2^2/2\). Rational linear algebra and evaluation of (1) have bit cost polynomial in \(k,\log W,k\log K,\log^+(1/\alpha),\log^+(1/\xi)\) for dyadics rounded at the indicated working precision. The moments may be computed to finer precision first and rounded with the rounding error included in \(\xi\).

## Few distinct values and several intervals

Let \(\varepsilon=2^{-b}\le1\) be the desired interval width. Take a dyadic \(\alpha\) within a factor of two below \(\varepsilon/(16\cdot4^k)\), and \(\xi\) within a factor of two below \(\alpha/[2(k+1)]\). If a real polynomial \(P_*\) of degree at most \(k\), with \(P_*(0)=1\) and coefficient norm at most \(2^k\), satisfies \(\sum_r\omega_r P_*(x_r)^2\le\varepsilon/8\), optimality gives \(E\le\varepsilon/8+3\alpha4^k/2\). Thus (1) has width less than \(\varepsilon\). The algorithm uses the coefficients of its own fitted polynomial. \(P_*\) serves only to prove the bound.

With at most \(k\) distinct denominators on the support of \(\omega\), take \(P_*=\prod_i(1-x/x_i)\) over their distinct normalized values. The squared residual vanishes, and each factor has coefficient norm at most two. Arbitrarily close values and weights of arbitrarily different magnitudes are allowed. A zero measure uses the empty product. The required fractional precision of the normalized moments is \(b+2k+O(\log(k+1))\) bits.

More generally, suppose the normalized values on that support lie in \(\ell\) ordered, disjoint intervals \([l_i,u_i]\subset[1,K]\). Let \(c_i=(l_i+u_i)/2\) and assume \((u_i-l_i)/(u_i+l_i)\le\rho<1\). For \(0<\rho<1\), choose \(h\ge1\) so \(W2^{-2h}\le\varepsilon/8\). Starting with \(n_0=0\), set
\[
  s_i=\max\left(1,\left\lceil
           \frac{h+n_{i-1}\log_2 K}{\log_2(1/\rho)}
                         \right\rceil\right),\qquad
  n_i=n_{i-1}+s_i .
\]
Use \(P_*=\prod_i(1-x/c_i)^{s_i}\). At a point in interval \(i\), earlier factors contribute at most \(K^{n_{i-1}}\), its own factors contribute at most \(\rho^{s_i}\), and each later factor has magnitude at most one. Hence \(|P_*|\le2^{-h}\) throughout the support. Since \(c_i\ge1\), its coefficient norm is at most \(2^{n_\ell}\). Any \(k\ge n_\ell\) suffices. For fixed \(\ell,\rho\), \(n_\ell=O_{\ell,\rho}((1+h)(1+\log K)^{\ell-1})\). The recursion gives the numerical degree cost for varying \(\ell,\rho\). If \(\rho=0\) the distinct-value result applies directly. The intervals can contain any number of distinct denominators.

For a ternary modulus \(M=3^m\), try (1) on the root with local width tolerance \(\varepsilon/M\). Accept balls meeting that tolerance and split each other ball into its nonempty unit children. A singleton has at most one value, so the common parameters for the local tolerance guarantee termination even if all leaves are visited. The accepted intervals sum to width at most \(\varepsilon\). If a partition into \(B_0\) ternary balls satisfies either sufficient condition above within every ball at the chosen \(k\), the algorithm visits at most \(1+3mB_0\) balls. Indeed each split ball must be a strict ancestor of a partition ball, since the sufficient conditions also hold on every subset of a good ball with the same public \(W\). The same bound up to a constant holds when \(B_0\) exceptional residues are arbitrary and the remaining residues share one sufficient condition. Each failed ball then contains an exceptional residue. This procedure evaluates the original sum of individual ratios on every accepted ball. Its work can grow to the numerical size of the tree on other data.

## Why the scale separation appears

For general positive moment data, two intervals can already require order \(\log K\log(1/\eta)\) for relative error \(0<\eta\le1/4\). Here use \([1,2]\cup[K,2K]\) with integer \(K\ge4\). For an integer \(d\ge1\), take \(d+1\) equally spaced upper-interval sites, and include lower-interval equally spaced grids of sizes \(j+1\) for \(0\le j\le d\), using one arbitrary lower site for \(j=0\). All sites can be rational.

Suppose a polynomial \(P\) of degree at most \(d\) with \(P(0)=1\) has magnitude at most \(\eta<1/2\) at every site. Interpolation on the upper grid bounds its magnitude by \(\eta(6e)^d\) on the disk \(|z|\le K\). Each cardinal numerator has magnitude at most \((3K)^d\) there, and the denominator for node \(i\) has magnitude \((K/d)^d i!(d-i)!\). Sum the resulting bounds and use \(d!\ge(d/e)^d\). The coefficient at degree \(i\) is thus at most \(\eta(6e)^d K^{-i}\). Truncate after degree
\[
    j=\min\left(d,\left\lfloor
                 \frac{d\log(6e)+\log 2}{\log(K/2)}
                  \right\rfloor\right).
\]
For \(x\in[1,2]\) the discarded geometric tail is at most \(\eta\), including when \(j=d\). The truncated polynomial still has constant coefficient one. Its values on the lower grid of size \(j+1\) have magnitude at most \(2\eta\). Interpolation there at zero gives \(1\le2\eta(4e)^j\) by the same factorial estimate. In particular
\[
       d\log(6e)+\log 2
         \ \ge\ \frac{\log(K/2)\log(1/(2\eta))}{\log(4e)} .
\]

This also tests algorithms whose output can depend nonlinearly on the first \(d\) exact weighted moments. On this finite set of positive sites \(x_i\), let \(\delta\) be the least possible uniform residual of \(1+\sum_{j=1}^d b_j x^j\). Finite-dimensional linear-program duality yields real \(\lambda_i\) with \(\sum|\lambda_i|=1\), \(\sum\lambda_i=\delta\), and \(\sum_i\lambda_i x_i^j=0\) for \(1\le j\le d\). These are the dual equality constraints for the coefficients \(b_j\) in the two-sided uniform approximation problem. The residual is positive since there are more than \(d\) distinct positive sites. The measures placing mass \(x_i|\lambda_i|\) at the positive and negative signs respectively have equal moments of orders zero through \(d-1\). Both have positive mass by the degree-one constraint. Their reciprocal sums differ by \(\delta\) and add to one, so their relative-error intervals are disjoint for any error below \(\delta\). This comparison concerns abstract positive measures and counts the consecutive moments made available.

## Application to a physical residue profile

Use \(U_r=\det(H_r+\lambda I)\) and \(D_r=v^T\operatorname{adj}(H_r+\lambda I)v\) from the endpoint-mass formula. If \(H_r\) has dimension \(R+1\), the cited formula supplies a positive lower bound for \(D_r\), also under its symmetric perturbation tolerance. Bounds on the moment entries give polynomial-bit upper bounds for \(K,W\) by determinants and minors. The polynomial source can form the weighted moments directly from the actual profile data. Thus a successful test supplies a fine sum of the ratios, to which the separate endpoint-regularization error is added. [Endpoint-mass formula and physical interpolation test](endpoint-mass-from-regularized-residue-moments.md)

The same physical test shows a cost specific to a **single common fit**. On its one-word plateau choose \(R=1\); there \(m_j=z^j\), \(U=\lambda(1+z^2+\lambda)\) and \(D=(1-z)^2+2\lambda\). Choose \(\lambda\) small enough that every classwise regularized value differs from its endpoint mass by at most \(1/8\). For the exact polynomial lower estimate \(\sum_r\omega_r Q(x_r)\), every difference from \(U_r/D_r\) is nonnegative. If its total gap is at most \(1/8\), each separate gap is at most \(1/8\). Thus \((U/d_0)Q(D/d_0)\) estimates the endpoint indicator to error at most \(1/4\) on every plateau test site. This is a common polynomial in \(z\) of degree at most \(4k\), even when the fitted coefficients depend on the entire input. The interpolation test in the cited note forces \(k=\Omega(N^{1/4})\) along that family. Achieving the fine common residual certificate on those inputs incurs this degree cost. Fits that vary by residue ball require a separate count of the balls they visit. The existence of an affordable such partition for general factoring inputs remains open.
