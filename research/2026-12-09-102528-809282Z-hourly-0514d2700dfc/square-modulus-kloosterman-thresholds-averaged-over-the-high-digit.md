# Square-modulus Kloosterman thresholds averaged over the high digit

Let \(n>1\) be odd, \(M=n^2\), and \(e_m(t)=\exp(2\pi i t/m)\). For a unit \(a\bmod M\) put
\[
 R_M(a)=\sum_{z^2=1\ (M)} e_M(az),\qquad B(a)={\bf1}_{|R_M(a)|>1}.
\]
The square-modulus stationary formula identifies \(nR_M(a)\) with the ordinary Kloosterman sum at arguments \(1,(a/2)^2\bmod M\). Supply a unit \(a_0\bmod n\), represented in \([0,n)\), and draw \(j\) uniformly modulo \(n\). For every odd semiprime \(n=pq\) with \(p<q\), the conditional density
\[
               d_n(a_0)=\Pr_j[B(a_0+nj)=1]                              \tag{1}
\]
can be computed deterministically to absolute error \(\varepsilon\) in \(\operatorname{poly}(1/\varepsilon,\log n)\) bit operations, also charging the encoding of the positive rational tolerance. For the bit at its supplied high digit, a rule that reads \(a_0\) and uses \(J\) intervals of \(a/M\) has error at least \(1/3-o(1)\) if \(J\log p=o(p)\) and \(p\) grows. Both assertions hold for every unit low digit. [Stationarity at \(n^2\) and the magnitude receiver](factorization-from-magnitudes-of-square-modulus-kloosterman-sums.md)

## Conditional grids and the density algorithm

Write \(n=\prod_i d_i\), \(d_i=p_i^{e_i}\), \(s_i=d_i^2\), \(u_i=(M/s_i)^{-1}\bmod s_i\), and \(r=\omega(n)\). The two local roots \(+1,-1\) give
\[
 R_M(a)=\prod_i 2\cos(2\pi a u_i/s_i).
\]
Conditional on \(a_0\), the local angles in turns \(a u_i/s_i\bmod1\) are independent uniform translated grids of sizes \(d_i\). Indeed their varying parts are \(j(n/d_i)u_i/d_i\), with unit multipliers, and CRT makes the residues \(j\bmod d_i\) independent. For fixed other angles the product-magnitude threshold selects a union of at most four intervals in one angle. The discrepancy between a translated \(d\)-point grid and circle length on this set is at most \(8/d\), allowing all endpoint conventions. Replacing the grids in turn by independent uniform circle angles bounds the difference between (1) and the resulting Haar probability \(P_r\) by
\[
              |d_n(a_0)-P_r|\le 8\sum_{i=1}^r d_i^{-1}.                \tag{2}
\]
The bound uses the sizes of the hidden components only in its proof.

Take \(0<\varepsilon\le1/4\). If \(r\) is supplied, trial division up to \(C r/\varepsilon\), for an absolute \(C\), either locates a prime divisor or makes (2) at most \(\varepsilon/4\). For \(r\ge2\) a hit gives a proper factor. The following deterministic computation on a miss costs polynomially in \(r,1/\varepsilon,\log n\).

Keep one continuous angle and replace each of the remaining \(r-1\) Haar angles by an odd \(G\)-point grid with \(C r/\varepsilon\le G\le C r/\varepsilon+2\). The same interval argument costs at most \(8r/G\). For every grid site compute \(\log|2\cos(2\pi x/G)|\) to error at most \(\eta=\varepsilon^2/(C r)\), then round to a common dyadic mesh of step between \(\eta/2\) and \(\eta\). The scores have magnitude \(O(\log G)\), since \(|2\cos(2\pi x/G)|\ge2/G\) on an odd grid. Convolve their integer-bin counts \(r-1\) times, starting with a single zero score. The total has \(O(1+r\log G/\eta)\) bins and each count uses \(O(1+r\log G)\) bits. Given a total log score \(w\), the continuous final angle has conditional success probability
\[
           T(w)=\frac2\pi\arccos\bigl(\min(1,e^{-w}/2)\bigr).
\]
The inner capped exponential is 1-Lipschitz and \(\arccos\) on \([0,1]\) is uniformly \(1/2\)-Hölder, by integration of its derivative. Thus the total score error \(2r\eta\) costs \(O(\sqrt{r\eta})\) uniformly. Average \(T\) over the computed bins to sufficient absolute precision. Ordinary elementary-function interval evaluation uses polynomial bit work, including at the clipping point by the same continuity bound. Increasing the constants in the mesh and using a sufficiently large \(C\) gives total error at most \(\varepsilon\).

For the promised semiprime there is also a density output on a trial-division hit. The smaller factor \(p=O(1/\varepsilon)\) and \(q=n/p\) are now known. List all \(p\) angles of the first grid. If \(q\le C/\varepsilon\), list its exact translated grid as well. Otherwise replace the \(q\)-grid by a circle average and then by an odd grid of size \(G\asymp C/\varepsilon\), at cost at most \(8/q+8/G\) in probability. In either case enumerate all pairs on the two finite grids. All angles have a common conductor \(D=\operatorname{poly}(1/\varepsilon)\) since the first divides \(p^2\) and the second divides \(q^2\) or \(G\). To decide a comparison including a possible tie, form the Laurent polynomial for the squared product minus one at \(\zeta_D=e_D(1)\). Reduce exponents modulo \(D\) and test vanishing modulo \(\Phi_D\), computable in polynomial work in \(D\). A nonzero value has absolute value at least \(17^{-D}\) since it is an algebraic integer and all conjugates are bounded by 17. Certified sign evaluation therefore uses \(O(D)\) bits of precision with polynomial operation count. This proves the unconditional semiprime density assertion. For arbitrary \(r\ge2\) the preceding algorithm supplies either a factor or the density.

## The bit at the supplied high digit

Take \(n=pq\) again. For analysis choose either mixed root \(z\bmod M\), equal to \(1\) on one prime square and \(-1\) on the other. Set \(t=a/M\bmod1,\ v=az/M\bmod1\). Then
\[
                 R_M(a)=2\cos(2\pi t)+2\cos(2\pi v).                  \tag{3}
\]
For every fixed \(a_0\), the conditional law \(\mu\) of \((t,v)\) has vanishing Fourier coefficients at every integer pair \(0<\max(|h|,|k|)<p\). The geometric sum over \(j\) vanishes unless \(n\mid h+kz\). This divisibility forces \(n\mid h^2-k^2\), whence \(h=\pm k\) by the length bound. The two opposite signs of \(z\bmod p,q\) would then force one of the odd primes to divide \(k\), which is impossible in the stated range.

Consequently, convolving \(\mu\) with the product of two normalized Fejér kernels of degree \(p-1\) gives exactly uniform torus measure. The one-dimensional kernel \(K_p(x)=p^{-1}|\sum_{j<p,\ j\ge0} e_1(jx)|^2\) is at most \(\min(p,1/(4p\|x\|^2))\), where \(\|x\|\) is circular distance to zero. Its mean displacement is \(O(\log(2p)/p)\). Each original marginal is a translated \(n\)-point grid. Translating one coordinate by \(u\) can change membership in an interval only on two boundary strips of total grid probability \(O(\|u\|+1/n)\). Applying this to both coordinates and averaging over the kernel proves, for every axis-parallel rectangle \(Q\),
\[
              |\mu(Q)-\operatorname{area}(Q)|\ll \log(2p)/p.           \tag{4}
\]

Let a predictor, after any computation on \(n,a_0\), be constant on each member of a partition of the \(t\)-circle into at most \(J\) intervals. Under Haar measure and at fixed \(t\), write \(A=|2\cos(2\pi t)|\). The conditional probability of a NO in (3) is, by the arcsine law,
\[
 \begin{cases}
 [\arcsin((1-A)/2)+\arcsin((1+A)/2)]/\pi,&0\le A\le1,\\
 1/2+\arcsin((1-A)/2)/\pi,&1\le A\le2.
 \end{cases}
\]
The first expression increases from \(1/3\) to \(1/2\), and the second decreases to \(1/3\). Constant YES minimizes the Haar error even when \(t\) is observed. Its error is \(1-P_2\) because the sum and difference of two independent uniform angles are jointly Haar, since the integer torus map is surjective, and the double-cosine product equals the sum in (3) in those coordinates.

For an integer \(g\ge1\), split the \(t\)-circle at the predictor cuts, at a mesh of step \(1/g\), and at the half-turn. On each monotonicity half of each circle the NO interval in \(v\) has endpoints obtained by applying the clamped inverse cosine to \((\pm1-2\cos(2\pi t))/2\). Each endpoint is monotone in \(t\) there, with total variation at most one. On a vertical strip use its endpoint extrema to inscribe and circumscribe rectangles. Their area gap is bounded by the strip width times the sum of the endpoint variations, including when the inscribed interval is empty. Taking complements gives the YES brackets. The predictor's error region is thus bracketed by \(O(g+J)\) rectangles with total area gap \(O(1/g)\). Boundaries can be assigned by half-open or closed intervals in (4). Hence its error on the actual high digits is at least
\[
            1-P_2-O\bigl(g^{-1}+(g+J)\log(2p)/p\bigr).                 \tag{5}
\]
Taking \(g\asymp\sqrt{p/\log(2p)}\) gives the claimed obstruction. It also holds for randomized mixtures of such interval rules. Arithmetic that uses the high digit through a more general function lies outside (5).

A simple lower bound of \(19/36\) on \(P_2\) comes from the collaborator writing the one-bit threshold reduction. For independent Haar values \(X=|2\cos|,Y=|2\cos|\), the event \(X,Y\ge1\) has probability \(4/9\). The disjoint cases \(2\cos(3\pi/8)\le X<1,\ Y\ge\sqrt2\) and its reversal add \(2(1/12)(1/2)\). All are YES up to null boundaries. Thus constant YES attains at least \(19/36-O(1/p)\) on each low digit by (2).

## A signed calibration for arbitrary low-digit rules

Write \(S(a)=\log|R_M(a)|\) on units. On the independent translated grid of component \(d_i\), multiplying the factors inside the logarithm uses \(\prod_{j\bmod d}(1+w e_d(j))=1+w^d\) for odd \(d\). Therefore
\[
 \mathbb E[S(a)\mid a_0]
       =\sum_i d_i^{-1}\log|2\cos(2\pi a_0u_i/d_i)|.
\]
For uniform unit \(a_0\bmod n\) the summands are independent by CRT. Before multiplication by \(d_i^{-1}\) each log has mean exactly zero. Indeed \(|1+e_d(2x)|=|1-e_d(4x)|/|1-e_d(2x)|\), and doubling permutes the units. To bound the second moments, observe that on the full odd grid the lower tail below \(-t\) has probability \(O(e^{-t}+1/d)\), and is empty if \(e^{-t}<2/d\). The unit grid retains at least two thirds of all sites of each odd prime power. The upper tail stops at \(\log 2\). Independence and Cauchy–Schwarz now give, for every \(|Y(a_0)|\le1\),
\[
       |\mathbb E_{\rm units}Y(a_0)S(a)|
          \le C\left(\sum_i d_i^{-2}\right)^{1/2}
          \le C\sqrt r/\min_i p_i .
\]
In particular the constant predictor has exactly zero signed logarithmic correlation. This calibration allows unrestricted computation on the low digit. The deterministic density in (1) averages the high digit before returning a value.
