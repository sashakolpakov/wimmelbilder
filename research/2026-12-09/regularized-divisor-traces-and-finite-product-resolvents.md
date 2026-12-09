# Finite product resolvents and an absolutely convergent divisor trace

Write \(K(v)=1/(1+v^2)\), \(L=\operatorname{bitlen}N\), and \(H_N(s)=\sum_{x,y=1}^N xK(xy-N-s)\). For every rational \(|s|\le 1/64\), the correction
\[
   H_N(s)-\mathcal S(N+s),\qquad
   \mathcal S(z)=\sum_{n\ge1}\sigma_1(n)\,[K(n-z)-n^{-2}]
\]
is computable to absolute error \(2^{-b}\) in deterministic work polynomial in \(b+L\) and the written bit length of \(s\). Thus the finite and infinite evaluations at these same offsets supply each other with a constant number of additional absolute precision bits. The positive-offset evaluations required for factoring are described in the [fixed-height interpolation proof](factor-recovery-from-fixed-height-product-resolvents.md).

## Computing the correction

For real \(z\) and \(n\ge2(|z|+1)\), subtraction with a common denominator gives
\[
     |K(n-z)-n^{-2}|\le16(|z|+1)n^{-3}.
\]
Since \(\sum_{x,y\ge1}x/(xy)^3=\zeta(2)\zeta(3)\), the trace converges absolutely and can be regrouped by the two operands. Outside \([1,U]^2\) the last double sum is at most \(4/U\), by the integral tests for \(x^{-2}\) and \(y^{-3}\). Take an integer \(U\ge 2^{b+10}(|z|+2)\) within a factor two of this lower bound. Omitting the exterior then costs less than \(2^{-b}/8\).

Inside \([1,N]^2\) the subtracted baseline is exactly \(H_N^{(1)}H_N^{(2)}\), where \(H_N^{(j)}=\sum_{n=1}^N n^{-j}\). It remains to subtract from this baseline the regularized sum in \([1,U]^2\setminus[1,N]^2\). The two unit axes there give
\[
     \sum_{n=N+1}^{U}(n+1)[K(n-N-s)-n^{-2}].
\]
The other sites form the disjoint rectangles \([N+1,U]\times[2,U]\) and \([2,N]\times[N+1,U]\), with integer endpoints throughout. Every product \(n\) there satisfies \(n\ge2(N+1)\). For \(z=N+s\), write \(w=z+i\). Since \(|w|\le N+1\), partial fractions give
\[
     K(n-z)-n^{-2}
      =\sum_{j=1}^{\infty} c_j n^{-2-j},\qquad
     c_j=\frac{w^{j+1}-\bar w^{j+1}}{2i},\qquad
     |c_j|\le(j+1)|w|^j .
\]
The missing \(j=0\) term is exactly the subtracted baseline. On either rectangle each retained term separates into a product of finite sums of \(x^{-1-j}\) and \(y^{-2-j}\). After \(J\) terms the absolute error on both rectangles together is at most \(8(J+3)(1+\log U)2^{-J}\), using \(|w|/n\le1/2\) and \(\sum_{x,y\le U}x/(xy)^2\le2(1+\log U)\). Choose the first \(J\) for which the displayed error is below \(2^{-b}/8\). This costs polynomial work, with \(J=O(b+\log U+1)\).

For explicit finite arithmetic on an interval of positive integers, partition it by dyadic magnitude and split each dyadic real interval into sixteen equal pieces, with boundary integers assigned once. Each piece has half-width less than one sixteenth of its midpoint. On the complex disk of radius one quarter of that midpoint the reciprocal of the variable has modulus at most \(4/3\) for midpoints at least one. Thus each reciprocal power of order at most \(J+2\) has a Taylor truncation of degree \(O(J+b'+\log U)\) giving total absolute error \(2^{-b'}\) on a written interval, by the geometric Cauchy remainder and the bound \(U\) on its size. The unit-axis sum uses the same panels in \(m=n-N\ge1\). On these disks \(m-s\pm i\) has positive real part at least \(3m_0/4-1/64\) for midpoint \(m_0\), and the numerator has size \(O(U)\). The same Taylor argument applies to its rational summands. Each polynomial is summed exactly by integer power sums over its consecutive arguments. The coefficients of the rational Taylor expansions can be computed by truncated multiplication and inversion at rational centers. Their bit heights are polynomial in degree, input bit length and \(\log U\). The rational \(c_j\) have magnitude at most \((j+1)(N+1)^j\) and polynomial bit height. Choosing \(b'=b+O((J+1)\log(2U)+\log(J+2))\), with sufficiently large absolute constant, pays for all products, coefficients, and additions. The harmonic baseline uses the same interval routine. This also proves the claim for small \(N\ge2\).

## A region where the entire trace is computable

For any rational real \(z=-a\le0\), the full value \(\mathcal S(-a)\) is computable to error \(2^{-b}\) in deterministic polynomial work in \(b\) and the bit length of \(a\). Take the same cutoff \(U\) and form dyadic panels in both positive operands. For complex points with \(|x-x_0|\le x_0/8\), \(|y-y_0|\le y_0/8\) one has \(\Re(xy)\ge(1-2/8-1/64)x_0y_0\). It follows that both \(xy+a\pm i\) and \(xy\) have modulus bounded below by a fixed multiple of \(x_0y_0\). Throughout the polydisk the marked summand \(x[K(xy+a)-(xy)^{-2}]\) has magnitude at most \(C U\). The real panel half-widths are at most one half of the respective disk radii. Truncating the bivariate Taylor series to degree \(O(b+\log U+1)\) in each coordinate therefore bounds its pointwise error by \(2^{-b-3}/U^2\). All the resulting polynomial sums separate into ordinary one-dimensional integer power sums. There are \(O((1+\log U)^2)\) rectangles.

## What continuation from the negative axis would have to use

There are finite nonnegative integer histograms with different counts at \(N\) and almost identical regularized traces on the *whole* negative real axis. For large \(N\), put \(M=\lfloor N/4\rfloor\) and \(k=\lfloor\frac12\sqrt{M/\log_2(M+1)}\rfloor\). The first \(k\) power sums of a subset of \(\{0,\ldots,M-1\}\), starting with its cardinality, have at most \(2^k M^{k(k+1)/2}<2^M\) joint values. Subtract two distinct equal-moment subsets, translate the first nonzero coefficient to index zero and change the overall sign if necessary. This gives coefficients \(d_j\in\{-1,0,1\}\), \(d_0=1\), supported on \(0\le j<M\), with \(\sum_j d_j j^l=0\) for \(0\le l<k\). The positive and negative parts yield the two histograms on \(N+j\).

For every \(z\le0\), expand \((N+j-z\pm i)^{-1}\) in \(j/(N-z\pm i)\). Terms below degree \(k\) cancel and the absolute summed remainder is at most \((M/N)4^{-k}/(1-1/4)\) for each sign. The subtracted baseline \((N+j)^{-2}\) has summed remainder at most \(M(k+2)4^{-k}/[N^2(1-1/4)^2]\). Partial fractions now give a uniform difference \(O(4^{-k})\) between the regularized traces. Common public background counts can be added to both histograms. An evaluator allowed this much absolute uncertainty can return the same negative-axis data for either one. This comparison concerns recovery from approximate transforms of general integer histograms. The arithmetic structure of \(\sigma_1\) is available to an algorithm for the actual trace.
