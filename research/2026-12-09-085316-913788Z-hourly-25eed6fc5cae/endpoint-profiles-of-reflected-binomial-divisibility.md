# Endpoint counts for reflected binomial divisibility

Let \(n=pq\) for distinct odd primes \(p<q\le Rp\), with fixed public rational \(1<R<2\). For integer \(x\ge0\) put \(B(x)=[\,n\mid\binom{2x}{x}\,]\). Write \(E(u)=[B(u)=B(n-u)]\) for \(1\le u<n/2\), and \(C(H)=\sum_{u=1}^H E(u)\). The first agreement is a half-prime offset. The entire count on a prefix shorter than \(p\) depends on one comparison and two endpoints. On longer endpoint windows a factor test certifies a common density without deciding that comparison. In reflected-distance coordinates the initial prefix here is the suffix of odd distances \(d=n-2u\). [Reflected equality and conditional suffix samples](factoring-from-reflected-binomial-equality-distances.md)

## The first agreement and the exact prefix count

Set \(L_r=(r-1)/2\) for \(r=p,q\), and \(\sigma=[2q-3p\ge3]\). For every integer \(0\le H<p\),
\[
 C(H)=
 \begin{cases}
 (H-L_q)_+, &\sigma=1,\\
 (H-L_p)_+-(H-L_q)_+, &\sigma=0 .
 \end{cases}
 \tag{1}
\]
Here \(t_+=\max(t,0)\). The least \(u\ge1\) giving agreement is \(L_p+1\) for \(\sigma=0\), and \(L_q+1\) for \(\sigma=1\). In either case \(2u-1\) is a prime factor.

Indeed the factorial valuation at \(r\) is the sum of \(J(x/r^i)\) for \(i\ge1\), where \(J(t)=[\{t\}\ge1/2]\). For \(1\le u\le L_p\), the two forward low digits are low, all forward higher carries vanish, and both reflected low digits are high. For \(L_p<u<p\), the forward \(p\)-carry is on and the reflected \(p\)-low is off. The reflected \(q\)-bit is one throughout, since \(n-u<q^2\) and
\[
      2(n-u)-q^2=q(2p-q)-2u=p^2-(q-p)^2-2u\ge2p-1-2u>0 .
\]
On the latter sites \(p^2<n-u<2p^2\), and the reflected second \(p\)-carry is on precisely when \(2q-3p\ge 2u/p\). Since \(1<2u/p<2\) and \(2q-3p\) is odd, this is exactly \(\sigma\), including \(2q=3p+1\). Higher carries vanish there for \(p\ge5\). For \(p=3,q=5\) the only such site is \(u=2\), with \(2(n-u)=26<27\). The forward \(q\)-bit on these sites is \([u>L_q]\). This proves (1). If \(q=2p-1\) then \(L_q+1=p\), just outside (1). At \(u=p\) the forward \(p\)-bit vanishes. The reflected \(q\)-residue is \(p-1=L_q\) and \(2(n-p)=q^2-1\), so the reflected \(q\)-bit also vanishes. This proves the first-site assertion in the boundary case.

**One count at a public endpoint.** Take \(H=\lfloor\sqrt{n/R}\rfloor-1\). For sufficiently large \(n\) depending only on \(R\), one has \(q/2<H<p\), since \(\sqrt{n/R}-\sqrt{Rn}/2\) is a positive constant times \(\sqrt n\). A reading \(c\) with \(|c-C(H)|\le E_0\) locates \(q\) in one of two intervals of radius \(2E_0+1\). The first center is \(2(H-c)+1\). For the second, use \(d=2c\) and round \((d+\sqrt{d^2+4n})/2\) within one. These formulas invert \(H-L_q\) and \((q-p)/2\) respectively, and the latter inverse as a function of \(d\) is 1-Lipschitz. Test both intervals, irrespective of \(\sigma\). The linear approximate-divisor lattice lists \(q\ge\sqrt n\) on a tile of integer radius \(\lfloor n^{1/4}/32\rfloor\). Check the candidates by division. This costs \(O(1+E_0/n^{1/4})\) tiles at polynomial bit cost per tile. In particular, one absolute count error of \(n^{1/4}\operatorname{poly}(\log n)\) is tolerable. Bounded small inputs permit trial division. [Linear divisor listing with explicit constants](semiprime-factorization-from-constant-accuracy-long-window-densities.md)

## Two windows with opposite agreement bits

For sufficiently large \(n\), there are public disjoint equal-length windows of \(W=\lfloor n^{1/4}/16\rfloor\) sites on which \(E\) takes the respective constant values \(1-\sigma\) and \(\sigma\), or a single Fermat test factors \(n\). To construct them, test \(t=\lceil\sqrt n\rceil\) for \(t^2-n\) square. After failure, \((p+q)/2\ge\sqrt n+1\), giving \((q-p)^2\ge8\sqrt n\). The distances from \(\sqrt n/2\) to \(p/2,q/2\) are each at least \((q-p)/(2(1+\sqrt R))\). The \(W\) sites starting at \(\lfloor\sqrt n/2\rfloor\) are therefore strictly between \(p/2\) and \(q/2\). The \(W\) sites starting at \(\lfloor\sqrt{Rn}/2\rfloor+1\) are strictly between \(q/2\) and \(p\), by the fixed positive margin used for \(H\) above. Integer root comparisons suffice for all endpoints.

By (1), each common offset labels exactly one agreement in the union. The exact agreement count there is \(W\). A uniform offset is the exact law obtained by forgetting the window label of a uniform agreement. Supplying the single bit \(\sigma\) also gives the physical site, by taking the first window for \(\sigma=0\) and the second for \(\sigma=1\). This construction concerns these two specified windows. [Related folded sampling at the midpoint](central-reflection-and-positive-binomial-window-sampling.md)

## A common density on long endpoint windows

Put \(c_R=\min(1/(4R),(1-R/2)/2)\). Given dyadic \(0<\epsilon\le1\), one can find a factor or certify simultaneously for every ordinary interval \(I\subset[1,c_R n]\) of \(T\ge n^{3/4}\) integer sites that
\[
                \left|\sum_{u\in I}E(u)-T/4\right|\le\epsilon T .
\]
This includes the prefixes with those lengths. Work is polynomial in \(\log n,1/\epsilon\) for fixed \(R\).

In this range \(2u<p^2\) and \(q^2/2<n-u<q^2\). Thus \(B(u)=P Q\) with \(P=J(u/p),\,Q=J(u/q)\), and the reflected \(q\)-bit is one. For \(p\ge5\), \(2(n-u)<p^3\). Split at the changes of the single function \(A=J((n-u)/p^2)\), giving a bounded number of ordinary pieces since \(n/p^2\le R\). On \(A=1\), \(E=P Q\). On \(A=0\), one has \(E=P(1-Q)\) away from multiples of \(p\), since the reflected \(p\)-bit is \(1-P\) there. At most \(T/p+1\) sites in the whole query are exceptional.

Both polynomials \(P Q\) and \(P-P Q\) have mean \(1/4\) on the product of the two circles. The two-low-carry factor test bounds the joint error from replacing each product on a bounded number of pieces by its torus mean times the piece length. Its estimate (2) applies to sums of \(P\), of \(P Q\), or of a mixture of these, even on pieces individually shorter than \(n^{3/4}\), after dividing the total error by \(T\). Apply it with tolerances reduced by a fixed factor to handle the subtraction in \(P-P Q\). The geometric-sum and smoothing bounds depend only on the number of pieces and total length, so the algorithm needs no locations for the cuts of \(A\). Preliminary trial division through \(O_R(1/\epsilon)\) makes \(1/p+1/T<\epsilon/4\) on the remaining inputs. Choosing the frequency and smoothing bounds as in the cited estimate gives the claim. [Uniform piecewise estimate for two low carries](coarse-window-averages-of-two-low-binomial-carries.md)
