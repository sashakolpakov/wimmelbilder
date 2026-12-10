# Centered geometric waits under a common translation

Let \(n\ge3\) be odd, \(B=\varphi(n)\), \(\rho=1-1/B\), and \(L=\lceil\log_2(2n)\rceil\). Let \(G=(G_1,\ldots,G_h)\) consist of independent positive geometric waits of mean \(B\), and put \(X=G-cB\). Suppose the nonzero written charges \(c_i\) all have the same sign. Write \(c=g v\) with \(g\ne0\) a signed integer and \(v\ge0\) a nonzero integer vector; put \(s=\sum_i v_i\). Zero coordinates of \(v\) are allowed. When all charges are zero the two records coincide.

Fix a positive binary stride \(q\). Condition on a positive-probability raw event whose indicator is constant along each progression of step \(qv\) in the positive integer orthant. Assume an exact sampler for \(G\) under this event and charge its cost once. Supply \(r=[gB]_q\), with \(r=0\) automatic at \(q=1\). The following two outputs have exact samplers.

1. Return the entire centered vector \(X\), together with the representative of its raw progression defined below. This uses one independent signed wait of charge \(sg=\sum_i c_i\), at expected cost \((1+\sqrt{|sg|})\operatorname{poly}(L,\log(2+|sg|))\) in addition to the raw draw and ordinary arithmetic on the written and sampled integers.
2. Retain the entire raw \(G\) and attach the actual bits of \(k\) affine half-line tests \(a_j\cdot X\le w_j\) on that same draw. The coefficients and endpoints may be selected from the progression representative before its position on the progression is exposed. Additional prime-search work is \(O((1+\sqrt{k|sg|})\operatorname{poly}(L))\). Evaluating the written tests costs polynomial bit work per test in their sizes, the representative size, and the binary sizes of \(n,q,c\).

For fixed-dimensional polyhedral and affine modular conditions on raw waits, the raw conditional sampler is available directly with lower endpoints \(G_i\ge1\). A condition initially specified on \(X\) can be converted when its translation is known: for example, a linear form annihilating \(v\) retains its value, and for \([a\cdot X+b]_M\) with \(M\mid q(a\cdot v)\) the translation is \((a\cdot v)r\bmod M\). One may take a common multiple of the periods \(M/\gcd(M,a\cdot v)\). A supplied \(B\bmod(q/\gcd(q,g))\) suffices to compute \(r\). These examples give actual conditional sources even when the events are rare. [Geometric waits on a public polyhedron](joint-conditioning-of-geometric-waits-on-a-public-polyhedron.md)

## Replacing the position along the progression

For a raw point in the orthant compute
\[
 K=\min_{i:v_i>0}\left\lfloor\frac{G_i-1}{qv_i}\right\rfloor,\qquad
 R=G-qvK .
\]
Each raw point has a unique such decomposition, and every point above a given representative is \(R+qvt\), \(t=0,1,\ldots\). The product of the geometric probabilities along it is proportional to \(\rho^{\sum_i(R_i-1)}(\rho^{qs})^t\). Consequently \(K\) is independent of \(R\), with \(\Pr(K\ge t)=\rho^{qst}\). This remains exact after conditioning on any event constant on these progressions. A separate public lower lift for each charged coordinate is unnecessary here.

Keep \(R\), discard the sampled \(K\), and draw an independent \(Z=G'-sgB\) from the signed-wait sampler. With \(b_*=(gB-r)/q\), integer division gives the distributional identity
\[
        K'=\left\lfloor\frac{Z-1+sr}{qs}\right\rfloor
           =\left\lfloor\frac{G'-1}{qs}\right\rfloor-b_*
           \ \stackrel{\rm law}{=}\ K-b_* .
\]
Thus \(R-rv+qvK'\) has the full conditional law of \(X\) jointly with \(R\), also for negative \(g\). Arithmetic involving \(q\) uses its bit length. In particular when \(q=1\) and \(c=(1,\ldots,1)\), the shared centered minimum can also be drawn as the minimum of \(h\) fresh ordinary centered waits, independent of all retained differences. The discarded raw position is not coupled to this refreshed vector. [Signed waits at either charge](interval-sums-after-minimum-layers-and-cycle-recovery.md#compensating-the-independent-increments)

## Keeping the raw point and attaching half-line bits

For this output use the original \(G=R+qvK\). Once \(R\) and the bank have been fixed, \(K\) still has its geometric law. A test with \(\alpha=a\cdot v=0\) is evaluated from \(R\). If \(\alpha>0\), the desired bit is
\[
        K\le b_*+\left\lfloor\frac{w-a\cdot(R-rv)}{q\alpha}\right\rfloor .
\]
For \(\alpha<0\) use \(\ge\) and the ceiling of the same quotient. Each test therefore has an integer threshold equal to \(b_*\) plus a known offset. Keep \(K\) fixed throughout the following comparisons.

A complete search through prime bases up to \(S\) gives the partial totient \(B_S=n\prod_{p\mid n,\,p\le S}(1-1/p)\) and \(B_S-nL/S\le B\le B_S\). Map this interval through \(b\mapsto(gb-r)/q\) and take the least and greatest possible integers \(l,u\), respecting the order when \(g<0\). It contains \(b_*\) and \(u-l\le |g|nL/(qS)\). If any test remains undecided between \(l,u\), its possible values of \(K\) lie in at most \(u-l\) sites. This counts both endpoint conventions, and gives zero when \(l=u\). Every atom of \(K\) has probability at most \(1-\rho^{qs}\le\min(1,qs/B)\). Conditional on the representative and the preselected bank, the probability that any test needs the next dyadic cutoff is therefore at most
\[
              \min\left(1,\frac{k|g|s\,nL}{BS}\right).
\]
At \(\lceil\sqrt n\rceil\) the factors give the exact value including possible equality. Complete prime searches through \(2S\) cost \(O(\sqrt S\operatorname{poly}(L))\). Summing over dyadic levels, using \(B\ge n/(L+1)\), gives the stated search invoice. There are only \(O(L)\) rounds of test arithmetic, and \(K\) has geometric tails with mean at most \(n\), so its binary length has polynomial moments uniformly given \(R\). The output consists of the original raw integers and their exact associated bits. The estimates permit a bank depending on private caller randomness independent of \(K\) given \(R\). Choosing a threshold from the full raw point could instead cancel \(K\) and test a chosen bound on \(B\). [Complete searches and their cost](unconditional-costs-for-critical-mixed-clock-residues.md#one-threshold-and-complete-small-prime-searches)

The sign condition captures an actual distinction on the ordinary positive orthant. With \(c=(1,-1)\), the invariant condition \(G_1+G_2=2\) forces both raw waits to equal one. Returning the full centered vector at that condition yields \(B\) from either coordinate. Even in the one-sign case, simultaneous numerical values of \(a\cdot G\) and \(a\cdot X\) would reveal \(B\) when \(a\cdot c\ne0\). The full-vector construction and the same-raw-point bit construction retain different information.
