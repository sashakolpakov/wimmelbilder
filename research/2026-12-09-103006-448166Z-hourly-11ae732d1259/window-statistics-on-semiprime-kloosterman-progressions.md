# Window statistics on semiprime Kloosterman progressions

Let \(n=pq\) for distinct odd primes \(p<q\le Rp\), with fixed known \(R\), and set \(M=n^2\), \(L=\lceil\log_2(2M)\rceil\). For a supplied integer \(a_0\) coprime to \(n\) and a consecutive cyclic interval \(I\) of \(1\le T\le n\) indices modulo \(n\), define the comparisons and signed logarithms at \(a_j=a_0+nj\) by
\[
 B_j=[\,|K_M(a_j)|\ge n\,],\qquad S_j=\log(|K_M(a_j)|/n),\qquad
 K_M(a)=\sum_{x\in(\mathbb Z/M)^\times} e_M\!\left(x+(a/2)^2x^{-1}\right).
\]
Here \(e_m(t)=\exp(2\pi i t/m)\). Both the mean of \(B_j\) and the mean of \((S_j)_+=\max(0,S_j)\) on \(I\) have factor-free deterministic estimates with error \(O_R(\sqrt n/T+\delta)\) and bit cost polynomial in the input length and \(1/\delta\), for \(0<\delta<1/4\). In particular \(T\ge\sqrt n/\delta\) gives \(O_R(\delta)\) error. Choosing \(1/\delta=\exp(O((\log n)^{1/4}(\log\log n)^{3/4}))\) preserves the quarter-scale work bound. The comparison density varies with the position of the interval. For \(a_j=a_0+nu j\) with an arbitrary binary unit stride \(u\bmod n\), we also give a deterministic positive-part estimate. The comparison density then admits the same accuracy with any prescribed confidence. These are interval averages of the same-input readings used by the comparison reduction. [Definition and factoring use of the individual comparison bit](one-bit-square-modulus-kloosterman-comparisons-and-factorization.md)

## A two-dimensional computation for consecutive indices

The square-root formula gives \(K_M(a)/n=\sum_{v^2=1\bmod M}e_M(av)\). For a semiprime the roots are \(1,-1,z,-z\), where \(z=1\bmod p^2,\ z=-1\bmod q^2\). Thus at stride one the normalized real value is exactly
\[
 V(x_j,y_j)=2\cos(2\pi x_j)+2\cos(2\pi y_j),\qquad
 x_j=a_0/M+j/n,\quad y_j=za_0/M+zj/n\pmod1.
\]
The unknown \(z\) is used only to prove the following estimate. Over the full period the sites are one translate of a group in the two-dimensional unit torus. Before scaling by \(1/n\) its lattice is
\[
 \{(v,w)\in\mathbb Z^2:p\mid v-w,\ q\mid v+w\}.
\]
It has basis \((p,-p),((p+q)/2,(q-p)/2)\), by membership and determinant \(n\). Fundamental cells on the torus therefore have area \(1/n\) and diameter at most \(C_R/\sqrt n\). One cell per site partitions the torus, including for the unknown translate. [Square-modulus stationary formula](factorization-from-magnitudes-of-square-modulus-kloosterman-sums.md)

If \(I\) starts at \(J_0\), let \(A=[a_0/M+J_0/n,a_0/M+(J_0+T)/n)\) modulo one. Define
\[
        b(x)=\int_0^1 [\,|V(x,y)|\ge1\,]\,dy,\qquad
        l(x)=\int_0^1\log\max(1,|V(x,y)|)\,dy .
\]
The desired estimates are \((n/T)\int_A b(x)\,dx\) and \((n/T)\int_A l(x)\,dx\). The boundary for the comparison consists of the two ends of the strip and pieces of \(V=1\) and \(V=-1\). These levels are regular, since the critical values of \(V\) are \(-4,0,4\). Each has bounded length and a bounded number of pieces, for example by solving for \(\cos(2\pi y)\) on monotonicity intervals of the two cosines. Cells meeting the boundary have total area \(O_R(1/\sqrt n)\), from a tubular neighborhood of that width. All other cells give exact agreement of the pointwise indicator with the area integrand. For the second estimate the integrand is bounded and Lipschitz, since \(v\mapsto\log\max(1,|v|)\) is 1-Lipschitz. Its variation across any cell is \(O_R(1/\sqrt n)\), with the same strip-boundary cost. Normalizing both errors by \(T/n\) proves the claim.

Both integrals have explicit numerical work bounds. The tail function of \(2\cos(2\pi y)\) at \(t\) is \(h(t)=\pi^{-1}\arccos(\max(-1,\min(1,t/2)))\). Hence
\[
 b(x)=h(1-2\cos(2\pi x))+h(1+2\cos(2\pi x)).
\]
This is uniformly Hölder continuous with exponent \(1/2\). Map an interval of length \(T/n\) linearly to \([0,1]\) and use \(O(\delta^{-2})\) mesh points for error \(O(\delta)\). The arc-cosine arguments can be approximated to \(O(\delta^2)\) by interval arithmetic, using the same Hölder bound at the two endpoints. For the Lipschitz positive part a two-dimensional mesh of side \(O(\delta)\), after rescaling \(x\), suffices. All angles have polynomial input bit length. As examples of the spatial dependence, \(b(0)=2/3\) and \(b(1/6)=1/2\).

## The signed logarithm on every unit stride

For \(a_j=a_0+nu j\), \((u,n)=1\), the signed logarithm has the exact form \(S_j=f_p(j)+f_q(j)\). Specifically,
\[
 f_p(j)=\log|2\cos(2\pi (a_0+nu j)\overline{q^2}/p^2)| ,
\]
where the bar denotes inversion modulo \(p^2\), and \(f_q\) exchanges the primes. The first function is periodic in \(j\) modulo \(p\), sampling a shifted \(p\)-grid in permuted order. Its complete mean is
\[
          \mu_p=\frac1p\log|2\cos(2\pi a_0\overline{q^2}/p)|.
\]
This follows by multiplying \(1+\exp(4\pi i x)\) over the shifted odd grid and taking absolute values. In particular \(|\mu_p|\ll(\log p)/p\).

The sum of \(|f_p|\) over one period is \(O(p)\) uniformly in the input and stride. At negative-log depth \(t\) the two arcs about the cosine zeros contain \(O(pe^{-t}+1)\) sites, and the depth ends by \(O(\log p)\) since the phase denominator divides the odd integer \(p^2\). Integrating the bound and adding the bounded positive part proves the assertion. Thus every interval sum of \(f_p-\mu_p\) has absolute value \(O(p)\), by deleting full periods. The corresponding \(q\)-bound gives
\[
 \left|\frac1T\sum_{j\in I}S_j\right|
          \ll_R L/\sqrt n+\sqrt n/T.
\]
More generally any real profile \(|G_j|\le1\), allowed to depend on \(a_0\) and \(u\), with cyclic variation \(V_G=\sum_j|G_{j+1}-G_j|\), satisfies
\[
      \left|\frac1n\sum_{j\bmod n}S_j G_j\right|
                     \ll_R (L+V_G)/\sqrt n .
\]
This follows from summation by parts applied to each centered local function. Thus even an input-dependent profile of subpower variation on each fiber has small signed-log correlation, despite the variation in the comparison density just exhibited.

## Binary strides and a search for mixed Fourier modes

Now let \(u\bmod n\) be any supplied unit, \(T\ge\sqrt n/\delta\). The periodic coordinates are \(x_j=a_0/M+uj/n,\ y_j=za_0/M+zuj/n\). We give an algorithm with work polynomial in \(L,1/\delta\) and the written input lengths. It computes the mean positive part to \(O_R(\delta)\) deterministically. For the hard comparison it gives either a deterministic density estimate to that accuracy or a verified factor. In the latter case the actual density can also be estimated to \(O_R(\delta)\) with failure probability at most any supplied \(0<\rho<1/2\), with a further factor polynomial in \(\log(1/\rho)\).

First consider a real polynomial \(P\) on \([-4,4]\) of degree \(D\) and bounded uniform norm. Write \(P(V(x,y))=\sum_{|b|,|c|\le D} A_{bc}e_1(bx+cy)\). Its coefficient sum in absolute value is bounded by \((2D+1)\|P\|_\infty\) by Parseval and Cauchy–Schwarz. For the polynomials used below choose an integer \(A\ge1\) above this bound with \(A=O(1+D)\). The \(c=0\) terms of the interval average are computable directly from geometric sums using \(x_j\). For \(c\ne0\), the geometric sum at the signed least residue \(k=u(b+c z)\bmod n\) has normalized magnitude at most \(n/(2T|k|)\) when \(k\ne0\). Seek a factor on every term that could have \(|k|\le K=\lceil A\sqrt n\rceil\).

Trial division up to \(2D+2\) handles nonunit nonzero \(c\). In the remaining case tile the integer interval \([-K,K]\) using \(O(1+A)\) tiles of radius \(\lfloor\sqrt n/32\rfloor\). For each pair \((b,c)\) with \(c\ne0\), list the roots in these tiles of the **monic quadratic modulo the entire \(n\)**
\[
                   (k-u b)^2-(uc)^2=0\bmod n .                    \tag{1}
\]
On every candidate compute \(d=(k-ub)(uc)^{-1}\bmod n\) and verify \(d^2=1\bmod n\). If \(d\ne\pm1\bmod n\), a gcd with \(d-1\) splits \(n\). Every actual short mixed-mode address has \(d=z\bmod n\), which is such a root. Therefore on a miss all omitted terms together have absolute interval average at most \(A n/(2TK)\le\delta/2\). This proves the comparison with the computable \(c=0\) average on that branch. With a split, compute a mixed root modulo \(M\) by CRT, and sum every term including its starting phase and its known geometric sum. Either mixed root gives the same \(V\).

For completeness, the tile algorithm uses \(t=L+2\) and the monic quadratic \(F(X)\) from (1) translated to the tile center. In dimension \(2t\), take coefficient rows of \(X^j n^{t-i}F(X)^i\), \(0\le i<t,\ j=0,1\), after scaling \(X\) by the tile radius \(B=\lfloor\sqrt n/32\rfloor\). Their distinct leading degrees give determinant \(n^{t(t+1)}B^{t(2t-1)}\). At a true integer root with \(|X|\le B\), any unscaled row value is divisible by \(n^t\). The short polynomial returned by LLL, after unscaling, has value bounded there by
\[
       \sqrt{2t}\,2^{(2t-1)/4} n^{(t+1)/2} B^{(2t-1)/2}<n^t .
\]
Indeed the ratio is at most \(\sqrt{2t}\,2^{(2t-1)/4} n^{1/4}32^{-(2t-1)/2}\). Its integer roots therefore include every modular root in the tile. Rational polynomial factorization lists them, and all exact row and polynomial operations have polynomial bit cost per tile. Direct division handles bounded small \(n\), including \(B=0\). The quadratic uses both prime congruences. [Bit accounting for translated monic LLL tiles](translated-progressions-of-reflected-binomial-product-failures.md)

To apply the algorithm to the positive part, use the Bernstein polynomial of \(v\mapsto\log\max(1,|v|)\) on \([-4,4]\) of degree \(D=O(\delta^{-2})\). For any function with Lipschitz constant \(C\) on this interval, the Bernstein approximation has uniform error at most \(4C/\sqrt D\) by the binomial variance. For the comparison choose two Lipschitz ramps bracketing \([\,|v|\ge1\,]\). The lower ramp rises linearly from zero to one on \([1,1+\delta^2]\) in \(|v|\), and the upper ramp rises on \([1-\delta^2,1]\). Outside their transition intervals they are constant. Degree \(D=O(\delta^{-6})\) approximates each uniformly to \(\delta\), and adding or subtracting \(\delta\) preserves the bracketing. For **each** \(x\), the \(y\)-integral of the difference of these brackets is \(O(\delta)\). Indeed the measure of \(y\) with \(2\cos(2\pi y)\) in an interval of length \(2\delta^2\) is \(O(\delta)\) by the arcsine distribution, including intervals at either extreme. The \(c=0\) parts are exactly these integrals in \(y\). On a miss in (1), the known bracketing averages over the actual \(x_j\)'s consequently determine the bit density to \(O(\delta)\).

All the polynomial computations can use dyadic Bernstein values approximated to \(O(\delta)\), increasing the two bracket margins by that amount. Substitution of \(V\) gives a Laurent polynomial in two variables with \(\operatorname{poly}(D)\) coefficients. The Bernstein binomial coefficients and their power expansions require only \(O(D+\log(1/\delta))\) guard bits up to absolute constant factors. Geometric sums at a nonzero address have denominator of magnitude at least \(4/n\), and the zero address is handled exactly. These bounds permit total roundoff \(O(\delta)\) in polynomial bit work.

Finally suppose a factor has been found and a hard-comparison estimate is wanted. The full \(j\)-cycle at any unit stride permutes the same translated torus sites as at stride one. Only \(O_R(\sqrt n)\) of those sites can satisfy \(||V|-1|\le C/n\). Each such cell lies in a band of value width \(O_R(1/\sqrt n)\), which has area \(O_R(1/\sqrt n)\) since the two levels are regular. Thus the fraction of ambiguous sites in any \(T\)-site window is \(O_R(\sqrt n/T)\). Sample \(O(\delta^{-2}\log(1/\rho))\) independent uniform indices in the window and use the known roots to evaluate \(V\) with absolute error \(1/n\), assigning either bit to an ambiguous comparison. Hoeffding's inequality and the ambiguity bound prove the asserted accuracy and confidence. This branch requires no exact sign decision at an individual site arbitrarily close to the threshold.

## A deterministic count after a split

The post-split estimate also has a deterministic algorithm at polynomial cost in \(L,1/\delta\). Combined with the quadratic search above, this gives a deterministic \(O_R(\delta)\)-accurate density on **every unit stride** for \(T\ge\sqrt n/\delta\).

Use integer representatives \(J_0\le j<J_0+T\), even when the interval wraps modulo \(n\). In the rectangular box
\[
       \mathcal B=[J_0,J_0+T)\times[0,n)\times[0,n)
\]
the integer lattice \(\Gamma=\{(j,X,Y):X\equiv uj,\ Y\equiv zuj\bmod n\}\) supplies exactly one site per index. Here \(z\bmod M\) is now known. The two phases at the site are \(x=x_0+X/n,\ y=y_0+Y/n\), with \(x_0=a_0/M,\ y_0=za_0/M\), reduced modulo one in these last two offsets.

Scale the three coordinates by \(1/T,1/n,1/n\), respectively. The scaled lattice has determinant \(1/T\), since \(\Gamma\) has index \(n^2\) in \(\mathbb Z^3\). It has three independent vectors of bounded scaled length. In the original coordinates use \((0,n,0),(0,0,n),(1,[u]_n,[zu]_n)\), with signed least residues. Compute an LLL basis of the scaled lattice, with size-reduction coefficients \(|\mu_{ji}|\le1/2\) and Gram–Schmidt lengths \(\ell_i\). For the usual \(3/4\) reduction, \(\ell_i\le 2^{(j-i)/2}\ell_j\) for \(i\le j\). For each \(i\), some short vector from the three displayed vectors is outside the span of the first \(i-1\) basis vectors. Its last nonzero coefficient is an integer at index \(j\ge i\), so its length is at least \(\ell_j\). Hence every \(\ell_i=O(1)\), and \(\ell_1\ell_2\ell_3=1/T\).

In this basis enclose the scaled physical box in a rectangular range of integer coefficients. Exact rational evaluation of the inverse basis at the eight corners bounds each coefficient separately, followed by integer rounding. Let \(N_i\) be the number of integers in its range. Differences of points of the scaled physical box have Euclidean length at most \(\sqrt3\). For their coefficient differences \(c_i\), projection on each normalized Gram–Schmidt direction gives
\[
              |c_i+\textstyle\sum_{j>i}\mu_{ji}c_j|\le\sqrt3/\ell_i .
\]
Back substitution and the length-ratio bound give \(|c_i|\le C/\ell_i\). Consequently \(N_i\le1+C/\ell_i\) and \(N_1N_2N_3=O(T)\). Only the three ranges and their endpoints need to be computed.

For any \(s\in[1-2/n,1+2/n]\), consider the indicator of the physical box together with \(|V(x,y)|\ge s\). In real coefficient coordinates this set is a union of an absolute constant number of convex pieces. Indeed
\[
            |V(x,y)|=4|\cos(\pi(x+y))\cos(\pi(x-y))|.
\]
In the physical box each of \(x+y,x-y\) varies through an interval of length at most two. Split at the zeros of the two cosines. The splitting planes themselves have \(V=0\). On each remaining strip intersection, \(\log|\cos(\pi t)|\) is concave between consecutive zeros. The superlevel of the sum of these two concave functions of affine coordinates is convex, including after intersecting the original half-open box. Therefore every coefficient-coordinate line meets the indicated set in \(O(1)\) intervals, uniformly in \(s\), \(u\), and the basis.

In coordinate \(i\) divide the \(N_i\) integers into \(\min(N_i,\lceil1/\delta\rceil)\) consecutive blocks of nearly equal sizes. Replace a block by any one of its sites weighted by the block size. On a coordinate line, a singleton block is exact. When \(N_i>\lceil1/\delta\rceil\), only \(O(1)\) boundary blocks of the intervals can give an error, and each has at most \(2\delta N_i\) sites. For each fixed pair of other coordinates the discrepancy between the two normalized line averages is thus \(O(\delta)\). Replace the three uniform coordinate laws one at a time by these weighted laws. Averaging each bound over the other two laws gives total normalized discrepancy \(O(\delta)\). Multiplying by \(N_1N_2N_3=O(T)\) shows that the resulting tensor sum estimates the exact count at \(s\) to additive \(O(\delta T)\). It has \(O(\delta^{-3})\) terms.

At each representative test physical box membership exactly, then compute \(|V|\) to absolute error \(1/n\) and compare with one. This tensor sum is bounded between the two exact tensor sums for \(s=1+2/n\) and \(s=1-2/n\). Their corresponding full window counts differ by \(O_R(\sqrt n)\) by the regular-level cell estimate above. The count error is consequently \(O_R(\delta T+\sqrt n)\). Rational basis changes, coordinate ranges, block weights and the required trigonometric evaluations all have polynomial bit cost. Dividing by \(T\) proves the deterministic assertion.
