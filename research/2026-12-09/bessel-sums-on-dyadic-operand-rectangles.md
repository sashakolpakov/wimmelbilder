# Bessel sums on dyadic operand rectangles

Let \(N\ge2\), \(L=\operatorname{bitlen}N\), and let \(s\) be a written rational with \(|s|\le1/64\). Use the principal square root and take either sign in \(\lambda=4\pi\sqrt{-N-s\pm i}\). For dyadic integers \(X,Y\in\{1,2,4,\ldots\}\), intersect \([X,2X)\times[Y,2Y)\) with a supplied rational polygon. The sum over its integer sites
\[
  \sum_{(x,y)}x\sqrt{xy}\,K_1(\lambda\sqrt{xy})
\]
can be computed to absolute error \(2^{-b}\), for integer \(b\ge0\), in
\[
 O\!\left(\sqrt{1+|\lambda|\sqrt{XY}}\right)
 \operatorname{poly}\bigl(b+1,L,\log(2XY),\text{written lengths of }s
 \text{ and the polygon}\bigr)
\]
deterministic bit work. The factor outside the polynomial counts angular intervals. Large phase frequencies inside each interval enter the remaining cost through their bit lengths. A nonconvex polygon given by its boundary can first be partitioned into disjoint rational triangles and boundary pieces. The construction admits segments, points and empty intersections.

The sum is the physical pair expansion of the Bessel series for a divisor resolvent. Its normalization in that series includes a separate multiplier \(-8\pi^3(-N-s\pm i)^{-1/2}\). The argument here sums a given hard rectangle directly. The error guarantee allows cancellation. Relative errors require a lower bound on the resulting sum. [Bessel normalization and divisor weights](semiprime-recovery-2026-12-01/bessel-poisson-coefficients-and-divisor-weights.md)

## A bounded Bessel factor

Write
\[
 K_1(z)=e^{-z}\sqrt{2/z}\,J(z),\qquad
 J(z)=\int_0^\infty e^{-t}\sqrt t\,\sqrt{1+t/(2z)}\,dt .
 \tag{1}
\]
For positive real \(z\), substitute \(t=z(u-1)\) in \(z\int_1^\infty e^{-zu}\sqrt{u^2-1}\,du\). The integral for \(J\) is holomorphic on the slit plane with the principal branches, by local dominated convergence. Analytic continuation gives (1) throughout that plane. There \(|J(z)|\le\int_0^\infty e^{-t}\sqrt t\sqrt{1+t/2}\,dt\) for \(|z|\ge1\). This bound also applies on complex interpolation neighborhoods that cross the imaginary axis. [DLMF 10.32.8](https://dlmf.nist.gov/10.32.E8)

The algorithm evaluates \(J\) only at real spatial nodes, where \(z\) has \(|z|\ge1\) and \(|\arg z|<\pi/2\). Set \(t=w^2\). The integrand becomes \(2w^2 e^{-w^2}\sqrt{1+w^2/(2z)}\). Truncating at an integer \(W=C\lceil\sqrt{p+1}\rceil\) gives error below \(2^{-p-3}\) for a fixed sufficiently large \(C\), by the Gaussian tail with its cubic polynomial prefactor. The two branch points in the \(w\) plane are at distance at least \(\sqrt{|z|}\) from the real axis. The square root thus has a holomorphic determination on \(|\Im w|<1/2\) agreeing with the real-path determination. There the integrand on \(-1\le\Re w\le W+1\) is bounded by \(C'(W+2)^3\). Split \([0,W]\) into intervals of length at most \(1/8\), interpolate at real Chebyshev nodes and integrate the polynomials. Fixed enlarged ellipses inside the strip give geometric error, so degree \(O(p+\log(W+2)+1)\) suffices. Dyadic node evaluation, the cosine transform and polynomial integration take polynomial bit work in \(p\) and the bit lengths determining \(z\). The substitution at zero pays for the original square-root endpoint.

## Removing the linear oscillation

Put \(r=x/X,\ t=y/Y,\ \zeta=\lambda\sqrt{XY}=\alpha+i\gamma\), so \(\alpha>0\). Choose an integer \(J_0\) between \(128\sqrt{1+|\zeta|}\) and \(512\sqrt{1+|\zeta|}\) using a binary upper estimate. Divide the slope interval \([1/2,2]\) into \(J_0\) equal rational intervals, of length \(h=3/(2J_0)\). For each midpoint \(\theta\) clip the polygon by its two bounding rays for \(r/t\). Assign shared boundaries once. Strict rational inequalities at integer sites can be tightened after clearing denominators.

Use \(v=r-\theta t\), and define on this piece
\[
  R=\sqrt{rt}=\sqrt\theta\,t\sqrt{1+v/(\theta t)},\qquad
  A=\sqrt\theta\,t+\frac{v}{2\sqrt\theta},\qquad
  R-A=-\frac{v^2}{4\theta(R+A)} .
 \tag{2}
\]
Real sites have \(|v|\le h,\ 1\le t\le2\). By (1), their summand is \(e^{-i\gamma A}\) times
\[
 B(v,t)=X(\theta t+v)\sqrt{XY}\,R\sqrt{2/(\zeta R)}\,J(\zeta R)
                \exp[-\alpha A-\zeta(R-A)] .                    \tag{3}
\]
This separates a linear phase even when \(|\gamma|\) is large.

For the interpolation of (3), take the product disks \(|v|\le 2h,\ |t-3/2|\le3/4\). There \(|t|\ge3/4,\ |\arg t|\le\pi/6,\ |v/(\theta t)|<1/10\). Equations (2) give \(\Re A>1/3,\ \Re R>1/3,\ |\arg R|<\pi/4\). In particular \(\zeta R\) lies strictly inside the slit plane and \(|\zeta R|>1\) for the specified \(N,\lambda,X,Y\). Also \(|\zeta(R-A)|\le C|\zeta|h^2\le C'\) with absolute constants. Thus (3) is holomorphic there and has modulus at most \(U=C''X\sqrt{XY}\) for an effective absolute constant, which may be rounded up to a power of two. The positive real part of \(A\) controls the real exponential even on boxes far from the origin.

In the rescaled variables \(v/h,\ 2t-3\), both enlarged disks contain a fixed Bernstein ellipse about \([-1,1]\), for example with parameter \(3/2\). On the full real rectangle \([-h,h]\times[1,2]\) use the tensor Chebyshev interpolant of degree \(D\) in each variable. The two-variable coefficient bounds follow by moving the two cosine contours to the ellipse, giving \(4U(3/2)^{-i-j}\) at indices \(i,j\). Cosine-grid aliasing incurs at most twice the absolute omitted coefficient sum. Thus \(D=O(p+\log(2U))\) suffices for pointwise error \(2^{-p}\). All interpolation nodes keep \(\theta t+v>0\), even if some nodes lie outside the clipped polygon.

Use \(p=b+\lceil\log_2(2+16XY)\rceil+10\) for pointwise error, with guard bits for (3), the cosine transform and the following frequency rounding. There are at most \(XY\) physical sites across the disjoint pieces. Formula (2) evaluates the small exponent remainder directly. On real nodes very negative real exponents may be truncated to zero when the bounded prefactor times their exponential is below the requested error. All algebraic numbers and elementary functions here can be evaluated with standard interval arithmetic in polynomial bit work. Allow \(O(\log(2U)+\log(2+|\zeta|))\) extra bits when forming products and when evaluating (1) before multiplying by the spatial prefactor. Computing the grid entries to additional \(O(\log(D+2))\) fractional bits covers their errors in the \((D+1)^2\) cosine coefficients and reconstruction. Round the coefficients dyadically before converting to monomials. The binary lengths after the rational substitutions for \(v,t\) are polynomial in \(D,p,\log(2XY),\log J_0\), including the powers of \(h^{-1}\).

Since \(A=r/(2\sqrt\theta)+\sqrt\theta\,t/2\), approximate the two coefficients of \(-\gamma A/(2\pi)\) in \(r,t\) by dyadics with error at most \(2^{-p}/[100(U+1)]\) each. For \(|r|,|t|\le2\) the induced error in the exponential, times the interpolated amplitude, is less than \(2^{-p}\). Apply the rational linear phase in the physical integer coordinates and use the polynomial mark just constructed. The hard-polygon marked quadratic-phase algorithm with energy zero sums this term to absolute error \(2^{-b-3}/(J_0 H)\) per piece, where \(H\) counts the input polygon pieces after any triangulation. All precision inventories, including \(\log J_0\) for adding the pieces, enter polynomially. The spatial interpolation, frequency approximation and summation errors together are below \(2^{-b}\). [Polynomial-marked phase terminal](semiprime-recovery-2026-12-01/quadratic-phases-at-the-integer-energy-scale.md#numerical-degree-polynomial-marks-on-a-quadratic-character)

## Finite coverage of the infinite sum

For the stated shifts, \(\Re\lambda=4\pi/\sqrt{2(\sqrt{(N+s)^2+1}+N+s)}\ge N^{-1/2}\). From (1) and \(\sigma_1(n)\le n^2\) the absolute sum of all sites of product \(n\) is at most \(C n^3 e^{-\sqrt{n/N}}\). For \(n>T\), retain half the exponential as \(e^{-\sqrt{T/N}/2}\). Group the remaining sum by \(l=\lfloor\sqrt{n/N}\rfloor\). Each group has at most \(N(2l+1)+1\) integers with \(n<N(l+1)^2\). This bounds the total discarded mass by \(C_1N^4e^{-\sqrt{T/N}/2}\), with \(C_1\) bounded by an explicit convergent polynomial-geometric series. Hence \(T=\lceil C_2N(b+L+1)^2\rceil\) gives error below \(2^{-b-2}\) for a sufficiently large fixed effective \(C_2\).

Sum all dyadic rectangles whose lower product \(XY\le T\), including every integer site of each such rectangle. This covers every \(xy\le T\). Omitted rectangles consist entirely of tail sites. It avoids a curved cutoff inside a polygon. There are \(O(\log^2(2T))\) rectangles. Use \(b+O(\log\log(2T)+1)\) bits of absolute precision on each. Their total numerical angular inventory is at most \(O(\log^2(2T)\sqrt{1+|\lambda|\sqrt T})\). At the largest retained scale this is an \(N^{1/2}\operatorname{poly}(b,L)\) upper bound, with the written precision of \(s\) also charged. The formula specifies the cost of this direct contraction and leaves possible savings from combining different angular intervals open.
