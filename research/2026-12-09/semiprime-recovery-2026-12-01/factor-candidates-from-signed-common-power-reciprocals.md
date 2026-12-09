# Factor candidates from signed reciprocal powers on an interval

Fix a positive target \(N>1\), a finite set of proper row operands \(X\), and a complete cofactor progression
\[
 Y_j=Y_0+s j,\qquad 0\le j<n,\quad s>0,
\]
of proper candidates, with one word per Cartesian pair. Consider row amplitudes
\[
 g_X(Y)=\sum_{i=1}^{k}
       \frac{P_{i,X}(Y)}{(a_i(X)+b_i(X)Y)^{m_i}},
\tag{1}
\]
where all denominator coefficients are real, each denominator is strictly positive on the whole real cofactor interval, the exponents \(m_i\ge1\) are integers, and the numerators are ordinary scalar polynomials in \(Y\) of degree at most \(d\). Numerator coefficients may be complex, with arbitrary cancellation. All coefficients and exponents may depend on \(X\). Assume at most \(k\ge1\) terms and exponent spread \(\max_i m_i-\min_i m_i\le\Delta\) on each row. The row-dependent common offset of the exponents need not be bounded.

Put \(R=k(d+\Delta+1)\). At any site \(j_*\), with \(\delta=\min(j_*,n-1-j_*)\),
\[
 |g_X(Y_{j_*})|^2
 \le\min\left\{1,\frac{64R^3}{\delta+1}\right\}
              \sum_{j=0}^{n-1}|g_X(Y_j)|^2.
\tag{2}
\]
Consequently, if positive total squared mass has true-product fraction at least a supplied rational \(0<\eta\le1\), some true cofactor occurs among the first or last \(\min\{n,\lceil64R^3/\eta\rceil\}\) sites. Listing these sites and testing division acquires a proper factor. The bound pays neither the numerical common exponent nor the heights of unknown coefficients. Zero rows may be discarded; an empty bank has zero mass and no visibility promise.

## A positive-kernel interpolation comparison

Let \(\mathcal K(z,t)=\sum_{\ell\ge0}A_\ell z^\ell t^\ell\), with \(A_\ell>0\) and convergence at the arguments considered. For distinct \(0\le z_1<\cdots<z_q\) and positive distinct nodes \(0<t_1<\cdots<t_q\), interpolation in \(\operatorname{span}\{\mathcal K(z_i,t)\}\) is nonsingular. Its cardinal coefficients for evaluation at zero satisfy
\[
 |L_i(0)|\le\prod_{\ell\ne i}
                  \frac{t_\ell}{|t_i-t_\ell|}.
\tag{3}
\]
The right side is the absolute ordinary polynomial cardinal coefficient.

For a finite truncation, Cauchy–Binet expands the interpolation determinant into
\[
 \sum_{0\le r_1<\cdots<r_q}
 \left(\prod_{j=1}^q A_{r_j}\right)
       \det(z_i^{r_j})\det(t_i^{r_j}).
\tag{4}
\]
Every term is nonnegative; the term \(r_j=j-1\) is strictly positive. A generalized Vandermonde is the ordinary Vandermonde times a Schur polynomial with nonnegative coefficients. Replacing \(t_i\) by zero multiplies the absolute ordinary Vandermonde by the right side of (3), and can only decrease the Schur factor. Terms with \(r_1>0\) vanish in that replacement. The surviving replacement determinants all have the same sign, so the determinant ratio is bounded term by term. Cramer's rule proves (3).

Pass to the infinite kernel by entrywise convergence and continuity of determinants. The positive leading term keeps the denominator away from zero throughout truncations of degree at least \(q-1\). This handles \(z_1=0\) as well. The required algebraic facts are the tableau definition and bialternant identity in Grinberg–Reiner, *Hopf Algebras in Combinatorics*, equation (2.4), printed p.18, and Corollary 2.38, printed p.28. [Tableau positivity](https://sites.math.washington.edu/~billey/colombia/references/Grinberg.Reiner.HopfComb.pdf#page=18) · [Bialternant identity](https://sites.math.washington.edu/~billey/colombia/references/Grinberg.Reiner.HopfComb.pdf#page=28)

## Common powers and arithmetic distance grids

First take a sum of \(K\) reciprocal affine functions with one common real exponent \(m>0\) and constant, possibly complex numerators. Center a symmetric window of \(\delta\) sites at the target and put \(x=(j-j_*)/\delta\). When \(\delta>0\), the normalized sum is
\[
 f(x)=\sum_i c_i(1-\lambda_i x)^{-m},\qquad |\lambda_i|<1.
\]
The strict slope inequalities follow from positivity at both window endpoints. Its even part is
\[
 f_{\mathrm e}(x)=\frac{f(x)+f(-x)}2
 =\sum_i c_i\mathcal K_m(\lambda_i^2,x^2),\qquad
 \mathcal K_m(z,t)=
 \sum_{\ell\ge0}\frac{(m)_{2\ell}}{(2\ell)!}z^\ell t^\ell.
\tag{5}
\]
Here \((m)_r=m(m+1)\cdots(m+r-1)\), with \((m)_0=1\). The coefficients are positive and the series converges for \(zt<1\). Merge duplicate \(\lambda_i^2\), including opposite slopes, and delete zero combined coefficients. There remain \(q\le K\) parameters. Complete cancellation gives \(f(0)=0\), which is harmless; otherwise \(q\ge1\).

For \(\delta\ge q\), let \(T=\lfloor\delta/q\rfloor\). At each integer scale \(c=1,\ldots,T\), interpolate \(f_{\mathrm e}\) at \(x=cj/\delta\), \(j=1,\ldots,q\). The ordinary cardinal coefficients for the squared nodes are
\[
 |\ell_j(0)|=
 \frac{2(q!)^2}{(q-j)!(q+j)!}\le2.
\tag{6}
\]
Equation (3) gives the same bound for the kernel coefficients. Cauchy–Schwarz and evenization yield
\[
 |f(0)|^2
 \le2q\sum_{j=1}^q
       \big(|f(cj/\delta)|^2+|f(-cj/\delta)|^2\big).
\]
Sum over \(c\). Each physical offset appears in at most \(q\) products \(cj\), so, writing \(S\) for the full row squared norm,
\[
 |f(0)|^2\le\frac{2q^2}{T}S
       \le\frac{4q^3}{\delta}S
       \le\frac{8K^3}{\delta+1}S.
\tag{7}
\]
If \(\delta<q\), including \(\delta=0\), the trivial point-mass bound proves (7). The arithmetic-grid averaging in this step was supplied by the parallel convex investigation. It replaces an exponential interpolation bound by a polynomial one.

## Polynomial numerators through shared derivative values

The bound (7) passes to limits on the finite row grid of sums using at most \(K\) common-power terms. Coefficients in such a limit may be unbounded: (7) is uniform in them, and both sides are continuous in the finitely many function values.

Normalize each affine denominator at the centered window as \(1-\lambda_i x\), absorbing its positive constant into the numerator. For a fixed common exponent \(m_0>0\),
\[
 \partial_\lambda^j(1-\lambda x)^{-m_0}
   =(m_0)_j x^j(1-\lambda x)^{-m_0-j}.
\tag{8}
\]
At a fixed slope, every linear combination of derivative values of orders \(0,\ldots,r\) is a limit of a linear combination of the same \(r+1\) nearby-slope functions. Use the shared nodes \(\lambda,\lambda+\epsilon,\ldots,\lambda+r\epsilon\) and the usual finite differences, then let \(\epsilon\) tend to zero. The original strict positivity on the whole compact cofactor interval ensures that all these denominators remain positive there for sufficiently small \(\epsilon\), not merely on the centered window. The same observation works for slope zero. These derivative representations are proof devices; no derivative coefficients or small \(\epsilon\) are computed by the factor algorithm.

Let \(m_*=\min_i m_i\). If \(m_*>d\), choose \(m_0=m_*-d\ge1\) and \(r_i=m_i-m_0\). On the common denominator \((1-\lambda_i x)^{m_i}\), the derivative numerators in (8) are nonzero scalar multiples of
\[
 x^j(1-\lambda_i x)^{r_i-j},\qquad 0\le j\le r_i.
\]
Their least degrees are \(j\), with nonzero coefficients, so they form a basis for all polynomials of degree at most \(r_i\). Since \(r_i\ge d\), they represent the original numerator. Across all terms, at most
\[
 K=\sum_i(r_i+1)\le k(d+\Delta+1)=R
\tag{9}
\]
nearby-slope common-power functions suffice in the limit.

If \(m_*\le d\), use common exponent one. For each nonzero slope, divide its numerator by \((1-\lambda_i x)^{m_i}\). The quotient is a polynomial of degree at most \(d\); the strictly proper remainder is a combination of derivative values of orders \(0,\ldots,m_i-1\) of the power-one kernel, by the same triangular basis argument. Constant-denominator terms are polynomials and need no such remainder. Combine all polynomial parts into one polynomial of degree at most \(d\), represented by derivative values of orders \(0,\ldots,d\) at slope zero. Thus the whole function is a limit of sums with at most
\[
 K\le d+1+\sum_i m_i
       \le d+1+k(d+\Delta)
       \le2k(d+\Delta+1)=2R
\tag{10}
\]
common-power-one terms. No bound on the division coefficients is needed. Equations (7)–(10) give (2), since \(8(2R)^3=64R^3\). The generalized numerator argument requires integer exponents; the constant-numerator common-power result (7) itself holds for every common positive real exponent.

## Actual endpoint acquisition

The true-product relation is a matching on the row and cofactor sets. Averaging conditional row fractions with the row squared norms shows that some true pair of positive weight has conditional fraction at least \(\eta\). Equation (2) puts its cofactor within the claimed endpoint inventory. Scan the union of the two lists, divide \(N\) by every candidate, and verify properness. There are at most
\[
 \min\{n,\ 2\lceil64[k(d+\Delta+1)]^3/\eta\rceil\}
\tag{11}
\]
tests, each costing polynomial bit work in the operand and domain descriptions. No row enumeration is needed. Empty domains are skipped and \(n=1\) needs one test. All supplied domains and failed attempts are charged.

This algorithm does not acquire the amplitudes, their derivative values, a common expanded denominator, or a positive Gram direction. The limiting arguments prove completeness of the explicit integer list; they are not numerical subroutines. In particular, large common exponents and unknown coefficient heights do not enter (11). If coefficients are supplied as part of an input, reading that written input retains its cost. Positive mixtures of these squared amplitudes, with common parameter bounds and domains, inherit the endpoint conclusion by weighted averaging.

The [earlier positive-affine-resolvent bound](factor-recovery-from-positive-affine-resolvents.md) clears denominators and charges their total exponent. The present argument removes the common exponent from that invoice and permits unrelated ordinary polynomial numerators. It uses more than a bound on real zero counts. Borwein–Erdélyi's Theorem 2.2 supplies an exponent-independent pointwise \(L^q\) inequality for real exponential sums, but its hypotheses do not include these reciprocal functions. The positive-kernel argument here establishes the required discrete statement directly. [Borwein–Erdélyi, printed p.4](https://people.tamu.edu/~terdelyi/papers-online/remez7.pdf#page=4)

The numerator degree is ordinary scalar degree in \(Y\). A low-degree polynomial in its individual physical bits need not have that degree. Further masks deleting comparison sites, non-affine denominator readings, and interior poles are outside (1). In particular \(1/[1+C(XY-N)]\) generally fails denominator positivity on a broad occupied box. The [log-convex digit-profile result](factor-candidates-from-log-convex-digit-profiles.md) concerns a different physical-bit class and is not substituted for the proof above.

For \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\), a supplied domain family acquired in \(\exp(O(Q_N))\) work and satisfying
\[
 \log(k+d+\Delta+1)+\log(1/\eta)=O(Q_N)
\]
has an \(\exp(O(Q_N))\) endpoint search under the stated visibility premise. No all-input arithmetic coverage theorem for that premise is asserted. The positive operation is the explicit scan (11); a profile of the stated form certifies that one of its candidates is a factor.
