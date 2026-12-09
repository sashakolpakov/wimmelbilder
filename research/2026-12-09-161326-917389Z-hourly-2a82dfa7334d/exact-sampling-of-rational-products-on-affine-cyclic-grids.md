# Exact sampling of rational products on affine cyclic grids

Fix the number of angle axes \(r\). Let \(I=[a,b]\cap\mathbb Z\) be a binary-written finite interval, and put

\[
 z_i(t)=\exp\bigl(2\pi i(k_i t+c_i)/n_i\bigr),\qquad
 w(t)=\prod_{i=1}^r\frac{U_i(z_i(t))}{D_i(z_i(t))},\qquad t\in I.
\]

Here \(n_i\ge1,k_i,c_i,a,b\) are binary integers. The univariate Laurent polynomials have exact Gaussian-rational coefficients of charged ordinary numerator and denominator bit heights. Their numerical degrees are charged. Merge products belonging to the same written angle axis, clear Laurent monomials, and cancel each univariate numerator–denominator gcd over \(\mathbb Q(i)\). Charge the resulting ordinary degrees and heights, which are polynomial in those of the original products. Reject an identically zero remaining denominator. Promise that the whole product \(w(t)\), wherever defined on the admitted interval, is real and nonnegative; its individual factors need not be real.

The algorithm first tests for an admitted zero of any remaining denominator. If one exists, it returns that parameter and declines the trace. No cancellation between different axes is inferred. Otherwise it acquires polynomial-bit denominator guards, decides whether the total mass is zero, and in the nonzero case samples the normalized law **exactly**, with polynomial expected bit work at fixed \(r\). No factorization of any \(n_i\), numerical frequency bound, supplied denominator gap, or supplied normalization bound is required. Positivity remains a promise. This is a sampler on the affine parameter \(t\); it does not replace a nonlinear push-forward by its uniform image.

## Acquiring the zero sets

An empty interval returns zero mass. The following procedure applies to any nonzero reduced numerator or denominator polynomial \(P\) of degree \(d\). A nonzero constant has no zeros. Every root of unity of \(P\in\mathbb Q(i)[Z]\) has order \(q\le8d^2\). Indeed its degree over \(\mathbb Q\) is at most \(2d\), so \(\varphi(q)\le2d\); the elementary product formula gives \(\varphi(q)^2\ge q/2\).

Enumerate \(q\le8d^2\) with \(q\mid n_i\), and every primitive numerator \(j\bmod q\). Test \(P(e^{2\pi i j/q})=0\) exactly in \(\mathbb Q(\zeta_\ell)\), where \(\ell=\operatorname{lcm}(q,4)\). Represent \(i\) and the tested root as powers of \(\zeta_\ell\), clear rational coefficient denominators, and reduce the resulting polynomial modulo the integer cyclotomic polynomial \(\Phi_\ell\). All indices and degrees here are polynomial in \(d\). This tests the original Gaussian-rational polynomial, not merely its coefficient-conjugate product. It remains valid when a cyclotomic polynomial splits over \(\mathbb Q(i)\). For \(q=1\) use its single root 1. [The torsion-root enumeration and exact field test](semiprime-recovery-2026-12-01/rational-interval-sums-on-roots-of-unity.md#exact-admitted-grid-pole-testing)

Each acquired root corresponds to the phase label \(y=j n_i/q\bmod n_i\). Its preimage consists of solutions to

\[
                         k_i t\equiv y-c_i\pmod {n_i}.
\]

Put \(g_i=\gcd(k_i,n_i)\), with \(\gcd(0,n_i)=n_i\). This is empty unless \(g_i\mid y-c_i\); otherwise it is one explicitly computed class modulo \(n_i/g_i\). Distinct root labels for an axis have disjoint preimages, since the phase at a parameter value is unique. The zero set is therefore a disjoint list of at most \(d\) classes. This also handles a zero-frequency factor that vanishes on the whole interval. Intersecting a denominator class with \(I\) immediately finds an admitted pole, if one exists.

After the denominator checks, an identically zero numerator gives zero mass. Otherwise write \(d_i=\deg U_i\). Count the complement of the union of the \(r\) numerator zero sets by inclusion–exclusion over the axes. For a selected set of axes, expand their intersection by choosing one zero class from each disjoint list. Generalized CRT, using only gcd and linear congruence calculations, makes each such intersection empty or a single progression. Count its members in \(I\) by exact floors and ceilings. The total number of progression intersections is at most

\[
                              \prod_{i=1}^r(1+d_i).
\]

Their periods have bit length at most \(\sum_i\log(2n_i)\). Thus this is polynomial work for fixed \(r\). The count is exactly the number of parameters at which every numerator is nonzero. By the denominator and positivity conditions it vanishes exactly when the total mass does. If positive, binary search with the same counts produces an actual nonzero parameter in polynomial bit work. No full parameter list or divisor list is enumerated.

## Grid gaps and a positive atom

The univariate cyclic-grid gap lemma gives an explicit integer polynomial \(G(P,n)\) in the numerical degree, ordinary coefficient height and \(\log(2n)\), such that

\[
 P(\zeta)\ne0,\quad \zeta^n=1
       \quad\Longrightarrow\quad |P(\zeta)|\ge2^{-G(P,n)}.
\]

For clarity, after clearing ordinary rational coefficient denominators and choosing the height \(H\) as in that lemma, one may take

\[
 \begin{split}
 G(P,n)&=H+d\,2^{46}(d+1)^4
       (H+\lceil\log_2(d+2)\rceil+1)
       (\lceil\log_2(n+2)\rceil+1),\qquad d\ge1,\\
 G(P,n)&=H,\qquad d=0.
 \end{split}
\]

The referenced proof uses the two-logarithm complex version of Matveev's bound for a nontorsion root near a grid point, and elementary angular separation for a torsion root. Its dependence is polynomial in the numerical degree and in ordinary coefficient heights. [Explicit gap and its primary logarithm bound](semiprime-recovery-2026-12-01/rational-interval-sums-on-roots-of-unity.md#an-explicit-gap-at-every-nonzero-cyclic-grid-value)

Apply this to each denominator that passed its admitted-zero test. It gives the required gap at every admitted point; no gap is inferred between those points. Let \(G_i=G(U_i,n_i)\), and choose a rational \(M_i\ge\max(1,\|D_i\|_1)\) of polynomial bit length. At every acquired nonzero parameter, positivity gives

\[
       w(t)=|w(t)|\ge Z_*:=\prod_{i=1}^r 2^{-G_i}/M_i>0.
\]

Hence \(Z_*\) also bounds the total mass below. If an implementation normalizes its trace by the number of parameter values, divide the bound by that number as well. The logarithmic size of this bound is polynomial. No cancellation between separately signed products is used: this argument supplies no normalization bound for a signed sum of products across independent binary harmonics.

## Exact normalized sampling

The affine-orbit trace theorem computes the mass on any subinterval \(J\subseteq I\) to absolute error \(2^{-p}\), in polynomial bit time at fixed \(r\). Translate \(J\) to an interval starting at zero and replace each offset by \(c_i+k_i\min J\); this is exactly its one-parameter affine-box input. It keeps the modular carries and the correlations between the angle axes. The acquired denominator guards hold on every subinterval. [Absolute affine-orbit traces](affine-orbit-traces-of-products-of-rational-phases.md#summing-the-local-approximations)

Let \(Z>0\) be the total mass. Compute \(Z\) and any cumulative prefix mass with certified absolute errors at most \(2^{-p}Z_*/32\). For \(p\ge1\), positivity and prefix mass at most \(Z\) give a normalized cumulative interval of width less than \(2^{-p}\), after enlarging the interval for division. The extra working precision is polynomial because \(\log^+(1/Z_*)\) is polynomial. Equivalently compare a uniform tape multiplied by \(Z\) with the unnormalized prefix.

Draw one uniform number in \([0,1]\) by a fair-bit tape, revealing bits as needed. Binary search the ordered parameter interval using those cumulative probabilities. If a comparison is unresolved, increase precision and retain the same tape. There are at most \(|I|+1\) distinct cumulative boundaries. At precision \(p\), the probability that any boundary is within \(O(2^{-p})\) of the uniform number is \(O((|I|+1)2^{-p})\). Start at \(p=\lceil\log_2(|I|+1)\rceil+O(1)\) and refine. Each precision stage needs at most \(O(\log(2+|I|))\) prefix calls. The geometric refinement tail proves almost-sure termination and polynomial expected work. Repeated boundaries from zero-weight intervals cause no problem. The output has exactly the required normalized distribution; no finite-precision sign decision replaces the zero test.

For example, fixed-many factors

\[
 \prod_i\frac{1-\rho_i^2}
 {(1-\rho_i z_i(t))(1-\rho_i z_i(t)^{-1})},\qquad
                0\le\rho_i<1\ \text{rational},
\]

give an implicit family of periodic peaks with arbitrary binary slopes. Their denominator guard also follows directly from \((1-\rho_i)^2\), whose logarithmic cost is charged. The source samples this family without writing all its peak centers. It does not establish useful cofactor mass. Replacing an affine phase by \(t^2-1\bmod n\), or replacing the factored weight by an unrelated rational function on a modular inverse graph, needs the corresponding actual push-forward or joint contractor. The fixed-dimensional affine calculation does not supply it.

The automatic pure-product normalization and exact sampling transfer were developed in the root discussion. The cyclic gap and affine trace proofs are the cited prior sources. No arithmetic target experiments were used.

## Joint Fejér-label interval queries

There is also a polynomial-bit cumulative-mass contractor for an entire Fejér label, including a binary width. Supply \(n\ge1\), an integer stride \(s\), and \(B\ge2\). From a drawn parameter \(t\), issue a label \(a\in\{0,\ldots,B-1\}\) with probability

\[
 K_B(st/n-a/B),\qquad
 K_B(v)=\frac1{B^2}\left|\sum_{j=0}^{B-1}e^{2\pi i jv}\right|^2.
\]

The labels sum to one at each \(t\). For any supplied integer interval \([A,C]\subseteq[0,B-1]\), the unnormalized label mass is

\[
 \sum_{\substack{t\in I\\ A\le a\le C}} w(t)K_B(st/n-a/B).
 \tag{1}
\]

This is acquired without listing the \(B\) labels. Put \(H=nB\) and introduce the two affine angles

\[
 z=e_H(Bst-na),\qquad y=e_n(Bst)=z^B.
\]

Away from \(z=1\), the additional weight is the product of two univariate rational factors

\[
              K_B(st/n-a/B)
       =\frac{2-y-y^{-1}}{B^2(2-z-z^{-1})}.                 \tag{2}
\]

At every occupied point with \(z\ne1\), its denominator before the \(B^2\) factor is \(|1-z|^2\ge16/H^2\). Both parameters \(t,a\) range over written boxes, and the original \(r\) axes together with these two new axes are affine in those parameters. Thus the fixed-dimensional panel proof has the required logarithmic guards on this part of the domain.

The points with \(z=1\) are handled separately and exactly, with \(K_B=1\). Their condition is the explicit linear congruence \(H\mid Bst-na\). To implement the split, make label zero on the canonical \(z\)-axis a singleton panel and partition its remaining labels \(1,\ldots,H-1\) by the usual pole panels. In each Cartesian panel the proof already introduces a quotient variable for this axis, with
\(Bst-na-Hh\) lying in its panel. On the zero singleton this is a linear equality, and we omit both new rational factors. On every other panel use (2); the pole is excluded there. Count empty panels before evaluation, just as in the trace proof. The number of axes and lattice variables stays fixed. This explicit modification of that proof prices the mask; it is not an invocation of an unspecified nonlinear clipping oracle. The relation \(y=z^B\) holds on every occupied tuple and justifies the value on the patched singleton.

It follows that (1) is finely computable in polynomial bit time in the earlier data, \(\log(2n),\log(2B)\), the stride length and the requested bits. Sum over all labels to recover exactly the same total \(Z\) as before, so the acquired \(Z_*\) also pays normalized interval masses. Reusing one uniform tape and binary-searching label intervals gives an exact label sampler. More usefully for the next argument, every label interval has a deterministic absolute-accuracy contractor. Its cost depends on \(\log B\), not numerical \(B\).

## Heavy labels and a test for positive corrections

Let \(\nu\) be this acquired label law. Given a rational threshold \(0<\tau\le1\), all labels with \(\nu(a)\ge\tau\) can be listed in \(O(\tau^{-1}\log(2B))\) normalized interval queries. At each node of the binary interval tree approximate its mass to error at most \(\tau/16\); retain the node when the estimate is at least \(\tau/2\). An interval of true mass at least \(\tau\) survives. Every retained interval has true mass at least \(7\tau/16\), so at each depth at most \(16/(7\tau)\) disjoint nodes survive. The final list has \(O(\tau^{-1})\) labels and includes every requested heavy atom. All numerical guards use the acquired \(Z_*\).

Here is a factoring application of this positive contractor. Suppose \(n\) is an odd composite and a native lag law has a proper divisor \(P\mid n\), in a supplied band \(X\le P<2X\), with probability at least \(\gamma>0\). Take a positive stride
\(n/(16X)\le s\le n/(8X)\), and \(B\ge64\). The phase of that atom lies in \([1/16,1/4)\), so a nearest label \(a_*\) has native label mass at least \(4\gamma/\pi^2\) and

\[
              \left|P-\frac{n a_*}{sB}\right|
                           \le \frac{n}{2sB}\le \frac{8X}{B}.       \tag{3}
\]

The published complete divisor-window receiver tests the corresponding interval for all divisors in
\(O((1+n^{1/4}/B)\operatorname{poly}(\log n))\) work. This statement concerns the actual integer divisor \(P\), which may be composite; a proper divisor already splits \(n\). [Complete windows and the unsquared cofactor receiver](fejer-labels-from-dyadic-banks-and-divisor-window-receivers.md#an-unsquared-label-gives-an-all-input-conditional-receiver)

Apply the heavy-label search to \(\nu\) with \(\tau=\gamma/16\), and test (3), intersected with the band and the proper-divisor range, at every listed label. The total window work is
\(O(\gamma^{-1}(1+n^{1/4}/B)\operatorname{poly}(\log n))\), in addition to the polynomial-bit trace queries. If these tests do not find a factor, then \(\nu(a_*)<\gamma/16\).

In particular, consider a positive correction representation of the native label law
\(\mu=(1-R)\nu+R\rho\), where \(\rho\) is any probability law and the closed branch has exactly the acquired law \(\nu\). If the window tests fail, then

\[
 R\ge \mu(a_*)-\nu(a_*)
   >\left(\frac4{\pi^2}-\frac1{16}\right)\gamma>\gamma/3.
\]

Thus this implicit rational-center proposal either gives a factor through paid windows or requires an opening probability of order \(\gamma\) in that correction format. The statement remains valid for input-dependent coefficients satisfying the displayed input contracts. It does not bound arbitrary signed corrections, and it is not a factoring lower bound. If an implementation charges an independent factoring routine on every open branch, its displayed expected charge retains the corresponding factor \(R\); no saving follows by describing the centers implicitly.

At the existing cold cofactor band \(\gamma\) is an inverse polynomial in \(\log n\). With \(B\) of order \(n^{1/4}\exp(-O((\log n)^{1/4}(\log\log n)^{3/4}))\), the heavy-label tests have the target-scale invoice whenever the remaining written data have that scale. No all-input choice of these rational weights with the required native cofactor visibility is established here.
