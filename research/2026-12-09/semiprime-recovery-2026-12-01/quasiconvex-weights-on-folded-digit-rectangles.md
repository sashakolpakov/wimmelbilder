# Quasiconvex weights on a folded digit rectangle

Let N≥3 be odd, B>N a power of two, and M=4B². On the complete inverse graph modulo M write
\[
 c=[x+By]_M=a+Bh,\qquad a\in\{1,3,\ldots,B-1\},\quad 0\le h<4B. \tag{1}
\]
This is a bijective reindexing by a full rectangle: for each odd c, the equation x²−cx+BN=0 modulo M has one odd root, since its derivative 2x−c is odd and the unique root modulo two lifts uniquely. Forward and inverse evaluation cost polynomial bit work. Every proper exact factor pair pq=N occurs at (a,h)=(p,q), since p,q≤N/3<B/3 and p+Bq<M. Conversely ah=N gives that word. Let T_N be this set of ordered proper pairs, including a square pair once. The smallest eligible B has O(log N) bits. [Folded-label acquisition](global-polynomial-banks-on-folded-inverse-sums.md)

Let W be finite and nonnegative on this grid and let P(a,h) be a complex polynomial of degree at most d in each variable. Set
\[
 \mathcal E(P)=\sum_{a,h}W(a,h)|P(a,h)|^2>0,\qquad
 \mathcal E_T(P)=\sum_{(p,q)\in T_N}W(p,q)|P(p,q)|^2. \tag{2}
\]
The row h=0 may be omitted throughout. These are full-grid energies, not energies after an arbitrary clip.

## Separate quasiconvexity

Assume every horizontal and vertical restriction of W is quasiconvex on its ordered grid: an intermediate value is at most the maximum of the endpoint values. Then
\[
 \frac{\mathcal E_T(P)}{\mathcal E(P)}
 \le\min\left(1,\frac{192(d+1)^2}{\sqrt N}\right). \tag{3}
\]
This contains no divisor-count factor and holds also when N has small prime factors.

We use the finite polynomial inequality
\[
 |p(j_0)|^2\le\min\left(1,\frac{64(d+1)^2}{K}\right)
                  \sum_{j=0}^{K-1}|p(j)|^2 \tag{4}
\]
on any K-point arithmetic progression, at any of its sites. Its elementary proof rotates the polynomial at its continuous maximum, applies the scaled Markov derivative bound, and counts grid points on an interval where the modulus remains at least half the maximum. If K−1<8d² the displayed nontrivial bound exceeds one; constants and singletons are immediate. [Full finite proof](factor-recovery-from-positive-affine-resolvents.md#discrete-polynomial-bound)

At a target site z of a quasiconvex sequence, one whole side, including z, has weight at least W(z). Indeed, if some left site has smaller weight, every right site must have weight at least W(z); otherwise the whole left side works. Zero target weight is harmless.

For a true pair with q≥√N, both sides on the h-row contain q consecutive sites, using [1,q] or [q,2q−1]. They fit because q<B/3. On a dominating side, (4) gives
\[
 W(p,q)|P(p,q)|^2\le\frac{64(d+1)^2}{q}
                         \sum_hW(p,h)|P(p,h)|^2.
\]
Distinct true pairs have distinct p, so summing disjoint rows contributes at most 64(d+1)² E(P)/√N. All remaining pairs have p>√N. The odd a-grid contains K=(p+1)/2 sites on either side of p: the left ends at one, and the right at 2p−1<B. The same argument gives 128(d+1)²/p times the full column energy. Distinct true pairs have distinct q, so the column sum contributes at most 128(d+1)² E(P)/√N. This proves (3), with squares only in the first part.

## Joint quasiconvexity

If W extends to a continuous quasiconvex function on the continuous rectangle, there is also the stronger point bound and its summed consequence
\[
 W(p,q)|P(p,q)|^2\le\frac{8192(d+1)^4}{N}\mathcal E(P),\qquad
 \frac{\mathcal E_T(P)}{\mathcal E(P)}
 \le\min\left(1,\frac{8192(d+1)^4\tau(N)}N\right). \tag{5}
\]
This is the joint halfspace argument supplied by the companion and parent review.

Fix a true z=(p,q). In the interior of a centered comparison rectangle about z, its strict lower sublevel {W<W(z)} is open and convex. If nonempty, separation from z puts it strictly on one side of a hyperplane through z. The signed coordinate quadrant selected by the normal therefore has W≥W(z); continuity includes its axes and boundary. If the lower set is empty, any quadrant works. No separating oracle is required: this quadrant is used only in the inequality.

Choose K_a=(p+1)/2 odd-coordinate sites and K_h=q consecutive h-sites in that quadrant, starting at z. They lie in the domain and K_a K_h≥pq/2=N/2. Two applications of (4) and W≥W(z) on the whole Cartesian block yield (5). The elementary effective divisor estimate τ(N)=exp(O(log N/log log N)) makes the last bound N^(−1+o(1))(d+1)^4. [An explicit effective divisor bound](../divisor-multiplicity-and-affine-charts-for-the-reciprocal-moment.md)

## An overlap refinement with polynomial parameters

There is also an absolute constant C such that, under the continuous joint-quasiconvex hypothesis,
\[
 \mathcal E_T(P)/\mathcal E(P)
 \le\min\{1,C(d+1)^4L^2N^{-3/4}\},\qquad L=\operatorname{bitlen}N. \tag{6}
\]
This is weaker asymptotically than (5) with the effective divisor bound, but uses only polynomial parameters rather than a divisor-count factor.

Partition targets by which coordinate is the smaller operand p (assign equality to one orientation), then by 2^j≤p<2^(j+1). Put W_j=2^floor(j²/L). Center a comparison rectangle at each (p,q), with halfwidth W_j/4 in the smaller coordinate and q/4 in the larger. These rectangles fit in the full digit domain. The same separating-quadrant argument produces a dominating Cartesian block with at least W_j/8 sites in the smaller coordinate and q/8 in the larger, using the appropriate step one or two and always including the target. For W_j<8 a singleton in that coordinate suffices. Tensorizing (4) bounds each target energy by C(d+1)^4/(qW_j) times its block energy.

For a fixed orientation and band, any one grid site belongs to blocks whose smaller operands lie in an interval of length W_j/2. Such an interval meets at most two aligned windows of W_j consecutive integers. The actual uniform small-root proof supplies a bound of 8(4L−1) divisors of the given exact bit length per aligned window: its eight nonzero polynomials, each of degree at most 4L−1, capture every such divisor simultaneously. For W_j<8 direct counting gives the same bound. The polynomials depend on N, j and the window, not on a selected divisor. Thus these blocks overlap at most O(L) times. [Uniform lattice and complete root lists, Section 2](factor-recovery-from-affine-outside-window-projections.md#2-the-small-root-receiver-and-a-uniform-proof)

Write q_j=N/2^(j+1). Since j≤log2√N≤L/2,
\[
 q_jW_j\ge N\,2^{j^2/L-j-2}\ge N\,2^{-L/4-2}\ge N^{3/4}/8.
\]
Summing block energies gives C(d+1)^4 L/(q_jW_j) times the full energy per band. There are at most L bands and two orientations, proving (6). This use of the small-root theorem is an overlap bound; no factor, window, or target location is supplied or searched in this argument.

## Actual source scope

For a supplied common weight
\[
 W(a,h)=\prod_{\nu=1}^k|L_\nu(a,h)|^{-e_\nu}, \tag{7}
\]
with rational affine forms and positive binary exponents, assume each active form has no real zero anywhere in the continuous rectangle. Then log W is convex, so both results apply independently of numerical exponent size. The existing real-affine polygon theorem actually acquires the Gram of a written polynomial bank with this common weight, and every supplied rectangular prefix, in time polynomial in its written input, numerical degrees, and accuracy bits. The odd a-grid is an explicit lattice coset. All monomials of bidegree at most d give (d+1)² features. Every coherent combination remains a polynomial of that bidegree, so (3) and (5) hold simultaneously for every coefficient vector, including N-dependent choices. [Fine-relative polynomial Grams](../fine-relative-grams-for-real-affine-powers-on-lattice-polygons.md)

The full cited source also allows zero lines between integer sites by partitioning into sign cells. Such a weight can peak next to an interior pole line and need not be quasiconvex on a full row or column. It is not covered by (3) merely because each separate sign cell is log-convex. Additional clips can remove the required dominating intervals. Log-concave Gaussian envelopes and nonpolynomial digit functions are separate cases. The following corollary covers one additional family of different weighted profiles, not arbitrary coherent mixtures. Clearing different denominators into a common numerator must charge the resulting ordinary degree.

## Distinct single-affine profiles

A previously proved row inequality also gives a full-rectangle bound for
\[
 g(a,h)=\sum_{i=1}^k\frac{P_i(a,h)}{L_i(a,h)^{m_i}}, \tag{8}
\]
where each real affine denominator is strictly positive on the whole continuous rectangle, each numerator has bidegree at most d, and the positive integer powers have arbitrary sizes and spread. Let
\[
 J(v)=v\left(1+\binom{v+1}{3}\right),\qquad
 \mathcal B(k,d)=8J(2k(d+1))^3.
\]
The inherited one-dimensional bound is point energy at most \(\mathcal B(k,d)/(\delta+1)\) times the full section energy, where delta is the number of sites to the nearer endpoint. It holds for complex coefficients and depends on neither the powers nor the coefficient heights. [Arbitrary signed positive-affine powers](factor-candidates-from-arbitrary-positive-affine-reciprocal-powers.md)

Apply that inequality to rows for true q≥√N and columns for the remaining true p>√N. On a row delta+1≥q; on the odd column delta+1=(p+1)/2. The same disjoint-matching sum used above proves
\[
 \frac{\sum_{(p,q)\in T_N}|g(p,q)|^2}{\sum_{a,h}|g(a,h)|^2}
 \le\min\left(1,\frac{3\mathcal B(k,d)}{\sqrt N}\right) \tag{9}
\]
whenever the denominator is positive. The original row proof is an analytic polynomial inequality; it does not require the other grid sites to be proper factor candidates. Thus inclusion of h=0 or a=1 does not invalidate its use here. Pair contractions in (8) are products of two real-affine powers with polynomial marks, within the existing scalar polygon interface; a uniformly conditioned coherent Gram is not inferred from entrywise accuracy.

Put Q_N=(log N)^(1/4)(log log N)^(3/4). A common-weight bank of ordinary degree exp(O(Q_N)) in this separately quasiconvex full-rectangle class cannot have proper true-energy fraction exp(−O(Q_N)) for growing N, by (3). This is a restriction on the proposed source family, not a lower bound for other banks, clipped domains, or factoring algorithms. It does not establish the all-input L_N[1/4,O(1)] goal.
