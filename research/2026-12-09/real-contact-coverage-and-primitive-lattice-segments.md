# Real contact coverage and primitive lattice segments

Write \(W(x,y)=(N/(xy))^E\) on a convex subset of the positive cap \(xy\ge N\). Covering a real arc of \(xy=N\) by nonnegative functions with convex upper levels forces a cost proportional to the arc's angular length times \(\sqrt E\), when the sum also obeys an upper bound at the real midpoints. Matching weights only on integer sites permits two-point moves along primitive lattice segments. Both statements concern the representation of a weight. Implementing a draw from one of its conditional laws is a separate operation.

## The real contact bound

Let \(E\ge1\), \(z(u)=(\sqrt N e^{-u/2},\sqrt N e^{u/2})\), so \(u=\log(y/x)\). Suppose \(k\) nonnegative quasiconcave functions have sum at least \(c>0\) on \(z(u)\) for \(u\) in a measurable set of length \(A\), with measurable traces there. Suppose also that the sum is at most \(C W\) at every midpoint of two of these contacts, including coincident contacts. One only needs the functions to be quasiconcave along the joining chords. Then

\[
                         k C\ \ge\ \frac{c A\sqrt E}{2\pi}.                 \tag{1}
\]

Indeed the product of the midpoint coordinates is \(N\cosh^2((u-v)/4)\). For one component \(\phi\), if both contacts have value at least \(t>0\), quasiconcavity gives

\[
                 t\le C\,\operatorname{sech}^{2E}((u-v)/4).
\]

Thus its level set of contact angles has diameter at most \(4\operatorname{arcosh}((C/t)^{1/(2E)})\) for \(0<t\le C\), and it is empty for \(t>C\). Its length is bounded by its diameter even when its trace has gaps. Integrating the lengths of these level sets bounds the integral of \(\phi\) over the contact angles by

\[
 4C\int_0^\infty\operatorname{sech}^{2E} s\,ds
 \le 4C\int_0^\infty\frac{ds}{1+Es^2}
 =2\pi C/\sqrt E .
\]

The first expression integrates the inverse of the decreasing function \(C\operatorname{sech}^{2E}s\). The inequality uses \(\cosh^2 s\ge1+s^2\) and \((1+s^2)^E\ge1+Es^2\). Sum over the components and use the contact lower bound to get (1).

For \(m\) distinct contacts with angular spacing at least \(\Delta>0\), a nonempty level set has at most one plus its diameter divided by \(\Delta\) contacts. Integration now gives

\[
                k C \ \ge\ \frac{cm}{1+2\pi/(\Delta\sqrt E)} .
\]

The same proof applies to a separated subset of a larger contact set. It requires the upper estimate on all its pairwise midpoints, even if just the contacts themselves are integer sites.

## A lattice-only decomposition for any nonnegative array

Let \(\Omega\) be the finite set of lattice sites of the proper cap \(2\le x,y<N,\ xy\ge N\), optionally restricted to \(x\le y\). Give these sites any nonnegative masses \(W_z\) of total \(Z>0\). Call distinct sites \(z,t\) visible to each other when \(\gcd(|z_x-t_x|,|z_y-t_y|)=1\), including horizontal and vertical unit steps. The closed segment between visible sites is convex and its only lattice points are its endpoints.

For every unordered pair of visible sites install a component \((W_z W_t/Z)\mathbf1_{[z,t]}\). For a distinct pair that fails visibility, put that same height separately on the two singleton components \(\{z\}\) and \(\{t\}\). For each diagonal pair add \((W_z^2/Z)\mathbf1_{\{z\}}\). All components are nonnegative and quasiconcave. Their sum at site \(z\) is exactly \(W_z\).

In a Gibbs sweep, first choose a component according to its contribution at the current site \(z\) of positive mass, then draw a lattice site according to that component. Equivalently draw \(t\) from \(\pi_t=W_t/Z\). If \(z,t\) are visible, move to \(t\) on a fair coin, otherwise keep \(z\). In particular the stationary directed flow across any visible pair is exactly \(W_zW_t/(2Z^2)\). The rule has a short description whenever the domain and point weights do. The pair labels can number \(\Theta(|\Omega|^2)\). The common factor \(1/Z\) may be omitted for the normalized Gibbs law. The conditional draw in this representation already calls for sampling the complete weighted array.

## An explicit false word on the canonical cap

For any odd composite \(N\), the legal word \(z_*=(2,(N+1)/2)\) has product \(N+1\). It is visible to every true word \((p,q)\) with \(pq=N\), including true words on the ordered half. Indeed

\[
              2\big((N+1)/2-q\big)=(p-2)q+1 .
\]

A common divisor of the two coordinate differences must divide one. Thus the primitive-segment sweep started at this public false word hits a true word with probability exactly \(\pi(xy=N)/2\). At \(E\ge160N\operatorname{bitlen}(N)\), the unnormalized false mass is at most \(N^2e^{-E/(2N)}<1/100\), and at least one true word has mass one, giving a constant hit probability. For even composite \(N\), \((2,N/2)\) already lies on the target. [High-exponent full-box bound](two-affine-powers-on-one-convex-hyperbola-cap.md)

There is also a stationary contrast at the **fixed choice \(E=N\)**. Let \(N=pq\) with distinct odd primes \(6/5\le q/p\le2\), and select the true word \(t=(p,q)\). Here \(W_{z_*}=(1+1/N)^{-N}\ge e^{-1}\). For every fixed \(\eta>0\), \(Z\le C_\eta N^\eta\). Indeed the products \(N+j\) for \(0\le j\le N\) have multiplicity at most \(\tau(N+j)\ll_\eta N^\eta\) and weight at most \(e^{-j/2}\). The rest contribute at most \(N^2 2^{-N}\). For the elementary divisor bound, \(v+1\le\ell^{\eta v}\) at every prime \(\ell\ge2^{1/\eta}\), and each of the finitely many smaller primes contributes a bounded factor \(\sup_v(v+1)/\ell^{\eta v}\).

The tent centered at \(\log(q/p)\), of angular width \(N^{-1/4}\) or smaller, equals one at \(t\) and zero at \(z_*\) for all sufficiently large \(N\). The two directed terms of this edge in its stationary Dirichlet energy contribute \(W_tW_{z_*}/(2Z^2)\gg_\eta N^{-2\eta}\). Taking \(\eta<1/8\) excludes a uniform \(O(N^{-1/4})\) energy bound for this lattice-only class. The real midpoint of these same two words has product at least \(pN/8\), so its canonical weight is at most \((8/p)^N\), while the segment contributes \(W_{z_*}/Z\) there. This discrepancy persists even though the lattice data are exact. By contrast, the two swapped true words have an integer midpoint for odd primes, so their direct chord is constrained even by lattice values.

## A uniform word at the high exponent

The same sweep has average one-step true-hit probability at least \(c_0\pi(xy=N)\) from a uniformly initialized legal word, for an absolute \(c_0>0\) and sufficiently large \(N\). To see this, fix any target site \(t\). Use the rectangle of integer coordinates in \([N/2,5N/8]\times[3N/4,7N/8]\), contained in both versions of the proper cap. If its side cardinalities are \(a,b\), failure of visibility is covered by divisibility of both offsets by some integer \(2\le m\le N\), also covering \(z=t\). The number of exceptions in the rectangle is at most

\[
 \sum_{m=2}^N(a/m+1)(b/m+1)
 \le \tfrac34 ab+O(N\log N).
\]

Here \(\sum_{m\ge2}m^{-2}\le1/4+\int_2^\infty s^{-2}ds=3/4\). Since \(a,b=\Theta(N)\) and \(|\Omega|<N^2\), a constant fraction of uniform legal words see \(t\), uniformly over \(t\). Sum this bound with weights \(\pi_t/2\) on true \(t\). The uniform initialization costs expected polynomial bit work by box rejection. The hit probability is bounded below by a constant in the stated \(E\ge160N\operatorname{bitlen}(N)\) range on composites. At \(E=N\) the energy contrast above uses the weaker bound on \(Z\).

This last experiment starts with a uniform word and immediately uses a high-exponent kernel. It does not implement reversible tempering started at label zero. It prices initialization and exhibits a lattice-only decomposition. Drawing its components is an additional cost. [Initialization at exponent zero and sampled-word guarantees](tempering-and-factor-hits-in-the-beta-word-chain.md)
