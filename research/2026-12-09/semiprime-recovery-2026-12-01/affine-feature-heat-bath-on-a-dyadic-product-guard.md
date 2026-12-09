# A paid affine-feature heat bath on the full dyadic product guard

Let \(N\ge64\) be odd, \(L=\operatorname{bitlen}N\), and \(M=2^m=2^{L-1}\), so \(N/2<M<N\). Fix a binary integer \(E\ge N\) and a positive rational \(\delta\). On
\[
 \Omega_M=\{(x,y)\in\mathbb Z^2:2\le x<y<N,\ xy\ge N,\
                                      xy\equiv N\pmod M\}
\]
use the positive weight
\[
 W_\delta(x,y)=
       \left(\frac{y-x}{4xy+\delta(y-x)^2}\right)^{2E}.           \tag{1}
\]
Both coordinates are automatically odd. This is the squared \(P=E\) profile in the [explicit guarded menu](explicit-visible-profiles-on-a-dyadic-product-guard.md).

Supply odd units \(a,b\) modulo \(M\), and a residue \(c\). One can finely sum (1) on the complete feature fiber
\[
 \Omega_{a,b,c}=\{(x,y)\in\Omega_M:ax+by\equiv c\pmod M\},       \tag{2}
\]
including all its physical lifts and every MSB-prefix rectangle restriction, with exact zero for empty support. The deterministic bit cost is polynomial in \(L,\log(E+1)\), the rational height of \(\delta\), the feature data, and the relative-accuracy bit count. There is no enumeration of all inverse classes of the original product guard.

A positive fiber therefore admits conditional sampling to total-variation error \(\eta\) in work polynomial in those data and \(\log(1/\eta)\). Always-correct fine bounds also give an exact conditional sample with expected polynomial bit work. These operations neither compute the global normalizer nor select a factor-containing feature value or establish rapid mixing.

A public initial word is available without a factor. Compute \(j=[-NM^{-1}]_3\in\{0,1,2\}\), and take \(x=3,\ y=(N+jM)/3\). Since \(M\) is a power of two, the inverse exists. The cofactor is an odd integer with \(N/3\le y<N\) and \(y>3\); hence this word lies in \(\Omega_M\). If \(j=0\), the same calculation already supplies a proper divisor. Constructing a starting state is therefore not an additional oracle assumption.

## At most two exact affine-lattice fibers

Reduce \(a,b,c\) modulo \(M\), charging the full input lengths. If \(c\) is odd, the fiber is empty. For even \(c\), the possible first coordinates satisfy
\[
                ax^2-cx+bN\equiv0\pmod M.
\]
Since \(a\) is odd, \(z=ax-c/2\) converts this to
\[
                 z^2\equiv D:=c^2/4-abN\pmod M.                \tag{3}
\]
The halving uses the chosen even integer representative of \(c\).

The dyadic quadratic procedure gives at most two disjoint classes for \(z\), all of one period \(r\), with
\[
                              M\mid r^2.                      \tag{4}
\]
If \(D=0\bmod2^m\), take \(z=0\bmod2^{\lceil m/2\rceil}\). Otherwise an odd valuation below \(m\) gives no roots. If \(v_2(D)=2u<m\), put \(t=m-2u\). For \(t\le2\), a soluble unit-square equation has the single odd class modulo two; after scaling take \(r=2^{u+1}\). For \(t\ge3\), bit lifting gives at most four unit roots modulo \(2^t\), compressed to the two classes \(\pm z_0\bmod2^{t-1}\); after scaling take \(r=2^{u+t-1}\). These formulas establish (4) and cost polynomial bit work in \(m\). Retain these canonical periods: merging their union into a smaller accidental period could lose (4). [Compressed dyadic roots](../fine-line-sums-with-factored-quadratic-congruences.md)

Invert \(a\) modulo \(r\) to obtain \(x=x_0\bmod r\), and discard even classes. The surviving classes are disjoint and have the same period. For each put
\[
 y_0=[b^{-1}(c-ax_0)]_M,\qquad \sigma=[-ab^{-1}r]_M.
\]
Its portion of the fiber is exactly the proper-cap intersection of
\[
 \Lambda_{x_0}
 =\{(x_0+rz,\ y_0+\sigma z+Mw):z,w\in\mathbb Z\}.               \tag{5}
\]
This coset has index \(rM\ge M^{3/2}\) and polynomial-length data.

The feature equation is preserved identically modulo \(M\). For every first coordinate in the root class, its quadratic equation gives \(x b^{-1}(c-ax)\equiv N\pmod M\), so the product guard holds as well. Conversely the feature equation forces the second coordinate modulo \(M\), and every word satisfying both guards has its first coordinate in exactly one of the root classes. Thus (5) contains exactly the required physical lifts, with no extra words or double counting.

## Fine positive sums and normalization

Use the [fine cap source on prefix rectangles and lattice cosets](fine-cap-grams-on-prefix-rectangles-and-lattice-cosets.md) with \(t=1-\delta<1\) and \(j=E\). Its acquired high-jet weight is
\[
 d^{2j}q_t^{-(E+j)}
       =d^{2E}(4xy+\delta d^2)^{-2E}=W_\delta,\qquad d=y-x.
\]
The no-pole and convex-gauge hypotheses hold. The physical rectangle is \([2,N-1]^2\), restricted to the \(x<y\) order half; the diagonal has zero weight and is omitted. Each (5) is an explicitly supplied full-rank affine integer coset, so its entire sum is acquired to relative error \(2^{-q}\) in polynomial bit work, with exact zero for an empty intersection. The numerical lattice index is not charged.

An MSB prefix of \(x\), followed by one of \(y\), gives coordinate intervals. Intersect them with the same rectangle, coset, cap and order half. At most two fine source calls are needed per prefix. Their disjoint positive sums retain the relative-error bound, including exact zero. No nonlinear prefix domain or relative inference from an additive Gram is used.

The source gives mantissas and signed binary scales of polynomial bit length. To add the coset readings or normalize two child masses, align mantissas when the exponent difference is within the accuracy guard; otherwise clip the smaller term to a certified error. This does not expand a possibly enormous rational denominator.

## Approximate and exact conditional updates

For \(0<\eta\le1\), use \(2^{-q}\le\eta/[100(L+1)]\). At each of at most \(2L\) coordinate bits, query both child masses, normalize the answers and round the branch probability to absolute error \(2^{-q}\), preserving zero and one exactly. Normalization contributes at most \(4\,2^{-q}\) Bernoulli error and rounding at most \(2^{-q}\). Sequential coupling gives total variation at most \(10L\,2^{-q}<\eta\). Every returned word belongs to the exact fiber: an empty child is never chosen. All child queries, including empty ones, are charged.

For an exact draw, certified relative bounds enclose each exact branch probability in intervals of width \(O(2^{-q})\). Reveal bits of one independent uniform variable on \([0,1]\), refining its dyadic cell and the probability interval until they separate. Handle zero children directly. The chance of needing precision beyond \(q\) is \(O(2^{-q})\), since an unresolved uniform lies within \(O(2^{-q})\) of the exact probability. Polynomial cost per precision level therefore gives expected polynomial work, also across at most \(2L\) branches. This uses fair random bits and finite certified queries, not a random-real oracle; nontermination has probability zero.

Starting at a supplied word of \(\Omega_M\), choose \((a,b)\) from an explicitly samplable distribution independent of the current word, set \(c=ax+by\bmod M\), and resample that fiber exactly. It is positive because it contains the current word. For each fixed feature,
\[
 \pi(w)K_{a,b}(w,w')
 ={\bf1}_{ax+by=ax'+by'\bmod M}\,
       \frac{\pi(w)\pi(w')}{\pi(\Omega_{a,b,c})},
\]
where \(\pi\) is the global law proportional to (1). This is symmetric, so the exact update and any state-independent mixture are reversible. The global normalizer cancels. Approximate updates have the stated one-step TV error, but are not asserted to satisfy exact detailed balance. A state-dependent feature-selection law is outside this reversibility statement.

## Residue reach under fresh uniform slopes

For this separate statement use features \(x+\beta y=c\bmod M\), choosing a fresh uniformly random odd \(\beta\bmod M\) at each step, independent conditional on all preceding history. Set \(S=2^{\lceil m/2\rceil}\). From a current word, \(y=Nx^{-1}\bmod M\); every first coordinate \(z\) in its new fiber satisfies
\[
               (z-x)(z-\beta N x^{-1})\equiv0\pmod M.
\]
One of the two factors has valuation at least \(\lceil m/2\rceil\), hence
\[
             z\equiv x\quad\hbox{or}\quad
                z\equiv\beta N x^{-1}\pmod S.                 \tag{6}
\]
This includes singular fibers with many physical points. It is a statement about every admitted word in the proposed fiber, not only the eventual sampled output.

Let \(h=2^\ell\), \(2\le h\le S\). Conditional on the history, the newly exposed class
\[
                         U=\beta N x^{-1}\pmod h
\]
is uniform on the \(h/2\) odd residues. Every successor first-coordinate class is either the old one or \(U\). Inductively, all such classes after \(T\) steps belong to the initial classes together with the \(T\) exposed classes. For any fixed set \(R_h\) of odd residues, therefore,
\[
 \Pr\{\hbox{a proposed fiber or sampled first coordinate
                       meets }R_h\hbox{ by time }T\}
 \le \Pr\{\hbox{an initial class meets }R_h\}
                              +\frac{2T|R_h|}{h},             \tag{7}
\]
with the bound capped at one. The initial term may include a supplied pool of known classes and is not presumed small. The argument also allows restarting from an already sampled state. It does not require stationarity or any particular rule for choosing an admitted successor, so it covers the approximate conditional sampler above as well.

If both coordinates or operand swaps are inspected, take \(R_h\) closed under \(r\mapsto Nr^{-1}\bmod h\). Membership of either coordinate in that set is then equivalent. The natural true target set
\[
                   R_h=\{p\bmod h:1<p<N,\ p\mid N\}
\]
has this property. At \(h=2^{\lceil L/4\rceil}\), one has \(h=\Theta(N^{1/4})\) and \(h\mid S\). A supplied class \(x=c\bmod h\) can be checked for a proper divisor in polynomial bit work by the exact-length low-bit window method. Equivalently, use the [unfactored-period affine-lattice receiver](../divisor-search-in-an-affine-lattice-with-unfactored-period.md) at \(a=h,B=1\), whose cost is \((1+N^{1/4}/h)\operatorname{poly}(L)\). Thus (7) still applies when each exposed class is followed by this stronger arithmetic completion, rather than waiting for the sampled word itself to be a true pair.

At the largest choice \(h=S\), the supplied-fiber test is even simpler. Here \(S\ge\sqrt M>\sqrt{N/2}\). Each of the two classes in (6) has at most two representatives in \(2\le p\le\lfloor\sqrt N\rfloor\). Test these at most four integers by ordinary division, and check \(p<N/p\) and the original feature congruence. This decides whether the proposed fiber contains an ordered true pair, with polynomial bit work and without a small-root computation. For an arbitrary supplied feature \(ax+by=c\), without a known word in it, use the at most two computed root classes from (3); their periods satisfy \(r\ge S\), so the same four-candidate bound applies. This does not select which feature values or slopes are useful.

The reach estimate concerns the exposed classes, admitted points of the proposed fibers, and these class-completion tests. It does not restrict factor information obtained from separate arithmetic on conditional mass values, auxiliary scalar computations, or internal proposal/support transcripts outside the admitted fibers. It does not apply to adaptively selected nonuniform slopes. Such channels require their own acquisition and analysis. No general mixing guarantee or global-normalizer supplier follows from the paid conditional transition. The remaining global all-class contraction and the selection of useful feature values retain their separate costs.

There is a scoped mixing consequence. On an odd nonsquare composite, the published menu has a good profile with \(\pi(\{xy=N\})>2/3\). If the initial \(R_h\)-class screens have all failed, (7) implies for its uniform-slope chain after \(T\) updates
\[
       \|\mathcal L(W_T)-\pi\|_{\rm TV}
                    \ge \frac23-\frac{2T|R_h|}{h}.             \tag{8}
\]
The residue argument is independent of \(E,\delta\) and of the conditional weighting within a fiber. It continues to hold when these parameters change between updates or when replicas exchange already acquired states: charge the total number of fresh uniform-slope proposals across all replicas. Thus the event bound applies to any selected observed replica. Comparing such a marginal to a good-profile law gives the same TV bound; this statement does not specify or assume a stationary law for an arbitrary tempering scheme. The initial-screen condition and the separate arithmetic exclusions above remain necessary.

