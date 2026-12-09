# Fine frames for finite integer-phase exponential banks

This is a supplied-bank source, not an all-input useful-menu construction. Let Ω be the integer sites of a bounded convex rational polygon and a supplied affine lattice coset, with complete sections. A common nonnegative ordinary rational polynomial measure m is supplied. Write m=D_m m_orig for a known positive integer D_m clearing the original measure denominator, so that m is integer-valued and at least one wherever nonzero; squared complex rational polynomials are allowed. Restore the known common scale to final Grams if the original rational measure is desired; rank and visibility are unchanged. The profiles are
\[
 f_i(z)=2^{-Q_i(z)},\qquad 1\le i\le k,                    \tag{1}
\]
where each Q_i has integer coefficients and is convex on the real polygon. Eligibility verification has its stated cost. Full-rank HNF coordinates reduce the coset to an integer grid, preserving integer polynomial phases, without a numerical index cost. Point or line domains are handled directly. Coordinate bounds, V≥|Ω|, and M0≥max m have polynomial bit length.

We acquire exact compact pivot/frame data and fine global relative and clipped additive Grams in polynomial work in k!, written input, numerical degrees, and precision b. In a factoring application write Q_N=(log N)^(1/4)(log log N)^(3/4). Then k log(k+1)=O(Q_N), together with the other paid budgets, is sufficient for exp(O(Q_N)) source cost. No visibility or successful-parameter existence is inferred.

## Exact sparse dyadic arithmetic

A sparse scalar is Σa_j2^(e_j), with integer coefficients and binary-written integer exponents. Its zero test, sign, comparisons, and requested leading bits are polynomial in list size, coefficient heights, exponent bit lengths, and precision. Combine equal exponents and sort. Split into clusters at gaps greater than ceil(log₂(4A)), A=Σ|a_j|. Each cluster spans at most list size times this threshold, so form its integer mantissa exactly. Discard zero clusters. The first nonzero cluster dominates its tail and fixes the sign; all clusters zero gives exact equality. No numerical gap is expanded.

Compare with powers of two by appending one term. Binary search over a range with polynomial exponent bit length gives floor(log₂|a|); comparisons with short integer multiples give leading mantissa bits. This handles borrows such as 2^E−1 without writing E digits. Ratios with a common nonzero sparse denominator use exact sparse cross multiplication; denominator signs and zero tests are exact. Descriptor sizes and products are charged.

An r by r evaluation determinant of (1) is a signed sum of at most r! powers of two, with exponents −ΣQ_i(z_j). Cofactors and Cramer coefficients are sparse dyadic quotients. The exponents have polynomial bit length. All later operations cost polynomially in k!, not in their numerical range. Retain these exact descriptors; an ordinary rounded change-of-basis matrix is not assumed safe.

## A polynomial-zero cap has a short line cover

Suppose a nonzero polynomial R of total degree g vanishes at every lattice point of a bounded convex cap E, for which integer feasibility and linear support are paid. These points lie on O(g+1) computable parallel lattice lines. Empty or collinear sets are immediate.

For completeness, acquire a support triangle from three actual sites: choose endpoints in an axis of largest width, then maximize the absolute determinant from their segment by two supports. In triangle coordinates there is an inner disk of radius 1/5, and all cap lattice sites lie within radius 3. The transformed lattice is explicit. If its shortest dual vector had length greater than 16(g+1), a Gauss-reduced primal basis would satisfy |b2|≤2/(√3 λ1(dual)). Rounding a centered (g+1) by (g+1) basis grid into this lattice places the whole grid inside the inner disk. A degree-g nonzero polynomial cannot vanish on that Cartesian interpolation grid. Hence the shortest dual length is at most 16(g+1). Its integer width on the cap sites is at most 96(g+1), giving at most 97(g+1) integer levels. Two supports supply the endpoint levels; Gauss reduction and listing them are polynomial-bit operations. Extend those lines across the original polygon.

The polynomial is composed with the actual affine lattice coordinates first. A formal zero polynomial is handled separately. For a cap Q_i≤a, convexity gives the same fixed-dimensional integer support operations used by the fine polynomial-energy source. Only integer sites need the stated outer bound; the real cap may have lattice-free protrusions. This lemma never counts a nonlinear equality set.

## A near-tie polynomial and an acquired peak

Consider a residual
\[
 g(z)=\sum_{i=1}^s a_i2^{-Q_i(z)},\qquad s\le k,            \tag{2}
\]
with exact sparse dyadic quotient coefficients sharing a denominator. Merge phases differing by a constant polynomial, adjusting coefficients by the corresponding integer power of two; remove zero coefficients. If none remain, g is zero. For one term its maximum on m≠0 is acquired by the exact minimum of Q_i on that support.

Otherwise put s_i=floor(log₂|a_i|), acquired exactly by Section 1, and D=ceil(log₂(4s)). The polynomial
\[
 R(z)=\prod_{i<j}\prod_{v=-D}^{D}
       [Q_i(z)-s_i-Q_j(z)+s_j-v]                         \tag{3}
\]
is formally nonzero after the merging. Its numerical degree and coefficient heights are polynomial in k, phase degrees, and compact coefficient input heights. It can be expanded in the fixed two physical variables at that cost.

At an integer word off R=0, the integers Q_i−s_i are pairwise more than D apart. Their least value is unique. Its term dominates all remaining terms, since 2^(s_i)≤|a_i|<2^(s_i+1). In particular
\[
 |g(z)|\ge\tfrac12\max_i |a_i|2^{-Q_i(z)}.                 \tag{4}
\]
Use P=mR for the support tests; it is formally nonzero unless the original measure is the zero polynomial. If P has no nonzero integer site, all sites lie on P=0, and the line-cover lemma applied to the whole polygon reduces the problem to lines.

Otherwise, for each i acquire μ_i=min Q_i over P≠0 and an attaining word. These are exact nonzero-polynomial-support minima. The best g-value at these words is at least half the largest individual term anywhere off P=0. For each i the cap Q_i≤μ_i−1 has every integer site on P=0: phases are integer-valued, and a site with P≠0 would contradict minimality. Cover each nonempty cap by the preceding lemma. Outside their union every term is bounded by its off-P reference, so |g| is bounded by s times the largest such reference. Consequently candidates from these lines, together with the off-P words, give an O(k)-factor maximum, not an unqualified constant factor.

On each acquired line, parameterize its complete lattice section by one integer variable. Merge phases whose restricted polynomials differ by constants, even when their original bivariate phases were distinct. Remove exact zero coefficients. Rebuild (3) from the merged phases and multiply by the restricted measure. If the measure vanishes identically, the line contributes nothing. Otherwise the rebuilt polynomial is nonzero, apart from the separately handled one-term case. Its integer roots in the allowed interval form a list of at most its degree and are acquired by polynomial root isolation with exact integer tests. Evaluate g at those roots with m>0 using sparse arithmetic. On their complement, minimize each restricted Q_i on nonzero support and use (4). This gives an O(k)-factor peak on the line. Zero/one-term cases are direct.

All candidate word values and comparisons are exact compact dyadic quotients. If all candidates are zero, the preceding bounds prove that g vanishes on the support. Otherwise return an actual word z with
\[
 0<|g(z)|,\qquad \max_{m>0}|g|\le C|g(z)|,\qquad C=4k.    \tag{5}
\]
The loose constant includes optional leading-bit comparisons. Exact comparisons can reduce it. The number of phases, cap lines, root tests, and source calls is polynomial in the stated input and k!, and no phase range or lattice period is enumerated.

## Greedy rank and a bounded frame

Start with no pivots. For each unselected original column subtract its interpolant on the existing pivot rows. Its residual is a quotient of bordered evaluation determinants and has form (2). Apply the peak operation. A residual identically zero on the support is skipped. If all remaining residuals vanish, the current span is the full bank span. Otherwise select a nonzero residual and an acquired word z_j, and normalize it by its exact value there. This gives Newton functions h_j with h_j(z_i)=0 for i<j, h_j(z_j)=1, and |h_j(z)|≤C on the whole support. Every new row is distinct from the old rows. At most k stages are needed.

Let r be the acquired rank. The evaluation matrix L=(h_j(z_i)) is unit lower triangular with entries bounded by C. Thus ||L^(−1)|| is at most a known exp(O(r log(r+C))) bound; for example r(1+C)^r is a safe entrywise-to-norm enlargement. The Newton Gram under measure m has least eigenvalue at least ||L^(−1)||^(−2), since m(z_i)≥1. Its largest eigenvalue is at most V M0 r C². All conditioning therefore costs polynomially many bits.

One may instead use cardinal functions ℓ_j satisfying ℓ_j(z_i)=δ_ij. If A is the exact evaluation matrix of the selected original columns, then ℓ=f_selected A^(−1). Output A by its actual dyadic point evaluations and the inverse by exact Cramer sparse quotients with common determinant. This avoids expanding an iterative symbolic inverse. Their pointwise bound can be taken as
\[
 |\ell_j(z)|\le B,\qquad
 B=2^{\lceil\log_2[r^2 C(1+C)^r+1]\rceil}.                \tag{6}
\]
Their weighted Gram is at least I and has norm at most V M0 r B². The compact coefficient descriptors may have huge numerical exponents, but at most polynomially many k!-sized term lists. A naive ordinary rounding of A^(−1) is not claimed to preserve the small directions. Moment queries below are made in this exact compact frame.

## Removing large cancelling terms before Gram summation

We describe direct cardinal moments; the Newton frame can be used with its stated condition bound as well. For each ℓ_j, merge globally constant phase differences, and construct its near-tie polynomial R_j from its exact coefficients. Write B=2^b0 as in (6). For a nonzero term a_i2^(−Q_i), let s_i=floor(log₂|a_i|). Consider the high-term cap
\[
 E_{ji}=\{z:Q_i(z)-s_i\le-b_0-2\}.                       \tag{7}
\]
At an admitted integer site in this cap, that term has size at least 4B. If R_j≠0 there, (4) contradicts |ℓ_j|≤B. Therefore every cap integer point lies on mR_j=0. Apply the short line-cover lemma to each cap. If a cardinal function has only one merged term, no cap contains an admitted site; zero-measure sites are harmless. Form the finite union of all acquired lines.

Partition the original polygon and coset by their complete line arrangement: open two-dimensional polygon cells, one-dimensional line sections split at intersections, and intersection points. There are polynomially many pieces, O(K²) for K lines. Strict inequalities in integer lattice coordinates become weak inequalities with a one-unit offset, so the open cells are ordinary rational polygon/coset inputs. Use disjoint ownership for all boundary pieces. Do not subtract huge whole-line sums from a full sum.

On an open cell, no admitted site belongs to (7), and each term of every cardinal function has size less than 4B. On a line piece, restrict and remerge constant phase differences for every cardinal function. Rebuild the corresponding univariate R_j, and split the line further at the union of their integer roots and the measure's integer roots. If the measure is identically zero, discard that piece. At nonexceptional sites (4) bounds every term by 2B. The finitely many exceptional points are evaluated directly using exact sparse arithmetic. If a restricted cardinal function has zero or one term, it is handled directly; a one-term value is already bounded by B. This deals with cancellations on entire lines before any scalar sum is called.

Every remaining cell/interval has an expansion of ℓ_iℓ_j into at most k² terms with convex integer polynomial phase Q_a+Q_b and compact coefficient products. On its nonzero measure support each product term is bounded by 16B². Let μ be the exact minimum of that paired phase on m≠0 in the piece. At an attaining site the same bound gives
\[
 |a_a a_b|2^{-\mu}\le16B^2.                              \tag{8}
\]
Hence a scalar signed-term summation with absolute normalized error δ has actual error at most 16B²δ. Sum all terms and pieces with δ chosen from their known polynomial count. No subtraction of exponentially larger quantities is hidden in the final accuracy.

The paired scalar terminal is actually paid. At the integer minimum μ, normalize its sum as 2^(−μ)Σm2^(−[Q−μ]). The existing exponential-energy source applies using a positive rational approximation to log 2 times the convex integer polynomial Q−μ. Its maximum absolute value on the bounded box has polynomial logarithmic height. Approximating log 2 to b plus that height and the log(VM0) guard bits controls the pointwise relative and resulting absolute errors. The exact scale 2^(−μ) remains a binary-exponent descriptor. Convexity is preserved by the positive rational multiplier. This reduction does not assume log 2 is a rational input or expand a numerical exponent.

At exceptional points the exact compact frame values have absolute size at most B. Leading-bit sparse arithmetic, with the polynomial m(z) and number-of-pieces guards, supplies their products to the same absolute precision. All scalar sums and point operations are therefore polynomial-bit operations. The coefficient products may have up to polynomially many products of determinant term lists, which is still polynomial in k!.

## Global and clipped guarantees, cost, and limits

After the polynomial measure's exact support test, rank zero is returned if it is empty. Otherwise the acquired pivot/cardinal frame is fixed once for the full domain. The construction above approximates its global Gram entrywise to any requested absolute precision. Because that Gram is at least I, entry errors O(2^(−b)/r) give spectral relative error 2^(−b). Its upper norm is at most V M0 r B², so ordinary output mantissas have polynomial bit length.

For a prefix rectangle, affine residue coset, or supplied polygon clip, reuse the same frame and its global bound B. The same high-term lines and dominance proof remain valid at every retained site. Intersecting the pieces with the clip preserves the source contracts; if a new coset is used, parameterize each line's actual subprogression and remerge there before the one-dimensional calls. Global bounds still control all term errors. Thus clipped entries are obtained to additive error in the fixed global frame, including exact zero on empty supports. A bounded signed score is a written combination of these clips, with all chart counts and coefficient magnitudes paid.

All degrees of the tie polynomials, cap-line inventories, arrangement pieces, and one-dimensional exceptional-root lists are polynomial in k and the numerical input degrees. Convex support and marked minima use fixed physical dimension. Their coefficient heights include the binary-written sparse floor exponents and exact lattice changes. Determinant expansions and compact arithmetic have cost polynomial in k!, and this is the only factorial allowance asserted. Requested source precision includes b, log(VM0), O(k log(k+1)), and the polynomial term/piece-count guards. Every supplied eligibility certificate or test is separately charged.

The exact output includes all pivot evaluations B_full=(f_i(z_j)) with r rows and k columns, as well as the selected columns and compact Cramer descriptors of the cardinal functions. On the measure support the row-vector identity is F(z)=ℓ(z)B_full. Thus, writing A_card=Σm ℓ*ℓ,
\[
 G_{\rm orig}=D_m^{-1}B_{\rm full}^{*}A_{\rm card}B_{\rm full}.
                                                               \tag{9}
\]
The exact rectangular B_full preserves the original nullspace: ker G_orig=ker B_full, because A_card is positive definite. A spectral-relative approximation to A_card transfers through (9) without rounding B_full. The same identity holds for clipped Grams; an additive error bounded by δI in the cardinal frame transfers to error bounded by δG_orig, since A_card≥I. Output (9) as this exact compact factorization with an ordinary bounded approximation to A_card. No freely rounded change of basis or dense expansion of huge binary exponents is asserted. Receivers may work directly in the acquired cardinal frame.

This proves a finite-bank source for genuinely nonproportional integer polynomial phases, with a common polynomial measure. It does not price unrelated per-profile polynomial numerators, arbitrary irrational or rational noninteger phase values, continuous parameter acquisition, or an all-input useful bank. Integer phase values enable exact sparse binary carries and an actual integer near-tie gap; those steps must not be transferred to general exponential determinants without another proof. The known signed prime-panel receiver can use the resulting frame if a supplied-bank success condition holds, with all prime cosets and prefix calls charged.

The scalar acquisition dependencies are [fine polynomial-energy moments, exact nonzero-support minima, and convex integer supports](../fine-moments-of-quasiconvex-polynomial-energies.md) and [computable bank selection with common-frame signed prefix descent](computable-bank-selection-on-the-folded-digit-rectangle.md). The [two-profile positive-integral source](two-exponential-profiles-by-positive-integrals.md) is a different proof for two general rational energies; it does not need the integer-phase restriction. The present construction uses exact base-two arithmetic, near-tie polynomials, constructive thin-cap line covers, and line arrangements to price cancellation before summation.
