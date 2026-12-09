# Cofactor domination with affine syndrome pins

The proper cofactor domain is an injective full cube of n free physical bits y, with other bits fixed. A row X imposes the written binary equations H_Y y=t(X), with at most b rows; the right-hand side may come from a coupled affine check on X,Y. Every candidate is decoded to its integer Y, tested by division into N, and checked against properness, the original domain and the coupled equation. All these costs are included. Additional holes in a row need a separately priced partition.

The row mass is W_X(y)|P_X(y)|^2, where P_X has multilinear physical-bit degree at most h<=n, possibly complex and with arbitrary X-dependent coefficients. Assume finite positive total mass and true-product fraction at least a given rational 0<eta<=1. Because a row has at most one true cofactor, some true point has conditional row fraction at least eta.

## One pin breaks the unconditioned gap count

Take baseline zero, costs c_i=i, and the single check y_n=1. The target with only bit n set has an unconditioned gap rectangle of n+1 words: the empty support and all singletons. Only the target survives. On the legal cube, exp(-T sum_i i y_i) concentrates at this target as T tends to infinity. Thus the old 1/(n+1) bound, even multiplied by 2^b=2, fails. Rebaselining repairs this particular example; this is not an algorithmic lower bound.

Individual-cost order chambers also fail to determine a syndrome minimum. Give three columns labels e1,e2,e1+e2, require syndrome e1+e2, and take costs (1,2,s), 2<s<4. The only legal supports are {1,2} and {3}. Their minimum changes at s=3 while their individual cost order remains fixed. Parametric discovery must account for this additional comparison.

## Legal subsets force sparse deviations

Fix a baseline such that removing any subset of the target's deviations does not decrease its base weight. Nonincreasing functions of nonnegative additive penalties satisfy this. A supporting functional for a positive log-convex base also suffices if it supplies this domination at the visible target; no global monotonicity away from the target is needed.

Let S be the target's deviation support and k=|S|. Keep every other deviation zero. Same-syndrome subsets of S form the affine code

    C = {z in {0,1}^S : H_{Y,S} z = H_{Y,S} 1},
    |C| = 2^(k-rank H_{Y,S}) >= 2^(k-b).

They are legal and dominate the target's base weight. The restricted numerator still has degree at most h. Restrictions of degree-at-most-h polynomials to C have dimension at most B_h(k)=sum_{j=0}^{min(h,k)} binom(k,j). Translations by ker H_{Y,S} complement Boolean coordinates, preserve this polynomial space, and act transitively on C. Its counting-measure orthogonal projector therefore has constant diagonal equal to dimension/|C|. Evaluation and base domination imply

    eta <= B_h(k) 2^(b-k).                                      (1)

Complex coefficients cause no change, and need not be acquired. Since B_h(k)<=2^h(3/2)^k, it is at most 2^(3k/4) when k>=8h. Consequently

    k <= K_* = max{8h, 4[b+log2(1/eta)]}.                        (2)

For h=0, (1) directly gives k<=b+log2(1/eta).

For each supplied baseline enumerate all supports of size at most min(n,ceil K_*), then verify their cofactors. If unknown penalties or supporting vectors lie in a written rational r-dimensional slope space V, enumerate baselines using its n coordinate sign hyperplanes, including faces. Fixed orientations at zero slopes suffice. Rational face enumeration costs (n+1)^{O(r+1)} times polynomial input-bit work; this subset receiver needs no cost ordering. The full bound is

    (n+1)^{O(r+b+h+log(1/eta)+1)} poly(written bit lengths).     (3)

All domain and lift work is included. For n=0 test the unique word. This fallback does not give the desired general 2^{O(b)} eta^{-O(1)} dependence.

## Known scalar cost with constant numerator

Let h=0 and let c dot y be a written rational cost. Each row's base is any nonnegative nonincreasing function of this cost; its offset, profile and constant numerator can depend on X and need not be evaluated. For the visible target y*, every legal word costing at most c dot y* has at least its mass. There are at most 1/eta such words. Thus the target lies among the first K=ceil(1/eta) words of its syndrome, with all ties covered by this count.

A layered DP has 2^b syndrome states. At bit i, the two choices update by zero or column H_{Y,i} and add cost zero or c_i. Retain the K cheapest distinct paths per state with backpointers. Each next-state list merges two ordered predecessor lists with fixed additive offsets, so truncating each predecessor to K is valid. Keeping every state acquires every right-hand side simultaneously. The work is

    O(n 2^b K) poly(written bit lengths),                       (4)

including rational comparisons and writing at most 2^b K complete words. Rational sum heights are polynomial in the written cost heights. Any fixed tie rule works: every word no dearer than the target fits in its retained list. No weighted partition sum is requested.

For coupled t(X), enumerate all RHS lists, set X=N/Y when division is exact, and verify the original equation and domain. This adds no unknown-syndrome search beyond the retained states. An unknown scalar multiple of a written vector requires only the two orientations c,-c. A zero scalar makes all base weights equal and the same argument applies. A positive log-convex base with supporting slopes in this one-dimensional span gives the same target-wise domination, so both orientations suffice even without a globally monotone profile.

## Interfaces and the remaining gap

The first-K argument does not automatically extend to an unknown polynomial numerator: it can vanish on many cheaper words. Equation (1) replaces it with the weaker invoice (3). An arbitrary monotone profile is also not a product-weight partition supplier. With actually supplied literal product weights, degree-h monomial Gram and prefix-Gram entries on a syndrome can instead be computed by a 2^b-state weighted DP, charging weight acquisition, heights, precision and feature dimension. This is a separate interface.

The [two-bit exclusion receiver](../combining-two-bit-exclusions-with-affine-image-checks.md) uses written clauses and affine image checks at (m+1)^{O(d)} times polynomial written-size cost, where m is its number of distinct measured linear parts and d its affine-image-check dimension. Those parameters are not automatically this note's n and b. It supplies neither cost-threshold counts nor unknown-numerator leverage tests. The [planar syndrome-hull construction](../exact-planar-operand-hulls-with-syndrome-pins.md) prices a different exact parametric optimization at 2^{O(b log(b+2))} times polynomial written size. Neither alone proves n^{O(r+h)} 2^{O(b)} eta^{-O(1)} candidate work here.

All statements concern the specified full cube, fixed affine syndrome, and paid domain partitions. Arbitrary masks, an unpriced implicit chart, or uncharged parameter discovery are outside them. No all-input factoring coverage or general complexity lower bound is asserted. No arithmetic target runs were used.
