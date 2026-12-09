# Candidate cofactors from log-convex reciprocal combinations

Let \(N>1\) be odd and let a legal Cartesian domain consist of proper operands \(X,Y\ge2\). On the cofactor side use an injective full cube of \(n\) free physical bits \(y\in\{0,1\}^n\); the other bits are fixed. All candidates below are converted to their actual integer \(Y\) and checked by division into \(N\). The integer equation \(XY=N\) has at most one cofactor in any fixed row \(X\).

This note extends the gap-rectangle candidate algorithm in [Finding positive denominators and cofactor bit orders](../finding-hidden-positive-denominators-and-monotone-operand-orders.md). It treats several denominator profiles without acquiring their Grams, and treats two opposite coefficients with a common large exponent without expanding a numerator of that exponent's degree. It does not prove that every factoring input has a useful profile of this kind.

## A supporting functional at one visible point suffices

Let the weight on a row be
\[
 |P_X(y)|^2 H_X(y)^2,
\tag{1}
\]
where \(P_X\) has multilinear degree at most \(h\) in the free bits. After multilinearization replace \(h\) by \(\min(h,n)\). Its coefficients may be unknown, complex, and arbitrary functions of \(X\). Assume that \(H_X>0\) on the continuous cube and that \(\log H_X\) is convex and differentiable there. It suffices instead that a supporting linear functional for \(\log H_X\) exists at each cube vertex that may be visible. The algorithm will not evaluate that functional.

Suppose all these supporting vectors belong to one written rational subspace \(V\subseteq\mathbb R^n\), of dimension \(r\). Assume finite positive total mass and true-word fraction at least the given rational \(0<\eta\le1\). A weighted average over rows gives a true point \(y_*\) whose conditional row fraction is at least \(\eta\). Write \(v=\nabla\log H_X(y_*)\), or choose its supporting vector. Convexity gives
\[
 \log H_X(y)\ge\log H_X(y_*)+v\cdot(y-y_*).
\tag{2}
\]
Thus every vertex with \(v\cdot y\ge v\cdot y_*\) has base weight at least that at \(y_*\).

Choose the baseline maximizing \(v\cdot y\), orient deviations away from it, and sort their penalties \(|v_i|\) in increasing order. Zero penalties use either fixed orientation and ties any fixed refinement. If the deviation positions of \(y_*\) are \(i_1<\cdots<i_s\), set \(d_j=i_j-i_{j-1}\), \(i_0=0\). Independently replacing each deviation by none or one position in \((i_{j-1},i_j]\) gives
\[
 M_*=\prod_j(1+d_j)
\]
distinct legal words, all with linear score at least that of \(y_*\). Equation (2) supplies exactly the domination needed on this rectangle. No monotonicity of \(H_X\) under these moves away from this particular target is asserted or needed.

On the categorical rectangle, a degree-\(h\) physical polynomial lies in the interaction space of dimension
\[
 D_h=\sum_{|S|\le h}\prod_{j\in S}d_j.
\]
The counting-measure orthogonal projector has the same diagonal \(D_h/M_*\) at every point, by independent permutations of each categorical alphabet. Hence the row fraction is at most \(R_h=D_h/M_*\). The target's gap sequence therefore satisfies \(R_h\ge\eta\).

The cited algorithm enumerates all such sequences in at most
\[
 \min\{2^n,\ \eta^{-2} C^{h+1}n^h\}
\tag{3}
\]
successful nodes, for an absolute constant \(C\), with polynomial work per node. Briefly, appending a gap \(d\) changes \(R_h\) to \((R_h+dR_{h-1})/(1+d)\), so the search prunes monotonically. In the sum of \(R_h^2\), unmarked gap runs have total weight at most four; twice-marked and once-marked gaps contribute at most \(n\) and \(\sqrt n\). Expanding two subsets of at most \(h\) marks bounds the sum by \(C^{h+1}n^h\). One failed child per parent ends its increasing-gap loop.

Enumerate all baseline and penalty orders from \(V\) using the hyperplanes \(v_i=0\), \(v_i-v_j=0\), and \(v_i+v_j=0\) in rational coordinates on \(V\). All faces, including ties, cost \((n+1)^{O(r+1)}\) times polynomial bit work. For each order run (3) and verify every candidate. Thus the complete invoice is
\[
 (n+1)^{O(r+1)}
 \min\{2^n,\ \eta^{-2}C^{h+1}n^h\}
 \operatorname{poly}(\operatorname{bitlen}N,n,\operatorname{bits}(V),\operatorname{bits}(\eta)).
\tag{4}
\]
For \(n=0\), test the unique word. A written rational basis for \(V\) is acquired by Gaussian elimination from the written slope catalog. Any finite family of domains or catalogs costs its full enumeration. Integer intervals may first be split into dyadic subcubes at polynomial cost; some cell inherits the fraction. Row-specific supporting directions are allowed because every order in the common written space is tried.

## Positive sums and products of reciprocal affine readings

On each row let
\[
 t_j(X,y)=c_j(X)+\beta_j(X)\cdot y>0
\]
on the full cube, with all \(\beta_j(X)\in V\). Positivity on vertices implies positivity on their convex hull. Consider any positive sum of products
\[
 H_X(y)=\sum_{\ell} a_\ell(X)
                 \prod_j t_j(X,y)^{-m_{\ell j}},
 \qquad a_\ell(X)>0,\quad m_{\ell j}\ge0.
\tag{5}
\]
Nonnegative exponents suffice; integer powers are the usual written representation. Each product has convex logarithm \(-\sum_jm_{\ell j}\log t_j\). A positive sum of log-convex functions is log-convex, by the convexity and coordinatewise monotonicity of log-sum-exp. Its logarithmic gradient is a convex combination of vectors
\[
 -\sum_j m_{\ell j}\frac{\beta_j(X)}{t_j(X,y)},
\]
and belongs to \(V\). Consequently (4) applies to (1) with (5), with no degree or candidate-count dependence on the reciprocal exponents.

This includes a coherent sum whose real coefficients all have the same sign, after taking out its common sign and common polynomial numerator. It also includes positive products of arbitrarily different denominator profiles. The combined slope rank is charged; separate low ranks for individual profiles do not give a bound on their union. A positive mixture of squared amplitudes may be handled by selecting a visible component, or a common inventory covering their catalogs.

## Two opposite coefficients with equal or commensurate powers

Take positive constants \(A_X,B_X\), positive affine \(t_1,t_2\), and
\[
 g_X(y)=P_X(y)\big(A_Xt_1(y)^{-m}-B_Xt_2(y)^{-m}\big),
 \qquad m\ge1.
\]
Put \(a=t_1/A_X^{1/m}\), \(b=t_2/B_X^{1/m}\). The exact identity
\[
 a^{-m}-b^{-m}
  =(b-a)\sum_{j=0}^{m-1}a^{-(m-j)}b^{-(j+1)}
\tag{6}
\]
expresses \(g_X\) as a physical polynomial of degree at most \(h+1\) times a positive log-convex function. Its logarithmic gradient remains in the span of the two original slope vectors. Formula (4), with \(h+1\), therefore gives a candidate algorithm independent of the numerical common exponent \(m\).

The real roots of \(A_X,B_X\) in this proof are never computed. The numerator coefficients and the supporting direction are existential, and the search already permits arbitrary such coefficients and enumerates every order in the written rational slope space. Unknown row-dependent coefficients, including their heights, do not enter the candidate invoice. Zero coefficients reduce to one term; equal signs use (5). Two complex coefficients are also covered by splitting their scalar combination into real and imaginary parts: the two squared masses are a positive mixture, and one inherits a visible row.

For unequal positive integer exponents \(m_1,m_2\), put \(q=\gcd(m_1,m_2)\), \(p_i=m_i/q\), \(a=t_1^{p_1}/A_X^{1/q}\), and \(b=t_2^{p_2}/B_X^{1/q}\). Apply (6) with \(q\). The remaining positive sum still consists of products of reciprocal powers of the original affine readings and is log-convex. The polynomial degree increases by at most \(\max(p_1,p_2)\), capped by \(n\) after multilinear reduction. Thus a large common exponent is free for this candidate calculation, but a large reduced exponent ratio is not claimed free.

The same identity applies to the difference of two products \(U=A_X\prod_i t_i^{-m_i}\) and \(V=B_X\prod_j s_j^{-n_j}\), with positive coefficients, positive affine readings, and nonnegative integer exponents. Let \(q\) be the gcd of all nonzero exponents, and put \(D_1=A_X^{-1/q}\prod_i t_i^{m_i/q}\), \(D_2=B_X^{-1/q}\prod_j s_j^{n_j/q}\). Then
\[
 U-V=(D_2-D_1)\sum_{k=0}^{q-1}
             D_1^{-(q-k)}D_2^{-(k+1)}.
\tag{7}
\]
The positive remainder is again a sum of products of reciprocal powers of the original affine readings. Its logarithm is convex and its gradient lies in their common written slope span. With the same common numerator, the degree increases by at most \(\max\{\sum_i m_i/q,\sum_j n_j/q\}\), then is capped by \(n\). This is an existential factorization, not a construction of its \(q\) terms or coefficient roots. If all exponents vanish, \(U-V\) is a row-dependent constant and causes no degree increase.

## Acquisition and arithmetic scope

For state-independent additive digit readings, their physical bit coefficients give the slope catalog directly; different presentations of the digit order do not change these affine functions. A reading with state-dependent transition costs on a general path graph need not be affine in the cofactor bits. Such readings require a separate reduction before this theorem applies. Arbitrary additional masks that delete comparison words also fall outside the full-cube proof.

One may instead apply the argument in transformed cofactor bits when they form a full row cube and satisfy the stated profile and numerator conditions there. Returning those labels to physical factors requires a separately paid lift. [Row-dependent modular coordinates](../cofactor-orders-in-row-dependent-modular-coordinates.md) supplies such a lift for its written fractional-linear family by modular-line acquisition and exact product intersection; its sum of enumerated line levels remains part of the invoice.

The [positive additive reciprocal supplier](../../morerumor/ADDITIVE_RESOLVENT_TENSOR_PRICE.md) separately computes finite-precision sums and pairwise Grams on a supplied compatible path graph, paying numerical exponents, moment dimensions, and precision. The present operation acquires a verified candidate list without those contractions. It reads the actual slope catalog, enumerates its orders and candidates, and checks division. Neither a Gram oracle nor the construction of the hidden coefficients is assumed.

Several arbitrary signed reciprocal terms, or two unrelated polynomial numerators, are not covered by (6). Cancellation may destroy log-convexity. For example \(H(t)=(1+t)^{-1}+(3-t)^{-1}-4/3\) vanishes at \(t=0,2\) but not at \(t=1\); on two physical bits \(t=y_1+y_2\), it has positive squared mass only on the two middle vertices. This refutes closure of log-convex weights under signed sums, not the existence of some other candidate algorithm.

Writing \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\), a supplied domain/catalog family with \((r+h)\log(n+1)+\log(1/\eta)=O(Q_N)\) has the corresponding \(L_N[1/4,O(1)]\) candidate bound, with written size and all trials charged. For (6), use the enlarged numerator degree. No all-input theorem supplies such visibility or a suitable target-dependent catalog here.
