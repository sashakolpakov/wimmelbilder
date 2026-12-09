# Locating useful bands with trained rank thresholds

Let \(N=pq\), where \(3<p<q<2p\) are primes, \(X=\lceil\sqrt N\rceil\), \(s=p+q\), and \(g=q-p\). Use the original power-of-two address grid \(U\) and the two deterministically implemented row comparisons. For a native label pair \(\lambda\), write \(R\) for the indicator of an intersection of two rank prefixes. Given \(\lambda\) and two pivot **addresses**, evaluating \(R(a)\) has polynomial bit cost in \(n=\lceil\log_2(2N)\rceil\), including ties. Uniform independent pivot addresses select independent uniform positive ranks. For an interval \(J\) of frequency bins define
\[
 E_J(R)=\sum_{k\in J}|\widehat R(k)|^2,\qquad
 G_N(J)=\mathbb E_\lambda\max_R E_J(R),\qquad
 \widehat R(k)=U^{-1}\sum_a R(a)e^{-2\pi i ka/U}.
\]
The maximum is inside the label expectation. The following procedures train actual pivots, list intervals with high \(G_N\), and test them for a proper divisor. They apply to the specified finite comparisons. [Row implementation](implementing-common-address-rank-comparisons.md) · [Interval power and its population bounds](interval-power-of-common-address-rank-readings.md)

## Estimating the score and choosing pivots

For fixed labels and pivots, a uniform base address gives a bit \(R(a)R(a+h)\) of mean \(C(h)\). Put \(w_J(h)=U^{-1}\sum_{k\in J}e^{-2\pi i kh/U}\). The autocorrelation identity gives \(E_J(R)=\sum_h w_J(h)C(h)\). To sample this sum, assign envelope \(b(0)=1\) and \(b(h)=2^{-i}\) on each shell \(2^i\le |h|_U<2^{i+1}\) of nonzero centered lags. The geometric sum gives \(|w_J(h)|\le1/(2|h|_U)\), and \(D=\sum_h b(h)=O(\log(2U))\). Sample a shell and then a lag with exact probability \(b(h)/D\) using the shell sizes. The real part of \(Dw_J(h)R(a)R(a+h)/b(h)\) has magnitude at most \(D\) and mean \(E_J(R)\).

The zero coefficient is \(|J|/U\). Elsewhere use the finite geometric sum, reducing integer phases modulo \(U\); its denominator has magnitude at least \(4/U\). Absolute precision \(O(\epsilon/(UD))\) for \(w_J(h)\) makes the weighted numerical error at most \(\epsilon/4\) with a sufficiently small absolute constant. The phase calculations and division need \(O(\log U+\log(1/\epsilon))\) bits of precision. Hoeffding's inequality with \(O(D^2\epsilon^{-2}\log(2/\delta))\) fresh samples then gives additive error \(\epsilon\) at failure probability at most \(\delta\). The labels and pivots stay fixed for the whole estimate. This is the interval estimator used for the independent-rotation reference, applied here to a fixed original-grid rectangle. [Earlier interval estimator](common-address-threshold-spectrum-across-balanced-inputs.md#recovering-the-reference-list)

Fix \(0<\epsilon\le1\) and \(0<\delta\le1/2\). Moving the two prefix lengths by \(j,l\) changes their intersection at at most \(|j|+|l|\) addresses. Orthogonal projection and Cauchy–Schwarz give
\[
 |E_J(R)-E_J(R')|\le 2\sqrt{(|j|+|l|)/U}.
\]
With each rank moved at most \(\epsilon^2U/128\), the score changes by at most \(\epsilon/4\). For each label, a random pivot pair lands this close to a maximizing positive-rank pair with probability at least \((\epsilon^2/128)^2\), including when the maximizing rank is an endpoint. Draw \(O(\epsilon^{-4}\log(2/\delta))\) such pairs and estimate every score to \(\epsilon/8\), assigning them total failure probability at most \(\delta/2\). Choose the pair with largest estimated score. With probability at least \(1-\delta\) its true score is within \(\epsilon\) of the optimum and its estimated score is within \(\epsilon\) of that optimum. The constants in the number of draws allocate the other \(\delta/2\) to missing the rank neighborhood. Zero attainable mass poses no difficulty. Store the two chosen addresses; the subsequent lag bit uses this fixed pair at both addresses, with fresh test randomness independent of training and of the choice of pivots.

For a fresh label followed by training with these parameters, the expected true power of the chosen rectangle is at least \(G_N(J)-\epsilon-\delta\) since all powers are in \([0,1]\). Thus the resulting lag bit itself has at least this interval power, provided the training coins are drawn independently of the requested lag.

To estimate \(G_N(J)\) to \(\epsilon\), sample \(O(\epsilon^{-2}\log(2/\delta))\) fresh label pairs and apply the per-label estimator to accuracy \(\epsilon/4\), dividing a failure budget \(\delta/2\) among these calls. Clip estimates to \([0,1]\) and average. Hoeffding for the independent bounded true maxima and a union bound give the claim with failure probability \(\delta\). All costs so far are polynomial in \(n,\epsilon^{-1},\log(2/\delta)\). The counts of score and row evaluations are bounded in advance. Exact discrete draws have expected polynomial bit cost and can also be capped with an error budget by sampling an integer index by rejection and aborting after logarithmically many attempts.

## A list at all public dyadic scales

Let \(F_N(J)\) be the power averaged over independent uniform rank pivots and labels. The integrated rank inequality gives
\[
 G_N(J)^3\le256F_N(J),\qquad \sum_{J\ \mathrm{disjoint}} F_N(J)\le1 .
\]
Indeed if the maximal projected norm at a label is \(m\), moving each rank by at most \(m^2 U/8\) preserves norm at least \(m/2\) and happens with probability at least \(m^4/64\). Average and use Jensen. Thus at one dyadic depth at most \(256/v^3\) cells have \(G_N\ge v\). The score is monotone under inclusion and subadditive under union. [Integrated rank proof](interval-power-of-common-address-rank-readings.md#label-dependent-threshold-choices)

For a public threshold \(0<u\le1\), start with \([0,U)\), estimate scores to \(u/8\), retain cells of estimated score at least \(u/2\), and test both children of each retained nonsingleton. Record retained cells at **every** depth. Cap each retained level at \(\lceil256(8/(3u))^3\rceil\), aborting on overflow. Divide a total failure probability \(\delta\) by the resulting deterministic bound on the number of calls and use fresh estimates at each visited cell. With probability at least \(1-\delta\), no cap is exceeded, every cell with \(G_N\ge u\) is recorded, and every recorded cell has \(G_N\ge3u/8\). The same price \(\mathrm{poly}(n,u^{-1},\log(2/\delta))\) covers the entire tree.

## Verifying prime and trace bands

Fix public \(B\ge1\), \(0<\eta\le1\). Suppose that for one of \(t=p,q,s\) there is an interval \(J\) with \(G_N(J)\ge\eta\) inside the window \([t-W,t+W]\), where
\[
 W=B\sqrt X\quad(t=p,q),\qquad W=B(1+g/\sqrt X)\quad(t=s).
\]
Run the tree with \(u=\eta/2\). For the balanced quarter budgets below these windows are inside \([0,U)\) for all sufficiently large \(N\). Pick in the proof the smallest dyadic length \(D_0\ge 2W+1\). The integer bins of the window meet at most two cells of that length. Subadditivity ensures one of them has score at least \(\eta/2\). For that retained cell, adjoining its immediate neighbors covers \(t\). The resulting interval \(K\) has length at most \(3D_0\le18W\). The algorithm forms this enlargement for *every* retained cell at every depth and clips to the original grid. It uses neither \(t\) nor \(W\) to choose a depth.

Apply both of the following tests. For the prime test use \(K\cap[1,N-1]\) directly. For the trace test intersect \(K\) with the integer interval \([\lceil2\sqrt N\rceil,3X]\); if nonempty, map its endpoints through the increasing function \(Q(y)=(y+\sqrt{y^2-4N})/2\) and round the resulting interval outwards. In either test skip candidate factor intervals longer than \(1000B\lceil\sqrt X\rceil\). Tile all the others by integer intervals of length \(\max(1,\lfloor N^{1/4}/32\rfloor)\), and run the existing balanced approximate-divisor test on every tile. Verify each reported divisor by exact division and the inequalities \(1<d<N\). This costs \(O((1+B)\mathrm{poly}(n))\) per retained cell. Integer square roots suffice for all outward endpoint bounds. [Balanced small-root test and tile size](correlation-in-coarse-factor-addresses.md) · [Cohn and Heninger, Theorem 1.1](https://arxiv.org/pdf/1008.1284#page=2)

For a useful prime cell, the direct interval contains the prime and passes the length cap. For a useful trace cell, \(Q(s)=q\). Each surviving real endpoint \(y\) differs from \(s\) by at most \(18W\). Since \(2\sqrt N\le y,s\le3X\),
\[
 |\sqrt{y^2-4N}-g|
 \le\min\{\sqrt{6X|y-s|},\ 6X|y-s|/g\}.
\]
For \(g\le\sqrt X\), use \(W\le2B\) and the first bound. For \(g\ge\sqrt X\), use \(W\le2Bg/\sqrt X\) and the second. In both cases the root difference is at most \(216B\sqrt X\). Also \(g\le X\) on the balanced inputs, so \(|y-s|\le36B\sqrt X\). Both images lie within \(126B\sqrt X\) of \(q\), hence the outward interval containing \(q\) passes the stated cap.

Taking \(B,\eta^{-1}\le\exp(O(Q_N))\), \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\), and \(\delta=1/4\), the procedure costs expected \(\exp(O(Q_N))\) bit operations per run. On each input satisfying the spectral condition it returns verified factors with probability at least \(3/4\). Independent repetition on that promise has the same expected cost order. A run can end with an empty verified list on other inputs.

For the displayed budgets the fraction of prime pairs \(Y\le p<q\le2Y\) satisfying the spectral condition for any of the three targets is at most \(Y^{-1/2+o(1)}\). Monotonicity and \(G_N^3\le256F_N\) give uniform-pivot mass at least \(\eta^3/256\) on the whole corresponding window. In the companion estimate, allowing \(B\) to grow as above keeps all frequencies \(O(X)\). A fixed reference bin then allows \(O(B\sqrt X)\) possible prime values or gaps at each \(X\). For a trace bin \(k\), use \(|g^2-(k^2-4X^2)|\ll B(X+g\sqrt X)\) and split at \(g=\sqrt X\) as in the endpoint estimate. The factor \(B\eta^{-3}\) is \(Y^{o(1)}\), so the population bound applies to the union of the three windows. A lower bound on the requisite spectral mass for a specified input remains unproved. The upper bound concerns this particular rank statistic. [Balanced population bound](interval-power-of-common-address-rank-readings.md)
