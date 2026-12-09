# Positive affine resolvents force a searchable boundary factor

Let \(N>1\), \(L=\operatorname{bitlen}(N)\), and let the legal domain be a written Cartesian product \(I\times J\) of positive integers, with one word per pair, where \(I\) is finite and
\[
 J=\{y_0+s j:0\le j<n\},\qquad s>0
\]
is an integer progression with \(n\ge1\). All operands and endpoints have \(O(L)\) bits. Take \(I,J\subseteq[2,N-1]\) when a proper factor is required. Original-domain membership tests are charged if the output must belong to this domain, rather than merely be a verified proper divisor.

Consider
\[
 g(X,Y)=\sum_i u_i(X)\frac{P_i(X,Y)}{t_i(X,Y)^{m_i}},
 \qquad t_i=a_iX+b_iY+c_i>0\quad\text{on }I\times J,
\tag{1}
\]
where the affine denominators have real coefficients, \(m_i\ge0\) are integers, and \(\deg_Y P_i\le d\). Rational written denominators suffice for the algorithmic source below. Coefficients of the numerators and the \(u_i\) may depend arbitrarily on the fixed row \(X\), and may be complex. Put
\[
 M=\sum_i m_i,\qquad A=(M+1)(d+M+1)^2.
\tag{2}
\]
At site \(j\), write \(\delta(j)=\min(j,n-1-j)\). The following point-energy bound holds:
\[
 |g(X,y_0+s j)|^2
 \le \min\!\left(1,\frac{2048A}{\delta(j)+1}\right)
       \sum_{\ell=0}^{n-1}|g(X,y_0+s\ell)|^2.
\tag{3}
\]
Consequently, if a nonzero \(g\) puts at least fraction \(\eta>0\) of its total squared energy on \(XY=N\), some true cofactor is among the first or last
\[
 K=\min\left(n,\left\lceil2048A/\eta\right\rceil\right)
\tag{4}
\]
sites of \(J\). Enumerating these sites and testing division finds a factor without computing \(g\), its coefficients, or any Gram.

## Discrete polynomial bound

For a complex polynomial \(p\) of degree at most \(D\) on any \(K\)-point consecutive integer grid,
\[
 |p(j_0)|^2\le
 \min\left(1,\frac{64(D+1)^2}{K}\right)\sum_j|p(j)|^2.
\tag{5}
\]
Constants and single-site grids are immediate. Otherwise let \(B\) be the maximum modulus on the interval between the grid endpoints, attained at \(x_*\). Rotate \(p\) and take its real part so its value there is \(B\). Markov's inequality bounds this real polynomial's derivative by \(2D^2B/(K-1)\). One side of \(x_*\) contains an interval of length \((K-1)/(4D^2)\) on which \(|p|\ge B/2\). If \(K-1\ge8D^2\), this interval contains at least \(K/(16D^2)\) grid points. This proves (5); otherwise its nontrivial bound exceeds one and the trivial bound suffices. [Markov inequality, Theorem 1](https://www.ms.uky.edu/~larry/paper.dir/markov.baks/markov.pdf#page=1)

## Local control of the denominator

Fix \(X\). The common denominator
\[
 Q_X(j)=\prod_i t_i(X,y_0+s j)^{m_i}
\]
is positive throughout the real interval \([0,n-1]\), since each affine factor is positive at both endpoints. Its nonconstant factors have at most \(M\) real pole multiplicities, all outside the interval. The common numerator \(p_X\) of \(g=p_X/Q_X\) has degree at most \(D=d+M\).

At a site \(j_0\), put \(\delta=\delta(j_0)\), \(R=\lfloor\delta/[4(M+1)]\rfloor\), and \(K_0=2R+1\). On the centered \(K_0\)-point window, if \(R>0\), every pole is at distance at least \(3\delta/4\). Thus
\[
 \left|\log\frac{Q_X(j)}{Q_X(j_0)}\right|
 \le \frac{4M}{3\delta}|j-j_0|\le\frac13.
\tag{6}
\]
For \(R=0\) the only ratio is one. In every case
\[
 K_0\ge\max(1,\delta/[4(M+1)])
       \ge(\delta+1)/[5(M+1)].
\]
Apply (5) to \(p_X\) on this window and use (6). Since \(e^{2/3}<2\), enlarging the sum to the whole row gives (3), with room in the constant 2048. This includes \(n=1\), constant denominators, and small windows. No coefficient-height or pole-separation bound is needed.

## Acquisition and verification

Every positive row contains at most one true cofactor. If all true cofactors lay outside the first and last \(K\) sites, they would have \(\delta\ge K\). Their factors in (3) would then be strictly less than \(\eta\), contradicting the promised true-energy fraction after summing over rows. Hence the boundary list contains a divisor. Integer division verifies it and recovers its partner; use the charged membership test if an original-domain word is required.

The total work is
\[
 O\!\left(\min(n,1+A/\eta)\operatorname{poly}(L)\right),
\tag{7}
\]
plus any original-domain membership cost. A written menu of boxes is handled by paying this cost on every attempted box. The argument supplies no free choice of a useful box.

Positive mixtures of scalar squared energies satisfy the same conclusion if each scalar satisfies the same \(M,d\) bounds, regardless of mixture size. A coherent sum must instead pay its common denominator complexity before applying (2).

## Scope of the positive source

The [additive-resolvent supplier](../../morerumor/ADDITIVE_RESOLVENT_TENSOR_PRICE.md) prices reciprocal powers of positive additive readings on an explicitly supplied path graph. Canonical affine denominators (1) fit that denominator contract because \(X,Y\) are additive readings of their physical bits. To acquire the finite-precision product Grams, the domain must additionally have a supplied compatible inexpensive path graph, and its numerators and weights must belong to the supplier's priced moment interface. The arbitrary \(I\), \(u_i(X)\), and row-dependent numerator coefficients allowed in the structural theorem are not automatically supplied by this operation. The boundary scan itself needs none of those additional sources.

If \(M,d,\eta^{-1}\le\exp(O(Q_N))\), with \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\), the endpoint scan costs \(\exp(O(Q_N))\). This is conditional on the stated concentration and supplied domain. No all-input existence of such a box and bank has been proved. On a broad box with all true cofactors deep in its interior, (3) instead bounds the available energy fraction.

The theorem does not cover denominators additive in arbitrary digit functions, nonlinear canonical-operand readings, poles within the row interval, or jointly clipped domains that delete most false sites from each row. Their actual graphs, legal multiplicities and acquisition costs remain separate. The concentrated [product-residual reciprocal](rational-product-weights-and-exact-source-height.md) has a pole at \(Y=(N-1/C)/X\) near a true cofactor; any row crossing that pole fails the positivity premise. No low exact separation-rank assumption enters (3).
