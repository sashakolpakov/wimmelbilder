# Sharp Cauchy couplings of near-matched circle maps

This note acquires fine traces and exact retained-coordinate samples for two different circle maps at every positive kernel width, under an explicit closeness certificate. The certificate is measured against the root-grid spacing. No quantitative version of Mann's theorem or nonzero separation theorem for general short phase sums is assumed.

Let \(t\) range over a supplied bounded rational polytope in a binary integer box. Let \(z(t),w(t)\in\mu_n\) be written affine phases on the same binary modulus \(n\ge2\); different initial moduli can be put on their explicitly written least-common-multiple grid. Let
\[
 A(z)=\eta_A\frac{z-a}{1-\bar a z}=\frac{P_A(z)}{Q_A(z)},
 \qquad
 B(z)=\eta_B\frac{z-b}{1-\bar b z}=\frac{P_B(z)}{Q_B(z)},       \tag{1}
\]
where the parameters are Gaussian rational, \(|\eta_A|=|\eta_B|=1\), and \(|a|,|b|<1\). Supply rational \(T\ge1\) and \(H\ge0\) satisfying
\[
 T\ge\frac{1+|b|}{1-|b|},\qquad
 \sup_{|z|=1}|A(z)-B(z)|\le H,\qquad nTH\le1.                \tag{2}
\]
These need not be unexplained oracle promises. One directly computable sufficient bound is
\[
 H\ge\frac{\|P_AQ_B-P_BQ_A\|_1}{(1-|a|)(1-|b|)},            \tag{3}
\]
with certified rational upper and lower bounds on the displayed algebraic constants. The final inequality in (2) is then a rational check. Its failure gives no conclusion about another method.

For any positive rational \(\delta\), define
\[
 K(t)=\frac{\delta^2}{\delta^2+|A(z(t))-B(w(t))|^2}.           \tag{4}
\]
Multiply, if desired, by an eligible nonnegative pure rational-product mark \(W(t)\) on written affine angle axes. Genuine occupied poles in that mark are handled as in the existing source. With total charged data \(S\), requested absolute bits and degrees included, and lattice-plus-angle dimension \(d\), the trace of \(WK\) costs
\[
                       (2S)^{O(d\log(d+1))}.                 \tag{5}
\]
The same bound holds for exact normalized sampling in expectation, with canonical \(t,z,w\) retained. At fixed dimension the width costs only its bit length, even if \(n\delta\) is arbitrarily small. Written affine restrictions remain present throughout. The algorithm can first decide that the positive support is empty.

## Diagonal and off-diagonal pieces

Put \(R_0=B(z)-B(w)\) and \(e=A(z)-B(z)\). The Möbius identity gives
\[
 |R_0|=\frac{(1-|b|^2)|z-w|}{|1-\bar bz|\,|1-\bar bw|}
       \ge\frac{|z-w|}{T}.
\]
Distinct \(n\)-th roots satisfy \(|z-w|\ge2\sin(\pi/n)\ge4/n\). Consequently, on the off-diagonal set,
\[
                 |e|\le\tfrac14|R_0|,\qquad
 \tfrac34|R_0|\le|A(z)-B(w)|\le\tfrac54|R_0|.                \tag{6}
\]
Thus every exact coincidence is on \(z=w\), and no unproved general nonzero gap has been used. The phase \(v=z/w\) is affine. Its canonical residue zero describes the diagonal; residues \(1,\ldots,n-1\) describe the complement. These are paid angle panels, with no scan over \(n\) labels. On the diagonal, (4) is a single univariate rational factor in \(z\), with all other parameter correlations and marks preserved. Its cleared denominator has the explicit positive \(\delta^2\) guard.

The common-map baseline
\[
                    K_0=\frac{\delta^2}{\delta^2+|R_0|^2}
\]
is acquired at every width by [the matched-residual source](matched-rational-residuals-on-affine-phase-grids.md). Equation (6) yields the pointwise comparison
\[
                  \frac{16}{25}K_0\le K\le\frac{16}{9}K_0
                    \quad(z\ne w).                         \tag{7}
\]
Compute the actual masses of \(WK\) on the diagonal and \(2WK_0\) off it. The first is a one-phase rational-product trace; the second is the matched-map trace on an affine residue interval. Their positive support tests and witness bounds supply the normalization guards. Choose between these two acquired masses, sample its normalized component, accept every diagonal proposal, and accept an off-diagonal proposal with probability \(K/(2K_0)\). The resulting law is exactly proportional to \(WK\), with at most \(25/8\) expected proposals. The marks cancel from the acceptance ratio. Certified lazy comparisons pay the mixture and acceptance coins; a tiny total mass is not replaced by a presumed known normalizer.

## A polynomial-size fine inverse expansion

For the fine trace, clear one common denominator on the two circle axes:
\[
 Q=Q_A(z)Q_B(z)Q_B(w),\quad
 N=[P_A(z)Q_B(w)-P_B(w)Q_A(z)]Q_B(z),
 \quad N_0=\Delta_B(z-w)Q_A(z),
\]
where \(\Delta_B=\eta_B(1-|b|^2)\). Then
\[
 D_0=\delta^2|Q|^2+|N_0|^2,
 \qquad E=|N|^2-|N_0|^2,
 \qquad K=\frac{\delta^2|Q|^2}{D_0+E}.                       \tag{8}
\]
Conjugation on the torus replaces \(z,w\) by \(z^{-1},w^{-1}\), so all these are exact Gaussian-rational Laurent polynomials in two variables. The common denominator is essential: subtracting expressions with different denominators would not justify the following relative estimate.

By (6), on the off-diagonal set,
\[
 |E|=|Q|^2\bigl||R_0+e|^2-|R_0|^2\bigr|
 \le\frac9{16}|Q|^2|R_0|^2\le\frac9{16}D_0.                 \tag{9}
\]
Consequently, with \(\theta=9/16\),
\[
 K_J=\sum_{j=0}^{J}\frac{\delta^2|Q|^2(-E)^j}{D_0^{j+1}},
 \qquad |K-K_J|\le\frac{\theta^{J+1}}{1-\theta}.             \tag{10}
\]
If the parameter box has at most \(V\) sites and \(W\le M\) there, choose
\(J=O(b_0+\log(2V)+\log(2\max(1,M)))\) for requested absolute trace error \(2^{-b_0}\). Coefficient norms and the acquired univariate guards give such an \(M\) with polynomial bit length.

Every summand in (10) is actually within the paid source contract. Explicitly,
\[
 D_0=\underbrace{\delta^2|Q_A(z)Q_B(z)|^2|Q_B(w)|^2}_{U}
       +\underbrace{|\Delta_B|^2|Q_A(z)|^2|1-z/w|^2}_{V_0}.  \tag{11}
\]
Both terms are nonnegative products of univariate factors on \(z,w,z/w\). Thus
\(D_0^{j+1}=\sum_{\ell=0}^{j+1}\binom{j+1}{\ell}U^\ell V_0^{j+1-\ell}\)
has only \(j+2\) explicitly written positive products. The numerator in (10), expanded as a two-variable Laurent polynomial, has degree \(O(j+1)\), \(O((j+1)^2)\) monomials and polynomial coefficient bit heights. It is a signed sum of separable monomials, which the numerator contract permits. Multiplication by the written mark \(W\) adds its actual charged factors.

Since \(|Q|\ge(1-|a|)(1-|b|)^2\) on the circle, \(D_0\ge\delta^2|Q|^2\) supplies a polynomial-bit denominator guard; taking its \((j+1)\)-st power multiplies the guard length by \(j+1\). Numerical factor degrees and all listed occurrences also grow only polynomially. [The uniform affine trace theorem](growing-dimension-traces-and-sampling-of-affine-rational-products.md) therefore computes each off-diagonal trace in (10), with the actual phase correlation and residue-interval exclusion retained. Give these calls enough extra bits for their \(J+1\) signed sum. Together with the diagonal trace and (10), this proves (5). No expansion with exponentially many unmerged terms, and no unspecified joint division, is used.

For example, take \(B(z)=z\) and \(A(z)=(z-a)/(1-az)\) with nonzero real rational \(|a|\le1/(4n+1)\). Then \(|A(z)-z|\le2|a|/(1-|a|)\le1/(2n)\), so (2) holds with \(T=1\). The maps are distinct, and the theorem applies even when \(\delta\) is much smaller than \(1/n\). This illustrates the stated regime; it gives no generic separation for an unrelated parameter of constant size.

This construction is separate from [sampling at the grid-spacing scale](critical-width-cauchy-couplings-of-two-phase-laws.md), which allows arbitrary unit-valued parents in its first theorem but needs a coarse enough width. Here the all-width gain comes from the explicit near-map certificate and the paid diagonal. Neither source proves useful all-input factor visibility or a classical \(L_N[1/4,O(1)]\) factoring algorithm.
