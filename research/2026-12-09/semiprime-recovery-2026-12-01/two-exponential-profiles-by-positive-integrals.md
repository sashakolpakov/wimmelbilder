# Two exponential profiles: a fine frame from positive integrals

This is an independent two-profile source using the existing fine polynomial-energy terminal. It needs no sums with an algebraic level deleted. The exact analytic change of basis is retained: rounding its exponential coefficient before subtraction is not part of the algorithm. No all-input visibility premise is proved.

## Data and an exact pivot

Let Ω be the integer points of a written bounded rational polygon, optionally restricted to an affine lattice coset. Its sections are complete. Let V≥|Ω| be a known bound of polynomial bit length. Fix a rational ordinary polynomial v, possibly complex. Clear denominators in its real and imaginary components and put m=|v|². Then m is integer-valued and at least one on nonzero support. Fix M0≥1 bounding m on Ω; log M0, degrees, and coefficient heights are charged.

The two energies q1,q2 are real rational polynomials. Every energy (1−u)q1+u q2, 0≤u≤1, must be eligible for the fine quasiconvex-polynomial-energy source on the real polygon. A supplied certificate is charged; convexity of both endpoints suffices. Constant shifts preserve eligibility. The same source handles the supplied lattice, residue cosets, and physical MSB-prefix rectangles.

Empty support gives rank zero. Otherwise acquire an actual minimizer z0 of q1 on m≠0. Define
\[
 d_0=(q_2-q_1)(z_0),\quad c=e^{-d_0/2},\quad
 Q_u=(1-u)(q_1+d_0)+u q_2,\quad h=q_2-q_1-d_0.             \tag{1}
\]
The polynomials and d0 are rational. Store c by the exact descriptor “exponential of the rational −d0/2”; do not round it into an ordinary change-of-basis matrix. The analytic frame is
\[
 f_1=v e^{-q_1/2},\qquad
 g=v(e^{-q_2/2}-c e^{-q_1/2}).                            \tag{2}
\]
Rank one is exactly h=0 on m≠0, decided by the ordinary polynomial nonzero-support test for mh². Otherwise g has positive norm and g(z0)=0 while f1(z0)≠0.

Write G1=Σ|f1|² and Gg=Σ|g|². The pivot and Cauchy–Schwarz on Ω without z0 give
\[
 \frac{|f_1(z_0)|^2}{G_1}\ge\frac1{VM_0},\qquad
 \frac{|\langle f_1,g\rangle|^2}{G_1G_g}\le1-\frac1{VM_0}. \tag{3}
\]
Thus the Gram of f1/√G1,g/√Gg has least eigenvalue at least κ0=1/(2VM0). Compact scales s_i with s_1²∈[G1/2,2G1], s_2²∈[Gg/2,2Gg] give diagonals in [1/2,2] and least eigenvalue at least κ0/2. Their cancellation-free acquisition follows below.

## Positive divided differences

Pointwise, including h=0 by continuity,
\[
 g=-\frac{vh}{2}\int_0^1e^{-Q_u/2}\,du,                  \tag{4}
\]
\[
 |g|^2=mh^2\int_0^1\min(u,1-u)e^{-Q_u}\,du.              \tag{5}
\]
For (5), square (4) and use the density 4min(u,1−u) of the mean of two independent uniform variables. Every integrand is nonnegative with an ordinary polynomial mark. Exact zeros on h=0 need no deleted-level summation oracle. We use positive quadrature for (4), since its finite expansion also prices cross entries.

## Uniform positive quadrature with logarithmic range cost

Compute an integer T≥1 bounding |h(z)| on all physical words by coefficient sums and coordinate bounds. Only log T is charged. For |h|≤T define I(h)=∫₀¹exp(−uh/2)du and A(h)=max(1,exp(−h/2)). Reflection reduces the lower bound to h≥0; integration on [0,1/(T+1)] yields
\[
 I(h)\ge A(h)/[2(T+1)].                                  \tag{6}
\]
Partition [0,1] symmetrically into O(log(T+1)) geometric panels. The endpoint panels have length 1/[2(T+1)], and each interior panel's width is at most one quarter of its distance to the nearer endpoint. Fixed-ratio subdivision gives rational endpoints with polynomial bit length.

For an interior panel, the complex disk centered at its midpoint with radius equal to the panel width stays in 0≤Re u≤1. Endpoint disks overshoot by at most 1/[4(T+1)]. Hence |exp(−uh/2)|≤e A(h) on all these disks. The real panel has half that radius. Taylor degree D gives uniform error O(2^(−D)A(h)). A positive Gauss–Legendre rule exact to degree D has the same error bound up to a constant, because its weights sum to the panel length. Summing panel errors introduces no numerical T inventory. Equation (6) shows that
\[
 D=b+\lceil\log_2(T+1)\rceil+O(1),\qquad
 J=O(\log(T+1)[b+\log(T+1)])                             \tag{7}
\]
suffice for relative error 2^(−b), simultaneously for all |h|≤T.

These positive nodes and weights have a polynomial-bit acquisition. Form the rational Legendre polynomial, isolate its simple roots, and use its positive weight formula. Degrees and coefficient heights are polynomial in D. Round nodes inside their panels with error at most ε/[C(T+1)] and weights positively with relative error at most ε/C. Every exponential changes by at most exp(O(ε)); polynomial root-separation guards and b+log T bits of final node precision are charged. Increasing D and the guards by constants gives rational nodes u_i∈[0,1] and positive rational weights ω_i with the stated uniform error. This expands numerical D, not numerical T.

Set
\[
 \widetilde g=-\frac{vh}{2}\sum_{i=1}^J\omega_i e^{-Q_{u_i}/2}.
\]
The approximation is pointwise:
\[
 |\widetilde g-g|\le\varepsilon|g|,\qquad
 (1-\varepsilon)^2G_g\le\|\widetilde g\|^2
 \le(1+\varepsilon)^2G_g.                                 \tag{8}
\]
Both sides vanish when h=0. The same bound holds on every clipped set of words.

## Fine diagonal and cross entries

Choose a positive integer D_h clearing the coefficients of h and put h0=D_h h. Then h0 is integer-valued and |h0|≥1 wherever nonzero. Write Q_i=Q_{u_i} and
\[
 H_i=\sum_\Omega m h_0^2e^{-Q_i},\qquad
 H_{ij}=\sum_\Omega m h_0^2e^{-(Q_i+Q_j)/2}.
\]
The squared norm of the quadrature frame is the positive sum
\[
 \widetilde G_g=(4D_h^2)^{-1}\sum_{i,j}\omega_i\omega_jH_{ij}.
                                                               \tag{9}
\]
All energies in (9) are intermediate energies plus rational constants. The fine source supplies positive H_ij to relative precision, or exact zero. At their support minima the integer mark is at least one. Positive summation in scientific notation therefore supplies the diagonal without cancellation or a numerical exponent cost. Together with (8), it supplies Gg itself to arbitrary fine relative precision. G1 is a direct source call. Compact scales s_i in Section 1 follow by comparing logarithmic scales and approximating positive mantissas.

For cross terms put
\[
 I_i=\sum_\Omega m h_0e^{-(q_1+Q_i)/2}.
\]
There is no need to acquire the nonpolynomial mark |h0|. If ν_i is the minimum of (q1+Q_i)/2 on m h0≠0, then at an attaining word m|h0|≥1, and
\[
 e^{-\nu_i}\le\sqrt{G_1H_i}.                              \tag{10}
\]
Thus the signed moment terminal's absolute unit is at most the correct Cauchy scale. On any clipped domain its support-minimum scale satisfies the same bound using the global G1,H_i. All numerator and denominator coefficient-height guards remain polynomial.

The finite cross entry is −Σω_i I_i/(2D_h). Since H_ij≥0, (9) implies
\[
 \sum_i\frac{\omega_i\sqrt{H_i}}{2D_h}
 \le\sqrt J\sqrt{\widetilde G_g}.                          \tag{11}
\]
Acquire each signed I_i to absolute error δ exp(−ν_i), with δ of order ε/J. Equations (10)–(11) bound the summed cross error by O(ε)√(G1 Gg); only O(log J) additional precision is used. Finally (8) bounds the difference between the exact and quadrature cross entries by ε√(G1 Gg). This prices exact analytic-frame entries, not merely a new approximate feature span.

The same construction gives all clipped Gram entries in one fixed global frame. Positive diagonal sums on a prefix or residue coset are bounded by the global diagonal sums; (10) uses global norms. A bounded signed score is handled by its written positive and negative pieces, with their count and coefficient magnitudes charged. In particular, the existing prime panel uses its actual ℓ−1 affine cosets, and the prefix receiver uses O(L) physical bit stages.

For requested spectral relative error 2^(−b), choose the internal quadrature and moment accuracy a fixed multiple smaller than 2^(−b)κ0. Since log(1/κ0)=O(log V+log M0), (3), (8), and (10)–(11) give a relative approximation to the global frame Gram and additive error 2^(−b) in its fixed normalized clipped entries. All work is polynomial in the written input, numerical ordinary degrees, b, log T, log V, log M0, and the actual chart inventory. No successful packet coefficients or supplied condition number are needed.

The output basis (2) retains the exact rational-log descriptor for c. A receiver uses its integral moments directly and may choose a rational direction in the normalized analytic frame. We do **not** claim that an ordinary rounded matrix converting the original two features to this frame preserves Loewner accuracy: that rounding can erase a tiny difference direction. The compact scale representation and the exact analytic descriptor are part of the source contract.

## Two distinct selection corollaries

First, take a residual-ideal family q_c=q_ref+c·ψ on a supplied convex eligible region, with ψ=0 at every true word, and a signed score nonpositive on false words. A coherent packet with coefficients a_i≥0 and sum one has pointwise amplitude
\[
 e^{-q_{\bar c}/2}\le\sum_i a_i e^{-q_{c_i}/2},\qquad
 \bar c=\sum_i a_i c_i.
\]
Equality holds on true words. Thus the scalar score at bar c is at least the packet score. A successful nonnegative packet implies a successful scalar in the same parameter region, with the same panel and no packet-size loss. More generally, if A=Σa_i≠0 and Re(a_i/A)≥0 for every i, apply this argument to those real parts and use |Σ(a_i/A)e^(−q_i/2)|≥Re Σ(a_i/A)e^(−q_i/2). This is a pointwise Jensen collapse, distinct from the two-profile conditioning theorem.

Second, a supplied opposite-sign pair with coefficients exp(r1),−exp(r2), where r1,r2 are rational, has shifted rational energies Q1=q1−2r1,Q2=q2−2r2. Equation (5) writes its squared amplitude as a positive mixture with the fixed ordinary polynomial numerator Δ=Q2−Q1. Therefore a nonnegative original signed score for a pair with positive total squared mass implies a nonnegative scalar score for some intermediate energy with numerator Δ. If q1,q2 belong to the residual-ideal family, the u-dependent constant energy shift can be discarded from that scalar score. The remaining u direction vanishes on true words. The published concave selector can therefore search this supplied segment, or a supplied eligible common-refit box times the segment, using the fixed polynomial numerator Δ. No quadrature is needed for this existential-to-constructive selector reduction. Equal r values kill the true amplitude, as the formula correctly shows.

Arbitrary rational unequal coefficients would put their logarithmic ratio into Δ; a robust rational-source approximation for that variant is not asserted here. General signed packets also do not collapse by Jensen. Their continuous column-pricing correlations can have a signed physical mark, so a scalar concavity oracle does not automatically optimize them. Neither corollary supplies an all-input useful energy region.

Sources and scope: [fine polynomial-energy moments and exact support minima](../fine-moments-of-quasiconvex-polynomial-energies.md) supply the actual polynomial-mark calls. [Computable bank selection and the signed prime-panel receiver](computable-bank-selection-on-the-folded-digit-rectangle.md) use the resulting common-frame entries. [Residual-ideal concave parameter selection](residual-ideal-concave-parameter-selection.md) supplies the final scalar parameter search. The divided-difference identity and Gaussian quadrature are elementary constructions; the new source transfer here is their fine conditioning invoice for an analytic two-profile frame without deleting its exact zero level.
