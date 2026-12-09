# Gaussian score tangents and the divisor curve

Consider a finite grid with one positive-score site. A tangent to a sharp Gaussian target gives a necessary inequality for its location using moments of a prior weight. If the shifted affine-score decoder fails its finite-precision test, all points excluded by that inequality above the grid's minimum prior energy lie in one disk. Its squared radius is at most \((1+8\log(nA))/T_1\), where \(n\) is the number of sites, \(A\) is the ratio of the largest to smallest positive mark, and \(T_1\) is the target temperature parameter. The prior energy can be arbitrary in this comparison. For an isotropic Gaussian prior on the divisor rectangle, even the portion of the real divisor curve below the grid minimum contributes at most two additional candidate first-coordinate indices when the first stride is the larger one.

## A tangent computed at one prior

Let \(\mathcal D\subset\mathbb R^2\) be a nonempty finite set of sites, \(n=|\mathcal D|\), \(a_z>0\), and \(A=\max a_z/\min a_z\). Supply a real energy \(\rho\) on the sites and at every real point to be tested. Put \(W_z=a_z e^{-\rho(z)}\) and \(Z=\sum_z W_z\). Suppose exactly one site \(x_*\) has \(\sigma_{x_*}>0\), with \(-b\le\sigma_z\le0\) elsewhere. The prior and target use the same sites, marks and scores. The target at \(x\) is
\[
 S_1(x)=\sum_{z\in\mathcal D}\sigma_z a_z e^{-T_1\|z-x\|^2}.
\]
Assume \(S_1(x_*)>0\). On distinct integer sites, a sufficient condition is \(bnA e^{-T_1}<\sigma_{x_*}\), by bounding the total negative weight away from \(x_*\). In the arithmetic instance below one can take \(T_1=128L\), with natural exponentials and \(L\) a binary length.

Define the signed moments
\[
 s=\sum_z\sigma_zW_z,\qquad M_s=\sum_z\sigma_zW_z z,\qquad
 C_s=\sum_z\sigma_zW_z zz^\top,\qquad R_s=\sum_z\sigma_zW_z\rho(z).
\]
At \(x=x_*\) the exponent change \(d_z=-T_1\|z-x\|^2+\rho(z)-\rho(x)\) vanishes at the positive site. At every other site, multiply \(e^{d_z}\ge1+d_z\) by the nonpositive signed weight. This proves the strict, division-free necessary condition
\[
 \begin{split}
 0< e^{-\rho(x_*)} S_1(x_*)&\le U(x_*),\\
 U(x)&=(1-\rho(x))s+R_s
       -T_1\big(\operatorname{tr} C_s-2x^\top M_s+s\|x\|^2\big).
 \end{split}                                                     \tag{1}
\]
Thus the exact inequality \(U(x)\le0\) excludes \(x_*=x\), including equality. Multiple positive sites would invalidate the termwise sign argument for a target centered at just one of them. For finite-precision use, a certified upper enclosure at most zero suffices. Each normalized moment error can be propagated through the displayed linear combination at a supplied \(x\). One can subtract a common energy constant before computing all the moments, preserving signs and avoiding subtraction of an unnecessary constant in \(R_s-\rho(x)s\). A common positive scientific scale also preserves the test. There is no universal separation of \(U(x)\) from zero, so a precision cap may leave points undecided.

## What a negative affine Gram comparison implies

Let \(v_z=(1,z_1,z_2)^\top\). Assume the prior's signed and unsigned affine Gram matrices satisfy
\[
 D=\sum_z\sigma_zW_z v_zv_z^\top\preceq-\delta G,\qquad
 G=\sum_z W_z v_zv_z^\top,\qquad \delta>0.                       \tag{2}
\]
In particular \(s\le-\delta Z<0\). Write \(\mathbb E_W f=\sum W_z f(z)/Z\), \(\mathbb E_s f=\sum\sigma_zW_z f(z)/s\), and \(m_s=M_s/s\). The signed functional has mass one and is nonnegative on squares of affine forms by (2). Consequently
\[
 \mathbb E_s\|z-x\|^2=\|x-m_s\|^2+\mathbb E_s\|z-m_s\|^2
 \ge\|x-m_s\|^2 .
\]
This allows \(m_s\) to lie outside the convex hull of the grid. Division appears only in the analysis of the region excluded by (1).

Set \(h=\rho-\min_{\mathcal D}\rho\), extending the same subtraction to real test points. Every excluded \(x\) satisfies
\[
 T_1\mathbb E_s\|z-x\|^2+h(x)\le 1+\mathbb E_s h
 \le 1+(b/\delta)\mathbb E_W h.                                  \tag{3}
\]
The first inequality divides \(U(x)\le0\) by the negative \(s\). The second uses \(h(z)\ge0\) on the grid, \(-\sigma_z\le b\) and \(|s|\ge\delta Z\). For \(b=8\delta\) the excluded set in \(h(x)\ge0\) therefore satisfies
\[
 \|x-m_s\|^2\le\frac{1+8\mathbb E_W h}{T_1}
 \le\frac{1+8\log(nA)}{T_1}.                                     \tag{4}
\]
Indeed \(Z_h=\sum_z a_z e^{-h(z)}\ge\min a_z\), and for \(p_z=W_z/Z\) the entropy identity is \(\mathbb E_Wh=-\sum_z p_z\log p_z+\mathbb E_W\log a_z-\log Z_h\). On a first-coordinate progression of stride \(s_1>0\), a disk of radius \(R\) meets at most \(1+\lfloor2R/s_1\rfloor\) distinct first indices. The strict sublevel \(h(x)<0\) already contains no grid site by definition. Its length on a real curve needs a separate geometric argument if the object being counted is the first-coordinate projection of a curve exclusion.

## The actual finite decoder branch

Take an integer \(N>1\), \(L=\operatorname{bitlen}(N)+2\), and a rectangle of candidate proper operands \(2\le z_1,z_2<N\), possibly restricted to a first-coordinate progression and to intervals on either axis. Use \(a_z=(z_1-1)^2(z_2-1)^2\). All sums use this same proper grid and mark. The relevant unique-site instance has exactly one legal ordered factor pair on the grid. For example, a supplied first-coordinate isolating residue can have this property. The isolation procedure and its success probability are separately charged if an application uses a random residue. A grid with several true sites still permits the positive signed-prefix decoder, while (1) requires a unique positive site. [Prime-residue isolation](semiprime-recovery-2026-12-01/prime-residue-isolation-preserving-fine-gaussian-sums.md)

For \(t>2L\) distinct panel primes first process any gcd that already yields a proper divisor. Set \(j(z)=t^{-1}\#\{\ell:\ell\mid z_1z_2-N\}\), and take
\[
 \sigma_z=j(z)-2L/t,\qquad \delta=L/(4t),\qquad b=2L/t=8\delta .
\]
If the residual is nonzero with \(k\ge1\) distinct prime divisors then \(2\cdot3^{k-1}\le|z_1z_2-N|<2^{2L}\), giving \(k\le3L/2\). Thus \(\sigma'_z=\sigma_z+2\delta=j(z)-3L/(2t)\) is nonpositive at all false sites. At a true site \(j=1\), and the original score there is at least \(1/(2L+1)\), since \(t\) is integral. Here \(nA<N^6\), \(b<1\), so the stated \(T_1\) gives strict target positivity. The shifted score is used for decoding. The moments in (1) use the original score.

Form \(D'=D+2\delta G\) using the panel. On the nonzero affine feature space obtain the source's common frame \(G_f\succeq I/4\) and a rational symmetric approximation \(\widehat D'_f\) with spectral norm error at most \(\delta/32\). The polynomial square mark can equivalently be absorbed into each affine feature as \((z_1-1)(z_2-1)v_z\). If the frame uses the ambient coordinates before progression substitution, restriction or an affine change of basis on their common span gives the same Gram inequality. Shared null directions contribute zero to both forms. [Acquired frame, shifted panel and prefix recovery](semiprime-recovery-2026-12-01/computable-bank-selection-on-the-folded-digit-rectangle.md#automatic-margin-for-the-original-prime-panel-threshold)

Test the rational matrix \(\widehat D'_f-(\delta/8)I\) for a strictly positive direction by exact symmetric elimination. If there is one, a rational vector \(v\) of polynomial bit height in the matrix data satisfies \(v^\top D'_f v>(3\delta/32)\|v\|^2\). Rational rescaling gives \(1\le\|v\|\le2\). Keeping this vector fixed gives a positive shifted root score with a known lower bound. Child prefix scores add to the parent. For a root lower bound \(\rho_0>0\) and at most \(2L\) binary splits, choosing the larger approximate child at absolute error \(\rho_0 2^{-2L}/16\) leaves a strictly positive leaf. Verify the returned operands and product. This branch pays for coset measurements throughout descent.

Otherwise \(\widehat D'_f\preceq(\delta/8)I\), including equality. Then
\[
 D'_f\preceq(5\delta/32)I\preceq(5\delta/8)G_f,\qquad
 D_f\preceq-(11\delta/8)G_f\preceq-\delta G_f.
\]
This finite, certified branch gives (2) in the original coordinates. A timeout, a failed source promise or an unresolved approximation at lower precision does not establish (2).

For rational quasiconvex polynomial prior energy the written moment source covers polynomial marks, in particular the additional \(\rho(z)\) in \(R_s\), and normalization at a grid minimum. Its rectangular prefixes and affine cosets must stay in the supplied class. Charge the written energy, degree, all coefficient and guard bits, all panel primes and residue charts, and the scientific precision of the common-frame entries. The elementary inequality for an arbitrary \(\rho\) presumes its indicated data. [Fine moments of quasiconvex polynomial energies](fine-moments-of-quasiconvex-polynomial-energies.md) · [Prime-panel chart and precision costs](semiprime-recovery-2026-12-01/computable-bank-selection-on-the-folded-digit-rectangle.md)

## Rectangular lattice priors and the real divisor curve

For a Cartesian product of two finite consecutive progression-index intervals, suppose \(\rho=\rho_1+\rho_2\) with each coordinate energy convex on its index interval. Write \(h=h_1+h_2\) by subtracting the two coordinate minima. In either interval choose a minimizing index \(j_0\). Send \(j\) to the index on the same side of \(j_0\) at distance \(\lfloor|j-j_0|/2\rfloor\). Convexity gives at most half the original excess energy at this index, and each index has at most three preimages. The coordinate product therefore gives \(\sum e^{-h/2}\le9\sum e^{-h}\). Jensen's inequality yields
\[
 e^{\mathbb E_Wh/2}\le\mathbb E_W e^{h/2}\le 9 A,\qquad
 \mathbb E_W h\le\min\{\log(nA),\,2\log(9A)\}.
\]
This estimate permits unequal strides, flat energies and arbitrary positive marks of the given ratio on the whole rectangle.

For an isotropic Gaussian with an optional linear field, \(\rho(z)=T\|z-\theta\|^2+\ell^\top z+c_0\), \(T\ge0\). At \(T=0\), the affine minimum on the real convex hull of the grid is attained at a grid corner, so \(h<0\) there is empty. At \(T>0\), complete the square and call its center \(\theta'=\theta-\ell/(2T)\). Let \(c\) be the coordinate projection of \(\theta'\) onto the real convex hull of the progression rectangle. The relevant real box is trimmed to its extreme legal coordinates. For every \(x\) in that box the projection inequality gives
\[
 \|x-\theta'\|^2-\|c-\theta'\|^2\ge\|x-c\|^2 .
\]
Clamped exterior coordinates of \(c\) are already grid coordinates. In each unclamped coordinate a nearest grid site costs at most \(s_i^2/4\) in squared distance, where \(s_i\) is that coordinate's stride. Hence the minimum squared distance on the grid exceeds \(\|c-\theta'\|^2\) by at most \((s_1^2+s_2^2)/4\), uniformly even for far exterior centers. Every real point with \(h(x)<0\) has \(|x_1-c_1|<\sqrt{s_1^2+s_2^2}/2\). When \(s_1\ge s_2\), this interval meets at most two first-coordinate progression indices.

In particular restrict the test to \(x=(p,N/p)\) inside that real box with \(p\) on its first progression. Even when \(N/p\) is nonintegral, the entire excluded subset from one missed decoder and (1) projects onto at most
\[
 3+\left\lfloor\frac{2}{s_1}
 \sqrt{\frac{1+8\min\{\log(nA),\,2\log(9A)\}}{T_1}}\right\rfloor
\]
first-coordinate indices. This is \(O(1)\) on the arithmetic grid at \(T_1=128L\), including the odd-residue first strides with second stride one. For several misses on the same grid, summing the per-call bounds controls the union excluded by this particular tangent rule. Additional support cutoffs, other uses of the measured moments and genuine positive decoder exits have their own consequences. The bound concerns the extent of this one exclusion certificate.
