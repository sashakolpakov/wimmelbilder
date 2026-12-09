# Variance of sketched Fejér powers from spatial samples

A sketch can preserve the filtered signal without improving its ratio to the sampling covariance. For the usual Fejér bin and terminal cosine, unbiased rank-reducing sketches of the two powers have a lower bound on relative root-mean-square error even when the branches share a sketch and a record bank. The calculation concerns the ordinary unbiased quadratic sample estimator and the specified sketch classes. It does not give a lower bound for other estimators or an acquisition of the terminal sign. [Prescribed-bin compression proposal](compression-at-the-prescribed-fourier-bin.md)

## Exact variance and a dimension bound

Let \(X\) be uniform modulo \(M\), let \(\sigma\in\{-1,1\}\) have conditional mean \(f(X)\), and put \(Z=\sigma e_X\), with \(e_X\) the coordinate vector. Thus
\[
 \mu=\mathbb E Z=f/M,\qquad C=\operatorname{Cov}(Z)=I/M-\mu\mu^{\mathsf T}.
\]
For any fixed real symmetric matrix \(D\), from \(m\ge2\) independent records form
\[
 \widehat E_D=\binom m2^{-1}\sum_{i<j} Z_i^{\mathsf T} D Z_j,
 \qquad E_D=\mathbb E\widehat E_D=\mu^{\mathsf T}D\mu .
\]
Write \(Z_i=\mu+\xi_i\). After subtracting \(E_D\), the terms are
\[
 \frac2m\sum_i\mu^{\mathsf T} D\xi_i
 \quad\text{and}\quad
 \binom m2^{-1}\sum_{i<j}\xi_i^{\mathsf T}D\xi_j .
\]
They are orthogonal in mean square because the centered records are independent. Two distinct unordered pairs are orthogonal even when they share one record, by conditioning on that record. A single pair term has mean square \(\operatorname{tr}(DCDC)\). Consequently
\[
 \operatorname{Var}(\widehat E_D)
 =\frac{4\mu^{\mathsf T}DCD\mu}{m}
  +\frac{2\|C^{1/2}DC^{1/2}\|_F^2}{m(m-1)}.                   \tag{1}
\]
This holds for indefinite contrast matrices as well as powers.

For a real map \(A\) with \(d\) rows, set \(x=A\mu\), \(Y=AZ\), and \(\Sigma=AA^{\mathsf T}/M-xx^{\mathsf T}\). With \(D=A^{\mathsf T}A\), (1) is
\[
 \operatorname{Var}(\widehat E_D)=4x^{\mathsf T}\Sigma x/m
           +2\operatorname{tr}(\Sigma^2)/(m(m-1)).
\]
If \(\|x\|>0\), put \(\rho=\|Af\|^2/(M\|A\|_F^2)\). Then \(\operatorname{tr}\Sigma=(\rho^{-1}-1)\|x\|^2\). Cauchy–Schwarz on the at most \(d\) eigenvalues gives relative variance at least
\[
 \frac{2(\rho^{-1}-1)^2}{d\,m(m-1)}.                           \tag{2}
\]
The count \(d\) is for real output coordinates. Complex coordinates can be replaced with their real and imaginary parts.

## Frobenius mass at a prescribed bin

Use the unitary Fourier transform on length \(M\). For a public bin \(h\) and width \(W\le M\), define the filter in frequency coordinates by multiplication with \(D_W(k/M-h/W)\), where \(D_W(u)=W^{-1}\sum_{i=0}^{W-1} e^{2\pi iiu}\). Write \(w(k)=|D_W(k/M-h/W)|^2\) and \(w_R(k)=(w(k)+w(-k))/2\). On real input the realified filter Gram matrix is the real symmetric circulant with eigenvalues \(w_R(k)\). Its Frobenius **map** mass is the trace of that Gram matrix, namely
\[
 \Phi=\sum_k w_R(k)=M/W.
\]
The normalization follows by summing over the full \(M\)-grid. The sequence \(w_R\) in that grid has Fourier support in \([-(W-1),W-1]\) modulo \(M\).

On the single-prime feature \(f(X)=(X/p)\) with \(p\mid M\), the power is flat at the \(p-1\) nonzero harmonics of period \(p\). For \(0<h<W<p\), the filter likelihood at harmonic zero vanishes. Summing the likelihood over the \(p\)-grid gives \(p/W\). Since \(\|f\|^2=M(1-1/p)\), the filter signal energy is exactly \(M/W\). The denominator at mean scale is therefore \(S=1/(MW)\), which is public on this model. The favorable balanced padded channel also has signal energy \(\asymp M/W\), using its upper prior atom bound and its lower atom at harmonic one. Here \(W\asymp P\), \(\varphi(P)\asymp P\), and the channel has total feature energy \(\asymp M\). [Balanced padded bin-one law](balanced-one-bin-readings-for-all-semiprime-ratios.md)

Consequently a sketch preserving both the Frobenius map norm and the norm of the filtered signal up to fixed multiplicative factors has \(\rho\asymp 1/M\). The standard power estimate then needs \(m=\Omega(M/\sqrt d)\) for bounded relative root-mean-square error. This statement conditions on any fixed sketch with the asserted preservation. It does not rely on how that sketch was generated.

## A shared sketch at a nonzero cosine lag

At a public lag \(c\), write \(t(k)=\cos(2\pi c k/M)\). The two unsketched branch Gram matrices \(G_+^0,G_-^0\) have eigenvalues \(w_R(k)(1\pm t(k))/2\). At a nonzero lag with circular distance of \(c\) from zero at least \(W\), orthogonality gives \(\sum_k w_R(k)t(k)=0\). The two branch traces are therefore \(\Phi/2\). This lag condition holds on the small odd-prime grids of the bin-one experiment at each nonzero numerator, once \(M/B-1>W\). Here \(B\) is the auxiliary grid modulus and \(c\) is the nearest integer to \(Mv/B\).

Let any two sketched maps of dimension at most \(d\) use the same record bank. They may use correlated or identical random seeds. Condition on their choice, independent of the records used for estimation. Write \(G_+,G_-\) for the sketched Gram matrices and
\[
 S=E_{G_+}+E_{G_-},\qquad b=(E_{G_+}-E_{G_-})/S,\qquad
 D=(1-b)G_+-(1+b)G_-.
\]
The empirical centered ratio numerator is exactly \(\widehat E_D\). Its population value is zero, so \(\operatorname{tr}(CD)=\operatorname{tr}(D)/M\). If both branch Frobenius map masses are within relative error \(\delta\) of \(\Phi/2\), then
\[
 |\operatorname{tr}D|\ge \Phi\bigl(|b|(1-\delta)-\delta\bigr).
\]
In particular when \(\delta\le |b|/4\), the trace has magnitude at least \(|b|\Phi/2\). The rank of \(C^{1/2}DC^{1/2}\) is at most \(2d\). If the branch signal energies are preserved within fixed factors, so \(S\asymp1/(MW)\), applying (1) and Cauchy–Schwarz to the trace proves
\[
 \frac{\operatorname{Var}(\widehat E_D)}{S^2}
 \ \gg\ \frac{b^2 M^2}{d\,m(m-1)}.                            \tag{3}
\]
This calculation includes the same-sample covariance exactly. The lower bound in (3) concerns the numerator normalized by the true denominator. The empirical ratio divides by the random empirical denominator. A variance bound for the numerator alone does not imply an unconditional high-probability lower bound for that nonlinear ratio.

## A trace-free bound for operator-unbiased sketches

One can bypass the need for a nonzero \(b\) and also allow replacing the denominator by its known value when available. Take \(b\) to be fixed independently of the sketch. The full contrast \(H_b=(1-b)G_+^0-(1+b)G_-^0\) has eigenvalues \(w_R(k)(t(k)-b)\). This includes the numerator alone at \(b=0\). Suppose also that the circular distance of \(2c\) from zero is at least \(W\), as on the same small odd-prime grids for nonzero numerators. Then
\[
 \sum_k w_R(k)t(k)=0,\qquad \sum_k w_R(k)t(k)^2=\Phi/2.
\]
For \(|b|\le1\), use \(|t-b|\ge(t-b)^2/2\). The nuclear norm obeys
\[
 \|H_b\|_*\ge \tfrac12 \sum_k w_R(k)(t(k)-b)^2
              =\tfrac12\Phi(1/2+b^2)\ge\Phi/4,
 \qquad \|H_b\|_{\rm op}\le2.                                \tag{4}
\]
Let \(P\) be the orthogonal projection onto \(\mu^\perp\). Removing the one direction changes the nuclear norm by at most a constant: \(H_b-PH_bP\) is a sum of two rank-one terms with operator norms at most \(\|H_b\|_{\rm op}\) each. Since \(C\) equals \(I/M\) on this subspace, projection of the covariance-weighted matrix gives
\[
 \|C^{1/2}H_bC^{1/2}\|_*\ge M^{-1}\|PH_bP\|_*\gg 1/W
\]
whenever \(M/W\) grows. This uses contraction of the nuclear norm by orthogonal projections.

Now take any random symmetric matrix \(D\) independent of the estimation records, with rank at most \(r\) and \(\mathbb E D=H_b\) as an operator. For example the two usual random sign sketches after the branch filters satisfy this property, since their expected Gram operators are identity. They need not use independent seeds from each other. Convexity of the nuclear norm and the inequality \(\|K\|_*\le\sqrt r\|K\|_F\) give
\[
 \mathbb E\|C^{1/2}DC^{1/2}\|_F^2
 \ge \frac{\|C^{1/2}H_bC^{1/2}\|_*^2}{r}\gg\frac1{rW^2}.
\]
Apply (1) conditionally on the sketch. Any conditional bias relative to the unsketched energy only adds to the mean-square error. The resulting relative RMS at the denominator scale \(S\asymp1/(MW)\) needs \(m=\Omega(M/\sqrt r)\). This bound holds for the trace-zero numerator alone, so even an exact public denominator does not remove the cost for this class of sketches. It uses operator unbiasedness, a stronger hypothesis than preserving the signal norm on the particular feature of interest.

The signed spatial sampler with a positive and a negative arm has a comparable covariance. With equally likely arms of weights \(+2,-2\), the positive-arm location density is \((1+f_0(X))/M\) and the negative-arm one is uniform. Multiplying the weights by a deterministic binary mask preserves their squares and masks the mean feature. Here \(\mathbb E ZZ^{\mathsf T}=4\operatorname{diag}(1+f_0/2)/M\), so \(I/M\preceq C\preceq6I/M\) since \(\|\mu\|^2\le1/M\). The nuclear-norm lower bound extends directly to this covariance by applying \(C^{-1/2}\) on both sides, whose squared operator norm is at most \(M\). A trace argument for a fixed sketch in this access model must use its own covariance rather than the exact identity \(\operatorname{tr}(CD)=\operatorname{tr}(D)/M\).

## Limits of two cancellation attempts

Subtracting a scalar raw-coordinate identity \(\lambda I\) as a control changes the degenerate term in (1) to \(\|C^{1/2}DC^{1/2}-\lambda C\|_F^2\). Even an optimal scalar can remove at most an \(r/(M-1)\) fraction of the squared original norm when \(D\) has rank at most \(r\), in the uniform-location sign model. To see this, put \(B=C^{1/2}DC^{1/2}\). Then \(|\langle B,C\rangle_F|\le\sqrt r\|B\|_F\|C\|_{\rm op}\), with \(\|C\|_{\rm op}=1/M\) and \(\|C\|_F^2\ge(M-1)/M^2\). Projecting onto the direction \(C\) proves the claim. The calculation allows even a scalar chosen with knowledge of the optimal covariance correction.

A different exact averaging is available as an algebraic identity for a single-prime feature. Simultaneously dilating both records by any unit multiplies \(f\) by one common sign, so averaging the full circulant numerator over unit dilations preserves \(\mu^{\mathsf T}D\mu\). It makes the eigenvalues constant on the unit orbits of the Fourier indices. Even if this average could be evaluated for free, there is a residual sample barrier for this circulant method. Let \(S_p\) be the real harmonic subspace of dimension \(p-1\) and let \(E_D\ne0\). Flat power on that subspace gives \(\operatorname{tr}(P_{S_p}D)=(p-1)E_D/\|\mu\|^2\) for any real symmetric circulant \(D\). Removing the direction \(\mu\) from \(S_p\) gives trace \((p-2)E_D/\|\mu\|^2\). On the remaining \(p-2\) dimensions, \(C=I/M\). The same rank–trace bound now gives \(\|C^{1/2}DC^{1/2}\|_F\ge\sqrt{p-2}|E_D|\), using \(M\|\mu\|^2\le1\). Relative RMS of the quadratic estimator therefore still requires \(m=\Omega(\sqrt p)\) for this hypothetical exactly averaged method.

The preservation hypotheses are essential. For example, two proportional maps on the common record bank can give an exactly known ratio by cancellation. Also, if a sign feature of full energy \(\|f\|^2=M\) is already known, the rank-one projector onto \(f\) makes the empirical power constant in the uniform sign model. Neither example obtains an informative prescribed-bin signal from the public spatial sampler. No target-cost shared-noise construction is established here.
