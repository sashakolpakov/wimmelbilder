# Moderate dyadic cusps of the native heat reading

Let \(q=2^m\) for an integer \(m\ge12\), let \(N\) be an integer with \(0<N\le q/(64m)\), \(8m\le V\le16m\), and \(W=8\sqrt m\). Use \(e(z)=\exp(2\pi i z)\), \(A(\tau)=\sum_{\ell\ge1}\sigma_1(\ell)e(\ell\tau)\), and \(\tau_a=(a+iV)/q\). For a dyadic integer \(4\le c\le\sqrt{q/m}\), consider the complete row
\[
 Z_c=\sum_{h\bmod c}^{*}\ \sum_{a\ {\rm odd}} e(-Na/q)\,
             \psi_c(a-qh/c)A(\tau_a),                                     \tag{1}
\]
where \(a\) runs over all odd integers and one representative is taken for each unit \(h\). The profile is common to the numerators in its row. It can be the Gaussian \(\psi_c(s)=\exp(-s^2/(2W^2))\) or any profile bounded by one and supported on \(|s|\le C m\), for a fixed constant \(C\). The latter includes hard intervals and their unions inside the stated range. Formula (1) periodizes the profile over the \(q\)-grid and counts any overlaps.

All these rows can be evaluated to total absolute error \(2^{-b}\) in \(\operatorname{poly}(m,b+1)\) bit operations, plus the cost of supplying the profiles, row selection, and coefficients. Here \(b\ge0\) is integral, and \(V\) is rational with written length charged or is the native \(2\pi m/\log 2\). For odd \(N\), even the sum of the absolute row magnitudes after native normalization is \(O_C((q/m)^{1/4})\). Exact modular Fourier modes supply the hard-profile result where a constant-term Gaussian approximation alone would leave an error. [Gaussian treatment at smaller denominators](gaussian-windows-on-the-permuted-cusps-of-the-heat-coefficient.md) · [Native coefficient and normalization](a-single-kloosterman-heat-coefficient-for-the-divisor-sum.md)

## Summing all numerators before evaluating the modes

Since \(c\mid q/2\), every numerator uses the same odd offsets \(s=a-qh/c\). Define the Ramanujan sum \(c_c(N)=\sum_{h\bmod c}^{*} e(Nh/c)\), and let \(\mathrm{Kl}_c(N,\ell)=\sum_{h\bmod c}^{*}e((Nh+\ell\bar h)/c)\). At a fixed odd \(s\), the sum over numerators in (1), without the profile, equals
\[
 e(-Ns/q)\left[
 c_c(N)B_c(s)+\frac{q^2}{c^2(s+iV)^2}
 \sum_{\ell\ge1}\sigma_1(\ell)\mathrm{Kl}_c(N,\ell)
       e\!\left(-\frac{\ell q}{c^2(s+iV)}\right)\right],                 \tag{2}
\]
where \(B_c(s)=[1-q^2/(c^2(s+iV)^2)-6iq/(\pi(s+iV))]/24\).
Indeed, for a matrix with bottom row \((c,-h)\), its top-left entry represents \(-\bar h\bmod c\). The transformed point is \(-\bar h/c-q/[c^2(s+iV)]\) modulo integers, while the original weight contributes \(e(-Nh/c)e(-Ns/q)\). The transformed \(A\) enters (2) with a plus sign. Changing \(h\) to \(-h\) gives the displayed Kloosterman sum. This uses a finite numerator sum and an absolutely convergent series at positive height. [Weight-two transformation](simultaneous-additive-twists-of-broad-product-resolvents.md#the-cusp-and-the-regularized-primitive) · [Complete numerator rows](semiprime-recovery-2026-12-01/ramanujan-rows-and-eisenstein-coefficient-extraction.md)

For the Gaussian keep \(|s|\le D W\sqrt{b+m+1}\), with \(D\) a sufficiently large absolute constant. The direct series gives \(|A(\tau_a)|=O(q^3)\). The sum of the Gaussian outside the cutoff per numerator is \(O((1+W)\exp[-D^2(b+m+1)/4])\). The sum of the numbers of numerators over these dyadic \(c\)'s is \(O(\sqrt q)\), so the omitted contribution is below \(2^{-b-3}\). Use the entire stated support for a hard profile. The transformed height at each retained site satisfies
\[
 Y_c(s)=\frac{qV}{c^2(s^2+V^2)}
       \ \ge\ \kappa\,\frac{m}{b+m+1}                                    \tag{3}
\]
with fixed \(\kappa>0\) depending on \(D,C\). Hence a common mode cutoff \(M=\lceil C'(b+m+1)^2/m\rceil\) suffices. In detail, put \(Y_*=\kappa m/(b+m+1)\), use \(\sigma_1(\ell)\le\ell^2,\ |\mathrm{Kl}_c|\le c\), and keep half the damping. At each offset the mode-tail bound is \(O(q^2c(1+Y_*^{-1})^3e^{-\pi Y_*M})\). There are \(O(m(1+m+\sqrt{m(b+m+1)}))\) retained row-offset pairs. A sufficiently large \(C'\) makes their combined error below \(2^{-b-3}\).

Sieve \(\sigma_1\) through \(M\). At odd \(N\), for \(c=2^j\), split a unit modulo \(c\) into its residue \(w\bmod 2^{\lceil j/2\rceil}\) and the remaining bits. Summing the latter leaves precisely the classes \(Nw^2\equiv\ell\bmod 2^{\lfloor j/2\rfloor}\), each with multiplicity \(2^{\lfloor j/2\rfloor}\) and an explicit unit phase. At most four roots survive at each precision before the possible final factor of two in the number of lifts. Thus \(|\mathrm{Kl}_c(N,\ell)|\le8\sqrt c\), and root lifting costs polynomial bit work per mode. For even \(N\), remove \(\gcd(c,N,\ell)\) as in the dyadic calculation, including the trivial reduced modulus. The polynomial acquisition bound persists. [Dyadic stationary phases and degenerate moduli](one-dyadic-residue-of-broad-divisor-resolvents.md#projecting-before-the-bessel-sum)

In (2) the magnitudes of prefactors are \(O(q^2)\), and the arguments of the exponentials have magnitude \(O(q(M+1)+|Ns/q|)\). Nonreal modal arguments have positive imaginary part. Computing the parameters, phases and profiles to \(b+O(m+\log(b+2))\) working fractional bits, with a sufficiently large constant in the guard, covers accumulated arithmetic error and phase reduction. The profile and any coefficients of modulus at most one must themselves be obtainable to this precision. Indicators of intervals with written rational endpoints use exact integer comparisons. Thus a hard cut incurs no Fourier-decay assumption about the profile. Height bound (3) uses the location of the support as well as its length.

## Size on odd inputs

Set \(t=2\pi V/q\) and normalize by \((2/q)e^{tN}\), which has size \(O(1/q)\). If \(N\) is odd then \(c_c(N)=0\) at every admitted \(c\). On \(|s|\le C m\) put \(D_c=q/(c^2m)\ge1\). The height is at least \(\kappa_C D_c\). Consequently the sum of \(\ell^2 e^{-2\pi \ell Y_c(s)}\) is \(O_C(e^{-\kappa'_C D_c})\). After summing over \(O_C(m)\) offsets, (2) and the square-root bound give
\[
 \frac{2e^{tN}}q |Z_c|
  \ \ll_C\ \frac{q}{mc^{3/2}}\,e^{-\kappa'_C D_c}
  =(q/m)^{1/4}\,O_C(D_c^{3/4}e^{-\kappa'_C D_c}).                       \tag{4}
\]
Across dyadic \(c\), successive \(D_c\)'s grow by a factor of four in decreasing order of \(c\). Their factors in (4) have bounded sum. For a Gaussian, first use \(|s|\le128m\). On its complement half the Gaussian exponent supplies \(e^{-64m}\); summing the direct \(O(q^3)\) bound over all numerators leaves \(o(1)\) even before normalization. Thus (4) after summation bounds any mixture of these two types of rows with target-dependent complex coefficients of modulus at most one. The bound also allows arbitrary bounded phases in the hard profiles.

For the native \(q\) fixed from the bit length of \(N\), \(q=\Theta(Nm)\). The normalized full reading equals \(\sigma_1(N)\) up to the exponentially small progression aliases given in the single-coefficient identity. Every odd composite has a proper divisor at least \(\sqrt N\), including a square, so \(\sigma_1(N)-(N+1)\ge\sqrt N\). For any selected mixture \(Z\) of the rows above,
\[
 \left|\sigma_1(N)-(N+1)-(2/q)e^{tN}Z\right|
 \ \ge\ \sqrt N-O_C(N^{1/4}).
\]
This compares contributions to the signed scalar. It allows direct evaluation of these cusp rows and leaves the complementary amplitude to be supplied. If windows are put on the original partner entries, their per-entry additive constant must be restored before using the inverse-cusp conversion. In the odd dyadic rows here its complete numerator sum is zero at each offset.
