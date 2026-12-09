# Rough composite inputs for the two-resonance even modulus

The two-CRT construction gives large, explicitly computable partial cusp readings on its coprime inputs. For every sufficiently large band \(U<n\le2U\), a frozen signed combination of its two resonance families, even with an affine calibration, differs from the full normalized reading by at least \(U/(40B)\) on \(U^{1-o(1)}\) distinct inputs, where \(B=\exp(\sqrt{\log U})\). These inputs are composites with no prime factor at most \(B\) and with a prime factor of exponent one. The proof uses the existing three-valuation Bonferroni stencil at a larger stride and controls the wraps of the actual CRT modulus.

## Fixed data and the stride

Use exactly the band parameters and construction of the two-resonance source. Thus \(X=\sqrt U,\ m=\lceil\log_2(2U)\rceil,\ V=9m\). The fixed smooth, coprime integers \(M_1,M_2\asymp X\sqrt m\) have prime divisors \(O(m)\). Put \(W=M_1M_2\asymp Um\), choose \(\alpha\equiv1\bmod M_1,\ \alpha\equiv-1\bmod M_2\), and use \(Q(n)=KW+[\alpha n]_W,\ q(n)=2Q(n)\asymp Um\) with the fixed \(K\) of that source. Brackets denote a least nonnegative residue. On coprime inputs, \(n\equiv j_i Q(n)\bmod M_i\) with \(j_1=1,\ j_2=-1\). The full odd-address projection \(D(n)\) equals \(\sigma_1(n)+o(1)\) uniformly on the band. [Two simultaneous resonances](two-simultaneous-resonances-at-a-free-even-modulus.md#the-common-even-modulus)

Allow any odd \(1<c\le C_0X\) dividing either \(M_i\). For a reduced numerator \(h\bmod c\) put \(y=[Q(n)h]_c\), which runs through the units on the coprime inputs. Index the odd addresses at this numerator by \(s=a-q(n)h/c=2k+1-2y/c,\ |s|\le C_1m\), with fixed \(C_0,C_1\). Write \(P(n)\) for the normalized sum of their full modular values with complex weights of modulus at most one, allowing zero weight at any index. Freeze the weights in \((c,y,k)\). They include the two original unit-weight windows.

Take either \(S=30M_2\), giving \(\varepsilon=1\), or \(S=30M_1\), giving \(\varepsilon=-1\). More generally \(S\) can be any positive multiple of the chosen stride with \(S\le U^{1-\delta}\) for fixed \(\delta>0\). The elementary CRT identity is
\[
                        \alpha S\equiv\varepsilon S\pmod W .
\]
For such a fixed stride the weights may even be frozen separately on each residue modulo \(S\). Allow a calibration \(L(n)=a_0+a_1 n+a_2 q(n)\), with complex coefficients fixed on each such residue. A single choice of stride and one set of these prescriptions are considered at a time. The canonical two choices have \(S^2=O(Um)\).

## Arithmetic stencils surviving the CRT wrap

Use the three-valuation construction from the large second differences of divisor sums. Its **arithmetic** assertion gives \(U^{1-o(1)}\) disjoint triples \(n,n+S,n+2S\) in the band, each with the stated roughness and exponent-one valuations, and
\[
           \Delta_S^2\sigma_1(n)=
           \sigma_1(n)-2\sigma_1(n+S)+\sigma_1(n+2S)\ge U/(8B).
 \tag{1}
\]
Here its printed restriction \(S/30\le U^{1/3}\) can be relaxed to the stride range above for this assertion. To verify this transfer, take an interval of starts of length \(\asymp U\) leaving room for \(2S=o(U)\). As in that proof, prescribe exact first valuations at primes \(p\in(2B,4B)\) and \(r_1,r_2\in(2B^3,4B^3)\) at the respective positions. They can be chosen distinct and coprime to \(S\) because \(S=U^{O(1)}\). The resulting CRT period is \(2p^2r_1^2r_2^2=\exp(O(\sqrt{\log U}))\), independent of the size of \(S\). The odd Bonferroni cutoff through the remaining primes up to \(B^3\) encounters at most three forbidden classes per prime, and only one at primes dividing \(S\), including three and five. Its endpoint error is still \(U^{o(1)}\), leaving \(U^{1-o(1)}\) starts. Distinct stencil positions occupy distinct residues modulo \(p\), proving disjointness as before. The middle integer has no prime factor at most \(B^3\), while \(n/p\) is a proper divisor of the first. The original product-formula estimate gives (1) without a smaller bound on \(S\). [Three valuations, finite sieve, and size of the difference](large-second-differences-of-divisor-sums-on-rough-composites.md)

The roughness implies that every position is coprime to \(W\). For a start with \(r=[\alpha n]_W\), the three representatives equal \(r,r+\varepsilon S,r+2\varepsilon S\) unless \(r\) is within the relevant one-sided boundary interval of length \(2S\). For large \(U\), \(2S<W\). Since \(\alpha\) is a unit modulo \(W\), the whole starting band has at most
\[
            (2S+2)(1+U/W)=O(S+1)
\]
starts at that boundary, independently of the sieve. Removing them leaves \(U^{1-o(1)}\) disjoint triples. On each survivor, \(q(n+iS)=q(n)+2\varepsilon iS\) for \(i=0,1,2\). Thus \(\Delta_S^2 L(n)=0\), and all three positions use the same weight array.

## Analytic second difference for both residue signs

On one surviving triple use the affine interpolant \(q_*(z)=q(n)+2\varepsilon(z-n)\), which agrees with the actual modulus at the three stencil positions. With \(e(v)=\exp(2\pi i v)\), the normalized elementary term at a frozen index of family \(i\) extends as
\[
  \frac{e(-j_i y/c)}{12}
  \exp\!\left(\frac{2\pi(V-i s)z}{q_*(z)}\right)
  \left(\frac1{q_*(z)}-\frac{6i}{\pi(s+iV)}
                   -\frac{q_*(z)}{c^2(s+iV)^2}\right).
 \tag{2}
\]
The numerator character \(e(-j_i y/c)\) is constant on the triple for either sign, despite the possible changes of the inverse numerator \(h\). For disks of radius \(U/10\) about real points of \([n,n+2S]\), \(|q_*(z)|\asymp Um\) and \(|z/q_*(z)|=O(1/m)\). Thus (2) is analytic there, with disk bound \(O((Um)^{-1}+m^{-1}+U/(mc^2))\). Even summed over all \(c\le C_0X\), with \(O(mc)\) indices per denominator, the bound is \(O(Um)\). The sum \(F\) with the triple's fixed weights satisfies \(\sup|F''|\ll m/U\) by Cauchy's estimate. Integrating twice gives \(|\Delta_S^2 F(n)|\ll S^2m/U\). [Elementary disk estimate for a single resonance](signed-complements-on-plateaus-of-an-input-dependent-even-modulus.md#variation-as-the-input-changes)

At the actual sites the transformed height is \(\gg_{C_1}U/c^2\gg_{C_0,C_1}1\). The total nonconstant remainder per denominator, after normalization, is \(O((U/c)\exp(-\kappa U/c^2))=O(X)\) with \(\kappa>0\) depending only on the fixed constants. This follows by summing the bound \(O(U/(mc^2))\sum_{\ell\ge1}\ell^2e^{-2\pi\ell Y}\) over at most \(O(mc)\) sites at height \(Y\). Both families together involve at most \(\tau(M_1)+\tau(M_2)=U^{o(1)}\) denominators. Consequently
\[
                    |\Delta_S^2 P(n)|\ll S^2m/U+U^{1/2+o(1)}.      \tag{3}
\]
For the two literal hard windows of the construction one can sharpen (3). They have \(O(X\sqrt m/\log m)\) sites in total, \(|s|\le1\), and \(c\asymp X/\sqrt m\), so (2) is \(O(1)\) per site on the disks. The transformed height exceeds \(100m\), giving aggregate remainder \(o(1)\). At either canonical stride their elementary second difference is therefore \(O(m^{3/2}/(X\log m))\) and their full second difference is \(o(1)\). [Site count and full-tail precision](two-simultaneous-resonances-at-a-free-even-modulus.md#two-disjoint-sums-with-the-same-sign)

For every allowed stride, (3) is \(o(U/B)\). Applying (1) to \(D(n)-P(n)-L(n)\) and using the absolute coefficient sum four gives at least one member of every surviving triple on which
\[
                       |D(n)-P(n)-L(n)|\ge U/(40B).
\]
This bound concerns a prescribed signed partial reading and calibration on rough composites. The proof counts the inputs. Locating them and obtaining the missing signed mass for other choices of readout require additional work.
