# Signed complements on intervals of an input-dependent even modulus

Choosing an even Fourier modulus as a function of the input can force many prescribed cusp denominators into resonance at once. The signed contribution on the remaining addresses still matters. For the affine modulus below, a fixed choice of resonant addresses and a fixed affine calibration can have additive error \(U^{1-o(1)}\) on rough composite inputs of size \(U\). This includes the complete heat value at each selected address.

## The direct projection and its resonant addresses

Write \(e(x)=\exp(2\pi i x)\), \(A(\tau)=\sum_{k\ge1}\sigma_1(k)e(k\tau)\), and let \(U<n\le2U\) with \(n\) integral. Use \(m=\lceil\log_2(2U)\rceil\). Work on a real interval of inputs in this band with
\[
        q(n)=2(n+C),\qquad M\mid C,\qquad q(n)\asymp Um ,
\]
where \(C>0\) and \(M\) are fixed positive integers. Take a common real height \(8m\le V\le16m\). The direct reading on the odd numerators of this even modulus is
\[
 D(n)=\frac{2e^{2\pi Vn/q}}q
      \sum_{\substack{0\le a<q\\a\ \mathrm{odd}}}e(-na/q)A((a+iV)/q)
     =\sum_{k\ge0}(-1)^k\sigma_1(n+kq/2)e^{-\pi V k}.             \tag{1}
\]
Here \(q=q(n)\). A geometric sum over the \(q/2\) odd addresses gives the equality since \(0<n<q/2\). In particular \(D(n)=\sigma_1(n)+o(1)\) uniformly, by \(\sigma_1(k)\le k^2\). All odd addresses are used in (1), including nonunits at a composite modulus. [Dyadic predecessor and its normalization](a-single-kloosterman-heat-coefficient-for-the-divisor-sum.md)

Consider inputs with \((n,M)=1\). Use any fixed set of odd denominators \(1<c\le C_0\sqrt U\) dividing \(M\), with \(C_0\) constant. For a reduced numerator \(h\bmod c\), write \(y=[(q/2)h]_c\) for the least residue. As \(q/2=n+C\), the index \(y\) runs over the units of \(c\), and \(e(-nh/c)=e(-y/c)\). An odd address near the cusp has offset
\[
       s=a-qh/c=2k+1-2y/c,\qquad k\in\mathbb Z.
\]
Prescribe any coefficient \(\gamma_{c,y,k}\) of modulus at most one at each such index, taking it to be zero when \(|s|>C_1m\), for a fixed \(C_1\). **Freeze the full array throughout the interval of inputs**, including the support and every boundary convention. Its normalized signed contribution \(P(n)\) sums the summands of (1) with these coefficients, counting each specified occurrence. This covers hard intervals in \(s\), including a proper subset of the reduced numerators, and the construction whose prescribed rows all use the same positive interval. An address is read modulo \(q\); its value in (1) is independent of the odd representative. [Aligned hard rows](rough-denominators-and-aligned-composite-cusp-rows.md) · [Joint evaluation of selected high rows](joint-hard-cusp-sums-over-divisors-of-a-resonant-integer.md)

## Variation as the input changes

The elementary term at a site has an exact expression as a function of \(n\), with \(s,y,c\) fixed,
\[
 F_{c,y,k}(n)=\frac{e(-y/c)}{12}
 \exp\!\left(2\pi (V-is)n/q(n)\right)
 \left(\frac{1}{q(n)}-\frac{6i}{\pi(s+iV)}
                    -\frac{q(n)}{c^2(s+iV)^2}\right).             \tag{2}
\]
This follows by the modular transformation at \(h/c\). On a disk of radius \(U/10\) around any real point of the input interval, extend \(q(z)=2(z+C)\) affinely. Then \(|q(z)|\asymp Um,\ |z/q(z)|=O(1/m)\). Uniformly on that disk (2) has modulus
\[
  O_{C_1}\!\left((Um)^{-1}+m^{-1}+\frac{U}{m c^2}\right).
\]
There are \(O_{C_1}(mc)\) possible \((y,k)\) for each \(c\). Summing even over all integers \(c\le C_0\sqrt U\) gives a disk bound \(O_{C_0,C_1}(Um)\). Cauchy's estimate for the frozen sum \(F=\sum\gamma_{c,y,k}F_{c,y,k}\) now gives
\[
                       \sup |F''|\ll_{C_0,C_1}m/U .             \tag{3}
\]
Any affine calibration in \(n\), with coefficients fixed on this interval, has zero second difference.

The transformed positive Fourier modes can still contain the inverse of \(h\bmod c\), which depends on \(n\). Their *whole size* suffices here. At a real site the transformed height is
\[
 Y=\frac{qV}{c^2(s^2+V^2)}\gg_{C_1}U/c^2\gg_{C_0,C_1}1.
\]
After native normalization the sum of the absolute values of these modes is at most \(O_{C_0,C_1}(U/(m c^2))\exp(-\kappa U/c^2)\). Use the modular prefactor \(q^2/[c^2(s+iV)^2]\), the bound \(\sigma_1(l)\le l^2\), and bounded \(e^{2\pi V n/q}\). Summing over the \(O(mc)\) sites of one denominator costs \(O(\sqrt U)\), since \((U/c)e^{-\kappa U/c^2}\ll\sqrt U\). Only divisors of \(M\) occur, and \(M\le C=O(Um)\). The elementary divisor bound \(\tau(M)=U^{o(1)}\) yields
\[
                    |P(n)-F(n)|\le U^{1/2+o(1)}.              \tag{4}
\]
This use of (4) permits arbitrary frozen site weights even at moderate transformed height. [Exact cusp terms](hard-moderate-cusp-rows-and-their-resonant-prime-denominators.md)

## Arithmetic size of the signed discrepancy

Let \(B=\exp(\sqrt{\log U})\) and suppose every prime divisor of \(M\) is at most \(B\). Suppose the input interval contains an interval of possible starts of length \(\asymp U^\alpha\), for a fixed \(\alpha>0\), together with those starts shifted by \(30\) and \(60\). The rough-composite stencil gives \(U^{\alpha-o(1)}\) disjoint triples with
\[
   \sigma_1(n)-2\sigma_1(n+30)+\sigma_1(n+60)\ge U/(8B).
\]
Each member is an odd composite with no prime divisor at most \(B\) and with a prime of exponent one. All members are thus coprime to \(M\) and eligible for the same formulas. [Large second differences on rough composites](large-second-differences-of-divisor-sums-on-rough-composites.md)

Fix any complex affine calibration \(a_0+a_1n\) on the input interval. On each triple (3) bounds the second difference of \(F\) by \(O(30^2m/U)\); (4) contributes \(O(U^{1/2+o(1)})=o(U/B)\). Equation (1) transfers the arithmetic difference to \(D\) with \(o(1)\) error. Since the sum of absolute coefficients of a second difference is four, for each triple there is a member \(n'\), possibly depending on the calibration, with
\[
          |D(n')-P(n')-(a_0+a_1n')|\ \ge\ U/(40B)               \tag{5}
\]
for all sufficiently large \(U\). In particular the discrepancy exceeds \(\exp(O((\log U)^{1/4}(\log\log U)^{3/4}))\). The proof establishes existence and the stated count; it does not need to locate a triple. The construction of the triples supplies unbalanced composite examples. No assertion about a population of balanced semiprimes follows from (5).

For example a fixed smooth \(M\asymp Um\) permits \(C=M\) and hence \(|n-q(n)/2|=M\) with its entire factorization already known. If a fixed smooth base is multiplied by the least power of three reaching \(128nm\), its multiplier changes only \(O(1)\) times on \(U<n\le2U\); a longest resulting interval has length \(\asymp U\). In an alternative choice \(C=M\lfloor nm/M\rfloor\) with \(M=U^{1/2+o(1)}\), a full constant-\(C\) interval in the band has length \(M/m=U^{1/2+o(1)}\). Application in either case requires that the remaining site data are frozen too. The size of the chosen row set and its sign on some inputs can be substantial. Establishing a readout through other input-dependent weights, a nonlinear combination of readings, or a separate evaluation of omitted addresses is a further question.

## Completing one period at a fixed denominator

For unit weights on an entire two-unit offset period \(s=2k+1-2y/c\), the elementary sum is \(\sum_y^* e(-y/c)G_c(s)\), where \(G_c(s)\) denotes (2) with the explicit factor \(e(-y/c)\) removed. The constant-amplitude part obtained by freezing \(G_c\) at \(2k+1\) is exactly \(\mu(c)G_c(2k+1)\), by the Ramanujan sum. The remaining elementary part is bounded by \(O(\varphi(c) A_c/m)\), where \(A_c=(1+U/c^2)/m\), since \(|G'_c(s)|\ll A_c/m\) on this range. This is a per-period error and need not be small at the scale of (1). For families specified by prime-exponent choices and permitted scores on a factored divisor, the joint algorithm can sum the complementary shared finite panels with unit weights. Its numerator substitution works at this even modulus because \((q/2,c)=(n,c)=1\). It uses the actual offset range to bound the transformed height and allocates precision across the panel and translate calls. This retains the variation of \(G_c\) across the numerators. [Moment calculation and translated-panel guards](joint-hard-cusp-sums-with-small-multipliers-of-resonant-divisors.md#full-values-ownership-and-the-range-of-multipliers)
