# Sharp Witt sections and Kloosterman alias contraction

Fourier completion of the exact Witt section gives a short evaluator for an addressed term. Summing its two high frequency digits analytically recovers the inverse-carry Fourier average. The principal frequency band still has a large absolute mass, so a certificate that sums the absolute values of the omitted terms has numerical-size cost. The exact carry aggregate at \(L_N[1/4,O(1)]\) remains to be evaluated. [Witt digit sections](witt-digit-sections-and-inverse-carry-counts.md)

## The sharp-section transform

Let \(N>1\) be odd, \(n=\lceil\log_2(N+1)\rceil\), \(B=2^n\), and \(M=B^2\). Write \(e_m(z)=\exp(2\pi i z/m)\). On the residue ring modulo \(M\), let the supported weights be \(w_0(x)=1\) and \(w_1(x)=x\) for the representatives \(0\le x<B\), both zero elsewhere. Use unnormalized transforms
\[
 F_j(a)=\sum_{0\le x<B}w_j(x)e_M(-ax),\qquad
 K_N(a,b)=\sum_{x\ {\rm odd}\bmod M}e_M(ax+bNx^{-1}).
\]
The exact section identity and Fourier inversion give
\[
             \sigma(N)=M^{-2}\sum_{a,b\bmod M}F_1(a)F_0(b)K_N(a,b).
             \tag{1}
\]
Here \(x\) and its inverse partner are odd, and in the supported square their product is below \(M\), making the congruence exact.

For \(R=e_M(-a)\ne1\), the two transforms are \((1-R^B)/(1-R)\) and \((R-BR^B+(B-1)R^{B+1})/(1-R)^2\), respectively for \(j=0,1\). At \(R=1\) they are \(B\) and \(B(B-1)/2\). Their nonzero denominators are separated from zero by the root-of-unity grid, so evaluation to \(k\) bits of absolute accuracy takes \(\operatorname{poly}(n,k)\) bit work. The [existing dyadic complete evaluator](matching-two-computable-modular-hyperbola-readings.md#two-affordable-arrays) removes the common power of two from the coefficients and lifts at most four stationary roots, or at most eight in the odd-exponent modulus case. It gives the same polynomial-bit bound for an individual \(K_N(a,b)\). Equation (1) charges the additional aggregate of these addressed terms.

## Exact contraction of the high frequency digits

The stationary-phase identity before any removal of a common power of two is
\[
 K_N(a,b)=B
 \sum_{\substack{u\ {\rm odd}\bmod B\\a u^2\equiv bN\ ({\rm mod}\ B)}}
 e_M(au+b z_u),\qquad
 z_u=N u^{-1}\bmod M.
 \tag{2}
\]
Use the least representatives of \(u,z_u\). Splitting \(x=u+B t\), the identity \((u+Bt)^{-1}\equiv u^{-1}-Bt u^{-2}\pmod M\) makes the \(t\bmod B\) sum equal to \(B\) exactly on the stationary congruence.

Write \(a=a_0+B\alpha,\ b=b_0+B\beta\), with all four digits in \([0,B)\). In (2) the stationary congruence depends only on \(a_0,b_0\). For a given stationary address \(u\), orthogonality in the two high digits gives, with \(v_u=z_u\bmod B\),
\[
\begin{aligned}
\sum_{\alpha\bmod B}F_1(a_0+B\alpha)e_B(\alpha u)
   &=B u e_M(-a_0u),\\
\sum_{\beta\bmod B}F_0(b_0+B\beta)e_B(\beta z_u)
   &=B e_M(-b_0v_u).
\end{aligned}
\]
The section has only one representative per residue modulo \(B\), which gives both evaluations without any numerical Fourier sum. The remaining phase is \(e_M(b_0(z_u-v_u))\). Since \(u\) is a unit, for each \(u,b_0\) there is exactly one \(a_0\) meeting the stationary congruence. The three factors of \(B\) and the \(M^{-2}\) in (1) now give
\[
 \sigma(N)=\frac1B\sum_{u\ {\rm odd},\,0\le u<B}u
    \sum_{b_0\bmod B}e_B\bigl(b_0 C_N(u)\bigr),\qquad
 C_N(u)=\lfloor z_u/B\rfloor.
 \tag{3}
\]
Thus the exact high-digit cancellation leaves the inverse-carry Fourier average. Summing \(b_0\) first tests \(C_N(u)=0\), which returns the section-count identity. No evaluation of the remaining aggregate is provided by the short stationary-root list at an individual frequency pair.

## Absolute mass in the principal band

Assume \(n\ge3\). For primitive pairs with one coefficient even and one odd, (2) has no stationary roots. For odd \(a,b\), it has roots precisely when \(abN\equiv1\pmod8\). In that case choose \(A\) with \(A^2\equiv abN\pmod M\). An odd residue congruent to one modulo eight has a square root at every higher binary precision: a root modulo \(2^\ell\), \(\ell\ge3\), can be changed by \(2^{\ell-1}\) to flip the next bit of its square. Substituting \(x=(A/a)y\) reduces the complete sum to equal coefficients \(A,A\). The four stationary \(y\)'s modulo \(B\) are \(1,-1,1+B/2,-1+B/2\). These follow from \((y-1)(y+1)\equiv0\pmod B\), with one of the two factors having valuation one. For \(t=B/2\) we have \(t^2=M/4\) and \(t^3\equiv0\pmod M\), so \(y+y^{-1}\) at the four addresses is \(2,-2,2+M/4,-2-M/4\) modulo \(M\). This gives
\[
             K_N(a,b)=2B\,\Re\!\left[(1+i^A)e_M(2A)\right].
             \tag{4}
\]
The formula comes from (2) and therefore is independent of the chosen square root.

Consider \(1\le a,b\le B/16\) with \(a,b\) odd and \(abN\equiv1\pmod8\). For sufficiently large \(B\) there are \(\Omega(B^2)\) such pairs. The angles in the two section transforms lie in an arc of length at most \(\pi/8\), so \(|F_1(a)|\gg B^2\) and \(|F_0(b)|\gg B\). Among these pairs, \(|K_N(a,b)|<B^{1/2}\) implies that the chosen \(A\bmod M\) belongs to a set of \(O(B^{3/2})\) residues. Indeed, at either odd residue class modulo four the factor \(1+i^A\) has modulus \(\sqrt2\) and constant argument. The cosine in (4) must be within \(O(B^{-1/2})\) of a zero in angle, and its angle traverses two periods as \(A\) ranges modulo \(M\).

For any such \(A\), the product \(ab\) is the one representative of \(N^{-1}A^2\bmod M\), since \(0<ab<M\). The number of ordered positive pairs with that product is at most its divisor count, \(O(B^{1/4})\). For this last bound use \(\tau(j)\ll_\epsilon j^\epsilon\) with \(\epsilon=1/8\), which follows by bounding each prime-power factor \(e+1\) by \(p^{\epsilon e}\) for large primes and absorbing the finitely many small primes into the constant. Consequently only \(O(B^{7/4})\) of the principal-band pairs have \(|K_N(a,b)|<B^{1/2}\). For the remaining \(\Omega(B^2)\) pairs the absolute value of the normalized summand of (1) is \(\gg B^{-1/2}\).

In particular, retaining only \(L_N[1/4,O(1)]\) individual terms cannot certify error at most \(1/2\) by bounding the sum of the absolute values of the omitted terms. The same argument applies to nonnegative windows on the same section whose two masses are \(\gg B^2\) and \(\gg B\). The [existing smooth plateau completion](matching-two-computable-modular-hyperbola-readings.md#two-affordable-arrays) prices a band in terms of the modulus-to-width ratio. At width \(B\) and modulus \(B^2\) that ratio is \(B\), and smoothing on this support still leaves the band just estimated. The absolute-mass calculation leaves signed cancellation, exact aggregation such as (3), and other encodings open.
