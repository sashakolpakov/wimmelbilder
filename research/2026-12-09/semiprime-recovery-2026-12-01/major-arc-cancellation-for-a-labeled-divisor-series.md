# Summing complete numerator sets on deep arcs of a divisor series

Put \(e(x)=\exp(2\pi i x)\). Let \(N=pq\) with distinct primes \(p<q<2p\), let \(\ell=N^{1/4+o(1)}\) be an odd prime, and fix \(1\le v<\ell\). Write \(z=v/\ell\) and \(\tau=\alpha+i/N\). The real divisor mark occurs as an ordinary Fourier coefficient of an absolutely convergent series:
\[
 F(\alpha,z)=\sum_{m,d\ge1}\sin(2\pi dz)e(md\tau),\qquad
 e^{2\pi}\int_{\mathbb R/\mathbb Z}e(-N\alpha)F(\alpha,z)\,d\alpha
     =\sum_{d\mid N}\sin(2\pi dz).
\]
The factor \(e^{2\pi}\) removes the entire radial weight at index \(N\). Subtracting the two public sines for \(d=1,N\) from this **full** integral gives the unweighted sines for \(p,q\).

Fix \(0<\rho,\delta\le1/2\). We give a real estimate, within \(\rho\) with probability at least \(1-\delta\), of the contribution of the following public set \(\mathcal A\) to the displayed integral. Put
\[
 n=\lceil\log_2(2N)\rceil,\quad b=\lceil\log_2(1/\rho)\rceil,\quad
 C=\left\lfloor\sqrt{\frac{N}{1024(n+b+16)}}\right\rfloor .
\]
Use integers \(C\le c<2C\) with \(r=\{-cz\}\in[1/8,1/4]\). For each reduced \(a\bmod c\) take the arc \(\alpha=a/c+h/N\bmod1\), \(-1\le h\le1\). Use the empty set when \(C=0\). All denominator and fractional-part comparisons use integer arithmetic. Distinct centers have circular separation at least \(1/(4C^2)>2/N\); endpoints have measure zero. The arcs include every reduced numerator for a selected denominator. They are stable under \(\alpha\mapsto-\alpha\), so their total demodulated contribution is real. The expected work is \(O(\rho^{-2}\log(2/\delta))\,\mathrm{poly}(n+b)\) bit operations. The integral over the complementary arcs is a separate term.

## The local calculation

Use \(L(w;\tau)=\partial_w\log\theta_1(\pi w\mid\tau)\), with nome \(\exp(\pi i\tau)\). The logarithmic-derivative series gives \(F=(L(z;\tau)/\pi-\cot(\pi z))/4\). Choose integers \(A,B\) with \(-Aa-Bc=1\), and put \(T=c\tau-a\), \(\tau'=(A\tau+B)/T\). Differentiating the modular transformation of the odd theta gives \(L(z;\tau)=T^{-1}L(z/T;\tau')-2\pi i c z/T\). Also \(1/T=A-c\tau'\). Since \(L(w+j\tau';\tau')=L(w;\tau')-2\pi i j\) for \(j\in\mathbb Z\), substitution of \(-cz=\lfloor-cz\rfloor+r\) gives
\[
 L(z;\tau)=T^{-1}\bigl[L(Az+r\tau';\tau')+2\pi i r\bigr].
\]
The constant multipliers in the theta transformation disappear on differentiation. The two generator transformations give the stated rule for any determinant-one matrix. [DLMF, logarithmic derivative (20.5.10)](https://dlmf.nist.gov/20.5.E10) · [Lattice transformations](https://dlmf.nist.gov/20.7.viii) · [Quasiperiodicity (20.2.6)](https://dlmf.nist.gov/20.2.E6)

Here \(T=c(h+i)/N\) and \(Y=\Im\tau'=N/[c^2(1+h^2)]\ge N/(8C^2)\). For \(Y\ge4\) and \(w=Az+r\tau'\),
\[
 |L(w;\tau')/\pi+i|\le16e^{-\pi Y/4}.
\]
Indeed \(|\cot(\pi w)+i|\le2e^{-2\pi rY}/(1-e^{-2\pi rY})\). The remaining terms of (20.5.10) are bounded by \(4\sum_{k\ge1}e^{-2\pi(1-r)kY}/(1-e^{-2\pi Y})\). The stated interval for \(r\) bounds both geometric series. Consequently on the selected arc
\[
 F(\alpha,z)=\frac{i(r-1/2)}{2T}-\frac14\cot(\pi z)+E,\qquad
 |E|\le4(N/c)\exp[-\pi N/(32C^2)].
\]

## Summing before sampling

The cotangent term integrates to zero on each arc because \(\int_{-1}^1e(-h)\,dh=0\). The total absolute integrated error, including \(e^{2\pi}\), is at most \(8e^{2\pi}C\exp[-\pi N/(32C^2)]<\rho/8\) when \(C\ge1\), by its definition and \(C\le\sqrt N\). The remaining expression for the normalized arc integral is
\[
 \frac{e^{2\pi}}{2}\int_{-1}^1\frac{i e(-h)}{h+i}\,dh
  \sum_{C\le c<2C}\mathbf1_{[1/8,1/4]}(r)\,
      \frac{r-1/2}{c}\sum_{a\bmod c}^{*}e(-Na/c).
 \tag{1}
\]
Since \(2C<p\), the last sum equals \(\mu(c)\): multiplication by \(N\) permutes the units, and Möbius inclusion–exclusion gives the sum of the primitive \(c\)-th roots. For \(c=1\) the sum is one.

Draw \(c\) *with its prime factorization*, uniformly from the \(C\) integers in \([C,2C)\). Kalai's generator for \([1,2C]\), followed by range rejection, takes two attempts on average. The generator uses \(O(\log^2(2C))\) expected primality tests per attempt and polynomial expected bit work with deterministic primality testing. Its output gives \(\mu(c)\) exactly. [Kalai, *Generating Random Factored Numbers, Easily*](https://mit6875.github.io/FA23HANDOUTS/adam-kalai-generating-factored-numbers.pdf)

Independently take \(h\) uniformly from the midpoints of \(2^{b+16}\) equal subintervals of \([-1,1]\), using \(b+16\) bits. Average independent copies of the real variable
\[
 \mathbf1_{[1/8,1/4]}(r)\,
 e^{2\pi}\,\frac{C}{c}\mu(c)(r-1/2)\,
 \Re\frac{i e(-h)}{h+i}.
\]
With continuous uniform \(h\) its expectation is (1), since the integrand at \(-h\) is conjugate to its value at \(h\). The midpoint bias is at most \((e^{2\pi}/2)(2\pi+1)2^{-b-16}<\rho/16\) by differentiation. Evaluate each copy within \(\rho/16\) using rational arithmetic and elementary series on bounded arguments with \(O(n+b)\) bits of precision. Its rounded magnitude is below \(270\). At least \(\lceil2(540)^2\rho^{-2}\log(2/\delta)\rceil\) copies give sampling error at most \(\rho/2\) by Hoeffding. Together these errors prove the advertised price and accuracy. In particular, inverse-quarter accuracy \(\rho^{-1}=\exp(O((\log N)^{1/4}(\log\log N)^{3/4}))\) costs that same order in the exponent for fixed confidence.

## The cost of sampling the raw integrand

For comparison, for every fixed nonzero \(v\) as above, the \(L^1(d\alpha)\) norms of both \(e(-N\alpha)F\) and its real part are \(\gg\sqrt N\) at large \(N\). Use the same arcs and \(r\)-test with the shallower scale \(C_*=\lfloor\sqrt N/64\rfloor\). A positive fraction of the \(c\in[C_*,2C_*)\) pass, since \(C_*/\ell\to\infty\) and multiplication by \(v\) permutes residues modulo \(\ell\). Their totients sum to \(\gg C_*^2\). Indeed \(\sum_{c\le2C_*}c/\varphi(c)=O(C_*)\) follows by summing \(c/\varphi(c)=\sum_{d\mid c}\mu^2(d)/\varphi(d)\) and using the convergent product \(\prod_s(1+1/[s(s-1)])\) over primes \(s\). Cauchy–Schwarz on the passing denominators now gives the claim.

On such an arc, (1)'s pointwise main term before integration has scale \(|r-1/2|N/(2c)\ge N/(8c)\). To bound its real absolute integral uniformly in the numerator phase, note that \(i e(-h)/(h+i)\) has modulus at least \(1/\sqrt2\) and phase derivative \(-2\pi+1/(1+h^2)\). Its phase traverses more than \(2\pi\) on \([-1,1]\) at speed at most \(2\pi\). Consequently the integral in \(h\) of the absolute real part, after any constant rotation, is at least \(4/(2\pi\sqrt2)\). The pointwise theta error is at most \(4(N/c)e^{-128\pi}\) since \(C_*\le\sqrt N/64\). The cotangent is \(O(\ell)=o(N/c)\) uniformly over all nonzero labels. Each arc therefore contributes \(\gg1/c\) in \(d\alpha\) to the absolute real integral, and disjointness and the totient bound give \(\gg C_*\). The complex absolute integral is at least as large.

For any ordinary importance density on the torus covering the integrand's support, Cauchy–Schwarz bounds the second moment of the raw reweighted draw below by the square of the corresponding \(L^1\) norm. Uniform sampling gives second moment \(O(N\log^3(2N))\) by Parseval, since the coefficient at \(k\) has magnitude at most \(d(k)e^{-2\pi k/N}\), where \(d(k)\) counts divisors. The elementary bound \(\sum_{k\le x}d(k)^2\ll x\log^3(2x)\) follows by counting two divisors through their least common multiple and summing over their gcd. These estimates concern raw demodulation. Formula (1) instead sums the reduced numerators first. It gives an affordable contribution to the coefficient; recovery of the full divisor reading would also require its complement.
