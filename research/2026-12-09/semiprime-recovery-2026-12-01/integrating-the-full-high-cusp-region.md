# Integrating the full high-cusp region

Let \(N=pq\) with odd primes \(p<q<2p\), \(n=\lceil\log_2(2N)\rceil\), and \(L=\lceil Dn\rceil\) for fixed \(D\ge1\). Use odd primes \(\ell\le L\), labels \(z=v/\ell\) with \(0\le v<\ell\), and the series
\[
 F(z,\tau)=\sum_{m,j\ge2}j\cos(2\pi jz)e(mj\tau),\qquad e(x)=\exp(2\pi i x).
\]
For an integer \(b\ge1\), put \(Y=1024L(n+b)\), \(C_0=\sqrt{N/Y}\) and \(C=\lfloor C_0\rfloor\). Define \(\mathcal H_Y\) to be the phases \(\alpha\bmod1\) for which some determinant-one integral modular transform of \(\alpha+i/N\) has imaginary part at least \(Y\). Then, for each label, the real integral
\[
 I_Y(z)=\frac{e^{2\pi}}{\sqrt N}\int_{\mathcal H_Y}e(-N\alpha)F(z,\alpha+i/N)\,d\alpha
\]
can be estimated to absolute error \(2^{-b}\) with probability \(1-\delta\) in \(4^b\,\operatorname{poly}_D(n+b)\log(2/\delta)\) expected bit operations for \(0<\delta\le1/2\). All the small grids together cost a further polynomial factor using a union bound. In particular, inverse-quarter accuracy is affordable on this component. If \(b\le E n\) for a fixed \(E\), then also \(\sup_{\ell,v}|I_Y(v/\ell)|=O_{D,E}(1/n)\). Hence the complementary phases retain the larger factor's Fourier coefficient on each grid with magnitude at least \(1/2-O_{D,E}(1/n)\). Their evaluation cost is open. The fixed-width result uses the same Möbius completion and identifies the full reading. [Fixed-width proof](where-the-factor-cosines-survive-on-small-grids.md) · [Small-grid readout](factor-cosine-contrast-across-factor-ratios.md)

## The variable arc widths

A primitive bottom row \((c,-a)\), \(c>0\), gives transformed height \(N/[c^2(1+h^2)]\) at \(\alpha=a/c+h/N\). Thus the region consists exactly of all reduced centers with \(1\le c\le C\) and \(|h|\le H_c=\sqrt{C_0^2/c^2-1}\). The bottom rows with \(c=0\) give height \(1/N\). Two distinct centers have separation at least \(1/(cc')\), while \((H_c+H_{c'})cc'/N\le2/Y<1\). The arcs are disjoint, and the region is invariant under \(\alpha\mapsto-\alpha\). The empty region has integral zero. In what follows \(C\ge1\) and \(C<p\).

Write \(F^+\) for the series starting both indices at one, and \(J_j(H)=\int_{-H}^H e(-h)(h+i)^{-j}\,dh\) for \(j=0,1,2\). Put \(A=e^{2\pi}\) and \(B(z)=\csc^2(\pi z)\) for \(v\ne0\), \(B(0)=1/3\). The transformed cosecant expansion gives the normalized integral for \(F^+\), up to absolute error \(<2^{-b-5}\), as
\[
 \frac{A}{8N\sqrt N}\sum_{c\le C}\mu(c)
       \left[B(z)J_0(H_c)+\frac{2N}{\pi i}J_1(H_c)\right]
 -\frac{A\sqrt N}{8}\sum_{c\le C}\frac{D_c(z)}{c^2}J_2(H_c).                 \tag{1}
\]
Indeed the nonreal cosecant terms have imaginary arguments of absolute value at least \(Y/\ell\), with successive imaginary parts spaced by at least \(Y\). Summing their exponential bounds and using \(\int_{-H_c}^{H_c}(1+h^2)^{-1}dh\le\pi\) gives \(O(\sqrt N\log(2C)e^{-\pi Y/L})\). The stated margin follows already using \(64\) for the geometric-sum constant before multiplication by \(A\). The Ramanujan sum is \(\mu(c)\) because \((N,c)=1\). The stationary term has \(D_c(0)=\mu(c)/3\). For nonzero \(v\) it vanishes except at \(c=\ell m\), \((m,\ell)=1\), where
\[
 D_{\ell m}(z)=\mu(m)\sum_{x\bmod\ell}^{*}
 e_\ell(-Nm^{-1}x)\csc^2(\pi v x^{-1}/\ell).
\]
In particular \(|D_c|\ll\ell^2\). We extend these displayed Möbius formulas to all \(c\), writing \(\widetilde D_c\) for the extension. The partial-fraction and divisor-sum identity in the fixed-width proof gives \(\sum_{c\ge1}\widetilde D_c/c^2=2\cos(2\pi Nz)/\pi^2\). [Cosecant and Laurent formulas](elliptic-addresses-for-the-two-factor-cosines.md) · [Stationary sum and its completion](where-the-factor-cosines-survive-on-small-grids.md)

## Evaluating the fitted pole

Put \(J_*=J_2(\infty)=-4\pi^2e^{-2\pi}\), obtained by closing the contour below. One integration by parts on the tails gives
\[
 |J_2(H)-J_*|\ll (1+H^2)^{-1}.
\]
In particular this is \(O(c^2/C_0^2)\) at \(H_c\). Rewrite the final sum in (1), before its prefactor, as
\[
 J_*\frac{2\cos(2\pi Nz)}{\pi^2}
 +\sum_{c\le C}\frac{D_c}{c^2}\big[J_2(H_c)-J_*\big]
 -J_*\sum_{c>C}\frac{\widetilde D_c}{c^2}.                                  \tag{2}
\]
A uniform factored \(c\in[1,C]\) estimates the middle sum after multiplying by \(C\). Including the prefactor, each draw is \(O(\ell^2\sqrt Y)\). For the tail choose an integer \(s\ge0\) with probability \(2^{-s-1}\) and draw a factored integer uniformly from \((2^s C,2^{s+1} C]\). Inverse weighting gives the same bound, since \(C\ge C_0/2\). One may stop with weight zero beyond \(s_0=O_D(n+b)\), chosen to give tail bias \(<2^{-b-5}\) by absolute summation. Uniform factored draws on these intervals use bounded-overhead range rejection from a uniform factored initial interval. The first sum in (1) is also affordable by uniform \(c\): \(J_0(H)=\sin(2\pi H)/\pi\), \(|J_1(H)|=O(1)\) by integration by parts outside \([-1,1]\), and \(|B(z)|\ll\ell^2\). [Factored integer generation](squarefull-denominators-for-the-factor-cosine-reading.md)

The \(J_j\) admit deterministic absolute precision \(2^{-P}\) in \(\operatorname{poly}(n+b+P)\) bit operations for these algebraic endpoints. For \(H\le 10(P+1)\) integrate on panels of length at most \(1/4\) by Taylor expansion about each real midpoint. The poles are at distance at least one, so Cauchy's estimate on circles of radius \(1/2\) gives geometric tails. \(O(P+\log(2+H))\) terms suffice. For larger \(H\) use the full integrals \(J_1(\infty)=-2\pi i e^{-2\pi}\), \(J_2(\infty)=J_*\), and integrate both oscillatory tails by parts \(P+2\) times. The final remainder on either tail is bounded by
\[
 (2\pi)^{-r}(j)_r\,H^{1-j-r}/(j+r-1),\qquad r=P+2,\quad j=1,2.
\]
This is \(<2^{-P-2}\) in the stated range. Use the sine formula for \(J_0\) at all endpoints. Integer square-root comparisons decide \(c\le C\) exactly and standard rational square-root enclosures give \(H_c\) to the required absolute precision, including near zero.

## Removing the axes and pricing the errors

The \(m=1\) axis is the average of \(P_0(e(\tau\pm z))\), \(P_0(w)=w/(1-w)^2\). Its two resonant centers are respectively \(\mp z\), with common reduced denominator \(c_*=1\) at zero and \(c_*=\ell\) otherwise. Define \(J_{\rm ax}=J_2(H_{c_*})\) if \(c_*\le C\), and zero otherwise. At such a center subtract its explicit singular expression \(-N^2/[4\pi^2(h+i)^2]\) from \(P_0\). The remaining function is bounded absolutely by a constant throughout the arc, by the Laurent expansion and \((1+H_{c_*})/N\ll N^{-1/2}\). Subtracting the integrated singular expression from (1) replaces its first term from (2), with prefactor, by
\[
      -\frac{A\sqrt N}{4\pi^2}\cos(2\pi Nz)\,[J_*-J_{\rm ax}].
\]
The known difference is computed at high absolute precision.

For all other numerators the sum of the absolute \(P_0\) values for each sign at a fixed \(c\) is \(O(c^2\ell^2)\). The distances from a pole before the shift are at least \(1/(c\ell)\) and lie on a \(1/c\) grid. The extra shift \(H_c/N\le C_0/(cN)\) is at most half this minimum for large \(N\) depending only on \(D\). The second axis is \(\cos(2\pi z)e(\tau)/(1-e(\tau))\). Except for \(c=1\) its numerator sum in absolute values is \(O(c\log(2c))\). The overlap is a single bounded exponential at each numerator. For these regular terms use uniform factored \(c\) and independent uniform \(h\in[-H_c,H_c]\), with the weight \(2C H_c A/(N\sqrt N)\). Their sample magnitude is
\[
    O\!\left(\frac{C H_c(c^2\ell^2+c\log(2c))}{N^{3/2}}\right)
       \ll (\ell^2+1)/Y^{3/2}.
\]
Treat the \(j=1,c=1\) term separately, without the \(C\) importance factor: its unnormalized size is \(O(N)\) and its final sample is \(O(H_1/\sqrt N)\), where here \(H_1=\sqrt{C_0^2-1}\) is the arc half-width at denominator one. Use the signs of both axis subtractions and add back their overlap.

To price a numerator sum for \(P_0\), put \(w=e((h+i)/N\pm z)\). Ramanujan inclusion–exclusion gives
\[
 \sum_{t\mid c}t\mu(c/t)\,w^{r_t}
 \left[\frac{r_t}{1-w^t}+\frac{t w^t}{(1-w^t)^2}\right],
 \qquad r_t=1+((N-1)\bmod t).
\]
The simple geometric axis uses just \(w^{r_t}/(1-w^t)\) inside the divisor sum, with \(w=e((h+i)/N)\). Add the explicit Laurent correction only at the resonant numerators and with their phases. The overlap uses the Ramanujan sum at \(1-N\). The factorizations give \(2^{\omega(c)}\) nonzero divisor terms, of mean \(O(\log(2C))\) under the uniform draw, since \(2^{\omega(c)}\le\tau(c)\).

For the random \(h\), use a uniform midpoint on a dyadic mesh of \([0,1]\), mapped affinely to the arc. Its bit count \(O_D(n+b)\), with a sufficiently large constant, makes the total bias \(<2^{-b-4}\). Indeed \(|1-w^t|\ge1-e^{-2\pi/N}\gg1/N\) for \(t\ge1\), the analogous bound holds for each individual resonant axis, and \(H_c\le\sqrt N\). Thus functions, first derivatives and weights in these finite formulas are bounded by a fixed polynomial in \(N,L,n+b,2^{s_0}\), including before cancellation. The same bounds and guard bits pay for elementary functions, sums, and the deterministic pole integrals above. Powers \(w^{r_t}\) can use direct angle reduction and the real exponential. Allocate another \(2^{-b-4}\) to rounding. On nonzero draws all remaining random contributions have polynomial magnitude in \(n+b\). Independent group means followed by a median give the claimed confidence and work. Finitely many small \(N\) in the spacing estimates can use direct bounded numerator sums and smooth quadrature.

## Size of the high-cusp contribution

Suppose \(b\le En\). Now \(C_0\asymp_{D,E}\sqrt N/n\), and \(c_*\le C\) for large \(N\). The deterministic pole difference after the axis subtraction is \(O(\sqrt N\,\ell^2/C_0^2)=o(1/n)\). The infinite tail in (2), including its prefactor, is \(O_{D,E}(n^{-2})\) by the uniform Möbius progression estimate and partial summation, exactly as in the fixed-width proof. For the finite middle sum in (2) split at \(c_1=C_0/n^6\). Below \(c_1\), the sum including its prefactor is \(O(\sqrt N\,\ell^2 c_1/C_0^2)=O_{D,E}(n^{-3})\). Above \(c_1\), the weight \(G(c)=c^{-2}[J_2(H_c)-J_*]\) has supremum and total variation \(O(c_1^{-2})\): \(H_c\) is monotone and \(\int_0^\infty|J_2'(H)|\,dH\le\pi\). In each residue class of \(m=c/\ell\) the remaining coefficient is a fixed \(O(\ell^2)\) number times \(\mu(m)\). Throughout this range \(\log(c_1/\ell)\asymp n\). For fixed \(B>0\), partial summation and the uniform progression bound give a total
\[
 O_{B,D,E}\big(\sqrt N\,\ell^2 C_0 c_1^{-2} n^{-B}\big)
       =O_{B,D,E}(n^{15-B}).
\]
The zero label uses the modulus-one estimate with the same upper bound. Take \(B=20\). The constants in this asymptotic use of Siegel–Walfisz may be ineffective. The numerical estimator above uses explicit numerical error bounds. [Möbius progression bound, equation (1.13)](https://www.cambridge.org/core/journals/forum-of-mathematics-pi/article/higher-uniformity-of-arithmetic-functions-in-short-intervals-i-all-intervals/6DF08E2A3EFABB2DD0DA6CDA38649B18)

The regular axes in absolute value contribute \(O((\ell^2+1)C_0^3/N^{3/2})=O_{D,E}(1/n)\), including their variable lengths. The central \(j=1\) axis contributes \(O(\log(2N)/\sqrt N)\) by its \(O(N/(1+|h|))\) envelope. The first sum of (1) is \(O(C/\sqrt N+\ell^2 C/N^{3/2})=O_{D,E}(1/n)\). Together these prove the size estimate. Subtracting this uniformly small table from the full table changes each normalized discrete Fourier coefficient by at most the same error. The measured region covers every modular cusp above height \(Y\) on this horizontal line. No bound on the cost of integrating over the remaining phases follows.
