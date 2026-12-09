# Scaling the rational-phase cutoffs across factor ratios

Let \(N=pq\) with distinct odd primes \(p<q\). Put \(n=\lceil\log_2(2N)\rceil\), \(L=\lceil Dn\rceil\) for fixed \(D\ge1\), and \(Y=1024L(n+b)\) for integer precision \(b\ge1\). Use small prime grids \(3\le\ell\le L\), screening \(\gcd(\ell,N)\) first. Try the public powers of two \(t\le 2^{\lceil\log_2 N\rceil}\). Some trial satisfies
\[
             q/p\le t<2q/p,\qquad X=\sqrt{N/t}\in(p/\sqrt2,p].              \tag{1}
\]
On that trial the integral over the physical high cusps at threshold \(tY\), and the projected stationary integral over the remaining phases at threshold \(2t\), both admit additive accuracy \(2^{-b}\) at expected cost \(4^b\operatorname{poly}_D(n+b)\) per reading with constant confidence. The second statement concerns each nonzero grid frequency. The two integrals leave a residual whose evaluation cost is open. For \(b\le E n\) with fixed \(E\), two further estimates hold:

- After trial division through \(n^7\), the uniformly sampled projected residual has second moment \(O_{D,E}(N)\).
- After trial division through \(2^{\lceil n^{1/4}\rceil}\), the trimmed high-cusp integral is \(O_{D,E}(1/n)\) at every label. The complementary phases retain a Fourier coefficient of magnitude at least \(1/(2\sqrt2)-O_{D,E}(1/n)\).

The component formulas below assume \(N\) sufficiently large depending only on \(D\), in particular \(L<N\). For the finitely many smaller inputs one may integrate directly, including the projected chart at infinity whenever its height \(\ell/N\) meets the threshold. There are \(O_D(1)\) chart boundaries and the damped functions and their derivatives between boundaries are \(O_D(1)\). Midpoint quadrature on \(O_D(2^b)\) subintervals with guard bits gives the stated price there as well.

The division bounds apply when division finds no factor. Both estimates are asymptotic. The two component estimators themselves need neither division sweep. Inverse-quarter accuracy, meaning \(b=O((\log N)^{1/4}(\log\log N)^{3/4})\), has quarter cost for these components.

## How the dilation changes the reading

In the series at \(M=tN\), select the first index \(t m\) with \(m\ge2\), and take the marked index \(j\ge2\). At index \(M\) one has \(mj=N\), hence both \(m\) and \(j\) are odd. This enforces the desired valuations at the target coefficient. At a physical phase \(\alpha+i/M\) the selected series is exactly \(F(z,\beta+i/N)\), where \(\beta=t\alpha\bmod1\) and \(F(z,w)=\sum_{m,j\ge2}j\cos(2\pi jz)e(mj w)\), with \(e(x)=\exp(2\pi i x)\). Multiply by \(e^{2\pi}e(-N\beta)/\sqrt{tN}\). Uniform \(\alpha\) gives uniform \(\beta\). All physical height conditions below are imposed in the \(\beta+i/N\) variable and pulled back to \(\alpha\).

The full reading is \([p\cos(2\pi pv/\ell)+q\cos(2\pi qv/\ell)]/\sqrt{tN}\) at \(z=v/\ell\). In (1) the ordered pair of original indices \(tp,q\) has ratio less than two, and \(q/\sqrt{tN}>1/\sqrt2\). At \(g=q\bmod\ell\) its normalized discrete Fourier coefficient is greater than \(1/(2\sqrt2)\), including when the folded residues coincide. The other ordered pair \(tq,p\) remains in the reading. [Factor-cosine normalization and verification](factor-cosine-contrast-across-factor-ratios.md)

## Paying for the two components

**High cusps.** In the \(\beta\) variable a reduced center \(a/c\) has height \(N/[c^2(1+h^2)]\), where \(h=N(\beta-a/c)\). At cutoff \(tY\) the denominator bound and half-width are
\[
          C_0=X/\sqrt Y,\qquad H_c=\sqrt{C_0^2/c^2-1}.
\]
Every actual numerator sum in this region has \(c<p\) on (1). Apply the variable-width integral formulas with \(Y\) replaced by \(tY\) and multiply the reading by \(t^{-1/2}\). In the fitted pole the prefactor proportional to \(\sqrt N\) becomes proportional to \(X\). Consequently the uniform factored-denominator draw for the pole correction and the dyadic tail draw are each \(O(\ell^2X/C_0)=O(\ell^2\sqrt Y)\). The regular-axis draw is \(O((\ell^2+1)/(t^2Y^{3/2}))\), and the isolated resonant terms use the same deterministic oscillatory integrals. The omitted nonconstant modes have error \(O(X\log(2C_0)e^{-\pi tY/L})\) when the region is nonempty. Precision costs remain polynomial in \(n+b\) because \(\log t=O(n)\), including when an unscaled intermediate term involves \(tY\). The original finite-mesh, pole-completion and median bounds now give the first cost. [Full high-cusp estimator and axis terms](integrating-the-full-high-cusp-region.md)

**Stationary row in the complement.** Project the label table at \(g\ne0\) with multiplier \(e(-gv/\ell)\) and work in the period \(s=\ell(\beta+i/N)\). Use the stationary row of the positive-index series as control whenever the maximal height in \(s\) is at least \(2t\). The removed axes are accounted for in the residual. At thresholds this high there is at most one native center at a phase. Its physical lower threshold is \(y_c=2t/\ell\) for \(\ell\mid c\), and \(y_c=2t\ell\) otherwise. Every other physical height is at most \(\ell/(2t)<tY\) by the determinant bound. Put \(H_y(c)=\sqrt{\max(0,N/(c^2 y)-1)}\). On the physical complement the contracted control has integral
\[
 -\frac{e^{2\pi}X}{4}\Re\sum_{c\le X\sqrt{\ell/2}}\frac{W_c}{c^2}
 \int_{H_{tY}(c)\le |h|\le H_{y_c}(c)}\frac{e(-h)}{(h+i)^2}\,dh .
\]
Empty denominator ranges or zero-length intervals contribute zero. For a nonempty interval with \(\ell\nmid c\), \(c\le X/\sqrt{2\ell}<p\), so \(W_c=\mu(c)/(6\ell)\). With \(c=\ell d\), it is **\(d\)** that satisfies \(d\le X/\sqrt{2\ell}<p\). Since \(\ell\nmid N\), this suffices for the unit calculation. The weight vanishes when \(\ell\mid d\) and otherwise equals
\[
 \ell\mu(d)\sum_{x\bmod\ell}^{*} e(-Nd^{-1}x/\ell)\,B_2(\{gx/\ell\}),
 \qquad B_2(u)=u^2-u+1/6 .
\]
Here \(d^{-1}\) is modulo \(\ell\). Thus \(|W_c|\ll\ell^2\). Integration by parts gives an integral bound \(O(\min(1,c^2tY/N))\). A uniform factored \(c\) up to \(X\sqrt{\ell/2}\), weighted by the range length, therefore contributes \(O(\ell^{5/2}Y)\) per draw. Finite quadrature, precision and confidence amplification have the stated cost. [Projected series, physical weights and stationary control](controlling-the-projected-divisor-series-in-its-own-period.md)

## The residual second moment

Let \(V\) be the maximal height in \(s\). For \(u\ge1\), uniform \(\beta\) gives \(\Pr(V\ge u)\ll1/u\). Indeed \(\Re s\bmod1\) is uniform and \(y=\Im s=\ell/N<1\). In one period, denominator \(d\le1/\sqrt{yu}\) contributes at most \(2\varphi(d)\sqrt{y/u}/d\) in length. Summing proves the bound and yields \(\mathbb E[\min(V,2t)^2]\ll t\). The row-summed Poisson bound in the projected-series proof gives normalized nonstationary size \(O(X)\) after subtraction at \(V\ge2t\). At smaller heights the stationary row itself is \(O(XV)\). The original constant is \(O(\ell/\sqrt{tN})\), so the truncated positive-index residual has second moment \(O(X^2 t)=O(N)\).

For the projected \(m=1\) axis, on the physical complement the distance to the grid \(\ell^{-1}\mathbb Z\) is \(\gg1/(\ell\sqrt{NtY})\) provided \(X\gg\ell\sqrt Y\) with a sufficiently large constant. This follows from the height at the nearest grid center, whose denominator is at most \(\ell\). Integration of the squared reciprocal-distance bound in the \(\ell\) cells as in the projected-series proof gives
\[
 O\!\left(\sqrt{Nt}\,\ell^2Y^{3/2}+\frac{\ell^2}{tN}\right).
\]
On (1), \(\sqrt{Nt}=N/X\). If \(b\le E n\) and \(p>n^7\), the distance guard holds and \(\ell^2Y^{3/2}/X=O_{D,E}(n^5/p)\). The axis second moment is then \(O_{D,E}(N)\). The normalized \(j=1\) and intersection terms have whole-circle second moments \(O(1/t)\) by Parseval. These bounds also hold after the residual is set to zero off the physical complement. With this upper bound, the usual uniform-phase sample mean obtains constant accuracy using order \(N\) draws.

## Where the contrast survives

For the size estimate take \(b\le E n\) and \(p>2^{\lceil n^{1/4}\rceil}\). In (1), \(X\asymp p\), \(X/C_0=\sqrt Y=O_{D,E}(n)\), and \(\log(C_0/(\ell n^6))\gg n^{1/4}\). In the variable-width proof split the finite pole correction at \(c_1=C_0/n^6\). Its small part is \(O(X\ell^2 c_1/C_0^2)=O_{D,E}(n^{-3})\). Above \(c_1\) the pole weight has supremum and total variation \(O(c_1^{-2})\). The uniform Möbius progression bound with log-saving exponent \(B\) gives
\[
 O_{B,D,E}\!\left(X\ell^2 C_0 c_1^{-2} n^{-B/4}\right)
       = O_{B,D,E}(n^{15-B/4}) .
\]
The completed tail costs \(O_{B,D,E}((X/C_0)\ell^2 n^{-B/4})\) in absolute value by the same partial summation. Take \(B=80\). At the resonant axis denominator \(c_*=1\) or \(\ell\), the deterministic pole difference is \(O(X\ell^2/C_0^2)=O(\ell^2Y/X)\). All regular axes together contribute \(O((\ell^2+1)/(t^2Y^{3/2}))\), apart from the isolated \(j=1\) term of size \(O(\log(2N)/\sqrt{tN})\). The quasi-period and original constant contribute \(O(C_0/\sqrt{tN}+\ell^2C_0/(N\sqrt{tN}))\). Each of these bounds is \(O_{D,E}(1/n)\) or smaller. This proves the high-cusp size estimate and, by the normalized Fourier triangle inequality, the claimed complementary contrast. [Variation bound and Möbius tail](integrating-the-full-high-cusp-region.md)

There are \(O(n)\) public trials and the correct band need not be recognized. For the two component estimates one may use the displayed Möbius formulas on every trial, including any that fail (1). This gives a uniform expected work bound \(P\) per trial since the chosen sample counts, factor generators and precision do not test a hidden band. For example amplify the estimates to joint failure at most \(1/16\) on a correct band, and cap each trial at \(16P\) bit operations, returning a timeout flag upon exhaustion. Markov's inequality loses at most \(1/16\) on that band, while all trials together consume at most \(O(nP)\) work. This guarantees a correct-band entry with constant probability. Other bands can give erroneous values. This family of component readings does not evaluate the full coefficient or supply an expected quarter-time factoring algorithm.
