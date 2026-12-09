# A public convolution concentrating both factor spectra

Let \(N=pq\) for distinct odd primes and let \(F(x)=\chi_p(x)+\chi_q(x)\) on \(\mathbb Z/N\), with each local character zero on multiples of its prime. Averaging this signal over a public distribution of translations and applying that convolution six times puts more than \(99\%\) of the **normalized** power on the four frequencies \(p,-p,q,-q\bmod N\). The translation and bounded signed spatial measurements have polynomial cost in the input bit length. On balanced inputs the energy that provides the normalization is of order \(N^{-1/2}\). The calculation below prices both generic signed measurements and a lower-variance estimator for the unweighted correlation.

The starting identity \(F(x)=\#\{z:z^2=x\bmod N\}-1-(x/N)\) and the bounded conic sampler at a requested displacement are earlier results. With Fourier coefficients normalized by \(1/N\), the nonzero powers of \(F\) are \(1/r\) at the frequencies \((N/r)j\), \(1\le j<r\), for \(r=p,q\). The two lists are disjoint. Earlier window constructions find a harmonic at one of several multiples of the smaller factor, or approximate many factor coefficients while allowing additional frequencies. Here the input signal already has exactly the two character spectra and the translation is chosen to suppress their higher harmonics. [Spatial and conic samplers](paired-conic-measurements-and-factor-frequencies.md) · [Factor harmonics at window starts](factor-harmonics-at-every-window-start.md) · [Weighted square windows](weighted-square-windows-and-hidden-factor-harmonics.md)

## The translation and its multiplier

Choose an integer \(A\ge32\max(p,q)\) and set \(S_A=\sum_{L=1}^A L^2=A(A+1)(2A+1)/6\). One translation chooses \(L\) with probability \(L^2/S_A\), draws \(u,v\) independently and uniformly in \(\{0,\ldots,L-1\}\), and returns \(u-v\bmod N\). Integer rejection and binary search in the cumulative sum of squares sample this law exactly in expected \(\operatorname{poly}(\log(AN))\) bit work. Let \(D\) sum \(k\ge1\) independent translations, and put \(H(x)=\mathbb E_D F(x-D)\). The claims about constants in the energy use fixed \(k\).

Write \(e(x)=\exp(2\pi i x)\). At a frequency of angle \(j/r\), \(1\le j<r\), the one-translation multiplier is real and nonnegative. It equals
\[
 m_j=\frac1{S_A}\sum_{L=1}^A
           \left|\sum_{u=0}^{L-1}e(uj/r)\right|^2
     =\frac{A-\operatorname{Re}\sum_{L=1}^A e(Lj/r)}
             {2 S_A\sin^2(\pi j/r)} .
\]
The factors \(L^2\) from the length distribution cancel the two uniform-draw denominators. For \(s=\min(j,r-j)\), the geometric sum has modulus at most \(1/\sin(\pi s/r)\le r/(2s)\). The numerator differs from \(A\) by at most \(A/64\). If \(r\mid A\), it equals \(A\) exactly. In particular choosing \(A=N\) gives the exact multiplier simultaneously for both primes, even without a balance promise. Trial division through 32 ensures \(N\ge32\max(p,q)\) on the surviving inputs.

The \(k\) translations multiply power by \(m_j^{2k}\). Relative to the fundamental \(j=1\), for \(2\le s\le(r-1)/2\) the sine bounds give
\[
 \frac{m_s}{m_1}
 \le \frac{65}{63}\frac{\sin^2(\pi/r)}{\sin^2(\pi s/r)}
 \le \frac{65\pi^2}{252s^2}
 < \frac{2}{3}\left(\frac2s\right)^2 .
\]
The power in the pairs \(j=\pm s\), \(s\ge2\), divided by the power in the pair \(j=\pm1\), is consequently at most
\[
 T_k=(2/3)^{2k}\left(1+\frac{2}{4k-1}\right).
\]
Here the first term of \(\sum_{s\ge2}(2/s)^{4k}\) is one and the rest is bounded by the integral from two to infinity. The same ratio bound holds after adding the two arms, so the fraction of total power outside the four fundamentals is at most \(T_k/(1+T_k)\). Already \(T_6<0.009\) and \(T_8<0.002\). This bounds the sum on four lines without imposing equal weights between the two primes.

## Energy and the unoriented cosine

Let \(E=\mathbb E_x H(x)^2\) and \(E_r\) be the contribution from denominator \(r\). Since \(A^3/3\le S_A\le A^3\) and \(2/r\le\sin(\pi/r)\le\pi/r\), the fundamental multiplier \(m_1\) is bounded above and below by absolute positive constants times \((r/A)^2\). Parseval and the tail bound yield
\[
 \frac{2}{r}m_1^{2k}\le E_r\le
 \frac{2}{r}m_1^{2k}(1+T_k),\qquad
 E=E_p+E_q\asymp_k
        \frac{p^{4k-1}+q^{4k-1}}{A^{4k}}.                         \tag{1}
\]
For \(p<q<2p\), the public \(A=64\lceil\sqrt N\rceil\) satisfies the hypothesis and \(E\asymp_k N^{-1/2}\). The larger choice \(A=N\) on the same balanced family has \(E\asymp_k N^{-2k-1/2}\).

Write \(C_H(h)=\mathbb E_x H(x)H(x+h)\). Its ratio to \(E\) is an average of cosines under normalized power. Conditioning that average on the four fundamental frequencies gives a convex combination of \(\cos(2\pi h/p)\) and \(\cos(2\pi h/q)\), with weights independent of \(h\). Including the remaining mass changes the mean by at most \(2T_k/(1+T_k)\). At \(h=\operatorname{round}(Nt/B)\), rounding contributes at most \(\pi/\min(p,q)\) to the error relative to the corresponding combination of \(\cos(2\pi qt/B)\) and \(\cos(2\pi pt/B)\). This relation concerns unconditioned power and uses a single anonymous spatial signal.

## Which measurements can be made

For a public weight \(|w|\le1\), a signed sample for \(\mathbb E_x H(x)w(x)\) draws \(D\) and uses the old spatial sampler with weight \(y\mapsto w(y+D)\). For a requested displacement \(h\), draw \(D,D'\) independently. The exact identity
\[
 \mathbb E_x H(x)H(x+h)w(x)
 =\mathbb E_{D,D'}\mathbb E_y
       F(y)F(y+h+D-D')w(y+D)
\]
allows one call to the old conic sampler at \(h+D-D'\). Its absolute output bound of 12 still holds. A proper gcd can be returned immediately. Equivalently one may continue with the now-known factors on that branch and retain the unbiased-estimator interpretation. A zero displacement uses the old zero-displacement branch. The full cost per signed draw is polynomial in \(k,\log(AN)\), plus the evaluations of \(w\). Hoeffding's inequality gives additive error \(\epsilon\) with \(O(\epsilon^{-2}\log(2/\delta))\) draws at failure probability \(\delta\). On balanced inputs with the smaller \(A\), this bounded-output price is \(O_k(N\rho^{-2}\log(2/\delta))\) draws for error \(\rho E\).

For the **unweighted** correlation there is a cheaper arithmetic estimator. Let \(g(z)\) be zero at a unit, two at zero modulo \(N\), and one elsewhere, computable by one gcd. The original character autocorrelation is \(g(h)-1/p-1/q\). For uniform \(V\bmod N\) independent of the shifts, the public variable
\[
                    g(h+D-D')-g(V)                                  \tag{2}
\]
therefore has mean \(C_H(h)\). To bound its variance, expand the indicator of a multiple of \(r\) into its \(r\) characters. Since the characteristic function of \(D-D'\) there is \(m_j^{2k}\),
\[
 \Pr(r\mid h+D-D')\le \frac1r+\frac1r\sum_{j=1}^{r-1}m_j^{2k}
 =\frac1r+E_r .
\]
Use \(g^2\le2g\) and independence in (2). Its variance is \(O(1/p+1/q+E)\) uniformly in \(h\). On the balanced family with \(A=64\lceil\sqrt N\rceil\), this is \(O_k(N^{-1/2})\). Chebyshev's inequality and medians of independent blocks estimate both \(C_H(h)\) and \(E=C_H(0)\) to error \(\rho E/4\) with \(O_k(\sqrt N\,\rho^{-2}\log(2/\delta))\) draws, for \(0<\rho\le1/2\). A public lower bound \(c_k/\sqrt N\) for \(E\) follows from the explicit fundamental bounds above. Since \(|C_H(h)|\le E\), division on the simultaneous good event gives error at most \(\rho\) in the normalized cosine. The estimator can return a verified factor upon encountering one. This gives an actual precision price for the specified estimators. A quarter-exponent method for measuring the normalized power or its cosine remains open.
