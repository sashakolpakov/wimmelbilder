# A paired frequency reading and the role of cyclic masks

Let \(N=pq\) be a product of distinct odd primes. The [multiplicative tables and random-start comparison](short-window-frequencies-and-common-denominators.md) supply a compact signed function whose mean-square discrepancy from the character of the named prime is small. Here one *joint* classical Fourier-power draw would suffice for a polynomial-work decoder. Producing this draw at the required aperture remains open.

## One pair determines a divisor

Write \(P=\lfloor\sqrt N\rfloor\), \(R=32\), and take \(U=V\) to be the smallest power of two at least \(32RP\). Set \(d=U/(8R)\). Use the table on the rectangle \(g(A+x+dy)\), with indices reduced modulo \(N\), \(0\le x<U\), \(0\le y<V\), and a fresh uniform start \(A\). The rectangle has \(\Theta(N)\) entries. Only its specification has polynomial bit length.

On the orientation \(p\le P\), let \(j\) be uniform in \(1,\ldots,p-1\). In the comparison law the bins \(h,k\) are independent given \(j\), with probabilities
\[
 |D_U(j/p-h/U)|^2,\qquad |D_V(dj/p-k/V)|^2,\qquad
 D_L(t)=L^{-1}\sum_{x=0}^{L-1}\exp(2\pi ixt).
\]
Indeed, averaging unnormalized character power over \(A\) kills the cross terms between harmonics. The two geometric sums for one harmonic factor. Each row in the \(x\) direction has a number of zeros within one of \(U/p\). Weighting starts by squared character norm therefore changes their law by \(O(1/U)\). For an unweighted uniform start, expected squared table error on the rectangle equals its global mean-square error by linearity, even with repeated addresses. Parseval and the norm bound from the linked proof give the additional averaged error \(O(\sqrt{N2^{-t}}+q^{-1/2})\) for a table with \(t=\lceil2\log_2 N\rceil\) generating bits.

The geometric-sum tail bound puts both bins within \(R\) of their centers on their circles with probability at least \(1-4/(R-1)\). Choose a lift \(\alpha=j/p+\ell\) within \(R/U\) of \(h/U\). There is an integer within \(R/V\) of \(d\alpha-k/V\). It is exactly \(s=\operatorname{round}(dh/U-k/V)\), since \(dR/U+R/V<1/2\). Hence
\[
 \left|(s+k/V)/d-\alpha\right|
 \le R/(dV)\le 1/(128P^2).
\]
The reduced denominator \(p\) occurs among the ordinary continued-fraction convergents. Check their denominators by gcd with \(N\). The random orientation names the smaller prime with probability \(1/2\). Two separately regenerated single-bin draws have independent harmonic labels and do not supply this joint law.

## What can be computed classically

Include the zero harmonic and denote the paired law for a uniform harmonic modulo \(m\) by \(\mu_m\). Omitting zero changes the law by at most \(1/m\). At \(0\le a<U,\ 0\le b<V\), set \(w_0(t)=1-t,\ w_1(t)=t\). Its discrete characteristic function is
\[
 \mathbb E_{\mu_m} e^{2\pi i(ah/U+bk/V)}
 =\sum_{i,l=0}^1 w_i(a/U)w_l(b/V)
 \mathbf1_{m\mid a-iU+d(b-lV)} .
\]
In the squared geometric sum the two possible ordinary differences at a cyclic displacement \(a\) are \(a\) and \(a-U\), with their displayed multiplicities. Averaging the shared harmonic gives the divisibility condition. Four gcds with \(N\) suffice to return a factor or the exact coefficient for \(m=p\). In the latter case it equals the coefficient for \(m=N\). When \(U-1+d(V-1)<p\), all coefficients agree simultaneously. Then sampling the public modulus gives the whole padded comparison law: draw a uniform \(j\bmod N\) and sample the two geometric-sum kernels around their known centers. For the latter operation, a dyadic proposal of mass proportional to \(2^{-2s}\) per bin at offsets \(2^s\) through \(2^{s+1}-1\) from the nearest bin, with a unit envelope at the center, dominates the kernel and has bounded total mass. Rounding the rejection probabilities to precision \(O(\log(UV/\epsilon))\) bits costs polynomial bit work for total variation error \(\epsilon\). The aperture used in the decoder lies outside this small-span guarantee.

## Test for an imaging-inspired proposal

For an explicitly measured rectangle supported on \(K\) positions, any complex weights give normalized power at most \(K/(UV)\) per bin by Cauchy–Schwarz and Parseval. At most \(p(2R+1)^2\) bins lie near the correct shared centers. With \(U,V\) as above and \(K=L_N[1/4,O(1)]\), their total mass under this proposal is \(N^{-1/2+o(1)}\) or smaller. The comparison law gives the same set constant mass. This bound concerns simulation by the explicit sparse rectangle. Additional arithmetic operations can have other successful outputs.

For a full set of equally weighted cyclic mask channels \(c_i\), the power multiplier for convolution with the channels and summation of their powers is \(\sum_i|\widehat c_i(k)|^2\). Its inverse Fourier transform, up to transform normalization, is their summed cyclic autocorrelation. Thus exact complementarity makes the multiplier constant. The [length-631 sequences behind order 7572](/Users/sasha/butson_towers/search/docs/HADAMARD_7572.md:38) have this property. They preserve the normalized power distribution of the signal. The [all-length zero-zone construction](/Users/sasha/butson_towers/theory/proofs/cyclic_zero_correlation_zone.md:3) instead makes the first \(b+1\) consecutive shifts orthogonal after stacking the channels. This guarantees discrimination of local shifts in the ideal complete acquisition. The arithmetic problem still requires an efficient positive draw at the larger aperture.

## What a near-flat scan preserves at arbitrary cyclic lengths

The [four-word construction](/Users/sasha/butson_towers/theory/proofs/cyclic_spectral_capture.md) gives, for every sufficiently large integer \(m\), four length-\(m\) sign words with unnormalized transforms \(A_j(k)\) and
\[
  S(k)=\sum_{j=1}^4 |A_j(k)|^2,\qquad
  1-\epsilon_m\le S(k)/(4m)\le1+\epsilon_m,\quad
  \epsilon_m\le C\exp[-c\sqrt{\log m\,\log\log m}].
\]
The prescribed sums give equality at \(k=0\). For imaging, stacking all cyclic shifts of the four words gives a \(4m\)-by-\(m\) sign measurement matrix \(B\). The unitary Fourier transform diagonalizes \(B^*B\) with eigenvalues \(S(k)\). Thus for any two strip profiles the full scan preserves their squared Euclidean distance, after division by \(4m\), to relative error at most \(\epsilon_m\). The proof uses all four channels and all shifts. A row restriction models lost readings and requires a separate estimate.

For the arithmetic application take \(m=N=pq\) with distinct primes. Let an incoming probability law \(\nu\) on frequencies describe the normalized power of any nonzero signal. Convolution with the four filters and summing the output powers replaces \(\nu(k)\) by \(\nu(k)S(k)/\mathbb E_\nu S\). For any event \(E\) with \(0<\nu(E)<1\), its odds change by the factor \(\mathbb E_\nu[S\mid E]/\mathbb E_\nu[S\mid E^c]\), between \(\rho^{-1}\) and \(\rho=(1+\epsilon_N)/(1-\epsilon_N)\). After \(u\) successive such pooled reweightings the odds ratio is at most \(\rho^u\), even when the next bank is chosen from the preceding law, provided every realized bank satisfies the same uniform bound. If \(u\le\exp(O((\log N)^{1/4}(\log\log N)^{3/4}))\), then \(u\epsilon_N=o(1)\) and \(\rho^u=1+o(1)\). This statement concerns multiplying spectra and normalizing. Extra measurements, conditioning on their outcomes, and coherent subtraction are different operations.

There is also a direct calculation for retaining channel labels in a single draw from the mask's own power. Every sign word has total Fourier power \(N^2\). For any nonempty choice of \(s\) of the four channels, the power pooled over that subset has normalized mass at most \(4(1+\epsilon_N)/(sN)\) at each frequency. Thus the probability of a proper gcd is at most \(4(1+\epsilon_N)(p+q-2)/(sN)\). This applies to a subset chosen before that draw, including a single channel. It does not bound phase-sensitive or signal-dependent inference. For the full pool the mass differs from \((p+q-2)/N\) by relative error at most \(\epsilon_N\).

I replayed the stored 631-site component and checked all 630 nonzero summed cyclic correlations by integer arithmetic. In the separate zero-zone construction at lengths 3,747 and 3,326, direct integer sums gave zero for lags 1 through 16 inclusive and, in signed-axis units, respectively −2,620 and −2,307 at lag 32. Checks on four small squarefree composite lengths also compared the full shifted scan distance against the Fourier formula and tested all 15 nonempty subsets at each length.
