# Three public translations isolate the folded shell harmonic

Alexander Kolpakov — Thanksgiving 2026

This is a separate discussion record. It concerns a public linear operation on Fourier amplitudes and the exact law of its normalized output. It does not assume numerical access to the original factor-bearing sites or the physical preparation of a specified low-digit fiber.

Let \(n=pq\) for distinct primes greater than three and \(M=n^2\). Take the cubic \(P(x)=a(3x-x^3)/2\) with \(a\) a unit. On the low digit \(b_0=0\), the stationary slopes are precisely the four roots \(s=\pm1,\pm v\) of \(s^2=1\bmod n\), with \(v\) mixed. Write \(\hat s\) for the unique lift of that slope to a root modulo \(M\). Omitting the common Fourier normalization, the high-digit amplitude is
\[
              F(j)=\sum_{s=\pm1,\pm v} e_M(a\hat s)e_n(js).
\]
This follows by evaluating the cubic at its stationary lift. The lower-digit event in the original unconditioned cubic law has probability \(4/n\).

Take any public unit \(h\), write \(c_h=\cos(2\pi h/n)\), and form the linear combination
\[
              G_h(j)=F(j+h)+F(j-h)-2c_h F(j).
\]
On a stationary slope \(s\) the multiplier is \(2\cos(2\pi hs/n)-2c_h\). It kills the two public slopes exactly. Both mixed slopes receive the identical scalar
\(d_h=2\cos(2\pi hv/n)-2c_h\), which is nonzero: equal cosines would give \(hv=\pm h\bmod n\). The same scalar vanishes at every nonunit \(h\), since multiplying by a nonunit on a semiprime leaves at most one active component. Although the coefficient is not publicly known, it cancels from the normalized intensity. The total raw power is \(2n d_h^2\), and the normalized law on \(j\) is
\[
  \pi(j)=\frac{1+\Re[\gamma e_n(2vj)]}{n},\qquad
                     \gamma=e_M(2a\hat v).
\]
Even without an individual lower bound on \(|d_h|\), the mean attenuation is explicit. Since the four frequencies \(\pm1,\pm v\) differ, ordinary finite Fourier orthogonality gives
\(\mathbb E_{h\bmod n}(\cos(2\pi hv/n)-\cos(2\pi h/n))^2=1\). Its mean on units is therefore \(n/\varphi(n)\). A unit \(h\) gives an absolute difference at least \(1/2\) with probability at least \(1/5\), since the square is bounded by four. This is conditional on the cubic wave fiber and supplies no fast preparation of that wave.

For two independent ideal indices \(J,J'\) with this same law,
\[
 \Pr(J-J'=z)=\frac{1+\tfrac12\cos(4\pi vz/n)}n .
\]
Its Fourier coefficients are \(|\widehat\pi(k)|^2\): the phase disappears and the two nonzero coefficients have magnitude \(1/4\). The harmonic at frequency zero has mass one. Here Fourier coefficients of a probability use the ordinary sum convention. The last law is half Haar and half the pure Fourier intensity of \((\delta_v+\delta_{-v})/\sqrt2\). This identifies a normalized function separate from the literal Fourier transform of all eight original site amplitudes, addressed in the principal note.

The endpoints clarify the effect of coherent folding. Each of the eight signed amplitudes is \(f(a)g(b)/\sqrt8\), independent of orientation. Directly summing the four signed amplitudes over the tags at fixed \(v\) gives *zero*. Instead retain the endpoint registers. The change of labels \(x\longleftrightarrow (w,a,b)\) is invertible on the eight supported sites, with \(E=(1+w)/2\) and \(x=(1-E)a+Eb\). On those sites the two tags can be identified by testing their gcds with the anchors, which also reveals a factor. In the relabelled amplitude the two orientation coefficients coincide and the signed endpoint registers carry the same state for each orientation. Thus its orientation component is \((\delta_v+\delta_{-v})/\sqrt2\). Measuring the folded position gives the two roots equally; this does not follow from summing signed amplitudes over the tags.

The normalized Fourier-band operations are genuinely computable. For transformed site \(j=j_0+ut\) with \(u\) a unit, the only concealed oscillations above are at \(\pm2uv\). To clear \(\|h\|_n\le D\), test the monic congruence \(h^2=4u^2\bmod n\) after subdividing into \(\sqrt n/32\)-radius tiles. The two global roots \(\pm2u\) are ignored; a different root splits \(n\) by a gcd. The search costs \((1+D/\sqrt n)\operatorname{polylog}n\). On a clear every interval probability of the filtered law, its two-copy difference, or the pure two-orientation Fourier intensity differs from the uniform interval mass by at most \(1/(2D)\). At a factor exit one computes the actual phase by its unique lift and uses the two-term geometric sum. A single supplied band's mass to absolute error \(\delta\) therefore costs \((1+1/(\delta\sqrt n))\operatorname{polylog}(n,1/\delta)\). Proposing a regular bin by Haar length and comparing its acceptance \(\Pr(I)/(2|I|/n)\) to one retained ticket at dyadic \(D\) gives an exact bin at expected \((1+K/\sqrt n)\operatorname{polylog}n\) work. Each of these is a sampler of the declared output label. The difference law can be targeted directly without first acquiring two full \(J\) values and subtracting labels after binning.

The registered native controls at \(35,77,143,221,437\) use both \(a=1,2\) and the three strides \(h=1,2,3\). Literal cyclic translation and exhaustive autocorrelation matched all 5,478 difference probabilities, including the exact zeros at nonunit \(h\) and unit-average checksum by tolerance \(10^{-8}\). The known local roots entered this forward verification. The primary record separately executes the factor-blind root-window tests. The circuit/Jacobi orientation theorem in that record was derived in cooperation with the release reviewer. An independent root-team check additionally compared the literal eight-site Fourier intensity at 1,236 frequencies and local Jacobi marks at 8,640 site/unit pairs on six moduli; the five-input executable is the reproducible primary control here.

Sources: [Eight centered sites and their cubic fold](https://github.com/sashakolpakov/wimmelbilder/blob/6ea1f025e370a5e8085e512fb04ebea3b1018ddc/research/2026-12-13-010530-070714Z-hourly-58d4136f402e/centered-shifts-with-only-factor-bearing-sites.md), [conditional cubic stationary-root law and window costs](https://github.com/sashakolpakov/wimmelbilder/blob/b4f99e713fcd3c403d657405f2d12dece5db2654/research/2026-12-13-010651-538297Z-hourly-3bb43cfa1ba9/adaptive-angular-readings-from-the-upper-digit-of-a-cubic-spectrum.md).

