# Carry spectrum and a linear last-square control

The raw carry has proper-factor Fourier modes on balanced semiprimes. Increasing each last-arm coefficient by \(N\) makes the selected modes have magnitude of order \(1/s^2\) for every good table, with a strictly smaller bound at unit frequencies. A difference of two linearized carry readings isolates a cleaner signal. Its selected modes are \(-1/(3s^2)\) up to error \(1/(6N^2)\), and the same error bounds every other mode. This signal is still polynomially small in the bounded reading. [Shared charts and the scaled carry output](shared-chart-lift-band-estimates.md)

Let \(N=pq\) be an odd squarefree semiprime with a good two-column table selecting prime \(s\). Averages \(\mathbb E\) below use an independent uniform word \(b\) and four independent uniform \(y_0,\ldots,y_3\) in \(\{0,\ldots,N-1\}\). Put
\[
 \Delta=y_0^2+y_1^2-y_2^2-u_b y_3^2,\qquad
 R=[\Delta]_N,\qquad
 \widehat C(k)=\frac1N\sum_{\ell=0}^{N-1} C(\ell)e(k\ell/N),
 \qquad e(v)=\exp(2\pi i v).
\]
At unit lags, \(C(\ell)\) is the expected bounded rescaled carry, including the change from lift weight one to the exact triangular weight. At nonunit lags, the displayed formula defines its algebraic extension; it does not supply a conditional sampler there. The exact four-arm count gives, for \(J\ge N^4\),
\[
   C(\ell)=-\frac{1}{4N^6}
        \sum_{b,y:\,R=\ell}\sigma_b|\Delta-\ell|,\qquad
   \widehat C(k)=-\frac1{N^3}\mathbb E[\sigma_b|\Delta-R|e(k\Delta/N)].
                                                                    \tag{1}
\]
The identities hold unchanged with each \(u_b\) replaced by \(u_b+N\), since the modular form and its chart count are unchanged and the lifts remain inside the triangle.

## A weighted Gauss identity

At \(k/N=a/m\) in lowest terms, \(m\mid N\), let
\[
 G_u=\frac1N\sum_{y=0}^{N-1}e(auy^2/m),\qquad
 H_u=\frac1N\sum_{y=0}^{N-1}y^2 e(auy^2/m).
\]
Writing \(y=r+mv\) and summing the first two moments of \(v\) gives the exact identity
\[
 H_u=\frac{N^2}{3}G_u-\frac N2+
       \frac{m^2}{m}\sum_{r=0}^{m-1}B_2(r/m)e(aur^2/m),\qquad
 B_2(x)=x^2-x+\frac16.                                            \tag{2}
\]
For detail, pairing \(r\) and \(m-r\) gives \(m^{-1}\sum r e(aur^2/m)=mG_u/2-1/2\). Then substitute \(r^2=m^2 B_2(r/m)+mr-m^2/6\) in the second moment. The periodic Bernoulli polynomial has Fourier coefficients \(1/(2\pi^2 j^2)\) on \(j\ne0\), by integration by parts, and zero constant coefficient. The complete quadratic Gauss sum with any linear twist has normalized magnitude \(1/\sqrt m\) by completing the square, since \(m\) is odd and \(au\) is a unit. The last term of (2) is therefore at most \(m^{3/2}/6\) in modulus. The case \(m=1\) has \(G_u=1\) and \(H_u=(N-1)(2N-1)/6\), also given by (2).

Write \(G=G_1\), \(F=\frac14\sum_b\sigma_b G_{u_b}\), and
\[
 L_m=\tfrac14\sum_b\sigma_b u_b(u_b/m).
\]
The centered table law gives \(F=G\mathbf1_{m=s}\), and the Gauss ratio gives \(\tfrac14\sum_b\sigma_b u_bG_{u_b}=G L_m\). Replacing each weighted moment in the linear expectation by the first term of (2) gives
\[
 \frac1{N^3}\mathbb E[\sigma_b\Delta e(k\Delta/N)]
   =\frac{\mathbf1_{m=s}-L_m}{3Nm^2}
          +O\!\left(\frac1{N^2}+\frac1{Nm^{3/2}}\right),          \tag{3}
\]
for \(u_b\le2N\). Indeed the terms for \(y_0^2,y_1^2,-y_2^2\) leave one \(G^2\overline G\,\overline F\), and the last one replaces \(\overline F\) by \(-\overline G L_m\). Every error from (2) multiplies three remaining Gauss factors, each of magnitude at most \(m^{-1/2}\). The last arm has the additional multiplier \(u_b\).

For (1) use \(|\Delta-R|=-\Delta+R+2(\Delta-R)_+\). The term \(R\) and the change from \((\Delta-R)_+\) to \(\Delta_+\) cost \(O(N^{-2})\) in each mode. For fixed other coordinates, \(\Delta_+\) as a function of \(y_0\) is monotone with variation and supremum \(O(N^2)\). Partial summation and the completed Gauss bound on its partial sums give, after averaging over \(y_0\), \(O(N^2/\sqrt m+N\sqrt m\log(2m))\). The partial-sum bound follows by subtracting full periods and summing the geometric sums of the nonzero complete Fourier modes \(m^{-1/2}\). When every last coefficient is at least \(N\), positivity also requires \(y_3\le\sqrt{2N}\). Thus for this shifted carry the remaining error beyond (3) is
\[
 O\!\left(N^{-2}+\frac1{N^{3/2}\sqrt m}
                  +\frac{\sqrt m\log(2m)}{N^{5/2}}\right).         \tag{4}
\]
On a balanced semiprime, replace every last coefficient by \(u_b+N\). Then \(L_s\in[N,2N]\), so (3) and (4) give magnitude \(\Theta(1/s^2)\) at all selected modes. At unit frequencies \(m=N\) they give \(O(\log(2N)/N^2)\).

There is also a public deterministic DC control for the shifted carry. Write \(\mu_N=(N-1)(2N-1)/6\) and \(U=\frac14\sum_b\sigma_b u_b\). Its linear DC term is exactly \(-\mu_N U/N^3\), and (4) at \(m=1\) gives error \(O(N^{-3/2})\). The common added \(N\) disappears from \(U\).

## Same-record linearization

Add the constant \(B=2N^2\) to the last-arm exponent; this is a public multiple of \(N\). Then \(\Delta-B-\ell\le0\) for every output representative \(0\le\ell<N\). Add \((B+\ell)/N^3\) times the unit-weight reading from the same chart record to the shifted rescaled carry. The per-word score becomes exactly \(\Delta/N^3\), with the same chart weight and tag. This operation does not require the unknown mean of the unit-weight reading. Equation (3) applies to its full Fourier profile.

Take the difference of these two linearized readings with last coefficients \(u_b+N\) and \(u_b\), using the same chart record. The per-word score is then exactly \(-(y_3/N)^2\). Its complete signed profile \(S(\ell)\) has transform
\[
 \widehat S(k)=-\frac{G^2\overline G}{N^2}
                \overline{\tfrac14\sum_b\sigma_b H_{u_b}}.
\]
The constant term \(-N/2\) in (2) cancels by the nonzero tag. The \(N^2G_u/3\) term and the bound on the remaining term give
\[
 \left|\widehat S(k)+\frac{|F_N(k/N)|^4}{3}\right|
                         \le\frac{1}{6N^2}.                     \tag{5}
\]
The DC is exactly zero. This proves a spectral separation uniform over the good tables. The exact chart measurement of this control is available at prescribed unit lags. Equation (5) concerns the full theoretical profile, including nonunit lags.

In the original hyperbolic coordinates, put \(a=x_0-x_2\bmod N\). When \(a\) is a unit, the equation at each lag solves uniquely for the other hyperbolic coordinate once the last two coordinates are chosen. On this primary stratum the last square is the same across the four words, so its signed contribution to \(S(\ell)\) is zero pointwise in the shared coordinates. In the linearized single-lift profile the only remaining nonzero-frequency term on this stratum is from \(x_0^2-x_2^2\). Averaging over the last two coordinates gives \(G\overline F\), and hence even its selected modes are \(O(1/(Ns))\). For \(S\), the public \(a=0\) stratum has probability \(1/N\) in the raw Fourier average. Its selected modes are \(O(1/(Ns))\) as well, by the product of one \(G\) and one \(H_u/N^2\). More precisely, writing \(H_\sigma=\tfrac14\sum_b\sigma_bH_{u_b}\), the \(a=0\) contribution at denominator \(m\) is exactly \(-G\overline{H_\sigma}/N^3\), whereas the full contribution is \(-|G|^2G\overline{H_\sigma}/N^2\). Since \(|G|^2=1/m\), the \(a=0\) stratum contributes exactly \(m/N\) of each full mode. The unit stratum contributes zero, so the proper-gcd strata contribute exactly \(1-s/N\) of every selected mode. This is an identity of signed Fourier contributions, not a statement that those strata have that sampling probability.

The vanishing unit-stratum mean also gives an exact same-record control: multiply each word's paired score by \(\mathbf1_{\gcd(a,N)>1}\), retaining the existing chart correction. The expectation at every acquired unit lag is unchanged, because the removed complete unit-stratum contribution is zero after the word average. A proper gcd can be returned immediately as a factor. If such records are discarded without returning a factor, the remaining \(a=0\) profile retains only the \(s/N\) fraction of each selected coefficient. Subtracting the zero-mean unit contribution and discarding the proper-gcd contribution are therefore different operations.

## Reproducible finite calculation

The checker first computes the exact histogram of \(y_0^2+y_1^2-y_2^2\) by convolution at length \(O(N^2)\). Each triple coefficient is at most \(N^2\), because fixing the first two roots leaves at most one nonnegative last root. The single NTT modulus \(998244353\) is thus sufficient on the fixtures. Prefix counts and first moments in each residue class give the exact absolute-value sum at every split \(\ell+u_b y_3^2\). For a fixed last word and root, the \(N\) lags visit each residue class once. This costs \(O(N^2\log N)\) modular operations for the convolution and \(O(N^2)\) integer visits with four words. The checker emits exact integer profiles, with denominators \(4N^6\) for the carries and \(4N^5\) for the last-square control.

The summary program computes the Fourier modes with fixed-point roots of unity. Machin's identity and alternating arctangent remainders give the starting angle, followed by Taylor bounds for the first sine and cosine. Every root multiplication is rounded on a \(2^{-96}\) grid, with accumulated root error bounded by \(8N2^{-96}\) for these fixtures. Integer sums then give the Fourier values with the displayed pre-rounding error budget. This direct verification additionally costs \(O(N^2)\) fixed-point arithmetic operations.

A direct \(N=15\) enumeration checked all three prefix-generated profiles at every lag for both tags. The main checked moduli are \(143,323,667,1147\), with both tag orientations in each. The shifted physical carry's selected minima range from \(3.17\cdot10^{-4}\) to \(3.05\cdot10^{-3}\), while the largest unit-mode magnitudes range from \(1.34\cdot10^{-7}\) to \(6.32\cdot10^{-6}\). The control has exact zero DC, and the certificate in (5) passes in every mode of every fixture. These fixtures illustrate the proved bounds but give no evidence for a quarter-cost acquisition of a \(1/N\)-scale mode from the bounded chart scores. [Exact profile checker](check-carry-profiles.cpp) · [Certified Fourier summary program](summarize-carry-profiles.py) · [Fixture results](carry-profile-summary-2026-12-07.jsonl)

Run from this note's directory:

```sh
c++ -O3 -std=c++17 check-carry-profiles.cpp -o /tmp/semiprime-carry-check
/tmp/semiprime-carry-check | python3 summarize-carry-profiles.py
```
