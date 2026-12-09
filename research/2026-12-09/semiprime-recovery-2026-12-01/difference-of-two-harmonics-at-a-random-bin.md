# A difference reading from two harmonics at one random bin

Let \(N=pq\) for distinct odd primes, with \(p\) named by the fixed spatial-source descriptor. Fix a width \(2\le U<p\). One reference call at a requested integer lag \(c\) draws a fresh uniform \(H\) from \(1,\ldots,U-1\). Given \(H\), independently draw \(J,J'\) from the nonzero \(p\)-harmonic posterior of the stride-one Fejér reading at that bin. Return one sign with conditional mean \(\cos(2\pi c(J-J')/p)\). Only the sign is needed, and every call renews all three random variables. On a good width \(3p/5\le U\le9p/10\), independent readings with inverse-polynomial mean accuracy at the lags below give a polynomial-work decoder for \(q\).

## The exact energy for a uniform nonzero bin

Write \(e(x)=\exp(2\pi ix)\), \(D_U(x)=U^{-1}\sum_{z=0}^{U-1}e(zx)\) and \(a_s=(1-|s|/U)_+\). With a temporary uniform harmonic modulo \(p\), orthogonality gives bin probability \(1/U\). At \(h\ne0\) the zero harmonic has likelihood \(|D_U(-h/U)|^2=0\), so the posterior is the same under the stated nonzero prior. Its mass at \(j\) is \((U/p)|D_U(j/p-h/U)|^2\). In particular, the nonzero bins are uniform upon admission. [Prescribed-bin posterior](postselected-fourier-readings-at-a-prescribed-bin.md)

Expanding the squared geometric sum gives the conditional characteristic function
\[
 \phi_h(c)=\mathbb E[e(cJ/p)\mid h]
          =\sum_{\substack{|s|<U\\s\equiv-c\pmod p}}a_s e(-s h/U).
\]
Independence of the two posterior draws makes the conditional sign mean \(|\phi_h(c)|^2\). The sum has at most two positive weights. If there are two, their indices differ by \(p\), which is coprime to \(U\). Averaging their relative phase over \(h=1,\ldots,U-1\) gives \(-1/(U-1)\). With \(\alpha=U/p\), \(x=\operatorname{dist}(c/p,\mathbb Z)\), and
\[
 u=(1-x/\alpha)_+,\qquad v=(1-(1-x)/\alpha)_+,
\]
the exact mean over the specified fresh pairs is
\[
                    E(c)=u^2+v^2-\frac{2uv}{U-1}.                    \tag{1}
\]
At \(x=0\) the formula gives one. The correction in (1) accounts for excluding bin zero. The earlier zero-bin distance reading uses the triangular coefficient from a single posterior. Here the second posterior and averaging the common bin produce the squared coefficients. [Zero-bin triangular distance reading](zero-bin-distance-and-rectangular-lag-search.md)

## Identifying the cofactor on a small grid

For each odd auxiliary prime \(B\ge67\) coprime to \(N\), request the integer lags
\[
                  c_t=\operatorname{round}(Nt/B),\qquad 1\le t<B .
\]
Let \(F_\alpha(x)=u^2+v^2\) on \(0\le x\le1/2\), using the definitions above. On the good width, \(u=1-x/\alpha\) throughout. Up to \(x=1-\alpha\) only \(u\) occurs. Beyond that point \(u+v=2-1/\alpha\) is constant and \(u-v=(1-2x)/\alpha\) decreases to zero. Thus \(F_\alpha\) decreases on the whole half interval. It is \(2/\alpha\)-Lipschitz since in the overlap its derivative is \(-2(u-v)/\alpha\), and elsewhere it is \(-2u/\alpha\).

The distance of \(c_t/p\) to an integer differs from the distance of \(qt/B\) by at most \(1/(2p)\). In the overlap \(u+v\le1\) and \(2uv\le1/2\). It follows from (1) that
\[
 |E(c_t)-F_\alpha(\operatorname{dist}(qt/B,\mathbb Z))|
 \le 1/U+1/[2(U-1)]\le 2/U<4/p .                                 \tag{2}
\]
As \(t\) runs over the nonzero residues, the two maxima of the ideal values occur at \(qt\equiv\pm1\bmod B\). The next largest value has distance \(2/B\). Both distances are below \(1-\alpha\), so their gap is
\[
 F_\alpha(1/B)-F_\alpha(2/B)
 =\frac{2}{\alpha B}-\frac{3}{\alpha^2 B^2}
 \ \ge\ \frac{20/9-25/(3B)}{B}\ >\ \frac2B .                      \tag{3}
\]
The maximizing addresses give \(\pm q^{-1}\bmod B\). Invert either one and square to obtain \(q^2\bmod B\).

## Precision, work and source scope

Take consecutive primes starting at 67 until their product exceeds \(N^2\), and write \(B_{\max}\) for the last. The elementary Chebyshev bound on the product of primes gives \(B_{\max}=O(1+\log N)\). Trial-divide through \(32B_{\max}\), stopping at \(\lfloor\sqrt N\rfloor\) if reached. On the remaining inputs both primes exceed \(32B_{\max}\), and (2) is below \(1/(8B)\). This is the small-prime CRT schedule from the rational-width reader, here applied to inverse-residue maxima of (1). [Rational widths and CRT reconstruction](rational-width-parity-and-factor-residues.md)

Allow a systematic error at most \(1/(8B)\) in each requested mean. If \(T\) bounds the total number of requested width and address combinations, \(O(B^2\log(2T/\eta))\) independent bounded signs per combination estimate their means simultaneously within \(1/(4B)\) with probability at least \(1-\eta\), by Hoeffding's inequality. Each such sign uses one fresh bin and one fresh pair. Combining the three error allowances costs at most \(1/(2B)\) per ideal value. The two leading estimates therefore lie in the correct pair by (3). CRT over the good width now gives the integer \(q^2<N^2\). Check its integer square root and verify that it divides \(N\) properly.

When \(U\) is unspecified, the public list \(3\cdot2^k,4\cdot2^k\) up to \(N\), \(k\ge0\), contains a good width after the initial trial divisions. Consecutive entries grow by at most \(3/2\). Keep the prime name fixed throughout a run, require the call budget at every attempted width, and verify each candidate divisor. The number of widths, the total number of probes and the additional bit work are polynomial in \(\log N\) and \(\log(2/\eta)\). This prices the decoder given the specified mean readings. [Width schedule and prime naming](fixed-bin-factor-bit-readings.md)

The random nonzero address is publicly samplable. The available public posterior algorithm uses the \(N\)-grid and transfers specified follow-up readings under frequency-support conditions. The source required here is a difference probe at a requested lag of **two independently renewed true posteriors given that same random address**. An equal-mask repeat instead draws two bins at one common harmonic. The earlier transfer and repeat results do not establish the required difference-probe law at these lags. [Conditional transfer](postselected-fourier-readings-at-a-prescribed-bin.md) · [Equal-mask repeat](repeating-the-same-fourier-mask-at-a-labeled-bin.md)
