# Sampling a frequency prefix after prescribing the first reading

Let \(N=pq\) with distinct odd primes. Use the compact character tables, uniform interval starts, and [paired Fourier reading](paired-frequency-readings-and-cyclic-masks.md). Two changes affect which readings must be obtained. The known modulus lowers the one-pair decoding area to \(O(N^{3/4})\). A polynomial-time small-root search can certify an entire strip of lags, making it possible to sample the low bits of the second reading even after prescribing the first reading. A full second reading at quarter cost remains open.

## Decoding near a multiple

Put \(R=32\). Take dyadic widths \(U,V\), with \(U\ge256\), \(V\ge256\), and \(UV\ge1024R^2N^{3/4}\). Put \(d=U/(8R)\). On the orientation naming the smaller prime \(p\), write \(\alpha=j/p+\ell\) for the lift of the common nonzero harmonic near \(h/U\). On the simultaneous two-bin accuracy event in the linked proof, set
\[
 s=\operatorname{round}(dh/U-k/V),\qquad
 X=\operatorname{round}\!\left(N(s+k/V)/d\right).
\]
Since \(dR/U+R/V<1/2\), the same unwrapping proof gives
\[
 |X-(j+\ell p)q|\le NR/(dV)+1/2\le N^{1/4}/128+1/2 .
\]
The integer \((j+\ell p)q\) has gcd exactly \(q\) with \(N\). The monic linear case of the small-root theorem, with polynomial \(X+z\) and threshold \(\beta=1/2\), lists the correction in polynomial bit work. Verify each gcd. The two-bin event has probability at least \(1-4/31\) under the comparison law. Both widths can thus be of order \(N^{3/8}\). Alternatively the rectangular choice below retains a whole first coordinate for the partial sampler. [Cohn and Heninger, Theorem 1.1](https://arxiv.org/pdf/1008.1284#page=2)

## A paid partial reading

For the concrete sampling statement assume \(\sqrt N/2\le p,q\), and take sufficiently large \(N\). With \(n=\lceil\log_2N\rceil\), put
\[
 U=2^{\lfloor(\log_2 N)/4\rfloor-4},\qquad
 V=\text{least power of two at least }1024 R^2 N^{3/4}/U .
\]
Here \(U\asymp N^{1/4}\) and \(V\asymp N^{1/2}\). Let \(h\) be any prescribed first bin and let \(K\) be a power of two dividing \(V\). The algorithm either returns a verified factor or samples \(k\bmod K\) from the zero-harmonic-inclusive comparison law conditional on \(h\), up to any numerical tolerance \(\epsilon\). Its bit cost is \(O(K\,\mathrm{poly}(n,\log(1/\epsilon)))\) in expectation. The sufficient size promise for the strip search is actually \(U-1\le N^{\beta^2}\) and \(p\ge N^\beta\) with a supplied \(\beta\). Taking \(\beta=1/2-2/n\) covers either named prime on the stated input class.

Write \(D_L(t)=L^{-1}\sum_{x=0}^{L-1}\exp(2\pi ixt)\). Summing \(|D_V(t-k/V)|^2\) over \(k\equiv a\bmod K\) gives \(|D_K((V/K)t-a/K)|^2\), by orthogonality on the omitted digits. The effective strip centers are \(B_t=d(V/K)t\), \(0\le t<K\). For each difference \(B=d(V/K)v,\ |v|<K\), apply the linear small-root theorem to \(B+r\). Check every reported root with \(|r|<U\) and return a proper gcd when present. There are \(2K-1\) calls. When none returns a factor, for all these differences
\[
 \mathbf1_{p\mid B+r}=\mathbf1_{N\mid B+r}\qquad(|r|<U).
\]
Multiples of \(N\), including zero, satisfy both indicators. There is no search over the \(U\) horizontal positions.

For a uniform harmonic modulo \(m\), the averaged product of the phase at address \(z\) and the conjugate phase at \(z'\) equals \(\mathbf1_{m\mid z-z'}\). The tested differences cover **every** pair of sites \(x+B_t,\ 0\le x<U\). Hence the entire joint padded power law for modulus \(p\) equals the public law for \(m=N\). In both laws the first bin has probability exactly \(1/U\), since \(U\le p\).

Under the public law conditional on this bin, the weight of \(j\in\mathbb Z/N\) is
\[
 (U/N)|D_U(j/N-h/U)|^2 .
\]
Sample it by rejection under an envelope centered at \(Nh/U\) on the circle. Set \(S=\lceil N/U\rceil\), give offsets of size at most \(S\) weight one, and give each bin in \(2^l S<|\text{offset}|\le 2^{l+1}S\) weight \(4^{-l}\). Use exact circular distances from the rational center and truncate the last shell at \(N/2\). The sine bound for the geometric sum makes this an envelope for the unnormalized kernel. Its total weight is \(O(S)\) and the kernel sums to \(N/U\), so expected proposals are bounded. Integer counts and dyadic weights permit sampling a shell in polynomial bit work. Conditional on this \(j\), draw the \(K\)-point kernel centered at \(K d(V/K)j/N\) in bin units, using the same envelope with unit-scale central width. Computing acceptance ratios to \(O(\log(N/\epsilon))\) bits suffices for total variation error \(O(\epsilon)\), with an absolute adjustment of the precision to meet the requested tolerance. In particular there is no \(U\)-fold rejection penalty for prescribing a rare \(h\).

## Transfer to the actual averaged reading

The relevant target chooses tables and a start, draws from the rectangle's normalized power, then conditions its **bin output** on \(h\). For \(f_0=\chi_p\,\mathbf1_{q\nmid x}\), the squared norm on the rectangle differs from \((1-1/p)(1-1/q)\) by at most \(3/U\), by inclusion-exclusion along each horizontal interval. Tilting the start law by that norm changes all event probabilities by a relative \(1+O(1/U)\). The bound persists after conditioning, including for the prescribed rare bin.

The tilted law comes from a uniform nonzero harmonic \(j\bmod p\) and an independent shift \(\ell/q\). The shift has weight \(1-1/q\) at zero and \(1/[q(q-1)]\) at each nonzero residue, by the Fourier coefficients of \(\mathbf1_{q\nmid x}\). First include \(j=0\). Since \(U\le p\), orthogonality makes the first-bin probability exactly \(1/U\) for every shift. Under that conditioning, removing \(j=0\) costs at most \(U/p\), and discarding the \(q\)-shift in the completed law costs at most \(1/q\). These comparisons also show that the first-bin probability for \(f_0\) is \(\gg1/U\).

For tables with \(t=\lceil2\log_2N\rceil\) generating bits, the mean squared error from \(f_0\) after the public rescaling is \(O(N2^{-t})\) by the [table variance calculation](short-window-frequencies-and-common-denominators.md). Since \(f_0\) has norm bounded below uniformly in the start, normalizing the two rectangle amplitude vectors costs only a constant factor in mean squared error; an arbitrary unit fallback covers zero tables. Place all table/start Fourier vectors in a direct sum weighted by square roots of their prior probabilities. Projection onto the first bin contracts the norm difference. Renormalizing this projection costs \(O(\sqrt U)\) because its reference probability is \(\gg1/U\). The induced conditional output laws therefore differ by at most \(O(\sqrt{UN2^{-t}})\). Altogether the paid sampler without a factor exit has the reference comparison error
\[
 O(U/p+1/q+1/U+\sqrt{UN2^{-t}})+\epsilon
\]
for the actual averaged conditional reading. The algorithm simulates the bin marginal and does not supply a conditional sample of the underlying private harmonic or of the random table.

## Where the guaranteed collision occurs

For this fixed geometry take \(K\) the least power of two greater than \(2\sqrt N/U\). On the balanced class \(K=\Theta(N^{1/4})\), \(K\mid V\) for large \(N\), and the smaller prime \(p_*=\min(p,q)\) is at most \(\sqrt N\). Two of the \(K\) strip centers modulo that prime have cyclic distance at most \(p_*/K<U\), by ordering them around the circle. Their ordinary difference has magnitude at least \(dV/K>U\) and at most \(dV<N-U\) for sufficiently large inputs. Consequently the corrected difference is a nonzero multiple of \(p_*\) with magnitude less than \(N\), and one of the strip searches must return a factor. This is a polynomial-power time guarantee. At \(K=L_N[1/4,O(1)]\) the algorithm can still sample the prescribed prefix or find a factor, but this spacing argument gives no factor guarantee. A way to choose or continue the informative strips within that budget remains missing.

As finite checks, with \(p=101,q=113,U=8\) and offsets \(0,19,41,64\), direct enumeration of the two complete harmonic laws gave agreement for every prescribed first bin to maximum atom discrepancy \(2.9\cdot10^{-15}\) in floating point. Adding offset 98 produces the exact witness \(98+3=101\). Exact rational checks on 576 extreme-bin and circular-wrap cases at five small moduli verified the rescaling inequality and the gcd of the theoretical corrected integer. These checks exercise the covariance and rounding identities; polynomial-time root listing uses the cited theorem.
