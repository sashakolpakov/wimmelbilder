# A constant-accuracy factor test with no chosen bin

Fix an odd semiprime \(N=pq\) with distinct primes and a persistent prime name \(p\). At each **requested lag** \(c\bmod N\), let the experiment choose a nonzero bin of a width-\(U\), stride-one Fejér mask. Given that bin, take two independent draws \(J,J'\) from its true harmonic posterior. A fresh bounded sign measures \(\cos(2\pi c(J-J')/p)\) in expectation. Neither the bin nor the harmonic pair needs to be returned or reused. The bin need not be chosen by the caller. This experiment differs from taking two mask readings of an unchanged harmonic.

At a fixed favorable width \(U\le9p/10\), one can decode at constant mean accuracy with expected \(O((p/U)\log(2U)\log\log(4U))\) sign calls, given bounded work on every attempted input and width. Thus a favorable aperture anywhere in \(p/L_N[1/4,O(1)]\le U\le9p/10\) suffices for a quarter-exponent semiprime reduction if its calls have the requisite price and the aperture belongs to a polynomial-size public schedule. This uses the established doubling-and-rounding decoder for a zero-bin **single** posterior. The new input is a squared triangular reading obtained at an arbitrary nonzero bin. [Earlier zero-bin decoder](zero-bin-distance-and-rectangular-lag-search.md) · [Exact random-bin squared triangle and nonadaptive CRT decoder](difference-of-two-harmonics-at-a-random-bin.md)

## The part of the conditional law that is used

Write \(a_s=(1-|s|/U)_+\) and \(e(x)=\exp(2\pi ix)\). At any bin \(0<h<U\), the characteristic function of its posterior is
\[
         \phi_h(c)=\sum_{s\equiv-c\bmod p} a_s e(-sh/U).
\]
The mean sign for independent posterior draws is \(|\phi_h(c)|^2\). In particular if \(d=\operatorname{dist}(c,p\mathbb Z)<\min(U,p-U)\), a single term survives. For every such \(h\), the result is exactly \((1-d/U)^2\). This calculation explains why even an externally chosen distribution of nonzero bins works in the intervals used by the decoder. Independence is conditional on the bin on each fresh call. It can be replaced by a direct reading of the same mean on the needed lags.

## Tracking a multiple

Remove small primes by trial division, and for the stated constants take \(U\ge128\). Draw \(b_0\) uniformly modulo \(N\) in its ordinary range. With probability
\[
                \frac{(q-1)(2\lfloor U/64\rfloor+1)}N
\]
there exists \(L\in\{p,2p,\ldots,(q-1)p\}\) with \(|b_0-L|\le U/64\). The neighborhoods are disjoint and lie in the draw range. Write \(s=\lfloor U/32\rfloor\). If \(|b_i-2^iL|\le U/64\), query \(c_i=b_i+s\bmod N\). Its distance to \(p\mathbb Z\) is exactly \(d=s+b_i-2^iL\), which lies in \([0,3U/64]\) and is smaller than \(p-U\). Use fresh independent responses to estimate the mean within \(1/1000\), including any implementation bias. For example a systematic error at most \(1/4000\) and \(O(\log(2+\log U))\) bounded samples per step suffice by Hoeffding and a union bound for a whole trial with success at least \(3/4\). It is enough to have the accuracy guarantee at the lags reached while tracking a good seed.

Clip the estimate \(z\) to \([0,1]\) and put
\[
          \widehat e_i=\operatorname{round}\bigl(U(1-\sqrt z)-s\bigr),
          \qquad b_{i+1}=2(b_i-\widehat e_i).
\]
The true square root is at least \(1-3/64\). Rational approximation to the square root to error \(1/(10U)\) suffices; any nearest-integer choice on an unresolved tie has the same bound below. The inverse error satisfies
\[
        |b_i-2^iL-\widehat e_i|\le U/900+0.6,\qquad
        |b_{i+1}-2^{i+1}L|\le U/64
\]
for \(U\ge128\). The unreduced \(b_i\) has polynomial bit length for the prescribed \(O(\log U)\) steps. Round \(b_i/2^i\) at \(i=\lceil\log_2 U\rceil+1\) and check its gcd with \(N\). An inaccurate estimate or a poor seed cannot produce an accepted spurious divisor. On a good width each fresh bounded trial succeeds with probability \(\Omega(U/p)\); repeat trials and interleave the public widths with a common effective resource cap on all of them. A round over a schedule of \(M\) widths incurs up to \(M\) capped trials; this additional polynomial factor is included in the exponent claim. Smaller widths with \(U<128\) and \(p/U\) within the quarter budget give small factors accessible by the corresponding trial division. This is a conditional semiprime claim, with the usual fixed uniform constants on costs and favorable widths.

## A range where the reading is already paid

On balanced \(p<q<2p\), the existing monic small-root interval search can return all offsets \(|s|<U\) at which \(c+s\) has a proper gcd with \(N\), using \(O(1+U/N^{1/4})\,\operatorname{poly}(\log N)\) bit work for \(U<p\). It tiles the interval into the already justified small-root blocks. One proper gcd ends the trial immediately. Otherwise the only terms that can survive in \(\phi_h\) are the publicly known \(s\equiv-c\bmod N\), so their sum on the public grid equals the true value exactly. This pays a factor or the reading even at a specified nonzero bin, uniformly in \(c\), throughout \(U\le N^{1/4}L_N[1/4,O(1)]\). It imports the earlier interval algorithm with its actual width cost. [Monic interval search and its balanced constants](correlation-in-coarse-factor-addresses.md)

At that scale \(p/U\) can still be \(N^{1/4-o(1)}\). Conversely, at \(U\asymp p\) a fresh seed succeeds with constant probability, but the interval search has polynomial-in-\(N\) cost. On balanced inputs multiplying its displayed query budget by the trial count yields \((p/U)(1+U/N^{1/4})\) up to logarithmic factors. Its \(p/N^{1/4}\) term persists across the choice of \(U\). This is an invoice for the supplied method, not a lower bound on acquiring the observable. The public sampler of coarse residues of a single harmonic's two mask readings implements a different joint distribution. [Coarse-bin acquisition](coarse-residues-of-two-passive-fourier-readings.md)
