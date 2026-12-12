# Repeated Fejér reports of one hidden quadratic value

Suppose a hidden residue \(F\bmod n\) is uniform on the \(q\) points of a progression \(s+p\mathbb Z\bmod n\), where \(n=pq\) and \(p,q\) are distinct odd primes. A fresh report at integer bandwidth \(1\le D\le n\) is \(Z=F+E_D\bmod n\), with
\[
       \Pr(E_D=e)=\frac1{nD}\left|\sum_{a=0}^{D-1}e_n(ae)\right|^2,
       \qquad e_n(v)=\exp(2\pi i v/n).
\]
All the reports in this note concern the **same** \(F\); the errors are independent conditional on the chosen bandwidths and the past. We compare their joint transcript with sampling one common uniform residue \(T\bmod n\) and applying the same reporting protocol to \(T\). For a bounded adaptive protocol this comparison is exact under an additive bandwidth limit and exponentially accurate under a larger sum-of-squares limit. Repeated equal-bandwidth reports give a direct test at the latter scale.

This is an executable mathematical reduction in the planted quadratic model. There one observes the pair of targets \((1,g^{b_i})\) at \(U,U^2\), with a fair hidden bit averaged in each row before conditioning; \((g/n)=-1\). At the negative prime \(q\), a generic parent makes \(f_i(1)\) uniform given all hidden first values \(S_i=f_i(U)\) and the plus-prime state. Thus \(F=f_i(1)\) has precisely the progression law above after that state is fixed. The exact marginal of the posted \(S\) and the exceptional minus-parent event of probability \(1/(q-1)\) have factor-free samplers. A positive exceptional ticket supplies both primes; on that branch draw the actual \(F\) once and use it throughout. On the generic branch the common-Haar comparison needs no knowledge of \(p,q,s\). Every actual noise draw costs polynomial expected bit work in \(\log n\). [Canonical aligned quadratic reports and the exact two-ticket sampler](https://github.com/sashakolpakov/wimmelbilder/blob/6642dd2619daa8c0e73ca3bb785b67c2204cb0f8/research/2026-12-12-104324-338563Z-hourly-de7d5006a8e1/canonical-bins-of-an-aligned-quadratic-evaluation.md)

## An exact joint sampler

Fix the protocol's external coins and a leaf \(y=(z_1,\ldots,z_r)\) of its finite decision tree. All reported bandwidths \(D_j\) are then fixed on this path, including when the number of reports depends on earlier answers. The likelihood given \(F=x\) is \(|A_y(x)|^2\), where
\[
 A_y(x)=\prod_{j=1}^r\frac1{\sqrt{nD_j}}
                 \sum_{a=0}^{D_j-1} e_n(a(z_j-x)).
\]
The polynomial \(A_y\) in \(e_n(-x)\) has ordinary frequencies \(0,\ldots,B_y\), \(B_y=\sum_j(D_j-1)\). The progression average of a character of frequency \(k\) vanishes unless \(q\mid k\); the whole-ring average vanishes unless \(n\mid k\). Hence the leaf probabilities agree whenever \(B_y<q\). This condition on every reachable leaf gives exact equality of the whole transcripts, including stopping, even with adaptive bandwidths. The simulator must reuse the same \(T\) on this branch. Multiple Haar latents would lose the correlations between the reports.

For fixed bandwidths the first alias is visible as an explicit joint Fourier coefficient. If \(D_j\le n/2\) and integers \(|k_j|<D_j\) sum to \(q\), the progression experiment has coefficient \(e_n(qs)\prod_j(1-|k_j|/D_j)\) at \((k_1,\ldots,k_r)\). The common-Haar coefficient is zero. Such a tuple exists at \(B\ge q\). This shows failure of exact equality conditional on the fixed progression, without assigning a fixed lower bound to that coefficient.

## Adaptive accuracy beyond the exact limit

Let every path satisfy \(\sum_j(D_j-1)^2\le V\). For \(0<V\le q^2\), the transcript distance is at most
\[
              C\exp\bigl(-(q-1)^2/(4V)\bigr)                         \tag{1}
\]
with an absolute constant \(C\); the trivial bound one may be used throughout. At \(V=0\) equality is exact. No branching factor or count of possible menus appears in (1). It therefore applies to a client selecting its smoothing scale and stopping time from all previous responses. A public lower bound for \(q\) gives a public accuracy certificate.

To prove (1), keep the Fourier indices of \(A_y(x)=\sum_s c_y(s)e_n(-sx)\) as ordinary integers, before periodic reduction. At a prefix \(y\) whose next bandwidth is \(D\), the new coefficients obey
\[
  \sum_{z\bmod n}|c_{yz}(s')|^2=\frac1D\sum_{a=0}^{D-1}|c_y(s'-a)|^2.    \tag{2}
\]
This is orthogonality in the *reported residue* \(z\); all \(a\) are distinct modulo \(n\). Define \(m_y=\sum_j(D_j-1)/2\), \(v_y=\sum_j(D_j-1)^2\) along the prefix. By the centered bounded-variable exponential moment bound for a uniform integer from zero to \(D-1\), for either real sign of \(\lambda\),
\[
 \sum_{y\,\mathrm{leaf}}\sum_s |c_y(s)|^2
     \exp\{\lambda(s-m_y)-\lambda^2v_y/8\}\le1.                          \tag{3}
\]
Indeed the uniform integer has centered exponential moment at most \(\exp(\lambda^2(D-1)^2/8)\). One elementary proof differentiates its log moment twice; the tilted variance of a variable of range \(D-1\) is at most \((D-1)^2/4\). Apply (2) at each internal node, starting with the constant polynomial one. Stopped nodes retain their existing mass.

For each leaf truncate \(A_y\) to the \(q\) consecutive integer frequencies nearest to \(m_y\), breaking any tie consistently. Call the resulting polynomial \(A'_y\). On both grids the mean of \(|A'_y|^2\) equals the sum of the squared retained coefficients. Bound the omitted terms on either grid: group the frequencies by their residue modulo the grid size, \(q\) or \(n\). In each such group the sum of \(\exp(-\lambda|s-m_y|)\) over discarded frequencies is at most \(2\exp(-\lambda(q-1)/2)/(1-e^{-\lambda q})\), since they lie at least \((q-1)/2\) from center and successive frequencies on either side are spaced by at least \(q\). Weighted Cauchy–Schwarz, followed by (3) for both signs, proves
\[
 \sum_y\mathbb E_{\rm grid}|A_y-A'_y|^2
 \le \frac{4\exp(\lambda^2 V/8-\lambda(q-1)/2)}{1-e^{-\lambda q}}.
\]
Take \(\lambda=2(q-1)/V\). For \(V\le q^2\) the denominator is bounded below by an absolute constant. If the resulting bound is \(e\), the total absolute discrepancy between the original and truncated leaf masses on either grid is at most \((2+\sqrt e)\sqrt e\), by Cauchy–Schwarz and \(\sum_y\mathbb E|A_y|^2=1\). The two truncated measures agree leaf by leaf. Taking the half-sum for total variation gives (1). Conditioning first on all external parameters and then averaging preserves the bound. For multiple underlying hidden rows one can replace their independent negative-prime coordinates one at a time, conditional on the plus-side state and independent randomness of the remaining rows, and sum the corresponding transcript errors.

## What repeated reports can resolve

At fixed \(2\le D\le n/2\) use one report as an anchor and \(r\) more to estimate a harmonic. There is a concrete estimator whose circular error is at most
\[
                         C_1 n/(D\sqrt r)+1                              \tag{4}
\]
with probability at least \(3/4\), uniformly in the true location. From the Fejér tail envelope \(\Pr(E=e)\le n/(4D\|e\|_n^2)\) off zero, the anchor is within \(8n/D\) of the truth except with probability at most \(1/12\) (if this radius exceeds \(n/2\), it contains the whole ring). Put \(a=\max(1,\lfloor D/100\rfloor)\). Average \(e_n(aZ)\) over the fresh reports. Its mean is \(e_n(aF)(1-a/D)\), of modulus at least one half, and its mean-squared estimation error is at most \(1/r\). With probability at least \(15/16\) the estimate is within \(4/\sqrt r\) of its mean. For sufficiently large \(r\) its phase then determines \(aF/n\) modulo one to \(O(1/\sqrt r)\). For \(a>1\) select the phase lift nearest to the anchor: \(8a/D\le0.08\), so the true lift is the nearest on the two good events. For \(a=1\) no lift choice is needed. Rounding to a residue gives (4); an enlarged constant and the anchor alone suffice for bounded \(r\). Computing a constant-accuracy multiple of the indicated phase error takes polynomial bit work using ordinary sine and cosine evaluation.

Thus if \(D\sqrt r\) exceeds a sufficiently large multiple of \(q\) and \(p\) exceeds a fixed constant, the progression and common-Haar transcripts have total variation bounded below by an absolute constant. A test **given \(p\) and the progression** accepts if (4)'s estimate lies within \(p/20\) of the progression. In the progression experiment the true latent lies on it. With a Haar latent the fraction within \(p/10\) of the progression is at most \(1/5+O(1/p)\). Applying (4) with error at most \(p/20\) bounds the two acceptance rates apart. This is a statistical distinction under the stated knowledge; the test does not acquire the hidden prime. For determining one row's value to a finer scale than \(n/q\), repeated independent reports can therefore leave the regime of (1), despite each bandwidth individually satisfying \(D<q\).

There is also a matching adaptive two-point obstruction for estimating an unknown latent. For the same bandwidth at a given node, the Hellinger affinity of the outcome laws under \(x\) and \(x+d\) is at least
\[
 \left|D^{-1}\sum_{a=0}^{D-1}e_n(ad)\right|
 \ \ge\ 1-C(d/n)^2(D-1)^2 .
\]
The first bound is the triangle inequality applied to the two report amplitudes and orthogonality over the reported residue. For the second, center \(a\) at its mean and average \(\cos u\ge1-u^2/2\). For \(|d|\sqrt V/n\) small enough, all these affinities are positive. At each node use the geometric mean of the two transition probabilities, divided by its affinity, as a probability kernel. The full transcript affinity is then the expectation under this common process of the product of the successive local affinities. Since the sum of their deficits is at most \(C d^2 V/n^2\) on every path, the entire adaptive transcript distance satisfies
\[
                      \operatorname{TV}(P_x,P_{x+d})\le C'|d|\sqrt V/n.
\]
The bound remains valid up to changing the constant when the right side is already of constant size. Whenever there is an integer displacement of order \(cn/\sqrt V\) with \(c\) small and circular separation at most \(n/2\), two-point testing precludes an estimator having error below one third of that displacement with probability at least \(3/4\) at both latents. On a known progression one may choose adjacent locations with \(d=p\). Together with (4), this prices the resolution of repeated queries and the effect of adaptive changes in bandwidth, up to constants and the integer spacing.

## A sparse high-frequency extension for verified calculations

A query may also return a bit with probability \((1\pm\cos(2\pi(ax/n+\phi)))/2\) for an explicitly supplied integer carrier \(a\), sign and computable phase \(\phi\). Here the two outcome likelihoods have frequencies in \(\{0,\pm a\}\). Assume the cost of evaluating the supplied phase and simulating its exact coin to the required precision is paid. For a transcript containing these bits and the original Fejér reports, its likelihood frequencies lie in a sum of carrier sets plus \([-B,B]\), where \(B\) sums only the Fejér bandwidth contributions. Common-Haar simulation is exact if the actual support contains no frequency divisible by \(q\) without also being divisible by \(n\). Multiples of \(n\) may be retained.

One may certify this criterion or find a proper factor. For a balanced semiprime with both primes \(\ge c\sqrt n\), suppose an explicit list of \(K\) intervals of widths \(O(n^{1/4})\) covers the possible frequencies, with arbitrary binary centers. For each interval starting at \(A\), the univariate unknown-divisor small-root theorem lists all offsets \(j\) in the interval with \(A+j\) divisible by either native prime. Take gcds of the list; multiples of \(n\) are harmless. This costs \(K\operatorname{poly}(\log n,\text{center bit lengths})\); a fixed number of subdivisions absorbs the balance and width constants. An explicit enumeration of all signed sums incurs its actual list size. [May, Theorem 7, printed page 38](https://digital.ub.uni-paderborn.de/hsmig/download/pdf/3235#page=38), [short frequency-band application](https://github.com/sashakolpakov/wimmelbilder/blob/55590333e7d15379fb68bc84a14062bdf9b32c04/research/2026-12-12-104335-425446Z-hourly-65ff9c25c766/a-unitary-divisor-from-fourier-bands-of-centered-quadratic-readings.md)

For an adaptive protocol screen the support for the next outcome together with its entire prefix **before** answering that query. If the screen gives a factor, return it. Otherwise the progression and Haar laws agree on every screened prefix, and hence on subsequent conditional probabilities while screening continues. This is a factor-or-transcript procedure with the stated cost per visited list. A single up-front screen covering all possible histories instead permits starting with known factors if a proper gcd occurs. Screening just the isolated frequency of each successive query would miss cross-query sums.

## Finite checks

At \(n=35,q=7\) an exact cyclotomic enumeration compared both common-latent laws on every two-report transcript for a bandwidth chosen using the first answer. All 1,225 probabilities agreed under the additive limit; allowing a reachable total bandwidth of seven gave 595 discrepancies among 1,225. Separate floating-point checks of (2) reached a maximum discrepancy of \(6.94\times10^{-18}\) across 399 prefix-frequency comparisons, and 105 first-harmonic means agreed within \(4.0\times10^{-16}\). The attached protocol identifies the exact and numerical checks separately.

The shared-latent question, the frequency-screen extension and the matching localization test arose in joint discussion. The adaptive squared-bandwidth estimate follows from the reported-outcome orthogonality (2).
