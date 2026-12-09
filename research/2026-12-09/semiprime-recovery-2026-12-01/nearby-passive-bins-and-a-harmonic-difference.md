# Recovering a factor from difference readings at nearby passive bins

Let \(N=pq\) for distinct odd primes, with \(p\) fixed by the naming descriptor. Let \(2\le U\le p\) and \(R=p/U\). In a single stride-one Fejér experiment the likelihood of \(h\) at a nonzero harmonic \(j/p\) is \(|D_U(j/p-h/U)|^2\), with \(D_U(x)=U^{-1}\sum_{a=0}^{U-1}\exp(2\pi iax)\). After admission of a nonzero label, \(h\) is uniform on \(1,\dots,U-1\) and its posterior is
\[
              \pi_h(j)=R^{-1}|D_U(j/p-h/U)|^2 .
\]
This includes \(U=p\), when the posterior is a point mass and the width itself gives a proper gcd. [Single-bin law](postselected-fourier-readings-at-a-prescribed-bin.md)

## A sufficient joint measurement

Consider **any coupling** of two copies \((H_1,J_1),(H_2,J_2)\) of this admitted experiment. Only the two individual joint marginals just specified are required. Use circular distances \(\|\,\cdot\,\|_U,\|\,\cdot\,\|_p\) in grid units. Assume the coupling has
\[
 \Pr\{4T\le\|H_2-H_1\|_U\le W\}\ge\rho,\qquad
 0<\rho\le1,\quad T=\lceil 8/\rho\rceil,\quad W\ge4T.             \tag{1}
\]
The coupling can locate the pair anywhere on the circle. Public upper bounds \(R\le E\), \(W\), and the lower bound \(\rho\) are used to price the decoder. Let \(D=J_2-J_1\bmod p\), and fix this one coupling across all queried lags.

Suppose there is a classical bounded reading at a **requested integer lag** \(c\bmod N\) with mean close to \(g(c)=\mathbb E\cos(2\pi cD/p)\). Each call uses fresh randomness. The address pair, the harmonics and the difference can all remain hidden. Set \(K=\lceil E(W+2T)\rceil\). If the mean absolute error of the effective mean function, averaged over uniform requested lags, is at most \(\rho/(8K)\), the existing significant-Fourier-coefficient decoder finds a verified proper factor in \(\operatorname{poly}(\log N,K/\rho)\) calls and additional bit work. Thus \(E,W,\rho^{-1}\le L_N[1/4,O(1)]\) preserve the exponent if the calls also have that expected price. This is a semiprime reduction with an acquisition hypothesis on the difference reading.

To prove it, put \(d_j=\|j-ph/U\|_p\). The geometric sum gives
\[
             \pi_h(j)\le\min(1/R,R/(4d_j^2)),
 \qquad
             \Pr(d_j>RT\mid h)\le R/[2(\lfloor RT\rfloor-1)]
                                     \le 1/[2(T-2)] .
\]
There are at most two sites in each circular shell of unit thickness (take half-open intervals); the integral bound on the inverse squares gives the displayed tail. The two marginal tails together have probability at most \(1/(T-2)\le\rho/2\), including after averaging over their labels. No conditioning on (1) is used in this subtraction. On the remainder of the event (1), the circular triangle inequalities give
\[
         2RT\ \le\ \|D\|_p\ \le\ R(W+2T).
\]
Hence some integer \(1\le t\le\min(K,(p-1)/2)\) has \(\Pr(\|D\|_p=t)\ge\rho/(2K)\). The normalized Fourier coefficient of \(g\) at \(qt\bmod N\) is exactly half this probability. All contributions have the same sign there; the rest of the distribution is unrestricted. That coefficient still has magnitude at least \(\rho/(8K)\) under the stated mean error. Also \(\gcd(qt,N)=q\). Apply the existing interval-energy algorithm with a slightly smaller threshold, independent answers at its two correlated lags, and its usual bounded list and verification. If only an expected cost at uniform lags is available, a known bound can be used for a timeout, reserving a portion of the error margin as in the earlier decoder. [Significant coefficients from bounded readings](labeled-fejer-readings-for-semiprimes.md#locating-the-frequency-from-labeled-pairs)

For example, for large \(U\) an exogenous separation of 32 bin positions satisfies (1) with \(\rho=1,T=8,W=32\). A joint choice on the nonzero label set can preserve its uniform marginals by cycling through \(1,\dots,U-1\) by 32 positions; the physical circular separations are then 32 and 33 for \(U\) sufficiently large. Use \(W=33\) for this implementation. Merely arranging the **visible labels** in that way leaves the accompanying difference reading to be implemented. Conversely, the two posterior harmonics can be dependent to any degree if both admitted marginals and (1) really hold.

One implementation of a difference probe, given the appropriate harmonic access, is to choose a fair common phase in \(\{0,1/4\}\) turns and take twice the product of two conditionally independent sign readings with means \(\cos(2\pi(cJ_i/p+\phi))\). Averaging the phase gives the cosine of the difference exactly, and the output has absolute value at most two. The location and harmonic coupling must be independent of the choice of phase and lag. Correlated sign errors that preserve only the separate means do not establish the product identity.

## What passive matching costs

If two banks contain independent admitted addresses, a pair at distance at most \(W\) occurs with probability at most \((2W+1)/(U-1)\) per cross pair. With \(m\) entries per bank, a union bound gives \(m^2(2W+1)/(U-1)\) for **any** such pair. This accounts even for choosing the best pair after looking at both banks. On balanced semiprimes with \(U\asymp\sqrt N\) and \(W,m\le L_N[1/4,O(1)]\), that probability is \(N^{-1/2+o(1)}\). The nearby-bin reduction therefore needs extra dependence relative to this matching method. The earlier method matched an exact gap between two independent terminal-sign records. [Exact-gap matching cost](fixed-bin-factor-bit-readings.md#two-translated-bin-readings-suffice-at-a-random-address)

In the single-harmonic repeat experiment, \(J_1=J_2\) identically. Its difference probe is identically one, and the marginal tail bound shows why well-separated binned outputs of that experiment cannot also satisfy (1). In the separate same-bin, independent-reset experiment, (1) fails but the posterior variance yields an exact squared-triangle formula. That formula admits a different decoder. [One-harmonic repeat](repeating-the-same-fourier-mask-at-a-labeled-bin.md) · [Two independent posterior harmonics](difference-of-two-harmonics-at-a-random-bin.md)

The public coarse simulator can return low residues of two measured bins, even at extremely large apertures, within a prescribed distributional error or with a factor. Its output guarantee concerns the coarse readout. It supplies no common hidden-grid law for a further chosen-lag probe. [Acquired coarse simulations](coarse-residues-of-two-passive-fourier-readings.md)
