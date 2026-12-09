# Mean modal concentration and critical-temperature doubling

Fix a known constant \(R\ge1\). Let \(n=pq\), with distinct odd primes \(p\le q\le Rp\), and \(L=\lceil\log_2(2n)\rceil\). At a written unit low \(u\bmod n\), put
\[
 F_n(U)=\sum_{z^2=1\ (n^2)}e_{n^2}(Uz),\qquad
 a_u(i)=|F_n(u+ni)|^2/16,\qquad
 \pi_{m,u}(i)=a_u(i)^m/Z_{m,u}.
 \tag{1}
\]
Here \(m\) is a binary positive integer, \(0\le a_u(i)\le1\), and \(Z_{m,u}=\sum_i a_u(i)^m\). Draw an independent uniform tangent \(t\bmod n\), and retain the record
\[
              V=(A=[i+t]_n,\ \beta=1_I(t)),\qquad
              I=\{0,\ldots,(n-1)/2\}.                              \tag{2}
\]
This is the actual fixed-axis conic experiment after full-pair equality at the prescribed low. [Axis realization and half-bin score](one-half-bin-of-an-undoubled-concentrated-normal.md)

The averaged-address factoring receiver already works at \(m\ge100(R+1)n\). It does not need the stronger \(n^3L\) power used for concentration at every low. Moreover, up to a fixed multiple of this smaller power, the known absolute envelope \(16\) gives a constant acceptance probability for temperature doubling. Combining this with the acquired intermediate sampler leaves \(O_R(\log L)\) conditional acceptance steps. The conditional coins defined below remain an additional operation; this manuscript does not supply them or establish the all-input quarter-scale goal. Its input promise is the displayed balanced distinct-semiprime promise.

## Concentration averaged over unit lows

For \(D\in\{p,q\}\), write \(P=n/D\), let \(r_D\) be the least signed residue of \(2P^{-2}u\bmod D\), and set \(\eta_D=r_D/D\). The two independent local coordinates \(x_D\), on \(|x_D|\le(D-1)/2\), have relative weights
\[
 w_D(x)=
 \left[\frac{\cos(\pi(x+\eta_D)/D)}
 {\cos(\pi\eta_D/D)}\right]^{2m},\qquad w_D(0)=1.
 \tag{3}
\]
The global mode \(i_*(u)\) is precisely \(x_p=x_q=0\). These are coordinates for the proof; the factors and \(r_D\) are not computed. [Exact local change and binary-power sampler](equality-powers-of-centered-digits-and-physical-differences.md)

Write \(\alpha=m/D^2\). Integrating \(\tan z\ge z\) between the absolute arguments of the cosines gives, for \(x\ne0\),
\[
       w_D(x)\le
       \exp[-\pi^2\alpha(x^2+2x\eta_D)].                             \tag{4}
\]
Every noncentral coordinate has \(|x+\eta_D|\ge|\eta_D|\), so this comparison applies on both sides. At uniform unit \(u\), the residue \(r_D\) is uniform over the nonzero centered residues modulo the prime \(D\). First average the two \(x=\pm1\) bounds over all \(D\) centered residues. The sum of their averages is exactly
\[
 \frac{1-e^{-2\pi^2\alpha}}{D\sinh(\pi^2\alpha/D)}
                   \le\frac1{\pi^2\alpha}.                         \tag{5}
\]
Restricting to nonzero residues increases this upper bound by at most \(D/(D-1)\le3/2\). For \(|x|\ge2\), (4) is bounded by \(\exp[-\pi^2\alpha(x^2-|x|)]\), independently of the low. When \(\alpha\ge1\),
\[
 2\sum_{k\ge2}e^{-\pi^2\alpha(k^2-k)}
 \le \frac{2e^{-2\pi^2\alpha}}{1-e^{-4\pi^2\alpha}}
 <\frac1{2\alpha}.                                                 \tag{6}
\]
The local relative normalizer is at least one. Equations (5) and (6) therefore imply
\[
 \mathbb E_{u\ {\rm unit}}\Pr_{\pi_{m,u}}(x_D\ne0)
       \le \frac{D^2}{m},\qquad m\ge D^2.
 \tag{7}
\]
If \(D=3\), missing sites in the displayed infinite tails only decrease the bound. A union bound over the two coordinates yields
\[
 \mathbb E_{u\ {\rm unit}}\Pr_{\pi_{m,u}}(i\ne i_*(u))
       \le\frac{p^2+q^2}{m},\qquad m\ge q^2.                        \tag{8}
\]
Since \(p^2+q^2=n(p/q+q/p)\le(R+1)n\), any \(m\ge C_Rn\), where \(C_R=100(R+1)\), makes this mean error at most \(1/100\). This bound is for each fixed balanced input; it averages only its unit lows.

The half-bin score from (2) is
\[
 X(u)=\frac12\Re\!\left(
       \frac{\beta e_n(-A)}{\widehat{1_I}(1)}\right),\qquad
 |\widehat{1_I}(1)|\ge1/4.
 \tag{9}
\]
Its conditional mean is \(\tfrac12\mathbb E_{\pi_{m,u}}\cos(2\pi i/n)\), and \(|X|\le2\). Replacing the sampled \(i\) by its mode changes this mean in averaged absolute value by at most the left side of (8). After trial division through 1000, the modal cosine differs uniformly from the centered-remainder parity by the small angular error proved in the half-bin source. Zero-filling nonunit addresses, and rounding (9) to \(10^{-3}\), still leaves normalized \(L^1\) error less than \(1/50\) from half that parity. Its four factor-recovering Fourier coefficients consequently remain above \(1/8\).

The bounded-score uniform-address search therefore factors the promised input with polynomial expected overhead from (2) at any public \(m\ge C_Rn\), provided its expected cost is bounded averaged over uniform unit lows. The verification is the same inverse-frequency test giving \(\pm(p+q)\) or \(\pm(p-q)\). This uses fresh conditional replies at written addresses, not passive records whose addresses cannot be chosen. [Four-frequency receiver and address accounting](one-half-bin-of-an-undoubled-concentrated-normal.md) [Bounded-score search](mixed-fourier-frequencies-from-uniform-address-scores.md)

## A known envelope throughout the required temperature range

Let \(a_*=a_u(i_*)\). At the two local maximizing coordinates,
\[
 -\log a_*
 \le\frac{\pi^2}{2}(p^{-2}+q^{-2}).
 \tag{10}
\]
Indeed the two cosine arguments have absolute values at most \(\pi/(2D)\le\pi/6\), and \(-\log\cos z\le z^2\) there. For \(m\le2C_Rn\), (10) gives
\[
                  a_*^m\ge e^{-\pi^2 C_R(R+1)}.                    \tag{11}
\]
This is a positive constant depending only on the fixed balance promise.

The shifted-cosine envelope bounds, uniformly in the shift, give absolute constants \(c,C>0\) such that the local relative normalizer satisfies
\[
 c\max(1,D/\sqrt m)\le Z^{\rm rel}_{D,m}
                \le C\max(1,D/\sqrt m).
 \tag{12}
\]
The lower bound uses the central interval of width \(D/\sqrt m\), or the maximizing site when that width is bounded. The upper bound follows from (4), keeping the three sites \(0,\pm1\) and summing the Gaussian tail. These are also the bounds used by the exact local sampler. [Local envelope and normalization](equality-powers-of-centered-digits-and-physical-differences.md)

Independence and (12) imply
\[
 \mathbb E_{i\sim\pi_{m,u}} a_u(i)^m
   =\frac{Z_{2m,u}}{Z_{m,u}}
   =a_*^m\prod_{D=p,q}
          \frac{Z^{\rm rel}_{D,2m}}{Z^{\rm rel}_{D,m}}
   \ge \kappa_R>0,\qquad m\le2C_Rn.                                \tag{13}
\]
One may take \(\kappa_R=(c/C)^2 e^{-\pi^2 C_R(R+1)}/2\). The bound is uniform at every unit low. Thus the reweighting coin \(a_u(i)^m\) uses the known envelope \(16\) and has constant overall acceptance on this range. No value of \(a_*\) is needed by such a coin. At much larger powers this particular absolute envelope can have extremely small acceptance; (13) does not extend it to arbitrary binary powers.

## The exact remaining conditional operation

For a retained record \(V=(A,\beta)\), define
\[
 \mathcal I_V=\{i\bmod n:1_I([A-i]_n)=\beta\},\qquad
 Q_{m,u}(V)=
 \frac{\sum_{i\in\mathcal I_V}a_u(i)^{2m}}
      {\sum_{i\in\mathcal I_V}a_u(i)^m}.                             \tag{14}
\]
The denominator is positive on every record that occurs. A fresh Bernoulli coin with mean (14), conditional on the supplied record, is exactly the desired acceptance coin. If a record with the true \(m\)-law is accepted with this probability, its output law is the true \(2m\)-law: multiplication cancels the denominator in (14), and the total acceptance is \(Z_{2m,u}/Z_{m,u}\).

Given factors, this coin has polynomial *mean* cost over actual records without a lower bound for every interval mass. Hold \(A\) fixed, draw the full normal from \(\pi_{m,u}\) until its bin equals \(\beta\), and then flip \(a_u(i)^m\) using guarded logarithms. Averaging the first rejection cost over the actual two bins at that \(A\) gives at most two full-normal draws. The known-factor binary-power sampler and coin arithmetic pay each draw. This does not acquire the coin when the factors are hidden.

Take \(b=L\), \(a=2\), and \(m_0=\lfloor n/[24(L+6)]\rfloor\). If \(m_0<L+6\), then \(n=O(L^2)\) and trial division costs polynomial work. Otherwise the finite-denominator source's hypotheses hold. Use its two bins, translate the returned \(A\) by \(-\lfloor n/2\rfloor\), and take \(\beta=1\) exactly for its larger bin. This translates the hidden tangent by the same amount and maps that bin to \(I\). It therefore exactly samples (2) at \(m_0\) in polynomial expected bit work for every written \(u\). [Acquired finite-denominator joint sampler](small-denominator-joint-digits-from-finite-grid-residue-fairness.md)

Double successively, \(m_j=2^jm_0\), stopping at the first \(m_J\ge C_Rn\). Then \(J=O_R(\log L)\) and \(m_J<2C_Rn\). Suppose (14) were available at every one of these stages, with fresh randomness and expected cost at most \(T(n)\), averaged over uniform unit \(u\) and the actual \(m_j\)-record at that low. Recursive rejection using (13) would give the terminal record in
\[
                         \operatorname{poly}_R(L)(1+T(n))          \tag{15}
\]
expected work averaged over uniform units. To check the accounting, at a fixed \(u\) each trial consists of one exact previous-stage record and one conditional coin. Independent retries cost their mean trial work divided by their acceptance probability. Applying the uniform bound \(\kappa_R\) and then averaging over \(u\) bounds the recursion by \(\kappa_R^{-J}\) times the sum of the stage costs. This is polynomial in \(L\) for fixed \(R\). Correlation between a trial's work and its acceptance does not change this renewal identity.

Combining (15) with (8) and (9) gives verified balanced-semiprime factoring. Thus an actual quarter-scale supplier for the conditional coins would preserve that scale, without raising the modulus or passing through the uniformly concentrated \(n^3L\) regime. Formula (14) names the missing positive interval-ratio calculation. Neither the elementary marginals of (2), an independent resampling of its hidden normal, nor collision tests that retain a different smoothing kernel have been substituted for it.
