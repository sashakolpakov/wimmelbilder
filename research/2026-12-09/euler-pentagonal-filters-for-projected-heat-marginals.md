# Euler's pentagonal series as a test for projected heat marginals

Suppose \(H\asymp\sqrt N\) and \(H\to\infty\). The physical divisor coefficients are \(a_j=\sigma_1(N+jH)\) for all \(j\in\mathbb Z\) with \(N+jH>0\). A heat measurement multiplies \(a_j\) by a function of \(j\) and sums. Among the available measurements are a congruence restriction on \(j\), a rational phase, and a Gaussian average over physical offsets. This note gives a single integral perturbation that all measurements in a specified range see only at exponentially small absolute scale. A family of dilations then bounds the actual divisor mass for filters that isolate the center by controlling absolute leakage.

## Measurements and parameters

Take \(S\ge 10+\log(2N)\), \(S=H^{o(1)}\). A basic coefficient as a function of \(j\ge0\) is
\[
 T(j)=1_{j\equiv r\bmod k}\ j^a e^{-vj}e(j\theta)
       \prod_{i=1}^{h}g_{W_i}(j),\qquad e(x)=e^{2\pi i x},
 \quad
 g_W(j)=\frac{\sum_{s\ {\rm odd}}e^{-s^2/(2W^2)}e(js/(2H))}
                  {\sum_{s\ {\rm odd}}e^{-s^2/(2W^2)}} .
\]
Here \(1\le k\le S,\ 0\le a\le S\) is an integer, \(0^0=1,\ 0\le h\le2,\ 1\le W_i\le S\), and \(1/(HS)\le v\le S/H\). Assume \(\|\theta-a_0/c\|\le S/H\) for some integers \(a_0,c,\ 1\le c\le S\), where the distance is taken modulo one. Allow any complex linear combination \(F\) of such measurements whose coefficients have total absolute sum at most \(e^S\), with \(F(0)=1\). Finite measures of that total variation may replace a finite list wherever the integrands are measurable. These are bounds on measurement functions. An actual source for a product of measurements at the same \(j\) is an additional algorithmic requirement. [Projected heat and physical half-row formulas](physical-divisor-subtraction-and-squared-cusp-readings.md)

## A perturbation with integer coefficients

Let \(P(t)=t(3t-1)/2\). Define \(h_{P(t)}=(-1)^t\) for \(t\in\mathbb Z\) and \(h_j=0\) otherwise. The index map is injective and nonnegative, with \(h_0=1\). Euler's pentagonal number theorem identifies its generating series with \(f(z)=\prod_{n\ge1}(1-z^n)\) for \(|z|<1\). [NIST DLMF, equations 27.14.2–5](https://dlmf.nist.gov/27.14#E4)

For \(\tau=\beta+iy,\ y>0\), and a reduced rational \(A/C\), choose a matrix of determinant one with bottom row \((C,-A)\). The image has imaginary part \(Y=y/|C\tau-A|^2\). Since \(f(e(\tau))=e(-\tau/24)\eta(\tau)\), the Dedekind eta transformation gives, whenever \(Y\ge1\),
\[
 |f(e(\tau))|\le 2\,e^{\pi y/12}|C\tau-A|^{-1/2}e^{-\pi Y/12}.        \tag{1}
\]
Indeed the transformed product has modulus at most \(\exp(\sum_{n\ge1}e^{-2\pi nY})<2\). The transformation multiplier has modulus one. [NIST DLMF, equations 23.18.5–6](https://dlmf.nist.gov/23.18#E5)

The single sequence \(h_j\), extended as zero at \(j<0\), satisfies
\[
                    \left|\sum_{j\ge0}h_j F(j)\right|
                         \le \exp(-H^{1/2-o(1)}).                         \tag{2}
\]
To prove this, expand the indicator in \(k\) additive characters, of total coefficient norm one, so the new rational part has denominator at most \(S^2\). In each Gaussian average first keep \(|s|\le H^{1/4}\). At fixed retained offsets the difference of the frequency from this rational is \(O(S/H+H^{-3/4})\). To handle the factor \(j^a\) replace \(v\) by a complex variable \(w\) on a disk of radius \(1/(4HS)\) about \(v\) and apply Cauchy's derivative estimate to the unmarked sum. Everywhere on that disk the imaginary part of the eta argument is comparable to \(v\), and its real displacement from the rational has the same bound. In (1), \(Y\ge H^{1/2-o(1)}\), with the prefactor at most \(H^{O(1)}\). The Cauchy factor \(a!(4HS)^a\) has logarithm at most \(H^{o(1)}\).

The removed offsets have Gaussian probability \(O(\exp(-cH^{1/2}/S^2))\), for an absolute \(c>0\), uniformly for \(W_i\ge1\). For those offsets the unmarked sum on the disk is bounded by \(\sum_{j\ge0}e^{-vj/2}\ll HS\). These bounds survive the combination norm and give (2), uniformly even when the chosen tests depend on the known input. All rearrangements here concern absolutely convergent sums or bounded integrals of them.

For example, the actual full divisor histogram can be compared with \(a'_j=a_j+\Delta h_j\) on \(j\ge0\) and unchanged entries at negative physical indices. Every integer \(1\le\Delta\le N/2\) gives nonnegative integer entries of polynomial growth, since \(a_j\ge N+jH\) at nonnegative shifts. The central values differ by \(\Delta\), while the individual readings differ by at most \(\Delta\exp(-H^{1/2-o(1)})\) for any one of the basic measurements (the proof of (2) does not need central normalization for the upper bound). Thus finite absolute-precision answers for this entire family can agree on the two spectra at \(H^{o(1)}\) requested bits. The second histogram is a test against inference using these readings and positivity. Its entries need not be sums of divisors.

## Disjoint dilations and the actual mass

Put \(R=S^{40}\) and \(J=\lfloor HR\rfloor\). For every prime \(L\in[H/R,2H/R]\) use the dilated coefficients \(h^{(L)}_{Lj}=h_j\), zero elsewhere. Uniformly for all such \(L\),
\[
                   \left|\sum_{0\le j\le J} h^{(L)}_j F(j)\right|=o(1).   \tag{3}
\]
Now restrict each offset to \(|s|\le S^4\); its discarded Gaussian probability is \(O(e^{-c S^6})\). In the series before differentiation use \(\tau=L(\theta'+iw/(2\pi))\), where \(\theta'\) includes the congruence frequency and the real offsets. Its rational approximation has reduced denominator \(C\le S^2\) after multiplication by \(L\). On the same Cauchy disk,
\[
    y\asymp L v,\qquad 1/(C_1RS)\le y\le C_1 S/R,\qquad
    |\Re\tau-A/C|\le C_1 S^4/R .
\]
Here and below an integer can be subtracted to choose the indicated lift. Formula (1) gives \(Y\gg R/S^{13}\), and the prefactor costs at most \(O(\sqrt{RS})\). For offsets outside the cutoff use \(\sum_{j\ge0}e^{-Lvj/2}\ll RS\). The derivative still costs at most \(a!(4HS)^a\), with logarithm \(O(S\log(2HS))=O(S^2)\). Thus both bounds absorb the coefficient budget. Finally the tail beyond \(J\), including all polynomial marks, is at most
\[
 e^S\sup_{j\ge0}(1+j)^S e^{-j/(2HS)}
                     \sum_{j>J}e^{-j/(2HS)}=o(1),
\]
as the supremum costs \(\exp(O(S\log(2HS)))\) while \(J/(2HS)\asymp R/S\). This proves (3).

In particular, \(h_0^{(L)}F(0)=1\) forces \(\sum_{1\le j\le J:\ h_j^{(L)}\ne0}|F(j)|\ge1-o(1)\) for **each** prime \(L\). Nonzero supports for two different primes cannot intersect below \(J\), since their product exceeds \(J\) for large \(H\). By the prime number theorem there are \(\gg H/(R\log H)\) such primes. As \(\sigma_1(N+jH)\ge N\) on \(j>0\), the genuine unmodified divisor weights therefore satisfy
\[
             \sum_{1\le j\le J}\sigma_1(N+jH)|F(j)|
                    \gg \frac{NH}{R\log H}=N H^{1-o(1)}.                 \tag{4}
\]
The central fraction of this absolute-mass sum including \(j=0\) is at most \(H^{-1+o(1)}\), by \(\sigma_1(N)\le N(1+\log N)\). For a pointwise nonnegative filter the same conclusion holds for its positive mass in the tested window. Estimate (4) allows signed or complex filters, but the absolute sum can exceed the signed reading by an arbitrarily large factor. Exploiting arithmetic cancellation in that reading remains a distinct possibility.

A separate construction arranges divisibility on selected theta supports to cover the actual residual after removing small factor pairs. The argument above uses the full divisor weight in (4). [Tests for surviving divisor pairs](shifted-theta-tests-and-surviving-divisor-mass.md)
