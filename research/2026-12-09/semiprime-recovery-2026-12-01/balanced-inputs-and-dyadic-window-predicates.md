# Balanced inputs and the incidence of labeled Fourier readings

Balance makes one public window width sufficient for a constant-contrast factor-bit experiment. Its acquisition cost depends on how the dilations of successive readings are chosen. For \(N=pq\), \(p<q<2p\), \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\), a useful direct address sampler needs expected bit cost divided by its proper-gcd success probability at most \(\exp(O(Q_N))\). A conditional success probability must include the price of obtaining the conditioning event. [Balanced widths and period padding](balanced-period-fourier-reduction.md) · [Cost of retaining transcripts](repeated-labeled-fourier-scans.md)

## A direct draw for labeled readings and a bound on its use

Use \(E\) the largest power of two at most \(\sqrt N/256\), \(D=E\lceil\sqrt N/(8E)\rceil\), and \(t=\log_2 E\). For prescribed signs \(z_i\), the product polynomial of \(t\) windows at successive dyadic dilations is
\[
      P_z(X)=\prod_{i=0}^{t-1}
                \big(A(X^{2^i})+z_i B(X^{2^i})\big) .
\]
For a set \(S\) of sign strings, give address \(k\) weight \(\sum_{z\in S}|P_z(e^{2\pi i k/N})|^2\). For a supplied polynomial-size finite-state predicate on the signs, this law has an exact expected-polynomial-time sampler. In particular this obtains the address conditional on equal signs on this fixed sequence of dilations. The different experiment using a fresh independent dilation per reading has proper-factor probability at least \(2/3\) after equal-label conditioning at the prescribed length. Direct sampling of that experiment at the requested cost remains open. [Dyadic window sampler](dyadic-labeled-window-addresses.md) · [Independent-dilation probabilities](repeated-labeled-fourier-scans.md)

There is a bound on the dyadic experiment which holds for *every* predeclared sign predicate regardless of its computational complexity. Let \(p,q\) range over distinct primes in \([U,2U)\) and put \(\eta=\exp(-KQ_U)\) for fixed \(K>0\). For any one predicate specified per \((E,D)\), at most a \(U^{-1+o(1)}\) fraction of these pairs have proper-gcd probability at least \(\eta\). One may choose the predicate after observing \(N\) from a predeclared library of size \(\exp(O(Q_U))\) per \((E,D)\), with the same bound.

To prove this, fix one \((E,D,S)\). The possible \((E,D)\) have bounded cardinality over the prime-pair range, since \(D/E\) is an integer between 32 and 64. The polynomial degree is at most \((13D-1)(E-1)\), less than \(0.007N\). Introduce the common normalizer \(V=\sum_{z\in S}\int_0^1 |P_z(e^{2\pi i x})|^2\,dx>0\); omit an empty predicate. The actual total weight is \(NV\) by Parseval. Let \(B_\ell\) be the sum over \(z\in S\) and \(j=1,\ldots,\ell-1\) of \(|P_z(e^{2\pi i j/\ell})|^2\). Those fractions at prime denominators in \([U,2U)\) have separation at least \(1/(4U^2)\) on the circle. Integrating over disjoint arcs about each point and using Cauchy–Schwarz and the derivative bound \(\|P'_z(e^{2\pi i\cdot})\|_2\le2\pi\deg(P_z)\|P_z\|_2\), with derivative taken in the circle parameter, gives
\[
 \sum_{\ell\ {\rm prime},\, U\le\ell<2U} B_\ell
       \le (4U^2+4\pi\max_z\deg P_z)V .
\]
This estimate can be applied to each polynomial and then added, so no factor \(|S|\) appears. The direct-hit probability for \(N=pq\) is \((B_p+B_q)/(NV)\). A hit probability at least \(\eta\) puts one prime in the set with \(B_\ell\ge \eta U^2 V/2\), of size \(O(1/\eta)\). The union over all parameter pairs and library entries has size \(U^{o(1)}\). The prime number theorem and counting partners now give the claimed fraction. The same argument applies to fixed nonnegative weights on the accepted words. A choice from among all \(2^t\) individual words is a larger library of order \(U\). Its input-dependent selection and coverage require separate analysis. [Elementary disjoint-arcs estimate](walsh-balanced-frequency-incidence.md)

## Consequences for a balance split

* At a promised comparable factor ratio the width is paid, and the location of the successful harmonic is still unknown. Independent averaging and fixed dyadic sampling have different success laws.
* For \(q-p\le N^{1/4}\exp(O(Q_N))\), Fermat scanning already fits the budget. The number of integer candidates up to the first square difference equals \(1+\lfloor(\sqrt q-\sqrt p)^2/2\rfloor\).
* Trial division covers \(p\le\exp(O(Q_N))\). Semiprimes such as \(p=N^{1/3+o(1)},q=N^{2/3+o(1)}\) can have neither small nor close factors on these scales. Public period padding, or trying a logarithmic number of widths, permits parallel Fourier attempts with verified outputs. The intermediate range still needs a costed source of useful information.

A concrete remaining test is whether an arithmetic rule using \(N\) can select a sign word outside every short fixed library with inverse-quarter proper-gcd power on the remaining balanced inputs. For a prescribed word the dyadic sampler already pays for the numerical output. A different route is an efficient sampler for the independently averaged and conditioned address law, whose success probability has already been computed.

The cancellation used by the dyadic sampler was also checked by comparing all integer coefficients of 108 signed product polynomials. The comparison covered 197,748 nonzero coefficients over the chosen widths and lengths. A separate carry calculation checked 50 interval counts and first moments against direct spatial expansion for the predicate accepting strings with an even number of minus labels. These are finite identity checks; the asymptotic incidence bound above follows from the separated-arcs argument.
