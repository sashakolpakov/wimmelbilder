# Factoring from scalar harmonic normalizations

For a composite integer \(b\) coprime to six, put \(L=\lceil\log_2(2b)\rceil\), \(k=\lceil(\log_2 b)/2\rceil\), \(s=k+1/2\), and \(e_h(t)=\exp(2\pi it/h)\). At an odd prime \(h\ge5\) and \(1\le\nu<h\) the scalar source is
\[
 Z_h(\nu)=\sum_{x\ge1,\ 3\nmid x} w(x)|1-e_h(\nu(x-1))|^2,
 \qquad w(x)=(x,b)^k x^{-s}.
\]
Relative error \(1/(1000\sqrt L)\) on polynomially many readings suffices to split every composite in polynomial additional bit work. On semiprimes, **1% relative error** suffices for all factor sizes. Both conclusions still hold when every reading at a given \(h\) is multiplied by the same unknown positive number, which may vary freely with \(h\). There is also a reduction from sampling the frequency \(\nu\). The earlier companion uses a sample of the operand \(x\). [Single-harmonic operand law](single-harmonic-factor-selection-for-a-gcd-weighted-operand.md)

## The prime weights and their Fourier bins

Handle factors two and three directly. Test divisors through \((8L)^2\) for a proper divisor. If none is found, let \(p_1,\ldots,p_n\) be the distinct primes dividing \(b\), and set
\[
 w_i=p_i^{-1/2},\qquad S=\sum_i w_i,\qquad E=\sum_i w_i^2 .
\]
These quantities enter the proof only. We have \(S\le L/\sqrt{\min_i p_i}<1/8\) and \(E\ge S^2/n\ge S^2/L\). The total weight \(W=\sum_{x\ge2,\,3\nmid x}w(x)\) satisfies \(W\le12S\). Indeed, \((x,b)^k=\sum_{d\mid(x,b)}J_k(d)\) with \(0\le J_k(d)\le d^k\), so
\[
 W\le\zeta(s)-1+\zeta(s)\left(\sum_{d\mid b}d^{-1/2}-1\right).
\]
The divisor sum is at most \(\exp(\sum_i1/(\sqrt{p_i}-1))\le e^{2S}\le1+4S\). Also \(\zeta(s)<2\) and \(\zeta(s)-1\le2^{-s}(1+2/(s-1))\le3b^{-1/2}\le3S\).

Put \(Z_h(0)=0\). All operand sums below retain the positive ternary units. Orthogonality gives the mean and the nonzero real Fourier bins
\[
 A_h=h^{-1}\sum_\nu Z_h(\nu)=2\sum_{x\not\equiv1\pmod h}w(x),\qquad
 C_h(t)=-h^{-1}\sum_\nu Z_h(\nu)\cos(2\pi\nu t/h)
       =\sum_{x-1\equiv\pm t\pmod h}w(x)\quad(1\le t<h).
\]
Both signs are included, and \(\sum_{t=1}^{h-1}C_h(t)=A_h\). In particular \(A_h\le24S\), \(Z_h(\nu)\le2A_h\), and each bin contains the sum of the weights \(w_i=w(p_i)\) of all primes with \(p_i-1\equiv t\pmod h\).

## Normalization, Parseval and collisions

Write \(c_t=C_h(t)/A_h\) and \(g_\nu=Z_h(\nu)/A_h\). Divide the reported panel by its own mean. With relative reading error \(\epsilon\le1/(1000\sqrt L)\), the exact normalized reports \(\widetilde g_\nu\) satisfy \(|\widetilde g_\nu-g_\nu|\le3\epsilon g_\nu\), even with the unknown common scale. Take zero as the exact principal reading. Let \(e_t\) be the error in the negative cosine coefficient resulting from these reports. Parseval on the cyclic group, taking real parts, gives
\[
 \sum_{t=1}^{h-1}|e_t|^2
 \le h^{-1}\sum_\nu |\widetilde g_\nu-g_\nu|^2
 \le18\epsilon^2\le25\epsilon^2 ,
\]
since \(0\le g_\nu\le2\) and its mean is one. Set \(\theta=1/(1024L)\). Allow an additional approximation error \(|v_t|\le\theta/8\) in each coefficient. Form the list consisting of residue one and \([1+t]_h\) whenever \(c_t+e_t+v_t\ge3\theta/4\). The algorithm computes just the sum of these three terms.

The list has at most \(K=5000L+1\) entries. At most \(4/\theta\) nonzero bins have \(c_t\ge\theta/4\), since the bins sum to one. A selected smaller bin has \(|e_t|\ge\theta/4\); their number is at most \(16\cdot25\epsilon^2/\theta^2\). For the coverage bound, group missed primes by their actual directed residue \(t=p_i-1\bmod h\). None has \(t=0\). If \(C_h(t)\le2\theta A_h\), each corresponding \(w_i\le2\theta A_h\), so these primes together lose at most \(2\theta A_h S\) in squared weight. For a missed bin with \(C_h(t)>2\theta A_h\), we have \(|e_t|\ge c_t/2\). The sum of the squared weights of the primes in this directed bin is at most \(C_h(t)^2\), including when several primes collide. Thus the total squared weight of the primes missed by this panel is at most
\[
 2\theta A_h S+4 A_h^2\sum_t|e_t|^2
 \le \left(48/1024+57600/10^6\right) S^2/L < E/8 .
\]
The inverse sign in a bin can only increase its available true mass.

**Finite precision.** For unscaled data, the \(x=2\) summand gives \(Z_h(\nu)\ge16\,2^{-s}/h^2\) for \(\nu\ne0\) and \(A_h\ge2^{1-s}\), while \(Z_h(\nu)\le4W\). Thus \(O(L+\log h+\log(2L))\) fractional bits cover the additional calculation error. For an arbitrarily scaled panel use relative readings in scientific notation and charge the bit lengths of their exponents. Divide by the largest returned value first. The resulting entries lie in \([0,1]\), one equals one and their mean is at least \(1/h\). Round these ratios and the cosines to absolute error at most \(\delta=2^{-20}/(h^2L^2)\), summing dyadic products exactly. Dividing the rounded profile by its rounded mean changes the profile in mean absolute deviation by at most \(2h\delta/(1-h\delta)\); the cosine approximation costs at most another \(\delta\) per bin. These fit \(\theta/8\). Comparisons of scientific exponents detect negligible ratios before alignment, so the price depends on their written bit lengths. An unknown common scale requires a relative representation or a supplied lower bound for a fixed-point reading.

## A divisor agreeing with enough lists

Take \(t_0=16K(L+2)\) distinct primes \(h\ge5\). Test divisibility by each as it is chosen and return any proper divisor found. Otherwise let \(P\) be their product. A sieve through \(O((t_0+2)^2)\) suffices. Indeed \(2^n/(n+1)\le\mathrm{lcm}(1,\ldots,n)\le n^{\pi(n)}\), since the valuation formula shows that every binomial coefficient in row \(n\) divides the lcm. Average the preceding coverage with weights \(\log h/\log P\), then average over primes dividing \(b\) with weights \(w_i^2/E\). Some fixed prime \(p_i\) belongs to the lists modulo primes whose product is at least \(P^{7/8}\).

Take \(D=4K\) and \(U=2^L\). Impose \(G(a)=0\bmod h\) on the unscaled integer coefficients of every degree-at-most-\(D\) polynomial \(G\) in a lattice, for all listed \(a\) at \(h\). These congruences give a full-rank lattice of index at most \(P^K\). Scale coefficient \(j\) by \(U^j\) after imposing them. The resulting determinant is at most \(P^KU^{D(D+1)/2}\). Integer normal forms followed by LLL give a nonzero \(G\) with
\[
 \max_{0\le z\le b}|G(z)|\le\sqrt{D+1}\,2^{D/4}U^{D/2}P^{K/(D+1)}<P^{3/4}.
\]
Here \(K/(D+1)<1/4\), \(\log_2P\ge t_0\), and the base-two logarithm of the other factors is at most \(3K+2KL\). The product of the primes at which \(p_i\) agrees divides \(G(p_i)\); hence \(G(p_i)=0\) over the integers. Recover every integer root in \([2,b-1]\) by polynomial factorization and test divisibility by each. This costs polynomial bit work and at most \(2\sum_h h\) scalar evaluations (in fact only \(h-1\) per panel). All list sizes, guards, lattice dimensions and coefficient bit lengths are polynomial in \(L\). [Polynomial certificate and lattice bounds](product-gram-histograms-and-visible-factor-pairs.md#acquiring-every-visible-product-without-scanning-the-product-range)

For a randomized reading with success probability at least \(3/4\), fresh independent repetitions and medians of \(O(\log(2\sum_h h))\) readings suffice to make all panels accurate with probability at least \(9/10\). The scale at each prime is common across the readings being combined. Use a uniform work bound, or an effective per-call cap retaining the stated success probability; reject malformed data and oversized lists. Verify each divisor and restart a failed attempt. Recursion with polynomial-time primality testing gives Las Vegas factorization. The expected number of calls and the additional work are polynomial, with the cost of each scalar reading charged separately.

## Two variants

**Semiprimes.** For \(b=pq\), \(5\le p<q\), the gcd-one and saturated terms in \(W\) contribute at most \(3b^{-1/2}\) and \(2b^{-1/2}\). The two remaining gcd classes beyond \(x=p,q\) contribute at most \((p^{-1/2}+q^{-1/2})(\zeta(s)-1)\le3b^{-1/2}\). Therefore \(W\le p^{-1/2}+q^{-1/2}+8b^{-1/2}<6p^{-1/2}\). Whenever \(p\not\equiv1\pmod h\), its normalized bin exceeds \(1/12\). At 1% relative error, dividing by the reported mean gives coefficient error at most \(2(0.01)/(1-0.01)\), with the finite guards above keeping the total below \(0.021\). Threshold at \(1/24\) and always include residue one. Each selected nonzero bin has true mass above \(1/64\), so \(K=65\) suffices and \(p\) survives every panel. A square is recognized directly by integer square root.

**Sampling the frequency.** On a specified panel let \(\pi_h(\nu)=Z_h(\nu)/(hA_h)\). Then \(c_t=-\mathbb E_{\pi_h}\cos(2\pi\nu t/h)\). Independent samples give all coefficients on that panel by ordinary empirical means. With \(O(\theta^{-2}\log(2\sum_h h))\) samples per panel, Hoeffding's inequality and a union bound put every empirical error below \(\theta/16\) with probability at least \(9/10\). Allowing another \(\theta/16\) for cosine evaluation gives the budget used above. Sampling from an input law \(\rho_h\) with \(\chi^2(\rho_h\Vert\pi_h)\le1/(10^6L)\) also suffices: its systematic Fourier errors have squared sum at most \(h\sum_\nu(\rho_h-\pi_h)^2\le2\chi^2(\rho_h\Vert\pi_h)\), since \(\max\pi_h\le2/h\). Finite divergence requires zero mass on the zero-probability frequency. A successful split is verified as before.
