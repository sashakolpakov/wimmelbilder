# What a bank of odd terminal readings reveals at one Fourier bin

Let \(N=pq\) for distinct odd primes and let \(p\) denote the prime named by the arithmetic signal. Write \(e(x)=\exp(2\pi ix)\), \(D_U(x)=U^{-1}\sum_{a=0}^{U-1}e(ax)\). For a uniform \(j\in\{1,\ldots,p-1\}\), the first reading has likelihood \(|D_U(2j/p-h/U)|^2\) at bin \(h\). Fix an integer \(0<h<U\) at a width \(3p/5\le U\le9p/10\). The public width schedule and the factor decoder using \(b=1\) are in the [fixed-bin proof](fixed-bin-factor-bit-readings.md). That proof gives a way to sample the coarse label from its marginal. Here the label is prescribed.

At this bin and the same harmonic, let a terminal sign at integer lag \(b\) have conditional mean \(\cos(2\pi b(j/p-h/(2U)))\). The phase correction uses the actual chosen \(b\). The real mean of every odd lag \(|b|\le U/4\) equals
\[
                      m_h=(2-p/U)\cos(\pi p h/U).
\]
Consequently an independently reset **average at a requested bin** over a public random odd lag in this interval suffices for the bit decoder, with precisely the old contrast. The lag distribution can depend on the bin and must be independent of the harmonic conditional on that bin. Only the bin and the sign need reach the decoder. A signed contrast estimate with additive error \(1/8\) at the decoder's two bins per bit has the old guarantee. The expected cost of producing this average from the public integer is open.

## Two surviving Fourier terms

Temporarily include the zero harmonic. By orthogonality, the probability of the coarse bin is \(1/U\). At \(h\ne0\) the zero harmonic contributes zero, so removing it makes no difference after conditioning. For an arbitrary integer \(b\), the complex conditional moment is
\[
 M_h(b)=\sum_{\substack{|k|<U\\2k+b=\nu p}}
           (1-|k|/U)\,e(-\nu p h/(2U)).
\]
This follows by expanding \(U|D_U|^2\), multiplying by \(e(b(j/p-h/(2U)))\), and averaging \(j\) over the complete grid. For odd \(|b|\le U/4\), only \(\nu=\pm1\) occur. Both indices \((\pm p-b)/2\) lie strictly inside the triangle since \(p+U/4<2U\), and \(2U+U/4<3p\). Their opposite signs make the sum of the two weights \(2-p/U\). With \(\alpha=\pi p h/U\), the full result is
\[
                 M_h(b)=(2-p/U)\cos\alpha-i(b/U)\sin\alpha .
\]
A sine reading at an odd lag comparable with \(U\) would therefore yield the other quadrature at the same bin. For even \(|b|\le U/8\), \(\nu=0\) is the sole term since \(2U+U/8<2p\). Its value is \(1-|b|/(2U)\). Averaging the real odd-lag means over uniform *unlabelled* \(h=1,\ldots,U-1\) gives zero by the pairing \(h,U-h\).

## The full law of a packet on the same harmonic

Choose odd lags \(b_1,\ldots,b_t\), \(t\ge1\), with \(\sum_i|b_i|\le U/8\). At fixed \(j,h\), draw the signs independently. Denote their conditional joint law given \(h\) by \(P_h\). There is a publicly samplable law \(P_0^*\), independent of the hidden prime, such that
\[
        P_h=P_0^*+\frac{m_h}{2}
                 (\delta_{(+,\ldots,+)}-\delta_{(-,\ldots,-)}). \tag{1}
\]
In particular, **every transcript in which the signs disagree has its exact public probability**. The total variation distance to the public law is \(|m_h|/2\) for any packet length under this lag budget. A new independent conditional draw of \(j\) for each terminal reading defines a different experiment.

For a subset \(S\) of the probes, use the product formula for cosines. With independent fair signs \(\epsilon_i\), the product moment equals the mean real part of \(M_h(\sum_{i\in S}\epsilon_i b_i)\). Every odd-cardinality subset has moment \(m_h\). For even cardinality, including the empty subset, the moment is the public number
\[
                1-\frac{1}{2U}\mathbb E_\epsilon
                         \left|\sum_{i\in S}\epsilon_i b_i\right| .
\]
To sample \(P_0^*\), choose a power of two \(M\ge4U\) with \(M<8U\). Draw \(K\bmod M\) with probabilities \((U/M)|D_U(K/M)|^2\). With an independent fair bit \(s\), use the common angle \(x=(K/M+s)/2\) for all the sign coins, with means \(\cos(2\pi b_i x)\). The fair lift kills every odd frequency. For even \(b\) of magnitude at most \(U/8\), Fourier orthogonality on the public \(M\)-grid gives the centered moment \(1-|b|/(2U)\). Sampling \(K\) to any desired TV accuracy costs polynomial work in \(\log U\) and the number of requested error bits by dyadic rejection. For example the point masses are bounded by \(U/M\) and, at circular distance \(d>0\) from zero, by \(M/(4Ud^2)\). The central interval of radius \(\lceil M/U\rceil\) and successive doubling shells give a rejection envelope of bounded total mass. [Prescribed-bin sampling details](postselected-fourier-readings-at-a-prescribed-bin.md)

The sign-cube inversion formula expresses the probability of a record \(x\) as \(2^{-t}\sum_S(\prod_{i\in S}x_i)\mathbb E\prod_{i\in S}B_i\). The sum of its odd terms with all moments set to one is half the difference of \(\prod_i(1+x_i)\) and \(\prod_i(1-x_i)\), before division by \(2^t\). This proves (1). For each pair \(i,j\), the probability of disagreement is \(\max(|b_i|,|b_j|)/(4U)\). Taking an anchor of smallest magnitude and a union bound gives
\[
      \Pr(\text{some disagreement})
       \le \frac{\sum_i |b_i|-\min_i |b_i|}{4U}\le 1/32 .
\]
This also exhibits a public simulation of the true records with a declared erasure on unanimous signs. At \(h=U/2\) for even \(U\), \(m_h=0\) and the public simulator gives the full law. For a finite adaptive stride policy whose every path satisfies the same budget and reads at least one sign, apply (1) to the fixed choices along each output path. Only the all-plus and all-minus leaves receive corrections. This holds after fixing independent public policy coins.

## Price of a direct spatial average

Consider even \(U\), a prescribed integer bin \(h\notin\{0,U/2\}\) in \(0<h<U\), and any public distribution on odd \(|b|\le U/8\). In the expansion of its averaged real terminal reading the coefficient at the odd spatial lag \(\ell\) is
\[
 a_\ell=\cos(\pi\ell h/U)\,
           \mathbb E_b\big(1-|\ell-b|/(2U)\big)_+ .
\]
Only \(\ell=2k+b\) with \(|k|<U\) contribute. In particular \(\sum_\ell a_\ell=0\) by the zero of \(D_U(h/U)\), and the measured mean is \(\sum_\ell a_\ell 1_{p\mid\ell}\). For each fixed \(\ell\), all contributions to its real coefficient have the same sign. Folding the triangular weights over \(k\bmod U\) gives total weight one per residue. Therefore
\[
 \sum_\ell |a_\ell|
 =\mathbb E_b\sum_{k=0}^{U-1}|\cos(2\pi(k+b/2)h/U)|
 \ \ge\ \mathbb E_b\sum_{k=0}^{U-1}\cos^2(2\pi(k+b/2)h/U)=U/2 .
\]
The last geometric sum uses \(U\nmid 2h\). The nonzero odd lags on this support have distinct residues modulo \(N\) for all sufficiently large balanced semiprimes.

Even granting a raw character-product observation at the chosen lag, there is a cost here. For \(X\) uniform modulo \(p\), set \(T_\ell=\chi_p(X)\chi_p(X+\ell)\). Its mean is \(1_{p\mid\ell}-1/p\) and its second moment is at least \(1-2/p\). The off-diagonal mean follows by counting \(y^2=x(x+\ell)\) through the bijection \((2x+\ell-2y)(2x+\ell+2y)=\ell^2\) with the \(p-1\) nonzero choices of the first factor. The zero-sum coefficient identity cancels the constant term. Drawing one lag with probabilities \(v_\ell>0\) on the nonzero coefficient support and returning \(a_\ell T_\ell/v_\ell\) gives second moment at least
\[
       (1-2/p)\sum_\ell |a_\ell|^2/v_\ell
          \ \ge\ (1-2/p)U^2/4.
\]
Thus averaging over the available odd strides retains the large second moment of this particular single-lag estimator. The bound concerns that estimator. Joint arithmetic observations, other estimators, and direct factor exits have separate costs and success laws.
