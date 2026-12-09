# Sampling two halves of a trace sieve beyond the interval length

Let \(N=pq\) for distinct odd primes, and let \(I\) be a public interval of \(L\) consecutive integers containing \(s_*=p+q\). For example, if \(p<q<2p\), take \(X=\lceil\sqrt N\rceil\) and \(I=[1,3X]\). A sieve of modulus \(M>L\) can check \(S^2\) combinations of random local residues in \(O(S\,\mathrm{poly}(n))\) work, where \(S=\lceil M/L\rceil\) and \(n\) is the total bit length of the input and interval endpoints. The algorithm reports just the pairs whose CRT sum lies in \(I\). The two projections of \(s_*\) determine its exact probability of being checked. A uniform interval estimate pays for the other reported pairs, including on a batch containing \(s_*\).

The local sets and the sorted two-list CRT algorithm are Hittmeir's. Proposition 6.2 prices the exhaustive join in terms of the list and output sizes. Remark 6.4 identifies the interval-size estimate used in the heuristic analysis there. Here the lists are independent random samples with replacement, and completion gives a uniform estimate in the squarefree primorial range used below. The earlier single-candidate sampler used full periods for \(M\le L\). [Hittmeir, Algorithm 6.1, Proposition 6.2 and Remark 6.4](https://arxiv.org/html/2205.10074v2#S6) · [Earlier sampling benchmark](sieved-sampling-benchmark-for-a-factor-sum-reading.md)

## Counting interval survivors for a fixed input

Let \(M\) be an odd squarefree modulus coprime to \(N\). For each prime \(\ell\mid M\), define
\[
 H_\ell=\{u+N/u:\ u\in\mathbb F_\ell^\times\},\qquad
 h_\ell=|H_\ell|=(\ell+\chi_\ell(N))/2 ,
\]
where \(\chi_\ell\) is the Legendre symbol. The fibers are the orbits of \(u\mapsto N/u\), with \(1+\chi_\ell(N)\) fixed points. Write \(H_M\) for the CRT image of the product, \(h_M=\prod h_\ell\), \(\Delta_M=h_M/M\), and
\[
 A(I,M)=\#\{s\in I:s\bmod M\in H_M\},\qquad
 P_M=\prod_{\ell\mid M}(1+\ell^{-1/2}).
\]
Uniformly in \(I\) and \(N\),
\[
 \left|A(I,M)-L\Delta_M\right|
 \le \sqrt M\,P_M^2(1+\log M).                                      \tag{1}
\]

Indeed put \(e_m(z)=\exp(2\pi i z/m)\) and \(S_m(t)=\sum_{r\in H_m}e_m(tr)\). For \(t\not\equiv0\bmod\ell\), counting the inversion orbits once gives
\[
 2S_\ell(t)=
 \sum_{u\in\mathbb F_\ell^\times}e_\ell(tu+tN/u)
 +\sum_{u^2=N\bmod\ell}e_\ell(2tu).
\]
Weil's prime-modulus Kloosterman bound gives \(|S_\ell(t)|\le\sqrt\ell+1\). For a zero frequency use \(S_\ell(0)=h_\ell\le\ell\). The CRT expansion of \(S_M(t)\) multiplies local sums at frequencies \(t(M/\ell)^{-1}\bmod\ell\), hence for \(g=(t,M)\) it gives \(|S_M(t)|\le\sqrt{Mg}\,P_M\). [Harcos, *Weil's bound for Kloosterman sums*, Theorem 1](https://www.renyi.hu/~gharcos/weil.pdf)

For \(0<|t|\le (M-1)/2\), the normalized interval coefficient \(M^{-1}|\sum_{s\in I}e_M(ts)|\) is at most \(1/(2|t|)\) by the geometric series and the sine bound. The zero term in Fourier inversion is \(L\Delta_M\). Summing the other terms and using \(\sqrt{(t,M)}\le\sum_{d\mid(t,M)}\sqrt d\) yields
\[
 \sum_{t=1}^{(M-1)/2}\frac{\sqrt{(t,M)}}t
 \le (1+\log M)\sum_{d\mid M}d^{-1/2}=(1+\log M)P_M.
\]
This proves (1), including the frequencies divisible by some of the sieve primes.

For initial odd primorials \(M\to\infty\), the prime number theorem puts the largest included prime at \((1+o(1))\log M\). Thus \(\log P_M=O(\sqrt{\log M})\). Also
\[
 \Delta_M=2^{-\omega(M)}\prod_{\ell\mid M}(1+\chi_\ell(N)/\ell)
          =M^{-o(1)}
\]
uniformly, since \(\omega(M)=(1+o(1))\log M/\log\log M\) and the logarithm of the correction product has absolute value \(O(\log\log M)\). Consequently \(A(I,M)=(1+o(1))L\Delta_M\) whenever \(M\le L^{2-\varepsilon}\) for fixed \(\varepsilon>0\). All subsequent uses have \(M=L^{1+o(1)}>L\).

## A paid batch and its exact hit probability

Take a public \(B\) with \(\log B=o(\log L)\) and \(\log B/\log\log L\to\infty\). Choose the largest initial odd primorial \(M\le LB\). The next prime is \(O(\log L)\), so \(B/O(\log L)<M/L\le B\). An integer choice for balanced \(L\asymp\sqrt N\) is \(B=2^{\lceil(n_0 d_0^3)^{1/4}\rceil}\), where \(n_0=\lceil\log_2(2N)\rceil\) and \(d_0=\lceil\log_2 n_0\rceil\). Trial divide by all included primes, returning a proper divisor if found. On the remaining branch \(N\) and \(M\) are coprime.

Split \(M=m_1m_2\) into disjoint prime products by assigning each next prime to the smaller current product. The ratio of the larger product to the smaller stays at most the largest prime used so far. Both \(m_i=M^{1/2+o(1)}\), and \(h_i=|H_{m_i}|=M^{1/2+o(1)}\), since every local relative size is at least \(1/3\) and \(\omega(M)=o(\log M)\). Write \(S=\lceil M/L\rceil\). Then \(S=L^{o(1)}\) and \(S/h_i=o(1)\).

Independently draw \(S\) uniform entries of each \(H_{m_i}\) with replacement. One uniform integer in \([0,h_i)\) selects a tuple of local table indices by mixed radix. For an entry \(r\bmod m_i\), store the CRT summand
\[
 b_i(r)=\frac{M}{m_i}\left[ r(M/m_i)^{-1}\right]_{m_i},
\]
where brackets give the least nonnegative residue. Sort the two lists, retaining multiplicities. For each summand in the first list, binary search the second for the cyclic interval \(I-b_1\bmod M\), using at most two ordinary intervals. Each reported index pair has a unique integer lift \(s\in I\) since \(L<M\). Check that \(s^2-4N\) is a nonnegative square, the two roots \((s\pm\sqrt{s^2-4N})/2\) are positive integers, and their product gives a proper factorization of \(N\).

Let \(Z\) count all reported index pairs, including duplicates, for the full lists. Sorting and reporting costs \(O(S\log(2S)+Z)\) comparisons and verifications. A fixed index pair is uniform on \(H_M\). Linearity of expectation and (1) give
\[
 \mathbb EZ=S^2\frac{A(I,M)}{h_1h_2}
           =(1+o(1))S^2\frac{L}{M}=(1+o(1))S.                    \tag{2}
\]
For each half there is exactly one residue belonging to \(s_*\), and both lie in their local images by the factorization of \(N\). The uncapped probability of verifying a proper factorization is exactly
\[
 P_*=\prod_{i=1}^2\left[1-(1-1/h_i)^S\right]
    =(1+o(1))\,\frac{S^2}{h_M}.                                    \tag{3}
\]
Arbitrary correlations among different pairs of list indices do not enter (2) or (3).

There is also a fixed budget for comparisons and checks with a planted hit guarantee. For specified positions \(a,b\), condition on their entries being the two correct residues, an event \(E_{ab}\) of probability \(1/h_M\). The \((S-1)^2\) pairs avoiding both positions retain their original laws. The other pairs contribute at most \(2S-1\). By (2), \(\mathbb E[Z\mid E_{ab}]\le4S\) for all sufficiently large \(L\). Discard batches with \(Z>32S\), stopping the join as soon as this is detected. The union bound and conditional Markov inequality give
\[
 \Pr(\text{hit and discard})\le\sum_{a,b}\Pr(E_{ab}, Z>32S)
       \le\frac{S^2}{8h_M}.
\]
Thus the capped batch retains at least \(S^2/(2h_M)\) success probability for all sufficiently large \(L\). The count can also be obtained from the binary-search endpoints before enumerating any pair. All table construction uses primes \(O(\log L)\). Table generation, exact CRT, sorting and the square tests fit \(O(S\,\mathrm{poly}(n))\) bit operations and storage.

For a fixed random-bit budget, sample each mixed-radix index by rejecting overflow among \(\lceil\log_2 h_i\rceil\) random bits (use index zero for \(h_i=1\)). Cap this procedure at \(\lceil\log_2(8S)\rceil\) attempts per index and abandon a batch if any of its \(2S\) indices fails. The total such failure probability is at most \(1/4\), and conditional on completing all draws their values are still mutually independent and uniform. This changes the capped success bound by at most the factor \(3/4\). Fresh batches therefore give an expected verified-hit cost \(O(\mathrm{poly}(n)L\Delta_M)\), using \(h_M/S\le L\Delta_M\).

## Gain over independent short-modulus guesses

Let \(M_0\) be the largest initial odd primorial at most \(L\). The earlier exact candidate sampler has hit probability \(\asymp1/(L\Delta_{M_0})\) in one polynomial-cost trial. Even \(S\) such trials have hit probability at most \(O(S/(L\Delta_{M_0}))\). Equations (2) and (3) give the new batch hit probability \(\asymp S/(L\Delta_M)\) at the same scale of bit work, up to polynomial factors in \(n\). The ratio of densities is
\[
 \frac{\Delta_{M_0}}{\Delta_M}
 =\prod_{\ell\mid M/M_0}\frac{2}{1+\chi_\ell(N)/\ell}
 =\exp\!\left((\log2+o(1))\frac{\log B}{\log\log L}\right).          \tag{4}
\]
Indeed, \(\log(M/M_0)=\log B+O(\log\log L)\); all appended primes are \((1+o(1))\log L\) by the prime number theorem at the two primorial endpoints. Their number follows upon taking logs of their product. Every local logarithmic gain is \(\log2+O(1/\ell)\). For the displayed balanced budget the gain (4) exceeds any fixed polynomial in \(n_0\).

One can emit a sign of mean \(\cos(2\pi h s_*/U)\) on verified success and a fair sign on failure, exactly as for the earlier sampler. Its amplitude is the actual batch success probability. For \(L\asymp\sqrt N\) and the displayed budget, this amplitude is still \(N^{-1/2+o(1)}\). Independent trials then take \(N^{1/2+o(1)}\) work on this balanced branch. The saving (4) is relative to the stated sieved guessing procedure.
