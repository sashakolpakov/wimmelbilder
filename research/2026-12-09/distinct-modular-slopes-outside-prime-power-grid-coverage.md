# Distinct modular slopes covering prime pairs outside the prime-power grids

Let \(R=2^n\), let \(\mathcal P\) be the primes in \([R,2R)\), and write \(J=|\mathcal P|\) and \(Q=(\log R)^{1/4}(\log\log R)^{3/4}\). For any fixed \(C_0>0\) and integer \((\log R)^2\le H\le\exp(C_0Q)\), a deterministic menu of \(H(H-1)\) modular slopes covers a fraction
\[
                          \Theta(H^2/\sqrt R)
\]
of the distinct semiprimes formed from \(\mathcal P\), for all sufficiently large \(R\). A pair is covered when \(q\equiv s p\pmod M\) for a menu slope, where the single power of two \(M\asymp\sqrt R\) is specified below. The menu costs \(O(H^2\operatorname{poly}(\log R))\) bit operations to test and returns a verified divisor on each covered input. For every fixed \(C>0\), the same fraction in order of magnitude remains after simultaneously deleting the two earlier coverage events described below. These are population counts for the stated congruences.

## Slopes and recovery

Take \(k=\lfloor n/2\rfloor,\ M=2^k,\ V=2^{\lceil k/2\rceil}\). For \(1\le i\le H\) put \(t_i=4H^2 i+i^2\) and \(u_i=1+t_i V\bmod M\). Use the slopes
\[
            s_{ij}=u_i/u_j=1+(t_i-t_j)V\bmod M,\qquad i\ne j ,
\]
since \(M\mid V^2\) and all \(u_j\) are odd. The signed differences are distinct. Rounding \((t_i-t_j)/(4H^2)\) to the nearest integer recovers \(i-j\), since \(|i^2-j^2|<H^2\). With \(i-j\ne0\), the remainder determines \(i+j\). Also \(2\max_{ij}|t_i-t_j|<M/V\) for large \(R\), since \(H^3=R^{o(1)}\). Thus reduction preserves distinctness, each slope differs from one, and the inverse slope is in the menu.

Given \(N=pq\) in this band, each tested lattice is \(y\equiv s_{ij}x\pmod M\). At a true pair, \(x^2\equiv N/s_{ij}\pmod M\). Compute the at most four odd roots modulo \(M\) by trying both next bits of each surviving root. For an odd square target the root count is at most four at every stage, by factoring the difference of two odd squares. Each root gives one physical progression of stride \(M\). In a band of exact operand length \(h+1\), the monic unknown-divisor receiver handles a block of \(2^{\lfloor h^2/\operatorname{bitlen}(N)\rfloor}\) consecutive progression indices in polynomial bit work, including unsuccessful blocks. The number per length is \(O(1+N^{1/4}/M)=O(1)\) here. Verify divisors by exact division. From \(N\) the relevant band parameter \(n\) is determined by \(2^{2n}\le N<2^{2n+2}\); \(H\) may be a public function of \(n\), such as \(n^2\). [Progression receiver and interval bound](factor-candidates-from-a-high-index-affine-lattice.md) · [Uniform small-root construction](semiprime-recovery-2026-12-01/factor-recovery-from-affine-outside-window-projections.md)

## Counting distinct prime pairs

Bin the \(HJ\) items \(u_i p\), for \(p\in\mathcal P\), by residue modulo \(M\). Cauchy–Schwarz gives at least \(H^2J^2/M\) ordered collisions. Those with equal indices account for at most \(HJ(1+R/M)\), by counting the integers \(q\equiv p\bmod M\) in the band. This is \(o(H^2J^2/M)\) since \(J\asymp R/\log R\) and \(H\ge(\log R)^2\). All remaining collisions have \(p\ne q\). The ratio \(q/p\bmod M\) identifies the ordered index pair uniquely. Hence the remaining count already counts distinct ordered prime pairs. For the upper bound, at any fixed \(p,i,j\) the Brun–Titchmarsh inequality gives \(O(R/(\varphi(M)\log(R/M)))=O(J/M)\) eligible primes \(q\) in that reduced residue class. Summing over the menu gives \(O(H^2J^2/M)\). Swapping the primes inverts the slope, so the same fraction holds for unordered products. [Prime number theorem](https://dlmf.nist.gov/27.2.E3) · [Montgomery and Vaughan, Theorem 2, equation (1.10)](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf#page=3)

## Removing earlier coverage events

For a covered ordered pair put \(d=t_i-t_j\ne0\). Since \(q\equiv (1+dV)p\bmod M\), one has \(\nu_2(q-p)=\log_2V+\nu_2(d)\) exactly, with \(0<|d|\le5H^3\) and \(V|d|<M\). Also \(\nu_2(q+p)=1\) for large \(R\). Consequently the 2-part of \(q^2-p^2\) is at most \(10VH^3=R^{1/4+o(1)}\).

First remove pairs for which some \(W\mid |q^2-p^2|\) has \(W\ge\sqrt R\,e^{-CQ}\) and \(\operatorname{rad}(W)\le e^{CQ}\), where \(\operatorname{rad}\) is the product of distinct prime factors. There are \(\exp(O_C(Q))\) candidate \(W\le4R^2\). The squarefree support has at most \(e^{CQ}\) choices and \(j=O_C(Q/\log\log R)\) prime factors by \(j!\le e^{CQ}\); each exponent has \(O(\log R)\) possibilities. These thresholds include the earlier grid condition at any fixed budget constant upon increasing \(C\), since \(R^2\le N<4R^2\). [Prime-power grid criterion and enumeration](semiprime-recovery-2026-12-01/when-prime-power-grids-give-factor-residues.md)

For fixed \(p\) and \(W\) coprime to \(p\), the condition \(q^2\equiv p^2\bmod W\) has at most \(2^{\omega(W)+1}\) classes, by the local roots of one. Coprimality holds for every witness since \(p,q\) are distinct primes. Intersect with the given slope class modulo \(M\). Discard \(W\) if \(\gcd(M,W)>10VH^3\), which the valuation bound forbids. For all remaining \(W\) the count of integer \(q\)'s is at most
\[
                 2^{\omega(W)+1}\left(1+
                      \frac{R\,\gcd(M,W)}{MW}\right).
\]
Summed over the candidate \(W\), this is \(R^{1/4+o(1)}\) per \(p\) and slope. It is \(o(J/M)\), so deleting all such witnesses removes \(o(H^2J^2/M)\) ordered pairs.

Second remove the designated weighted Fermat hits for all positive coprime odd coefficients \(a,b\) and level allowances \(E\) with \(a,b,E\le e^{CQ}\). Such a hit at a dyadic level \(S\) requires \(S\mid ap-bq\) and \(|ap-bq|<S(\sqrt{ap}+\sqrt{bq})\sqrt E\). When \(a\ne b\), the valuation of \((a-b)p\) is strictly smaller than that of \(b(p-q)\), since \(|a-b|<V\). Therefore \(S\le 2^{\nu_2(a-b)}\le e^{CQ}\). When \(a=b\), coprimality gives \(a=b=1\), and \(S\le5VH^3\). In either case all possible \(q\)'s for fixed \(p,a,b\) lie in an interval of length at most \(R^{3/4+o(1)}\). Intersecting with the one residue modulo \(M\) and summing over all coefficient pairs leaves at most \(R^{1/4+o(1)}\) integer candidates per \(p\) and new slope. This deletion also costs \(o(H^2J^2/M)\). The comparison covers both operand orientations and all dyadic levels. Other modular checks in a weighted search can produce incidental divisors beyond its designated hits. [Weighted Fermat hit criterion and coverage](prime-pair-coverage-of-weighted-fermat-levels.md)
