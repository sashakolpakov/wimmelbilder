# Endpoint precision and references for symmetric product sums

Let \(N=pq\) with distinct primes \(p<q\). On the full ordered-pair box \(2\le x,y<N,\ xy\ge N\), including both orientations, put
\[
 G(t)=\sum_{x,y}\left(\frac{4N}{4xy+(1-t)(x-y)^2}\right)^E,
 \qquad 0\le t\le1 .
\]
Two effects govern the interval near \(t=1\). Few balanced semiprimes have an integer product unusually close to \(N\) at an operand sum near \(2\sqrt N\). At the endpoint itself \(G(1)\) is easy at the precision below, while a nearby value can determine the prime gap.

## How many inputs admit a better reference?

Take a common prime band \(R\le p<q<2R\), and let \(1\le H\le R,\ K\ge0\). The fraction of its distinct products that have positive integer witnesses with
\[
 0\le x+y-2\sqrt N\le H,\qquad 0\le xy-N\le K
\]
is at most \(\min(1,O((K+1)\sqrt{H/R}\log^2R))\) as \(R\) grows. Indeed \(s=x+y\) belongs to \([2R,5R]\) and
\[
 (x-y)^2=s^2-4xy\le4\sqrt N\,H+H^2\le9RH.
\]
There are \(O(R(1+\sqrt{RH}))\) possible integer pairs \((s,x-y)\), even allowing both parities. Each fixes \(xy\), and hence covers at most \(\lfloor K\rfloor+1\) candidate integers \(N\). Unique prime factorization and \(\pi(2R)-\pi(R)\asymp R/\log R\) give \(\Omega(R^2/\log^2 R)\) distinct products in the denominator. [Prime number theorem, NIST DLMF (27.2.3)](https://dlmf.nist.gov/27.2.E3)

The existing construction takes \(s=\lceil2\sqrt N\rceil+2\) and maximizes the admissible \(|x-y|\) on that line. Its product excess is \(O(N^{1/4})\). If \(H=R^{o(1)}\), the fraction admitting excess \(K\le N^{1/4-\kappa}\) tends to zero for each fixed \(0<\kappa\le1/4\), by using the largest allowed \(K\) across the band. This applies in particular to \(H=\exp(O((\log N)^{1/4}(\log\log N)^{3/4}))\). The counting argument bounds only the existence of these reference witnesses. The established line-summation cost also includes the tolerance and the factor depending on \(1-t\). [Integer reference and line inventory](summing-low-symmetric-product-jets-by-operand-sum.md)

## One nearby value determines the prime gap

Assume \(q/p\le2\), write \(L=\lfloor\log_2N\rfloor+1,\ E=100NL\), and put \(U=(q-p)^2/(4N)\le1/8\). For \(\delta=1-t\), the two true sites contribute \(T=2(1+\delta U)^{-E}\). Every other site has \(xy\ge N+1\). Consequently
\[
 0\le G(t)-T\le N^2 e^{-E/(2N)}=N^2e^{-50L}.
\]
For \(t=1-1/N\), \(T\ge2e^{-12.5L}\). The relative false mass is at most \(N^2 e^{-37.5L}/2<1/(1000N)\). Given \(G(t)\) to relative error \(1/(100N)\), its reported logarithm differs from \(\log T\) by less than \(1/(40N)\), allowing an additional \(1/(1000N)\) of numerical error. The map \(u\mapsto\log2-E\log(1+u/N)\) on \([0,1/8]\) has slope of magnitude \(E/(N+u)\ge90L\). Consecutive candidates \(u=k/(4N)\) therefore have log values separated by at least \(90L/(4N)\). Binary search with guarded log evaluations finds the unique matching integer \(k=(q-p)^2\) in polynomial bit work. Integer square roots of \(k\) and \(4N+k\) give \(q-p\) and \(p+q\), and multiplication verifies the recovered pair. The cost of obtaining \(G(1-1/N)\) is separate.

At \(t=1\) returning 2 already has relative error below \(1/(100N)\) at the same \(E\). More generally, for positive integer \(E\), \(b\ge1\) and \(0\le\delta\le1\), it suffices that \(E\delta/8\le2^{-b-2}\) and \(N^2e^{-E/(2N)}\le2^{-b-2}\). Then \(T\) lies between \(2(1-2^{-b-2})\) and 2, so returning 2 has relative error below \(2^{-b}\) for \(G(1-\delta)\). For a known bound \(q/p\le C\), replace \(1/8\) in this sufficient condition by \((C-1)^2/(4C)\). This constant answer uses the known two true orientations and applies to the scalar itself. Derivatives weight those two sites by powers of their unknown difference.
