# Which translated slopes admit a short local relation?

Let \(N=pq\) with distinct odd primes and let \(a\) be uniform among units modulo \(N\). Use the slopes \(a+t\) for \(0\le t<T\). A positive witness has coprime integers \(r,v\ge1\), \(rv\le y\), and \(r\equiv(a+t)v\pmod p\). It gives a proper gcd if the congruence fails modulo \(q\). Throughout the counting argument the integers satisfy \(2\le y<\min(p,q)\) and \(1\le T\le p\).

Call the input balanced when \(\sqrt N/2\le p,q\). On these inputs, taking both \(T\) and \(y\) of order \(N^{1/4}\) gives a **constant probability of a proper witness**. A smaller box can be searched within the \(L_N[1/4,O(1)]\) budget even when the bank has order \(N^{1/4}\) translates. The success probability proved for that smaller search is \(N^{-1/4+o(1)}\). The single-slope inversion spectrum and the homogeneous search on one rectangle come from the [inversion analysis](public-inversion-counts-and-short-local-relations.md) and the [rectangular lag search](zero-bin-distance-and-rectangular-lag-search.md).

## Counting directions and proper gcds

The local test is \(a\equiv r/v-t\pmod p\). Write \(A(y)=\sum_{n\le y}2^{\omega(n)}\asymp y\log(2y)\) for the number of positive primitive directions before translation. Over the rationals the bank has exactly
\[
       H(T,y)=A(y)+(T-1)\frac{A(y)+1}{2}
\]
distinct centers. To see this, fix a reduced denominator \(v\) and a numerator residue class modulo \(v\) occurring among the eligible directions. Its numerators are consecutive in that class. Translating replaces a run of \(b\) numerators by one of length \(b+T-1\). The number of occupied classes, summed over denominators, equals the number of primitive pairs with \(1\le r\le v\) and \(rv\le y\). Swapping \(r,v\) pairs these with the other half, with the sole diagonal pair \((1,1)\). Reduced denominators persist after translation, so separate denominators contribute distinct rationals.

When \((T+1)y^2<p\), distinct centers stay distinct modulo \(p\). A nonzero cross determinant has magnitude at most \((T+1)y^2\), and each denominator is a unit. A nonzero numerator after translation has magnitude at most \(Ty<p\). Thus the exact probability of a local hit is
\[
       \frac{H(T,y)-\mathbf1_{T\ge2}}{p-1}.
\]
The subtraction removes the center zero, since \(a\) is a unit.

A smaller explicit subfamily gives a bound beyond this injectivity range. Set
\[
       L=\min\!\left(\lfloor\sqrt y\rfloor,
                      \left\lfloor\sqrt{(p-1)/T}\right\rfloor\right).
\]
If \(L\ge2\), use the fractions \(1\le r\le v\le L\) in lowest terms. Distinct translates of these fractions belong to disjoint half-open intervals \(\left(-t,1-t\right]\). Within or across these intervals, distinct rational centers have nonzero cross determinant of magnitude at most \(Tvv'\le TL^2<p\). There are \(T\sum_{v\le L}\varphi(v)\) distinct centers modulo \(p\), again with at most the single zero removed. Here \(\varphi(1)=1\). The elementary estimate \(\sum_{v\le L}\varphi(v)\gg L^2\) also follows by counting ordered pairs in the square. The fraction sharing any integer divisor greater than one is at most \(\sum_{d\ge2}d^{-2}<1\), and then one takes a triangle. The numerical lower bound \(L^2\gg\min(y,p/T)\) holds in this case. If \(L<2\), the single direction \(1/1\) has \(T\) distinct translates modulo \(p\), at most one of them zero. This also suffices since either \(y<4\) or \(T>(p-1)/4\). Consequently the probability of a local hit is
\[
                  \gg \min(1,Ty/p).
\]
The algorithm does not need \(p\) or \(L\) to use the full bank.

For each successful residue \(a\bmod p\), select a witnessing triple using only that residue for the analysis. Independently, \(a\bmod q\) is uniform among the \(q-1\) nonzero classes. At most one class makes the same congruence hold modulo \(q\). The probability of a proper witness therefore retains a factor of at least \(1-1/(q-1)\). This argument applies to both bounds above, even if several triples witness the same local event.

For unit slopes there is also an inversion-spectrum consequence. The selected \(a+t\bmod p\) is nonzero. Conditional on the selection, the other projection \(a+t\bmod q\) is uniform outside one residue. If it is zero, \(a+t\) already gives a factor. Otherwise its law on units has density at most \((q-1)/(q-2)\) relative to uniform. On balanced inputs the previous single-slope estimate therefore retains, with probability \(1-O(1/\log N)\) conditional on the local hit, either that exit or the global minimum above \(\lfloor N/\lceil\log_2 N\rceil^2\rfloor\). In the latter case the selected slope's proper-gcd spectral mass is \(\gg1/(y^2\log^5(2N))\). This argument identifies a slope in the bank for the analysis. Drawing the inversion spectrum at a uniformly chosen translate would require accounting for the chance of choosing such a slope. [Conditional global-minimum estimate](public-inversion-counts-and-short-local-relations.md)

## Three paid searches

Suppose \(p,q\ge N^\beta\) for a supplied \(0<\beta\le1/2\). Write \(n=\lceil\log_2N\rceil\) and take \(T,y\le N\). Polynomial factors below are in \(n\).

* **List the directions.** For each \(v\le y\), enumerate \(1\le r\le\lfloor y/v\rfloor\) and retain the coprime pairs. Compute \(v^{-1}\bmod N\), returning any proper gcd. For \(T-1\le N^{\beta^2}\), apply the monic linear small-root theorem to \(z+a-rv^{-1}\pmod N\). List and verify the roots in \(0\le z<T\). This covers every translate of the direction in one call. The whole enumeration, including discarded nonprimitive pairs, costs \(O(y\log(2y)\,\mathrm{poly}(n))\). Longer intervals can be covered by \(O(1+T/N^{\beta^2})\) blocks, shifting the constant term in each call. [Cohn–Heninger, Theorem 1.1](https://arxiv.org/pdf/1008.1284#page=2)
* **List the slopes.** If \(y\le N^{\beta^2}/16\), cover \(rv\le y\) with strict dyadic coordinate bounds of area at most \(4y\). For each translate apply the previous homogeneous rectangular search. Verify each candidate gcd. The full bank, including slopes with no witness, costs \(O(T\,\mathrm{poly}(n))\). [Rectangular lattice and primitive normalization](zero-bin-distance-and-rectangular-lag-search.md)
* **Combine denominators in a common rectangle.** A band \(V\le v<2V\) has \(u=r-tv\equiv av\pmod p\) and \(|u|\le y/V+2TV\). Also \(\gcd(u,v)=1\). Strict coordinate bounds \(X=\lfloor y/V+2TV\rfloor+1,\ Y=2V\) have area at most \(4(y+TV^2)\) for \(1\le V\le y\). Whenever this is at most \(N^{\beta^2}/4\) and the coordinate bounds are smaller than both primes, one homogeneous search covers the band across **all** translates. For a returned direction, ordinary interval division checks whether \(1\le u+tv\le\lfloor y/v\rfloor\) for a permitted integer \(t\). On balanced large inputs, \(y+Ty^2\le N^{\beta^2}/16\) suffices for the entire bank to use \(O(\log(2y))\) such searches. This area bound counts the widening from the terms \(tv\).

In the balanced range take \(\beta=1/2-2/n\) and \(T=2^{\lfloor(\log_2N)/4\rfloor-8}\) for sufficiently large \(N\). Then \(T\asymp N^{1/4}\) and \(T\le N^{\beta^2}/16\). At \(y=T\) the subfamily proof gives constant proper-witness probability, and listing the slopes has cost \(N^{1/4}\,\mathrm{poly}(n)\). At \(y=2^{\lfloor(n\lceil\log_2(2n)\rceil^3)^{1/4}\rfloor}\), write \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\). The sparse injectivity condition holds for both primes for sufficiently large \(N\). Listing directions then costs \(\exp(O(Q_N))\) per complete bank. The exact count gives proper-witness probability of order \(Ty\log(2y)/p\) for the \(p\) side. A union over the two sides gives the same order on balanced inputs. Independent retries use fresh uniform units. Charging the stated search bound on every failed bank gives expected work \(O((p/T)\,\mathrm{poly}(n))\). The search at constant incidence still costs a polynomial power of \(N\). Finding a witness in that larger bank within \(L_N[1/4,O(1)]\) work remains open.

An exact finite check compared the rational union count with 448 enumerated banks. It also checked the sparse modular count in 296 cases and injection of the triangular subfamily in 2,737 cases over primes from 11 through 523.
