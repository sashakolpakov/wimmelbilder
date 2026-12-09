# Public powers of the input on horizontal elliptic pairs

Let \(X\le p,q<2X\) be distinct primes, \(N=pq\), and take the horizontal source drawing \(x,z,y\bmod N\) independently and uniformly. Its two points \(P,Q\) have different abscissas and the same ordinate on acceptance. Fix an integer \(s\ge1\), an integer offset \(h\) chosen independently of both primes and the draw, and a sign \(\varepsilon=\pm1\). Put \(k=N^s+h\). Compute \([k]P,[k]Q\) separately by binary scalar multiplication, including the usual proper-gcd tests. If both are affine, probe their ordinates by \(\gcd(y([k]P)-\varepsilon y([k]Q),N)\).

On uniformly chosen distinct prime pairs in the dyad, the probability of a factor through these operations is at most \(X^{-1/2+o(1)}\). Uniformity holds for bounded \(s\) and offsets \(|h|\le X^A\) with \(A\) fixed, even when the fixed menu of offsets depends on \(X\). For each fixed local prime \(r\) the ordinate-hit estimate averages over the partner prime \(t\) in the *whole* dyad with \(t\ne r\), and over the raw local source. Symmetry then gives the stated pair average. A predetermined menu of \(\exp(O((\log X)^{1/4}(\log\log X)^{3/4}))\) such probes, on the same draw or fresh draws, retains the exponent by a union bound. Input-specific tuning outside the menu and additional coordinate probes require separate estimates.

## The orbit and the other prime

Fix \(r\), a good local model \(E\), and accepted local points \(P,Q\). Write \(G=E(\mathbb F_r)\), \(m=|G|\). The off-diagonal equal-ordinate curve \(C\subset E^2\) has geometric genus three, Segre degree twelve, and meets any finite subgroup \(H\) in at most \(\sqrt{146|H|}\) points. Conditional on \(E\), the pair is uniform on \(C^\circ(\mathbb F_r)\) of size \(r+O(\sqrt r)\). The raw good-model probability of each individual Hasse order is \(O(r^{-1/2}\log r(\log\log r)^2)\). [Horizontal source, curve and intersection bound](horizontal-pairs-and-elliptic-coordinate-tests.md) · [Order estimate (1)](two-marked-elliptic-curves-and-integer-masks.md)

The pair \((P,\varepsilon Q)\) generates a cyclic subgroup of order \(L=\operatorname{lcm}(\operatorname{ord}P,\operatorname{ord}Q)\mid m\). When the scalar outputs are affine and their signed ordinates agree, the signed pair lies on \(C\) or on the diagonal. At most \(\sqrt{146L}\) scalar classes modulo \(L\) hit \(C\). The diagonal occurs precisely when \(k=0\bmod L'\), where \(L'=\operatorname{ord}(P-\varepsilon Q)\mid m\). With the negative sign the starting point of the signed orbit may lie outside \(C\), which has no effect on its intersection bound.

For large \(r\), the only Hasse order divisible by \(r\) is \(m=r\), of raw probability \(X^{-1/2+o(1)}\). Discard this order in the estimate. For fixed remaining \(m\le3X\), at most \(O(1)\) candidate partner primes \(t\) divide \(m\), of probability \(O((\log X)/X)\). This accounts in particular for \(t\mid L\). On the remaining partner primes both \(r,t\) are units modulo each \(D\in\{L,L'\}\). A target scalar modulo \(D\) has at most \(s^{\omega(D)+1}=X^{o(1)}\) unit preimages \(t\bmod D\) under \(t\mapsto(rt)^s+h\). Indeed the power map has that kernel bound by the cyclic unit group at each odd prime power and at most two cyclic factors at a power of two. The bound includes \(D=1\). Each residue class contains at most \(1+X/D=O(X/D)\) integers in the dyad; the number of available partner primes is \(\asymp X/\log X\). Consequently the two remaining hit probabilities sum to at most
\[
                    X^{o(1)}(L^{-1/2}+(L')^{-1}).
\]
The \(r\)-component of the exact raw draw is uniform for every \(t\), so it can be held fixed in this count. Global acceptance at the partner can only shrink the joint event being bounded.

## Averaging the order of a point

For each of \(P,Q,P-\varepsilon Q\), its conditional law on \(G\) has atoms \(O(1/m)\). The first two projections each have degree two. A fiber of the third map is the intersection of \(C\) with a translate of the graph of \(Q\mapsto\varepsilon Q\), an elliptic curve of Segre degree six. The curves have distinct geometric genera and thus meet in at most \(72\) geometric points. Divide by \(\#C^\circ(\mathbb F_r)\asymp m\).

Write \(G=\mathbb Z/d_1\times\mathbb Z/d_2\), \(d_1\mid d_2\), \(d_1d_2=m\). Then \(d_1\mid r-1\) by the Weil pairing on the full rational \(d_1\)-torsion (here \(d_1\le\sqrt m<r\)). For any of these three marginals \(R\),
\[
 \mathbb E[\operatorname{ord}(R)^{-1/2}\mid E]
 \ll m^{-1}\sum_{d\mid d_2}\frac{|G[d]|}{\sqrt d}
 \le \tau(m)\sqrt{d_1/m}.
\]
Indeed \(|G[d]|\le d_1d\). The raw good-model mean of \(\sqrt{d_1}\) is \(X^{o(1)}\): for \(d_1=d\) one needs \(d^2\mid m\), giving at most \(1+4\sqrt r/d^2\) orders in the Hasse interval. By the order estimate the mean is bounded by
\[
 X^{o(1)}\sum_{\substack{d\mid r-1\\d\le\sqrt{3X}}}
       (d^{-3/2}+\sqrt d/\sqrt X)=X^{o(1)}.
\]
Now \(L^{-1/2}\le\operatorname{ord}(P)^{-1/2}\), and \((L')^{-1}\le(L')^{-1/2}\). This proves the claimed averaged raw local ordinate-hit bound.

## Computation gates

The source gcd exits have probability \(O(1/p+1/q)\). For each *fixed input*, a first exceptional branch during the two separate scalar chains requires \([D]P=0\) or \([D]Q=0\) locally for one of \(O(\log X)\) nonzero formal integers of magnitude \(X^{O(1)}\). These are the operand, sum, difference and doubling coefficients on each generic binary path. Identical or opposite formal operands have their prescribed group-law branches. Infinity and finite-output checks are included. The local raw chance of a prescribed vanishing is bounded by the conditional point atom times \(|G[D]|\). Prime by prime, \(|G[D]|\le\gcd(m,D^2)\), and
\[
 \sum_{m\in I_r}\gcd(m,D^2)
 \le \sum_{\substack{e\mid D^2\\ e\le3X}} e(1+4\sqrt r/e)
 \ll X\tau(D^2)=X^{1+o(1)}.
\]
Using the per-order mass and the \(O(1/m)\) point atom gives \(X^{-1/2+o(1)}\) per exceptional coefficient. Union over the chains, acquisition gates, and the two local ordinate hits proves the assertion. The calculation leaves open other high-scalar functions of the input, mixed linear forms in the two points, and the success probability for any particular input under the ordinate test.
