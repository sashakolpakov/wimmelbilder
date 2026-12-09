# Central zero-count windows on a semiprime Menon grid

Let \(n=pq\), with distinct odd primes \(p<q\) and only \(n\) supplied. Choose a uniform divisor \(m\mid n\) once. With \(d=n/m\), a word on this grid is \(du\), where \(u\) is uniform modulo \(m\) subject to \(\gcd(du-1,n)=1\). Write \(C\) for the number of zeros among \(n\) independent words conditional on that one grid. We give an exact sampler for a central threshold bit \(1_{C\ge h}\) and for the clipped count \(\min(b,\max(a,C))\) in a prescribed central window \([a,b]\).

Put \(L=\lceil\log_2(2n)\rceil\). For an integer rank \(2\le h\le n\), the expected bit cost for one threshold is at most
\[
 \operatorname{poly}(L)\left(1+\frac{(h-1-\sqrt n)^2}{h-1}
                                +\frac{\sqrt n}{h-1}\right).
 \tag{1}
\]
For \(1\le a<b\le n\), add (1) at \(h=a+1\) and \(h=b\) to obtain the clipped-count bound. In particular, for any fixed polynomial \(P\), prescribed endpoints satisfying \(|a-\sqrt n|,|b-\sqrt n|\le n^{1/4}P(L)\) give polynomial expected bit work. The same holds for a single threshold in that window. For sufficiently large \(n\) these ranks are comparable to \(\sqrt n\); finitely many smaller inputs can be factored directly. The bounds use the specified ranks and are uniform in the ratio of the primes.

## Testing one order statistic

Use two fair bits to choose among \(m=1,p,q,n\); the middle choices designate the smaller or larger prime without knowing either value. The four grid sizes \(B_m\) are respectively \(1,p-1,q-1,(p-1)(q-1)\). Indeed zero occurs once on a grid, and each prime dividing \(m\) excludes one residue at that prime. Thus \(C\mid m\) is binomial with parameters \(n,1/B_m\). Represent this count as the number of \(n\) independent uniform points in \([0,1)\) at most \(1/B_m\). If \(U=U_{(h)}\) is their \(h\)-th smallest point, the requested bit is \(1_{U\le1/B_m}\). The role and the point configuration are independent. It suffices to expose \(K=\min(n,\lfloor1/U\rfloor)\). Exact equality with a reciprocal or a dyadic boundary has probability zero.

For either singleton-prime role \(v=p,q\), the bit is \(1_{v\le D}\), with \(D=\min(n,K+1)\). Test the integer sums
\[
         \lceil2\sqrt n\rceil\le s\le\lfloor D+n/D\rfloor .
\]
At each sum, test whether \(s^2-4n\) is a square and whether \((s\pm\sqrt{s^2-4n})/2\) are nontrivial integer factors; retain any verified split. Integer square roots and divisions implement the endpoints and tests. The identity
\[
              D\,(D+n/D-p-q)=(D-p)(D-q)
\]
shows that a search without a split certifies \(p<D<q\), on either side of \(\sqrt n\). Return one for the smaller role and zero for the larger in this case. A search that finds the factors makes the exact comparison \(v\le D\) directly. Equality \(D=v\) is included in the search. Keep this search even for \(D=n\) when the factorization may be used for count completion below.

For \(m=1\), \(C=n\) deterministically. For \(m=n\), \(B_m=\varphi(n)\ge n/4\). If \(4K<n\), the bit is zero. Otherwise find the factors by trial division through \(\lfloor\sqrt n\rfloor\) and return \(1_{B_m\le K}\). This also handles the case of a capped \(K\).

## Exposing the ranks and pricing the searches

Start with a node for \([0,1)\) of population \(n\). Split a queried node of population \(N\) into equal dyadic halves by one \(\operatorname{Bin}(N,1/2)\) draw for its left count; its right count is the remainder. The counts select the child containing the desired rank and its new rank within that child. Retain both counts. Continue until \(\min(n,\lfloor1/u\rfloor)\) is constant on the current cell; testing the two endpoints suffices, using the cap at 0. Requiring agreement even on the closed cell is valid. A queried rank lying exactly on an exceptional boundary can be assigned either convention on this null event. For two ranks use the same splits wherever paths coincide. Each node split and every final conditional binomial draw below use the [exact binary-sized binomial sampler](binary-count-conditions-on-shared-elliptic-roots.md#sampling-a-binary-sized-binomial-count).

The density of \(U_{(h)}\) at \(z\) is \(n\Pr[\operatorname{Bin}(n-1,z)=h-1]\le n\). Failure to stop at depth \(k\) puts the rank within \(2^{-k}\) of one of at most \(n+1\) fixed cutoffs. Its probability is \(O(n^2 2^{-k})\), also for either of two ranks by a union bound. At most two nodes per level are split, each in polynomial expected bit work in \(L+k\), given the history when called. The depth tail therefore pays polynomial expected bit work for the entire rank calculation.

For \(h>1\), integration of the beta density gives \(\mathbb E(1/U)=n/(h-1)\) and \(\mathbb E U=h/(n+1)\). Before capping, \(D_0=1+\lfloor1/U\rfloor\) satisfies \(1/U\le D_0\le1+1/U\). Capping at \(n\) can only decrease \(D_0+n/D_0\) when \(D_0>n\), since this expression increases above \(\sqrt n\). The number of tested sums is at most \(1+D+n/D-2\sqrt n\), so its expectation is at most
\[
 2+\frac{n}{h-1}+\frac{nh}{n+1}-2\sqrt n
 = 3-\frac{h}{n+1}+\frac{(h-1-\sqrt n)^2}{h-1}.
\]
The \(m=n\) trial division branch occurs with probability at most \(4\mathbb E(1/U)/n=4/(h-1)\) by Markov's inequality. Together these bounds prove (1). The trivial thresholds \(h\le0\) and \(h>n\) can be answered immediately. At \(h=1\) direct factorization and one binomial draw always give a finite algorithm.

## Completing a count on the same grid

For \(a<b\), expose the ranks \(a+1,b\) on one tree for one role. If \(C<a+1\), return \(a\); if \(C\ge b\), return \(b\). In the remaining case the first threshold is true and the second false. For a singleton-prime role at least one search then found the factors: two misses would give the same answer, determined only by the designated role. For \(m=n\) the positive first test already required the factors, and \(m=1\) is deterministic. Thus in every case needing the interior count \(B_m\) is known. A one-point clip is constant.

The frontier of the retained tree partitions \([0,1)\) into leaves of known populations. Sum the populations of all leaves entirely below \(1/B_m\). If the threshold lies in the interior of a leaf \([l,r)\) of population \(N\), add one draw from
\[
                   \operatorname{Bin}\!\left(N,\frac{1/B_m-l}{r-l}\right).
\]
At a leaf boundary the completed left leaves already give the count. Conditional on the exposed populations, points in each leaf are uniform there. The choices to stop and to seek factors depend only on the role, the exposed tree and \(n\), preserving that conditional law. The final rational parameter has \(O(L+k)\) bits at maximum depth \(k\); the same depth tail pays for this completion. The resulting count and both threshold decisions belong to one configuration.

If separate symbols are wanted for \(C<a\) and \(C>b\), with the exact count retained at both endpoints, use ranks \(a,b+1\) in the same construction for \(2\le a\le b<n\). Formula (1) applies at those two ranks. Polynomial expected work near the center gives a specific range of accessible thresholds. The [semiprime receiver using fresh threshold bits](factoring-from-a-binary-zero-count-on-one-menon-grid.md#one-fresh-threshold-bit-at-jn-for-a-semiprime) selects thresholds across \([0,n]\) by bisection. Its guarantee requires access over that larger range.
