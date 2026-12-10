# Revealing a pair total before choosing a modular interval partition

Let \(n\ge3\) be odd, \(B=\varphi(n)\), and \(L=\lceil\log_2(2n)\rceil\). After the first minimum layer, select a minimum adjacent to a surviving site from the layer alone. Write \(G\) for that survivor's positive residual wait, geometric of mean \(B\). Subtracting the known raw minimum offsets from the two physical centered intervals gives \(X=G-B\) and \(X-B\). Take a second independent positive geometric wait \(H\) of the same mean. It can be the residual at a second distinct survivor chosen from the layer when one exists, or an independent auxiliary wait. The usual empty-survivor record is null. [Physical interval readings](two-modulus-minimum-intervals-and-totient-recovery.md#what-the-two-readings-measure)

For written coprime \(a,b\ge2\), first disclose **both**
\[
    u=[G-B]_a,\qquad K=\left\lfloor\frac{G-1}{a}\right\rfloor+
                           \left\lfloor\frac{H-1}{a}\right\rfloor .       \tag{1}
\]
After seeing these values the caller may choose a unit \(e\bmod b\) and a partition of the second grid into \(J\) cyclic intervals. Return the cell containing \(e(X-B)\) on the same record. We give an exact source with a publicly computable probability of factoring at each specified \(u,K,e\). It also works conditional on any prescribed \(u,K\), without paying the reciprocal probability of (1). At \(b\mid K+1\) it gives the full second residue without a factorization. For fresh uniform \(e\), the unconditional expected work is bounded by \(\operatorname{poly}(J,L,\log(2ab))[1+\min(1,a/B)F(n)]\), where \(F(n)\) bounds the expected cost of verified complete factorization. The same bound holds at prescribed slopes for which the sum of continued-fraction partial quotients is polynomial in the input lengths. Use declared bounds on the written menu size and parameter bit lengths for adaptive choices.

## An independent total and a uniform split

Set \(\rho=1-1/B\), \(q=\rho^a\), and \(p=1-q\). For each \(u\) the first possible positive \(G\) is \(G_0=1+[u+B-1]_a\). The quotient \(T_1=\lfloor(G-1)/a\rfloor\) has law \(\Pr(T_1=j)=p q^j\) independent of \(u\), since the successive masses in the class of \(G_0\) have ratio \(q\). The analogous \(T_2=\lfloor(H-1)/a\rfloor\) is independent with the same law. Thus \(K=T_1+T_2\) has mass \((k+1)p^2q^k\) at \(k\ge0\), independent of \(u\), and \(T_1\mid K=k,u\) is uniform on \(0,\ldots,k\). In particular
\[
                         \mathbb E\frac1{K+1}=p=1-\rho^a\le a/B.         \tag{2}
\]
Conditional on the reported \(u,K\), write \(N=K+1,\ v=[ae]_b\). The second residue therefore has the form
\[
  [c+v j]_b,\qquad
  c=e\left(u-B-a\left\lfloor(u+B-1)/a\right\rfloor\right)\bmod b,
  \qquad j\sim\operatorname{Unif}\{0,\ldots,N-1\}.                     \tag{3}
\]
The partition and slope may use \(K\) while the split \(j\) is still hidden. [Single conditional geometric factor](full-first-residue-and-a-conditional-second-interval.md#conditional-distribution-of-the-survivor)

To draw (1) without supplied factors, get \(u\) from an exact centered geometric and discard all other information from that draw. For each quotient independently take two fresh centered geometrics \(X_1,X_2\) and retain \(D=X_1-X_2\) if \(D\ge0\), retrying otherwise. For \(d\ge0\), \(\Pr(X_1-X_2=d)=B^{-2}\rho^d/(1-\rho^2)\), and by symmetry the retention probability is at least \(1/2\). The accepted \(D\) has mass \((1-\rho)\rho^d\); hence \(\lfloor D/a\rfloor\) has mass \(p q^j\). Keep the sum of the two independent quotients, discarding their individual values. Drawing (3) conditional on the two retained outputs then gives precisely the joint experiment (1), including the use of the original \(G\) in its total. All initial draws cost expected polynomial bit work, and \(\mathbb EK\le2B\le2n\) bounds every fixed moment of \(\log(2+K)\) by a polynomial in \(L\). [Centered geometric sampler](centered-native-waiting-times-at-binary-quotas.md#one-geometric-wait-including-its-moving-endpoint)

## Exact common masses over the unknown translation

Put \(N=bm+r\), \(0\le r<b\). For each cell \(I_i\) of integer width \(w_i\), let \(A_i(c)\) be its count in the residual prefix \([c+vj]_b\), \(0\le j<r\). The full count on (3) is \(m w_i+A_i(c)\). Compute \(a_i=\min_{c'\bmod b}A_i(c')\) exactly using the modular rotation extrema algorithm, which takes polynomial time in \(\log(2b)\) by Euclidean reduction even for singleton widths. Public lower counts \(l_i=m w_i+a_i\) are valid simultaneously for every possible translation; they are the largest such lower counts coordinate by coordinate. Generate one categorical draw with masses \(l_i/N\) on the public cells and the remaining mass
\[
               \theta=1-\sum_i l_i/N=(r-\sum_i a_i)/N
\]
on a factorization gate. If it opens, factor \(n\), evaluate \(c\) and all \(A_i(c)\) by ordinary floor sums, then return one cell with weights \(A_i(c)-a_i\), normalized by \(N\theta>0\). This directly samples the exact correction even for a cell of zero residual mass. The resulting marginal has the required counts for the true \(c\). Conditional expected work, after (1), is \(\operatorname{poly}(J,L,\log(2abN))+\theta F(n)\). [Translation extrema and ordinary rotation counts](exact-translation-extrema-for-a-modular-rotation.md#computing-the-extrema)

A full second residue can avoid enumerating singleton cells. All complete blocks give uniform residues; on an independent gate of probability \(r/N\) factor and return \([c+vj]_b\) with \(j\) uniform on \(0,\ldots,r-1\). Otherwise return a uniform residue modulo \(b\). This rate is exactly the common-mass gate above for singletons, because a residual orbit of length \(r<b\) misses some translate of each site. Its mean is at most \(\min(1,bp)\); explicitly it is \(1-bp q^{\,b-1}/(1-q^b)\), obtained by summing the complete-block probabilities \(b p^2\sum_{N\ge1}q^{N-1}\lfloor N/b\rfloor\). In particular the label \(K\) can be retained when applying the small-product work bound. A supplied \(K\) with \(b\mid K+1\) makes this output uniform even for prescribed \(u\).

## Rotation discrepancy for small partitions

Suppose every interval and phase in the length-\(r\) rotation has count within \(\mathcal D\) of \(r|I|/b\). Then \(\theta\le\min(1,r/N,J\mathcal D/N)\), even for partitions selected after \(u,K,e\). A uniform bound over all \(r\) follows from the finite Fourier series of an interval and of the orbit prefix:
\[
           \mathcal D(v)=
             \sum_{0\ne\ell\bmod b}\frac{b}{4|\ell|_b\,|\ell v|_b}.
\]
Indeed the nonconstant interval coefficients have magnitude at most \(1/(2|\ell|_b)\), and the geometric sum on a prefix has magnitude at most \(b/(2|\ell v|_b)\). For uniform unit \(v\), put \(g=(\ell,b)\), \(t=b/g\). The reduced residue \(\ell v/g\) is uniform among units modulo \(t\). Thus the expected value of \(b/|\ell v|_b\) is at most \(2(t/\varphi(t))(1+\log t)=O((1+\log b)^2)\), also at nonprimitive frequencies. Summing \(1/|\ell|_b\) gives \(\mathbb E\mathcal D=O((1+\log b)^3)\). Draw \(e\) uniformly conditional on each reported \(u,K\); its distribution makes \(v\) uniform as well. Equation (2) now pays the stated factorization rate. The exact algorithm uses the extrema above and never sums over these frequencies. [Fourier bounds for interval partitions](finite-partition-labels-on-two-modular-intervals.md#a-single-signed-observation-for-any-cell)

For prescribed \(v\) write \([v]_b/b=[0;c_1,\ldots,c_s]\) in lowest terms. One may take \(\mathcal D\le7\sum_{i=1}^s c_i\). To verify this bound, write \(p_i/q_i\) for the convergents from \(p_0/q_0=0/1\) to \(q_s=b\). On a block of \(q_i\) consecutive orbit indices, compare from the same initial point with the rotation \(p_i/q_i\). From \(|v/b-p_i/q_i|\le1/(q_i q_{i+1})\) the points move by at most \(1/q_i\). The comparison grid has interval-count error at most one, and at most three grid points are within \(1/q_i\) of each boundary. Thus the block error is at most seven. Greedily divide \(r<b\) using decreasing \(q_{s-1},\ldots,q_0\). The remainder before using \(q_i\) is less than \(q_{i+1}=c_{i+1}q_i+q_{i-1}\), so at most \(c_{i+1}\) blocks of this length are needed. This proves the displayed estimate uniformly in \(r,c,I\). A fixed bound on the partial quotients gives \(O(\log b)\) discrepancy; any uniform polynomial bound on their sum also suffices for the stated work, including when choosing among qualifying slopes after \(K\).

For example, for all sufficiently large odd \(n\), choose a Fibonacci number \(b=F_j\asymp n^{1/4}\) and choose \(a\in[\lceil n^{3/4}\rceil,\lceil n^{3/4}\rceil+b)\) congruent to \(F_{j-1}\bmod b\). Consecutive Fibonacci numbers are coprime, and for the ordinary slope \(e=1\) the continued fraction of \(v/b=F_{j-1}/F_j\) has partial quotients at most two. Here \(ab\asymp n\). Since \(B\ge n/(L+1)\), the mean gate cost is at most \(J\,O(\log b)\,(a/B)F(n)\); the deterministic \(F(n)=O(n^{1/4}\operatorname{poly}(L))\) block factor search therefore gives polynomial expected work. This returns the full first residue, its pair total, and a second partition cell chosen after both, with no randomized slope. Bounded inputs can be handled directly. [Verified block factor search](unconditional-costs-for-critical-mixed-clock-residues.md#one-threshold-and-complete-small-prime-searches)
