# Evaluating the exponential ordering reading in blocks

Take \(N=pq\) with distinct primes \(5\le p<q\), \(3/2\le q/p\le2\), and \(\chi_8(N)=-1\). Put \(H=\sqrt N\), \(u=1/(4H)\), and \(z=e^{-u}\). The centered exponential reading \(C\) has sign \(\chi_8(p)\) and magnitude at least \(1/(18\sqrt6)\). Its direct geometric estimator \(X\) has variance \(\Theta(H)\). [Signal, estimator and exact geometric draw](exponential-ordering-reading-and-its-fourier-evaluation.md)

**A block of \(B=\lfloor N^{1/4}/64\rfloor\) consecutive indices admits an exact conditional reading in expected \(\operatorname{poly}(\log N)\) bit work per draw. Its variance is \(\Theta(N^{1/4})\).** Here “exact” means the block is drawn from its exact law and the value is returned as a short elementary expression. Fixed absolute precision also costs expected polynomial time in \(\log N\). The mean is the same \(C\), including on blocks containing multiples of both primes.

## The conditional distribution

More generally, let \(1\le B\le H\) be an integer. Draw \(n\) from the original law \(\Pr(n)=(e^u-1)z^n\), and set \(S=B\lfloor(n-1)/B\rfloor\). Then \(\Pr(S=s)=(1-z^B)z^s\) for nonnegative multiples \(s\) of \(B\). With \(m(a)=\mathbf1_{p\mid a}+\mathbf1_{q\mid a}\), the conditional expectation of \(X\) on \(I_s=(s,s+B]\) is
\[
 U_s=-\frac{\sum_{a\in I_s}\chi_8(a)m(a)z^{a-s}}{1-z^B}.
\]
Drawing \(n\) first avoids a loop over blocks. In particular, \(S/H\) has a uniform exponential tail.

## Paying for one block

Use the established short-interval algorithm for the larger prime. For an integer center \(c\), it tests an interval of radius \(\lfloor N^{1/4}/16\rfloor\) for \(q\) in polynomial bit work in \(\log N\) when \(c=O(N)\). The proof uses the known condition \(q\ge\sqrt N\), and candidate divisors are checked by division. [Short-interval lemma with the explicit constant](factor-recovery-from-one-unmodulated-window-mass.md#converting-the-interval-to-exact-factors) · [Harvey and Hittmeir, §2](https://link.springer.com/article/10.1007/s40993-022-00387-w)

Suppose \(B\le\lfloor N^{1/4}/64\rfloor\). It suffices to consider integers \(1\le j\le(s+B)/\sqrt{N/2}\), since both primes are at least \(\sqrt{N/2}\). If \(jq\in I_s\), intersect \(I_s/j\) with \([\sqrt N,\sqrt{2N}]\) to get a candidate interval for \(q\). If \(jp\in I_s\), take the integer endpoints \(l,v\) of \(I_s/j\) intersected with \([\sqrt{N/2},\sqrt N]\). When the interval is nonempty its image for \(q\) has integer endpoints \(\lceil N/v\rceil,\lfloor N/l\rfloor\). Its width is at most \(N(v-l)/(lv)\le 2B/j\). In each case a nearest integer midpoint gives radius at most \(B\). Empty intervals are skipped. All the endpoint roundings can be decided by integer comparisons.

If any verified proper factor is found, both primes are available and integer division lists their multiples in \(I_s\). In this width range there is at most one per prime. A multiple of \(N\) receives multiplicity two. If no factor is found, the two interval tests for every \(j\) certify that the numerator is zero. There are \(O(1+(s+B)/H)\) tests with clipped centers \(O(H)\). The exponential tail of \(S/H\) pays for the number of tests and for the bit length of all endpoints. The resulting expression has \(O(1)\) terms and \(1-z^B\gg B/H\), so \(O(\log N)\) guard bits suffice for fixed absolute error. The statement concerns sufficiently large \(N\) so the indicated integer width is positive.

## How many block readings are informative

For all \(1\le B\le H\), there are at most three multiples in any block counting multiplicity, and \(1-z^B\asymp B/H\). Hence \(|U_S|\ll H/B\). Conditional Jensen gives \(\mathbb E|U_S|\le\mathbb E|X|=O(1)\), so \(\operatorname{Var}(U_S)\ll H/B\).

For \(B\le H/4\), the block containing \(p\) contains no other multiple of either prime since \(p>H/4\) and \(q-p\ge H/\sqrt6\). This block has probability \(\asymp B/H\), its value has magnitude \(\asymp H/B\), and its sign is opposite to \(C\). This proves the matching variance lower bound. For \(H/4<B<p\), the empty first block has probability bounded below and gives the lower bound \(\operatorname{Var}(U_S)\gg1\). For \(p\le B\le H\), the first block contains only \(p\), giving that bound again.

For \(B=o(H)\) the chance of drawing any contributing block is \(O(B/H)\). Indeed, a block containing \(j\ell\), \(\ell=p,q\), has mass at most \((1-z^B)z^{j\ell-B}\); sum this over \(j\ge1\) and both primes. Thus \(o(H/B)\) independent draws return only zeros with probability tending to one. Conversely \(O(H/B)\) draws suffice for fixed accuracy below half the signal bound with constant confidence. At the width evaluated above, this is \(\Theta(N^{1/4})\) draws.

With \(W=L_N[1/4,O(1)]\), a block average using \(O(W)\) draws needs width \(\Omega(H/W)\). The short-interval calculation pays for width of order \(N^{1/4}\) in polynomial-logarithmic expected work. These are different scales. The calculation improves on independent index sampling for this observable and does not establish the target factoring bound.
