# Exact sampling of reflected binomial equalities for factored semiprimes

Given the factors of any odd semiprime \(n\), one can sample uniformly from all reflected binomial agreements in any supplied nonempty suffix, in expected polynomial bit work in \(L=\operatorname{bitlen}(n)\). Emptiness is decidable in deterministic polynomial work. The agreements include both pairs of positive bits and pairs of negative bits. The algorithm also gives a relative approximation to their number. Exact counts are available in the bounded-ratio case and under a separate signed-digit condition below. Together with the factoring reduction, the sampler gives an equivalence on odd semiprimes. [Factorization from the reflected agreement sampler](factoring-from-reflected-binomial-equality-distances.md)

Write \(B(x)=[n\mid\binom{2x}{x}]\). For a suffix starting at \(a\ge1\), the allowed odd distances \(d\in[a,n-2]\) correspond bijectively to \(1\le u\le U=\lfloor(n-a)/2\rfloor\) by \(d=n-2u\). We seek \(B(u)=B(n-u)\). If \(U<1\) the set is empty.

## Comparable primes

Write \(n=pq\), \(p\le q\). If \(q\le2p\) the count is obtained exactly in polynomial time. On both arguments \(x=u,n-u\) we have \(0<x<n\), and \(2x<4p^2<p^4\). For \(r\mid n\) prime, its binomial valuation is the sum of the indicators \(J(x/r^i)\), \(i=1,2,3\), where \(J(t)=[\{t\}\ge1/2]\). Enumerate the at most twelve binary indicators and keep the patterns giving equal divisibility bits, using required valuation two when \(p=q\). Each pattern is counted by fixed-dimensional integer points. Introduce one quotient variable \(v\) per tested \(x,r^i\); the remainder \(x-r^i v\) must lie between \(0\) and \((r^i-1)/2\) or between \((r^i+1)/2\) and \(r^i-1\) as specified. Every \(u\) has unique quotients and one pattern. The interval bound on \(u\) is linear. Uniform selection follows by sampling an integer rank and bisecting the exact prefix counts. [Barvinok's fixed-dimensional counting theorem](https://doi.org/10.1287/moor.19.4.769)

The same finite-dimensional proof gives exact counts whenever \(p\ge n^\eta\) for fixed \(\eta>0\), since every relevant prime power is below \(2n\) and its exponent is at most \(2/\eta\). In particular this includes any fixed bound on \(q/p\), with bounded remaining inputs handled directly.

## A single digit restriction on each contributing side

Suppose \(q>2p\). Then \(2x<q^2\) on the full domain. If \(q\mid u\), both arguments fail their \(q\)-divisibility test and hence agree. Otherwise their low \(q\)-residues are nonzero complements, and exactly one side passes \(q\). Equality occurs precisely when that side fails \(p\). Let \(b=(p+1)/2\) and call a nonnegative integer digit-low if all its base-\(p\) digits lie in \([0,b-1]\). These are exactly the integers with no carry in doubling, equivalently \(p\nmid\binom{2x}{x}\). Thus the following two sets partition the agreements.

- The \(\lfloor U/q\rfloor\) multiples of \(q\) in \([1,U]\).
- The images of the digit-low \(x\) with \(x\bmod q\ge(q+1)/2\) in \([1,U]\) and in \([n-U,n-1]\). Use \(u=x\) on the first range and \(u=n-x\) on the second.

The two \(x\)-ranges are disjoint. For any contributing nonmultiple of \(q\), the passing side is unique, so this representation has no multiplicity.

Let \(P=p^j\) be the largest power of \(p\) at most \(q\). It has \(j\ge1\) and \(P<q<pP\). Write \(x=cP+t,\ 0\le t<P\). Since \(x<n=pq\), the high part satisfies \(c<p^2\) and has at most two digits. Its digit-low status is therefore a fixed pair of linear digit bounds. The allowed low parts have \(j\) digits and lie in \([0,M]\) with \(M=(P-1)/2\); the map \(t\mapsto M-t\) permutes them by complementing each digit in \([0,b-1]\). Write
\[
 g(\ell)=\#\{0\le t<\ell:\ t<P,\ t\text{ digit-low}\}.
\]
This function can be evaluated exactly by comparing digits from the most significant end. For a smaller admissible digit followed by \(i\) free digits, there are \(b^i\) completions. Counts on any interval are obtained by subtracting two ranks, and rank bisection gives a uniform admissible word whenever the count is positive. These computations cost polynomially many bit operations even for large numerical \(p\).

Partition each \(x\)-range by its \(P\)-blocks. Handle its first and last block individually, counting the block only once if it is both. A boundary block with a forbidden digit in \(c\) has weight zero. On the other boundary blocks intersect the permitted low parts below with the supplied endpoints and use digit ranks for the exact weight and uniform draw. For each remaining full block put \(v=cP\bmod q\) in \([0,q-1]\) and \(h_q=(q+1)/2\). The passing low parts within \(0\le t\le M\) have the following lengths.

- If \(v<h_q\), a suffix of length \(\ell=\max(0,M+1+v-h_q)\).
- If \(v\ge h_q\), a prefix of length \(\ell=\min(M+1,q-v)\).

Indeed \(P\le q-2\), so this support is too short to see a second switch. The reflection \(t\mapsto M-t\) makes the exact number on either type of full block \(g(\ell)\) whenever \(c\) is digit-low.

## A constant rejection bound on every nonempty suffix

The prefix counts satisfy \(g(2s)\le4g(s)\) for every integer \(1\le s\le M+1\). Choose \(p^i\le s<p^{i+1}\) and \(h_1=\lfloor s/p^i\rfloor\). At least \(\min(h_1,b)\) complete blocks of \(b^i\) admissible words occur below \(s\). Below \(2s\), at most \(2(h_1+1)\) aligned blocks of length \(p^i\) can contribute, each with at most \(b^i\) words. The ratio is at most four since \(1\le h_1\le p-1\) and \(2p/b<4\). Saturation beyond \(M+1\) is allowed in \(g(2s)\).

Group the nonzero lengths by \(s\le\ell<2s\) for dyadic \(s\). There are \(O(L)\) bins. On each of the two residue branches above, the length condition cuts out one integer residue interval, possibly empty, since the length is monotone on that branch. Compute the number \(N_s\) of full blocks in the bin for each range and branch. To do so write \(c=c_0+pc_1\), impose \(0\le c_i<b\) and the supplied interval of full block indices, and impose that \((c_0+pc_1)P-qv_0\) belongs to the required residue interval. The quotient \(v_0\) is unique. This is a bounded polytope in three integer variables. Fixed-dimensional counting also works after restricting the \(c\)-range, giving a uniform block by rank bisection.

Give each such bin envelope weight \(N_s g(2s)\). Give the individual boundary blocks and the multiples of \(q\) their exact weights. Let \(Z\) be the true number of agreements and \(W\) the sum of these computable integer weights. The doubling estimate gives \(Z\le W\le4Z\), so \(W=0\) decides emptiness. Choose a component proportional to its weight. For a full-block bin, choose a uniform block, compute its actual length, and accept with probability \(g(\ell)/g(2s)\). On acceptance sample the admissible low part by rank, using the digit reflection for a suffix. In exact-weight components accept directly and sample uniformly there. Return \(d=n-2u\); on rejection start a fresh trial.

Each individual agreement receives probability \(1/W\) in one trial, so the accepted law is exactly uniform. The mean number of trials is at most four even if the requested suffix has only one agreement. Integer-weight and rational-coin draws use exact random bits with polynomial expected work. There are \(O(L)\) fixed-dimensional counts for preprocessing and polynomially many bit operations in expectation per trial. For \(Z>0\), estimating the acceptance probability to relative error \(\epsilon\) by independent trials and multiplying by \(W\) gives relative error \(\epsilon\) in \(Z\) with failure probability \(\delta\) using \(O(\epsilon^{-2}\log(2/\delta))\) trials for \(0<\epsilon,\delta<1\).

## Exact counts at separated primes with small signed digit sums

For \(q>2p\) a further sufficient condition gives the integer count itself. Supply \(b_0\ge1\) and a signed expansion \(b_0q=\sum_i s_i p^i\) with numerical coefficient sum \(B=\sum_i|s_i|\); the ordinary base-\(p\) expansion with \(b_0=1\) is always available. Charge the number of digit positions used as well. The count costs polynomial work in \(L,b_0,B\) and the number of digit positions. This includes \(q=a_0p^j+e\) with small numerical \(a_0,|e|\) and unbounded \(j\).

Let \(G(T)\) count all digit-low nonnegative integers up through \(T\), with \(G(T)=0\) for \(T<0\). On a whole period \([kq,(k+1)q)\) the desired high-\(q\), digit-low count is \(G(kq+q-1)-G(kq+h_q-1)\). The two end periods of a range cost direct differences of digit ranks. Thus it suffices to sum \(G(kq+c)\) for consecutive \(0\le k<p\) and fixed nonnegative \(c\le q-1\). Split \(k=b_0 w+v,\ 0\le v<b_0\). Put \(c'=c+vq\), and use its ordinary digits \(c'_i\). The integer whose rank is needed is \(T(w)=c'+w\sum_i s_i p^i\).

Pad both expansions with zeros to cover the written positions and the bit length of all \(T(w)<n+q\) in the summation. Put \(c'_{<i}=c'\bmod p^i,\ S_{<i}=\sum_{j<i}s_jp^j\). The signed carries and ordinary digits of \(T(w)\) are
\[
 A_i(w)=\left\lfloor\frac{c'_{<i}+w S_{<i}}{p^i}\right\rfloor,\qquad
 t_i(w)=c'_i+w s_i+A_i(w)-pA_{i+1}(w).
\]
Each \(A_i\) is monotone in \(w\). Since \(w\) varies over an interval of length at most \(p\), the number of integer levels between its extreme values is at most \(2+\sum_{j<i}|s_j|p^{j-i+1}\). Summed over all \(i\) this is \(O(B+\text{number of positions})\), by a geometric sum. Generate all change addresses by exact floor comparisons, including for negative signed prefix sums. Between successive changes of these carries every digit is affine in \(w\). Cut also where a digit changes its status \(t_i<b\), at most once per digit on each piece.

The exact inclusive rank on a resulting piece is
\[
 G(T(w))=\sum_i b^i\min(b,t_i(w))\mathbf1_{\{t_j(w)<b\ \forall j>i\}}
                   +\mathbf1_{\{t_i(w)<b\ \forall i\}} .
\]
It is affine in \(w\) there and can be summed by the integer arithmetic-progression formula. All endpoint, coefficient and rank lengths are polynomial in the indicated inputs. This supplies exact separated-prime counts in the stated signed-digit regime. The sampler and its constant acceptance for general \(q>2p\) use the three-variable bin counts and require no small signed expansion.
