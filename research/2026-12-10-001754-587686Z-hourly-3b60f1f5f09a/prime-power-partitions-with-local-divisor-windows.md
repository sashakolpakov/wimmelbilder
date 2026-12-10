# Prime-power partitions with local divisor windows

Let \(n\ge2\) be an integer; the factorization of one is empty. Primality testing and exact perfect-power tests either finish a prime input or return a proper factor of a nontrivial perfect power. It therefore suffices to consider composite \(n\) that is not a prime power; applying the stronger perfect-power preprocessing is optional. All remaining claims have no balance or prime-count promise.

Put \(L=\lceil\log_2(2n)\rceil\), \(W=\lceil n^{1/4}\rceil\), and \(M=W^3\). For a prime power \(d=p^j\mid n\), \(j\ge1\), define
\[
 e_d=\min(d,n/d),\qquad r_d=\frac{M}{e_d-1},\qquad
 \Lambda(d)=\log p,\qquad \mathcal T(t)=\max(1-|t|,0).
\]
Here and throughout, \(\log\) is natural. Since \(n\) is not itself a prime power, each such \(d\) is proper, \(e_d\ge2\), and \(0<r_d\le M\). Define the public integer-grid function
\[
 A_g=\sum_{\substack{d\mid n\\d\text{ a prime power}}}
                      \Lambda(d)\,\mathcal T(g-r_d),\qquad 0\le g\le M.       \tag{1}
\]
The sum in this definition is not supplied as an input list.

There is a deterministic algorithm that, at any written \(g\), produces the exact expression for \(A_g\) as a polynomial-size positive rational linear combination of logarithms of named primes. Its bit cost is polynomial in \(L\), and evaluating that expression to absolute error \(2^{-b}\) costs \(\operatorname{poly}(L,b)\). Whenever \(A_g>0\), the same computation supplies a verified proper factor of \(n\). The complete total is exactly
\[
                              \sum_{g=0}^{M}A_g=\log n.                       \tag{2}
\]
This is an acquired point operation with a public normalizer. It does not acquire the grid prefixes or a draw from the normalized grid law. Constant-absolute prefix readings would, however, factor every input with polynomially many calls. We prove that receiver below and identify the arithmetic term still present in those prefixes.

## The complete divisor-window terminal applies to arbitrary inputs

We use the existing complete small-root terminal: in polynomial bit work, list every divisor \(q\mid n\), \(q\ge\sqrt n\), in a written interval of radius at most \(n^{1/4}/32\). Primality of \(q\), or semiprimality of \(n\), is unnecessary. [Complete divisor windows](semiprime-factorization-from-constant-accuracy-long-window-densities.md)

For clarity, its divisibility argument is independent of those promises. Let the interval center be an integer \(a\), set \(t=L+2\), and use the \(2t\) polynomials
\[
 n^{t-i}(x+a)^i\quad(0\le i<t),\qquad
 x^j(x+a)^t\quad(0\le j<t),
\]
with coefficient coordinates scaled by the appropriate powers of an integer radius \(V\le n^{1/4}/32\). The lattice determinant is \(n^{t(t+1)/2}V^{t(2t-1)}\). LLL supplies a nonzero integer polynomial \(Q\) of degree below \(2t\) such that at every integer \(|x_0|\le V\)
\[
 |Q(x_0)|\le\sqrt{2t}\,2^{(2t-1)/4}
                         n^{(t+1)/4}V^{t-1/2}<n^{t/2}.                     \tag{3}
\]
The strict inequality follows by substitution: the ratio to \(n^{t/2}\) is at most \(\sqrt{2t}\,2^{(2t-1)/4}32^{-t+1/2}n^{1/8}<1\). If \(q=a+x_0\mid n\), every basis value is divisible by \(q^t\). For \(q\ge\sqrt n\), (3) forces \(Q(x_0)=0\). List the integer roots and verify the corresponding divisors by division, retaining only those in the specified interval and range. The dimensions, coefficient heights, LLL work and integer-root extraction have polynomial bit bounds. A bounded set of small inputs can be handled directly when the rounded radius would be zero.

## A point uses only a constant number of windows

For the query \(g\), nonzero weight is possible only when \(r_d\in(g-1,g+1)\). Define the closed, clipped interval
\[
 r_-=\max(0,g-1),\qquad r_+=\min(M,g+1).
\]
The larger member of the divisor pair is \(q=n/e_d\ge\sqrt n\). Expressed in the coordinate \(r_d\), it is
\[
                            q(r)=\frac{nr}{M+r},\qquad
                         0\le q'(r)=\frac{nM}{(M+r)^2}\le\frac nM\le W.     \tag{4}
\]
Thus all possible larger divisors lie in the rational interval \([q(r_-),q(r_+)]\), of length at most \(2W\). Intersect it with \([\lceil\sqrt n\rceil,\lfloor n/2\rfloor]\), round outwards, and cover it by a constant number of the complete windows above. The number is an absolute constant because their integer radius is a fixed fraction of \(n^{1/4}\). Exact rational endpoint arithmetic has \(O(L)\)-bit inputs.

Collect and deduplicate all resulting divisors \(q\) in the original clipped interval. For each, form both \(q\) and \(n/q\), deduplicate these candidate values as well, and test each for being a prime power. Integer roots for exponents through \(L\), followed by primality tests of the roots, identify every prime power \(d=p^j\) and its unique prime base \(p\). Compute its rational \(r_d\) and its exact triangle weight, discarding weight zero. This procedure includes both prime-power members when both members of a pair qualify, and counts a repeated member only once.

Every positive term of (1) appears in this list by (4) and completeness of the window terminal. Conversely, the divisibility, prime-power and triangle tests admit only terms of (1). There are polynomially many listed candidates; a nonzero polynomial in (3) has only polynomially many integer roots. The returned expression for \(A_g\) is therefore exact and has polynomial bit size. A named prime base \(p\) of any positive term is a proper divisor of \(n\), providing the asserted factor witness. A query may also discover a useful divisor when its final value is zero; nothing requires such discoveries to be suppressed.

## Exact total and an optional point coin

For any \(r\in[0,M]\), the two adjacent integer triangle weights sum to one, including the integer-endpoint convention. Therefore
\[
 \sum_{g=0}^{M} A_g
       =\sum_{p^j\mid n}\log p
       =\sum_{p^a\parallel n}a\log p=\log n.
\]
This equality is a proof of the normalizer; its right side is computable without the factors.

In particular \(0\le A_g/\log n\le1\). Certified logarithm evaluations and a fresh uniform tape give an exact point coin of that probability in polynomial expected bit work. If desired, on a head select a listed \(d\) with probability proportional to \(\Lambda(d)\mathcal T(g-r_d)\). Every positive triangle coefficient is at least \(1/n\), because it is an integer numerator divided by \(e_d-1\). Thus any positive point mass is at least \((\log2)/n\), and this finite conditional choice requires only \(O(L)\) additional normalization guard bits.

Drawing \(g\) uniformly from \(\{0,\ldots,M\}\) and using this coin has head probability exactly \(1/(M+1)\). Conditional on a head, its marked prime power has law \(\Lambda(d)/\log n\), after summing over \(g\). This is an explicit implementation with \(M+1\) expected proposals, not a polynomial-cost normalized sampler. The known normalizer alone does not remove that rejection cost. Other algorithms are not ruled out by this invoice.

## The exact prefix contains a truncated lcm/gcd

Let \(P_m=\sum_{g=0}^{m}A_g\), for \(0\le m\le M\). Summing the triangle at a fixed center gives
\[
 P_m=\sum_{p^j\mid n}\log p\;
                        \operatorname{clip}(m+1-r_{p^j},0,1).              \tag{5}
\]
For \(1\le m\le M\), put \(a=1+M/m\). The part having full weight is exactly the prime-power mass in the central divisor interval
\[
                              a\le d\le n/a.                              \tag{6}
\]
It is empty when \(a^2>n\). Otherwise define
\[
 W_n(X)=\sum_{\substack{p^j\mid n\\p^j\le X}}\log p
       =\log\gcd\bigl(n,\operatorname{lcm}(1,\ldots,\lfloor X\rfloor)\bigr),\tag{7}
\]
with the empty lcm equal to one. Then the mass in (6) is
\[
                 W_n(\lfloor n/a\rfloor)-W_n(\lceil a\rceil-1).            \tag{8}
\]
The remaining part of (5) uses only centers \(m<r_d<m+1\), with weight \(m+1-r_d\). It is acquired by the same local-window algorithm on that interval. A center at \(m\) belongs to the full mass, and a center at \(m+1\) has weight zero. At \(m=0\), evaluate the single point directly.

For \(X\ge1\), equation (7) follows prime by prime: the lcm contains \(p\) to exponent \(\lfloor\log_p\lfloor X\rfloor\rfloor\), clipped at \(v_p(n)\) by the gcd. Smaller cutoffs give zero. The final value \(W_n(n)=\log n\) is known, but its cutoff values are not supplied by that identity. Thus even this exact partition leaves a specific arithmetic prefix in (8), plus a boundary term that is already priced. No computation of the large lcm is claimed.

## Constant-absolute prefix readings factor every input

Suppose a source returns a reading of any written \(P_m\) with absolute error at most \(1/100\), without a factor list. This is a raw sum on the grid in (1), not a reading of \(P_m/\log n\).

At least one prime-power divisor exists. For each of its centers, one adjacent integer triangle weight is at least \(1/2\). Thus some atom has
\[
                        A_g\ge(\log2)/2>1/3,\qquad
                             \sum_g A_g=\log n\le L.                       \tag{9}
\]
Start with the grid interval \([0,M]\), bisect retained intervals, and estimate each child's mass by subtracting two prefix readings. Use the exact value zero for the prefix at \(-1\). Keep a child if its estimated mass is at least \(1/4\). Each difference has error at most \(1/50\). Every ancestor of the atom in (9) survives, whereas each retained interval has actual mass at least \(23/100\). At every level the retained intervals are disjoint, so there are at most \((100/23)\log n<5L\) of them. There are \(O(L)\) levels and hence \(O(L^2)\) prefix calls.

At a retained singleton the mass is positive. Apply the already acquired point contractor to that singleton; it supplies a verified proper factor, without another conditioning step or an unknown acceptance probability. Primality and perfect-power preprocessing handles the cases excluded at the start. Recursing on the returned factors gives the full factorization with polynomial overhead and polynomially many calls, always on inputs no larger than the original one.

If each requested estimate instead satisfies the error promise with conditional probability at least \(2/3\), use independent median amplification to failure \(O(L^{-2})\) per call. Cap the retained width at \(6L\) and the queries at a fixed sufficiently large multiple of \(L^2\). Abort and restart on overflow or no surviving leaf; also restart if the final point does not yield a factor. A union bound on the adaptive calls gives a constant probability of an entirely correct round. Bad readings cannot create an unbounded conditional loop, and every factor is checked. The additional amplification costs \(O(\log L)\) per reading. This gives a verified expected-cost reduction from such a uniformly priced prefix source.

In particular, an actual supplier of these constant-absolute prefixes at classical expected \(L_n[1/4,O(1)]\) cost would yield that all-input factoring bound, up to logarithmic factors. This manuscript acquires the local points and their exact total and boundary terms. It does not acquire the prefixes, the truncated lcm/gcd values, or a normalized draw at that cost. The prime-power marking and the local-window partition were developed in discussion.
