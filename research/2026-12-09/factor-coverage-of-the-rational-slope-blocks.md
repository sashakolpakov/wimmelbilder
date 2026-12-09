# How often the rational-slope blocks contain a prime factor

For \(R=2^n\), consider the distinct semiprimes \(N=pq\) with both primes in \([R,2R)\). Using \(N\) and \(R\), one can print \(O(H^2)\) intervals of length at most \(\sqrt R\) and recover every factor in those intervals. The fraction of this population on which a printed interval contains a prime factor is

\[
                         \Theta(H^2/\sqrt R).
\]

The constants are absolute, uniformly for integers \(H\ge128\) with \(4H^3\le T=\lfloor\sqrt R\rfloor\), as \(R\) tends to infinity. Requiring **both** prime factors to lie in printed intervals gives the same order of magnitude. The intervals are the exceptional blocks from the [quotient-interval construction](recovering-local-multiples-from-unlocated-quotient-intervals.md#finding-the-blocks-whose-slopes-have-a-small-denominator).

## Finding and testing the intervals

Partition the addresses \([R,2R)\) into blocks of \(T\) integers with a possibly shorter last block. Set \(K=\lfloor T/H\rfloor\). For each reduced \(u/b\) with \(1\le b<H\) and \(0\le u\le5b\), mark the blocks whose real midpoint \(A\) satisfies

\[
                         |bN/A^2-u|\le 2/K.                         \tag{1}
\]

The slope \(N/A^2\) is decreasing, with absolute derivative between \(1/(4R)\) and \(8/R\). Binary search finds the range of midpoint indices satisfying (1) for each fraction. The range has \(O(1+R/(bKT))\) blocks. Summing over the \(O(b)\) numerators at each denominator and using \(KT\asymp R/H\) gives \(O(H^2)\) occurrences, including duplicates. Enumeration costs \(O(H^2\,\mathrm{poly}(\log N))\) bit operations.

Each factor in this band has \(n+1\) binary digits. Write \(L=\operatorname{bitlen}(N)\le2n+2\) and \(w=\lfloor n^2/L\rfloor\). Then \(w\ge n/2-2\), so a block meets at most five aligned low-bit windows of width \(2^w\). In each window the high bits of the candidate divisor are known. The monic univariate unknown-divisor lattice construction lists every possible divisor there in \(\mathrm{poly}(L)\) bit work, including unsuccessful windows. Check divisibility, properness and membership in the original marked block for every returned integer. Thus the same \(O(H^2\,\mathrm{poly}(\log N))\) budget covers factor recovery. [Exact window size and lattice proof](semiprime-recovery-2026-12-01/factor-recovery-from-affine-outside-window-projections.md#2-the-small-root-receiver-and-a-uniform-proof)

## Upper bound on the population

Let \(P_R\) be the number of primes in \([R,2R)\). The prime number theorem gives \(P_R\asymp R/\log R\). For an interval of length \(V>1\) with positive left endpoint, the Brun–Titchmarsh inequality at modulus one gives an upper bound \(2V/\log V\) for its prime count, up to a single endpoint. Below we can enclose a clipped interval in a positive interval of the indicated full length. [Prime number theorem](https://dlmf.nist.gov/27.2.E3) · [Montgomery and Vaughan, equation (1.12)](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf#page=3)

If the block containing \(p\) is marked then \(|p-A|\le T/2\) and \(N/p^2=q/p\). The derivative bound and (1) give

\[
                   |bq-up|\le p(2/K+4bT/R)=O(HT).
\]

For fixed \(p,b,u\), the interval for \(q\) has length \(O(HT/b)\). Enlarge it to a length comparable to \(HT/b\), between \(T\) and \(O(HT)\), so its logarithm is comparable to \(\log R\). The prime upper bound gives \(O(HT/(b\log R))\) choices. Summing over \(O(b)\) numerators for each \(b<H\) gives \(O(H^2 T/\log R)\) choices per \(p\). Dividing by \(P_R-1\) bounds the proportion of ordered distinct prime pairs by \(O(H^2/\sqrt R)\). A union bound gives this estimate when either prime may be in a marked block.

## Matching lower bound

Write \(h=\lfloor H/32\rfloor\), \(D=HT/64\). Make a record \((u,p)\) for every integer \(h/2\le u\le h\) and prime \(p\in[R,2R)\). Group the numerical products \(up\) in half-open bins of width \(D\). Their range requires \(O(hR/D)\) bins, and the number of records is comparable to \(hP_R\). By Cauchy–Schwarz the number of ordered record pairs in common bins is at least

\[
                       c\,D h P_R^2/R                              \tag{2}
\]

for some absolute \(c>0\). Write \((u,p),(b,q)\) for such a pair, so \(|up-bq|<D\). We bound repeated representations before counting semiprimes.

Choose a sufficiently large absolute integer \(G\). The number of ordered multipliers \(u,b\) in this range with \(\gcd(u,b)\ge G\) is at most \(\sum_{g=G}^h\lfloor h/g\rfloor^2=O(h^2/G)\). For each such \(u,b,p\), the possible \(q\) lie in an interval of length \(2D/b\asymp T\). The prime upper bound gives \(O(D/(h\log R))\) choices for \(q\). The contribution from these multiplier pairs is at most

\[
              O\!\left(\frac{h^2}{G}\,P_R\,\frac{D}{h\log R}\right).
\]

By the lower bound on \(P_R\), this is at most half of (2) for a fixed \(G\) independent of \(R,H\). The diagonal \(p=q\) forces \(u=b\), since \(D<R\). Its \(O(hP_R)\) records are \(o(DhP_R^2/R)\) uniformly in the allowed range.

For a fixed remaining \(p,q\), any two witnessing ratios satisfy

\[
                        |u b'-u'b|<2hD/p<1.
\]

The last inequality follows from \(4H^3\le T\) and \(T^2\le R\). Thus the ratios have one reduced value. Since \(\gcd(u,b)<G\), fewer than \(G\) positive lifts remain. We have proved (2), up to a constant, also for the number of distinct ordered prime pairs.

Every such \(p\) belongs to a marked block. Indeed at its midpoint,

\[
      |bN/A^2-u|\le D/p+4bT/R\le (9/64)H/T<2/K .
\]

Reducing \(u/b\) only decreases the left-hand side, and the reduced numerator is within the enumerated range since \(u/b\le2\). Exchanging \(p,q\) and \(u,b\) proves that the block containing \(q\) is marked as well. Dividing (2) by \(P_R(P_R-1)\) now gives \(\Omega(Dh/R)=\Omega(H^2/\sqrt R)\). The two symmetric incidence events have the same fractions for unordered distinct pairs as for ordered ones, by unique prime factorization.

The bins and multiplier records are used only to count coverage in the proof. The algorithm constructs its list from \(N,R,H\). For \(H=\exp(O((\log N)^{1/4}(\log\log N)^{3/4}))\), the list is affordable at that scale and covers a fraction \(R^{-1/2+o(1)}\), or \(N^{-1/4+o(1)}\) in this balanced population. The count concerns factors in the marked addresses. Coefficient gcds and modular-order tests from the quotient-interval construction can reveal a factor elsewhere, and their all-input success remains open.
