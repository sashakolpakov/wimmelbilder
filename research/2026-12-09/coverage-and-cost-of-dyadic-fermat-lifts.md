# Coverage and cost of dyadic Fermat lifts

Let \(R=2^n\), and let \(N=pq\) for distinct odd primes \(p,q\in[R,2R)\). The full input gives the starting sum \(\lceil2\sqrt N\rceil\). Low residue classes give progressions in which the sum \(p+q\) might lie. For the first \(E\ge1\) lifts in each progression, exact geometric coverage depends only on the odd part of the difference and the real sizes of the operands. The corresponding numerical cost can be reduced by batching the sum levels across each progression. These statements distinguish a genuine factor sum lying on a tested level from other ways a modular collision might return a divisor. [Earlier low-residue line census](factor-pair-coverage-of-lines-from-truncated-products.md)

## Exactly which pairs lie on the levels

For each \(j=1,\ldots,n\) set \(S=2^j\). Enumerate the at most four odd roots \(a^2=N\bmod S\) by successive binary lifting. For each root use the first \(E\) integers \(k\ge\lceil2\sqrt N\rceil\) with \(k=N/a+a\bmod S^2\), computing the inverse modulo \(S^2\). Integer square roots, the four root lifts per level and the first point of each progression have polynomial bit cost in \(n\). An empty root set contributes no progression. All sums are candidate levels and can be verified with the quadratic \(X^2-kX+N\).

For a true pair the sum congruence implies \(S^2\mid(p-a)(q-a)\). At least one factor is divisible by \(S\), since both valuations below \(j\) would give valuation less than \(2j\). Then \(pq=a^2\bmod S\) and oddness of \(a\) force both factors into the class of \(a\bmod S\). Conversely, if \(S\mid p-q\), their common residue \(a\) is an enumerated root and the two differences have product divisible by \(S^2\). This proves the congruence in both directions and allows any fixed lift of the root. The true sum belongs to the selected \(E\) levels precisely when it has this residue and \(p+q-2\sqrt N<E S^2\). The ceiling does not change that strict inequality for integer levels. The easiest eligible level is \(j=v_2(|p-q|)\), which is at least one and less than \(n\). Therefore the exact hit condition is

\[
 \operatorname{oddpart}(|p-q|)<(\sqrt p+\sqrt q)\sqrt E .
\]

## Counting the covered semiprimes

Write \(H\) for the number of primes in the dyadic interval, with \(H\asymp R/n\) as \(n\) grows. For \(1\le E\le R\) there is an absolute lower bound \(c\sqrt{E/R}\) on the covered fraction for sufficiently large \(R\). Choose the smallest power of two \(S\ge\max(2,\sqrt{R/(4E)})\). All pairs in a common class modulo \(S\) qualify, because \((\sqrt p-\sqrt q)^2<R/4\le E S^2\). Counting distinct pairs in the \(S\) classes gives a fraction at least \((H^2/S-H)/(H(H-1))\ge1/(2S)\) once \(H\ge2S\). The last condition holds uniformly over this range of \(E\) for sufficiently large \(R\). [Prime counting asymptotic](https://dlmf.nist.gov/27.2.E3)

For an upper bound put \(U=\min(R,\sqrt{8RE})\). Each qualifying positive difference has the form \(2^j u<R\) for odd \(u\le U\). There are \(O(U[1+\log(R/U)])\) such differences. Indeed the count at level \(j\) is at most \(\min(U,R/2^j)\); the large-\(j\) tail is a geometric sum. Each difference has at most \(H\) possible smaller prime endpoints. Division by \(\binom H2\) bounds the covered fraction by the minimum of one and

\[
 O\!\left(n\sqrt{E/R}\,[1+\log(R/E)]\right),\qquad 1\le E\le R .
\]

The lower and upper estimates concern actual distinct semiprimes and have the same power of \(E/R\) up to logarithmic factors. They use no independence of the dyadic prime residues and spacings. The real starting value can depend on every bit of \(N\).

## Weighted sums and the cost of trying slopes

Take a written collection of positive coprime odd coefficients \((a,b)\) with \(m=\max(a,b)\le R\). Give each pair an integer allowance \(E_{a,b}\ge1\). Replace the two operands in the lift construction by \(ap,bq\), the product by \(abN\), and the lower sum by \(\lceil2\sqrt{abN}\rceil\). Include every level \(j\) through the bit length of \(2mR\). Since \(m\le R\) and the odd primes in this range exceed \(R\), these two weighted operands are distinct for distinct primes. Their sum is reached exactly when

\[
 \operatorname{oddpart}(|ap-bq|)<(\sqrt{ap}+\sqrt{bq})\sqrt{E_{a,b}} .
\]

For a fixed slope, there are \(O(\sqrt{mRE_{a,b}}\log(2mR))\) possible signed differences by their dyadic decomposition; this upper bound remains valid if the allowance exceeds the physical range. For each such difference, the solutions of \(ap-bq=d\) form an integer line with steps \((b,a)\). At most \(1+R/m\) ordered pairs fit in the box. Dividing the union bound by \(\binom H2\) gives covered fraction at most

\[
 \min\!\left(1,\; O\!\left(\frac{n^3}{\sqrt R}
             \sum_{(a,b)} \sqrt{\frac{E_{a,b}}{\max(a,b)}}\right)\right).
\]

Both orientations of the unknown pair are allowed. The bound applies even if the input guides the choice of slope or level inside these menus. For all coprime odd coefficients of height at most \(A\le R\) with a common allowance \(E\), there are \(O(m)\) slopes of exact height \(m\), giving \(O(n^3 A^{3/2}\sqrt{E/R})\). In particular subpolynomial numerical height and subpolynomial allowances cannot give geometric coverage of every balanced input. A few very large input-dependent coefficients or a different rule for choosing distant lifts require a separate analysis.

## A common odd-order base for all dyadic strides

For an odd composite \(N\) there is an expected \(\widetilde O(\sqrt E\,\operatorname{poly}(\log N,\log(2E)))\) bit procedure returning either a proper divisor or a unit of odd multiplicative order greater than \(E\) in the full residue group. First detect a perfect power by testing integer roots up to the bit length, returning its proper base if found. The remaining input has at least two distinct prime divisors.

Draw \(g\) uniformly in \([1,N-1]\) and check its gcd with \(N\). On the unit branch set \(h=g^{2^L}\), where \(L\) is the bit length of \(N\). This removes every 2-primary component. Search for \(h^d=1\) with \(1\le d\le E\) by sorted baby and giant steps, taking \(s=\lceil\sqrt E\rceil\), baby indices \(0\le i<s\) and giants \(h^{js}\) for \(1\le j\le\lceil E/s\rceil\). A repeated baby already gives a positive relation of length at most \(E\). Otherwise each equality specifies a unique baby index, and the last block is clipped to \(d=js-i\le E\). Without a relation return \(h\).

If a relation exists, let \(d_o\) be its odd part. It annihilates \(h\) and hence the odd-order component of \(g\), on which the original \(2^L\)-power map is invertible. Conditional on \(h\) and this deterministic relation, the 2-primary components of the uniform unit \(g\) at the distinct prime powers remain independent and uniform. Raising them to \(d_o\) is an automorphism. At each odd \(p^e\Vert N\) the valuation of the order of such a component has largest atom \(1/2\), as its 2-primary subgroup is cyclic of order \(2^{v_2(p-1)}\). Reduction modulo \(p\) preserves that order because the reduction kernel has odd order. With probability at least \(1/2\) two fixed distinct residue primes have unequal order valuations. In that case the gcds \(\gcd((g^{d_o})^{2^k}-1,N)\), \(0\le k\le L\), reveal a proper divisor. Retry a failed trial with fresh randomness. Each trial succeeds with probability at least one half, including the immediate nonunit and large-order cases. This proof uses the earlier global relation search and the conditional squaring argument. [Global order search](round59_conductor_coverage.md#2-a-deterministic-global-relation-finder) · [Splitting distinct prime-power components](round42_root_construction.md)

## Batching complete progressions

For a written set of lift progressions choose the common odd-order unit against the largest allowance, or return its factor immediately. In a progression \(k=k_0+S^2 i,\ 0\le i<E_{a,b}\), the unit \(t=h^{S^2}\) has the same global order as \(h\). If \(k=ap+b(N/p)\) for a proper prime divisor \(p\), then \(a+bN-k=(p-1)(bN/p-a)\), giving \(t^i=h^{a+bN-k_0}\bmod p\). Negative exponents are computed using the known inverse. Global equality can occur for at most one index in this progression.

The existing shared-interval algorithm applies with baby powers of \(t\) and the single target \(Y=h^{a+bN-k_0}\). For clarity, split the indices into chunks of \(s=\lceil\sqrt{E_{a,b}}\rceil\). Build the monic baby polynomial with roots \(1,t,\ldots,t^{s-1}\); these roots are globally distinct. For the full chunks evaluate that polynomial at \(Yt^{-js}\) by monic multipoint evaluation. Treat a shorter final chunk with its corresponding polynomial. At a global baby match record the true index of that equality and use the derivative value to test all other babies in that chunk. A proper gcd of any tested product gives a divisor. If the gcd is \(N\), scanning the chunk gives a proper divisor because every remaining individual difference is nonzero modulo \(N\) and some are nonunits. Only one such scan is needed before return. At the recorded global equality solve \(aX^2-kX+bN=0\) over the integers and verify any proper divisor. No lower bound on orders modulo the separate prime factors is required.

The expected work is quasi-linear in the square root of the largest allowance for base setup, plus \(\widetilde O(\sqrt{E_{a,b}})\) per nonempty written progression, times polynomial work in the input and exponent bit lengths. Count every tested level \(j\), root and coefficient pair. Root discovery and arithmetic progression construction at each \(j\) are also charged. Empty menus can be skipped. The geometric coverage results give a sufficient success family for this batching method. They place no upper bound on the separate divisors that can be exposed by setup or by incidental modular collisions. Further reuse between different progressions could also change the sum of their individual processing costs. [Shared baby steps, derivative and verification](shared-exponent-intervals-for-factor-witnesses.md#combining-explicit-candidate-intervals)
