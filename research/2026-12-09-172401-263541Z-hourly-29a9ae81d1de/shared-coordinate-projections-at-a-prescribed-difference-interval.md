# Shared-coordinate projections at a prescribed difference interval

Fix \(n\ge2\), \(L=\lceil\log_2(2n)\rceil\), and a positive integer constant \(C\). In the common-coordinate experiment, \(w_1=x+c_1y_1,\ w_2=x+c_2y_2\) with units \(c_1,c_2\bmod n\). Each constraint \((y_iP_k(x))^L=0\bmod n\) uses \(P_k(X)=\prod_{j=1}^k(X-j)\). Take \(b\) independent uniform constrained triples and condition on equality of their reported pairs. Further require \(d=w_2-w_1\bmod n\) to lie in a prescribed cyclic interval \(I\) of \(H\) sites, \(1\le H\le n\). All interval locations are allowed. Assume \(k\ge1,\ 1\le b\le Ck\), both supplied in binary. [Common-coordinate model and its local fibers](coupled-projections-of-modular-lines-with-a-common-coordinate.md)

Let \(F(n)\ge1\) bound the expected bit cost of a verified full factorization of \(n\). An explicit public integer \(A=\exp(O_C(L/\log(2L)))\) below gives an exact sampler for the pair on the prescribed interval with expected bit cost
\[
           \operatorname{poly}_C(L,\log(2k))\left[1+
                        \frac A H(1+F(n))\right].                         \tag{1}
\]
In particular every \(H\ge n^\varepsilon\) for fixed \(\varepsilon>0\) has polynomial expected cost using subexponential verified factorization. No bound on the number of prime factors is needed. A separate test yields polynomial cost for intervals of any length near certain rational multiples of \(n\). If \(k\ge n\), draw uniform \(d\in I\) and independent uniform \(w_1\bmod n\). Henceforth \(k<n\). [Lenstra and Pomerance, *A rigorous time bound for factoring integers*](https://www.cs.umd.edu/~gasarch/TOPICS/factoring/rigorous.pdf)

## A positive expansion on the fixed interval

Let \(\lambda=(1+1/k)^b-1<3^C\). Call \(p\mid n\) active when \(p>k\). At an active prime the relative factor before normalization is \(1+\lambda\mathbf1_{p\mid d}\mathbf1_{[w_1]_p\notin[1,k]}\), where \([w_1]_p\) is the canonical residue. Indeed \(x\bmod p\) has the \(k\) menu choices and one further choice exactly on that event. At the other primes the fiber size is constant. Marginalizing a uniform \(w_1\), put \(v_p=\lambda(1-k/p)\). For each squarefree product \(S\) of active primes set \(v_S=\prod_{p\mid S}v_p\), including \(v_1=1\). Let \(m_I(S)\) count multiples of \(S\) in \(I\). The relative normalizer is
\[
           Z_I=\frac1H\sum_{d\in I}\prod_{\substack{p\ {\rm active}\\p\mid d}}
                     (1+v_p)=\sum_S v_S\,\frac{m_I(S)}H\ \ge1.          \tag{2}
\]
Select \(S\) proportional to the terms of (2), then choose \(d\) uniformly among its multiples in \(I\). Independently draw a uniform residue for \(w_1\) outside the menu at each \(p\mid S\). Combine these by CRT to get a residue \(u\bmod S\), then choose \(w_1=u+S j\bmod n\) with \(j\) uniform modulo \(n/S\). Return \(w_1,w_1+d\bmod n\). This leaves all unselected components and all higher digits of \(w_1\) at selected primes uniform with the required independence. Every term in the product expansion then has its original coefficient. To count and select multiples, unwrap \(I\) as \(H\) consecutive integers and use integer division, since \(S\mid n\).

A reference draw of a factored \(S\) with probabilities \(v_S/(S Z_0)\), \(Z_0=\prod_p(1+v_p/p)\), is available without factoring \(n\). Use \(R=3^C\) independent uniform residues modulo \(n\). Factor their gcds with \(n\) by trial division and consider each distinct exposed active prime once. It appears with probability \(\pi_p=1-(1-1/p)^R\), independently over \(p\) by CRT. Retain it with independent probability \(v_p/((p+v_p)\pi_p)\), valid because \((1-1/p)^{-R}\ge1+R/p\). The retained product has the reference law. Each search is bounded up to bit factors by one plus the largest prime in its gcd, of mean at most \(1+\omega(n)\). Also \(1\le Z_0\le(1+L)^R\) by \(\sum_{p\mid n}1/p\le\log(1+L)\), using the ordered primes \(p_i\ge i+1\).

## Splitting the divisor sum at the interval length

Put \(Z_1=\prod_p(1+v_p)\), with products over active primes. Use an integer \(A\ge Z_1\). In particular \(A=(1+R)^U\) works with \(U\) the smaller of the largest integers \(u\ge0\) satisfying \((k+1)^u\le n\) and \((u+1)!\le n\), respectively. Both inequalities hold at the number of active primes. The factorial bound gives \(U=O(L/\log(2L))\). Known prime powers may be removed when bounding the remaining count, multiplying \(A\) by upper bounds for their actual factors \(1+v_p\) at the known active primes.

Use two proposal branches, chosen with relative probabilities \(2\) and \(A/H\).

* On the first branch draw \(S\) by the reference. Reject if \(S>H\). Otherwise accept with probability \(S m_I(S)/(2H)\), at most one since \(m_I(S)\le H/S+1\).
* On the second branch factor \(n\). Draw \(S\) under the product law \(v_S/Z_1\) by retaining each active prime with probability \(v_p/(1+v_p)\). Reject unless \(S>H\) and \(m_I(S)=1\). Finally accept with probability \(Z_1/(A Z_0)\).

In both branches the accepted mass of each eligible \(S\) is \(v_S m_I(S)/[H Z_0(2+A/H)]\). The second branch uses that a divisor exceeding the interval length has at most one multiple there. Restart on rejection, then generate the two words as in (2). The mean number of attempts is \(Z_0(2+A/H)/Z_I\), and the expected number of full factorizations is \(Z_0 A/(H Z_I)\). These prove (1), including the factor search on exceptional attempts. The deterministic factorial-block method gives \(F(n)=n^{1/4}\operatorname{poly}(L)\), already yielding polynomial work for \(H\ge n^{1/4+\varepsilon}\). [Factor-range search and its bit cost](sampling-product-congruences-by-prime-size.md#revealing-prime-divisors-only-on-selected-ranges)

All products and probabilities have polynomial bit precision guards. For example \(t=(k/(k+1))^b\ge e^{-C}\) is obtained by clipped binary powering with \(O(\log(2b))\) extra bits, and \(v_p=(t^{-1}-1)(p-k)/p\). The positive products \(Z_0,Z_1\) are at least one and at most \(A\). Forming each product and quotient to \(j\) absolute bits needs working precision \(j+O_C(L+\log(2b))\). The factors in a thinning denominator include \(\pi_p\ge1/p\). Refined enclosures compared to independent uniform binary tapes give exact draws in polynomial expected time.

## Public bounds for selected intervals

Suppose public integers \(r\ge1,a,T\) satisfy, on one unwrapping of the interval,
\[
                       0<|r d-a n|\le T \quad(d\in I).
\]
Endpoints give the maximum, and testing for an integer solution of \(rd=an\) decides the zero exclusion. If \(S\mid n,d\), then \(S\) divides the nonzero integer \(rd-an\), whence \(S\le T\). Use only the reference proposal with acceptance \(S m_I(S)/(H+T)\) for \(S\le T\), and zero otherwise. Its mean is \(Z_I/[Z_0(1+T/H)]\). This costs \((1+T/H)\) times a polynomial in the written bit lengths in expectation, without a full factorization. Examples include \([1,H]\) and \([-H,-1]\) for \(H<n\), with \(T=H\). More generally, an interval lying within \(O(H)\) of \(an/r\) and omitting the exact rational center has \(T=O(rH)\).

At \(H=1\) with prescribed difference \(d_0\), only primes dividing \(\gcd(d_0,n)\) can enter (2). Factoring that gcd gives a direct sampler, using independent selections with probabilities \(v_p/(1+v_p)\) on its active primes. A unit difference gives a uniform first word. At \(d_0=0\) all active primes qualify and the first word has exactly the single common-word law, with the second word identical. A uniform random singleton difference instead permits factoring its gcd in polynomial expected work. This distinction explains the nonzero condition in the certificate.

A quantitative alternative uses a supplied, certified rational upper bound \(\Gamma\) for \(\sum_{S>H}v_S m_I(S)/(H Z_0)\). Keep the first branch and use relative mass \(\Gamma\) for the second. There, after factoring, enumerate the squarefree active divisors and compute the finite high sum. Accept with probability equal to that normalized high sum divided by \(\Gamma\), then choose \(S>H\) by its positive summands. Omit this branch when \(\Gamma=0\). Each nonempty summand before normalization by \(Z_0\) is at least \(k^{-L}/(nH)\), since \(\lambda\ge1/k\) and \(\prod_{p\mid S}(p-k)/p\ge1/n\). Thus selection and enclosure arithmetic cost \(2^U\) times a polynomial in the written bit lengths even if the high sum is small. The expected total cost is bounded up to such a polynomial by \(1+\Gamma(1+F(n)+2^U)\). The inequality must upper-bound the positive high sum for the prescribed interval.

The fixed-interval divisor split and the rational-center certificate were developed in discussion with ROOT.

## Canonical integer differences

Take the representatives \(0\le w_1,w_2<n\) and require their **integer** difference \(d=w_2-w_1\) to lie in \(H\) consecutive integers \(I\), all of one sign with \(0<|d|<n\). There are \(l_d=n-|d|\) possible first words at \(d\), forming the consecutive interval starting at \(\max(0,-d)\). Put
\[
 B=\sum_{d\in I}l_d,\qquad M=\max_{d\in I}l_d,\qquad
 T_S=\sum_{\substack{d\in I\\S\mid d}}l_d .
\]
The weights \(l_d\) in order form an arithmetic progression of step \(1\) or \(-1\). Thus \(M\le2B/H\), and \(T_S\) and its prefix sums take polynomial bit work by summing an arithmetic progression.

In the product expansion, a selected \(S\) must divide \(d\). Since \(S\mid n\), it also divides \(l_d\). Each prescribed residue of the first word modulo \(S\) therefore has exactly \(l_d/S\) representatives in the allowed interval. This makes the relative normalizer \(\sum_S v_S T_S/B\), which is at least one by its \(S=1\) term. After selecting \(S\) with these weights, choose \(d\) from its multiples in \(I\) with probabilities \(l_d/T_S\) using prefix sums. Draw \(w_1\bmod S\) by the same independent outside-menu choices as in (2), then choose uniformly among its \(l_d/S\) representatives in the allowed interval and return \(w_1,w_1+d\). This enforces both canonical endpoints.

Use branch masses \(4\) and \(AM/B\). On the first branch take the reference \(S\), retaining only \(S\le H\) with probability \(S T_S/(4B)\). This is valid because \(T_S\le M(H/S+1)\) and \(M H\le2B\). On the second branch factor \(n\), draw \(S\) with law \(v_S/Z_1\), and retain only \(S>H\) with probability \((T_S/M)Z_1/(A Z_0)\). At most one admissible difference contributes to \(T_S\) there. The accepted mass of each \(S\) is proportional to \(v_S T_S/B\), with common multiplier \(1/[Z_0(4+AM/B)]\). Since \(AM/B\le2A/H\), the same expected cost (1) holds. The certificate \(0<|rd-an|\le T\) likewise rules out every \(S>T\). For \(S\le T\), using the single-reference acceptance \(S T_S/[M(H+T)]\) costs \(O_C((1+T/H)\operatorname{poly}(L))\) in expectation apart from arithmetic in the certificate length.

There is a second procedure for any such nonzero integer interval, and also for a cyclic interval excluding zero. In \(O((1+\sqrt H)\operatorname{poly}(L))\) bit work it yields either a verified proper divisor of \(n\) or an exact draw, for any binary \(b,k\) with their written lengths charged. Compute the products of consecutive blocks of \(\lceil\sqrt H\rceil\) sites modulo \(n\) by evaluating one block polynomial at the block starts with a monic remainder tree. Scan the last incomplete block directly. If a block product has nontrivial gcd with \(n\), scan that block to find an individual contact. Even when the product gcd is \(n\), the individual gcd is proper since the interval excludes all multiples of \(n\). With no contact, every difference is a unit, so every local factor is constant. Draw the underlying uniform pair restricted to the interval, using \(l_d/B\) for its integer-difference law or \(1/H\) in the cyclic case. A proper-factor exit need not itself give a complete sample on a general composite.

For a promised \(n=pq\) with distinct odd primes and \(q/p\le R_*\), the complete linear divisor list gives the same test in \(O((1+H\sqrt{R_*}/n^{1/4})\operatorname{poly}(L))\) time using translated tiles. Here a split supplies both primes. One can then compare all at most four subset weights from (2) or their canonical counterparts, even for arbitrary binary \(b\). For stability let \(a\) be the largest number of selected primes in a subset with nonzero count. Multiply every weight by \(t^a\), replacing \(\lambda^{\omega(S)}\) with \(t^{a-\omega(S)}(1-t)^{\omega(S)}\). At a maximizing subset \(1-t\ge1/(k+1)\) and \(\prod_{p\mid S}(p-k)/p\ge1/n\), so the scaled sum with integer counts has polynomial absolute precision guards. Thus for fixed \(R_*\) and \(H=O(n^{1/4})\), these zero-excluding intervals admit a full exact pair for every written power. [Complete divisor list in a translated window](short-offset-lists-for-powered-projections-on-strided-cells.md#a-complete-divisor-test-on-the-offsets)

The canonical integer-difference extension was contributed by the independent review team. Reflected_count supplied the balanced semiprime corollary.
