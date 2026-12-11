# Factoring with one three-square coefficient per split

Write \(r_3(k)=[q^k](\sum_{x\in\mathbb Z}q^{x^2})^3\), counting ordered signed representations. Given exact \(r_3\), a randomized algorithm completely factors a positive integer \(N\) in expected polynomial bit work outside the queries. At each recursive splitting node with current integer \(M\), it makes at most one query. Its index is \(sM\) for one of eight fixed primes \(s\le41\). The algorithm verifies every split and covers arbitrary prime multiplicities. The time required to evaluate the coefficient is an input to the reduction.

## Selecting a quadratic order before the query

Remove powers of two and trial-divide through a sufficiently large absolute constant times \(L^4\), where \(L=\lceil\log_2(16M)\rceil\). Check primality and perfect powers separately. We may assume \(M\) has at least two distinct odd prime factors, all exceeding this cutoff. Take \(c\equiv3M^{-1}\bmod8\) and choose the primes in its row.

| \(c\) | \(s_1\) | \(s_2\) |
|---|---:|---:|
| 1 | 17 | 41 |
| 3 | 11 | 19 |
| 5 | 5 | 13 |
| 7 | 7 | 23 |

Thus \(3s_1s_2\) is coprime to \(M\). Any nontrivial input gcd in this preliminary step is handled directly. Put \(D_i=-s_iM\equiv5\bmod8\) and \(O_i=\mathbb Z[(1+\sqrt{D_i})/2]\). Each odd order discriminant has the form \(D_i=f_i^2 D_{K_i}\). The prime \(s_i\) ramifies in \(K_i\) and occurs just once in \(D_i\). Its presence rules out the exceptional unit groups of discriminants \(-3,-4\).

Use one independently generated raw reduced-form proposal per order in each round, with a fixed tie rule for decisions after both proposals. The exact sampler at a held discriminant gives each canonical primitive reduced form the same raw probability. Its acceptance probability \(\alpha_i\) satisfies
\[
  \alpha_i\ \gg\ \frac{h(D_i)}{\sqrt{|D_i|}\,L^2}.
\]
Indeed its denominator per form is \(8HZ_*\), where \(A=\lfloor\sqrt{|D_i|/3}\rfloor\), \(H=1+\lfloor\log_2\lfloor\sqrt A\rfloor\rfloor\), and \(Z_*=2A\lceil\log_2(2A)\rceil\). The algorithm samples factored integers and indexes roots of \(b^2\equiv D_i\bmod4a\) for a proposed, already factored leading coefficient \(a\). It checks primitivity and the canonical reduction inequalities. This contract includes nonmaximal orders and uses expected polynomial bit work per proposal. [Exact uniform sampling in a held order](/Users/sasha/rumor/visible-split-primes-and-smooth-class-orders-in-imaginary-quadratic-twists.md#exact-uniform-sampling-in-a-held-order)

Let \(\chi_i\) denote the possibly imprimitive Kronecker character of \(D_i\), equivalently the Jacobi character \((\cdot/(s_iM))\). The order class-number formula and the imaginary quadratic Dirichlet formula give \(h(D_i)=\sqrt{|D_i|}L(1,\chi_i)/\pi\). For \(\sigma>1\) we have
\[
  \zeta(\sigma)L(\sigma,\chi_1)L(\sigma,\chi_2)
                     L(\sigma,\chi_1\chi_2)\ge1
\]
by expanding the logarithms. At the \(k\)-th power of any prime \(p\) the coefficient has the sign of \((1+\chi_1(p)^k)(1+\chi_2(p)^k)\), including deleted Euler factors. The product character is induced by the fixed nonprincipal Jacobi character of \(s_1s_2\) with the Euler factors at \(p\mid M\) removed. Its \(L\)-function is bounded above by an effective absolute constant on \((1,2]\), since \(\prod_{p\mid M}(1+1/p)\le\exp(L/\min_{p\mid M}p)\). The first period of each \(\chi_i\), followed by partial summation using the period as a bound on partial sums, gives \(|L'(\sigma,\chi_i)|\ll L^2\) on \([1,2]\). Evaluate at \(1+L^{-8}\) and move back to one. The larger of the two values at one is \(\gg L^{-4}\), because the initial lower bound is a constant times \(L^{-4}\) and the derivative loss is \(O(L^{-6})\). A constant cutoff covers the finitely many smaller cases. Consequently \(\alpha_*:=\max_i\alpha_i\gg L^{-6}\). [Real-character estimate in the midpoint reduction](/tmp/factoring-from-a-single-midpoint-count-of-modular-squares-discussion.md)

Stop at the first accepted proposal in either stream. Fix the chosen \(s\), discard the selecting proposal, and draw all subsequent classes from fresh proposals in that one order. The selection takes expected polynomial work. Moreover
\[
 \Pr(i\text{ selected})\le
   \frac{\alpha_i}{\alpha_1+\alpha_2-\alpha_1\alpha_2},
 \qquad
 \mathbb E\big[1/\alpha_{\rm selected}\big]\le 2/\alpha_*.
\]
Thus even the cost of future same-order restarts is controlled. The selected order and coefficient remain fixed for this node.

## The multiple of the maximal class number

Let \(sM=n f^2\) with \(n\) squarefree, as notation for the proof. Then \(n\equiv3\bmod8\), \(s\mid n\), and \(D_K=-n\) is fundamental. Write \(D=-sM\), \(O_f=\mathbb Z+fO_K\). Gauss's identity gives
\[
    \frac{r_3(sM)}{24}=H(sM)=\sum_{u\mid f}h(-nu^2)
    =h(-n)\sum_{u\mid f}u\prod_{p\mid u}\left(1-\frac{(D_K/p)}p\right).
\]
Indeed dividing a positive integral form by its content gives the primitive forms in the indicated orders. All have precisely two roots of unity. Each multiplier \(u\prod_{p\mid u}(1-(D_K/p)/p)\) is a positive integer, including the case of primes ramified in \(K\). [Mortenson, Theorem 1.4](https://pure.mpg.de/pubman/item/item_3118169_2/component/file_3118171/Mortenson_A%2BKronecker-type%2Bidentity_oa_2017.pdf#page=3) [Order formula (2.2) and Lemma 2.4](https://pure.mpg.de/pubman/item/item_3118169_2/component/file_3118171/Mortenson_A%2BKronecker-type%2Bidentity_oa_2017.pdf#page=5)

Make the one coefficient query and let \(e\) be the odd part of its quotient by 24, obtained by shifts. The result annihilates the odd part of \(\operatorname{Pic}(O_K)\). There are \(O((sM)^{3/2})\) lattice points in the containing cube, so the coefficient has \(O(L)\) bits. Composition, reduction and equality in the written group \(G=\operatorname{Pic}(O_f)\) use binary quadratic forms of discriminant \(D\). Choose \(b=\lceil\log_2(8|D|)\rceil\), so \(2^b>|G|\) by counting all possible reduced pairs \((a,b')\) with \(a\le\sqrt{|D|/3}\) and \(|b'|\le a\). Extension to \(O_K\) is surjective, and for every submitted written class \(I\), \(C=I^{2^b e}\) extends to a principal class there.

## Correcting at the unknown conductor

Apply the two-coprime-conductor test to \(C\). Its input assumptions hold because \(s\ge5\) is a prime, \(s\nmid 3M\), \(3\nmid M\), and \(sM\equiv3\bmod4\). The following verification also describes how it returns a divisor on every strict match. [Two tests for maximal principality at an unknown quadratic conductor](/tmp/maximal-quadratic-principality-with-two-coprime-conductor-tests-discussion.md)

For \(p=3,s\) let \(m_p=p^{t_p}\) be its first power exceeding \(2M\). Lift \(C\) to a written class \(C_p\) in the order \(A_p=\mathbb Z+m_pf O_K\) of discriminant \(m_p^2D\). In a representative \((a,v,w)\), pick a first vector \((1,t)\) with \(t\in\{0,1,2\}\) for which its value is a unit mod \(p\), then complete to determinant one. The primitive quadratic polynomial is nonzero mod \(p\) and has at most two roots. With the resulting prime-to-\(p\) leading coefficient the form \((a,m_pv,m_p^2w)\) is the required lift. Write \(B_p=\mathbb Z+m_p O_K\) for the intermediate order used in the proof. The kernel from \(\operatorname{Pic}(B_p)\) to \(\operatorname{Pic}(O_K)\) has exponent dividing \(E_3=4\cdot3^{t_3}\) or \(E_s=s^{t_s}\) in the respective arm. In fact the local residue-unit quotient has size \(p^{t_p-1}(p-(D_K/p))\), where 3 is unramified and \(s\) ramifies. It follows that \(C_p^{E_p}\) becomes principal over \(B_p\).

The normalized ideal after division by an intermediate principalizer lies in \(B_p\), contains \(fB_p\), and has the covolume of \(A_p\). This follows locally from invertibility and \(fB_p\subset A_p\). Its positive rational integers have least member \(d\mid f\), whereas any nonrational vector of \(B_p\) has imaginary part of magnitude at least \(m_p\sqrt{|D_K|}/2>f\). Hence the leading coefficient of the computed reduced form of \(C_p^{E_p}\) is \(d^2\). The squared length of its shortest vector after normalization equals this form coefficient because the normalized ideal has the same covolume as the order. If \(d>1\) then \(d^2\mid M\), as \(f^2\mid sM\) and \(s\) occurs once. Return the verified proper divisor \(d\) of \(M\). If both minima are 1, the two powered forms are principal already in \(A_p\), so \(C^{E_3}=C^{E_s}=1\) in \(G\). Coprimality gives \(C=1\). The calculation only writes \(A_p\), its forms and its binary powers. All their discriminants and exponents have \(O(L)\) bits.

## Separating the input primes

For each fresh uniform \(I\in G\) the preceding test gives a split or verifies that \(I^e\) has 2-power order. Take \(2b+4\) such original samples per batch. Their projections to the 2-primary group \(G_2\) are independent uniform, also after the odd power \(e\). They span \(G_2\) with probability at least \(1-2^{b-(2b+4)}\), by testing nonzero functionals on \(G_2/2G_2\). On this event either there has already been a split or the actual retained \(I^e\) generate \(G_2\). The argument applies to the original unfiltered Haar batch.

For odd \(D\), binary reduced ambiguous forms give \(G[2]\) as the group of unitary divisors of \(|D|\) under symmetric difference, modulo complementation. A reduced ambiguous form \((a,v,w)\) gives the side \(a\) when \(v=a\), or \(2a-v\) when \(w=a\). Conversely a unitary divisor \(d\) gives the invertible ideal \((d,\sqrt D)\) with square \((d)\). These assertions hold even when \(|D|\) has repeated prime factors. In particular the side of \(p^{v_p(M)}\) separates that input prime from any other. [Ambiguous forms and the unitary-divisor algorithm](/Users/sasha/rumor/visible-split-primes-and-smooth-class-orders-in-imaginary-quadratic-twists.md#from-independent-classes-to-factors) [Lenstra and Pomerance, §2.4](https://cr.yp.to/bib/1992/lenstra.pdf#page=6)

To find the order-two ends, square each retained generator to obtain its order \(2^{k_i}\). Discard identities. Refine the unitary divisors from the ends \(u_i^{2^{k_i-1}}\) into pairwise coprime blocks using gcd, then test binary dependencies of their incidence columns modulo the all-ones vector. In a dependency replace a generator of least \(k_j\) in its support by the product of itself and \(u_i^{2^{k_i-k_j}}\) over the other supported indices. This preserves the generated group and strictly decreases the sum of the order exponents. After polynomially many steps the ends are independent, so the generated cyclic factors map injectively into \(G_2\). Indeed any nontrivial kernel would contain an element of order two. Their ends therefore span the two-torsion of the generated subgroup. On a generating batch some end separates two input primes. Take gcds of the displayed sides with \(M\) and verify any proposed proper split.

If a batch yields none, try a fresh one at the same discriminant using the stored coefficient. Conditional on the selected index each batch has a success probability bounded below by an absolute constant and costs expected \(\operatorname{poly}(L)/\alpha_{\rm selected}\). The selection inequality gives unconditional polynomial expected work per node. Recursion, primality testing, perfect-power handling and product verification complete the factorization with at most \(O(\log(2N))\) coefficient queries. This retains any uniform quarter-exponent cost for supplying the coefficient at its binary index.
