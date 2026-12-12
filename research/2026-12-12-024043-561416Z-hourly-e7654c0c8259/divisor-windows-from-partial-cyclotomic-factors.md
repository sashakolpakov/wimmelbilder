# Divisor windows from partial cyclotomic factors

Let \(N>1\) be composite. A supplied divisor of \(\Phi_j(p)\), for an unknown proper divisor \(p\mid N\), restricts the search for \(p\) even when it is much smaller than \(\Phi_j(p)\). Pairwise coprime restrictions combine multiplicatively in a lattice search. We also bound the gain when the rows are guaranteed at every unit residue, and when all the actual small-prime parts at a typical balanced semiprime are granted. All logarithms in the estimates below are natural unless a base is indicated.

## 1. A deterministic search from supplied partial factors

Supply pairwise coprime integers \(D_i>1\), each coprime to \(N\), and positive indices \(j_i\). Write \(k_i=\varphi(j_i)\). Suppose a common unknown proper divisor \(p\mid N\) satisfies \(D_i\mid\Phi_{j_i}(p)\) for every \(i\). A deterministic search finds a verified divisor in
\[
  (1+N^{1/4}/S)\operatorname{poly}\!\left(\log(2N),\sum_i\log(2D_i),\sum_i j_i\right),
       \qquad S=\prod_i D_i^{1/k_i}.                                  \tag{1}
\]
The empty list has \(S=1\). The \(D_i\) need not be factored. A proper gcd of an input with \(N\) gives an immediate answer; the statement assumes coprimality for the remaining rows.

More generally, write \(N=pq\), with the promised two operands proper. For a named \(q\)-side restriction use the monic polynomial \(\epsilon_j X^k\Phi_j(N/X)\), where \(k=\varphi(j)\) and \(\epsilon_j=\Phi_j(0)\in\{-1,1\}\). Its value at \(p\), up to sign, is \(p^k\Phi_j(q)\). For a supplied restriction
\[
                       D_i\mid\Phi_{j_i}(p)\Phi_{j_i}(q)
\]
with no endpoint assignment, use \(\epsilon_j\Phi_j(X)X^k\Phi_j(N/X)\), monic of degree \(2k\). The candidate remains \(X=p\) in every row. Since \(p\) is a unit modulo \(D_i\), a contribution split between endpoints at the very same prime power is retained. For example \(9\mid(7-1)(13-1)\), while 9 divides neither factor separately. For any mixture of row types, use \(S=\prod_i D_i^{1/d_i}\) with the actual degrees \(d_i=k_i\) or \(2k_i\). These conclusions hold in particular for a semiprime, including a prime square.

Here is the lattice step used in (1). For any written monic rows of degrees \(d_i\) over the coprime moduli, search each band \(2^h\le p<2^{h+1}\), with \(L=\operatorname{bitlen}(N)\). The mixed CRT lattice in *Divisor windows for polynomial residue rows*, section “A uniform mixed radius”, accepts exactly these local equations together with the unknown-divisor linear row. At a block origin \(x_0\), the linear polynomial \(x_0+t\) vanishes modulo \(p\) at \(t=p-x_0\). For each local row \(G_i(t)\) translated to this origin, and each degree index \(u<n\), use \(D_i^{v_i-\lfloor u/d_i\rfloor}G_i(t)^{\lfloor u/d_i\rfloor}t^{u-d_i\lfloor u/d_i\rfloor}\), where \(v_i=\lfloor n/d_i\rfloor\). The triangular basis and CRT determinant bound give block width within an absolute factor of \(2^{h^2/L}S\), or a singleton at small widths. One LLL reduction produces a nonzero polynomial vanishing over the integers at every true index in that block. Extract its integer roots and verify by division. There are \(O(1+2^{h-h^2/L}/S)\) blocks in the band, and \(h-h^2/L\le L/4\). The dimension is polynomial in \(L+\sum\log(2D_i)+\max d_i\). Construction of \(\Phi_j\), translation, CRT and coefficient arithmetic have the stated cost, including the powers of \(N\) in the reversed polynomial. [Mixed lattice and root-extraction proof](https://github.com/sashakolpakov/wimmelbilder/blob/36870eab39d738d7896ddc854b207df0f7d289d4/research/2026-12-09/divisor-windows-for-polynomial-residue-rows.md)

## 2. Rows that vanish at every possible unit

For a prime \(\ell\), if a monic integer polynomial of degree \(k\) vanishes modulo \(\ell^a\) at every integer prime to \(\ell\), then the exact possible maximum is
\[
               a\le A_\ell(k)=\sum_{t\ge1}
                         \left\lfloor k/\varphi(\ell^t)\right\rfloor. \tag{2}
\]
Let \(u_0,u_1,\ldots\) be the positive integers prime to \(\ell\) in order. Modulo \(\ell^t\) this sequence repeats a permutation of the \(\varphi(\ell^t)\) units, in the same order every period. For the nodes \(u_0,\ldots,u_k\), the number of *other* nodes congruent to \(u_b\) is at most \(\lfloor k/\varphi(\ell^t)\rfloor\). Hence every leading-coefficient Lagrange denominator \(\prod_{c\ne b}(u_b-u_c)\) has valuation at most \(A_\ell(k)\). If \(a>A_\ell(k)\), all terms in the interpolation formula for the leading coefficient have positive \(\ell\)-adic valuation, whereas their sum is 1. Equality is achieved by \(\prod_{b<k}(X-u_b)\): each complete period contributes a match at every unit and \(u_k\) has exactly the indicated number of matches at each level. This includes \(\ell=2\), \(k=0\), and degrees larger than the number of residue classes. It is the unit-set instance of the fixed-divisor theory of \(P\)-orderings. [Bhargava, *Generalized factorials and fixed divisors*](https://www.sciencedirect.com/science/article/pii/S0022314X9892220X)

Let \(D=\prod_i D_i\). If each monic row of degree \(d_i\ge1\) vanishes at every unit modulo its \(D_i\), (2) and pairwise coprimality give
\[
 \log S\le\sum_{\ell\mid D}\log\ell\sum_{t\ge1}\frac1{\varphi(\ell^t)}
         =\sum_{\ell\mid D}\frac{\ell\log\ell}{(\ell-1)^2}
         \le\log\log(3D)+O(1).                                      \tag{3}
\]
Indeed for \(\ell\le y=\max(2,\log(3D))\) the summands differ from \(\log\ell/\ell\) by an absolutely summable sequence. The first Mertens estimate gives \(\sum_{\ell\le y}\log\ell/\ell=\log y+O(1)\). The remaining primes dividing \(D\) contribute \(O((\log D)/y)\). Thus \(S=O(\log(3D))\). For the general monic class this order can occur: take \(D_\ell=\ell\) and \(G_\ell=X^{\ell-1}-1\) for all primes through \(y\). Mertens gives \(\log S=\log y+O(1)\) and Chebyshev gives \(\log D=O(y)\). [Tao, first Mertens theorem and Chebyshev estimates](https://terrytao.wordpress.com/2014/11/23/254a-notes-1-elementary-multiplicative-number-theory/)

For the cyclotomic rows of section 1 there is an **absolute** bound \(S=O(1)\) under this same universal-unit premise. At an odd \(\ell\mid D_i\), put \(m=j_i/\ell^{v_\ell(j_i)}\). The unit roots of \(\Phi_{j_i}\bmod\ell\) have exact multiplicative order \(m\). Indeed \(\Phi_m\) selects precisely the primitive roots for \(\ell\nmid m\), and adjoining powers of \(\ell\) to its index raises that polynomial modulo \(\ell\) to the power \(\varphi(\ell^a)\) at a positive added exponent \(a\). A single assigned endpoint cannot cover both 1 and a generator of \(\mathbb F_\ell^\times\). For the two-endpoint row, write \(R\) for that exact-order set. Coverage requires \(R\cup NR^{-1}=\mathbb F_\ell^\times\), so \(m\mid\ell-1\) and \(\varphi(m)\ge(\ell-1)/2\). For \(\ell>3\), a proper divisor \(m\le(\ell-1)/2\) cannot attain this bound, since equality would require \(m=\varphi(m)=1\). Therefore \(m=\ell-1\), and the even integer \(\ell-1\) must be a power of 2 to have totient at least half its size. The prime 3 also has this shape. Even if every \(2^v+1\) for \(v\ge1\) were included, the sum in (3) over them would converge by comparison with \(\sum_{v\ge1}(1+v)2^{-v}\). The single prime 2 contributes a constant by (2). This concerns identities valid on **all** local unit pairs with product \(N\). Restrictions actually learned about a divisor can give larger \(S\).

## 3. All small-prime parts on a typical input

Let \(p\) be uniform among primes in \((X,2X]\), let \(2\le B=X^{o(1)}\), and grant the exact small-prime parts for every index, with one use of each prime support as required in (1). The largest possible log gain for one endpoint is
\[
 {\cal C}_B(p)=\sum_{\substack{\ell\le B\\ \ell\ {\rm prime}}}
             \log\ell\,\max_{j\ge1}\frac{v_\ell(\Phi_j(p))}{\varphi(j)}.
\]
Uniformly in this range,
\[
 \mathbb E\,{\cal C}_B(p)\ll
            \log^2(2B)+B^4\log(2X)/\sqrt X.                           \tag{4}
\]
In particular the second term tends to zero. The bound grants the prime-power assignments without charging the cost of finding them.

For odd \(\ell\le B<p\), put \(k=\operatorname{ord}_\ell(p)\). The only possible indices are \(k\) and \(k\ell^h,\ h\ge1\). At \(k\) the valuation is \(v_\ell(p^k-1)\); at the later indices it is 1. Indeed \(v_\ell(p^{kn}-1)=v_\ell(p^k-1)+v_\ell(n)\) by lifting the exponent, and the cyclotomic factorization determines each successive valuation. Since \(\varphi(k\ell^h)=\varphi(k)\ell^{h-1}(\ell-1)\), the maximum is attained at \(k\). For \(\ell=2\) and odd \(p\), the maximum is \(\max(v_2(p-1),v_2(p+1))\): higher powers of 2 have valuation one and all other indices give odd values.

For \(k\mid\ell-1\) and \(\ell^a\le\sqrt X\), the simultaneous conditions \(\operatorname{ord}_\ell(p)=k,\ \ell^a\mid p^k-1\) select exactly \(\varphi(k)\) unit classes modulo \(\ell^a\). Each root of exact order \(k\) modulo \(\ell\) lifts uniquely, since \(\ell\nmid k\). Brun–Titchmarsh on \((X,2X]\), divided by the prime population \(\gg X/\log X\), bounds the probability by \(O(\varphi(k)/\varphi(\ell^a))\). Thus summing these levels against \(\log\ell/\varphi(k)\) gives at most
\[
             O\!\left(\sum_{\ell\le B\ {\rm prime}}
                    \tau(\ell-1)\frac{\ell\log\ell}{(\ell-1)^2}\right).
\]
The levels for 2 use the two classes \(p=\pm1\bmod 2^a\) and contribute \(O(1)\) in this truncated sum. [Montgomery and Vaughan, *The large sieve*, Theorem 2](https://doi.org/10.1112/S0025579300004708)

For completeness, \(\sum_{\ell\le z\ {\rm prime}}\tau(\ell-1)\ll z\). Pairing divisors of \(\ell-1\) reduces the sum to at most \(2\sum_{d\le\sqrt z}\pi(z;d,1)\). Brun–Titchmarsh and the ordinary prime count at \(d=1\) give \(O((z/\log z)\sum_{d\le\sqrt z}1/\varphi(d))=O(z)\). The last sum is \(O(\log(2z))\) by \(n/\varphi(n)=\sum_{d\mid n}\mu^2(d)/\varphi(d)\) and convergence of \(\sum_d\mu^2(d)/(d\varphi(d))\). Partial summation now bounds the preceding weighted prime sum by \(O(\log^2(2B))\).

For the remaining levels set \(a_*=\lfloor\log(\sqrt X)/\log\ell\rfloor\), which is at least one for large \(X\). A larger valuation requires \(p^{\ell-1}=1\bmod\ell^{a_*}\), hence lies in at most \(\ell-1\) classes there for odd \(\ell\); for 2 use both signs. Since \(\ell^{a_*}>\sqrt X/\ell\), another Brun–Titchmarsh bound gives probability \(O(\ell^2/\sqrt X)\). Even on that event the full log gain at odd \(\ell\) is at most \(\log(p^k-1)/\varphi(k)\le B\log(2X)\); the same bound holds up to an absolute constant at 2. Summing the crude contributions over \(\ell\le B\) proves (4).

Take distinct balanced primes \(p,q\in(X,2X]\) uniformly and \(N=pq\). Each endpoint marginal is uniform. Whatever the choices of indices and orientations, the log gain of (1) from pairwise coprime \(B\)-smooth rows is bounded by \({\cal C}_B(p)+{\cal C}_B(q)\); the unassigned product valuations also satisfy this bound. With \({\cal Q}_N=(\log N)^{1/4}(\log\log N)^{3/4}\) and \(B=\exp(O({\cal Q}_N))\), (4) is \(o(\log X)\). Markov's inequality gives \(S=N^{o(1)}\) in probability, even for input-dependent choices from all indices. In particular, on a fraction tending to one the displayed window bound retains its numerical \(N^{1/4-o(1)}\) block scale. This is a statement about the supplied gain in (1), not a lower bound for the runtime of every search, such as one which succeeds in its first block.

There is a consequence for smooth-multiple acquisition even without using a window. For every \(j\), \(\Phi_j(p)\ge(p-1)^{\varphi(j)}\) by the product over its complex roots. If the part of just one \(\Phi_j(p)\) supported on primes \(>B\), counted with multiplicity, is at most \(K\), then
\[
              {\cal C}_B(p)\ge\log(p-1)-\frac{\log K}{\varphi(j)} .
\]
For \(K=\exp(O({\cal Q}_N))\), the event has probability tending to zero, uniformly over the choice of \(j\), by (4). A union bound gives the same conclusion for either endpoint. This includes any supplied \(B\)-smooth multiple and any \(B\)-smooth exponent that covers the cyclotomic value up to such a cofactor. Arbitrary public multiples carrying larger prime divisors are outside this estimate.

## 4. Finite checks

For every prime \(\ell\le43\) and \(0\le k\le32\), direct integer products verified the 462 sharp local bounds (2) and all 7,854 interpolation denominators. Constructing each \(\Phi_j\), \(1\le j\le89\), by exact polynomial division and enumerating every unit \(N\bmod\ell\) gave 23,763 paired coverage checks. The only primes with any universal paired row were \(2,3,5,17\).

An independent census evaluated \({\cal C}_B(p)/\log 2\) at all 192 primes in the inclusive interval \([65536,67584]\). It used multiplicative orders for known \(p\); direct evaluations of 62 cyclotomic polynomials on a separate small range checked 21,142 valuations and 341 maxima. The finite values illustrate the scale dependence of (4).

| \(B\) | Minimum bits | Mean bits | Maximum bits | Number reaching \(\log_2 p\) |
|---:|---:|---:|---:|---:|
| 7 | 6.149604 | 9.733999 | 21.734567 | 5 |
| 17 | 8.450505 | 14.528198 | 28.066084 | 56 |
| 31 | 12.254230 | 19.327883 | 33.153082 | 148 |

The checks used known primes as inputs. The first JSON receipt, check_partial_cyclotomic_blanket_rows_20261212.json, has SHA-256 484e5b950e892e154ca117d5f8f154fee808bcd20d65d32969da171aab2b3679. The census receipt, cyclotomic_partial_credit_prime_box_20261212.json, has SHA-256 bf7763faa0469d9c21b455ab4727b690df2d548f1e0e1e56ccdd7490f14e440c.
