# Prescribed class banks without quadratic subfields

Working manuscript for whole review. A supplied monogenic order whose field has no quadratic subfield admits a near-Haar bank on its own Picard group. The expected cost is \(\exp(O(d\log d))\operatorname{poly}(B,T,\log(1/\epsilon))\), where \(d\) is the field degree, \(B\) bounds the written order data, and \(T\) is the bank length. A weighted degree-one prime count cancels the possible exceptional quadratic character; no second field is selected. The ring-class distribution can still have an exceptional bias, which the already acquired one-or-two-draw mixture removes to the requested accuracy. In the native mixed-signature pencil, the initial cost of handling a large prime ideal is polynomial in its written length, while subsequent principal-generator enumeration depends only on the held field. This yields a prescribed-field class bank at the quarter budget. It supplies neither an odd annihilator nor a useful class component or a factorization theorem.

## The supplied-field statement

Let \(\mu\in\mathbb Z[X]\) be supplied monic and irreducible of degree \(d\ge3\), let \(K=\mathbb Q(U)\), \(\mu(U)=0\), and let \(O=\mathbb Z[U]\). Assume that \(K\) contains no quadratic subfield. Odd degree is one sufficient condition; a further even-degree example is proved below. A supplied integer \(M\ge1\) may specify additional rational primes to avoid. Put \(\Delta=|\operatorname{disc}\mu|\), and choose a numerical size bound \(B\ge2+d\) exceeding the dense coefficient bit length and \(\log(2\Delta M)\). Computing the discriminant and such a bound takes polynomial work. All logarithms in cost estimates are natural.

For supplied \(T\ge1\) and \(0<\epsilon<1/2\), the algorithm returns \(T\) invertible integral \(O\)-ideals, coprime to \(M\Delta\), together with their factorizations into explicitly constructed degree-one prime ideals. Their classes are jointly within \(\epsilon\) in total variation of independent uniform elements of \(\operatorname{Pic}(O)\). Its expected bit work and output length are
\[
             \exp(O(d\log d))\operatorname{poly}
                       (B,T,\log(1/\epsilon)).                 \tag{1}
\]
The polynomial exponent and the constants are absolute and effective. The field is fixed by the input, and no normal closure, maximal-order basis, conductor factorization, class number, invariant factors, or principal-ideal oracle is used by this sampler. The no-quadratic-subfield condition is a hypothesis, not an extra decision procedure being asserted here.

## A degree-one count with no exceptional term

For the proof only, let \(E\) be the normal closure, \(n=[E:\mathbb Q]\le d!\), \(G=\operatorname{Gal}(E/\mathbb Q)\), and \(H=\operatorname{Gal}(E/K)\). The permutation character
\[
                         r=\operatorname{Ind}_H^G1
\]
counts the roots of \(\mu\bmod p\) at every prime \(p\nmid\Delta\). Its mean on \(G\) is one. If \(\zeta_E\) has an exceptional simple real zero, the associated character is a nontrivial real linear character \(\chi\) of \(G\). This is the character conclusion in the proof of [Stark, Theorem 3, printed pp. 144–145](https://gdz.sub.uni-goettingen.de/download/pdf/PPN356556735_0023/PPN356556735_0023.pdf#page=151). The trivial rational character has no real zero in \((0,1)\). Frobenius reciprocity gives
\[
 \langle r,\chi\rangle_G=\langle1,\chi|_H\rangle_H=0:        \tag{2}
\]
otherwise \(H\subseteq\ker\chi\), so the corresponding quadratic field would lie in \(K\).

Apply [Thorner–Zaman, Theorem 1.1](https://msp.org/ant/2019/13-5/ant-v13-n5-p02-s.pdf#page=3) to \(E/\mathbb Q\), and sum the conjugacy-class formulas with the nonnegative weights \(r(C)\). Equation (2) cancels the secondary term exactly. The sum of the main terms is \(\operatorname{Li}(x)\). Uniform relative errors can be summed without a factor equal to the number of conjugacy classes: the weighted sum of their nonnegative exceptional main terms is already \(\operatorname{Li}(x)\). Thus, after subtracting the estimates at \(2X\) and \(X\),
\[
       \sum_{X<p\le2X,\ p\nmid M\Delta}r_p
                           \gg X/\log X,                    \tag{3}
\]
as soon as the relative error is a sufficiently small absolute constant. Removing the displayed extra primes costs at most \(d\log_2(2M\Delta)\).

The normal-closure discriminant satisfies
\[
              |D_E|\le |D_K|^{d!}\le\Delta^{d!}.             \tag{4}
\]
The first bound is stated explicitly in [Heilbronn, *On real zeros of Dedekind functions*, printed p. 870](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/C5957B0EA95C11C03686CE62D407E1DC/S0008414X00050926a.pdf). In particular
\(\log(|D_E|n^n)\le d!\{B+d\log(d+1)\}\).
The two errors in Theorem 1.1 are bounded by constants times
\[
 \exp\!\left(-\frac{c\log X}{\log(|D_E|n^n)}\right)
          +\exp\!\left(-c\sqrt{\frac{\log X}{n}}\right).
\]
Consequently a sufficiently large absolute multiple of
\(d!\{B+d\log(d+1)\}\) in \(\log X\) pays (3). Only this public upper bound is used computationally; \(E\) is not constructed.

## Exact root slots and the ring-class law

Take integer \(X\), for example a power of two. Draw an integer uniformly from \((X,2X]\). Reject unless it is a prime \(p\nmid M\Delta\). Factor \(\mu\bmod p\), list its \(r_p\) distinct linear roots in a deterministic order, and draw \(j\) uniformly from \(\{1,\ldots,d\}\). Reject if \(j>r_p\); otherwise output
\[
                         (p,U-a_j).                         \tag{5}
\]
Every eligible degree-one ideal has exactly the same raw probability \(1/(dX)\). Choosing uniformly among only the existing roots would fail this property when \(r_p\) varies. Primality, finite-field factorization, root ordering and the ideal basis are polynomial-bit operations, with expected polynomial work for the factorization. Equation (3) gives acceptance probability \(\gg1/(d\log X)\). The accepted ideals are independent draws from the uniform finite set of eligible degree-one prime ideals in this interval.

To analyze their classes, let \(j_O=[O_K:O]\) and let \(\mathcal Q\) be the largest primitive Hecke conductor norm in the ring class extension. Its conductor is bounded by the maximal-order ray modulus containing \(j_O O_K\); hence \(\mathcal Q\le j_O^d\). This nonmaximal-order comparison is [Kopp–Lagarias, Theorems 1.2–1.3 and §7.1](https://msp.org/ent/2025/4-1/ent-v4-n1-p01-p.pdf#page=6). With
\[
       A=d^d\max(3,\Delta)^{d/2},\qquad
       |D_K|\mathcal Qd^d\le A,
       \qquad\log A=O(d(B+\log(d+1))),                       \tag{6}
\]
apply [Thorner–Zaman, Theorem 1.4](https://msp.org/ant/2019/13-5/ant-v13-n5-p02-s.pdf#page=5) over \(K\). For every ring class \(g\), its annular prime count has main term
\[
 \frac1{|\operatorname{Pic}(O)|}
       \int_X^{2X}\frac{1-\chi(g)t^{\beta-1}}{\log t}\,dt,  \tag{7}
\]
with the secondary term omitted when absent. The uniform relative error is
\[
 O\!\left(e^{-c\log X/\log A}
                    +e^{-c\sqrt{\log X/d}}\right).          \tag{8}
\]
The cumulative and annular suppressed main terms are comparable: their size is \(X\min(1,(1-\beta)\log X)/\log X\). Therefore subtracting two cumulative estimates preserves relative control even for the suppressed character value.

For completeness the removal of higher residue degrees is uniform in \(d\). It costs \(O(d\sqrt X)\), and removal of rational primes dividing \(M\Delta\) costs \(O(d\log(2M\Delta))\). [Theorem 3.3 of the same primary](https://msp.org/ant/2019/13-5/ant-v13-n5-p02-s.pdf#page=15) supplies the effective bound \(1-\beta\ge A^{-O(1)}\). Also
\[
             \log|\operatorname{Pic}(O)|
                         =O(dB+d^2\log(d+1)).               \tag{9}
\]
Indeed Minkowski supplies maximal-order ideal representatives of norm at most \(d^d\sqrt{|D_K|}\). Counting the HNF sublattices of index below this bound gives its \(O(d)\)-th power as an upper bound. The kernel of the order-to-maximal-order class map has size at most the conductor norm, at most \(j_O^d\). These are proof bounds; the algorithm computes none of them.

For \(0<\delta<1/4\), a safe common choice is
\[
 \log X\ge C\left[
 d!\{B+d\log(d+1)\}
 +d\{B+\log(d+1)\}\log(2/\delta)
 +d\log^2(2/\delta)\right],                                \tag{10}
\]
where \(C\) is an effective absolute constant. The first term pays (3) and the class-count, exceptional-gap and higher-degree removal guards; the last two pay (8). Normalizing (7) now shows that the actual accepted class law \(\mu_*\) has distance at most \(\delta\) from
\[
       \mu_0=U_{\operatorname{Pic}(O)}(1-a\chi),
                         \qquad0\le a\le1,                 \tag{11}
\]
for one possible nontrivial real character. A trivial exceptional character, or no exception, gives \(\mu_0=U\). Absence of a quadratic subfield of \(K\) was used for the raw rate; it does not justify deleting a nontrivial ring-class character from (11).

## Removing the remaining bias and charging the bank

Use the mixture proved in [Prime-ideal banks with one exceptional character](prime-ideal-banks-with-one-exceptional-character.md#removing-the-bias). One draw from \(\mu_0\), or a product of two independent draws with equal probability, has law \(U(1+\kappa\chi)\), where \(\kappa=(a^2-a)/2\in[-1/8,0]\). For the actual law the error of one mixture is at most \(3\delta/2\). A product of \(q\) independent mixtures has distance at most
\[
                         \tfrac12 8^{-q}+\tfrac32q\delta
\]
from Haar measure. Choose \(q=\lceil\log_8(2T/\epsilon)\rceil\) and \(\delta=\epsilon/(12qT)\). Collect exactly \(2qT\) accepted ideals, then use independent fair coins for the mixtures. Allocate disjoint draws to the \(T\) outputs. Their joint error is less than \(\epsilon\). There is one prescribed stream and no race or label-dependent stopping choice.

The expected number of raw integer proposals is \(O(dqT\log X)\). Equation (10) makes \(\log X=\exp(O(d\log d))\operatorname{poly}(B,\log T,\log(1/\epsilon))\). Every primality, finite-field and lattice operation has a uniform polynomial bound in the written data. An output product contains at most \(2q\) prime factors, so its norm and HNF basis have polynomial length in \(d,q,\log X,B\). This proves (1). Exact ideal multiplication suffices: the sampler neither tests principality nor constructs a canonical class encoding.

## The native even-degree field has no quadratic subfield

Use the acquired field from [All absolute-unit residues at a ramified nonmonic parameter](all-absolute-unit-residues-at-a-ramified-nonmonic-parameter.md#choosing-the-field). Let \(h\ge7\) be odd, \(d=2h\), \(b_i=2i-1\), \(N>(16h)^{1600h}\) odd, and let positive \(k\equiv3\pmod4\) be an admissible written parameter. Its irreducible polynomial is
\[
      \Phi(y)=1+N(y+k)\prod_{i=1}^{h-1}(y-b_i^2).
\]
The field \(F=\mathbb Q(y)\) is totally real of odd degree \(h\). Its roots comprise \(h-1\) positive roots and one negative root. With \(z^2=y\), \(K=\mathbb Q(z)\) has degree \(2h\), signature \((2h-2,1)\), and monogenic order \(O=\mathbb Z[U]\), \(U=(z+1)/(z-1)\).

If a quadratic field \(J\) lay in \(K\), oddness would give \(J\cap F=\mathbb Q\), hence \(K=FJ\). Real \(J\) would make \(K\) totally real; imaginary \(J\) would make it totally imaginary. Both contradict the displayed mixed signature. Thus the preceding sampler applies to this particular acquired field, with \(M=N\). It does not choose a different parameter or field.

## Initial large ideals and later field-only enumeration

In this native order, the field and its full-rank written mark-one unit logarithm basis are held before the prime bank is drawn. Let \(s_f\) bound their dense bit data, including \(N\), the monic equation, and the explicit logarithm bounds. Let \(S_{\rm raw}\) be the bit length of a newly supplied integral invertible ideal \(I\), coprime to \(N\). The proof of [Binary ideal powers and absolute-unit marks at one prime](binary-ideal-powers-and-absolute-unit-marks-at-one-prime.md#reducing-an-ideal-while-preserving-generator-marks) gives the sharper separated invoice
\[
           \operatorname{poly}(S_{\rm raw}+s_f)+s_f^{O(d)}. \tag{12}
\]
Here the second term is charged only if a principal-generator test is requested.

To see the separation, put \(B_\mu=2+\|\mu\|_\infty\) and \(A_I=[O:I]\). A first LLL vector has coefficient norm at most \(2^{(d-1)/4}A_I^{1/d}\). Choose \(a_0\in A_I\mathbb Z\) congruent to one modulo \(N\), and round it in the independent columns \(NbU^j\). Subtracting the rounded combination yields \(a\in I\), \(a\equiv1\pmod{NO}\), with
\[
       I'=(a)I^{-1}\subseteq O,\qquad
       [O:I']\le D_f=(4NdB_\mu)^{4d^2}.                    \tag{13}
\]
The reduction reverses the class by a principal factor of mark one; two applications preserve the original marked class. The initial LLL, inverses, coordinate rounding and HNF calculations are polynomial in \(S_{\rm raw}+s_f\). They can involve \(\log A_I\), but do not enumerate a numerical interval of length \(A_I\).

After the two reductions, the retained ideal \(J\) has index at most \(D_f\), and its HNF coefficients have bit length polynomial in \(s_f\) alone. Products before the next reduction have index at most \(D_f^2\). A generator of \(J\), if one exists, can be centered using the held mark-one logarithm basis. The coefficient cap then depends only on the field and \(\log D_f\). The ideal-index enumeration has norm-to-index ratio one, so its cost is \(s_f^{O(d)}\). It returns the generator marks through this small representative; no expanded generator of a huge original ideal product is required. Binary powers add polynomial work in the exponent lengths between such tests. This is the same enumeration proof as in the cited source, with its initial raw-basis dependence separated rather than placed inside the exponent \(O(d)\).

Write \(L=\log N\) and \(Q=(L(\log L)^3)^{1/4}\). For native \(h\asymp(L/\log L)^{1/4}\), held \(s_f=\operatorname{poly}(L)\), and \(T,\log(1/\epsilon)\le\exp(O(Q))\), the prime-bank invoice is \(\exp(O(Q))\). An acquired prime can have \(\log p=\exp(O(Q))\); its initial processing is still polynomial in that written length. Every subsequent principal-generator enumeration costs \(s_f^{O(d)}=\exp(O(Q))\). Thus any \(\exp(O(Q))\)-sized collection of the specified ideal operations and tests, with total binary exponent length at most \(\exp(O(Q))\), remains within that budget. This statement concerns the cost of those operations, not the number of tests needed to solve an unproved relation or incidence problem.

The prescribed-field bank removes a sampling restriction. It does not bound an odd class period, supply a full-rank principal relation lattice, ensure a desired relative class component, or make a factor-producing outcome inevitable. Those remain separate arithmetic conditions.
