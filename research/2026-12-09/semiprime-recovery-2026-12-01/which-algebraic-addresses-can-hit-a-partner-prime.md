# When a labeled power reading finds a divisor

At \(N=851\), two individually invertible readings give a proper divisor when compared on 66 of the 792 unit starting addresses. The comparison has a constant success probability on an infinite arithmetic family with both primes growing. A simpler Fermat gcd handles that family too. A separate count bounds the reach of individual readings from small fixed libraries.

The four cyclic mask channels motivated keeping the label on each observation. For the shifted Jacobi spectrum, the earlier calculation already covers every label of a frequency-preserving filter cascade. The entire record follows the blank law conditioned on the bin being bright. On balanced inputs its distance from the **unconditioned** blank law is \(N^{-1/2+o(1)}\) over quarter-many such records of quarter depth. The arithmetic readings here come from the public two-address experiment, where homogeneity lets us retain the numerical ratio \(z\) of the addresses. [Filter-label calculation](labelled-filter-paths-and-window-parity.md) · [Derivation of the scalar reading](what-two-address-readings-can-detect.md#direct-divisor-test-for-the-additive-defect)

## An address that depends on the input

Let \(N=pq\) with distinct primes \(p,q>3\), and compute

\[
 U=2^N\bmod N,\qquad f_N(U)=(1+U)^N-1-U^N\bmod N,\qquad g=\gcd(f_N(U),N).
\]

This takes three binary modular powers and a gcd, all with polynomial bit cost in \(\log N\). For \(N=3149\) the actual readings are

| Address \(z\) | \(f_N(z)\bmod N\) | gcd with \(N\) |
|---:|---:|---:|
| \(1\) | 2642 | 1 |
| \(2\) | 196 | 1 |
| \(2^N\bmod N=2644\) | 2479 | **67** |

The factorization \(3149=47\cdot67\) explains the separation. At 67 the address is 31, and \(31^{47}=50,\ 32^{47}=51\bmod67\). At 47 the address is 12, and \(12^{67}=16,\ 13^{67}=5\bmod47\). The nonzero residue at 47 is essential to getting a proper gcd. Both addresses in the two local fields avoid \(0,-1\) and the roots of \(X^2+X+1\). The six comparisons \(\gcd(2^{j(N-1)}-1,N)\) for \(1\le j\le6\) each give 1.

The separation persists for \(N=67r\) with all sufficiently large primes \(r\equiv47\bmod66\). At 67 all relevant powers have the residues in the example. At \(r\), the moving address reduces to \(2^{67}\), and the local defect reduces to the fixed positive integer \(f_{67}(2^{67})\), interpreted here without a modulus. The fixed-address and Fermat comparisons at \(r\) reduce to \(f_{67}(1), f_{67}(2)\), and \(2^{66j}-1\). Only finitely many primes divide these integers. Dirichlet's theorem supplies infinitely many primes in the residue class. This family keeps the divisor 67 fixed.

**Randomizing the base gives an exact control.** If \(p<q<2p\), both primes are odd and \(\gcd(N,(p-1)(q-1))=1\). In particular \(p\) cannot divide the even integer \(q-1\) strictly between \(p\) and \(2p\). Exponentiation by \(N\) permutes the units modulo \(N\). A uniform unit \(a\) therefore gives exactly the ordinary uniform-address gcd law at \(a^N\). Keeping the address identity matters in the example above.

Whenever \(\gcd(N,\varphi(N))=1\), let \(K_1(N)\) be the proper-gcd probability at a uniform unit. For the \(t\) addresses \(a,a^N,\ldots,a^{N^{t-1}}\) from one uniform seed, the probability that any of the individual defect gcds finds a divisor is at most \(tK_1(N)\), without independence. Early stopping on the observed history preserves this upper bound. There are infinitely many balanced pairs with \(q=p+h\), \(h=p^{1/2+o(1)}\), for which \(K_1(N)=O(h/p)\). On that family quarter-many individual gcds have success at most \(N^{-1/4+o(1)}\). A joint statistic of several numerical readings is a separate experiment. [Uniform-address bound and construction of the input family](when-extension-power-readings-reduce-to-scalars.md#growing-the-orbit)

## Comparing two readings on the same address sequence

Write \(T(x)=x^N\bmod N\). Starting with one public unit \(a\), retain the two residues \(y=f_N(a)\) and \(v=f_N(T(a))\). Compute

\[
             J_N(a)=v-T(y)\pmod N .
\]

This costs five binary modular powers in total, reusing \(T(a)\), followed by a gcd. Unit sampling can also return a divisor. The statistic compares the two orders of applying the same operations. Either individual residue can be a unit even when the orders agree modulo just one prime.

For \(N=851=23\cdot37\) and \(a=17\), the data are

| Modulus | \(T(a)\) | \(y\) | \(v\) | \(T(y)\) | \(J_N(a)\) |
|---:|---:|---:|---:|---:|---:|
| 851 | 314 | 632 | 769 | 539 | 230 |
| 23  | 15  | 11  | 10  | 10  | 0 |
| 37  | 18  | 3   | 29  | 21  | 8 |

Across all 792 units modulo 851, 693 give two unit readings. Exactly 66 of those give a proper gcd from \(J_N\), hence an additional success on \(1/12\) of the original unit draws. The count can be checked locally. At 23, 21 seeds give unit readings and exactly two of these, 17 and 19, give equality. At 37, 33 give unit readings and none of these give equality. CRT gives \(21\cdot33=693\) and \(2\cdot33=66\). A second example has fixed starting address 2 and \(N=14659=107\cdot137\). The unit readings are 13132 and 11733, with \(T(13132)=13231\) and \(\gcd(11733-13231,N)=107\).

For a fresh uniform unit at any \(N=pq\), let \(c_\ell\) be the local probability that both readings are units and \(e_\ell\) the probability that both are units **and** \(v=T(y)\) modulo \(\ell\). Then the exact probability of this additional success is

\[
       e_p(c_q-e_q)+e_q(c_p-e_p).
\]

This follows by separating the two possible orientations of the proper gcd and applying CRT. It prices all unit seeds, including those that give no reading of this kind. For example, at \(N=2419=41\cdot59\) each local field has 33 seeds giving two unit readings, and neither field has a single equality among those seeds. All 1089 global seeds with unit readings give gcd 1 for the comparison. Independent restarts cost polynomial work per draw. A uniform lower bound \(L_N[1/4,-O(1)]\) for the expression on the inputs left uncovered would suffice for the desired expected time using these readings.

**A family with positive probability on each input.** Let \(p\equiv1\bmod8\) be prime. Take a prime \(q>100p^2\) with \(q\equiv(p+1)/2\bmod(p-1)\). Such primes exist for each \(p\), since \(\gcd((p+1)/2,p-1)=1\). On \(N=pq\), a uniform unit produces two unit readings and a proper comparison gcd with probability at least

\[
 \frac{p-3-2\sqrt p}{8(p-1)}
 \left(1-\frac{2p^2}{q-1}\right).
\]

In particular this exceeds \(1/10\) for all sufficiently large \(p\) in the family.

At \(p\), \(T(x)=x\chi(x)\) for the quadratic character \(\chi\). Impose \(\chi(x)=-1\) and \(\chi(1+x)=\chi(1-x)=1\). Then \(T(x)=-x\), \(y=2x\), and \(v=-2x=T(y)\), since \(\chi(2)=\chi(-1)=1\). The two readings are distinct units at \(p\).

To count these \(x\), expand \((1-\chi(x))(1+\chi(1+x))(1+\chi(1-x))\) and sum over the field. The three linear character sums vanish. The three quadratic terms together contribute \(+1\), using \(\sum_x\chi((x-b)(x-c))=-1\) for \(b\ne c\) and \(\chi(-1)=1\). The cubic term is \(-\sum_x\chi(x-x^3)\), of magnitude at most \(2\sqrt p\) by Hasse's bound for \(y^2=x-x^3\). At \(x=0\) the product is 4, and at \(x=\pm1\) it is 0. Dividing the remaining sum by 8 gives the claimed lower count. [Hasse's theorem, Theorem 7.3](https://ocw.mit.edu/courses/18-783-elliptic-curves-spring-2021/5e4e3bd15c9a81db2ac186628da095bf_MIT18_783S21_notes7.pdf#page=1)

At \(q\), \(T(x)=x^p\). Write \(f_p(X)=(1+X)^p-1-X^p\) over \(\mathbb F_q\). The three polynomials \(f_p(X), f_p(X^p), f_p(X^p)-f_p(X)^p\) have total degree at most \((2p+1)(p-1)<2p^2\). Each is nonzero. For the third, the coefficient of \(X^{p+1}\) is \(-p^p\binom p2\), which is nonzero modulo \(q\). Away from their roots both readings are units and the comparison is nonzero at \(q\). The two local seeds are independent for a uniform unit modulo \(N\), giving the stated probability.

The arithmetic restriction on the inputs matters. Already \(p-1\mid 2(N-1)\). A uniform unit \(a\) therefore yields a proper divisor from \(\gcd(a^{2(N-1)}-1,N)\) with probability \(1-\gcd(2(p-1),q-1)/(q-1)>1-1/(50p)\) on this family. The joint experiment demonstrates usable information in the retained values. Its success probability on the remaining balanced inputs is open.

**A family where the extra reading is rare.** Choose a prime \(p>5\) with \(p\not\equiv1\bmod5\), and a prime \(q>p^3\) with \(q\equiv-1\bmod(p-1)\). Both primes can grow. At \(p\), \(T(x)=1/x\) on units. The seed \(x=-1\) gives a zero first reading. Elsewhere the first reading is \(y=-\Phi_3(x)/(x(1+x))\). If \(y\ne0\), the second reading is \(xy\) and the comparison is

\[
 xy-1/y=-\frac{\Phi_5(x)}{(1+x)\Phi_3(x)} .
\]

Indeed \(\Phi_3(x)^2-x(1+x)^2=\Phi_5(x)\). A zero would have order 5, impossible at this \(p\). Thus \(e_p=0\). At \(q\) the same nonzero polynomial comparison of degree at most \(p(p-1)\) gives \(e_q\le p(p-1)/(q-1)\). The exact formula bounds the additional success by \(O(N^{-1/4})\), since \(q>p^3\). A quarter-sized sequence of fresh unit seeds still has at most \(N^{-1/4+o(1)}\) chance of succeeding through this event. The cheap gcd \(\gcd(a^{N+1}-1,N)\) already succeeds here with probability \(1-\gcd(p+1,q-1)/(q-1)\) for a fresh uniform unit. These are bounds for the stated readings on this input family.

### Comparing ratios at two independent seeds

On the unit-reading branch put \(R(a)=v/T(y)\bmod N\). The single-seed comparison tests for a local ratio of 1. Two seeds \(a,b\) can instead test \(\gcd(R(a)-R(b),N)\), allowing any common local ratio. At \(N=2419\) this gives \(R(3)=775,\ R(57)=2250\), and gcd 59, even though the single-seed test fails on every admissible seed at that input.

For an exact per-draw count let \(m_\ell\) be the number of locally admissible unit seeds and \(D_\ell=\sum_z n_\ell(z)^2\), where \(n_\ell(z)\) counts admissible seeds of ratio \(z\). Include ordered seed pairs, with replacement. By CRT the probability of this comparison returning a divisor with all inputs to both ratios invertible is

\[
 \frac{D_p(m_q^2-D_q)+D_q(m_p^2-D_p)}
 {((p-1)(q-1))^2}.
\]

Direct enumeration gives \(m_{41}=m_{59}=33,\ D_{41}=121,\ D_{59}=97\). Hence the probability is \(26741/672800\) per pair of uniform units. These counts include every admissibility loss. Each evaluation uses a constant number of modular powers and gcds or inversions. A lower bound for growing balanced inputs is open.

## A bound for a library of addresses

Choose an ordered pair of distinct primes uniformly in \([X,2X]\). For each possible local prime \(\ell\), fix a set \(Z_\ell\) of at most \(S\) points in \(\overline{\mathbb F}_\ell\), omitting \(0,-1\) and both roots of \(\Phi_3(Z)=Z^2+Z+1\). The set may depend freely on \(\ell\). It must contain the possible local addresses over **all choices of the partner prime**. The probability that at least one of the two lists has a point at which \(f_N\) vanishes is

\[
 O\!\left(S\log X\,(X^{-1/6}+X^{-1/2})\right).
\]

This allows adaptive choices from the lists, as well as random lists defined from a common random tape independent of the primes, with the same size guarantee for each tape. For \(S=L_N[1/4,O(1)]\) the bound is \(N^{-1/12+o(1)}\), using \(X^2\le N\le4X^2\). It bounds this particular local event, which is necessary for a divisor from a nonexceptional root of a resultant. A different readout or an earlier gcd can succeed by a different event.

**The successful exponents have distinct differences.** In characteristic \(\ell\), with partner prime \(r\), \(f_N(z)=f_r(z)^\ell\). Set \(u=z,\ v=1+z\). Let \(T\) be the order of the pair \((u,v)\) in the multiplicative group of the algebraic closure squared. All these orders are finite. Write \(S_z\) for the residues \(a\bmod T\) with \(v^a-u^a=1\). If \(a\) and \(a+d\) both belong to \(S_z\), then

\[
 u^a(v^d-u^d)=1-v^d.
\]

For \(d\ne0\bmod T\) the coefficient on the left cannot vanish in a solution. Otherwise \(v^d=u^d=1\). Thus \(d\) determines \(u^a\) and \(v^a\), and consequently \(a\bmod T\). In a block of \(L\le T\) consecutive integers each positive difference occurs at most once, giving \(\binom{k}{2}\le L-1\) for its \(k\) hits. Splitting any interval of length \(X+1\) into complete blocks and one remainder now gives \(O(X/\sqrt T+\sqrt X)\) integer hits when \(X\ge2\). The same unique-difference calculation occurs in finite-field Costas arrays. [Golomb, Theorem 3](https://doi.org/10.1016/0097-3165(84)90015-3)

**Small joint orders occur at few primes.** Let \(T_{\min}(\ell)\) be the minimum joint order over all the allowed points in the algebraic closure. Define

\[
 A_t(Z)=
 \begin{cases}
 (Z^t-1)/\Phi_3(Z),&6\mid t,\\
 Z^t-1,&6\nmid t,
 \end{cases}
 \qquad W_t=\operatorname{Res}_Z(A_t(Z),(1+Z)^t-1).
\]

In characteristic zero, \(|z|=|1+z|=1\) forces \(z\) to be a primitive cube root of unity, and \(1+z\) then has order six. The deletion therefore makes every \(W_t\) a nonzero integer. The product over the complex roots of the monic \(A_t\) gives \(\log |W_t|\le t\log(2^t+1)\). If an allowed point at \(\ell\) has joint order \(t\), reduction of the same polynomials gives a common root, so \(\ell\mid W_t\). This construction uses modified Wendt resultants. Burde and Moens remove the common factor from both polynomials in their normalization for \(6\mid t\). [Burde and Moens, Definition 2.2](https://doi.org/10.1080/00927872.2022.2069791)

The total logarithm of \(\prod_{t\le V}|W_t|\) is \(O(V^3)\). Every prime in \([X,2X]\) dividing that product contributes at least \(\log X\). Dividing by the dyadic prime count \(\asymp X/\log X\) gives

\[
 \Pr_\ell(T_{\min}(\ell)\le V)\ll\min(1,V^3/X).
\]

By the tail integral for \(T_{\min}^{-1/2}\), its mean is at most \(\tfrac12\int_1^\infty \min(1,Cv^3/X)v^{-3/2}\,dv=O(X^{-1/6})\). For each fixed \(\ell\), sum the preceding integer-hit bound over its list and divide by the number of possible partner primes, \(\asymp X/\log X\). Averaging over \(\ell\) and including both orientations proves the asserted probability bound. The proof requires no computation of the resultants \(W_t\).

**Exceptional roots have a direct test.** For every prime partner \(r>3\), \(f_r\) vanishes at \(0,-1\) and at the two primitive cube roots. For the cube roots this follows from \(r\equiv\pm1\bmod6\) and \(1+z=-z^2\). Given a monic written address polynomial \(G\), the integer \(G(0)G(-1)\operatorname{Res}(G,\Phi_3)\) detects those intersections by a gcd with \(N\). If a proper gcd of \(\operatorname{Res}(G,f_N)\) arises from any of these four roots, this smaller test already returns the same factor. This accounts for the reason for their deletion in the theorem.

## How much the moving address varies

For \(U=2^N\), the local address at \(\ell\) is \(2^r\). At most \(1+X/d_\ell\) partner integers in \([X,2X]\) give any particular exponent class modulo \(d_\ell=\operatorname{ord}_\ell(2)\). Thus the single address reaches \(\gg d_\ell/\log X\) distinct values as the partner prime varies. If \(d_\ell\le V\), then \(\ell\) divides \(\prod_{j\le V}(2^j-1)\), whose logarithm is \(O(V^2)\). With \(V=\sqrt X/\log X\), all but \(O(1/\log^2 X)\) of the local primes therefore have \(\gg\sqrt X/(\log X)^2\) possible addresses. Removing the four exceptional values changes this by at most four.

For a fixed library to have even inverse-quarter hit probability on average via the allowed points, the bound above requires \(S\ge X^{1/6-o(1)}\). The moving address clears this necessary support requirement while evaluating only one address on each input. The outstanding quantity is the probability of a reading vanishing at **exactly one** factor on the inputs left to handle. Neither the support estimate nor the example supplies that probability for growing balanced factors. No all-input \(L_N[1/4,O(1)]\) running time follows.
