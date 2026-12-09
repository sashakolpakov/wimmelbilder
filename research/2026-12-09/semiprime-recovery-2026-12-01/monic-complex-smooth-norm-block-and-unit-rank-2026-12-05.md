# Monic totally complex forms with smooth values and full unit rank

On the guard stated below, the construction for odd \(N\) either displays a proper divisor through an ordinary gcd test or supplies a family of distinct monic Eisenstein polynomials sharing one root modulo \(N\). Every polynomial is totally complex. Each has the same list of exactly factored norm-\(2\) linear atoms and an explicit subgroup of norm-one units of full rank. Full rank here means finite index modulo the roots of unity, with the index undetermined.

The earlier [totally complex radix family](coefficient-height-from-real-place-constraints-2026-12-05.md#examples-of-supplying-forms-and-actual-small-values-on-odd-inputs) supplies small absolute norm bounds. The earlier [prescribed-norm family](../wimmelbilder/notes/prescribed-norm-seed-family.md) has many equal prescribed values in one nonmonic, totally real polynomial. The squared-anchor construction below uses a different coefficient law. None of the conditioning or success estimates from those families enters its proof.

## Arithmetic construction

Supply positive integers \(s,h\), and set
\[
 C=4(s+1),\qquad W=C^{2s+2},\qquad a_i=2(W+i)\quad(1\le i\le s),
 \qquad V(X)=\prod_{i=1}^s(X-a_i)^2 .
\]
Put \(d=2(s+1)\). Let \(m\) be the least positive power of two strictly greater than \(a_s\) and satisfying \(m^2\ge hN\). Use the construction when \(m<N\), a guard verified below in the intended range.

For each \(i\) compute \(\gcd(m-a_i,N)\). If it exceeds one it is a proper divisor, since \(0<m-a_i<N\). Otherwise \(V(m)\) is a unit modulo \(N\). Let \(w\in[0,N)\) be the representative
\[
                   w\equiv -V(m)^{-1}-2^{-1}m^2\pmod N .
\]
For \(0\le j<h\) put
\[
            A_j(X)=X^2+2(w+jN),\qquad f_j(X)=2+V(X)A_j(X).
\]
These are monic of degree \(d\) and have \(m\) as a root modulo \(N\). They are distinct because the values \(f_j(m)\) differ by nonzero multiples of \(2NV(m)\). The polynomials \(A_j(x),V(x)\) are nonnegative for real \(x\), so \(f_j(x)\ge2\) on the real line.

Reduction modulo two gives \(f_j(X)\equiv X^d\), since all anchors are even. The constant coefficient is \(2\pmod4\), because \(V(0)\) is divisible by four. Thus each \(f_j\) is irreducible by Eisenstein at two. For every anchor it satisfies \(f_j(a_i)=2\) exactly.

All quantities are obtained by integer arithmetic in time polynomial in \(s,h,\log N\) on the stated guard. In particular \(W\) has \(O(s\log(s+1))\) bits and \(m\) is obtained by doubling. Before polynomial multiplication,
\[
 \|V\|_1=\prod_{i=1}^s(1+a_i)^2,\qquad \|A_j\|_1=1+2(w+jN).
\]
These bounds give coefficient bit lengths \(O(1+s^2\log(s+1)+\log(hN))\) for the explicit dense output. Distinct defining polynomials suffice for the interpolation condition used below. The construction does not require the abstract fields to be pairwise nonisomorphic.

## Exact ideal support at two

Fix \(j\), let \(\theta\) be the class of \(X\) in \(K=\mathbb Q[X]/(f_j)\), and put \(x_i=\theta-a_i\). Every \(x_i\) is an algebraic integer of norm \(f_j(a_i)=2\), using the even degree. Thus its principal ideal in the maximal order has index two and is prime. For any prime \(\mathfrak p\) above two, reduction of \(f_j(\theta)=0\) gives \(\theta^d=0\) in the residue field and hence \(\theta=0\) there. Every \(a_i\) is even, so \(\mathfrak p\) contains every \(x_i\). Each principal ideal already has prime index, so all are equal to the same unique \(\mathfrak p\). Comparing ideal norms gives \((2)=\mathfrak p^d\).

It follows that the following elements are units in the maximal order, each of norm one:
\[
        u_i=x_i/x_s\quad(1\le i<s),\qquad v=2/x_s^d .             \tag{1}
\]
They have explicit representations over \(\mathbb Q\) in the power basis. With \(q_s(X)=(f_j(X)-2)/(X-a_s)\) integral, one has \(x_s^{-1}=-q_s(\theta)/2\). Multiplication and reduction modulo the monic defining polynomial construct (1) with polynomial bit cost. The ideal argument proves their integrality without computing a maximal-order basis. The common root supplies evaluation on the order \(\mathbb Z[\theta]\). No extension of that evaluation to the maximal order is used here.

## Full rank from the complex embeddings

Set \(\varepsilon=C^{-2s}\). On each disk \(|z-a_i|\le1\), one has \(\Re z\ge2W-1\) and \(|\Im z|\le1\). Therefore
\[
        \Re A_j(z)\ge (2W-1)^2-1 \ge W^2 .
\]
In particular \(A_j\) has no zero on the disk. On the circle \(|z-a_i|=\rho\) for either \(\rho=\varepsilon\) or \(\rho=1\), all other anchors are at distance at least \(2-\rho\ge1\). It follows that
\[
      |A_j(z)V(z)|\ge W^2\rho^2\ge W^2\varepsilon^2=C^4>2 .
\]
Rouché’s theorem gives exactly two roots of \(f_j\) inside each of the small disks and exactly two inside each corresponding radius-one disk, with no roots on their boundaries. The radius-one disks have disjoint interiors, and \(f_j\) has no real zeros. Each small disk therefore contains a conjugate pair. Since the full degree is \(2(s+1)\), the remaining pair is at distance strictly greater than one from every anchor. [Rouché’s theorem](https://math.berkeley.edu/~avizeff/complex_analysis_S26/lecture_23.html)

Choose one root \(\theta_i\) from each small disk, and one further root \(\theta_*\) from the remaining pair. All define embeddings of \(K\). Put \(L_{ij}=\log|\theta_i-a_j|\) for \(1\le i,j\le s\). The diagonal entries are less than \(-2s\log C\), and the off-diagonal entries are positive and at most \(\log C\), by the anchor spacing and the small disk bound. Thus \(L\) is strictly row diagonally dominant with negative row sums, and is invertible.

There is no multiplicative relation modulo torsion among \(2,x_1,\ldots,x_s\). In fact a relation with exponent zero on two would give a vector in the kernel of \(L\). For a relation with exponent \(b\ne0\) on two, let \(y_i\) be minus the exponent on \(x_i\) divided by \(b\). Taking absolute values at the first \(s\) embeddings gives \(Ly=(\log2)\mathbf1\). If the largest coordinate \(y_i\) were nonnegative, that row would give
\[
       (Ly)_i\le y_i\sum_j L_{ij}\le0
\]
by off-diagonal nonnegativity. Hence every \(y_i\) is negative. At the remaining embedding all \(\log|\theta_*-a_i|\) are positive, so their dot product with \(y\) is strictly negative. The same relation would require that dot product to be \(\log2\), a contradiction.

Independence of the units (1) modulo torsion now follows by writing their exponent vectors on the independent elements \(2,x_1,\ldots,x_s\). The exponent on two is precisely the exponent on \(v\), and once that is zero the exponents on \(x_i\) for \(i<s\) are precisely those on \(u_i\). The signature is \((0,s+1)\), so Dirichlet’s unit theorem gives rank \(s\). The \(s\) supplied independent units therefore span the full rank. The argument controls the rank and leaves the finite index undetermined. [Dirichlet’s unit theorem](https://math.ucla.edu/~sharifi/notes/algnum-ch04.html)

## A quarter-scale specialization and smooth atoms

Put \(n=\log N\), choose \(s\asymp\sqrt{n/\log n}\), and choose \(h=\lceil r/2\rceil\) for coefficient dimension \(r\ge2\). The choice of \(s\) can be made by integer bit-length computations. Take \(r\) fixed or \(r=O(n^\gamma)\) for fixed \(0<\gamma<1/12\). Since \(\log a_s=O(s\log(s+1))=o(n)\) and \(h\) is polynomial in \(n\), the power-of-two cutoff gives \(m<N\) for all sufficiently large \(N\). On the unit branch the whole family is supplied in polynomial bit time in \(n\).

Every product \(\prod_i(X-a_i)^{e_i}\) with nonnegative integer exponents and \(1\le\sum_i e_i<r\) has resultant \(2^{\sum_i e_i}\) with every \(f_j\). These are distinct nonconstant polynomials by unique factorization, with explicit complete norm factors. The individual linear atoms already give \(s\) elements. For the full family of products there are \(\binom{s+r-1}{r-1}-1\) choices, all with logarithmic coefficient height \(O(r\log(1+a_s))\).

Use the common norm bound \(2^{r-1}\). With \(h\) distinct totally complex forms, there are \(2h\ge r\) available interpolation nodes from the simultaneous norm bounds. The [computed-height listing](coefficient-height-from-real-place-constraints-2026-12-05.md) therefore lists every qualifying polynomial of degree less than \(r\) in \(\exp(o(Q_N))\) bit time, where \(Q_N=n^{1/4}(\log n)^{3/4}\). Its degree hypothesis holds since \(d=2(s+1)\) grows faster than \(n^{\gamma+1/4}\), and \(\log(2^{r-1})=O(\sqrt{n\log n})\). In particular the constructed smooth products lie in the actual complete list. No claim about smoothness for the other listed polynomials is needed.

The construction supplies the exact norm factors and full unit rank, with every displayed prime-ideal factor lying over two. The unit subgroup index and its parity remain unknown. The proof supplies no independent saved-root law or probability bound for a useful joint matching and saved-root event. The all-input \(L_N[1/4]\) goal remains open.
