# The complete small-norm list for a wide window of monic fields

For the monic norm-two family below, the full simultaneous small-norm list is usually exactly the signed products of the prescribed linear factors. The probability of any other polynomial surviving a final uniform field draw is at most \(N^{-1+o(1)}\). With probability at least \(1-N^{-1/2+o(1)}\), the simultaneous square relations are exactly the formal parity relations among those factors and the sign. These probabilities refer to the explicit parameter law on the branch where the initial inversions are legal.

## The sampled family

Let \(N\) be odd and sufficiently large, put \(n=\log N\), \(Q_N=n^{1/4}(\log n)^{3/4}\), and choose an integer \(s\asymp n^{1/4}\). Set
\[
  C=4(s+1),\qquad W=C^{2s+2},\qquad a_i=2(W+i),\qquad
  V(X)=\prod_{i=1}^s(X-a_i)^2,\qquad d=2(s+1).
\]
Put \(b=\lfloor\log_2 N\rfloor\) and \(J=2^{b-3}\), so \(N/16<J\le N/8\). Let \(m\) be the least positive power of two with \(m>a_s\) and \(m^2\ge JN\). For sufficiently large \(N\), \(a_s<\sqrt{JN}\) and \(m\le2\sqrt{JN}\le N/\sqrt2<N\). If all \(m-a_i\) are units modulo \(N\), take \(w\in[0,N)\) with
\[
 w\equiv -V(m)^{-1}-2^{-1}m^2\pmod N,\qquad
 f_t(X)=2+V(X)(X^2+2(w+Nt)),\qquad 0\le t<J .
\]
The [original family proof](monic-complex-smooth-norm-block-and-unit-rank-2026-12-05.md) gives monicity, distinctness, the common residue root \(m\), irreducibility by Eisenstein at two, total complexity, and \(f_t(a_i)=2\). Its ideal and unit-rank arguments apply to each \(t\) since \(w+Nt\ge0\). Each requested polynomial is constructed in time polynomial in \(n\), using the bound \(\log\|V\|_1=O(s^2\log(s+1))\) and \(\log(1+NJ)=O(n)\). The value \(J\) sets the size of the sampling interval. Only the requested fields are constructed.

Sample a requested number of distinct indices uniformly without replacement. For each next draw, sample an integer rank in the remaining interval by binary rejection, and translate it to an unused index with the sorted earlier draws. The expected sampler cost is polynomial in \(n\) and the number of draws. Conditional on any fixed sequence of earlier draws and any computations made on them alone, the final index is uniform on the remaining \(J-h\) choices, where \(h\) is the length of that sequence.

## One additional field filters the complete list

Take \(r\ge2\) fixed or \(r=O(n^\gamma)\) for fixed \(0<\gamma<1/12\). Write \(h=\lceil r/2\rceil\) and \(Y=2^{r-1}\). For the first \(h\) fields, let \(\mathcal L\) consist of every nonzero integral polynomial \(P\) of degree less than \(r\) whose absolute norm is at most \(Y\) in each field. The [exact listing argument](exact-dyadic-unit-saturation-and-smooth-atom-squareclasses-2026-12-05.md#application-to-the-monic-norm-two-family) applies uniformly to these choices. The fields give at least \(2h\ge r\) available conjugate evaluation nodes for interpolation. Their dense polynomials have polynomial written size, which gives a computable coefficient box of polynomial logarithmic height. The relaxed single-form threshold \(16^dY\) has logarithm \(O(d)\), and \(d\ge2r\) eventually. The log count bound \(O((r+1)^3\log n)\) and the extra listing overhead \(O(r\log n)\) are \(o(Q_N)\). Thus the full list has size \(\exp(o(Q_N))\) and can be obtained in that bit time before the final draw. The first list contains all polynomials meeting the norm bounds, including ones whose norms are not powers of two. [Evertse, Theorem 1](https://publi.math.unideb.hu/paper/592/download/10_5486_PMD_2000_2325.pdf)

For a fixed nonzero \(P\in\mathbb Z[X]\) of degree \(e<r\), its norm at parameter \(t\) equals the integer resultant
\[
 R_P(t)=\operatorname{Res}_X(f_t,P)
 =(-1)^{de}\operatorname{lc}(P)^d\prod_{P(\beta)=0}
       \bigl(2+V(\beta)(\beta^2+2w+2Nt)\bigr).
\]
Roots are counted with multiplicity. A factor in the product is the constant 2 exactly at an anchor. Every other factor is linear with nonzero leading coefficient. The degree of \(R_P\) equals the number of nonanchor roots counted with multiplicity. In particular, the constant case is precisely
\[
       P=c\prod_i(X-a_i)^{e_i},\qquad c\in\mathbb Z\setminus\{0\},\quad \sum_i e_i<r .
\]
In that case \(|R_P|=|c|^d2^{\sum e_i}\). Since \(d>r-1\), the norm bound holds exactly when \(c=\pm1\).

For each fixed \(P\), every \(R_P(t)\) belongs to one residue class modulo \(N\). Indeed \(f_t\equiv f_0\pmod N\) coefficientwise and the resultant is an integer polynomial in the coefficients. As \(2Y<N\) eventually, at most one integer of that residue class lies in \([-Y,Y]\). A nonconstant \(R_P\) of degree \(e'\) takes this value at at most \(e'\) distinct integer indices. For \(P\in\mathcal L\) nonconstant in this sense, \(h\) such indices have already been used. Thus at most \((r-1-h)_+\) unused indices can admit each such \(P\). Conditioning on the first \(h\) indices, the probability that any unexpected \(P\) survives the last draw is at most
\[
               \frac{|\mathcal L|(r-1-h)_+}{J-h}\le N^{-1+o(1)} .
\]
This bound is uniform in the prefix. The complete list after the final draw is therefore exactly the \(2\binom{s+r-1}{r-1}\) signed anchor monomials, except on the bounded event. Each displayed monomial belongs to the list for every draw.

The same congruence gives a deterministic list statement for \(r\) distinct fields. For every integer \(2\le r\le d\) with \(2Y<N\) and \(r\le J\), the full list across any \(r\) distinct indices is exactly the signed anchor monomials. A nonconstant \(R_P\) would have to take the same integer value at \(r\) distinct indices despite having degree at most \(r-1\). If \(r=O(s)\), writing the resulting list directly costs \(\exp(O(s+r))\operatorname{poly}(n)=\exp(o(Q_N))\). This version uses no norm enumeration.

## Independence of the square classes in the last field

Use the variable \(T\) in the sampled coordinate \(t\). The coefficients of \(T\) and 1 in \(f_T\) are \(2NV\) and \(2+V(X)(X^2+2w)\). They are coprime in \(\mathbb Q[X]\), so the linear polynomial in \(T\) is irreducible in \(\mathbb Q[T,X]\). Monicity in \(X\) then gives irreducibility over \(\mathbb Q(T)\). For the generic class \(\theta\), this field is \(\mathbb Q(T,\theta)=\mathbb Q(\theta)\), since
\[
                   T=-\frac{2/V(\theta)+\theta^2+2w}{2N}.
\]
Here \(\theta\) is transcendental over \(\mathbb Q\). For a nonzero binary exponent vector write
\[
             A(X)=(-1)^\epsilon2^\delta\prod_i(X-a_i)^{e_i}.
\]
In the rational function field it is nonsquare. A selected anchor has valuation one, and if all anchors are omitted the constant is one of \(-1,2,-2\). The constants of \(\mathbb Q(\theta)\) algebraic over \(\mathbb Q\) belong to \(\mathbb Q\).

The generic extension by \(\sqrt{A(\theta)}\) has degree \(2d\) over \(\mathbb Q(T)\). Choose a positive integer \(c\le1+\binom{2d}{2}\) for which \(\theta+c\sqrt{A(\theta)}\) separates all embeddings. Each pair of distinct embeddings can agree at at most one choice of \(c\), because their images cannot coincide on both generating elements. Its monic polynomial is the resultant
\[
      S_A(T,Z)=\operatorname{Res}_X\bigl(f_T(X),(Z-X)^2-c^2A(X)\bigr).
\]
It is irreducible in \(\mathbb Q[T,Z]\), with \(Z\)-degree \(2d\) and \(T\)-degree at most \(\max(2,s)\) by the Sylvester determinant. The same determinant bounds its logarithmic coefficient height polynomially in \(n\), uniformly in \(A\). Indeed both input coefficient \(\ell^1\) norms have polynomial logarithms by the anchor bounds and \(c=O(d^2)\). A determinant of dimension \(O(d+s)\) increases the logarithmic bound by at most a polynomial factor. Since \(S_A\) is monic, the logarithm of its rational projective height is bounded by the same estimate. If \(A(\theta_t)\) is a square in the degree-\(d\) specialized field, \(S_A(t,Z)\) has a root of degree at most \(d\). It is then reducible, since it retains degree \(2d\).

Theorem 1.1 of Paredes–Sasyk over \(\mathbb Q\) bounds the reducible specializations in the interval by
\[
 C_{\mathbb Q}2^{25D_Z}D_Z^{26}D_T^{21}(1+\log H)^6\sqrt J,
\]
where \(D_T,D_Z\) are the two degrees and \(H\) is the polynomial's height. A constant-in-\(T\) irreducible polynomial contributes zero exceptions. Apply the estimate to each of the at most \(2^{s+2}-1\) words. The total number of bad indices is at most \(2^{50d+s+2}\operatorname{poly}(n)\sqrt J=N^{1/2+o(1)}\). The argument counts exceptions and requires no enumeration of the resolvents. With \(O(r)\) earlier draws, division by the remaining interval size gives a conditional failure probability at most \(N^{-1/2+o(1)}\). [Paredes–Sasyk, Theorem 1.1](https://arxiv.org/pdf/2202.10420v2)

## Exact square relations and unit index

On the intersection of the two good events, write the signed anchor monomials as a matrix with a sign row and one exponent row per anchor, reduced modulo two. Its nullspace is the full set of binary products of list entries whose values are squares in every drawn field. Membership suffices because even signed exponents give an actual polynomial square before evaluation. It is necessary because the last field has independent classes of \(-1,2,\theta_t-a_1,\ldots,\theta_t-a_s\). If a separate generator 2 is included, append its independent parity row. A union bound gives the stated joint probability. The two events need no independence assumption. For the deterministic list version one can sample \(r-1\) distinct indices first and one uniform unused index last, with the same square-class bound.

In the last field, \(u_i=(\theta_t-a_i)/(\theta_t-a_s)\) for \(i<s\) and \(v=2/(\theta_t-a_s)^d\) have full free unit rank by the original proof. Their square classes and that of \(-1\) are independent, using that \(d\) is even. A field square root of a unit is a unit. The cyclic torsion group has 2-primary order two, since a fourth root of unity would make \(-1\) a square. Thus these \(s+1\) classes give a basis of the maximal unit group's square classes. The free index is odd, and the subgroup including \(-1\) has odd index in the full unit group. The same odd index holds for the subgroup generated by \(-1,2,\theta_t-a_1,\ldots,\theta_t-a_s\) in the group of elements with ideal support above two. In fact the original ideal calculation gives one prime above two, generated by \(\theta_t-a_s\). Dividing by its valuation leaves an ordinary unit.

The event bounded here is a nonformal square relation in the specified small-norm family. It concerns arithmetic in characteristic-zero fields on the initial unit branch. The original factoring-source matching and saved-root event remains a separate probability estimate. This result establishes no lower bound for that event, and the all-input \(L_N[1/4]\) objective remains open.
