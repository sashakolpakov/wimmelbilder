# Global counting and exact listing for two binary-form inequalities

Supply coprime integral homogeneous binary forms \(F,G\) of degrees \(d,e\ge1\) with nonzero resultant \(R\), a full-rank integral lattice basis \(T\) of index \(D=|\det T|\), and positive rational bounds \(A_0,B_0\). Set
\[
 k=d+e,\qquad X=\frac1D\left(\frac{A_0^e B_0^d}{|R|}\right)^{1/(de)}.
\]
Count projectively distinct lattice-primitive pairs \(p=(u,v)\) satisfying \(|F(p)|\le A_0\) and \(|G(p)|\le B_0\). A pair primitive in \(\mathbb Z^2\) is primitive in every integral lattice containing it. Then the number \(m\) of qualifying slopes satisfies
\[
 m\le k-1+256\exp(1)X,\qquad
 \binom{k}{e}X^{de}<1\ \Longrightarrow\ m\le k-1.                     \tag{1}
\]
No height, slope window, or denominator bound is required. With dense coefficient lists, all such pairs up to sign can be listed deterministically in \((1+d+e+X)\) times a polynomial in the written input length. For the subset primitive in \(\mathbb Z^2\), add an ordinary gcd check. Additional specified divisibility tests on the actual values can also be applied to the exact list.

## Evaluating the Sylvester determinant on projective points

Choose any \(k\) projectively distinct points \(p_1,\ldots,p_k\) from the set. The homogeneous Sylvester map is multiplication by \(F\) and \(G\) from forms of degrees \(e-1\) and \(d-1\) into the forms of degree \(k-1\). Its determinant in monomial bases is \(R\) up to sign. Evaluate the target monomials at the \(p_i\). This evaluation matrix has determinant, up to sign, \(\prod_{i<j}\det(p_i,p_j)\). The ordinary Vandermonde formula gives the identity when the second coordinates are nonzero, then the polynomial identity gives it for all pairs including infinity. The determinant of the composite is thus \(R\) times that product up to sign. [Coxon, proof of the Sylvester resultant bound](https://arxiv.org/pdf/1412.6011#page=4)

Expand the composite by its \(e\) columns using \(F\). Each row-partition term has the factors \(\prod_{i\in S}F(p_i)\prod_{j\notin S}G(p_j)\) for some \(|S|=e\). Its two homogeneous Vandermonde factors cover the pairs internal to \(S\) and its complement. Dividing by the full Vandermonde and applying the triangle inequality leaves just the cross determinants:
\[
 |R|\le
 \sum_{|S|=e}
    \frac{\prod_{i\in S}|F(p_i)|\,\prod_{j\notin S}|G(p_j)|}
         {\prod_{i\in S,\ j\notin S}|\det(p_i,p_j)|}.                  \tag{2}
\]
Each cross determinant is a nonzero multiple of \(D\). In particular \(k\) qualifying slopes would imply \(1\le\binom{k}{e}X^{de}\). This gives the second conclusion of (1).

## Selecting points with large cross determinants

Assume a finite qualifying set of size \(m\ge k\) is given. The estimate for arbitrary sets follows by applying it to finite subsets. For distinct members put \(r_{ij}=|\det(p_i,p_j)|/D\), \(L_0=(m-k+1)/64\), and \(w_{ij}=(\log(L_0/r_{ij}))_+\). Order the set by decreasing Euclidean norm, breaking ties arbitrarily.

For a fixed \(p_i\), points on a particular signed nonzero determinant level in the lattice differ by multiples of \(p_i\), since \(p_i\) is primitive in the lattice. The line for such a level does not pass through zero. Its chord in the closed disk of radius \(\|p_i\|\) is strictly shorter than \(2\|p_i\|\), so it contains at most two points in the coset spaced by \(\|p_i\|\). Consequently at most \(4u\) later points have \(r_{ij}\le u\), for any \(u\ge0\). Integrating this bound with measure \(du/u\) up to \(L_0\) bounds the outgoing weight of a point by \(4L_0\). The weight \(W\) over all unordered pairs is at most \(4(m-1)L_0\).

If \(m\ge2k\), some \(r=2k\) element subset has weight at most \(r(r-1)/16\). Indeed a uniform subset contains each edge with probability \(r(r-1)/(m(m-1))\), and \(L_0\le m/64\). Remove any vertex whose weighted degree in that subset exceeds \((r-1)/4\). At most \(r/2\) vertices are removed, by bounding the sum of weighted degrees by twice the subset weight. If \(k\le m<2k\), use the entire set as the subset, with \(r=m\). In this case \(W\le(m-1)(m-k+1)/16\), so the same threshold removes fewer than \((m-k+1)/2\) vertices if there are any to remove. At least \(k\) vertices survive in either case.

Retain \(k\) of the survivors. In any \(e\)-by-\(d\) partition of these \(k\) points the cross weight is bounded by the sum of the weighted degrees on the smaller side. Consequently it is at most \(\min(d,e)(r-1)/4\le de\), since \(r\le2k\). Each cross determinant satisfies \(\log r_{ij}\ge\log L_0-w_{ij}\). Multiplying the resulting bounds yields a cross determinant product at least \((D L_0/\exp(1))^{de}\) for every partition. Use these products in (2). Since \(\binom{k}{e}\le2^k\le4^{de}\), it follows that \(L_0\le4\exp(1)X\), giving the first inequality of (1).

## A computable height limit and a complete listing

Write \(F_T=F\circ T\), \(G_T=G\circ T\). The resultant \(R_T\) has \(|R_T|=D^{de}|R|\). This follows by substituting \(T\) in the homogeneous Sylvester map. On the space of binary forms of degree \(j\), the substitution has determinant \((\det T)^{j(j+1)/2}\). For diagonal matrices this follows from the monomials, and the general identity follows by change of basis and polynomial identity on diagonalizable matrices. The ratio of the determinants on the target and the two source spaces is \((\det T)^{de}\). Thus (1) for the pulled forms in \(\mathbb Z^2\) gives the same parameter \(X\) as for the original lattice. The pullbacks and their resultant have polynomial bit size in the dense inputs and the lattice basis.

The homogeneous Sylvester adjugate gives, for each coordinate \(i\), integral forms \(U_i,V_i\) of degrees \(e-1,d-1\) with
\[
       R_T W_i^{k-1}=F_T(W)U_i(W)+G_T(W)V_i(W).
\]
Choose signs consistently with the Sylvester determinant. These are explicit coefficient identities with polynomial bit complexity, since the adjugate entries are integer minors of a matrix of size \(k\) with polynomial bit size. They hold even when a later chart dehomogenization lowers the degree. With \(\|\cdot\|_1\) the coefficient norm, put
\[
       K_0=\max_{i=1,2}\{A_0\|U_i\|_1+B_0\|V_i\|_1\}.
\]
For a qualifying nonzero coordinate pair \(W\) of height \(H=\max(|W_1|,|W_2|)\ge1\), use the dominant coordinate's identity and divide by \(H^{k-1}\). It gives \(|R_T|\le A_0\|U_i\|_1/H^d+B_0\|V_i\|_1/H^e\le K_0/H\), so
\[
                         H\le\lfloor K_0/|R_T|\rfloor.              \tag{3}
\]
All quantities in (3) are computable in polynomial bit work. If the bound is below one the list is empty.

Use two charts with positive dominant coordinate as denominator, assigning ties to the first. Thus \(W_2>0, |W_1|\le W_2\) uses slope \(W_1/W_2\), and \(W_1>0, |W_2|<W_1\) uses slope \(W_2/W_1\) and the swapped forms. Every projective class has one chosen sign. Divide the positive denominator into dyadic bands \(V/2<v\le V\), covering (3) with polynomially many bands. Handle denominator one directly, including both axes. At all other bands, list the reduced fractions \(u/v\in[-1,1]\) of denominator at most \(V\) satisfying the two relaxed chart inequalities
\[
          |F_T(x,1)|\le A_0(2/V)^d,\qquad
          |G_T(x,1)|\le B_0(2/V)^e
\]
in the first chart, with the analogous expressions for the swapped forms in the second. Use deterministic root isolation and two-dimensional integer feasibility from the [previous exact sublevel listing](simultaneous-small-values-of-two-binary-forms-2026-12-05.md#exact-listing-without-scanning-the-denominator-range). This procedure also applies when a chart polynomial has lower degree or is constant. Resolve constant inequalities at the start and retain equality endpoints for the nonconstant tests.

Every such relaxed candidate in a band is coordinate-primitive and has actual pulled-form values at most \(2^dA_0,2^eB_0\), because its denominator is at most \(V\). Even before the final filters, its list size is therefore bounded by (1) with \(X\) increased by a factor of four. Filter using the band, the height bound, the chart tie rule, and the unrelaxed inequalities. Return \(TW\), checking ambient primitivity and any further prescribed divisibility if required. Coordinates in the lattice basis are primitive for every ambient-primitive input, so this final filter does not miss an eligible pair. Summing the polynomial bit work per band times \(O(1+d+e+X)\) proves the listing bound.

## Prescribed division and the quarter-scale range

If value bounds \(A,B\) refer to the quotients by fixed positive certified divisors \(q_1,q_2\), the exact count and listing use \(A_0=Aq_1\), \(B_0=Bq_2\). The multiplier on \(X\) is \(q_1^{1/d}q_2^{1/e}\) with the actual lattice index \(D\) charged in its denominator. No division of polynomial coefficients is assumed. For compatible slope conditions \(u\equiv r_i v\pmod{q_i}\) in \(\mathbb Z^2\), the combined class has index \(\operatorname{lcm}(q_1,q_2)\). Ambient \(\mathbb Z^2\) primitivity forces \(v\) to be a unit at the primes dividing those moduli, so incompatible classes give no ambient-primitive pair. The ratio \(q_1^{1/d}q_2^{1/e}/\operatorname{lcm}(q_1,q_2)\) is at most one for \(d,e\ge2\), or when the two moduli are coprime. This comparison requires that the actual divisors being credited are the imposed moduli. Higher-power divisibility must use its actual \(q_i\) and the actual lattice index. Several classes must be counted with their own indices unless their union has a common certificate.

For coprime integral forms sharing an affine root modulo \(N\), the Sylvester identity gives \(N\mid R\). Let \(n=\log N\) and \(\log_+x=\max(0,\log x)\). Suppose \(d,e\le n^{1/2-\epsilon}\) for fixed \(\epsilon>0\) and \(\max(\log_+ A_0,\log_+ B_0)=O(\sqrt{n\log n})\). Then \(e\log_+ A_0+d\log_+ B_0+\log\binom{k}{e}=O(n^{1-\epsilon}\sqrt{\log n})=o(n)\). The second inequality of (1) gives at most \(d+e-1\) primitive slopes at *any* height. The exact enumeration has polynomial written bit cost, in particular polynomial in \(n\) when the supplied inputs have polynomial bit length in \(n\). This shows that expanding the denominator range cannot supply a large simultaneous small-value list in this degree and value range. It leaves acquisition of the forms, estimates for other ranges or norms, and joint matching and saved-root probability open. The all-input \(L_N[1/4]\) objective remains open.
