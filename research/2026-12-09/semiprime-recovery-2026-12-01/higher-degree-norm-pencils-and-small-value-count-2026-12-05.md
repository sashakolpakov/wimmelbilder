# Higher-degree norm pencils and simultaneous small values

Let \(f,g\in\mathbb Z[X]\) be distinct monic irreducible polynomials of degrees \(d,e\), and let the relation polynomials under study have degree at most \(t<\min(d,e)\). The two norms of an integral polynomial \(P\) mean \(\operatorname{Res}(f,P)\) and \(\operatorname{Res}(g,P)\). They are nonzero integers for every nonzero \(P\) in this degree range. This note gives an exact transfer to a supplied two-dimensional coefficient subspace, an effective classification of the exceptional subspaces for \(t=2\), and a separate count over the full coefficient space when the field degrees are sufficiently large compared with \(t\).

## The exact resultant of a norm pencil

Supply two rationally independent integral polynomials \(A,B\) of degree at most \(t\). Put
\[
     F(U,V)=\operatorname{Res}(f,UA+VB),\qquad
     G(U,V)=\operatorname{Res}(g,UA+VB).
\]
The monic hypothesis makes these homogeneous of degrees \(d,e\), including substitutions at which \(UA+VB\) drops degree. In a splitting field, their factors are the linear evaluation forms \(A(\alpha)U+B(\alpha)V\) and \(A(\beta)U+B(\beta)V\), for roots of \(f\) and \(g\), respectively. Multiplying the linear resultants gives, up to the convention for signs,
\[
     \operatorname{Res}_{U,V}(F,G)=
     \operatorname{Res}_X(f,g)
       \prod_{\substack{f(\alpha)=0\\ g(\beta)=0}} C(\alpha,\beta),
     \qquad
     C(X,Y)=\frac{A(X)B(Y)-B(X)A(Y)}{X-Y}.                         \tag{1}
\]
The homogeneous resultant is multiplicative in each argument and is the coefficient determinant for two linear forms. [D’Andrea–Dickenstein, homogeneous resultants](https://arxiv.org/abs/math/0007036)

The numerator of \(C\) is divisible by \(X-Y\) in \(\mathbb Z[X,Y]\), since the latter is monic in \(X\) and the remainder after substitution \(X=Y\) is zero. The product multiplying \(\operatorname{Res}(f,g)\) is an integer. It is the determinant of multiplication by \(C\) on the free integral algebra \(\mathbb Z[X,Y]/(f(X),g(Y))\). The product formula follows on extending scalars to a splitting field, where that algebra is a product indexed by the pairs of roots.

All coefficients of \(F,G\) can be computed in polynomial bit time for the supplied dense inputs. For instance \(F\) is the determinant of \(UM_A+VM_B\), with \(M_A,M_B\) the multiplication matrices in \(\mathbb Z[X]/(f)\) in the power basis. Reduction by the monic relation uses polynomial bit size for the powers up to \(d+t-1\). Evaluate the determinant at \(V=1,\ U=0,\ldots,d\) and interpolate, then homogenize. The determinant entries and interpolation have polynomial bit length. The same construction applies to \(G\).

### When the transfer becomes degenerate

None of \(A(\alpha),B(\alpha),A(\beta),B(\beta)\) can be zero under the degree and independence assumptions. Equation (1) shows that a pencil is degenerate exactly when some two roots satisfy
\[
              \theta=A(\alpha)/B(\alpha)=A(\beta)/B(\beta).
\]
Equivalently, the two evaluated ratios in their respective fields have the same minimal polynomial. Any equality of minimal polynomials can be realized by embeddings sending both ratios to the same chosen conjugate. The common value is nonrational, since a rational equality would make the nonzero polynomial \(A-\theta B\) vanish at a root of degree greater than \(t\). If \(h=[\mathbb Q(\theta):\mathbb Q]\), then
\[
              h\mid\gcd(d,e),\qquad t\ge(d+e)/h.                   \tag{2}
\]
Indeed over \(\mathbb Q(\theta)\) the minimal polynomials of \(\alpha,\beta\) have degrees \(d/h,e/h\), divide the same \(A-\theta B\), and are coprime since they divide the original coprime \(f,g\). In particular \(\gcd(d,e)\le2\) suffices for every such pencil to be nondegenerate.

In the degenerate case, with \(H(U,V)=\operatorname{Norm}_{\mathbb Q(\theta)/\mathbb Q}(\theta U+V)\), the forms have the exact shape
\[
    F=\operatorname{Norm}_{\mathbb Q(\alpha)/\mathbb Q}(B(\alpha))H^{d/h},
    \qquad
    G=\operatorname{Norm}_{\mathbb Q(\beta)/\mathbb Q}(B(\beta))H^{e/h}.
\]
This follows by transitivity of the field norm. The two forms in such a pencil measure powers of the same lower-field norm, with their indicated constant factors.

## The complete exceptional list for quadratic atoms

For \(t=2\), write \(A=\sum a_i X^i\), \(B=\sum b_i X^i\). Then the divided difference in (1) is \(p_2XY+p_1(X+Y)+p_0\), with
\[
   p_2=a_2b_1-a_1b_2,\qquad p_1=a_2b_0-a_0b_2,\qquad
   p_0=a_1b_0-a_0b_1 .
\]
This is a nonzero triple defined up to rational scale by the plane spanned by \(A,B\). If \(p_2p_0-p_1^2=0\), the divided difference is either a nonzero constant or \((p_2X+p_1)(p_2Y+p_1)/p_2\). Neither vanishes on a pair of roots of degrees at least three. Otherwise its zero at \((\alpha,\beta)\) is precisely
\[
                \beta=M(\alpha),\qquad M(x)=\frac{-p_1x-p_0}{p_2x+p_1}.
\]
The denominator is nonzero at \(\alpha\), and the trace-zero matrix representing \(M\) squares to the nonzero scalar \((p_1^2-p_2p_0)I\). Thus \(M\) is an involution, \(\mathbb Q(\alpha)=\mathbb Q(\beta)\), and \(d=e\). In (2) the two degrees over \(\mathbb Q(\theta)\) must each be one, so the two binary norms are proportional.

Fix one root \(\alpha\) of \(f\). If an involution works on any other root, a conjugation of the roots carries it to a root of \(g\) paired with this fixed \(\alpha\), since the coefficients of \(M\) are rational. For a given \(\beta\), the exact relation on the triple is \(p_2\alpha\beta+p_1(\alpha+\beta)+p_0=0\). The three elements \(\alpha\beta,\alpha+\beta,1\) have rational rank at least two. Rank one would make both product and sum rational, forcing \(\alpha\) to have degree at most two. Hence there is at most one rational projective triple per \(\beta\), and at most \(e\) degenerate planes in the entire three-dimensional coefficient space.

The list is obtainable in deterministic polynomial bit time. If \(d\ne e\) it is empty. Otherwise factor the polynomial \(g\) over the explicitly represented number field \(\mathbb Q[X]/(f)\) and retain its linear roots \(\beta\). Every exceptional plane has such a root, by the involution. For each linear root solve the displayed three-column rational linear system in the power basis. Each nonzero solution space is a line, giving the unique plane \(p_0c_2-p_1c_1+p_2c_0=0\) on the coefficient vector \((c_0,c_1,c_2)\). The singular case has already been excluded. Conversely every such line found in this search gives an exceptional plane, as follows from the divided difference and the nonzero determinant. Polynomial factorization over the given characteristic-zero number field has the required polynomial bit complexity. [A. K. Lenstra, Theorem 4.5](https://ir.cwi.nl/pub/2541/2541D.pdf)

## Consequences for supplied pencils and boxes

If \(N\mid\operatorname{Res}(f,g)\), then every nondegenerate pencil retains this divisibility by (1). This includes the case of a common root modulo \(N\). For a rational plane, supply a saturated integral basis of its coefficient lattice to ensure that every ambient-primitive polynomial in the plane has primitive basis coordinates. Such a basis can be computed by integer normal forms. The [global binary-form theorem](projective-resultant-count-and-complete-listing-2026-12-05.md) therefore counts and lists all simultaneous small norms in that plane. If the two absolute norm bounds \(A_0,B_0>0\) satisfy
\[
                  \binom{d+e}{e}A_0^e B_0^d<N,
\]
each nondegenerate plane has at most \(d+e-1\) qualifying primitive projective atoms, with a complete polynomial-bit listing for the supplied basis and rational thresholds written in binary.

For \(t=2\), consider instead all primitive integer triples with \(|c_i|\le H_0\), where \(H_0\) is a nonnegative integer. Fix a nonzero row \((c_1,c_2)\) and vary \(c_0\). These are distinct projective points in the span of \(1\) and \(c_1X+c_2X^2\), so each nondegenerate row contributes at most \(d+e-1\) possibilities. An exceptional plane through \(1\) projects onto a rational line of rows, which has at most \(2H_0\) nonzero integer representatives in this box. Each such row has at most \(2H_0+1\) lifts. Allowing the two constant primitive atoms on the zero row, the total, even with both signs counted, is at most
\[
       2+\big((2H_0+1)^2-1\big)(d+e-1)+2e H_0(2H_0+1).
\]
This estimate accounts for every degenerate plane without applying the binary resultant inequality on it.

## An explicit count without a coefficient cutoff

There is a different bound for the whole space when the two individual field degrees are at least \(2r\), where \(r=t+1\ge2\). To verify the nondegeneracy hypothesis of the norm-form theorem, put \(V_f=\langle1,\alpha,\ldots,\alpha^{r-1}\rangle_{\mathbb Q}\). If a nonzero \(\xi\in V_f\) had \(J\xi\subset V_f\) for a subfield \(J\subseteq\mathbb Q(\alpha)\) of degree \(h\ge2\), choose in \(J\otimes_{\mathbb Q}\mathbb C\) the idempotent equal to one at one complex embedding and zero at all others. Multiplication by that idempotent on \(\xi\) gives a nonzero vector in \(V_f\otimes\mathbb C\). Under the \(d\) embeddings of \(\mathbb Q(\alpha)\) it vanishes at \(d-d/h\ge d/2\ge r\) coordinates, since each embedding of \(J\) has \(d/h\) extensions. But this vector is the evaluation of a nonzero polynomial of degree at most \(r-1\) on distinct roots, which is impossible. The powers are rationally independent, so this proves nondegeneracy in Evertse’s sense. The same proof applies on the other side.

Write \(D=d+e\), \(M_0=\max(1,A_0B_0)\). A polynomial with simultaneous small norms satisfies either
\[
      |\operatorname{Res}(f,P)|\le M_0^{d/D}
      \quad\text{or}\quad
      |\operatorname{Res}(g,P)|\le M_0^{e/D}.
\]
Otherwise the product exceeds \(M_0\). Applying Evertse’s explicit theorem to the two alternatives gives a bound on all integral coefficient vectors, without any primitivity or height cutoff:
\[
  2(16D)^{(r+11)^3/3}
     M_0^{(r+\sum_{j=2}^{r-1}1/j)/D}
     (1+\log M_0)^{r(r-1)/2}.                                  \tag{3}
\]
The exponent on \(M_0\) uses the full sum \(D\), by the chosen exponents \(d/D,e/D\) in the two thresholds. [Evertse, definition (1.4) and Theorem 1](https://publi.math.unideb.hu/paper/592/download/10_5486_PMD_2000_2325.pdf)

For example put \(n=\log N\) and \(Q_N=n^{1/4}(\log n)^{3/4}\). If \(D\) grows between a positive multiple of \(n^{1/4}\) and a fixed power of \(n\), \(r\) is fixed, and \(\log M_0=O(\sqrt{n\log n})\), the logarithm of (3) is \(O(n^{1/4}\sqrt{\log n})=o(Q_N)\). The conclusion also holds for \(r=O(n^\gamma)\), fixed \(0<\gamma<1/12\), with \(D\gg n^{\gamma+1/4}\) and \(D\) bounded by a fixed power of \(n\). Indeed the logarithm is bounded by a constant times
\[
     r^3\log(2D)+r^2\log(2+\log M_0)+(r+\log r)\log M_0/D,
\]
each of whose terms is \(o(Q_N)\) under those conditions. The lower bounds \(d,e\ge2r\) are retained. Equation (3) gives cardinality, while the effective listing proved here covers supplied nondegenerate pencils and the separate list of degenerate quadratic planes. It supplies no enumeration of the full space, lower probability for useful norms, or joint matching and saved-root probability. The all-input \(L_N[1/4]\) goal remains open.
