# Forced three-neighbors and quaternion cross-isometries

Let \(N=pq\), with distinct primes \(p,q\ge5\). The [primitive equal-norm pair source](primitive-equal-norm-quaternion-pair-source.md) acquires a uniform primitive integer quaternion \(\alpha\) of norm \(N\), its saturated lattice \(L=\alpha^\perp\cap\mathbb Z^4\), and the binary cross-isometry tests. This note gives a polynomial-bit modification that forces its inner-product gcd to be exactly \(3\). Primitive normalization does not remove this gcd. However, the resulting pair has **no orientation-preserving integral cross-isometry**; only one orientation-reversing comparison, up to sign, can remain. Its existence and mixed-sign probability are not acquired.

All procedures below are symbolic algorithms; no arithmetic instance or target run is used. Existing published sources remain unchanged.

## 1. Acquiring the exact gcd

Test \(5\) and \(7\) by gcd first; either returns a proper factor if present. Henceforth \(p,q\ge11\). A size-reduced LLL basis of \(L\) has all squared lengths \(O(N)\): in the notation of the linked source, \(A\ge1\), \(B\ge A/2\), \(D=N/(AB)\le2N\), and size reduction bounds the actual basis lengths by the corresponding Gram--Schmidt lengths plus bounded earlier contributions.

The Gram form modulo \(3\) is nonsingular because \(\det L=N\). It has a nonzero isotropic vector: diagonalize over \(\mathbb F_3\); opposite diagonal signs give a two-coordinate isotropic vector, while three equal signs give \((1,1,1)\). Lift its coordinates to \(\{-1,0,1\}\), and fix a coordinate \(k\) equal to \(1\) or \(-1\). Some gradient coordinate outside \(k\) is nonzero modulo \(3\): otherwise isotropy would contradict the nonzero \(k\)-th coordinate and nonsingularity. Alter that other coordinate by \(3t\), \(t\in\{0,1,2\}\), to arrange
\[
                         \|u_0\|^2\equiv3\pmod9.
\]
The fixed coordinate remains \(\pm1\), so \(u_0\) completes to a unimodular basis \((u_0,w_0,z_0)\) by bounded integer operations. All its squared lengths are still \(O(N)\).

For \(t=0,\ldots,8\), test
\[
 u(t)=u_0+9t w_0+9t^2z_0,\qquad A(t)=\|u(t)\|^2.       \tag{1}
\]
Every \((u(t),w_0,z_0)\) is a basis and \(v_3(A(t))=1\). At either input prime the Gram matrix has rank exactly two, since its determinant has valuation one. Thus \(A(t)\), a polynomial of degree at most four, is not identically zero there. Indeed, after the invertible coordinate scaling, the only quadratic form vanishing on \((1,t,t^2)\) is a multiple of \(XZ-Y^2\), which has rank three in odd characteristic unless zero. At most four of the nine distinct residues are excluded by each input prime. Therefore some \(t\) has \(\gcd(A(t),N)=1\). A proper gcd encountered earlier is returned; gcd \(N\) is skipped.

Retain \(u=u(t)\), \(A=\|u\|^2\). The three integers
\(A,\langle u,w_0\rangle,\langle u,z_0\rangle\) have gcd one. A common prime would divide the Gram determinant \(N\), contrary to \((A,N)=1\). Put
\(\delta=\gcd(\langle u,w_0\rangle,\langle u,z_0\rangle)>0\).
The zero case would force \(A=1\), impossible modulo \(9\). Euclidean operations on the complement give a basis \((u,w_1,z_1)\) with pairings \((\delta,0)\). Solve
\[
 Ax+\delta k=3,\qquad w=xu+kw_1+z_1.
\]
Then \((u,w,w_1)\) is a basis, of relative determinant \(-1\), and
\[
              C=\langle u,w\rangle=3,\qquad \gcd(A,C)=3. \tag{2}
\]
No factorization of any auxiliary integer is required.

Write \(b=A/3\), \(v=bw-u\). For \(s=1,\ldots,5\), set
\[
 \beta_+(s)=sb\,u+v,\quad \beta_-(s)=sb\,u-v,\quad
 h(s)=s^2b^2A+\|v\|^2.                                \tag{3}
\]
Their coordinates \((sb-1,b,0)\), \((sb+1,-b,0)\) prove primitivity. They are perpendicular to \(\alpha\), distinct and nonopposite. The quadratic leading coefficient \(b^2A\) is a unit at both input primes, so the five gcd tests acquire \((h,N)=1\) or return a factor, exactly as in the linked source.

Also \(3\nmid h\). Modulo \(3\), \(u\) is isotropic, \(w\in u^\perp\), and \(u,w\) are independent. The restriction to \(u^\perp/\langle u\rangle\) is a nondegenerate one-dimensional form, so \(\|w\|^2\ne0\); (3) gives \(h\equiv b^2\|w\|^2\ne0\).

All written sizes are \(O(\log N)\). For an explicit coarse numerical bound, the first basis has lengths \(O(\sqrt N)\) and pairings \(O(N)\). Euclidean complement coefficients are \(O(N)\); one may take \(|x|=O(\delta)\), \(|k|=O(N)\). Thus \(\|w\|^2=O(N^5)\) and \(h\le C_0N^7\) for an absolute constant \(C_0\). This replaces the original \(204N\) cap; it does not preserve that sharper bound. Acquisition, gcd gates and the ensuing fixed-dimensional tests have polynomial bit cost.

## 2. The exact three-neighbor

Put \(M=Nh\), \(U_\pm=\beta_\pm\bar\alpha\), \(U_u=u\bar\alpha\), and \(K_\pm=U_\pm^\perp\cap\mathbb Z^3\). The linked source proves that \(U_\pm\) are primitive, \(\det K_\pm=M\), and their discriminant groups are cyclic. Its rational map
\[
 T(X)=-X+\frac{2\langle X,U_u\rangle}{NA}U_u,\qquad
                         T(U_+)=U_-                     \tag{4}
\]
has determinant \(+1\) in ambient dimension three and satisfies \(T^2=I\). Give each binary plane the orientation induced by its displayed normal; then \(T:K_+\otimes\mathbb Q\to K_-\otimes\mathbb Q\) preserves orientation.

For \(X\in K_+\), the source's divisibility argument gives \(Nb\mid\langle X,U_u\rangle\). It also applies on \(K_-\). Writing the quotient as \(k_X\), (4) becomes
\[
                         T(X)=-X+(2k_X/3)U_u.            \tag{5}
\]
Therefore \(3T(K_+)\subseteq K_-\) and \(3T^{-1}(K_-)\subseteq K_+\).

The denominator is genuinely three. Reduction modulo \(3\) of multiplication by \(\bar\alpha\) is invertible. Thus \(U_u\) is a nonzero isotropic vector, while \(U_+\) has unit norm and is not proportional to \(U_u\). Reduction of \(K_+\) is the full plane \(U_+^\perp\), so \(X\mapsto\langle X,U_u\rangle\) is a nonzero functional there. Since \(Nb\) is a \(3\)-unit, \(k_X\bmod3\) is surjective. Primitivity of \(U_u\) at \(3\) then makes \(T(X)\) integral exactly when \(k_X\equiv0\pmod3\). The same argument holds on \(K_-\). Consequently
\[
 [T(K_+):T(K_+)\cap K_-]=[K_-:T(K_+)\cap K_-]=3.       \tag{6}
\]
The reference remains locally integral away from \(3\), with the same two negative discriminant signs at \(p,q\) established in the source. Its failure at \(3\) supplies no different signs at those primes.

## 3. Proper comparisons are excluded; improper comparisons remain conditional

The following denominator lemma also applies to the original source. Let \(K\) be a positive binary lattice of determinant \(M\) with cyclic discriminant, and let \(R\) be a proper rational self-isometry with \(dR\) integral, for a positive integer \(d\). Write
\[
 G=\begin{pmatrix}a&c\\c&e\end{pmatrix},\quad \det G=M,
 \qquad J=\begin{pmatrix}-c&-e\\a&c\end{pmatrix}.
\]
Cyclicity implies \(\gcd(a,c,e)=1\). The two-dimensional orthogonality equations give \(R=xI+yJ\), where \(J^2=-MI\) and \(x^2+My^2=1\). Integrality of \(dR\) gives \(day,dey,2dcy\in\mathbb Z\), hence \(2dy\in\mathbb Z\); its trace gives \(2dx\in\mathbb Z\). Therefore
\[
                         (2dx)^2+M(2dy)^2=4d^2.          \tag{7}
\]
If \(M>4d^2\), then \(R=\pm I\). The actual primitive Gram determinant is used; no fundamental-discriminant or maximal-order assumption is made.

For the forced-gcd pair, a proper integral cross-isometry \(\psi\) would give \(R=\psi^{-1}T\) with \(3R\) integral. Since \(M\ge N>36\), (7) forces \(T=\pm\psi\), contradicting (5). Thus every integral comparison here must reverse orientation.

For the ORIGINAL LLL policy of the linked source, retain its notation \(A,C,g=\gcd(A,C),b=A/g,B,t\) without imposing \(g=3\). That source proves \(gT\) integral on both binary lattices, and
\[
 \frac{M}{g^2}
 =\frac{NA^2(t^2A+B)}{g^4}
 \ge\frac{N}{A}
 \ge\frac{N^{2/3}}2>4\qquad(N\ge35).
\]
Thus (7), with \(d=g\), forces every proper integral comparison to equal \(\pm T\). If \(T\) is nonintegral there are no proper comparisons; if integral, they have synchronized signs at the two input primes and give no mixed readout. This sharper conclusion applies to the original \(204N\) cap and does not require the exact-gcd modification.

Return now to the forced-gcd-three pair. If \(\psi\) reverses orientation, \(R=\psi^{-1}T\) is a rational reflection. Let \(v\) be a primitive integer normal in \(K_+\), and \(D=\gcd\{\langle v,X\rangle:X\in K_+\}\). Then
\[
 R(X)=X-\frac{2\langle X,v\rangle}{v^2}v.
\]
Since \(v\) is primitive, \(3R\) is integral exactly when \(v^2\mid6D\). Also \(D\mid v^2\). Nonintegrality of \(R\) excludes \(v^2/D=1,2\), leaving
\[
                             v^2/D\in\{3,6\}.            \tag{8}
\]
The perpendicular primitive eigenvectors span a sublattice of index \(v^2/D\): the surjective map \(X\mapsto\langle X,v\rangle/D\) has that index on the eigenvector span. This is an index-three or index-six rational reflection, not an integral reflection of the original lattice. A candidate must additionally satisfy \(T R(K_+)=K_-\), an exact basis-membership test. Equation (8) alone does not identify the specific neighbor.

There are at most two improper cross-isometries, differing by sign. Their quotient is a proper integral automorphism of \(K_+\), to which (7) applies, giving only \(\pm I\). Thus the acquired finite isometry test returns no comparison or a single improper comparison up to sign. Negating a comparison flips both input-prime signs, so these two maps have the same mixed/nonmixed outcome.

Improper neighbor isometry does not force ordinary lattice ambiguity. The analytic reviewer supplied the explicit abstract family
\[
 G=\begin{pmatrix}2c+1&1\\1&c\end{pmatrix},\qquad
 B=\begin{pmatrix}1&2\\4&-1\end{pmatrix},\qquad
 c\ge6,\quad6\mid c.
\]
Here \(B^2=9I\), \(B^TG=GB\), so \(B/3\) is an improper rational isometry. It gives an exact index-three neighbor isometric to the original lattice. The primitive eigenvectors \((1,1)\), \((1,-2)\) have perpendicular norms \(3(c+1)\), \(3(2c-1)\) and span index three. Yet swapping basis vectors gives Gram \((c,1;1,2c+1)\), whose only shortest vectors are \(\pm e_1\). An improper integral automorphism would require the integer coefficient \(2/c\), impossible. Hence its only integral automorphisms are \(\pm I\). This abstract counterfamily is not asserted to be an output of the quaternion constructor.

The constructor therefore acquires a genuine nonintegral reference branch and excludes every proper comparison. It does not acquire the existence, a useful distribution, or a lower success bound for the remaining improper comparison. The classical all-input quarter-exponent factoring target remains open. ROOT supplied the denominator-three exclusion; the beta support reviewer derived the exact-gcd constructor, checked independently by the convex reviewer; the analytic reviewer checked orientation and supplied the nonambiguous counterfamily.
