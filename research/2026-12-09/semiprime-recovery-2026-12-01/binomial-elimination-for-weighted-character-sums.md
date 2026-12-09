# Binomial elimination for weighted character sums

An exact weighted character sum with binomial constraints admits two elimination steps. A binomial gate whose output is a new variable can be substituted on the whole affine space, including zeros. Remaining binomial constraints on a legal support give a single torus coset, whose characters can be summed without extracting roots. The cost depends on the legal supports and the monomial image of the residual phase on each coset. Those parameters are still unbounded at the \(L_N[1/4,O(1)]\) target for ordinary multiplication.

## Affine substitution and legal supports

Work over \(K=\mathbb F_{2^h}\), put \(q=2^h\) and \(m=q-1\), and write \(\psi(t)=(-1)^{\operatorname{Tr}(t)}\). The inputs are binomial equations, a sparse polynomial \(P\) over \(K\), and a written sparse weight

\[
W(x)=\sum_{\ell=1}^w c_\ell\,\widehat x^{e_\ell}.
\]

Here \(\widehat x\) is the coordinatewise Teichmüller lift, including \(\widehat 0=0\). The \(c_\ell\) are supplied in the unramified coefficient ring modulo \(2^\nu\). All affine exponents are nonnegative and written in binary. The goal is \(\sum_x W(x)\psi(P(x))\bmod 2^\nu\) over the solutions of the binomial equations.

Suppose some equations introduce new coordinates \(Y_j\) in an acyclic order, each as a known scalar times a single monomial in the free variables and earlier \(Y_i\). Every input to this subsystem has exactly one extension, including those that give zero values. Compute each \(Y_j\) as a scalar monomial in the free variables or as identically zero, then substitute in all other equations, \(P\), and \(W\). Teichmüller lifts commute with multiplication, including multiplication by zero, so the same substitution works in \(W\) with lifted scalars. This preserves the weighted sum and does not increase the number of written monomials. If the largest gate degree is \(D\ge1\) and there are \(g\) such gates, the degree of each resulting gate monomial is at most \(D^g\). The new exponent bit lengths are polynomial in the original bit lengths and \(g\log(D+1)\). All coefficient powers are evaluated by binary powering at the stated precision. An identically zero gate output eliminates every term containing it to positive degree.

For the remaining variables, let \(J\) denote the coordinates that are nonzero. The equation \(aX^\alpha=bX^\beta\), with both coefficients nonzero, can hold on \(J\) only if either both monomial supports are contained in \(J\) or neither is. Encode this condition by Horn implications from each full support to each coordinate in the other support. A monomial with nonzero coefficient equated to zero forbids its entire support from being contained in \(J\). An empty support is present on all faces, so the same rules handle constants. Drop identically zero equations.

Call a support legal if it passes these implications and forbidden-support tests. Legal supports can be listed with polynomial delay in the written size of the support rules. In a binary prefix tree on the coordinates, repeatedly close the forced nonzero coordinates under the implications. Reject a prefix if the closure meets any forced zero or contains a forbidden support. Otherwise the closure itself is one completion of that prefix. The closure is computable by repeated scans, each productive scan adding a coordinate, and each surviving prefix at a given depth has a distinct possible completion. The traversal therefore uses \(O(b(L+1))\) nodes for \(b\) free coordinates and \(L\) legal supports, up to polynomial work per node. This counts supports allowed by zero patterns alone. Inconsistent torus constants or exponent equations are tested separately on each face.

## Weighted character sums on a torus coset

On a legal support \(J\), both-inactive binomial equations are automatic. Both-active equations become \(x^B=t\) on \((K^\times)^{|J|}\), with one row \(\alpha-\beta\) of \(B\) and one target \(b/a\) for each equation. Restrict \(P\) and \(W\) by discarding terms that meet a zero coordinate. Write \(P=a_0+\sum_{j=1}^{s}a_j X^{v_j}\) on the face, with exponent matrix \(A\) having rows \(v_j\) for its nonconstant terms. The following calculation applies even with negative exponents in phase or weight on a torus, provided those exponents are supplied in binary.

Let \(UBV=D\) be an integer Smith form, with nonzero diagonal entries \(d_i\) for \(1\le i\le\rho\). Integer matrices act multiplicatively on torus coordinates with their rows as exponent vectors. Put \(t'=t^U\), where this notation means that the rows of \(U\) transform the target entries. The variable change \(x=y^V\) gives \(y_i^{d_i}=t'_i\) for \(i\le\rho\) and the tests \(t'_i=1\) on all zero rows. Set \(g_i=\gcd(d_i,m)\) for \(i\le\rho\), and \(g_i=m\) on all remaining variable coordinates. The power-image test on a nonzero row is

\[
(t'_i)^{m/g_i}=1.
\]

These tests require no roots or discrete logarithms. If they pass, the solutions form a coset of the torus kernel \(H=\ker B\), with \(|H|=\prod_i g_i\). This also covers a zero-dimensional torus, an empty system, and \(m=1\).

Let \(\chi_e(x)=\widehat x^e\) for an integer exponent vector \(e\) on the face. Its sum over \(x^B=t\) is zero unless it is trivial on \(H\). By the same Smith form, triviality on \(H\) is equivalent to \(e=B^{\mathsf T}z\bmod m\) for some vector \(z\). In that case every point has character \(\widehat t^{\,z}\), so the sum is \(|H|\widehat t^{\,z}\). A congruence solution \(z\) is computable from the Smith transformations. Its choice does not matter on a nonempty coset.

For a surviving weight monomial \(c\widehat x^e\), expand the residual phase by the toric Gauss coefficients

\[
G(u)=\sum_{y\in K^\times}\widehat y^{-u}\psi(y).
\]

Character orthogonality gives the contribution of that weight monomial on the whole face as

\[
c\,\psi(a_0)|H|m^{-s}
\sum_{\substack{u\in(\mathbb Z/m\mathbb Z)^s\\
                 A^{\mathsf T}u+e\in\operatorname{im}B^{\mathsf T}}}
 \widehat t^{\,z(u)}\prod_{j=1}^s\widehat a_j^{\,u_j}G(u_j),
\qquad B^{\mathsf T}z(u)=A^{\mathsf T}u+e\bmod m.
\tag{1}
\]

All precision denominators in this formula are powers of \(m\), which is odd. The toric expansion follows by expanding each \(\psi(a_j X^{v_j})=m^{-1}\sum_{u_j}\widehat a_j^{u_j}G(u_j)\widehat X^{u_jv_j}\), then applying the coset character sum. In particular (1) does not enumerate the annihilator of the binomial constraints as phase terms.

Here is a complete enumeration of the indices that do enter (1). Put \(L_0=\operatorname{diag}(m/g_i)\) on the variable coordinates of the face, and \(A'=AV L_0\). In any multiplicative generator coordinates, \(V L_0\) parametrizes \(H\), possibly with repeats if the parameter space is taken modulo \(m\) in each coordinate. The image of \(A'\) is exactly the monomial image of \(A\) on \(H\). The viable indices solve

\[
(A')^{\mathsf T}u=-L_0V^{\mathsf T}e\bmod m.
\tag{2}
\]

Compute one Smith form for this matrix per face. A diagonal modular equation \(d z=f\bmod m\) is solvable precisely when \(\gcd(d,m)\mid f\). A particular solution is obtained after division by that gcd using an inverse modulo the reduced modulus, or the unique zero residue if the reduced modulus is one. Its homogeneous choices are spaced by \(m/\gcd(d,m)\). Zero rows impose equality of the transformed right side to zero modulo \(m\). Thus the viable \(u\) consist of one explicitly enumerable coset or none. A nonempty coset has size \(\delta_{\rm eff}=[(K^\times)^s:A(H)]\). This is also the number of kernel elements in the homogeneous form of (2).

Smith forms with transformations, arithmetic on the exponent vectors, arithmetic tests, and a solution \(z(u)\) all have polynomial bit cost. [Kannan and Bachem, *Polynomial Algorithms for Computing the Smith and Hermite Normal Forms of an Integer Matrix*](https://doi.org/10.1137/0208040). Each Gauss factor and coefficient power have polynomial bit cost in \(h,\nu\) and the written exponent sizes by the [binary Gauss factor evaluator](finite-index-toric-gauss-sums-at-binary-precision.md). The entire affine computation after graph substitution therefore costs

\[
\left(1+L+w\sum_{\substack{J\ {\rm legal}\\{\rm coset\ nonempty}}}
               \delta_{{\rm eff},J}\right)
\operatorname{poly}\!\left(h,\nu,\text{written size after substitution}\right).
\tag{3}
\]

Here the legal support traversal and all failed torus-system tests are charged by the \(L\) term times the polynomial factor. The polynomial also charges deterministic coordinate arithmetic and expected field construction if a field presentation is needed. The \(w\) term pays each written weight monomial. For a pure binomial torus system with \(P=0\), the residual index is one, so (1) gives the weighted count in polynomial bit work even when the original binomial kernel or its annihilator is large.

## Direct evaluation on a small solution coset

On a nonempty face, a second algorithm lists the actual coset points at a bit cost polynomial in \(|H|\) and the written input. For each nonzero Smith entry \(d_i\), put \(d'_i=d_i/g_i\) and \(m'_i=m/g_i\). On the feasible face, write the equation \(y_i^{d_i}=t'_i\) as

\[
y_i^{g_i}=(t'_i)^{(d'_i)^{-1}\bmod m'_i}.
\]

Indeed \(y_i^{g_i}\) lies in the subgroup of order \(m'_i\), where taking the \(d'_i\)-th power is invertible. If \(m'_i=1\), use right side one. The polynomial in \(y_i\) has degree \(g_i\), splits over \(K\), and has distinct roots because \(g_i\) is odd. List its roots by repeatedly splitting it with the \(h\) binary linear functions \(Y\mapsto\operatorname{Tr}(bY)\) for a binary basis of constants \(b\). Compute each trace polynomial modulo the current factor by repeated squaring and split by a polynomial gcd. Distinct field elements are separated by these trace tests. This takes polynomial bit work in \(h,g_i\) and needs no generic root-finding oracle. On a free coordinate list the \(m=g_i\) nonzero field elements.

The Cartesian product contains exactly \(|H|\) tuples. Apply the Smith change of variables to each tuple and evaluate the written phase and weight with the requested precision. The total bit work per face is bounded by an absolute polynomial in \(|H|,h,\nu\) and the written size, including the root lists. One may choose this algorithm or (1) independently on each face. In particular, \(|H|=1\) gives polynomial-time direct evaluation on that face regardless of \(\delta_{\rm eff}\). With binary constraints on every free coordinate, each nonempty legal face is a singleton, since the only allowed nonzero bit is one. In that case the affine cost is the support traversal and direct evaluation.

## Integer multiplication circuits and torsion fixed points

In the ordinary binary schoolbook circuit, all linear gates can first be eliminated without expanding arbitrary arithmetic circuits. Keep the initial inputs and every AND output as formal independent variables, and compute each XOR, NOT, and scalar or constant wire as an affine linear form in those variables, following gate order. For each AND output \(w\), the remaining equation is \(w+\ell_1\ell_2=0\) with two such affine forms. If there are \(v\) formal variables, its explicit polynomial has \(O(v^2)\) monomials, and output pins are affine linear. Each assignment to the formal coordinates has one linear-wire extension. The remaining AND and output equations are exactly what makes this extension an accepted computation.

For raw partial-product outputs \(p_{ij}\), the equations are still \(p_{ij}=x_i y_j\). Substitute all these monomial graph wires as above. The remaining equations have degree at most four and polynomial written size because each original formal variable is replaced by a monomial of degree at most two. The substitution permits zeros and preserves the unique extension. Working over any binary field, the input-bit conditions \(X_i^2=X_i\) are binomial and force exactly the ordinary bits. For the multiplication predicate \(xy=N\), without an auxiliary comparison input, the sparse weight \(\sum_i 2^i x_i\) gives \(\sigma(N)\). The surviving non-binomial equations can be selected by additive multipliers, with guard digits for any resulting normalization, or handled by another exact contraction. The polynomial-size Boolean-coordinate descriptions do not by themselves price expansion of trace forms under a later field packing. Nor do they bound (3) for the residual arithmetic.

For a particular monomial map \(x_i\mapsto c_i\prod_j x_j^{M_{ij}}\) on a torus, its fixed-point equations use exponent matrix \(M-I\) and targets \(c_i^{-1}\). On geometric \(N\)-torsion with characteristic prime to \(N\), unweighted fixed-point counts are computed by the same Smith test with modulus \(N\) on the cyclic exponents. To use (1) for additive weights on such points requires a field containing them. If \(N\mid q-1\), one may append \(x_i^N=1\) and use the finite-field version above, paying the field degree and the residual index. An orbit average for a torsion action needs the group elements or a separate aggregate over their fixed loci. Invariance of a function on that quotient does not impose the fixed-point equations on its arguments.

The exact eliminations in (1)–(3) leave a smaller weighted contraction and charge all its enumerated states. A construction with uniformly target-sized legal-support and residual-coset costs for the ordinary multiplication count remains unresolved.
