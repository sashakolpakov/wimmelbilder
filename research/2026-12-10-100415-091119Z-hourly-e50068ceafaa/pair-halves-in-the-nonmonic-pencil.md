# Pair halves in the nonmonic pencil and fixed quadratic norms

Fix two distinct written slopes in the [nonmonic field family](nonmonic-fields-with-complete-all-height-unit-sign-images.md). Across an entire parameter window of polynomial written bit length, only a subpower number of inputs admit a square root of the product of their two relative units. The square root is allowed anywhere in the field, hence in the maximal order. This is a census of a necessary special case, not an existence theorem for useful signs or a lower bound for factoring.

The conic attached to two slopes has a rational parameter, but its minimal polynomial need not be monic. The proof controls its primitive content and reciprocal factor explicitly. Fixed quadratic norms then replace a search through the heights of the coefficients. This is distinct from the pair-mask norm receiver: the conclusion counts inputs while allowing every parameter in the stated window. The singleton counterpart is [Singleton halves in the nonmonic pencil](singleton-halves-in-the-nonmonic-pencil.md). ROOT proposed the pair conic and fixed anchors; the paired review supplied the primitive-content and quadratic-algebra checks.

## 1. Statement and the exact pair condition

Let \(h\ge7\) be odd, \(m=h-1\), \(b_i=2i-1\), and
\[
 P(v)=\prod_{i=1}^{m}(1-b_i^2v),\qquad
 R_c(v)=v^h+(N+cv)P(v),\qquad
 a(c)=1+c\prod_i b_i^2.                                      \tag{1}
\]
For positive integers \(N,c\) with \(R_c\) irreducible, put
\[
 F=\mathbb Q(v),\quad R_c(v)=0,\qquad
 K=F(w),\quad w^2=v,\qquad
 V_i=\frac{1+b_iw}{1-b_iw}.
\]
The norm of \(v\) in the odd-degree field \(F\) is \(-N/a(c)<0\), so \([K:\mathbb Q]=2h\). Choose distinct indices \(i,j\), and write
\[
 r=b_i,\quad s=b_j,\quad e=rs,\quad f=r^2+s^2,\quad
 \delta=r^2-s^2\ne0,\qquad D(v)=(1-r^2v)(1-s^2v).              \tag{2}
\]
The conditions
\[
                       \sqrt{V_iV_j}\in K
              \quad\Longleftrightarrow\quad \sqrt{D(v)}\in F  \tag{3}
\]
are equivalent. For necessity, a field square root \(\gamma\) has relative norm \(\pm1\). There is a negative real root of \(R_c\), and at its complex place the involution is complex conjugation. The relative norm must therefore be \(+1\). If \(Y=(1+rw)(1+sw)\), then \(Y/\gamma\) is invariant and its square is \(D(v)\). Conversely \(y^2=D(v)\) in \(F\) gives \(\gamma=Y/y\) with \(\gamma^2=V_iV_j\) and relative norm one. The units \(V_i\) are algebraic integers, so such a square root and its inverse are integral; equation-order membership is not assumed.

For integer bounds \(X,C\ge1\), the number of pairs
\[
 1\le N\le X,\quad 1\le c\le C,\quad R_c\text{ irreducible},
                         \quad \sqrt{V_iV_j}\in K              \tag{4}
\]
is at most
\[
 \exp\!\left(O\!\left(h\log^2(2h)
           +h\log\bigl(h+\log(2X)+\log(2C)\bigr)\right)\right). \tag{5}
\]
The constants are absolute and uniform in the chosen pair. A complete inventory with the same form of work bound is described below. The \(h\log^2 h\) term is retained: this note does **not** claim the native-quarter Cartesian inventory bound of the singleton result.

## 2. A primitive factor, not a monic assumption

Given \(y^2=D(v)\), define
\[
 Z=2e^2v-f+2ey,\qquad Z^\dagger=2e^2v-f-2ey.
\]
Direct multiplication gives
\[
 ZZ^\dagger=\delta^2,\qquad
 v=\frac{Z^2+2fZ+\delta^2}{4e^2Z}.
                                                                  \tag{6}
\]
In particular \(Z\ne0\) and \(\mathbb Q(Z)=F\). Let \(S\in\mathbb Z[Z]\) be its primitive minimal polynomial, with positive leading coefficient, of degree \(h\). No monicity is asserted.

Put
\[
 A(Z)=Z^2+2fZ+\delta^2,\quad B(Z)=4e^2Z,\quad
 \Phi(Z)=B(Z)^hR_c(A(Z)/B(Z)).
\]
The last expression is the integer polynomial
\[
 \Phi=A^h+(NB+cA)\prod_{\ell=1}^{m}(B-b_\ell^2A).             \tag{7}
\]
Its degree is \(2h\), its leading coefficient is \(a(c)>0\), and its constant coefficient is \(a(c)\delta^{2h}\). The two points above each root of \(R_c\) are distinct: the branch points of (6) are \(Z=\pm\delta\), which map to \(s^{-2},r^{-2}\), whereas \(R_c(b_\ell^{-2})=b_\ell^{-2h}\ne0\). Thus \(\Phi\) is squarefree. Its two irreducible factors are \(S\) and its reciprocal mate
\[
                  S^\dagger(Z)=Z^h S(\delta^2/Z).
\]
Both have degree \(h\). They cannot be associates: otherwise the map \(Z\mapsto\delta^2/Z\) would induce an automorphism of \(F=\mathbb Q(v)\) fixing \(v\), and hence would fix \(Z\), contradicting \(y\ne0\). Consequently
\[
                         \Phi=\lambda S S^\dagger             \tag{8}
\]
for a nonzero rational \(\lambda\).

Let \(q\) be the positive content of \(\Phi\), and \(g\) the positive content of \(S^\dagger\). The masked evaluations are fixed:
\[
 \Phi(\delta)=(4r^2\delta)^h,\qquad
 \Phi(-\delta)=(-4s^2\delta)^h.                                \tag{9}
\]
Thus
\[
 q\mid [4|\delta|\gcd(r,s)^2]^h,\qquad g\mid |\delta|^{2h}.     \tag{10}
\]
For the second divisibility, at any prime choose a coefficient of the primitive \(S\) that is a unit; its reciprocal coefficient has valuation at most \(2h\,v_p(\delta)\). Gauss's lemma applied to (8) gives \(\lambda=\pm q/g\). Evaluating (8) at \(\delta\) further gives
\[
                    \lambda S(\delta)^2=(4r^2)^h,
\]
so \(\lambda>0\). In particular \(\lambda=q/g\) lies in an explicit finite menu independent of \(N,c\).

The two bases in (10) are bounded by a fixed power of \(h\). Factoring these small written integers by trial division and enumerating their divisors costs \(\exp(O(\log^2(2h)))\). The same expression bounds the menu size: an integer of size \(h^{O(1)}\) has \(O(\log h)\) prime divisors, and its \(O(h)\)-th power has prime exponents \(O(h\log h)\). This is the step that prevents a hidden leading-coefficient or content inventory depending numerically on \(N\) or \(c\).

## 3. Fixed quadratic norms at unmasked slopes

For an index \(\ell\notin\{i,j\}\), put \(n_\ell=b_\ell^2\). The two points above \(v=n_\ell^{-1}\) satisfy
\[
 Z^2+(2f-4e^2/n_\ell)Z+\delta^2=0.
\]
With \(\beta_\ell=n_\ell Z\), this becomes the monic integer polynomial
\[
 T_\ell(\beta)=\beta^2+(2fn_\ell-4e^2)\beta
                                      +\delta^2n_\ell^2.        \tag{11}
\]
Its discriminant is
\[
                  16r^2s^2(n_\ell-r^2)(n_\ell-s^2)\ne0.
\]
Use the quadratic étale algebra \(E_\ell=\mathbb Q[\beta]/T_\ell\), including the split case. The element
\[
                  \alpha_\ell=n_\ell^h S(\beta_\ell/n_\ell)
                                  \in\mathbb Z[\beta_\ell]     \tag{12}
\]
is integral, because every coefficient \(s_j n_\ell^{h-j}\) in its expansion is an integer. At this site, (7)--(8) and \(R_c(n_\ell^{-1})=n_\ell^{-h}\) give the exact norm
\[
             \operatorname N_{E_\ell/\mathbb Q}(\alpha_\ell)
                       =\frac{(4e^2n_\ell)^h}{\lambda}
                       =:M_\ell.                              \tag{13}
\]
Every occurring \(M_\ell\) is a positive integer. For each named \(\lambda\), a nonintegral value in (13) simply rules that choice out. Equations (10)--(13) show
\[
 1\le M_\ell\le(4r^2s^2n_\ell\delta^2)^h=h^{O(h)}.             \tag{14}
\]
Every prime divisor belongs to the support of \(2rs\delta b_\ell\), an integer of size \(h^{O(1)}\), and each exponent is \(O(h\log h)\). Therefore
\[
                       \tau(M_\ell)\le
                                \exp(O(\log^2(2h))).          \tag{15}
\]
No factorization of \(N\), \(c\), or \(a(c)\) is used.

Here is a uniform count that covers all three anchor types. In a quadratic field, the number of integral ideals of norm \(M>0\) is at most \(\tau(M)\): split primes allow at most \(e+1\) exponent distributions, while inert and ramified primes allow no more. For a real quadratic field, generators of the same ideal with the same norm differ by norm-one units. After separating signs, two distinct generators have a ratio whose absolute value is greater than two: its integral trace is at least three. If both conjugates are bounded by \(T\ge1\), this permits \(O(1+\log(2T))\) generators per ideal. In an imaginary quadratic field the unit group has at most six elements. If (11) splits, both roots \(\beta\) are integers; (12) gives a pair of integers of product \(M\), with at most \(2\tau(M)\) possibilities. In every case the number of possible \(\alpha_\ell\) is at most
\[
       O\!\left(\tau(M_\ell)(1+\log(2T))\right).                \tag{16}
\]
The field-ideal argument is used only to bound cardinality; no class-group or fundamental-unit supplier is assumed.

## 4. Height, interpolation, and the input count

For completeness, all height bounds can be taken uniformly over \(N\le X,c\le C\). Let \(J_h=(32h)^8\). The coefficient one-norms of \(A,B\), and of every \(B-b_\ell^2A\), are at most \(J_h\). Hence
\[
             \|\Phi\|_1\le (X+C+2)J_h^h=:H_\Phi.
\]
Every root of \(\Phi\) has modulus at most \(1+H_\Phi\), since its leading coefficient is a nonzero integer. The positive leading coefficient of the primitive factor \(S\) divides that of \(\Phi/q\), and is at most \(H_\Phi\). Elementary symmetric-function bounds therefore give
\[
                  \|S\|_\infty\le[2(1+H_\Phi)]^{h+1}=:H_S.
\]
The roots \(Z=\beta_\ell/n_\ell\) of the anchor quadratics have modulus at most \(J_h\), and \(n_\ell\le4h^2\). Thus both evaluations of (12) have modulus at most
\[
           T=(h+1)H_S(4h^2J_h)^h,\qquad
 \log(2T)=O\!\left(h[\log(2X)+\log(2C)+h\log(2h)]\right).       \tag{17}
\]
Only this logarithm enters (16).

There are \(h-3\) unmasked slopes. Choose any \(r_0=(h+1)/2\) of them, possible for \(h\ge7\). Their \(h+1\) anchor points are distinct: points for different slopes map under (6) to different values of \(v\), and each individual quadratic is separable. A tuple of \(\alpha_\ell\)'s specifies the two conjugate values of \(S\) at each anchor and therefore determines \(S\), of degree at most \(h\), uniquely. For each \(\lambda\) use (15)--(17) and take the Cartesian product over these \(r_0\) sites. Then sum over the menu (10). This proves the bound in (5) for the number of possible \(S\)'s.

Finally a valid \(S\) determines \(\lambda\) from (9), and then determines \(\Phi\) by (8). The substitution \(R\mapsto B^hR(A/B)\) is injective, because \(A/B\) is nonconstant. Since the two terms \(P(v)\) and \(vP(v)\) are linearly independent, (1) determines \(N,c\) uniquely. Counting these polynomials consequently counts all the pairs (4), including all input-dependent choices of the parameter.

## 5. An exact inventory and its actual invoice

The count has a constructive version without adjoining a compositum of the anchor fields. For each menu entry \(\lambda\), compute the integers (13), rejecting a noninteger. Apply the [bounded integral norm listing theorem](listing-integral-norm-residues-on-clean-field-planes.md#a-listing-theorem-for-squarefree-monic-quotients) to each squarefree monic quadratic \(T_\ell\). It applies to real, imaginary, and split quotients alike. A sufficient coefficient cap in the basis \(1,\beta\) is \(2T(1+4h^2J_h)\), rounded upward: the two roots have difference of modulus at least one, and solving the two evaluation equations gives \(|B_\ell|\le2T\), \(|A_\ell|\le T+2T\max|\beta|\). Retain signed norm exactly \(M_\ell\) and both bounds (17). The work of all these preliminary lists is
\[
             \exp(O(h\log(2h)))\operatorname{poly}
                          (h,\log(2X),\log(2C)),               \tag{18}
\]
by (14) and the dimension-two listing theorem. The retained outputs satisfy the sharper bound (16).

For each tuple, write its entries as \(A_\ell+B_\ell\beta_\ell\). Reconstruct \(S\) by the rational congruences
\[
 n_\ell^h S(Z)\equiv A_\ell+B_\ell n_\ell Z
       \pmod{Z^2+(2f-4e^2/n_\ell)Z+\delta^2}.                  \tag{19}
\]
The selected quadratic moduli are pairwise coprime, and their total degree is \(h+1\). Rational polynomial CRT determines the unique candidate of degree at most \(h\), using polynomial bit work. Check that it is primitive integral of degree \(h\) with positive leading coefficient. Form \(\lambda S S^\dagger\); solve for \(N,c\) in the two independent coefficient columns of (7), and verify the entire identity, integrality, bounds, and irreducibility of \(R_c\).

These tests are sufficient as well. A root \(Z\) of a retained degree-\(h\) factor yields \(v=A(Z)/B(Z)\), a root of the irreducible degree-\(h\) polynomial \(R_c\). Here \(Z\ne0\) since the constant coefficient of \(\Phi\) is nonzero. Thus \(S\) is irreducible and \(\mathbb Q(Z)=F\). The element
\[
                       y=\frac{Z-2e^2v+f}{2e}
\]
has square \(D(v)\) by (6), giving the pair half through (3). Sorting removes duplicate \((N,c)\). The complete work bound is (5) times a polynomial in the written input lengths. It returns pair halves, not a promise that their unit signs are mixed.

For \(L=\log(2X)\), polynomial written-bit \(C\), and native \(h=O((L/\log L)^{1/4})\), (5) is \(X^{o(1)}\). The same remains true after summing over every pair and every allowed smaller odd degree. Hence only a subpower number of inputs in a dyadic interval, and an \(X^{-1+o(1)}\) fraction of balanced semiprimes there, can have any pair half in this whole window. The prime number theorem gives \(\gg X/\log^2 X\) distinct products of two distinct primes in \([\sqrt{X/2},\sqrt X]\), all lying in \([X/2,X]\) and balanced.

The displayed inventory has an \(h\log^2 h\) term, so no native-quarter runtime is inferred. At logarithmic degree \(h=O(\log L)\), it lies comfortably within \(\exp(O((L(\log L)^3)^{1/4}))\). Neither count nor inventory proves useful incidence in the remaining masks. For masks of size greater than two the square-root curve need not be a rational conic; the present primitive reciprocal factor argument is not an unproved extension to those cases.
