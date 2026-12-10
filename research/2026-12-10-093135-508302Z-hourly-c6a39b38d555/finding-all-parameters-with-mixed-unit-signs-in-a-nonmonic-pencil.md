# Finding all parameters with mixed unit signs in a nonmonic pencil

Fix odd \(h\ge7\) and an odd input \(N>(16h)^{1600h}\). One can list **every** positive integer parameter \(c\le C\) for which the nonmonic field below is irreducible and its specified order has a relative unit with mixed signs modulo \(N\). Here \(C\) is written in binary. Each returned parameter includes a verified proper factor of \(N\). At native degree and \(\log(2C)\le(\log(2N))^{O(1)}\), the expected work for the entire window is \(L_N[1/4,O(1)]\). An empty list certifies that the unit-sign readout in this family gives no factor anywhere in that window. A subsequent [integral trace bound](an-input-obstruction-to-mixed-signs-across-the-entire-nonmonic-pencil.md) proves that every such list is empty for the specified order.

The construction uses the other research thread's [nonmonic family and complete single-parameter sign image](nonmonic-fields-with-complete-all-height-unit-sign-images.md). That source supplies the monodromy, signature, units and cost for a held field. Here a first square root in the unit group supplies a necessary condition for a factor. Its trace lies on a curve of large degree, which permits a search over the full parameter interval. The integral radicand and the argument using the residue of a potential negative square were developed in the joint review.

One may also choose odd \(h=O(\log(\log(2N)+\log(2C)))\) with \(2^{h-1}\ge\log(2C)\). For \(\log(2C)\) of polynomial size in \(\log(2N)\) and all sufficiently large \(N\), the complete list in this choice of degree takes expected polynomial time. This degree choice uses the explicit square-root computation in the last section.

## From a mixed sign to a square in the fixed field

Use odd \(h\ge7\), \(m=h-1\), \(b_i=2i-1\), and
\[
 P(v)=\prod_{i=1}^{m}(1-b_i^2v),\quad
 R_c(v)=v^h+(N+cv)P(v),\quad a(c)=1+c\prod_i b_i^2 .
\]
Impose the explicit large-input guard \(N>(16h)^{1600h}\) of the single-parameter theorem. For \(c>0\) with \(R_c\) irreducible, put \(F=\mathbb Q(v)\), \(R_c(v)=0\), \(K=F(w)\), \(w^2=v\), and \(\mathcal O=\mathbb Z[U]\) with \(U=(1+w)/(1-w)\). The involution \(\iota\) sends \(w\) to \(-w\). Write \(G=\{\gamma\in\mathcal O:\gamma\gamma^\iota=1\}\). The source proves that \(K\) has a real place and that the units
\[
 V_i=\frac{1+b_i w}{1-b_i w}
\]
are multiplicatively independent of full rank in \(G\). In particular \(H=\langle -1,V_1,\ldots,V_m\rangle\) has finite index. The public evaluation \(\phi(U)=1\bmod N\) sends every \(V_i\) to one, and \(\phi(\gamma)^2=1\) for every \(\gamma\in G\). Mixed signs at the odd prime powers of \(N\) give the proper divisor \(\gcd(\phi(\gamma)-1,N)\).

If the image contains a mixed sign then \(G/H\) has even order, since its image modulo the common signs has exponent two. A quotient element of order two gives \(\gamma\notin H\) with
\[
 \gamma^2=\epsilon W_I,\qquad W_I=\prod_{i\in I}V_i,\qquad \epsilon\in\{\pm1\},
\]
after removing even generator powers. The set \(I\) is nonempty since the only torsion in \(K\) is \(\{\pm1\}\). Evaluation at \(U=1\bmod N\) gives \(\epsilon=+1\), including when \(N\) has repeated prime factors. This uses the named order and its relative norm equation.

Put \(k=|I|\), \(D_I(v)=\prod_{i\in I}(1-b_i^2v)\) and \(X_I=\prod_{i\in I}(1+b_iw)\). If \(\gamma^2=W_I\), the element \(X_I/\gamma\) is fixed by \(\iota\), and its square is \(D_I(v)\). Therefore the element
\[
 \Theta_I(v)=\frac{4^k}{D_I(v)}
       =\prod_{i\in I}(1+V_i)(1+V_i^{-1})
\]
has a square root in \(F\). This element is integral even over the parameter ring \(\mathbb Z[c]\) in the generic family. Indeed each \(V_i\) satisfies the monic reciprocal polynomial obtained from
\[
 b_i^{2h}(Y+1)^{2h}R_c\!\left(\frac{(Y-1)^2}{b_i^2(Y+1)^2}\right).
\]
Its leading coefficient and constant are one because \(R_c(b_i^{-2})=b_i^{-2h}\). Hence each specialized square root of \(\Theta_I\) in \(F\) is an algebraic integer. Its trace is an integer. We search using these traces, then check the actual order on each surviving parameter.

## The degree of each trace curve

Over \(\mathbb C(c)\) label the \(h\) roots \(v_j\). The map
\[
 c=-v^{h-1}/P(v)-N/v
\]
has group \(S_h\) under the stated guard by the source's critical-value calculation. Above \(c=\infty\) it has exactly the \(h\) distinct simple poles \(v=0,b_1^{-2},\ldots,b_m^{-2}\). Thus inertia at infinity fixes every labelled root. At a chosen place in the ordered-root field over infinity, precisely \(k\) of the elements \(\Theta_I(v_j)\) have a simple pole and the remainder are units. Over a complex Laurent-series field every local unit has a square root. Consequently inertia in the extension adjoining the square roots fixes the \(v_j\)'s and flips precisely the \(k\) indicated square roots.

Conjugation by lifts of \(S_h\) gives all weight-\(k\) flips. Since \(1\le k<h\), two such flips differing at just two coordinates give any prescribed pair flip. The even subspace of sign changes is therefore present for every mask. For odd \(k\) the full sign group is present. For even \(k\) the product identity
\[
 \prod_{j=1}^h\Theta_I(v_j)=4^{kh}a(c)^k
\]
restricts the kernel to the even subspace. Indeed for each \(i\), \(\prod_j(1-b_i^2v_j)=1/a(c)\) by evaluating \(R_c\) at \(b_i^{-2}\). For even \(k\), fix the product of the chosen square roots to be \(\kappa=2^{kh}a(c)^{k/2}\), defined over \(\mathbb Q[c]\).

Write \(\beta_j=\sqrt{\Theta_I(v_j)}\). Distinct sign vectors have distinct signed sums \(\sum_j\epsilon_j\beta_j\). The restrictions of the \(h\) individual sign characters to the even subgroup are distinct for \(h\ge3\). Projecting a hypothetical linear relation over the ordered-root field onto each such character forces its coefficient to vanish. For odd \(k\) the full product over all signs of \(Y-\sum_j\epsilon_j\beta_j\) is consequently absolutely irreducible of degree \(E=2^h\) in \(Y\). For even \(k\) use the two products over the sign vectors of each parity. Each is absolutely irreducible of degree \(E=2^{h-1}\) in \(Y\), and the rational product \(\kappa\) makes each individually defined over \(\mathbb Q(c)\). All these polynomials lie in \(\mathbb Z[c,Y]\) by integrality and monicity.

Their total degrees equal \(E\). Each \(\Theta_I(v_j)\) has pole order at most one in the splitting over \(c=\infty\). In the valuation normalized by \({\rm ord}(c)=-1\) every signed sum has pole order at most \(1/2\). The coefficient of \(Y^{E-s}\), an integer polynomial in \(c\), therefore has degree at most \(\lfloor s/2\rfloor\). The monomial \(Y^E\) occurs with coefficient one.

## Constructing the list

One can compute the resolvents in \(2^{O(h)}\operatorname{poly}(\log(2N))\) bit operations per mask. For clarity, first obtain the monic degree-\(h\) polynomial with roots \(\Theta_I(v_j)\) by the resultant of \(R_c(v)\) and \(D_I(v)T-4^k\) in \(v\), divided by its leading coefficient in \(T\). All finite denominators cancel by the integrality above. The resultant determinant has size \(O(h)\), entries of polynomial degree and polynomial bit length in the written data, and hence an exact polynomial bit invoice. Use Newton sums from this polynomial for the even expansion of
\[
 \prod_j\cosh(t\beta_j).
\]
Its coefficients through order \(E\), multiplied by the factorials and the orbit size, give the signed-trace power sums in the full-sign case. In each parity case add or subtract \(\kappa t^h\prod_j\sinh(t\beta_j)/(t\beta_j)\) inside that expression before applying the orbit size. Both products are computed by the logarithm of the series followed by formal exponentiation, using only the sums of powers of \(\beta_j^2\). Newton identities then recover the trace polynomial. The truncation lengths, numerical polynomial degrees and coefficient bit lengths are polynomial in \(2^h,h,\log(2N)\). One way to bound the bit lengths is to evaluate the monic input coefficients on \(|c|=1\), use the Cauchy root bound on the \(\beta_j^2\), and apply the coefficient estimate to the signed-sum symmetric functions. The finite formal series have factorial denominators of polynomial bit length in \(E\). [Signed-trace construction](complete-square-searches-on-norm-preserving-replacement-field-pencils.md#3-two-integral-parity-resolvents-constructed-without-a-splitting-field)

Compute a uniform integer ordinate bound \(Y_*\) for all \(1\le c\le C\). For example, bound the absolute values of the monic input coefficients by their coefficient-sum norms evaluated at \(C+1\), add one, and multiply by \(h\) after taking an upper square root. The resulting \(\log(2Y_*)\) is polynomial in \(h,\log(2N),\log(2C)\). For each trace curve apply the complete unequal-box listing to its homogenization with bounds \((C,Y_*,1)\). Keep representatives with final coordinate \(+1\) after a simultaneous sign adjustment. Since the total degree is \(E\) and \(Y^E\) occurs, the determinant-method scale is at most \(\max(2,C)^{1/E}\). Include singular points and project to their positive parameter coordinate. This enumerates every specialization in the window where the required trace exists, as well as any additional integer points on the trace curves. [Complete unequal-box listing](semiprime-recovery-2026-12-01/unequal-box-plane-curve-listing-2026-12-05.md)

Take the union over all nonempty masks and remove repeated parameters. For each candidate \(c\), test exact irreducibility of \(R_c\) over \(\mathbb Q\) and apply the complete sign-image computation to each irreducible field. This step checks the specified equation order, including all subsequent square roots that its unit group may contain. Keep exactly the parameters whose image supplies a proper gcd, along with such a gcd. The argument applies to all irreducible positive parameters. The optional congruence class provided by the single-parameter supplier can also be imposed as a final filter.

Writing \(L=\log(2N)\) and \(s=\log(2C)\), the expected work for computing and listing all trace candidates is
\[
 \max(2,C)^{1/2^{h-1}}\,2^{O(h)}\operatorname{poly}(L+s).
\]
This bounds their number as well. Charging the all-height image calculation at each candidate gives total expected work at most
\[
 \max(2,C)^{1/2^{h-1}}\exp\!\bigl(O(h\log(h+L+s))\bigr).
\]
At \(h\asymp(L/\log(2L))^{1/4}\), the large-input guard holds eventually. The finitely many smaller inputs can be handled separately for factor recovery. For every fixed \(B\), the entire range \(s\le L^B\) has the claimed quarter-scale cost. In particular an adaptive rule for choosing a parameter of this written size cannot reach a useful field outside the computed list. The running-time estimate applies also when the list is empty.

## Computing a held sign image by successive square roots

For this family the all-height check can be made in \(2^{O(h)}\operatorname{poly}(L+s)\) bit work per candidate. Use the original units \(V_i\) as exact coordinates on the rational span of \(G/\{\pm1\}\). The coordinates of an element adjoined as a square root are half those of its radicand, with either torsion sign giving the same coordinates. Independence and full rank of the original units make the coordinates unique. They are used only on elements constructed by the algorithm.

Let \(D=2h\) and let \(H_*\) be the coefficient bound (16) of the single-parameter source for representatives with logarithmic coordinates in \([0,1)^m\). Its bit length is polynomial in \(h,L+s\). In particular
\[
 [G:H]\le (2H_*+1)^D .
\]
Each coset has a representative in the box by subtracting powers of the original units. The number of index-two enlargements is thus polynomial in \(h,L+s\), regardless of the numerical index.

Maintain a basis of an intermediate lattice containing \(\mathbb Z^m\), its corresponding units, and the torsion generator \(-1\). For each nonzero binary mask on this basis test both signs of its product for a square root in \(K\). Factor the monic quadratic in the exact presentation \(K=\mathbb Q[U]\). For any candidate root, check the relative norm equation and check that its power-basis coefficients in \(U\) are integers. These are precise tests for membership in \(G\). The two field roots differ by \(-1\). A nonzero mask that passes gives index exactly two over the current lattice after adjoining its half. Conversely if the remaining index is even there is such a mask, since the group contains the torsion. The quadratic factoring cost is polynomial in the field degree and written coefficient sizes. [A. K. Lenstra, Theorem 4.5](https://ir.cwi.nl/pub/2541/2541D.pdf#page=9)

Keep all stored basis units small during a change of basis. After \(j\) halvings the coordinate denominators divide \(2^j\). Integer Hermite reduction of the enlarged lattice after multiplication by \(2^j\) gives basis vectors with each coordinate in \([0,1]\) after dividing back. The lattice before dividing contains \(2^j\mathbb Z^m\), which bounds the Hermite diagonals by \(2^j\) and the reduced entries by the relevant diagonals. Solving the integer coefficient systems for these basis columns, using the current columns, the new half and the original columns, takes polynomial bit work by Hermite or Smith reduction with transformations. All integer input and output exponents have polynomial bit length.

To realize one such binary integer combination as an actual unit, multiply by repeated squaring with the following reduction at every step. Record its exact coordinate vector modulo \(\mathbb Z^m\) using entries in \([0,1)\). After a product, square, or inverse, multiply the resulting field element by the original \(V_i\) to the negatives of the coordinate floors. This operation retains its coset modulo the original units, including during binary powering. The final element has the desired fractional coordinates. Restore the known integral part of the target Hermite column to give the requested coordinates exactly. Torsion is separately included, so either overall sign gives a valid basis representative. The originals belong to every intermediate subgroup.

In this procedure a reduced product or square has coordinates below two before subtracting the floors, and an inverse has coordinates greater than \(-1\). For a newly found half one first subtracts its original-coordinate floors, of magnitude at most \(m\), before using it in binary powering. The represented coset and the enlargement are unchanged. The logarithmic bounds on the original \(V_i\) and the inverse Vandermonde bound used for \(H_*\) give polynomial bit lengths of power-basis coefficients throughout these bounded-coordinate operations. Products of at most \(m\) basis elements in a mask also have polynomial bit length, by the same bound with coordinates of magnitude at most \(m\). Thus the binary integer combinations computed by the lattice algorithm never require writing the unscaled powers with huge coordinates. This accounts for bit cost even if the order index is large.

At termination the index of the generated group in \(G\) is odd. Every \(\phi(\gamma)\) is its own odd power, so the group generated by the images of the retained units and \(-1\) is the entire sign image. There are at most \(2^{m+1}\) such products. Evaluating them and checking the gcds again fits \(2^{O(h)}\operatorname{poly}(L+s)\). Combining with the complete trace search gives the full-window expected bound
\[
     \max(2,C)^{1/2^{h-1}}\ 2^{O(h)}\operatorname{poly}(L+s).
\]
At the logarithmic degree in the introduction both the list and this work bound are polynomial for the indicated bit range. This statement concerns the family at the chosen degree. The output distinguishes an interval containing a useful irreducible field from an interval in which every tested order has only common signs.
