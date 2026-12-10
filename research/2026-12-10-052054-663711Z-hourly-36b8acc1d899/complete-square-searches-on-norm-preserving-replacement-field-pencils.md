# Complete square searches on norm-preserving replacement-field pencils

This source preserves an exact rational norm square while listing every global-square parameter on a huge written interval. The list can be EMPTY. No useful relation, original private-root law, or all-input factor probability is inferred from this complete search.

The inputs and protected-value barrier come from [exact norm squares](exact-norm-squares-in-replacement-fields.md). The denominator-clearing and complete curve-listing interfaces are those of [positive replacement-field pencils](complete-square-searches-on-positive-replacement-field-pencils.md), with the [unequal-box listing](semiprime-recovery-2026-12-01/unequal-box-plane-curve-listing-2026-12-05.md) charging numerical degree and coefficient length. The new point is a deterministic cubic slope with a full EVEN-sign certificate. It does not reuse the independent-single-sign certificate, which is impossible when the product is already a square.

## 1. Exact inputs and a uniformly positive bounded perturbation

Let \(p\ge5\) be an odd prime and \(d=p+3\), so \(d\) is even and \(p>d/2\). Supply a monic polynomial \(F\in\mathbb Z[X]\) of degree \(d\), irreducible modulo two, with
\[
 F(m)=N>0,\quad F(a)=T=qt>0,\quad
 F_{\rm hom}(A,b)=TR^2,\qquad R\in\mathbb Z\setminus\{0\},       \tag{1}
\]
where \(m\ge2\), \(N<m^d\), \(b>0\), \(\ell=A/b<m<a\), \(a\ge2m\), and \(q\) is a known odd prime. Replace \(R\) by \(|R|\). All homogenizations in (1) have degree \(d\). This is the actual output contract of the exact-norm source when its parent guards hold, not a promise that those parents have been acquired on every input. Write \(s=a-m\), \(U=A-bm\ne0\), and \(V=A-ba\ne0\).

For the local/readout corollaries, retain that source's odd \(N>1\), \(q\nmid Nbt\), simple inherited \(q\)-root and valuation-one old norm, designated local square, \(b\equiv1\bmod8\), and \(A\equiv a\bmod8\). The purely algebraic selector below only needs the distinct positive values (1), the degree condition, and irreducibility modulo two. Supply a common coefficient bound \(C\ge\|F\|_\infty\) and a binary \(J_{\max}\ge1\).

Use the SIMPLE cubic slope
\[
                 B(X)=8q(X-m)(a-X)(bX-A).                         \tag{2}
\]
It fixes all three values in (1). It changes sign at \(m\), so it is not itself a positive barrier. To repair this before selecting a parameter, put
\[
 C'=C+J_{\max}\|B\|_1,\quad H_v=\max(2,|A|,b),\quad M_0=\max(a,|A|),
\]
\[
 B_*=(X-m)^2(a-X)(bX-A)^2(1+X^2)^{(d-6)/2}.
\]
Apply the exact-norm source's three-protected-value barrier uniformly to every \(F+JB\), \(|J|\le J_{\max}\), using the common bound \(C'\). Explicitly, set
\[
 D_m=d(d+1)C'(m+1)^{d-1},\quad
 D_\ell=d(d+1)C'(H_v+1)^{d-1},
\]
\[
 \delta_m=\min(1,N/(2D_m)),\qquad
 \delta_\ell=\min(1,T/(2b^dD_\ell)),
\]
and take the least positive multiple \(\lambda\) of \(8q\) strictly exceeding both
\[
 \frac{2^{d-2}d(d+1)C'a^5}{b^2s^4},\qquad
 \frac{2(d+1)C'(1+M_0^2)^3}{\delta_m^2b^2\delta_\ell^2s}.          \tag{3}
\]
The bound near \(\ell\) uses \(F(\ell)=TR^2/b^d\ge T/b^d\); the values at \(m,a\) are also fixed. The same derivative and three-region inequalities therefore hold simultaneously for all these perturbations. Define
\[
        \widehat F=F+\lambda B_*,\qquad F_J=\widehat F+JB.
                                                                        \tag{4}
\]
Every integer \(|J|\le J_{\max}\) gives a monic polynomial, with the original irreducible reduction modulo two, exact values (1), and
\[
                        F_J(x)>0\quad(\ell\le x\le a).           \tag{5}
\]
Thus \(\eta_J=(A-b\alpha_J)/(a-\alpha_J)\) has positive sign at every real embedding. The construction of the common base (4) is deterministic polynomial written work. It introduces no parameter selection or scan.

The slope has degree three, regardless of the degree \(d-1\) of the fixed barrier. Consequently the ramification calculation below uses precisely (2); the barrier does not add a double root to the varying slope. Both terms in (4) are multiples of \(8q\) away from the original \(F\). They preserve the old norm exactly and the designated \(q\)-local square and dyadic square when these are in the input. They do NOT preserve the derivative at \(m\) as \(J\) varies.

## 2. The cleared pencil and the paired sign change at infinity

Define the monic integer pencil
\[
 P_J(Z)=T^{2d-1}
 F_{J,\rm hom}(A-aZ/T^2,\ b-Z/T^2).                          \tag{6}
\]
The denominator and leading-coefficient calculation is unchanged from the positive-pencil source: coefficients below degree \(d\) have nonnegative powers of \(T\), and the leading coefficient is \(F_J(a)/T=1\). Its constant coefficient is now the FIXED square
\[
                    P_J(0)=T^{2d}R^2=\kappa^2,
                     \qquad \kappa=T^dR>0.                  \tag{7}
\]
Also \(P_J(bT^2)=T^{2d-1}V^d\ne0\). The invertible transformation
\[
 Z=T^2(A-bX)/(a-X),\qquad
 X=(AT^2-aZ)/(bT^2-Z)
\]
identifies the fields of \(F_J\) and \(P_J\) at every integer parameter. In particular \(P_J\) is irreducible over \(\mathbb Q\); its reduction modulo two is not used for that assertion.

The polynomials \(\widehat F\) and the cubic \(B\) are coprime over \(\mathbb C\), since their only possible shared roots are \(m,a,\ell\), where (1) is nonzero. Hence \(\widehat F+JB\) is irreducible over \(\mathbb C(J)\), by the primitive linear-pencil argument. Its geometric root permutation group \(G\) is transitive.

At \(J=\infty\), there are three roots of \(F_J\) approaching \(m,a,\ell\), respectively, with nonzero first displacement of order \(J^{-1}\). The other \(p=d-3\) roots have the form
\[
          X=c\zeta J^{1/p}(1+O(J^{-1/p})),\qquad \zeta^p=1,
\]
with \(c\ne0\), because the leading coefficient of (2) is nonzero and \(\widehat F\) is monic of degree \(p+3\). Substitution of \(J^{-1}=w^p\) and simple-root power-series lifting makes these statements exact in formal Laurent series. Thus the splitting-field ramification index there is exactly \(p\), and \(G\) contains a \(p\)-cycle with three fixed points.

This already proves that \(G\) is primitive, without an \(S_d\) hypothesis. In a nontrivial block system, both the block size and the number of blocks are at most \(d/2<p\). A permutation of prime order \(p\) must then act trivially on the blocks and trivially inside each block. That contradicts the displayed \(p\)-cycle.

Let \(Z_1,\ldots,Z_d\) be the roots of (6) in its splitting field. At the same normalized valuation, the root coming from \(X\to a\) has valuation \(-p\), and the root from \(X\to\ell\) has valuation \(+p\). Every other \(Z_i\) is a unit: the \(X\to m\) root tends to \(T^2U/s\ne0\), and the \(p\) large \(X\)-roots tend to \(bT^2\ne0\). These two limiting constants are distinct, since \(V\ne0\).

Because \(p\) is odd, adjoining all square roots \(\beta_i^2=Z_i\) has local inertia that flips precisely the two odd-valuation roots. Indeed the completion is \(\mathbb C((w))\); every unit is a square, while the odd uniformizer class is not. Thus the Kummer sign kernel contains an actual paired flip. It is contained in the even-sign subgroup because
\[
                            \prod_i Z_i=\kappa^2.
\]
Conjugate this flip by the root group. Its unordered pair orbit is the edge set of a nonempty \(G\)-invariant graph on the roots. The connected components form a block system. Primitivity forces that graph to be connected, so its edge flips generate all even sign vectors. The Kummer kernel is therefore EXACTLY the even-sign subgroup of order \(2^{d-1}\). This is an acquired monodromy certificate for the particular cubic (2), not an assumed generic Galois group.

## 3. Two integral parity resolvents, constructed without a splitting field

Choose the square roots so that \(\prod_i\beta_i=\kappa\). For \(\sigma\in\{+1,-1\}\), put
\[
 {\cal R}_\sigma(J,Y)=
 \prod_{\substack{\epsilon_i\in\{\pm1\}\\\prod_i\epsilon_i=\sigma}}
       \left(Y-\sum_i\epsilon_i\beta_i\right),
                 \qquad D=2^{d-1}.                         \tag{8}
\]
Every signed sum is distinct. For example, a linear relation among the \(\beta_i\) can be subtracted from its images under the three pair flips \((i,j),(i,k),(j,k)\); these equations isolate each coefficient. Here \(d\ge8\), so the three distinct indices are available. The even-sign kernel acts transitively on each parity sector. Moreover an automorphism cannot exchange the sectors, since it fixes the rational product \(\kappa\). It follows that each polynomial in (8) is absolutely irreducible over \(\mathbb C(J)\), and the two factors are distinct.

Both factors lie in \(\mathbb Z[J,Y]\), monic in \(Y\). Their coefficients are Galois invariant over \(\mathbb Q(J)\), and each \(\beta_i\) is integral over \(\mathbb Z[J]\), since \(P_J\) is monic. The integrally closed ring \(\mathbb Z[J]\) then gives the asserted integrality. This also avoids an unjustified division by two in the final coefficient representation.

They are actually computable at exponential cost in \(d\), rather than factorial field enumeration. As formal power series,
\[
 \sum_{\prod\epsilon_i=\sigma}
       \exp\!\left(z\sum_i\epsilon_i\beta_i\right)
  =D\left(\prod_i\cosh(z\beta_i)
       +\sigma\kappa z^d
          \prod_i\frac{\sinh(z\beta_i)}{z\beta_i}\right).          \tag{9}
\]
Newton sums of the supplied pencil give \(a_j(J)=\sum_i Z_i^j\). The logarithms of both products on the right are formal even series whose coefficients are explicit rational multiples of these \(a_j\). Compute them through degree \(D\), exponentiate as finite formal series, and apply Newton identities again to recover (8) from its first \(D\) power sums. All operations use rational polynomials in \(J\); their exact integer outputs can be checked. Series lengths, numerical degrees, and coefficient bit lengths are \(\exp(O(d))\) times polynomial in the written input lengths, including \(\log J_{\max}\).

Since the coefficients of \(P_J\) are affine in \(J\), \(\deg_J a_j\le j\). Formula (9) shows that the \(k\)-th signed-sum moment has \(J\)-degree at most \(\lfloor k/2\rfloor\); the sinh term has the additional fixed factor \(\kappa z^d\). Newton identities preserve this weighted bound. Thus each (8) has total degree exactly \(D\), with actual monomial \(Y^D\) of coefficient one. This is the coefficient and degree invoice needed by the curve contractor.

## 4. Complete global-square parameter list

Put
\[
 C_*=C+\lambda\|B_*\|_1+J_{\max}\|B\|_1,
\quad C_P=1+(d+1)(C_*+1)(1+|A|+a+b)^dT^{2d},
\quad Y_*=d(1+C_P).                                         \tag{10}
\]
If \(\eta_J\) is a global square in \(K_J=\mathbb Q(\alpha_J)\), then \(\beta=T\sqrt{\eta_J}\) is integral and generates a square root of a root of (6) in that degree-\(d\) field. Its trace is an integer signed sum in exactly one parity sector, and has absolute value at most \(d\sqrt{1+C_P}\le Y_*\). Therefore every desired \(J\) occurs among the integer points on one of the two curves (8) in
\[
                      |J|\le J_{\max},\qquad |Y|\le Y_*.
\]
Apply the complete unequal-box listing to each homogenized curve. Its scale is at most \(\max(2,J_{\max})^{1/D}\), using the actual \(Y^D\) monomial. Retain projective directions with absolute third coordinate one, simultaneously normalize their sign so that the third coordinate is \(+1\), and apply the original signed box. Include singular specializations and deduplicate all parameter projections across both curves.

For every resulting parameter, perform the actual exact number-field test for \(Z^2-\eta_J\), as in the [finite conditional compiler](finite-support-conditioning-and-squareclass-tests-for-replacement-fields.md). Retain exactly the global squares, with their roots. Integer trace candidates alone are not declared global squares. The complete list, including its exact postfilters, has expected bit cost
\[
      \max(2,J_{\max})^{1/2^{d-1}}\exp(O(d))
                    \operatorname{poly}(S,\log(J_{\max}+1)).       \tag{11}
\]
This expectation comes only from the cited Las Vegas routines. No scan through all integers in the parameter interval, splitting-field construction, or unpriced point-list oracle is used.

## 5. Size, conditional law, and readout scope

Choose a prime \(p\) within a constant factor of
\((\log N/\log\log N)^{1/4}\), and set \(d=p+3\). A written prime may be supplied; alternatively Bertrand's interval and exact primality testing give such a choice with polynomial written work. At the source scales
\[
 m=\lceil N^{1/d}\rceil,\quad q=O(m),\quad a=O(m^2),\quad
 H_v=\operatorname{poly}(\log N),
\]
assume the acquired input bounds
\[
 \log C+\log T+\log R+\log(J_{\max}+1)
                       =O(\log m+d\log H_v).              \tag{12}
\]
The explicit bounds (2)–(3) and the ceil-\(m\) derivative estimate give \(\log C_*=O(\log m+d\log H_v)\). The auxiliary cleared polynomial's larger height remains polynomial written length in \(\log N\); it is not silently charged as an original small-norm integer-factor input. Equation (11) is within \(L_N[1/4,O(1)]\), since \(2^{d-1}\) eventually exceeds every fixed polynomial in \(\log N\). Bounded smaller inputs may be handled separately.

For the binary-\(h\) input family, take one common bound \(C\) and hence the same \(\lambda\), slope, and parameter interval for every \(h\). The exact-norm source gives its own computed \(R_h\), with the common bounds (12). Enumerating all \(h\) multiplies the cost by at most \(2^d\). Different \(h\)'s remain distinct modulo two, and the nonzero slope distinguishes different \(J\)'s for fixed \(h\). The complete nonempty list therefore supplies the exact uniform law on original pairs \((h,J)\) conditioned on this public square predicate. Counting each pair once is essential; weighting it by its number of traces or algebraic root encodings changes the law. An empty list is a valid outcome, not an algorithmic failure to be hidden.

Unlike the double-\(m\) positive pencil, (2) has only a simple root at \(m\). Specifically
\[
                 F_J'(m)=F'(m)+8qJ(m-a)U.                 \tag{13}
\]
The fixed barrier does not affect this derivative. Test \(\gcd(TF_J'(m),N)\) separately for every candidate requiring specialization: a proper gcd supplies a verified factor; gcd one permits the trace-denominator readout; gcd \(N\) does not authorize inversion or replacement by a neighboring parameter. If the public selector also conditions on the unit-derivative predicate, it must apply that exact filter and can again return EMPTY.

When the unit test succeeds, the established trace identity reads the computed square root modulo \(N\) using only the denominator \(TF_J'(m)\). A calibrated denominator \(a-m=c^2\), an actual saved unit root \(Y^2\equiv A-bm\bmod N\), and its appropriate conditional private-root law are still separate inputs for the two-gcd factor readout. The source does not acquire them or prove mixed signs. Parent eligibility and the public global-square predicate preserve an already established private fiber only conditional on the same parent; conditioning on successful gcds does not have that scope.

The inherited \(b\)-square and fixed-\(t\) parity-of-valuations tests remain necessary; passing them is not sufficient. This construction does preserve the exact rational norm square, all previously supplied \(q\)-completion and dyadic squares, and all real signs throughout its interval. It supplies complete target-cost conditional selection on that new family. Nonempty useful support and the all-input factor-producing probability remain open.
