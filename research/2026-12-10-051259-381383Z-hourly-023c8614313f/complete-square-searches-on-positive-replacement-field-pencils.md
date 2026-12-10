# Complete square searches on positive replacement-field pencils

This note constructs a positive affine pencil from an acquired replacement field, then lists every parameter in a written interval for which its distinguished ratio is a global field square. The complete search has a quarter-scale invoice at the stated sizes. Its list may be EMPTY, and a saved-root factor readout still requires its actual input and source conditions.

The construction uses the [local-square source](local-squares-and-specialization-in-replacement-fields.md), the [positive signed lift](positive-signed-lifts-for-locally-square-replacement-fields.md), and Sections 3–6 of the published [signed-sum selector](complete-square-parameter-searches-on-reciprocal-padding-lines.md), 14612 bytes, SHA-256 2544edcc97b001d0039c2ad56a007c884017655123396673cfff6083e2f0226f. That selector uses the [complete unequal-box curve listing](semiprime-recovery-2026-12-01/unequal-box-plane-curve-listing-2026-12-05.md), including numerical degree and coefficient-length costs. Only its precise application is needed below; no new curve-count oracle is assumed.

## 1. Input and an actually acquired positive slope

Supply a monic \(F\in\mathbb Z[X]\), of even degree \(d\ge6\), with \(F\bmod2=h\) irreducible. Retain the replacement inputs
\[
 F(m)=N>0,\quad F(a)=T=qt>0,\quad a\ge2m,\quad
 \ell=A/b<m,\quad b>0,\quad V=A-ba\ne0.
\]
Retain odd \(N>1\), \(m\ge2\), \(N<m^d\), a known odd prime \(q\), \(q\nmid Nbt\), \(v_q(V)=v_q(F(A,b))=1\), and \(F'(a)\not\equiv0\pmod q\). The input ratio is square at the designated degree-one \(q\)-adic embedding, as in the local-square source. Also retain the dyadic parent conditions \(b\equiv1\bmod8,\ A\equiv a\bmod8\). A supplied unit derivative \(F'(m)\bmod N\), if desired for readout, will be preserved. This is an input contract, not acquisition of an eligible parent. Put \(s=a-m\), and supply a common coefficient bound \(C\ge\|F\|_\infty\).

Set
\[
 P(X)=(1+X^2)^{(d-4)/2},\quad L(X)=(X-m)^2(a-X),\quad
 M=2d(|A|+b)+1.
\]
For the \(2d+1\) integers \(-d\le z\le d\), define
\[
 H_z(X)=MP(X)+z(bX-A),\qquad B_z(X)=8qL(X)H_z(X).          \tag{1}
\]
For every real \(x\),
\[
 |bx-A|\le(|A|+b)(1+x^2)\le(|A|+b)P(x),
 \qquad H_z(x)>(M/2)P(x)>0.                              \tag{2}
\]
Also \(H_z(\ell)=MP(\ell)\) is independent of \(z\). Since \(F\) is irreducible of degree greater than one, \(F(\ell)\ne0\). Define the same rational number for all these slopes:
\[
                 J_*=-F(\ell)/(8qL(\ell)MP(\ell)).        \tag{3}
\]
It is nonzero, with polynomial written length. The degree-\(d\) polynomial \(F+J_*B_z\) vanishes at \(\ell\). Dividing by \(X-\ell\) gives a monic polynomial of degree \(d-1\),
\[
                 g_z=g_0+z\,cL,\qquad c=8qJ_*b\ne0.      \tag{4}
\]
The polynomials \(g_0,L\) are coprime: at the only zeros \(m,a\) of \(L\), the quotient values are respectively \(N/(m-\ell)\) and \(T/(a-\ell)\), both nonzero.

Consequently the discriminant of \(g_z\) is not identically zero in \(z\). One elementary proof is that a repeated root away from \(L=0\) must be a zero of the nonzero polynomial \(g_0'L-g_0L'\); it yields only finitely many critical values of the nonconstant rational function \(g_0/L\). Coprimality excludes repeated roots at \(L=0\). The discriminant has parameter degree at most \(2d-4\). At most one further value makes \(g_z(\ell)=0\), because \(cL(\ell)\ne0\). Hence at most \(2d-3\) values fail to make \(F+J_*B_z\) squarefree with a simple root at \(\ell\). The written grid contains a valid value.

Test the grid by exact rational polynomial gcds or discriminants and select the least valid \(z\). This is deterministic polynomial bit work. Freeze \(B=B_z\) and the actual pencil
\[
                              F_J=F+JB.                  \tag{5}
\]
No random or conditioned slope is assumed. All integer members are monic and irreducible modulo two. They retain \(F_J(m)=N,\ F_J(a)=T,\ F_J'(m)=F'(m)\), and the specified \(q\)-local data. Indeed \(8q\mid B\) coefficientwise, while its factor \(a-X\) supplies a second \(q\) in the homogenized old-row value, so that norm changes only by a multiple of \(q^2\). The field itself changes with \(J\).

## 2. A positive written parameter interval

Use the constants \(L_a,L_0\) from the signed-lift source for the supplied \(F,C,m,a,A,b\): explicitly, \(M_0=\max(a,|A|)\),
\[
 \delta=\min(1,N/[2d(d+1)C(m+1)^{d-1}]),\quad
 L_a=2^{d-2}d(d+1)Ca^3/s^2,\quad
 L_0=2(d+1)C(1+M_0^2)^2/(\delta^2s).
\]
Choose the least positive integer \(J_{\rm pos}\) with
\(4qM J_{\rm pos}>\max(L_a,L_0)\). By (2), on \([\ell,a]\) the added term \(JB\) dominates the signed-lift barrier whenever \(J\ge J_{\rm pos}\). The same three-region proof gives
\[
                         F_J(x)>0\quad(\ell\le x\le a).   \tag{6}
\]
Thus the ratio \(\eta_J=(A-b\alpha_J)/(a-\alpha_J)\) is positive at every real embedding. The dyadic and designated odd-prime local squares are retained. None of these facts is a global-square assertion.

Supply a binary upper endpoint \(J_{\max}\ge J_{\rm pos}\). This is an actual pencil on every integer of that interval. Since
\[
 \|B\|_1\le8q(m+1)^2(a+1)
             \bigl(M2^{(d-4)/2}+d(|A|+b)\bigr),           \tag{7}
\]
a coefficient bound for the whole interval is \(C_*=C+J_{\max}\|B\|_1\). All quantities, including \(J_{\rm pos}\), are computed in polynomial written work. There is no numerical parameter scan in this step.

## 3. The denominator-cleared monic square equation

For a binary-form homogenization to degree \(d\), define
\[
 P_J(U)=T^{\,2d-1}
 F_{J,\rm hom}(A-aU/T^2,\ b-U/T^2).                       \tag{8}
\]
This is a monic integer polynomial of degree \(d\), affine in \(J\). Its coefficient of \(U^i\) for \(i<d\) is an integer times \(T^{2d-1-2i}\), a nonnegative power. The coefficient of \(U^d\) is \(F_J(a)/T=1\), using even \(d\). The slope in \(J\) has degree at most \(d-1\), since \(B(a)=0\). Moreover
\[
                       P_J(bT^2)=T^{2d-1}V^d\ne0.        \tag{9}
\]
The invertible fractional linear transformation
\[
 U=T^2(A-bX)/(a-X),\qquad
 X=(AT^2-aU)/(bT^2-U)
\]
therefore identifies the degree-\(d\) fields of \(F_J\) and \(P_J\). For every integer \(J\), \(P_J\) is irreducible over \(\mathbb Q\), because \(F_J\) is. Its reduction modulo two is NOT claimed irreducible and may degenerate substantially.

If \(\xi^2=\eta_J\) in \(K_J=\mathbb Q(\alpha_J)\), then \(\beta=T\xi\) is an algebraic integer and
\[
                              \beta^2=U_J,
\]
where \(U_J\) is a root of (8). Integrality also follows directly from monicity of \(P_J\) and transitivity of integral dependence. Conversely, a square root of \(U_J\) in its degree-\(d\) field gives the original field square after division by \(T\). No additional field extension or independent hidden root is supplied.

At the rational parameter (3), the certificate gives a squarefree \(P_{J_*}\) with a simple root at \(U=0\). Indeed \(X=\ell\) corresponds to \(U=0\), the fractional transformation has nonzero determinant \(V\), and (9) excludes an infinity artifact. The affine slope at zero is nonzero because \(B(\ell)\ne0\). The base \(P_0\) is irreducible over \(\mathbb Q\), and its nonzero slope has smaller degree; they are coprime even over \(\mathbb C\). Thus the generic pencil is geometrically irreducible, exactly as required by the signed-sum mechanism.

## 4. Complete parameter listing, not merely a count

Apply Sections 3–6 of the signed-sum selector at the fixed root value zero. The simple special fiber gives an individual sign-change valuation; generic root transitivity gives all \(d\) independent square-root signs. Hence
\[
 {\cal R}(J,Y)=\prod_{\varepsilon\in\{\pm1\}^d}
       \left(Y-\sum_{i=1}^d\varepsilon_i\sqrt{U_i(J)}\right)
                                                               \tag{10}
\]
is an absolutely irreducible monic integer polynomial of \(Y\)-degree \(D=2^d\), with total degree \(D\). Its coefficients are constructed from the supplied monic pencil by the finite log-cosh/Newton-sum calculation, in \(\exp(O(d))\operatorname{poly}(S)\) bit work. This application uses the proved geometric certificate, not an assumed full symmetric root group.

A concrete coefficient bound for (8) throughout the parameter interval is
\[
 C_P=1+(d+1)(C_*+1)(1+|A|+a+b)^d T^{2d}.                 \tag{11}
\]
It also bounds the base and slope descriptions used to build (10), up to an immaterial factor two. Its logarithm is polynomial in the supplied bit lengths, including \(d\). If a parameter gives the original field square, the integral \(\beta\) above has integer trace equal to one of the signed sums and
\[
          |\operatorname{Tr}_{K_J/\mathbb Q}\beta|
                  \le d\sqrt{1+C_P}\le Y_*:=d(1+C_P).     \tag{12}
\]
Thus every desired parameter is among the projections of the integer points of (10) in
\[
               0\le J\le J_{\max},\qquad |Y|\le Y_*.
\]

The complete unequal-box contractor lists ALL such points. Homogenize (10) to degree \(D\); the actual monomial \(Y^D\) has coefficient one. In the projective box \((\max(2,J_{\max}),Y_*,1)\), its listing scale is at most \(\max(2,J_{\max})^{1/D}\). Numerical degree and dense coefficient length are polynomially charged; \(Y_*\) contributes through its binary length. Retain projective directions with absolute third coordinate one, normalize their simultaneous sign so that the third coordinate is \(+1\), and then apply the original signed box. Singular specializations are included; project and deduplicate the resulting parameters.

An integral signed trace is only a necessary condition. For each distinct returned parameter in \([J_{\rm pos},J_{\max}]\), construct \(F_J\) and test \(Z^2-\eta_J\) over its exact number field, using the compiler's polynomial-time field factorization and verification. Keep precisely the global squares, with explicit roots. This charges all false trace candidates, handles repeated traces at one parameter only once, and includes all genuine square parameters. The resulting complete search has expected bit cost
\[
          \max(2,J_{\max})^{1/2^d}\exp(O(d))
                    \operatorname{poly}(S,\log(J_{\max}+1)).       \tag{13}
\]
The expectation is only that of the cited Las Vegas routines. The positive-slope grid is deterministic. There is no numerical scan through the parameter interval.

## 5. The quarter-scale invoice and the actual conditional law

Take
\[
 d\asymp(\log N/\log\log N)^{1/4},\quad m=\lceil N^{1/d}\rceil,
 \quad q=O(m),\quad a=O(m^2),\quad H_v=\max(2,|A|,b)
                         =\operatorname{poly}(\log N).
\]
Assume the base field and values obey
\(\log C+\log T=O(\log m+d\log H_v)\), as in the acquired sources, and
\[
                  \log(J_{\max}+1)=O(\log m+d\log H_v).   \tag{14}
\]
The positivity cutoff has this same logarithmic bound by the ceil-\(m\) estimate in the signed-lift source. Check the supplied \(J_{\max}\ge J_{\rm pos}\); no nonempty interval is inferred without that check.

Equation (7) bounds every ORIGINAL field coefficient by a logarithm \(O(\log m+d\log H_v)\); its old-row norm has that scale as well. The auxiliary cleared polynomial can have larger logarithmic height \(O(d(\log m+d\log H_v))\), still polynomial written length in \(\log N\). It is used in the selector, not silently passed to a small-norm integer-factor routine. In (13), \(2^d\) eventually exceeds every fixed polynomial in \(\log N\), while (14) is polynomial in \(\log N\). The factor \(J_{\max}^{1/2^d}\) is therefore bounded for sufficiently large inputs. The full invoice lies within \(L_N[1/4,O(1)]\); bounded smaller inputs can be treated separately.

For one supplied field, the complete retained list may be EMPTY. Otherwise choosing uniformly from it gives exactly the uniform parameter law conditioned on the global-square predicate. For the whole binary-\(h\) source, use a common public \(C\) and cutoff, select each slope by the deterministic grid rule, and enumerate all pairs \((h,J)\) admitted by the same procedure. The additional \(2^d\) factor preserves (13)'s target invoice. Distinct \(h\)'s have distinct reductions modulo two, and for fixed \(h\) the slope is nonzero, so different \(J\)'s give different polynomials. Count each pair once, regardless of how many traces or algebraic square-root representations it has. Uniform selection from the complete nonempty list is the exact specified joint source conditioned on its public predicate; a first-hit rule would not be equivalent.

## 6. Denominator/readout and support guards

The fixed values in (5) are material. If \(T\) and \(F'(m)\) are units modulo \(N\), the local-square source's trace identity converts every computed \(\xi^2=\eta_J\) into a readable modular root, regardless of denominators in its first rational power-basis encoding. Indeed \(T\xi\) is integral, and multiplying by \(F_J'(\alpha_J)\) gives an integral power-basis polynomial. Evaluation divides only by the fixed unit \(T F'(m)\). Proper gcds in these checks are verified factors; whole-\(N\) gcds do not authorize inversion. The pencil preserves the unit derivative once obtained.

If \(a-m=c^2\) is the supplied square-denominator calibration and a saved root \(Y^2\equiv A-bm\bmod N\) is also supplied, with unit square, compare \(c\xi(m)\) to \(Y\) by the two gcds. This remains an actual input requirement. A uniform independent private-root law is not produced by the selector, and a merely supplied root does not imply a factor probability. Conditional on the fixed public parent, selecting fields/parameters by a public square predicate independent of the private root preserves an already established private fiber. Conditioning on the actual successful gcd uses that private root and has a different scope. No generic original-seed embedding in a short old row is claimed.

The [exact-norm audit](exact-norm-squares-in-replacement-fields.md) supplies useful public EMPTY tests for this fixed-value pencil: global squareness requires \(b\) to be a square modulo \(q\), and the part of \(t\) coprime to \(A-ba\) to be an integer square. They require no factorization of \(t\). The pencil need not preserve the OLD rational norm-square repair as \(J\) varies; the exact final field-square filter enforces every necessary condition at retained parameters. Even after all these tests pass, the complete list can still be EMPTY. The constructive gain is an acquired complete search and exact conditional selector on huge written positive-lift intervals. Useful support and all-input factor-producing incidence remain open.
