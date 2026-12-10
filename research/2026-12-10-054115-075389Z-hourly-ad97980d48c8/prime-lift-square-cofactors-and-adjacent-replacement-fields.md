# Prime-lift square cofactors and adjacent replacement-field interpolation

This is an elementary algebraic completion GIVEN a certified prime lift of a public saved square. It acquires the adjacent parent, a square cofactor, exact norm squares, and the local/readout gates with polynomial written work. The prime-lift distribution and its acquisition theorem are separate inputs; no announced zero-free theorem is certified here. Nonempty global-square support remains unproved.

The exact-norm CRT mechanism is from [exact norm squares](exact-norm-squares-in-replacement-fields.md). The final complete selector is the [norm-preserving parity pencil](complete-square-searches-on-norm-preserving-replacement-field-pencils.md); Section 4 supplies the needed positivity extension from \(a\ge2m\) to the adjacent \(a=m+1\).

## 1. Supplied prime and deterministic square cofactor

Retain odd \(N>1\), \(5\nmid N\), a saved uniform unit root \(Y\), and public \(y=Y^2\bmod N\). Conditional on \(y\), assume its actual private-root fiber is uniform. Supply a certified prime \(\ell\), chosen using only \(N,y\) and fresh randomness independent of \(Y\), such that
\[
                 \ell\equiv-y\pmod N,\qquad \ell\equiv79\pmod {200}.
                                                               \tag{1}
\]
Its bit length is charged. The short-prime supplier proposed separately uses \(\ell\in(200N,400N)\); a longer polynomial-size prime would give the same algebraic bounds. No arbitrary fixed-\(y\) completion law is inferred from a joint prime-rejection law.

Quadratic reciprocity gives
\[
 \left(\frac N\ell\right)=\left(\frac{-\ell}N\right)
                       =\left(\frac yN\right)=1,
 \qquad
 \left(\frac5\ell\right)=\left(\frac\ell5\right)=1.          \tag{2}
\]
The symbols on composite \(N\) are Jacobi symbols. The first identity holds because \(\ell\equiv3\bmod4\), so its reciprocity sign cancels the factor \((-1/N)\). Thus \(w=N5^{-1}\bmod\ell\) is a nonzero square. Since \(\ell\equiv3\bmod4\), exponentiation \(w^{(\ell+1)/4}\bmod\ell\), verified by squaring, supplies a root in deterministic polynomial-bit work. Choose the smaller positive representative of the two roots, using only public data.

Choose its first positive odd lift \(r\) modulo \(\ell\). Consider \(r,r+2\ell,r+4\ell\). At most one is divisible by five. For the others, a proper gcd with \(N\) is a verified factor. At most one can have whole-\(N\) gcd, because their pairwise differences are \(2\ell\) or \(4\ell\), both units modulo odd \(N\). Therefore either a factor is returned or a candidate \(\zeta\) is obtained with
\[
 \zeta=O(\ell),\quad \zeta\text{ odd},\quad
 \gcd(5\zeta,N)=1,\quad5\nmid\zeta,\quad5\zeta^2\equiv N\bmod\ell.
\]
Set
\[
 q=5,\quad U=-\ell,\quad b=1,\quad A=m-\ell,\quad
 a=m+1,\quad s=1,\quad V=-\ell-1=5k,\quad
 t=\zeta^2,\quad T=5t.                                    \tag{3}
\]
Here \(m\ge2\) and \(N<m^d\) are as in the parity-selector degree choice. We have \(v_5(V)=1\) because \(\ell\equiv4\bmod25\); \(8\mid V\), \(U\equiv1\bmod8\), and \(A\equiv a\bmod8\). Also \(5\nmid Uk\), \(\gcd(U,N)=1\), \(T\) is a unit modulo \(N\), and \(T\equiv N\bmod U\). The square-denominator calibration is now \(a-m=1^2\). Most importantly, \(t\) is an actual integer square, so the ENTIRE fixed-\(t\), \(V\)-coprime-remainder obstruction passes identically.

## 2. Adjacent interpolation and the inherited local square

Choose an irreducible monic \(h\in\mathbb F_2[X]\) of even degree \(d\ge6\), lifted with binary coefficients. Its values at both residues modulo two are one. Hence
\[
 E_m=(N-h(m))/2,\qquad E_a=(T-h(a))/2
\]
are integers. Define
\[
 F_0(X)=h(X)+2E_m(a-X)+2E_a(X-m).                          \tag{4}
\]
Since \(a-m=1\), this is monic of degree \(d\), has \(F_0(m)=N,\ F_0(a)=T\), and reduces to \(h\) modulo two.

Let \(D=3t/k\bmod5\), a nonzero residue. Choose the least \(u\in\{0,\ldots,4\}\) such that
\[
 F_0'(a)+2u\equiv D\pmod5,
\]
and set \(F=F_0+2u(X-m)(X-a)\). This preserves (4)'s values. Taylor expansion at \(A=a+5k\) gives
\[
 F(A)/5\equiv t+kD=4t\bmod5.                              \tag{5}
\]
Thus \(v_5F(A)=1\), and the designated simple five-adic branch has
\[
                     \eta_5=1+kD/t=4,\qquad
                     \eta=(A-\alpha)/(a-\alpha).
\]
Odd-prime Hensel lifting supplies the actual local square, not just its Legendre symbol.

Put \(M=|Uk|\), which is divisible by eight, and \(\epsilon=h'(a)\bmod2\). Choose the least nonnegative \(R<5M\) satisfying
\[
                 R=1+\epsilon M/2\bmod M,\qquad R=2\bmod5.
                                                               \tag{6}
\]
The moduli are coprime, and \(R>0\). The exact-norm parity calculation gives
\[
                    2qUV\mid TR^2-F(A).                  \tag{7}
\]
For completeness, write \(G=(F-T)/(X-a)\). Since \(G(m)=T-N\) is divisible by \(U=A-m\), also \(U\mid G(A)\). Formula (6) gives \(R^2\equiv1\bmod Uk\). Dividing the difference in (7) by \(q\) yields \(t(R^2-1)-kG(A)\), divisible by \(Uk\). Its quotient has even parity because \((R^2-1)/M\equiv\epsilon\bmod2\), while \(G(A)/U\equiv h'(a)=\epsilon\bmod2\), and \(t\) is odd. Finally (5) and \(R\equiv2\bmod5\) give the extra factor \(q\). This proves the full signed modulus (7).

Here \(b=1\), so the homogeneous correction can be CONSTANT. With
\[
 E=(TR^2-F(A))/(2qUV),\qquad
 F_1=F+2qE(X-m)(X-a),                                    \tag{8}
\]
one has
\[
 F_1(m)=N,\quad F_1(a)=T,\quad F_1(A)=TR^2,\quad
 F_1\bmod2=h,\quad F_1'(a)=D\bmod5.
\]
There is no high-degree interpolation or implicit field transfer. All completions above five are square as in the exact-norm source: the distinguished branch has residue four; on every other branch \(a-\alpha\) is a unit and \(\eta=1+5k/(a-\alpha)\) has residue one. The irreducible binary reduction gives the unramified dyadic field, where \(\eta=1\bmod8\) is an actual square.

Test \(F_1'(m)\bmod N\). A proper gcd factors. If the gcd is \(N\), add \(2q(X-m)(X-a)(X-A)\); its derivative change at \(m\) is the unit \(2qU\). It preserves the three values and changes the derivative at \(a\) by a multiple of \(q^2\). Thus the base unit-derivative gate is acquired. No arbitrary algebraic-root denominator is inverted.

## 3. Written height and actual source law

If \(\log\ell=O(L)\), then \(\log t,\log R=O(L)\). The initial interpolation coefficients have bit lengths polynomial in \(L,d\); evaluation at \(A=O(\ell+m)\) and (8) give
\[
                        \log(1+\|F_1\|_\infty)=O(dL).
\]
All steps are deterministic polynomial written work after the supplied prime, including primality verification and the root in (2). No integer norm is factored.

For a fixed public \(N,y,\ell\), the only field randomness is the binary \(h\), with canonical public tie rules. Distinct \(h\)'s give distinct reductions modulo two. Enumerating the entire support costs \(2^d\operatorname{poly}(L)\); an exact nonempty public predicate fiber can be selected uniformly, and EMPTY must remain a possible outcome. The construction is a new source, not a former short-row distribution conditioned after the fact.

Conditional prime acceptance or later field selection may change the public \(y\)-distribution. It preserves the saved-root fiber because neither process uses \(Y\) beyond \(y\). An arbitrary prime sampler that consults additional private data would not have this guarantee.

## 4. Positive bounded pencils with adjacent protected values

The following elementary version of the barrier works for ANY rational \(A/b<m<a\), with \(b\ge1\), without \(a\ge2m\). Suppose a monic even-degree polynomial \(P\) obeys
\[
 P(m)=N>0,\quad P(a)=T>0,\quad P(A/b)\ge T/b^d,\quad\|P\|_\infty\le C.
\]
Put \(M_0=\max(2,|A|,b,m,a)\), \(D_0=d(d+1)C(M_0+1)^{d-1}\), and
\[
 \delta=\min\left(1,\frac{m-A/b}{4},\frac{a-m}{4},
                         \frac N{2D_0},\frac T{2b^dD_0}\right).
\]
The derivative bound makes \(P\) positive within distance \(\delta\) of each protected point \(A/b,m,a\). Away from these neighborhoods, on their full interval,
\[
 B_*=(X-m)^2(a-X)(bX-A)^2(1+X^2)^{(d-6)/2}
       \ge b^2\delta^5(1+X^2)^{(d-6)/2}.
\]
Also \(|P(X)|\le(d+1)C(1+X^2)^{d/2}\). Therefore any positive multiple \(\lambda\) of \(8q\) strictly greater than
\[
                    \frac{(d+1)C(1+M_0^2)^3}{b^2\delta^5}
                                                               \tag{9}
\]
makes \(P+\lambda B_*\) positive throughout \([A/b,a]\). It preserves all three values, the derivative at \(m\), and the specified local data. Its logarithmic coefficient cost is polynomial in the written inputs: the separations have only their supplied rational denominator costs. In the adjacent case \(b=1,a=m+1\), this is \(O(dL)\).

For the whole finite pencil, set \(C'=C+J_{\max}\|8q(X-m)(a-X)(bX-A)\|_1\) and replace \(C\) by \(C'\) THROUGHOUT the derivative bound \(D_0\), the definition of \(\delta\), and inequality (9). Recompute all three using this common bound, so the protected neighborhoods and final barrier hold uniformly over the entire parameter interval. The fixed positive base then handles every \(|J|\le J_{\max}\) with the SIMPLE cubic varying slope. All arguments of the norm-preserving parity selector remain valid: its three distinct simple finite poles and prime order \(p=d-3\) at infinity require only \(A/b<m<a\), not \(a\ge2m\). Derivatives at \(m\) vary and must again be tested per selected parameter.

With \(d=p+3\asymp(\log N/\log\log N)^{1/4}\) and polynomial \(\log J_{\max}\), the complete global-square list and readable sublist retain the quarter invoice. A readable global square gives \(Z=\xi(m)\), with \(Z^2=y\bmod N\), because \(a-m=1\). Conditional on such a public outcome, comparison with the actual saved \(Y\) factors with probability at least one half after perfect-power preprocessing.

The algebra proves no lower bound on nonempty readable support. Prime acquisition must be charged using its separately stated analytic theorem and exact law. What is removed here is the canonical fixed-\(t\) parity obstruction: the cofactor is deliberately square, and its CRT multiplier can be of numerical size \(O(N)\) for \(\ell=O(N)\), outside the subpower multiplier census. This does not establish the desired all-input factoring theorem.
