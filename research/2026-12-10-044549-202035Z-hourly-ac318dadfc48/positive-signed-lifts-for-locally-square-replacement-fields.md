# A positive signed lift on an eligible replacement family

This deterministic lift removes the particular real and dyadic obstructions on explicitly eligible parents. It does not force a global square or useful saved-root comparison.

Use the [local-square constructor](local-squares-and-specialization-in-replacement-fields.md) with even degree \(d\ge4\), \(b>0\), \(A/b\le m\), \(a\ge2m\), \(s=a-m\), and its actual polynomial \(F\). Retain
\[
 F(m)=N>0,\quad F(a)=qt>0,\quad F\bmod2=h,\quad
 F'(a)=D\ne0\bmod q,\quad v_q(F(A,b))=1.
\]
Here \(h\) is irreducible of degree \(d\), and the unit ratio \(\eta=(A-b\alpha)/(a-\alpha)\) is already square at the specified degree-one \(q\)-adic embedding. Any optional derivative-at-\(m\) gate has already been applied. Require the additional public congruences
\[
                         b\equiv1\pmod8,\qquad A\equiv a\pmod8.       \tag{1}
\]
For \(a=m+c^2\) with odd \(c\), the latter is \(A\equiv m+1\pmod8\). Its occurrence under an inherited parent law is not asserted. Fix a public integer \(C\ge1\) bounding all coefficients of \(F\), uniformly over \(h\); the existing \(O(qma)\) bound suffices.

## The actual signed lift

Set
\[
 P(X)=(1+X^2)^{(d-4)/2},\quad B(X)=(X-m)^2(a-X)P(X),\quad
 M_0=\max(a,|A|).
\]
Then \(\deg B=d-1\) and
\[
                   \|B\|_1\le(m+1)^2(a+1)2^{(d-4)/2}.     \tag{2}
\]
Compute
\[
 D_m=d(d+1)C(m+1)^{d-1},\quad \delta=\min(1,N/(2D_m)),
\]
\[
 L_a=2^{d-2}d(d+1)C\,a^3/s^2,\qquad
 L_0=2(d+1)C(1+M_0^2)^2/(\delta^2s).                     \tag{3}
\]
Choose the least positive multiple \(\lambda\) of \(8q\) strictly exceeding \(\max(L_a,L_0)\), and output
\[
                              \widetilde F=F+\lambda B.  \tag{4}
\]
No point search or numerical iteration through \(\lambda\) is used.

On \([A/b,a]\), \(B\ge0\). If \(|x-m|\le\delta\), then \(|F'(y)|\le D_m\) on \([m-1,m+1]\) gives \(F(x)\ge N/2>0\). If \(x\ge(a+m)/2\), write \(D_a=d(d+1)Ca^{d-1}\); then
\[
 F(x)\ge F(a)-D_a(a-x),\qquad
 B(x)\ge(s^2/4)(a-x)(a/2)^{d-4}.
\]
The bound \(\lambda>L_a\) makes their sum positive, also at \(a\). At all remaining points, \(a-x\ge s/2\) and \(|x-m|>\delta\). With \(w=\sqrt{1+x^2}\), the integer \(b\ge1\) gives \(|x|\le M_0\), and
\[
 |F(x)|\le(d+1)Cw^d,\quad B(x)\ge\delta^2(s/2)w^{d-4},\quad
 |F(x)|/B(x)\le L_0<\lambda.
\]
Therefore \(\widetilde F\) is strictly positive throughout this interval. Its monicity and irreducibility modulo two survive. Every real root \(\alpha_j\) lies outside the interval, so
\[
 \frac{A-b\alpha_j}{a-\alpha_j}
                 =b\,\frac{\alpha_j-A/b}{\alpha_j-a}>0.   \tag{5}
\]
The ratio is thus square at every real embedding, and automatically at complex embeddings.

## Preserved local data

The identities \(B(m)=B'(m)=B(a)=0\) retain both exact values and the derivative at \(m\). Since \(8q\mid\lambda\), reduction modulo eight and the derivative modulo \(q\) at \(a\) are retained. The old Taylor calculation therefore retains both exact \(q\)-valuations and the prescribed \(q\)-adic square residue. Explicitly, the degree-\(d\) homogenization of \(B\), evaluated at \((A,b)\), contains the factor \(ab-A\), so the added old-row norm \(\lambda B(A,b)\) is divisible by \(q^2\). A previously obtained unit derivative at \(m\) remains a unit.

At two, irreducible \(h\) defines an unramified degree-\(d\) local field, and \(a-\alpha\) is a unit. The new field satisfies, by (1),
\[
                    \eta=b+(A-ab)/(a-\alpha)\equiv1\pmod8.
\]
For \(Y^2-\eta\), the value at one has valuation at least three, whereas its derivative has valuation one. Hensel's strict inequality gives a genuine square root in this local field. Inverting \(a-\alpha\) and lifting in the polynomial quotient modulo \(2^e\) acquire any finite precision with polynomial bit work. This concerns the NEW field of \(\widetilde F\), not an identification with the former field.

## Full size and law invoice

Assume \(m=\lceil N^{1/d}\rceil\), \(N<m^d\), and \(m\ge4d\). Since \(N>(m-1)^d\) and \((m+1)^{d-1}/(m-1)^d\le4/m\),
\[
                    \delta^{-1}\le\max(1,8d(d+1)C/m).
\]
Equations (2)–(4) consequently give
\[
 \log(1+\lambda),\ \log(1+\|\widetilde F\|_\infty)
 =O\bigl(d+\log C+\log q+\log a+\log m+
                              \log(2+|A|)+\log d\bigr).  \tag{6}
\]
Fixed powers of \(C\) arising from \(\delta^{-2}\) are absorbed in the constant. All intermediate rational numbers and powers have polynomial written bit length.

At \(d\asymp(\log N/\log\log N)^{1/4}\), \(q=O(m)\), \(a=O(m^2)\), \(C=O(m^4)\), and polynomial-height old row, (6) is \(O(\log m)\). The old-row norm retains logarithm \(O(\log m+d\log\log N)\). The construction takes polynomial bit work per binary \(h\), and exhaustive support enumeration is still \(2^d\operatorname{poly}(S)\).

Using the same public coefficient bound \(C\) for every \(h\) makes \(\lambda\) common to the entire family. The map \(h\mapsto\widetilde F\) stays injective modulo two, giving an exactly specified uniform-\(h\) source and the same [finite conditional compiler](finite-support-conditioning-and-squareclass-tests-for-replacement-fields.md). This is not the old field law conditioned on local or real squareness. Only the fixed public parent and fresh \(h\) are used, so any established conditional private-parent law is preserved; no new independent saved-root law is created.

The acquired output is square at every Archimedean embedding, at two, and at the designated odd-prime embedding. Other finite primes, cofactor ideal parity, unit squareclasses, nonempty global-square support, and useful modular root incidence remain unproved.
