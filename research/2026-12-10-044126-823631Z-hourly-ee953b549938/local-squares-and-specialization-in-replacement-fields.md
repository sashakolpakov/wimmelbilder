# Forcing one local square in a replacement field

This note gives an actual replacement-field source whose two distinguished elements have a square ratio at the inherited odd-prime embedding. It also gives a deterministic specialization repair if a global square is subsequently found. Local nonemptiness is not global nonemptiness: an explicit real-sign test makes the entire canonical family fail the global square predicate in a stated range.

The construction extends the [monic two-value source](monic-radix-replacement-fields-with-two-prescribed-values.md), 9904 bytes, SHA-256 047a9923327a5ce4cebfc47d21b50f8378fa1ed130200ee4f17edf761c080e42, and uses the [finite-support conditional compiler](finite-support-conditioning-and-squareclass-tests-for-replacement-fields.md), 13726 bytes, SHA-256 97c62ed0ff41a7dd68606c45afb9acf956f60cbb1fdb98d331fa665e4d3739a9. The local repair and real-sign check were derived jointly with ROOT and checked symbolically; no arithmetic experiments are used.

## 1. Retained data and the new derivative choice

Supply odd \(N>1\), \(d\ge3\), \(m\ge2\), \(N<m^d\), a known odd prime \(q\nmid N\), and a primitive row \((A,b)\) with \(q\nmid b\). Retain the source's deterministic choices of \(a,t\), satisfying
\[
 a\ge2m,\quad s=a-m\text{ odd},\quad q\nmid s,\quad
 v_q(A-ab)=1,\quad s\le t<5s,\quad t\text{ odd},\quad
 q\nmid t,\quad qt\equiv N\pmod s.                         \tag{1}
\]
The ordinary choice has \(a=O(m+q)\). The compiler's square-denominator variant, with its additional eligibility input, has \(s=c^2\) and \(a=O(m+q^2)\). Neither eligibility nor the parent row is drawn by this note.

For each monic irreducible binary polynomial \(h\) of degree \(d\), use the original radix interpolation and binary coefficient lift to obtain
\[
 F^{(1)}=F_0+(X-m)H+(X-m)(X-a)K_0,\quad
 F^{(1)}(m)=N,\quad F^{(1)}(a)=qt,\quad F^{(1)}\bmod2=h.    \tag{2}
\]
Here \(F_0\) is the monic radix polynomial, the lower radix-\(a\) digits of \(H\) are in \(0,\ldots,a-1\), its top coefficient is the signed final quotient, and the coefficients of \(K_0\) are in \(\{0,1\}\). All these choices are deterministic once \(h\) and the public parent are fixed.

Put \(k=(A-ab)/q\), a unit modulo \(q\). For \(q\ge5\), choose the least \(z\in\{1,2\}\) for which \(z^2\not\equiv b\pmod q\). Such a choice always exists, because \(1\ne4\pmod q\). Set
\[
 D\equiv \frac{t(z^2-b)}{k}\pmod q,\qquad
 u_0\equiv\frac{D-F^{(1)\prime}(a)}{2s}\pmod q,\quad
 0\le u_0<q,
\]
\[
                    F=F^{(1)}+2u_0(X-m)(X-a).             \tag{3}
\]
Thus \(D\ne0\), \(F'(a)\equiv D\pmod q\), and
\[
 F(m)=N,\quad F(a)=qt,\quad F\bmod2=h,\qquad
 \frac{F(A,b)}q\equiv b^{d-1}(bt+kD)
                       =b^{d-1}tz^2\not\equiv0\pmod q.   \tag{4}
\]
In particular \(F\) is monic irreducible, the root \(a\bmod q\) is simple, and both displayed norms have exact \(q\)-valuation one. Every irreducible \(h\) succeeds in this local construction.

For \(q=3\), the same prescription is possible exactly when \(b\equiv2\pmod3\): use \(z=1\). If \(b\equiv1\pmod3\), requiring a nonzero square residue would force \(D=0\), contrary to the simple-root condition. This is the exact scope of this local derivative prescription, not a statement about every possible relation pool.

## 2. The acquired square is genuinely \(q\)-adic

Let \(K=\mathbb Q(\alpha)\), \(F(\alpha)=0\), and
\[
 \eta=\frac{A-b\alpha}{a-\alpha}.
\]
The simple root gives a degree-one embedding \(K\hookrightarrow\mathbb Q_q\), with root \(\alpha_q\equiv a\pmod q\). Taylor expansion yields
\[
 a-\alpha_q\equiv qt/D\pmod{q^2},\qquad
 \eta_q\bmod q=b+kD/t=z^2.                                \tag{5}
\]
Both numerator and denominator in the ratio have valuation one, so \(\eta_q\) is a unit. Since \(q\) is odd and \(z\ne0\pmod q\), Hensel lifting of \(Y^2-\eta_q\) gives an actual square root in \(\mathbb Q_q\). It is the unique root congruent to the chosen \(z\).

This is also an effective finite-precision operation. Lift the simple root of \(F\) one extra \(q\)-adic digit beyond the requested ratio precision, evaluate the ratio after its known factor of \(q\) is canceled, and apply the ordinary Newton/Hensel square-root iteration. Precision \(q^e\) costs polynomial bit work in \(e,\log q\) and the written polynomial size. No factorization of either integer norm, unknown-prime label, or conditioning on a rare local event is used. A square in this one completion does not assert \(\eta\in K^{\times2}\).

## 3. A deterministic derivative gate for modular readout

The local construction can additionally enforce that \(F'(m)\) is a unit modulo \(N\), or return a proper factor. This optional operation requires \(\gcd(s,N)=1\); a proper gcd with \(s\) is already a factor, while a whole-\(N\) gcd does not authorize this gate.

First use \(u_0\) in (3). If \(\gcd(F'(m),N)=1\), keep it. If the gcd is proper, return it. If the gcd is \(N\), replace \(u_0\) by \(u=u_0+q\). This changes the derivative at \(m\) by
\[
                         -2qs,                           \tag{6}
\]
which is a unit modulo odd \(N\). The new derivative is therefore a unit. This choice preserves the two values, reduction modulo two, prescribed derivative modulo \(q\), and all of (4)–(5). It also keeps \(0\le u<2q\). Any factor exit is verifiable; incidental factor discovery is not reinterpreted as a new field sample.

Here is a concrete denominator repair for a global square returned by the compiler. Put \(T=qt\) and
\[
 G(X)=\frac{F(X)-T}{X-a},\qquad
 \eta=\frac{(A-b\alpha)G(\alpha)}{T}.
\]
Suppose exact field arithmetic has found \(\xi^2=\eta\). Then \(\beta=T\xi\) is an algebraic integer, since
\[
                  \beta^2=T(A-b\alpha)G(\alpha)\in\mathbb Z[\alpha].
\]
For completeness, a direct trace identity supplies the needed power-basis representation:
\[
 P(X)=\operatorname{Tr}_{K/\mathbb Q}
       \left(\beta\,\frac{F(X)-F(\alpha)}{X-\alpha}\right)
       \in\mathbb Z[X],\qquad
 P(\alpha)=F'(\alpha)\beta,\quad \deg P<d.                 \tag{7}
\]
The coefficients inside the trace are algebraic integers, hence their traces are integers. At any conjugate \(\alpha_j\), every trace summand except the \(j\)-th vanishes; the surviving divided difference is \(F'(\alpha_j)\). This proves the last identity. Computing the traces uses polynomial-bit rational power-basis arithmetic; the compiler already supplies a polynomial-bit \(\xi\). No maximal-order computation or integer factorization of a discriminant is needed.

If \(\gcd(T,N)=1\), formula (7) gives the acquired specialization
\[
                       \xi(m)=\frac{P(m)}{T F'(m)}\pmod N. \tag{8}
\]
A proper gcd with \(T\) is another factor exit. A whole-\(N\) gcd remains explicitly ineligible; it cannot occur if \(0<t<N\), because \(q\nmid N\). At the asymptotic scales below, \(t=O(m^2)<N\). Thus arbitrary denominators in a returned field square root no longer create an additional unexplained specialization step on the stated unit branch.

For the calibrated \(s=c^2\), a separately supplied saved root \(Y^2\equiv A-bm\pmod N\), with unit square, can be compared with \(cP(m)/(T F'(m))\) by the two usual gcds. The derivative gate does not acquire that saved root, its private distribution, or a nontrivial comparison outcome.

## 4. Exact source law and size invoice

Uniform irreducible \(h\), followed by the deterministic prescriptions above, defines a NEW explicit source. It is not the old three-choice \(u\in\{0,1,2\}\) law conditioned on local squareness. The map to every returned polynomial is injective because \(F\bmod2=h\). The optional derivative gate merely adds a deterministic public factor-or-field branch.

The base interpolation has coefficients \(O(m(q+a))\); the binary lift adds \(O(ma+m+a+1)\), and (3), with the optional repair, adds at most \(4q(ma+m+a+1)\). Hence
\[
                         \|F\|_\infty=O(qma).             \tag{9}
\]
For \(q=O(m)\), ordinary \(a=O(m)\) gives \(O(m^3)\); calibrated \(a=O(m^2)\) gives \(O(m^4)\). The work per \(h\), including every gcd and derivative gate, is polynomial in the written input length. For old-row height \(H_v=\max(2,|A|,|b|)\),
\[
 \log |F(A,b)|=O(\log(qma)+d\log H_v+\log d).             \tag{10}
\]
At \(d\asymp(\log N/\log\log N)^{1/4}\), \(m\asymp N^{1/d}\), \(q=O(m)\), and \(H_v=\operatorname{poly}(\log N)\), this remains
\(O((\log N)/d+d\log\log N)\). Norm factorization is a separate operation; the conditional inner-\(L[1/3]\) invoice in the earlier sources is not made unconditional here.

Enumerating every binary \(h\) and applying exact global square tests therefore still costs \(2^d\operatorname{poly}(S)\). One may return EMPTY, a discovered factor, or the uniform member of a nonempty public predicate fiber, exactly as in the compiler. Conditional on a fixed public parent, a fresh \(h\) and a predicate independent of unreported saved-root data preserve that inherited private fiber. Conditioning on actual gcd-with-saved-root success is not such a predicate. Choosing an eligible parent, embedding a generic saved square in a short row, and acquiring useful global support remain separate tasks.

## 5. Two remaining obstructions, with exact scope

First, the binary irreducibility gives an unramified degree-\(d\) extension at two. Assume \(b\) is odd and \(A-ab\) is even. Then \(\eta\bmod2=1\). A square root must itself reduce to one, so a square must satisfy \(\eta\equiv1\pmod4\). Write \(A-ab=2k_2\). Multiplying that necessary congruence by \(a-\alpha\) and dividing by two gives
\[
       \frac{b-1}{2}(a-\alpha)+k_2=0
                  \quad\text{in }\mathbb F_{2^d}.         \tag{11}
\]
Since \(d\ge3\), the image of \(\alpha\) is not in \(\mathbb F_2\). Both scalar coefficients in (11) must vanish. Thus
\[
                         b\equiv1\pmod4,\qquad A\equiv a\pmod4
\]
are necessary in this case. They are not asserted sufficient for a two-adic or global square.

Second, the canonical nonnegative lifts have an explicit real-sign EMPTY range. Suppose additionally
\[
 a\ge8m,\qquad 5q<a^{d-2},\qquad b>0,\qquad A/b\le m.      \tag{12}
\]
These conditions can hold for the square-denominator calibration; no assertion is made that they hold for every parent.

The coefficient of \(X^{d-1}\) in \(F_0\) is nonpositive and at least \(-m\), while its other nonleading coefficients are between zero and \(m-1\). In the radix interpolation,
\[
 \frac{qt-F_0(a)}{a-m}<5q-a^{d-1}.
\]
The top radix coefficient of \(H\), namely the floor of this quantity divided by \(a^{d-2}\), is at most \(-a\) by (12). The lower digits are at most \(a-1\). At \(x=2m\ge4\),
\[
 H(x)\le\left(-a+\frac{a-1}{x-1}\right)x^{d-2}
       \le-\frac{2a}{3}x^{d-2},
\]
\[
 F_0(x)\le\left(x^2+\frac{mx}{x-1}\right)x^{d-2}
       \le\frac{14m^2}{3}x^{d-2}.
\]
Consequently \(F_0(2m)+mH(2m)<0\). Each canonical correction
\((x-m)(x-a)K_0(x)\) and \(2u(x-m)(x-a)\) is nonpositive at \(x=2m\), since \(K_0\) has nonnegative coefficients and \(u\ge0\), including after the derivative gate. Thus \(F(2m)<0<F(m)\). A real root \(\alpha_0\in(m,2m)\) gives a real embedding of \(K\), and at that embedding
\[
                 \eta(\alpha_0)=\frac{A-b\alpha_0}{a-\alpha_0}<0.
\]
Therefore \(\eta\) is not a global square for ANY irreducible \(h\) in this canonical family, despite its guaranteed square at the inherited odd-prime embedding.

This last argument uses the actual signed top radix coefficient and nonnegative subsequent lifts. Additional signed lifts of numerical size \(O(m)\) are outside this argument and may evade its sign inequality; at \(q=O(m)\) they cost only a constant-factor increase in logarithmic coefficient height. No useful global-square supplier follows from that possibility. The acquired results are local-square sampling, explicit specialization when a global square exists, and an exact support check. They do not close the all-input \(L_N[1/4,O(1)]\) objective.
