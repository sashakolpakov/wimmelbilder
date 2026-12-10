# Complete same-field child lists from root-lattice transvections

This note gives an exact finite candidate operation in one unchanged number field. A divisibility identity reduces complete independent-pair listing to a short integer-product inventory and univariate root isolation, including all heights and signs. At the small-degree parameters below, the operation costs at most the quarter-scale budget. An independent resultant bound checks the list. Neither argument proves that an independent qualifying pair exists, that either cofactor is smooth, or that a listed pair supplies a useful square relation.

## Inputs and the actual row transformation

Supply a monic irreducible polynomial \(f\in\mathbb Z[X]\) of degree \(d\ge3\), its homogeneous form \(F\), a certified prime \(q\), and a root \(r\bmod q\). Supply a primitive vector \(v=(A,b)\) in
\[
 \Lambda=\{(x,y)\in\mathbb Z^2:x\equiv ry\pmod q\}.
\]
Thus \(q\nmid b\). Write \(H_v=\max(1,|A|,|b|)\), and let \(\ell=(-b,A)\) be a row vector. For a written nonzero integer \(t\), define
\[
 T_t=I+t v\ell,\qquad \delta(w)=\ell w=\det(v,w).
 \tag{1}
\]
These are explicit integer matrices, with
\[
 \det T_t=1,\quad T_t^{-1}=I-t v\ell,\quad T_tv=v,
 \quad T_tw=w+t\delta(w)v.
 \tag{2}
\]
The identities follow from \(\ell v=0\). They prove that \(T_t\) preserves ambient primitivity and maps \(\Lambda\) bijectively to itself. Indeed \(\delta(w)\) is a multiple of \(q\) on \(\Lambda\), and in particular \(T_tw\equiv w\pmod q\).

Choose an integer vector \(u\) with \(\det(v,u)=1\), by the extended gcd algorithm. Then
\[
 B=[v,qu]
 \tag{3}
\]
is a basis of \(\Lambda\), of determinant \(q\): a vector written \(sv+zu\) belongs to \(\Lambda\) exactly when \(q\mid z\). All construction work is polynomial in the written lengths. No factorization of an additional ambient modulus is used.

Set \(F_t=F\circ T_t\). In \(K=\mathbb Q(\alpha)\), \(f(\alpha)=0\), put \(\gamma_w=w_1-w_2\alpha\). The physical identity is
\[
 \gamma_{T_tw}=\gamma_w+t\delta(w)\gamma_v,
 \qquad \operatorname{Norm}(\gamma_w)=F(w),\quad
 \operatorname{Norm}(\gamma_{T_tw})=F_t(w).
 \tag{4}
\]
Both elements are in this same field. The transformed binary form is a way to evaluate the second element, not a replacement field. The displayed relation is additive; it is not a squareclass relation.

## The main algorithm: a second factor of the inherited prime

For positive rational bounds \(X_1,X_2\), we seek all primitive integer \(w\in\Lambda\), up to a common sign, with \(\delta(w)\ne0\) and
\[
 |F(w)|\le qX_1,\qquad |F(T_tw)|\le qX_2.
\]
Define the homogeneous integer form of degree \(d-1\)
\[
 J_t(w)=\frac{F(w+t\delta(w)v)-F(w)}{t\delta(w)}.
\]
The quotient is a polynomial, including on the line \(\delta=0\): expand each monomial in the numerator by the binomial theorem and cancel its displayed common factor. Its value at \(v\) is \(dF(v)\ne0\). More generally \(J_t(sv)=dF(v)s^{d-1}\). For \(w\in\Lambda\), write \(w=sv+qzu\); reducing this polynomial identity modulo \(q\) proves \(q\mid J_t(w)\). This does not require simplicity of the root or an exact valuation of the old norm.

Write \(\delta(w)=qh\) and \(J_t(w)=qj\). The exact norm difference and its consequence are
\[
 F(T_tw)-F(w)=tq^2h j,\qquad
 |h j|\le K_0:=\left\lfloor\frac{X_1+X_2}{|t|q}\right\rfloor.
\]
Here \(h\ne0\). For \(j\ne0\), enumerate the signed integer pairs with \(1\le|h j|\le K_0\). There are \(O(K_0\log(2+K_0))\) such pairs: sum \(\lfloor K_0/k\rfloor\) over \(1\le k\le K_0\), with the four signs. For each pair, all corresponding lattice vectors have the unique shape
\[
 w=zv+qh u,\qquad z\in\mathbb Z.
\]
List every integer root of
\[
 J_t(zv+qh u)-qj=0.
\]
This is a nonzero degree-\(d-1\) polynomial with leading coefficient \(dF(v)\). Squarefree real-root isolation, followed by isolation to width less than \(1/2\) and exact testing of the at most two enclosed integers, gives the complete integer-root list in polynomial written bit work. Its Cauchy root bound has polynomial bit length; its numerical size is not enumerated. Filter the roots by ambient primitivity, the actual two norm bounds, and the chosen sign convention.

The branch \(j=0\) consists of the rational projective zeros of the nonzero homogeneous form \(J_t\), at most \(d-1\) directions. These can also be listed in polynomial bit work. In each dehomogenized chart, a reduced rational root has denominator at most the absolute leading coefficient. Isolate each real root to less than one sixteenth of the inverse square of that bound and list the continued-fraction convergents of a rational point in its isolating interval up to that denominator. Every rational root occurs, by the strict Legendre bound; exact polynomial evaluation removes false candidates. Handle a constant chart, zero roots and the point at infinity directly. Take the primitive representative of each direction and apply the same lattice, independence and norm tests. Larger multiples on a direction are not ambient-primitive and are not part of the target.

This proves a complete independent-pair algorithm with bit work
\[
 \bigl(1+K_0\log(2+K_0)\bigr)\operatorname{poly}(S),
\]
where \(S\) is the dense written input length, including the rational bounds. The integer pairs, polynomial coefficients, root-isolation precision and returned coordinates all have polynomial bit length in \(S\). Sorting removes duplicate sign representatives; expand both simultaneous signs if a subsequent predicate distinguishes them. There is no factorization of the ambient modulus, of a norm, or of a resultant in this algorithm.

In particular, if \(X_1=X_2=X<|t|q/2\), every independent qualifying pair lies in the \(j=0\) branch and has exactly equal integer norms. This is a support constraint, not a nonemptiness assertion. The congruence also shows that the two norms agree modulo \(tq^2\); consequently their valuation-one tests at \(q\) agree. Equal norms alone do not identify the remaining ideals or prove that their ratio is a global unit.

## An independent resultant bound and complete-list cross-check

The forms \(F,F_t\) are coprime over \(\mathbb Q\). To see this, use coordinates \(w=sv+zu\). The transformation in these coordinates is \((s,z)\mapsto(s+tz,z)\). Both degree-\(d\) forms are irreducible. If they had a common factor, they would be proportional. Their \(s^d\) coefficient is the same nonzero integer \(F(v)\), so the proportionality constant would be one. But after setting \(z=1\), translation by nonzero \(t\) changes the coefficient of \(s^{d-1}\) by \(dtF(v)\ne0\). This is a contradiction. Thus
\[
 R_t=\operatorname{Res}(F,F_t)\ne0.
 \tag{5}
\]
The nonvanishing of \(F(v)\) follows from irreducibility and \(d>1\), including the point at infinity for a monic form.

For positive rational \(X_1,X_2\), let \(\mathcal C_t\) contain the primitive integer vectors, up to a common sign, satisfying
\[
 w\in\Lambda,\qquad |F(w)|\le qX_1,\qquad |F_t(w)|\le qX_2.
 \tag{6}
\]
No height bound is imposed. There is a deterministic complete list of \(\mathcal C_t\), with
\[
 \#\mathcal C_t\le 2d-1+256\exp(1)\,\Xi_t,\qquad
 \Xi_t=(X_1X_2)^{1/d}q^{-1+2/d}|R_t|^{-1/d^2},
 \tag{7}
\]
and bit work \((1+2d+\Xi_t)\operatorname{poly}(S)\). This is the [global resultant count and complete two-form listing](semiprime-recovery-2026-12-01/projective-resultant-count-and-complete-listing-2026-12-05.md), applied to \(F,F_t\), the actual index-\(q\) basis (3), and bounds \(qX_1,qX_2\). Ambient primitivity is checked by gcd after its lattice-primitive list. Its two projective charts cover both axes, negative coordinates and every denominator; no positive-cone restriction or uncharged numerical height search is introduced. This provides a second complete algorithm, and a cardinality bound also applicable to the main algorithm's independently filtered subset.

There is an equivalent coefficient-level check of the powers of \(q\). Both \(F(BZ)\) and \(F_t(BZ)\) have every coefficient divisible by \(q\), because modulo \(q\) they are \(F(v)Z_1^d=0\). Dividing both pulled forms by \(q\) produces integral forms of bounds \(X_1,X_2\) and resultant
\[
 q^{d^2-2d}R_t.
 \tag{8}
\]
The unrestricted integer-lattice formula then gives exactly (7). Both prescribed divisions are charged; there is only one index-\(q\) root lattice.

If \(C\) bounds the coefficients of \(F\), then
\[
 \|F_t\|_\infty\le(d+1)C\bigl(2+2|t|H_v^2\bigr)^d.
 \tag{9}
\]
Substitution, the Sylvester determinant, the basis (3) and all final tests therefore have polynomial bit complexity in \(S\). The listing theorem obtains its own binary height cutoff from the Sylvester adjugate and uses algebraic sublevel intervals and exact rational listing. We do not enumerate that cutoff or factor the resultant.

Additional explicit tests can remove \(\delta(w)=0\), or require
\[
 v_q(F(w))=v_q(F_t(w))=1.
 \tag{10}
\]
The latter tests use reductions modulo \(q^2\), not complete norm factorizations. A zero value cannot occur at a nonzero rational vector for these irreducible forms. With \(\delta(w)\ne0\), the two returned vectors are independent, since
\[
 \det(w,T_tw)=-t\delta(w)^2\ne0,
 \qquad |\det(w,T_tw)|\ge |t|q^2.
 \tag{11}
\]
All filters act on the finite exact list. The algorithm can report EMPTY or draw uniformly from any nonempty filtered list with the same work bound. It does not reject repeatedly until a nonempty list appears.

## Actual same-field ideal cancellation and modular readout

Suppose additionally \(f'(r)\not\equiv0\pmod q\), and let \(\mathcal O=\mathbb Z[\alpha]\). The ideal \(\mathfrak q=(q,\alpha-r)\) has norm \(q\) and is invertible in this order. In fact, for an integer representative of \(r\), write \(g(X)=(f(X)-f(r))/(X-r)\) and \(J=(q,g(\alpha))\). The identity \((\alpha-r)g(\alpha)=-f(r)\) gives \(\mathfrak qJ\subseteq q\mathcal O\). Also \((q,\alpha-r,g(\alpha))=\mathcal O\), since \(g(r)=f'(r)\) is a unit modulo \(q\); multiplying this equality by \(q\) gives the reverse inclusion. Thus \(\mathfrak q^{-1}=J/q\), with an explicit polynomial-bit HNF representation.

For each row passing (10), the actual cofactor ideals
\[
 I_w=(\gamma_w)\mathfrak q^{-1},\qquad
 I_{T_tw}=(\gamma_{T_tw})\mathfrak q^{-1}
 \tag{12}
\]
are integral and invertible, with norms \(|F(w)|/q\) and \(|F_t(w)|/q\). The principal ratio satisfies
\[
 (\gamma_{T_tw}/\gamma_w)=I_{T_tw}I_w^{-1}
 \tag{13}
\]
in the same order and field. The valuation-one tests in (10) exclude any residual ideal above \(q\) in either cofactor. These ideal operations do not require the other rational prime factors of the norms. Factoring those norms, resolving their actual prime-ideal labels and proving smoothness retain their own costs.

If an ambient modulus \(N\) and integer \(m\) with \(f(m)\equiv0\pmod N\) are also supplied, the original ring map \(\alpha\mapsto m\) is unchanged. Every listed linear element has its literal image \(w_1-w_2m\). A ratio can be evaluated when its denominator image is a unit; a proper gcd is a verified factor exit, while a whole-\(N\) gcd is not an inverse. All row transformations use public data. No new independent private square root is assigned to a transformed row, and (13) alone does not prove a useful final factor readout.

## The small-degree cost and its remaining support question

For the numerical specialization put
\[
 L=\log N,\quad Q=L^{1/4}(\log L)^{3/4},\quad
 d\asymp(L/\log L)^{1/4},\quad m=\lceil N^{1/d}\rceil.
\]
Supply such an \(F\) with coefficient height at most \(m^2\exp(O(Q))\), \(H_v\le L^{O(1)}\), and all other descriptions of polynomial bit length in \(L\). Assume
\[
 \log q=\log m+O(Q),\qquad X_i\le m\exp(O(Q)).
 \tag{14}
\]
Only supplied-input assertions are made; (14) is not an acquisition theorem for the field or its parent. The main algorithm has \(K_0\le\exp(O(Q))\), hence costs \(\exp(O(Q))\). In this range the independent resultant algorithm is stronger: since \(R_t\) is a nonzero integer, (7) gives
\[
 \log\Xi_t\le(-1+4/d)\log m+O(Q)<0
 \tag{15}
\]
for all sufficiently large \(N\). Indeed \(\log m\asymp L/d\) dominates \(Q\). Consequently each written transvection has a complete \(O(d)\)-size candidate list in polynomial bit work in its written description. A written family of at most \(\exp(O(Q))\) nonzero \(t\)'s, each of polynomial bit length, is processed in \(\exp(O(Q))\) total work. Duplicate rows or pairs can be removed by their canonical integer representatives at that same cost. Small bounded inputs can be handled separately. No numerical enumeration of all \(t\) in a binary interval is implicit.

The operation is distinct from [constructing another monic field with two values](monic-radix-replacement-fields-with-two-prescribed-values.md): here \(F\), its ring map and every old identity stay fixed. It is also distinct from the [monic bounded-carry bank](small-degree-radix-banks-and-complete-two-form-lists.md), which compares varying forms rather than linear elements in one field. The old direction is fixed by every \(T_t\); when its norm fits the cap, it is an automatically present candidate that must be removed for independent continuation. No theorem above forces any candidate to survive that removal, the exact-valuation filters, or later smoothness requirements. A lower bound for useful independent support under an acquired field law, with full ideal/unit and saved-root accounting, is still required for the all-input \(L_N[1/4,O(1)]\) goal.
