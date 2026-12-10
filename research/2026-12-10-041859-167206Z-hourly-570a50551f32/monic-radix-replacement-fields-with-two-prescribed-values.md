# A monic radix replacement field with two values and inherited q-incidence

This note gives the explicit \(O(m^2)\) coefficient bound at \(m\asymp N^{1/d}\), monicity, and exact inherited-prime incidence. General two-point coefficient fibers are already supplied by [planted-two-smooth-values](https://github.com/sashakolpakov/wimmelbilder/blob/88d313813c0761e7130b72c64f8c4c4f5fd9a0fc/notes/planted-two-smooth-values.md). [Prescribed-norm seed families](https://github.com/sashakolpakov/wimmelbilder/blob/88d313813c0761e7130b72c64f8c4c4f5fd9a0fc/notes/prescribed-norm-seed-family.md) and the [paired dyadic source](semiprime-recovery-2026-12-01/paired-planted-dyadic-squareclass-source-law.md) distinguish acquired norm data from a useful global relation. This construction replaces the field; it is not a child in a fixed original pair.

## 1. Inputs and the necessary compatibility gate

Supply odd \(N>1\), integers \(d\ge3,m\ge2\) with \(N<m^d\), an odd prime \(q\nmid N\), a residue \(r\bmod q\), and a primitive old row \(v=(A,b)\), satisfying
\[
 r\not\equiv m\pmod q,\qquad q\nmid b,\qquad A\equiv rb\pmod q.
 \tag{1}
\]
The intended regime is \(q=O(m)\). The exact algorithm in fact has coefficient bound \(O(m(m+q))\).

The first condition is necessary: \(a\equiv r\equiv m\pmod q\), \(F(m)=N\), and \(q\mid F(a)\) would imply \(q\mid N\). If the old field has the EXACT value \(F_{\rm old}(m)=N\), its inherited root satisfies this condition automatically. An old ambient value known only modulo \(N\) can have an extra integer cofactor divisible by \(q\), so that version needs the explicit gate.

Write \(N=\sum_{i=0}^{d-1}\nu_i m^i\), \(0\le\nu_i<m\), and set
\[
 F_0(X)=X^d+(\nu_{d-1}-m)X^{d-1}
                  +\sum_{i=0}^{d-2}\nu_iX^i.
 \tag{2}
\]
It is monic, \(F_0(m)=N\), and its nonleading coefficients have absolute value at most \(m\).

## 2. Choosing the new row and the prescribed cofactor

Choose the least \(a_0\ge2m\) with \(a_0\equiv r\pmod q\) and \(a_0-m\) odd. This progression has step \(2q\), so \(a_0<2m+2q\). If \(q^2\mid A-a_0b\), put \(a=a_0+2q\); otherwise put \(a=a_0\). Then
\[
 2m\le a<2m+4q,\quad s:=a-m\ge m,\quad
 s\text{ odd},\quad \gcd(q,s)=1,\quad v_q(A-ab)=1.
 \tag{3}
\]
In the replacement case \((A-ab)/q\equiv-2b\not\equiv0\pmod q\). Thus \((a,1)\) is independent of \(v\).

Compute \(t_0\equiv Nq^{-1}\pmod s\), \(0\le t_0<s\). Among \(t=t_0+js\), \(j=1,2,3,4\), choose one odd and not divisible by \(q\). Exactly two choices are odd; their difference \(2s\) is a unit modulo \(q\), so at least one is not divisible by \(q\). Thus
\[
 s\le t<5s,\quad qt\equiv N\pmod s,\quad
 t\text{ odd},\quad q\nmid t.
 \tag{4}
\]
For \(q=O(m)\), both \(a\) and \(t\) are \(\Theta(m)\). No factorization is used in these choices.

## 3. Radix interpolation with the actual coefficient bound

The integer
\[
 z=(qt-F_0(a))/s
 \tag{5}
\]
exists because polynomial evaluation gives \(F_0(a)\equiv N\pmod s\). Expand \(z\) in radix \(a\) through degree \(d-2\): use Euclidean digits \(0,\ldots,a-1\) in the first \(d-2\) positions and leave the final quotient as a signed coefficient. This produces \(H\in\mathbb Z[X]\), \(\deg H\le d-2\), with \(H(a)=z\).

Since \(a\ge2m\), \(|F_0(a)|\le a^d+m\sum_{i<d}a^i\le2a^d\). Since \(a/s\le2\) and \(qt/s<5q\), the final radix coefficient has absolute value at most
\[
 |z|/a^{d-2}+1\le5q+2a^2/s+1\le5q+4a+1.
 \tag{6}
\]
Thus every coefficient of \(H\) is bounded by \(B_H=5q+4a+2\). The polynomial
\[
 F^{(0)}=F_0+(X-m)H
 \tag{7}
\]
is monic of degree \(d\), with \(F^{(0)}(m)=N\), \(F^{(0)}(a)=qt\), and coefficient bound \(m+(m+1)B_H\). This is ordinary base expansion, not a numerical coefficient search. All intermediate integers have \(O(\log(qt)+d\log a)\) bits.

## 4. Irreducibility and exact valuations at q

Acquire a monic irreducible degree-\(d\) polynomial \(h\) over \(\mathbb F_2\) by uniform sampling and finite-field irreducibility tests. The count of monic irreducibles gives expected \(O(d)\) trials, with polynomial bit work. Every irreducible of degree at least two satisfies \(h(0)=h(1)=1\).

The residues \(m,a\) modulo two are distinct, while \(N,qt\) are odd. Hence
\[
 K_0=\frac{h-F^{(0)}}{(X-m)(X-a)}\quad\text{in }\mathbb F_2[X]
 \tag{8}
\]
has degree at most \(d-3\). Lift its coefficients to \(0,1\), and put
\[
 F^{(1)}=F^{(0)}+(X-m)(X-a)K_0.
 \tag{9}
\]
Both exact integer values and monicity are retained; the reduction is \(h\). The coefficient increase is at most \(ma+m+a+1\).

For \(u\in\{0,1,2\}\), set
\[
 F=F^{(1)}+2u(X-m)(X-a).
 \tag{10}
\]
Its derivative at \(a\) changes by \(2su\pmod q\), so at most one residue \(u\bmod q\) makes \(F'(a)=0\pmod q\). Homogenize \(F\) to degree \(d\), and put \(k=(A-ab)/q\), a unit modulo \(q\). Taylor expansion modulo \(q^2\), with \(b\) inverted, gives
\[
 F(A,b)/q\equiv b^{d-1}\bigl(bt+kF'(a)\bigr)\pmod q.
 \tag{11}
\]
Its slope in \(u\) is \(2skb^{d-1}\ne0\). The forbidden derivative value zero makes (11) equal \(b^dt\ne0\), so the two forbidden residues are distinct. At least one of \(0,1,2\) avoids both, including when \(q=3\).

The final form is monic and irreducible over \(\mathbb Q\), and
\[
 F(m)=N,\quad F(a)=qt,\quad F'(a)\not\equiv0\pmod q,\quad
 v_q(F(A,b))=v_q(F(a))=1.
 \tag{12}
\]
Its coefficients satisfy the explicit bound
\[
 C_F\le m+(m+1)(5q+4a+2)+5(ma+m+a+1)
      =O(m(m+q)).
 \tag{13}
\]
For fixed \(q/m=O(1)\), this is \(O(m^2)\). Expected construction work is polynomial in
\(d,\log N,\log m,\log q,\log(|A|+|b|+2)\). The exact output law is the pushforward of this algorithm's irreducible-mod-two choice; it is not asserted to be the primary paper's conditional coefficient law.

## 5. A genuine principal-ideal relation inside the NEW field

Let \(K=\mathbb Q[X]/(F)\), let \(\alpha\) be the image of \(X\), and let \(\mathcal O=\mathbb Z[\alpha]\). Put
\[
 \mathfrak q=(q,\alpha-a),\qquad
 \gamma_a=a-\alpha,\qquad\gamma_v=A-b\alpha.
\]
The ideal \(\mathfrak q\) has norm \(q\), and its displayed root is simple. Both elements belong to this SAME ideal of this SAME order. Their determinant norms are \(qt\) and \(F(A,b)\), with exact \(q\)-valuation one.

The ideal arithmetic is acquired without factoring either cofactor. Write
\[
 G(X)=\frac{F(X)-qt}{X-a}\in\mathbb Z[X],\qquad
 \mathfrak j=(q,G(\alpha)).
\]
Then \(\mathfrak q\mathfrak j=q\mathcal O\). All product generators lie in \(q\mathcal O\), and the two generators \(q^2\) and \((\alpha-a)G(\alpha)=-qt\), with \(\gcd(q,t)=1\), generate \(q\). Thus \(\mathfrak q^{-1}=\mathfrak j/q\). Polynomial-time HNF gives the integral cofactor ideals
\[
 I_v=(\gamma_v)\mathfrak q^{-1},\quad
 I_a=(\gamma_a)\mathfrak q^{-1},\quad
 \mathrm N(I_v)=|F(A,b)|/q,\quad \mathrm N(I_a)=t.
 \tag{14}
\]
The explicit fractional field element supplies the principal relation
\[
 \left(\gamma_v/\gamma_a\right)=I_v I_a^{-1}.
 \tag{15}
\]
It cancels the \(q\)-ideal inside the replacement field. Decomposing the cofactor ideals into prime ideals additionally requires the integer norm factorizations and the relevant polynomial factorizations; those are not hidden in the HNF operation.

Evaluation \(\alpha\mapsto m\pmod N\) is a ring map. When \(s=a-m\) and \(A-bm\) are units modulo \(N\), the image of (15)'s generator is
\[
 (A-bm)s^{-1}\pmod N.
 \tag{16}
\]
Gcd tests check the units. A proper gcd is a factor exit; a full gcd is not a proper factor and does not authorize inversion. In the intended asymptotic small-row regime these quantities are nonzero and smaller in absolute value than \(N\), excluding full-gcd failure; otherwise their actual status remains explicit.

## 6. What was not transferred from the old field

The old ideal \((q,\alpha_{\rm old}-r)\) and the new \(\mathfrak q\) lie in different fields. A shared residue field and root value do not identify their ideal classes or unit square classes. The constructor retains the old row's \(q\)-root, not its old integer norm \(F_{\rm old}(A,b)\); it supplies a different newly bounded value \(F(A,b)\).

If both fields evaluate their roots to the same \(m\bmod N\), their old-row elements have the same public residue \(A-bm\). This is a literal cross-field congruence and can be recorded with both fields' actual ideal and unit coordinates. It is not a principalizer identifying the two \(q\)-ideals, and does not delete the replacement field's cofactor ideals or unit coordinates. Relation (15) is a genuine principal relation, but only between elements inside the replacement field.

No fresh private square-root representative is drawn. Any eventual saved-root readout must use its actual inherited source law and account for all additional square-class constraints. A rank surplus and a two-rung smoothness probability are not established. The prior paired dyadic rank theorem cannot be transferred to this new coefficient law without analysis; moreover an \(\exp(-O(d))\) event alone is not a budget obstruction at the small degree used below.

## 7. Small-degree size invoice and distinct contribution

Let \(L=\log N\), take \(d\asymp(L/\log L)^{1/4}\), \(m\asymp N^{1/d}\), \(q=O(m)\), and a polynomial-height old row. Then
\[
 \log C_F=O(L/d),\qquad
 \log|F(A,b)|=O(L/d+d\log L)
            =O(L^{3/4}(\log L)^{1/4}).
\]
The same bit bound holds for \(qt,t\) and both cofactor norms in (14). A separately validated all-input \(L_X[1/3,O(1)]\) routine would factor these written norms within \(L_N[1/4,O(1)]\). Construction and HNF cost only polynomial bit work.

The acquired output here is the explicit small-height MONIC polynomial, irreducibility, simple inherited root, exact two \(q\)-valuations, and its cofactor ideals. General two-point interpolation and necessary local square tests are prior work, cited above. The newly quantified construction leaves the useful cofactor distribution and cross-field square-class comparison open; it is not a complete factoring descent.
