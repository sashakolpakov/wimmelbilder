# Adjacent planted factors and the components charged by square selectors

This note audits explicit ways to compress an adjacent-evaluation witness into a low-dimensional family. It proves a constant-endpoint property for generic polynomial presentations, identifies the small component carrying a quadratic-cover planting, and computes the complete-listing invoice for powered factor sums. It does not exclude other parameter families or prove that the all-input quarter target is impossible. No arithmetic experiments are used.

The selector contracts are [reciprocal padding lines](complete-square-parameter-searches-on-reciprocal-padding-lines.md), final 14612 bytes / SHA-256 2544edcc97b001d0039c2ad56a007c884017655123396673cfff6083e2f0226f, and [norm-preserving replacement pencils](complete-square-searches-on-norm-preserving-replacement-field-pencils.md), final 15638 bytes / SHA-256 d7857a20a832508a5aba79742aeca4401e2497edaf0c70b93267b626cd9eb465. Their complete search uses the [unequal-box plane-curve contractor](semiprime-recovery-2026-12-01/unequal-box-plane-curve-listing-2026-12-05.md). The powered-parameter calculation below was independently developed with the parameter-height auditor; ROOT supplied the component-versus-formal-degree question. The adjacent construction and its original-factor readout are in [consecutive evaluation fields](consecutive-evaluations-in-an-exact-quadratic-norm-field.md) and [removal of trivial factors](removing-trivial-factors-from-consecutive-evaluation-norms.md).

## 1. The exact adjacent identity

Fix integers \(N>1\) and \(s\), and write
\[
 C=2s+1,\qquad P(X)=X^2-CX,\qquad t_0=-s(s+1).
\]
Then \(P(C-X)=P(X)\) and \(P(s)=P(s+1)=t_0\). For polynomials \(A,B\) in a variable \(Y\), put
\[
 G(X)=A(P(X))+XB(P(X)),\qquad
 F(Y)=A(Y)^2+C A(Y)B(Y)-YB(Y)^2.
\]
Direct multiplication gives
\[
 G(X)G(C-X)=F(P(X)),\qquad
 u:=G(s)=A(t_0)+sB(t_0),\quad
 v:=G(s+1)=A(t_0)+(s+1)B(t_0).                     \tag{1}
\]
Thus \(F(t_0)=N\) implies \(uv=N\). Conversely, prescribed endpoint values give
\[
 B(t_0)=v-u,\qquad A(t_0)=(s+1)u-sv.             \tag{2}
\]
The identity also gives, whenever \(F(\alpha)=0\) and \(B(\alpha)\ne0\),
\[
 \Delta(\alpha):=C^2+4\alpha
       =\left(\frac{2A(\alpha)+CB(\alpha)}{B(\alpha)}\right)^2.
                                                               \tag{3}
\]
These are exact algebraic implications. Constructing a small-height presentation using supplied factors is not yet a method of acquiring those factors, or of locating its presentation inside another written family.

## 2. A generic polynomial presentation fixes the endpoint pair

Let \(\mathbf J=(J_1,\ldots,J_r)\), with any finite \(r\ge1\). Suppose \(A,B\in\mathbb Q[\mathbf J,Y]\), the displayed norm formula defines \(F\), and
\[
                          F(\mathbf J,t_0)=N
\]
is a polynomial identity. The two elements \(u,v\) of \(\mathbb Q[\mathbf J]\) defined by (1) satisfy \(uv=N\). Units in this polynomial ring are nonzero rational constants. Therefore both \(u\) and \(v\) are constant, independent of every parameter.

For an integral presentation they are integer factors of \(N\). Reading an explicitly given presentation already reads that fixed factor pair. If it is nontrivial, this is a direct verified factor output. If it is trivial, varying the parameters in this presentation retains the trivial endpoints; the identity alone supplies no different original-factor witness. This concerns families carrying the norm presentation identically, not a family of arbitrary \(F_{\mathbf J}\)'s that has such a presentation only at isolated parameters.

Allowing rational-function coefficients does not evade this conclusion for the relevant monic presentation. More precisely, suppose
\[
 F\in\mathbb Z[\mathbf J,Y]\text{ is monic of even degree }d,
 \qquad A,B\in\mathbb Q(\mathbf J)[Y],
\]
and the norm identity and \(F(t_0)=N\) hold identically. Equation (1) forces \(\deg_XG=d\); its leading coefficient \(g\) satisfies \(g^2=1\), since \(d\) is even. Change the common sign of \(A,B\) if needed so that \(G\) is monic. It is a monic factor over \(\mathbb Q(\mathbf J)\) of the monic polynomial \(F(P(X))\) over \(\mathbb Z[\mathbf J]\).

Every coefficient of \(G\) is integral over \(\mathbb Z[\mathbf J]\): in an algebraic closure it is an elementary symmetric function of a submultiset of roots of that monic polynomial. Those coefficients also lie in its fraction field. Since \(\mathbb Z[\mathbf J]\) is integrally closed, \(G\in\mathbb Z[\mathbf J,X]\). Finally, division using the monic relation \(X^2=P+CX\) expresses every polynomial in \(X\) uniquely as \(A(P)+XB(P)\), with coefficients in the same ring. Thus the original \(A,B\) are polynomial and integral, and their endpoints are constant integers as above. Without the monic integral-factor hypothesis, a rational parametrization such as \(u=J,v=N/J\) exists; its integral-factor specializations still require the divisibility condition \(J\mid N\).

## 3. A planting on the factor-sum cover has a small coherent trace

Put \(K_0=\mathbb Q(J)\), \(D(J)=J^2-4N\), and
\[
              L=K_0(\sqrt{D(J)}),\qquad
 u=(J+\sqrt D)/2,\quad v=(J-\sqrt D)/2.             \tag{4}
\]
Consider an explicit rational planting on this cover: \(A,B\in L[Y]\), while their norm expression \(F_J\) descends to a monic polynomial in \(\mathbb Q[J,Y]\). Assume \(F_J\) is generically irreducible of degree \(d\ge2\) over \(K_0\), hence squarefree. Let \(M\) be its root splitting field and \(\alpha_1,\ldots,\alpha_d\) its roots. There is no common root of \(A,B\), since such a root would be a repeated root of the squarefree norm expression. Therefore every \(B(\alpha_i)\ne0\), and (3) provides coherent roots
\[
 \beta_i=\frac{2A(\alpha_i)+CB(\alpha_i)}{B(\alpha_i)}
                  \in ML,\qquad \beta_i^2=\Delta(\alpha_i).
                                                               \tag{5}
\]
Consequently
\[
 [M(\beta_1,\ldots,\beta_d):M]\le2.                 \tag{6}
\]
The same statement holds over the geometric base \(\mathbb C(J)\). When the root action is transitive, either all the \(\Delta(\alpha_i)\) are squares in \(M\), or they all have the single nontrivial squareclass defining \(ML/M\). In the latter case the nontrivial sign automorphism flips every \(\beta_i\) simultaneously. Thus this presentation cannot give the full independent-sign kernel, or for even \(d\ge4\) the full even-sign kernel used by the cited selectors.

It is important to identify the particular small component, rather than infer it merely from (6). The coherent trace
\[
                            \tau(J)=\sum_i\beta_i
\]
lies in \(L\): it is the sum of the same rational expression over all roots, hence is symmetric and defined over \(L\). It has degree at most two over \(K_0\). Each \(\beta_i\) is integral over \(\mathbb Q[J]\), because \(\alpha_i\) is integral and \(\beta_i^2=C^2+4\alpha_i\). Hence \(\tau\)'s monic minimal polynomial is a factor of degree at most two in the trace variable, with coefficients in \(\mathbb Q[J]\), of the full formal signed-sum resolvent. For an integral \(F_J\), these coefficients are in \(\mathbb Z[J]\) by the same integrality argument.

This small factor contains the coherently planted trace. The assertion is not that every arbitrary signed sum has orbit of size at most two: root permutations can act nontrivially on an incoherent sign pattern. Nor does a low degree in the trace variable bound the total degree or its coefficient heights without additional calculation. Rather, the large formal signed-sum degree cannot be assigned to the component already known to carry the planting. Any separate large component needs its own irreducibility, height and planted-support proof.

If \(A,B\) are defined over \(K_0\) itself, the trace is rational and the same argument gives a linear trace factor. This is also the generic square identity in (3); it is incompatible with the actual independent-sign certificate, not an application of that certificate.

## 3a. A universally planted family and its weighted traces

This explicit family retains every distinct factor pair and identifies the component carrying its coherent planting. It does not assert irreducibility or any additional clean-local condition at every integer parameter, nor that all other square specializations use this branch.

Keep \(C=2s+1\), \(t_0=-s(s+1)\), and put \(Z=Y-t_0\). For any integer \(k\ge2\), define
\[
 D=J^2-4N,\qquad
 F_J(Y)=Z^{2k}+JZ^k+N-DZ.                              \tag{A1}
\]
This is a public monic integer one-parameter family of degree \(2k\), with quadratic dependence on \(J\) and \(F_J(t_0)=N\) identically. For any distinct integer factors \(u,v\) of \(N\), set \(J=u+v\), \(\delta=v-u\), and
\[
 B(Y)=\delta,\qquad A(Y)=Z^k+(s+1)u-sv.
\]
Then \(A^2+CAB-YB^2=F_J\). The corresponding degree-\(2k\) monic polynomial
\[
 G(X)=\bigl((X-s)(X-s-1)\bigr)^k+u+(X-s)(v-u)
\]
has \(G(s)=u\), \(G(s+1)=v\) and \(G(X)G(C-X)=F_J(P(X))\). Thus this family has an actual universal planted-witness guarantee, conditional only on the stated evaluation identity; it is not obtained by hoping an arbitrary line meets an unknown witness. Its displayed parameter range is the factor-sum range, and writing its coefficients is polynomial in \(k,\log N,\log(|s|+2),\log(|J|+2)\).

Its generic irreducibility does not restore the high-sign certificate. As a quadratic polynomial in \(J\), (A1) has discriminant
\[
                  Z(1+4Z)(Z^{2k-1}+4N).
\]
The zero at \(Z=0\) is simple, so this is not a square in \(\mathbb C(Z)\). The coefficients of that quadratic are primitive in \(\mathbb C[Z]\), because its constant coefficient has value \(N\ne0\) at zero. Gauss's lemma proves geometric irreducibility of \(F_J\) over \(\mathbb C(J)\).

Nevertheless the exact identity
\[
       (2Z^k+J)^2-D(1+4Z)=4F_J(Y)                    \tag{A2}
\]
places all coherent roots of \(\Delta(Y)=C^2+4Y=1+4Z\) in \(M(\sqrt D)\), where \(M\) is the root splitting field of \(F_J\) over \(\mathbb Q(J)\). For roots \(Z_1,\ldots,Z_{2k}\) of (A1), write
\[
 \beta_i=(2Z_i^k+J)/\sqrt D,\qquad p_j=\sum_i Z_i^j.
\]
Newton identities give
\[
          p_1=0,\qquad p_k=-kJ,\qquad
          p_{2k}=kJ^2-2kN.
\]
Consequently the unweighted coherent trace vanishes identically, while a simple nonzero weighted trace is
\[
 \sum_i\beta_i=0,\qquad
 W:=\sum_i Z_i^k\beta_i
     =\frac{2p_{2k}+Jp_k}{\sqrt D}=k\sqrt D,
 \qquad W^2=k^2(J^2-4N).                              \tag{A3}
\]
The component in (A3) is exactly the original factor-sum conic after the written scaling \(W\mapsto W/k\). At a planted specialization with \(D=(v-u)^2\ne0\), the expression for \(\beta_i\) has rational coefficients; when the specialized \(F_J\) is irreducible, these are the actual conjugates of its planted field square root. Its weighted trace is \(\pm k(v-u)\). The original conic invoice therefore applies to this guaranteed coherent branch. A different square specialization, or a regrouping of conjugates when the quadratic base embeds into a specialized field, is not asserted to have that trace.

More generally, let \(h\in\mathbb Q(J)(Z)\) be any written rational weight whose denominator is coprime to the generic \(F_J\). Symmetry over all roots gives
\[
 \sum_i h(Z_i)\beta_i
   =\frac{\sum_i h(Z_i)(2Z_i^k+J)}{\sqrt D}
   =r_h(J)\sqrt D,\qquad r_h(J)\in\mathbb Q(J).        \tag{A4}
\]
This scalar is either zero or generates exactly the same quadratic function field as \(\sqrt D\). Any finite bank of such coherent rationally weighted traces is contained in that same field. This is a function-field statement, not a lower bound for every possible coordinate representation or algorithm. Each proposed rational re-embedding must still price its numerator, denominator, integrality condition and point-height box; a small absolute real value alone is not a small-height rational point. In particular, replacing the zero trace in this displayed planting by (A3) does not acquire a new high-degree component.

## 4. Exact invoice for powering the factor sum

For positive integer factors \(uv=N\), put \(T=u+v\), \(Z=u-v\). The original curve and its readout are
\[
 Z^2=T^2-4N,\qquad u=(T+Z)/2,\quad v=(T-Z)/2.        \tag{7}
\]
Integer points require the additional parity test \(T\equiv Z\pmod2\) and \(T>0\). Let \(e\ge1\), \(J=T^e\), and \(g=\gcd(e,2)\). The reduced image curve is
\[
           J^{2/g}-(Z^2+4N)^{e/g}=0,
                         \qquad D_e=2e/g.             \tag{8}
\]
It is absolutely irreducible of total degree and \(Z\)-degree \(D_e\). For even \(e\) it is linear in \(J\); for odd \(e\) it is quadratic in \(J\), and its right side is not a square in \(\mathbb C(Z)\), since \(Z^2+4N\) has simple roots and \(e\) is odd. The resultant obtained before reducing is (8) for odd \(e\), and the square of (8) for even \(e\). Multiplicity cannot be charged as irreducible component degree.

Suppose \(0<T\le B\) and \(|Z|\le Z_*\le B\), with \(B,Z_*\ge1\). The powered parameter requires \(J\le B^e\). The simple term based on its actual \(Z^{D_e}\) monomial is
\[
 (B^e)^{1/D_e}=B^{g/2},                               \tag{9}
\]
which is \(B^{1/2}\) for odd powers and \(B\) for even powers. More precisely, the exact unequal-box scale for (8), in the box \((B^e,Z_*,1)\), is
\[
 \mathcal P_e
 =\left(\frac{(B^eZ_*)^{D_e}}{B^{D_e}}\right)^{1/D_e^2}
 =(B^{e-1}Z_*)^{1/D_e}\ \ge\ Z_*^{1/2}.                \tag{10}
\]
Here the largest monomial weight is \(B^{D_e}\), attained by \(J^{2/g}\), and every other monomial has at most that weight. For odd \(e\), the ratio to the original conic scale \(Z_*^{1/2}\) is \((B/Z_*)^{(e-1)/(2e)}\). For even \(e\ge2\), the inequality follows from \(B^{2(e-1)}\ge Z_*^{e-2}\). Thus powering does not improve this displayed complete-listing invoice. For a balanced box with \(B\asymp Z_*\asymp\sqrt N\), the original and odd-power terms remain \(\asymp N^{1/4}\), which is numerical and is not \(L_N[1/4,O(1)]\).

For odd \(e\), positivity and prime valuations in \(J^2=(Z^2+4N)^e\) recover an integer \(T>0\); the parity test is still required. For even \(e\), (8) has an integer graph point for every integer \(Z\), and the extra perfect-\(e\)-th-power test on \(J\) remains essential. For example, if \(Z_*=B\) and \(B\ge3\sqrt N\), this graph has \(\Theta(B)\) points in the indicated full box before that test. This is an output count for this graph, not a lower bound for other methods of enforcing (7).

The maximum coefficient bit length of (8) is \(\Theta((e/g)\log(N+1))\), and its numerical degree is \(2e/g\). Both are charged by the contractor. A binary description of \(e\) does not make its numerical degree or dense coefficient work logarithmic in \(e\).

## 5. What remains to be supplied

The genuine reciprocal selector acquires a simple-fiber certificate giving \(2^k\) independent signs. The norm-preserving selector instead proves a primitive root action and connected paired-flip graph, giving two absolutely irreducible parity components of degree \(2^{d-1}\). Both separately bound parameter height and written resolvent size. Both can return an empty list. A fixed evaluation condition or a planted witness somewhere in a higher-dimensional coefficient box does not supply any of these statements for a new line.

The adjacent construction's signed radix expansions are discrete coefficient choices depending on the supplied endpoint factors. They are not presumed to be a single generic rational presentation of the type in Sections 2 or 3. Those sections therefore do not refute the witness construction. What is still needed for the proposed composition is an actually computable small collection of families whose union is guaranteed to retain a nontrivial planted witness, with a valid component certificate and the full height, numerical degree, enumeration and readout invoice for each family. Passing to one arbitrary certified line supplies its complete square list, but does not supply that covering guarantee.

This audit identifies three exact distinctions: a generic presentation can already fix and reveal its factors; a quadratic-cover planting can live on a small trace component; and powered parameter heights can cancel the apparent degree gain. It makes no claim about other arithmetic encodings, isolated specializations, different positive source laws, or general factoring lower bounds.
