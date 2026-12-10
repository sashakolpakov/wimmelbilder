# Small-norm child support for two conditional radix forms

This note concerns the primary paper's displayed conditional coefficient law, and a specified high-degree specialization of that law. It is not a statement about every field, every adaptive history, or the correctness of the paper's full descent theorem.

The main support test is deterministic. For two nonproportional irreducible degree-\(d\) forms with coefficient bound \(C\) and resultant \(\mathcal R\ne0\), an independent row in the inherited root lattice of index \(q\), with old-row height \(A\), can satisfy \(|F_1(w)|\le qX\) and \(|F_2(w)|\le X\) only if
\[
 |\mathcal R|q^{d-1}
 \le (2A)^d\,2d(2d-1)!\,C^{2d-1}X.
 \tag{S}
\]
If both forms share the supplied affine root modulo \(N\), then \(N\mid\mathcal R\), and \(N\) can replace \(|\mathcal R|\) on the left. At the quarter degree/height/cap scales below, this confines \(q\) to \(A^{1+1/(d-1)}\exp(O(Q))\). Section 8 derives this explicit inherited-lattice consequence from the archive's existing [projective resultant identity](semiprime-recovery-2026-12-01/projective-resultant-count-and-complete-listing-2026-12-05.md); it does not introduce a new resultant identity or require factoring a resultant.

The conditional-law sections give a separate exact coefficient-box estimate and bound the proportional exception. They distinguish fixed written old-value slices from adaptively selected histories and include an unconditional radix corollary.

## 1. Exact law and constraints

Fix integers \(d,W\ge1\), a real \(\Lambda>0\), a written vector \(\bar c\in\mathbb Z^{d+1}\), and
\[
 F_c(X,Y)=\sum_{i=0}^d(\bar c_i+3c_i)X^iY^{d-i},
 \qquad c\in[-W,W]^{d+1}\cap\mathbb Z^{d+1}.
\]
Let \(\mathcal U\) be the intersection of this box with:

* exact values of \(F_c\) at \(R<d\) written primitive, pairwise noncollinear rows \(v_s=(a_s,b_s)\);
* a prescribed ambient congruence \(F_c(g_0,g_1)\equiv0\pmod N\);
* optionally, inherited congruences \(F_c(r_q,1)\equiv0\pmod q\).

Write
\[
 P_V(X,Y)=\prod_{s=1}^R(b_sX-a_sY),\quad
 D_0(X,Y)=P_V(X,Y)(g_1X-g_0Y),\quad
 m=d-R,\quad C_0=\|D_0\|_1.
 \tag{1}
\]
Assume \(D_0\ne0\), and, for every imposed inherited congruence, assume
\[
 P_V(r_q,1)\equiv0\pmod q.
 \tag{2}
\]
For example, (2) holds when an old row has \(a_s\equiv r_qb_s\pmod q\). The existing old value and the congruence must of course be compatible.

The exact conditional law is
\[
 \Pr(c)=Z_{\mathcal U}^{-1}
       \exp(-\Lambda\|c\|_1/W)\,\mathbf1_{\{c\in\mathcal U\}},
 \qquad
 Z_{\mathcal U}=\sum_{c\in\mathcal U}
       \exp(-\Lambda\|c\|_1/W).
 \tag{3}
\]
Suppose that \(\mathcal U\) contains a core witness \(c^\ast\) with
\(\|c^\ast\|_1\le W/4\), and set
\[
 T=\left\lfloor\frac{W}{16mC_0}\right\rfloor\ge1.
 \tag{4}
\]
No coefficient independence inside (3) is assumed.

## 2. A multidimensional lower bound on the conditional partition

For each homogeneous integral \(H\) of degree \(m-1\), with all \(m\) coefficients in \([-T,T]\), set
\[
 c(H)=c^\ast+\operatorname{coeff}(D_0H).
\]
All old values are unchanged because \(P_V(v_s)=0\). The ambient evaluation is unchanged over the integers because \(g_1g_0-g_0g_1=0\). Condition (2) preserves every additional inherited root. The mod-\(3\) pin is already retained by the representation \(F_c=\bar F+3c\).

Furthermore,
\[
 \|D_0H\|_1\le C_0\|H\|_1\le mTC_0\le W/16,
 \qquad \|c(H)\|_1\le5W/16.
 \tag{5}
\]
Thus all these points lie in \(\mathcal U\). Multiplication by the nonzero polynomial \(D_0\) is injective, so there are exactly \((2T+1)^m\) distinct points. Consequently,
\[
 Z_{\mathcal U}\ge (2T+1)^m e^{-5\Lambda/16}.
 \tag{6}
\]
This is an explicit integer subset count. It does not use a covolume estimate, a rounding oracle, or an assumption that the ambient congruence is equidistributed.

## 3. Evaluation becomes injective above the coefficient-box height

Let \(w=(a,b)\) be primitive, with \(ab\ne0\), and define \(H_w=\max(|a|,|b|)\). If two distinct coefficient vectors in the box have the same evaluation at \(w\), their difference gives a nonzero integer polynomial
\[
 h(X)=\sum_{i=0}^d(c_i-c'_i)X^i
\]
with \(h(a/b)=0\) and every coefficient of absolute value at most \(2W\). Remove its initial zero coefficients and its trailing zero coefficients. The resulting polynomial has nonzero constant and leading coefficients, each of absolute value at most \(2W\). The rational-root theorem gives
\[
 |a|\le2W,\qquad |b|\le2W.
 \tag{7}
\]
Therefore \(c\mapsto F_c(w)\) is injective on the entire coefficient box whenever \(H_w>2W\).

For any \(X\ge0\), at most \(2\lfloor X\rfloor+1\) box points can then have \(|F_c(w)|\le X\). Each unnormalized weight is at most \(1\). Combining this fact with (6) proves
\[
 \boxed{\quad
 \Pr_{\mathcal U}\{|F_c(w)|\le X\}
 \le
 (2\lfloor X\rfloor+1)\,
 \frac{e^{5\Lambda/16}}{(2T+1)^m},
 \qquad H_w>2W.
 \quad}
 \tag{8}
\]
The bound may exceed \(1\), in which case it can be replaced by \(1\). In particular, it asserts no gain if \(T=0\), or if the displayed exponent is unfavorable. It removes the one-direction lattice-atom term by counting an entire explicit multidimensional subset of the same conditional fiber.

If an old row \(v=(a_0,b_0)\) has height at most \(A\), and \(v,w\) are independent in the same determinant-\(q\) root lattice, then
\[
 q\le|\det(v,w)|\le2AH_w.
 \tag{9}
\]
Hence \(q>4AW\) puts every independent such \(w\) in the injective range. The primitive axes have height \(1\), so they cannot be exceptions to this implication.

## 4. What can be union-bounded

Take two independently drawn coefficient vectors from laws of the form (3), after conditioning on a FIXED written list of old rows and a separate fixed list of old values for each field. Their conditional laws remain a product because these conditions are Cartesian. Require a core witness and (2)--(4) for the second field.

Let \(\mathcal L(F_1)\) be a list of at most \(J\) rows determined by the first field, the written old data, and independent auxiliary randomness. It must not inspect any further information about \(F_2\). If every candidate has height \(>2W\), then conditioning first on this list and using (8) gives
\[
 \Pr\{\exists w\in\mathcal L(F_1):
             |F_2(w)|\le X\}
 \le J(2\lfloor X\rfloor+1)
       \frac{e^{5\Lambda/16}}{(2T+1)^m}.
 \tag{10}
\]
One permitted list is the complete inherited-root small-norm list of the FIRST field, with its old collinear direction removed, provided its height cutoff and norm cap have the advertised list-size invoice. If the first-field cofactor cap is \(X\), its full norm cap is \(qX\); this distinction belongs in that invoice.

Equation (10) does not apply unchanged after conditioning on an adaptive search transcript that tested the second field, including previous failed candidates. Nor does it automatically apply to an old-row history whose selection weights depend on both fields. The primary paper uses backward telescoping for its specific such histories; no replacement outside-cone telescoping theorem is asserted here.

There is a useful distinction: starting from the fixed product slice, an adaptive search that tests the second field only on this COMPLETE first-field list is still bounded by the same existence event (10). Testing the list cannot create a member that was absent. The caveat concerns either conditioning the probability on that testing transcript or selecting the inherited old-row slice itself through earlier two-field successes or failures.

## 5. Explicit quarter-scale inequalities

Put
\[
 L=\log N,\quad Q=L^{1/4}(\log L)^{3/4},\quad
 R_N=L^{3/4}(\log L)^{1/4}.
\]
The following are sufficient numerical conditions for (10) to be exponentially small in \(L\):

* \(m=d-R\ge c_dL/Q\), with a fixed \(c_d>0\), and \(d=O(L/Q)\);
* \(|g_0|+|g_1|\le e^{c_gQ}\) and
  \(\prod_s(|a_s|+|b_s|)\le e^{c_vQ}\);
* for a fixed \(\kappa>0\), choose
  \(W=\lceil e^{(c_g+c_v+\kappa)Q}\rceil\);
* \(\Lambda=o(L)\), \(\log(2X+1)=O(R_N)\), and \(\log J=O(Q)+o(L)\).

Indeed, coefficient convolution gives
\[
 C_0\le (|g_0|+|g_1|)
              \prod_s(|a_s|+|b_s|)
       \le e^{(c_g+c_v)Q}.
 \tag{11}
\]
For sufficiently large \(N\),
\[
 \log(2T+1)\ge \kappa Q-O(\log d)\ge\kappa Q/2.
 \tag{12}
\]
Thus the logarithm of the right side of (10) is at most
\[
 -\tfrac12c_d\kappa L
 +\log J+\log(2X+1)+5\Lambda/16
 =-\Omega(L).
 \tag{13}
\]
The inflation of \(W\) is explicit. If \(\log\|\bar c\|_\infty=O(Q)\), this retains coefficient bit size \(O(Q)\); no transfer of all primary concentration claims to these new parameters is implied. Existence of a core point is an explicit hypothesis. For a bounded number of polynomial-height old rows, their product easily satisfies the second condition. A long history of larger old rows need not satisfy it.

An explicit compatible Laplace choice is \(\Lambda=O(d\log d)=O(R_N)=o(L)\). The old-row product condition follows, for example, from \(R\log(A_{\max}+1)=O(Q)\). These are stated parameter choices, not an assertion that changing the primary parameters preserves its other sampling or concentration proofs.

For the [complete continued-fraction list](complete-small-norm-lists-in-an-inherited-root-lattice.md), assume the first field is squarefree, has nonzero end coefficients, and has coefficient bit size \(O(Q)\), as in the displayed primary support. A height cutoff with \(\log U\le\exp(O(Q))\) is allowed: the complete-list contractor costs
\(\exp(O((\log C+\log(qX))/d))+\operatorname{poly}(d,\log C,\log(qX),\log U)\),
where \(C\) is the coefficient \(\ell^1\)-norm. If \(q\le N\), this is \(\exp(O(Q))\), including its output inventory. When the inherited old row has polynomial height and \(q\mid F_1(v)\), one has \(\log q=O(Q+d\log L)=O(R_N)\), and the contractor's initial height cutoff is only \(L^{O(1)}\). Thus this complete list, even through the stated large height \(U\), satisfies the numerical list bound in (10).

The relevant large-\(q\) range is \(q>4AW\), by (9). For a polynomial-height old row and \(W=e^{O(Q)}\), this covers inherited primes substantially larger than the coefficient scale. The remaining range \(q\le4AW\) is not settled by (8)--(13).

The cap \(\log X=O(R_N)\) is the one for which a separately validated \(L_X[1/3,O(1)]\) complete factorization routine would have quarter cost in \(N\). Complete factorization is still weaker than the primary descent's two-rung smoothness/odd-prime-child restriction. Our estimate bounds only the necessary smallness of the undivided other-field norm, so no smoothness independence or smoothness lower bound is used.

## 6. Exact primary provenance and cone comparison

The pinned primary source is Cogentic's [Unconditional Integer Factorization in Time L_N[1/3,O(1)]](https://github.com/google-research/google-research/blob/4a7bc8ab0bc770e71a259b7966c500496b99010a/cogentic_research_papers/integer_factorization/paper.pdf). The PDF has 1072968 bytes and SHA-256 9ac07593ca90c0f315af0b0214320823a43e7c905e6700948261ebb09a4d537d; its local copies are /tmp/cogentic_integer_factorization.pdf and the extracted /tmp/cogentic_integer_factorization.txt.

Definition 4.1, printed pages 28--29, gives the mod-\(3\)-pinned box and Laplace law. Lemma 4.2(3), page 29, specifies fixed old-value slices, the optional root congruence, and the required core intersection. Its page-31 proof identifies the exact old-value kernel \(P_VH\); the \(g_1X-g_0Y\) factor used here is an explicit subkernel preserving the ambient congruence. Definition 4.5, pages 38--39, requires both \(F_\iota(w)/q\) and the undivided \(F_{\iota'}(w)\) to be small. Page 40 explains the particular backward telescoping over the two separate old-value slices.

In the original evaluation cone \(a\ge3b>0\), Lemma 4.2(1) gives
\(F(w)\ge M(1-K_\xi^{-1})a^d\) for every supported coefficient vector. If the old row is \((A,b_0)\) with \(A\ge3b_0>0\), then
\[
 q\le|Ab-b_0a|\le Aa/3.
\]
An undivided other-field norm cap \(X\) therefore forces the deterministic condition
\[
 q\le\frac A3
       \left(\frac{X}{M(1-K_\xi^{-1})}\right)^{1/d}.
 \tag{14}
\]
At the stated quarter scales the last power is at most \(L^{O(1)}\). This cone obstruction and the large-height conditional estimate (10) are different statements. Neither says that the complete continued-fraction list itself is costly or incorrect, nor that every outside-cone construction is impossible.

The law (3) is the exact ideal law \(P_{\rm Lap}\), not the finite-precision implementation \(P_{\rm alg}\). At the primary paper's original parameters, Lemma 4.2(2) states a GLOBAL bound \(d_{\rm TV}(P_{\rm alg},P_{\rm Lap})\le L_N[2/3,-1/2]\). This global estimate cannot be transferred automatically to a rare conditioned slice or to the altered quarter parameters. A separately proved global implementation error can instead be added once to an unconditional event, as in the next corollary.

## 7. An unconditional radix corollary

Let the written ambient root be \(g=(\mu,1)\), with integer \(\mu\ge2\), \(\mu^d>N\), \(\gcd(3,N)=1\), and \(d\mu\le W/4\). Set \(R=0\), and impose no additional inherited-root constraint on the SECOND field. Choose the integer residue
\[
 r\equiv-3^{-1}\bar F(\mu,1)\pmod N,\qquad 0\le r<N.
\]
Its base-\(\mu\) expansion uses at most \(d\) digits. These digits, followed by a zero leading coefficient, give an explicit \(c^\ast\) satisfying the ambient congruence and
\[
 \|c^\ast\|_1\le d(\mu-1)<d\mu\le W/4.
 \tag{15}
\]
Thus the second-field core hypothesis is unconditional. Here \(C_0=\mu+1\), \(m=d\), and \(T=\lfloor W/(16d(\mu+1))\rfloor\).

Any list of at most \(J\) rows determined without inspecting this second field obeys (10). This may be a union of complete first-field CF lists over a PREWRITTEN menu of \(\exp(O(Q))\) old rows and their first-field inherited primes, provided the total list inventory has that bound. For each old row of height \(A\), restrict to \(q>4AW\); (9) then ensures that every independent candidate has height \(>2W\). The applicable norm and height cutoffs, and any work needed to identify the inherited primes, must still be paid. No list acquisition from an unpriced factorization is implied.

Under the explicit quarter conditions of Section 5, the existence probability is \(\exp(-\Omega(L))\). Adaptive testing of the second field on this complete union cannot increase that unconditional existence probability. If an independently run implementation of the second-field base law has a proved GLOBAL total-variation error at most \(\epsilon\), the bound for this entire event is
\[
 \exp(-\Omega(L))+\epsilon.
 \tag{16}
\]
The error is added once, not once per candidate, and no rare-slice denominator occurs. This still does not cover an old-row menu selected using earlier information about the second field.

## 8. A deterministic two-form inequality, without factoring a resultant

There is a stronger numerical restriction when both forms are irreducible over \(\mathbb Q\) and nonproportional. Let both have degree \(d\ge2\), nonzero end coefficients, and coefficient absolute values at most \(C\ge1\). Define
\[
 B_{\rm Bez}=(2d-1)!\,C^{2d-1}.
\]
Use the archive's existing [homogeneous Sylvester adjugate identity](semiprime-recovery-2026-12-01/projective-resultant-count-and-complete-listing-2026-12-05.md#a-computable-height-limit-and-a-complete-listing). Its equal-degree coefficient bound is explicit here: the Sylvester matrix and its adjugate give integral polynomials \(U,V\), each of degree at most \(d-1\), such that
\[
 U(t)F_1(t,1)+V(t)F_2(t,1)
   =\mathcal R
   :=\operatorname{Res}(F_1(t,1),F_2(t,1))\ne0,
 \tag{17}
\]
and every coefficient of \(U,V\) has absolute value at most \(B_{\rm Bez}\). The bound follows directly by expanding a \((2d-1)\)-square cofactor. If \(H_w=|b|\), homogenizing (17) and using the nonzero integer resultant gives
\[
|\mathcal R|H_w^d
 \le d B_{\rm Bez}\bigl(|F_1(w)|+|F_2(w)|\bigr).
 \tag{18}
\]
If \(H_w=|a|\), apply the identical argument to the reciprocal polynomials. Nonzero end coefficients preserve their degree and nonproportional irreducibility.

For an independent inherited-root row, combine (9), the caps
\(|F_1(w)|\le qX,\ |F_2(w)|\le X\), and \(q+1\le2q\) to obtain the necessary condition
\[
 \boxed{\qquad
 |\mathcal R|q^{d-1}\le(2A)^d\,2d\,B_{\rm Bez}X.
 \qquad}
 \tag{19}
\]
This holds in every direction, not only in the original positive cone. If the two forms satisfy the ambient root congruence and \(\gcd(g_1,N)=1\), evaluate (17) at \(g_0g_1^{-1}\pmod N\). Both form values vanish, so \(N\mid\mathcal R\), exactly as in the cited archive source. Thus \(N\) may replace \(|\mathcal R|\) on the left of (19). At the quarter parameters \(\log C=O(Q)\), \(d\asymp L/Q\), and \(\log X=O(R_N)\), even the weaker bound \(|\mathcal R|\ge1\) implies
\[
 q\le A^{\,1+1/(d-1)}\exp(O(Q)).
 \tag{20}
\]
No resultant factorization is used. The Sylvester determinant and cofactors have bit size \(O(d(\log C+\log d))=O(L)\) at these parameters and can be computed by polynomial-time exact integer linear algebra; the inequality itself needs only their bounds.

For fixed irreducible \(F_1\), the exceptional irreducible \(F_2\) with zero resultant are exactly the proportional forms. Each possible leading coefficient of \(F_2\) determines at most one such form. There are at most \(2W+1\) leading coefficients in its displayed box. Therefore the conditional law (3), under (4), gives
\[
 \Pr\{F_2\text{ proportional to }F_1\}
 \le(2W+1)\frac{e^{5\Lambda/16}}{(2T+1)^m}.
 \tag{21}
\]
The same fixed-slice and unconditional-radix distinctions as above apply. This exception bound is \(\exp(-\Omega(L))\) under Section 5. In the range violating (19), no candidate list or second-moment smoothness estimate is needed: all nonproportional pairs have no viable independent child. This is a restriction on this two-form, small-whole-norm transition, not a general factoring lower bound.
