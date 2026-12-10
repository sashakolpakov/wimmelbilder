# Growing orders and polynomial-rank saturation of supplied principal relations

In the native marked number field, a supplied full-rank lattice of principal ideal relations can be saturated at two with polynomial dependence on its rank and binary description lengths. The algorithm is allowed to enlarge the integral order. It returns a verified factor of the original odd integer, or an explicitly marked overorder and a relation lattice of odd index in that order's full principal-profile lattice. If the named prime support has odd Picard index in the original order and the input has at least two prime bases, the resulting unit-and-relation readout necessarily factors the input. Acquiring the full-rank principal lattice remains a separate, unsolved requirement.

The construction combines the [binary marked ideal contractor](binary-ideal-powers-and-absolute-unit-marks-at-one-prime.md), the [supplied-relation receiver](supplied-principal-relations-and-marked-factor-readout.md), and the companion [local-character squareclass contractor](local-characters-for-circuit-squareclasses.md). ROOT proposed the growing-order repair and ramified-class readout after the paired audit found a nonmaximal-order obstruction to field-square testing alone. The parameter reviewer owns the local-character contractor. The [prescribed-field bank](prescribed-class-banks-without-quadratic-subfields.md) can supply an odd-index class support with high probability; it does not supply the required full-rank relations. This is a conditional receiver toward the all-input \(L_N[1/4,O(1)]\) target, not a completion of that target.

## 1. Held field, support, and the supplier interface

Retain all field and size guards of the [absolute-unit source](all-absolute-unit-residues-at-a-ramified-nonmonic-parameter.md). Thus \(N>1\) is odd, \(d=2h\) with \(h\) odd, \(K=\mathbb Q(U)\) is the acquired mixed-signature field, \(O_0=\mathbb Z[U]\), and \(\iota U=U^{-1}\). Its monic equation satisfies
\[
 \mu(1+T)=T^d+N B(T),\qquad B(0)=2^d,\qquad T=U-1.
 \tag{1}
\]
The field has no quadratic subfield. Put \(\Delta_0=|\operatorname{disc}(O_0)|\). The source supplies independent original-order units spanning the full absolute logarithm space, with polynomial-bit conjugate bounds and mark one. Include the complete torsion \(\{1,-1\}\). Original-order units have signed absolute norm \(+1\) and common-sign marks. We do not impose either conclusion on units of a larger order.

Supply distinct rational primes \(P_i\nmid\Delta_0N\), every prime ideal \(\mathfrak p_{ij}\) above each \(P_i\), and their residue degrees \(f_{ij}\). The support is therefore stable under \(\iota\). Factorization of \(\mu\bmod P_i\) supplies these labels without factoring an unknown integer. In a fixed integer basis set
\[
 V=\{v\in\bigoplus_i\mathbb Z^{g_i}:\ \sum_j f_{ij}v_{ij}=0
                         \text{ for every }i\}\cong\mathbb Z^r,
 \qquad J_v=\prod_{i,j}\mathfrak p_{ij}^{v_{ij}}.
 \tag{2}
\]
Every \(J_v\) has absolute ideal norm one. For an integral overorder \(A\supseteq O_0\), write
\[
                         L_A=\{v\in V:J_vA\text{ is principal}\}.
 \tag{3}
\]
The prime ideals and their local degrees are unchanged at this support. In particular \(L_A\) has finite index in \(V\).

The additional supplied object is a nonsingular binary integer matrix \(W_0\) whose columns are proposed relations. Test every column by the binary ideal contractor. A failed test is returned as such. Otherwise \(W_0\mathbb Z^r\subseteq L_{O_0}\). Record principalizers as **multiplicative circuits** with explicit rational power-basis leaves and multiplication, inversion, and binary-power gates. The contractor can retain its reduction multipliers and its final bounded principalizer in precisely this form. It need not expand a principalizer of a huge binary ideal power. All subsequent relation bases are expressed in the same \(V\)-coordinates.

## 2. Two uniform operations in every intermediate order

Every integral overorder lies in \(\Delta_0^{-1}O_0\). Indeed, the integer traces \(\operatorname{Tr}(xU^j)\) and the adjugate of the original trace Gram matrix give
\[
                          \Delta_0 O_K\subseteq O_0.
 \tag{4}
\]
This bounds all order-basis denominators without computing \(O_K\) or factoring \(\Delta_0\). Lattice closure, ideal multiplication, inversion, and membership use rational/integer normal forms.

First, the supplied absolute log basis gives an odd-index subgroup \(E_A\subseteq A^\times\), including \(-1\), at cost \(2^{O(d)}\operatorname{poly}(s_f)\). Use exact dyadic unit saturation, retaining a root only when it and its inverse belong to the **current** order \(A\). A root of a unit is automatically integral with integral inverse; order membership is the extra condition. The number of successful halvings is polynomial: reduce logarithms by the original full-rank units and use the common denominator (4) to bound the number of possible reduced integral units. The bounded-arithmetic implementation reduces after every multiplication, square, or inverse by that same original log basis, retaining exact rational log coordinates and torsion. It never expands a large change-of-basis power. These are the [dyadic saturation and growing-order bounds](growing-orders-and-complete-maximal-unit-sign-images.md#2-a-written-denominator-and-a-finite-index-bound), applied to the full absolute unit rank rather than the relative subgroup. The odd-index conclusion follows from testing all nonzero binary masks and both torsion signs. Here \(s_f\) denotes the written held-field and original log-basis data; all fixed powers of \(d\) are absorbed in polynomial written bounds.

Second, apply the binary ideal reduction with congruence modulus
\[
                              M_0=\Delta_0N
 \tag{5}
\]
in place of \(N\). Every ideal being reduced is locally the unit ideal at primes over \(M_0\). If \(I\subseteq A\) has index \(n\) coprime to \(M_0\), choose \(a_0\in n\mathbb Z\) with \(a_0\equiv1\bmod M_0\), and round in the columns \(M_0bU^j\), where \(b\) is a short nonzero element of \(I\). Then \(a\in I\), \(a\equiv1\bmod M_0A\), and \((a)I^{-1}\) has bounded index. Two such reductions preserve the class and its generator mark. Equation (4) and an order Hermite basis give a common bound
\[
                  [A:I_{\rm reduced}]\le D_f,
                    \log D_f=\operatorname{poly}(s_f),
 \tag{6}
\]
uniformly over all intermediate orders. It depends on field data, not on the binary exponents or the numerical original prime norms. All reduced ideals remain coprime to \(M_0\).

The ideal-index norm search tests principality of a reduced ideal and, when principal, supplies a bounded generator. Its norm-to-index ratio is one. The original full-rank log basis supplies the complete generator cap even though the current unit group can be larger. The cost is \((s_f+2)^{O(d)}\), plus polynomial work in the raw input and binary exponent lengths. Keeping the mark-one reduction factors records a compact generator for the original fractional product. This is the binary contractor's initial-large-input versus subsequent-bounded-index separation; no raw prime bit length is put inside an exponent depending on \(d\).

## 3. Why field squares alone do not test order principality

Even conductor-coprime ideals can give a false field-square test. In \(O=\mathbb Z[15i]\), let \(\beta=5+3i\) and \(J=\beta\mathbb Z[i]\cap O\). Its norm is \(34\), coprime to the conductor, and
\[
                       J^2=(16+30i)O=(\beta^2)O.
\]
But \(J\) is not principal in \(O\): none of the maximal-order generators \(\pm\beta,\pm i\beta\) lies in \(O\). Every local field-square character nevertheless vanishes on \(\beta^2\). Thus merely sampling more characters cannot certify a principal half-relation in a nonmaximal order. The following algorithm grows the order exactly in this situation.

## 4. Exact field kernels and principal half-relations

At a current \(\iota\)-stable order \(A\), retain a full-rank principal lattice \(W\subseteq L_A\), with columns \(w_j\), compact generators \(\alpha_j\) for \(J_{w_j}A\), and an odd-index unit basis \(\varepsilon_1,\ldots,\varepsilon_t\) for \(E_A\), including torsion. Apply the local-character contractor to these \(r+t\) circuit values. It returns the **exact** vector space
\[
 \mathcal K=\{(c,e)\in\mathbb F_2^r\oplus\mathbb F_2^t:
              \prod_j\alpha_j^{c_j}\prod_l\varepsilon_l^{e_l}
                                      \in K^{\times2}\}.
 \tag{7}
\]
Intersect with \(Wc=0\bmod2\), and project onto the \(c\)-coordinates. These are ordinary binary linear operations.

The contractor's input restriction matters. A multiplicative circuit flattens to exponent vectors on its explicit leaves. Reducing those exponents modulo two leaves a product of at most the number of leaves, with polynomial expanded bit length. Exact square tests therefore cost polynomial work in the circuit description, even if its value has enormous height. Its local conductor includes each leaf's coefficient denominator and the norm of its integral numerator; reduced norm fractions alone are insufficient. Local rows always annihilate true square relations. When a basis of the proposed kernel passes exact field square tests, the kernel is certified. Nearly uniform Frobenius rows give expected \(O(r+t)\) row acquisitions, without constructing the quadratic compositum. These statements are imported from the separately reviewed local-character source, not inferred from a Picard-class sampler.

If the projected space is zero, then \([L_A:W]\) is odd. If this index were even, an element of order two in \(L_A/W\) would supply a nonzero \(c\) with \(v=Wc/2\in L_A\). If \(J_vA=(\beta)\), then \(\beta^2/\prod\alpha_j^{c_j}\in A^\times\). An odd-index unit subgroup surjects onto \(A^\times/A^{\times2}\), so some unit parity makes this a field square, putting \(c\) in the projected space. This proves the assertion by contradiction.

If the projection is nonzero, choose any nonzero basis mask \(c\), set \(v=Wc/2\), and PIP-test \(J_vA\). A principal result adjoins \(v\) to \(W\), an index-two enlargement, and recomputes a Hermite basis. If the PIP test fails, the exactness of (7) supplies the following strict order enlargement.

## 5. A failed PIP test forces a strict integral enlargement

Reduce \(J_vA\) to an integral ideal \(J\) as in Section 2. Its square is principal, because \(2v\in W\). PIP on \(J^2\) supplies a bounded integral generator \(\alpha\). It differs from the recorded generator of \(J_{2v}A\) by a square of a reduction factor and an \(A\)-unit. Therefore (7) implies that, for some parity product \(\varepsilon\) of the current \(E_A\) basis,
\[
                              \beta^2=\alpha\varepsilon
 \tag{8}
\]
has a root in \(K\). Enumerate only these \(2^{O(d)}\) unit parities and factor the corresponding quadratic polynomials. Both the bounded \(\alpha\) and the bounded unit basis have field-data polynomial bit lengths; no huge original principalizer is expanded in this step.

The root \(\beta\) is integral and satisfies
\[
                  |\mathrm N\beta|=[A:J],\qquad
                           \gcd([A:J],\Delta_0N)=1.
 \tag{9}
\]
If \(\beta\in A\), then \(J=\beta A\), contrary to the failed PIP test. To justify this without assuming maximality, extend to \(O_K\). Unique factorization of fractional ideals gives \(JO_K=\beta O_K\) from equality of their squares. Both ideals are locally the unit ideal at the conductor of \(A\), since that conductor is supported on primes dividing \(\Delta_0\), and (9) makes \(\beta\) a unit there. Away from the conductor extension and contraction identify the ideals. Hence equality already holds in \(A\).

Consequently \(\beta\notin A\). Replace the order by
\[
                               A'=A[\beta,\iota\beta].
 \tag{10}
\]
This is a strict integral, \(\iota\)-stable overorder. Exact lattice closure terminates inside (4). Extend all named ideals and recorded relations to \(A'\), recompute its unit subgroup, and restart Section 4. No known relation is lost. At the supplied support and at every ideal index used in the bounded contractor, the orders are equal locally because those indices avoid \(\Delta_0\).

Each successful relation update divides \([V:W]\) by two. Each order update increases \([A:O_0]\) by at least two, while
\(\operatorname{disc}(A)=\operatorname{disc}(O_0)/[A:O_0]^2\).
Thus the total number of stages is at most
\[
       1+\log_2[V:W_0]+\tfrac12\log_2\Delta_0.
 \tag{11}
\]
Unit saturation and kernel acquisition are recomputed only polynomially many times. This proves termination with \([L_A:W]\) odd, unless a factor is returned earlier. The enlargement is essential; the algorithm does not claim that the original-order lattice has become two-saturated.

## 6. The cyclic quotient gives the full prime-power marking

At every stage compute \(A/(N,T)A\) by Smith normal form. Multiplication by \(T\) has determinant magnitude \(2^dN\), so \(|A/TA|=2^dN\). Quotienting by \(N\) kills its two-primary part and retains its entire odd part, whose order is \(N\). Hence
\[
                                  |A/(N,T)A|=N.
 \tag{12}
\]
A noncyclic additive quotient has a proper nontrivial Smith divisor of \(N\), which is a factor. A cyclic unital ring of order \(N\) is canonically \(\mathbb Z/N\): the unit element generates its additive group. Denote this ring map by \(\psi_A\). The induced involution is the identity.

There is a stronger conclusion on this cyclic branch. Put \(R=A/NA\). Equation (1) gives \(T^d=0\) in \(R\), and cyclicity gives \(R/TR=\mathbb Z/N\) generated by one. Repeatedly writing \(R=(\mathbb Z/N)1+TR\) shows that \(1,T,\ldots,T^{d-1}\) span \(R\). The resulting surjective ring map has equal finite orders on both sides, namely \(N^d\). Therefore
\[
        A/NA\cong(\mathbb Z/N)[T]/(T^d),\qquad A=O_0+NA.
 \tag{13}
\]
In particular \([A:O_0]\) is coprime to \(N\): multiplication by \(N\) is surjective on the finite group \(A/O_0\). No squarefree hypothesis is used.

Multiplication by any \(x\in A\) in (13) is triangular with diagonal \(\psi_A(x)\). Taking its determinant gives the **full modulus** congruence
\[
                         \mathrm N(x)\equiv\psi_A(x)^d\pmod N.
 \tag{14}
\]
The same holds for fractions with denominator coprime to \(N\). Thus the sign of the norm of a unit or norm-magnitude-one principal profile is recovered from its mark: the two residues \(1,-1\) are distinct since \(N\) is odd and greater than one. There is no reduction merely modulo the radical of \(N\).

## 7. Units, relations, and the verified factor readout

At termination combine compact generators for the columns of \(W\) with generators of \(E_A\). Their norms have magnitude one. Compute the integer parity kernel of their signed norms, using (14), and evaluate its basis by modular binary powering. Include \(-1\). All resulting residues satisfy \(x^d=1\bmod N\).

Use the small-image closure from the supplied-relation receiver. Freeze the stored subgroup when adjoining each generator, form its products with the powers \(x^j\), \(0\le j<d\), and compare each new residue with previous residues by gcd of their difference with \(N\). If no proper factor occurs, reduction injects the stored distinct residues into \(\mathbb F_p^\times\) for every \(p\mid N\). There can be at most \(d\) roots of \(X^d-1\) there. Thus each insertion uses polynomial work, and a \((d+1)\)-st residue forces a factor. No enumeration exponential in the number of generators is used.

For the success assertion suppose the original support classes generate an odd-index subgroup of \(\operatorname{Pic}(O_0)\). For any proper nonempty unitary divisor \(D\) of \(N\), the hidden stable ramified ideal
\[
                              I_D=(D,T)^h
 \tag{15}
\]
is invertible with \(I_D^2=(D)\). At \(p^e\parallel D\), equation (1) makes \(N\) a unit times \(T^{2h}\), so \((D,T)^h\) is locally \((T^h)\); at input primes off \(D\) it is the unit ideal. These local statements cover prime powers. Odd-index support contains its two-torsion class. Consequently there is a supported fractional ideal \(J\) with \(I_DJ=(\beta)\) in the original order. Then
\[
                                \gamma=\beta/\iota\beta
 \tag{16}
\]
is a norm-positive localized unit, with profile in \(L_{O_0}\), and its mark is \(-1\) on \(D\), \(+1\) on the complement. Here \(T/\iota T=-U\) and \(h\) is odd; the local remaining unit and its conjugate have equal marks.

This element persists after every order enlargement. Let \(\Gamma_A\) be the group of localized \(A\)-units whose absolute norms have magnitude one. Its profile map onto \(L_A\) has kernel \(A^\times\). The subgroup generated by \(E_A\) and the recorded \(W\)-principalizers has odd index in \(\Gamma_A\), because both \([A^\times:E_A]\) and \([L_A:W]\) are odd. It therefore contains an odd power of (16). That power still has norm \(+1\) and the same mixed mark, so the signed-norm kernel and closure necessarily return a factor.

For clarity, a productive ramified class cannot disappear silently upstairs. If \(I_DA=(\beta)\), then \(\beta/\iota\beta\) is already an \(A\)-unit with that mixed mark. On the cyclic branch (13) makes \(A\) equal to \(O_0\) locally over \(N\), so the same local \(T^h\) computation applies. Its odd power lies in \(E_A\) and is detected. The direct argument with (16) proves success whether or not such a collapse occurs.

## 8. Invoice and what remains unacquired

Let \(s_f\) be the fixed dense field and original log-basis size. Let \(s_r\) include the total raw prime-ideal descriptions, the rank \(r\), the binary relation-basis lengths, and the compact circuit descriptions retained by the binary contractor. Initial large-ideal reduction is polynomial in those raw lengths. Subsequently all norm/index searches, bounded root extractions, and order computations have field-only caps. The companion squareclass contractor is polynomial in its total circuit description with the separate factor \(\exp(O(d\log d))\). Equations (4), (6), and (11) bound every subsequent written description polynomially in \(s_f+s_r\). The expected total work is therefore
\[
             (s_f+2)^{O(d)}\operatorname{poly}(s_r)
                +\exp(O(d\log d))\operatorname{poly}(s_f+s_r).
 \tag{17}
\]
Randomness affects running time only; kernel, PIP, membership, norm, and gcd outputs are verified exactly. In particular there is no \(2^r\) factor. The retained \(2^{O(d)}\) enumeration is only over units of rank at most \(d-1\).

At native \(d=O((L/\log L)^{1/4})\), \(L=\log(2N)\), with \(s_f=\operatorname{poly}(L)\) and \(s_r\le\exp(O(Q_N))\), \(Q_N=L^{1/4}(\log L)^{3/4}\), (17) is \(\exp(O(Q_N))\). This includes raw primes from the prescribed-field bank: their large bit length enters polynomially, never as \(s_r^{O(d)}\). An arbitrary polynomial-size bank rank is allowed.

An odd-index support can be acquired probabilistically from that near-Haar bank. A public upper bound for \(\log|\operatorname{Pic}(O_0)|\) gives a polynomial number of independent samples spanning \(\operatorname{Pic}(O_0)/2\) with arbitrarily high prescribed probability; a union bound over its nontrivial binary characters proves this, with the bank's total-variation error charged. Complete the named rational-prime blocks and their involution partners. This only enlarges the support. It supplies no full-rank relation matrix.

The missing input is still an actually acquired full-rank \(W_0\subseteq L_{O_0}\) with a sufficiently short binary description, or a different proof that a tested proposal meets this condition. A PIP membership oracle, an odd-index class bank, and the polynomial-rank receiver above do not by themselves produce such a matrix. The PR's rational square relations also do not meet this interface without elements and oriented ideal profiles in this held field. No relation-yield, class-independence, productive-parameter, or all-input factoring claim is inferred.
