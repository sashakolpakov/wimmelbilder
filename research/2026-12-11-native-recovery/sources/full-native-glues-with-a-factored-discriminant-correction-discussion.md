# Full native glues with a factored discriminant correction

This LOCAL continuation gives a full real unimodular lattice with a projective native quadratic action while retaining the determinant of the original input module. A bounded-rank stabilization supplies a fresh factored ideal correction; it does not principalize or cancel the original class. The operation combines the previously acquired arbitrary-residue split-norm source with the discriminant-module calculation for projective Hermitian lattices. Its expected cost is polynomial under the **original random paired-label experiment**, not uniformly conditional on an arbitrarily prescribed field.

Preprocess \(N\) to be odd and prime to \(34\). Put \(n=2M\), where \(M=N\) or \(17N\), and \(O=\mathbb Z[\theta]\), \(\theta^2=-n\). The input is a written positive Hermitian selfdual projective \(O\)-lattice \(\Lambda\), with public determinant ideal \(D=\det_O\Lambda\) in a held determinant coordinate. The form is conjugate-linear in its first argument and the real pairing is \(\operatorname{Re}h\). Start with odd rank \(k\equiv3\pmod4\). An arbitrary odd rank is brought to this congruence by adding at most two standard \(O\)-lines, retaining a determinant-one inclusion. All odd powers in \(N\) are allowed.

The primitive native label is selected first by the existing paired source. The input lattice may then be assembled publicly from independent canonical original rows at that label. Every choice below depends only on those visible rows and public randomness. There is no use of their private halves. A supplied lattice in a fixed external field instead inherits the conditional cost of the split-norm supplier stated in Section 1.

## 1. The supplied residue and the actual split-norm invoice

Hermitian selfduality gives \(\Lambda^\#=\theta^{-1}\Lambda\) for the real pairing. HNF/SNF acquires a basis of the free rank-\(k\) module \(\Lambda/\theta\Lambda\) over \(\mathbb Z/n\mathbb Z\). With written lifts \(w_i\), put
\[
 S_{ij}=\operatorname{Re}h(w_i,w_j)\pmod n,\qquad
 d=\det S\in(\mathbb Z/n\mathbb Z)^\times. \tag{1}
\]
The entire discriminant form is \(S/n\); its real Gram determinant is \(n^k\). This is exactly the calculation in [the projective partial-glue source](/tmp/partial-hermitian-gluing-and-factored-short-line-support-discussion.md), and needs neither a free \(O\)-basis nor a square root of \(d\).

Use only the first output of [native genus lifts of written units](/tmp/native-genus-lifts-of-written-units-and-factored-norm-intertwiners-discussion.md), whose split-norm construction takes an arbitrary visible unit residue. It returns an integral invertible split ideal \(J\), with known prime factorization of its norm \(h\), such that
\[
 h\equiv d\pmod M,\qquad (h,136N)=1. \tag{2}
\]
Its norm is one prime or the product of two known split primes; a repeated prime causes no problem. The \(17\)-residue in the \(M=17N\) branch is set to \(d\pmod {17}\). This is allowed for the \(J\)-only output: the source's fair choice of that residue was needed for its subsequent Haar genus-fiber assertion, which is not used here. Because \(h\) and \(d\) are odd, (2) also means \(h\equiv d\pmod n\).

For clarity, this is **not** a principal norm or prescribed-ray-class request. On \(Q=136N\), complete the desired odd residues by a dyadic unit so that the computable splitting character \(\xi_K\) is \(+1\). The two-arm search tests either one prime in that progression or two primes in the classes \(b,a_0/b\), with \(b\) sampled in \(\ker\xi_K\). Each accepted prime is split. If an exceptional character differs from \(\xi_K\), the second arm supplies favorable progressions. If it equals \(\xi_K\), the conditional field cost can be \(\operatorname{poly}(\log N)/\lambda\), where \(\lambda=\min(1,(1-\beta)\log Q^{C})\). The original paired-label probability is at most a polynomial times \(L(1,\xi_K)\), and \(L(1,\xi_K)\ll(1-\beta)\log^2Q\) cancels that extra cost. The bound is uniform in the visible residue and earlier public history. Thus the acquisition in (2) has expected polynomial cost averaged over the originally selected label. It makes no claim that a fixed exceptional field has polynomial conditional cost, and it does not condition anew on no factor having been found.

No square root of \(d\) modulo \(N\) is requested. Square roots of \(-n\) are computed only modulo the newly known split primes to write \(J\). The source returns those primes with \(O(\log N)\) bits; no factorization of a large unknown norm is hidden.

## 2. Four lines make the discriminant root explicit

Give the ideal line \(J\) the positive Hermitian form
\[
 h_J(x,y)=\bar x y/h.
\]
It is selfdual, since \(J\bar J=(h)\). Also \(J+(\theta)=O\), because \(h\) is prime to \(n\). An ideal Bezout/HNF solve therefore supplies \(a\in J\) with \(a\equiv1\pmod{\theta O}\). This element generates \(J/\theta J\), and its discriminant coefficient is
\[
 h_J(a,a)=\operatorname{Nm}(a)/h\equiv h^{-1}\pmod n. \tag{3}
\]
Indeed \(a=1+\theta b\) makes \(\operatorname{Nm}(a)\equiv1\pmod n\); division by \(h\) is legitimate modulo \(n\).

Set
\[
 \Lambda_1=\Lambda\perp J\perp O^3,\qquad
 B_0=O\perp\Lambda_1,\qquad
 \ell=\operatorname{rank}_O B_0=k+5=4r. \tag{4}
\]
Here the new standard \(O\)-lines have norm form \(\bar x y\). This notation uses \(r=(k+5)/4\), independently of the partial-glue notation. The rank is divisible by four, so the real rank \(2\ell\) is divisible by eight. In the written residue bases the full discriminant Gram is
\[
 T=[1]\perp S\perp[h^{-1}]\perp I_3,\qquad
 \det T=d/h=1\pmod n. \tag{5}
\]
All determinant square roots now needed by the gluing are explicit: the determinant in (5) is literally \(1\), not just a quadratic residue.

Over \(\mathbb Z/M\mathbb Z\), repeated unit pivots and the acquired unit modular norm solver split hyperbolic planes until only two dimensions remain. Keep each change-of-basis determinant. Since \(\ell=4r\), after \(2r-1\) hyperbolic planes the last binary Gram \(C\) satisfies
\[
 -\det C=(\det U)^2\pmod M \tag{6}
\]
for the written full basis change \(U\). After unit diagonalization of \(C\), (6) supplies its final isotropic vector directly. The whole operation is polynomial expected work, with no new unknown-modulus square root.

Modulo \(2\), every nonsingular symmetric bilinear form of even dimension is metabolic: an alternating part is hyperbolic, while a nonalternating part is a direct sum of an even number of unit lines, paired by their sums. Polynomial-size binary linear algebra therefore gives a half-dimensional isotropic subspace for \(T\bmod2\). CRT with the odd construction yields a free isotropic direct summand
\[
 W\subset(\mathbb Z/n\mathbb Z)^\ell,\qquad
 \operatorname{rank}W=\ell/2,\qquad W=W^\perp. \tag{7}
\]
This constructs one actual full glue. It does not sample all local rulings independently.

## 3. Full real unimodularity, quadratic action, and original incidence

View \(W\) in \(B_0/\theta B_0\) using the written lifts, and form
\[
 L=B_0+\{\theta^{-1}w:\ w\bmod\theta B_0\in W\}. \tag{8}
\]
HNF gives its exact basis and inclusion. Isotropy gives real integrality, while
\[
 [L:B_0]=n^{\ell/2},\qquad
 \det_{\mathbb Z}\operatorname{Gram}(B_0)=n^\ell,
 \qquad\det_{\mathbb Z}\operatorname{Gram}(L)=1. \tag{9}
\]
The real form is positive. Multiplication by \(\theta\) preserves \(L\), since \(\theta L\subset B_0\subset L\). It is skew-adjoint and squares to \(-n\). Thus (8) is a fully acquired even-rank integral unimodular real lattice with the actual quadratic action, not a standardization or a uniform-all-gluings promise.

The \(O\)-module \(L\) is projective even at nonmaximal native places. Locally lift the free summand \(W\) to a basis of \(B_0\); (8) divides exactly \(\ell/2\) basis vectors by \(\theta\). This also gives the literal determinant identity in the held ambient determinant coordinate:
\[
 \det_O L=(\theta)^{-\ell/2}\,D\,J. \tag{10}
\]
Consequently the original determinant has incidence one and the only new nonprincipal correction is the actual factored ideal \(J\). In particular an inverse-class carrier has not been substituted. If \(D=\prod_i C_i^{e_i}\) for independent original public rows, exactly those exponents remain in (10). The known scalar and the orientation of every prime factor of \(J\) are retained.

The construction after (2) is polynomial in the input length and \(\ell\). It preserves polynomial heights under growing rank and uses the already priced norm solver only on units. For \(\ell=O(\sqrt{\log N})\), subsequent real orthonormalization and compact pure-spinor content may be invoked under their separate quarter-budget contracts. If their saved comparison is \(J_{\rm spin}^2=(\alpha)\det_O(L)F\), substitution gives
\[
 J_{\rm spin}^2=(\alpha\theta^{-\ell/2})D\,J\,F. \tag{11}
\]
The fresh correction \(J\) and the actual known-support comparison \(F\) both remain. This does not by itself give a half of \(D\), an odd-incidence principal relation, a rational norm-squareclass dependency, or a factor of \(N\).

## 4. The square root encoded by an uncorrected full glue

This last distinction can be read without a distribution argument. For a nonsingular even-dimensional discriminant Gram \(G\) of size \(2s\) over an odd residue ring, a supplied free maximal isotropic summand has a written dual complement. Subtracting half its Gram makes that complement isotropic, so the full change of basis \(V\) satisfies \(V^{\mathsf T}GV=H^s\). Therefore
\[
 (-1)^s\det G=(\det V)^{-2}. \tag{12}
\]
A full free plane thus supplies the explicit discriminant square root \((\det V)^{-1}\). For \(G=[1]\perp S\) and the rank congruence above, this is a root of the original \(d\). The stabilization does not evade (12): it replaces \(d\) by \(d/h=1\), recording the added ideal \(J\). A supplied principal or inverse-class correction would be a different contract. The actual J-only progression source is what makes (8) paid here, while leaving the correction relation visibly open.

All proofs and invoices here are static. No experiments, executable mathematical tests, archive edits, or Git operations were used.

## 5. The already acquired direct half of the corrected determinant

The new geometric output does not add an unpriced arithmetic halving assertion. There is a direct modular root for the same corrected class. Choose a written \(K\)-basis of the original lattice space, let \(H\) be its Hermitian matrix, and retain the determinant ideal \(D\) in that basis. Selfduality gives
\[
 \det H\operatorname{Nm}D=1.
\]
Let \(V\) have columns the residue-basis lifts \(w_i\) in (1), and put \(\gamma=\det V\). This lies in \(D\) and is a local generator at all primes over \(2M\). The determinant of their integral Hermitian Gram is the integer
\[
 \det(V^*HV)=\operatorname{Nm}\gamma/\operatorname{Nm}D
       \equiv d\pmod n. \tag{13}
\]
Indeed reducing an integral Hermitian matrix modulo \(\theta\) gives \(S\); its determinant is rational, and \((\theta)\cap\mathbb Z=(n)\).

Use the existing public good-representative operation to acquire \(D'=(b)D\) locally equal to \(O\) at \(2M\), retaining the scalar \(b\). This does not change the class and needs no factorization of its norm. Set \(\gamma'=b\gamma=\gamma'_0+\theta\gamma'_1\). Its two coordinates are integral at \(2M\), and its real coordinate is a unit at \(M\). Equations (2) and (13) give the explicit certificate
\[
 \operatorname{Nm}(D'J)
  =\operatorname{Nm}(b)\operatorname{Nm}D\,h
  \equiv \operatorname{Nm}\gamma'
  \equiv(\gamma'_0)^2\pmod M. \tag{14}
\]
All rational residues in (14) have \(M\)-unit denominators. Thus [native oriented class halving](/tmp/oriented-class-halving-in-native-quadratic-orders-discussion.md) already supplies a class half of \(D'J\), and its principalizer transfers to a literal half record for \(DJ\). This certificate is acquired from the same public lattice and \(J\); no private half has been consulted. The full lattice (8), its quadratic action, and later geometric readouts are additional physical data, but their existence is not evidence for a stronger scalar halving source.

There is also now an actual simplification of the comparison \(F\) in (11). The [real-unimodular eigenlattice correction theorem](/tmp/halving-the-known-support-correction-between-real-unimodular-eigenlattices-discussion.md), under the specified common-volume and native-unit denominator hypotheses, acquires \(C\), a helper ideal \(R\) supported at the known ramified \(2,17\), and a scalar \(\rho\), with \(F=(\rho)RC^2\). Therefore \(J_{\rm spin}C^{-1}\) is an acquired half of \(DJR\) with its displayed scalar cochain. This removes the real orthonormalization correction, up to the helpers; it still retains the fresh \(J\). Matching that particular half with the direct orientation in (14) is a separate comparison and is not assumed here.

## 6. What a common correction or a scalar reset would certify

For two original selfdual modules with residue determinants \(d_1,d_2\), using the same correction norm \(h\) in two full free gluings requires explicit roots
\[
 r_i^2=d_i/h\pmod M
\]
after absorbing the written residue-basis squares. Their ratio is already a public root of \(d_1/d_2\). The special construction (2) makes each root equal to one by choosing its own norm \(h_i\equiv d_i\); it does not supply a common \(h\) for unrelated visible rows. Conversely any supplied public root of that ratio can be used to transfer one such correction certificate to the other. This is an exact certificate transfer, not a collision-rate claim.

Changing only the selfdual metric on a fixed projective module cannot change this discriminant squareclass. In a held coordinate its determinant is always \((\operatorname{Nm}D)^{-1}\); in a common residue basis the determinant residue is fixed. A new basis multiplies it by the square of its written determinant.

For the concrete scalar-reset proposal, let \(\lambda>0\) be a known-support rational \(M\)-unit. Suppose an actually acquired lattice \(\Lambda'\), agreeing with \(\Lambda\) at the input primes, is selfdual for \(\lambda h\), and let
\[
 \det_O\Lambda'=D F.
\]
Comparison of the two selfdual determinant metrics gives the exact positive rational identity
\[
 \operatorname{Nm}F=\lambda^{-k}. \tag{15}
\]
In a common native residue basis the new determinant residue is \(d'=\lambda^k d\). For odd \(k\), choosing \(\lambda\equiv h/d\pmod M\) makes \(d'/h=\lambda^{k-1}\) a known square, but the genuine module correction \(F\) in (15) remains. If an independent public half of \(F\) with its principal cochain were supplied, its oriented inverse would give a root of \(\operatorname{Nm}F\); multiplying that root by \(\lambda^{(k+1)/2}\) gives a root of \(\lambda\), and hence the missing original relative discriminant root. Known-support selfdual repairs do not provide this class half merely by exposing the rational prime support. These statements apply to the actual acquired reset and its recorded \(F\), not to a hypothetical isometry between different metrics.
