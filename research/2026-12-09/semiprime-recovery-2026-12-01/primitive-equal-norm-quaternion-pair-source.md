# Acquiring an equal-norm pair for a quaternion cross-isometry test

Let \(N=pq\), with distinct primes \(p,q\ge5\). Let \(\mathcal S_N\) be the signed, ordered integer quaternion shell of norm \(N\). The existing [uniform shell sampler](uniform-four-square-and-orthogonal-twins.md) acquires its exact uniform law in expected polynomial bit time. Write \(n=\lceil\log_2(2N)\rceil\).

There is a polynomial-bit-time procedure which, from any acquired \(\alpha\in\mathcal S_N\), either returns a proper factor of \(N\) or constructs distinct, nonopposite, primitive vectors
\[
 \beta_+,\beta_-\in\alpha^\perp\cap\mathbb Z^4,
 \qquad \|\beta_+\|^2=\|\beta_-\|^2=h,
 \qquad (h,N)=1,
 \qquad 0<h\le204N.
\]
The procedure includes all failed gcd tests. It also computes the two primitive pure vectors \(U_\pm=\beta_\pm\bar\alpha\), their binary orthogonal lattices, every integral isometry between those lattices, and the corresponding discriminant multipliers, all in polynomial bit time.

The existence of a useful isometry is not part of this statement. The construction acquires eligible inputs for that test. Its probability of producing a mixed discriminant action remains unproved.

## 1. The equal-norm pair

The shell vector \(\alpha\) is primitive because \(N\) is squarefree. Thus
\(L=\alpha^\perp\cap\mathbb Z^4\) is saturated, has rank three, and has Gram determinant \(N\). Compute an integer kernel basis and apply size-reduced LLL with parameter \(3/4\). Fix all algorithmic tie choices. Let \(u,w,z\) be the resulting basis, and put
\[
 A=\|u\|^2,\qquad C=\langle u,w\rangle,
 \qquad B=\|w\|^2-C^2/A.
\]
Here \(B\) is the second squared Gram--Schmidt length. If the third squared length is \(D\), the LLL inequalities give
\[
 B\ge A/2,\qquad D\ge B/2,\qquad ABD=N.
\]
Consequently
\[
 A^3\le8N,\qquad B\le\sqrt{2N/A}.                 \tag{1}
\]
The input primes imply \(N\ge35\), hence \(A\le2N^{1/3}<N\). Compute \(\gcd(A,N)\). A nonunit gcd is already proper. Continue only when \(A\) is a unit modulo \(N\).

Set
\[
 g=\gcd(A,C)>0,\qquad a=C/g,\qquad b=A/g,
 \qquad v=bw-au.
\]
The convention \(\gcd(A,0)=A\) covers \(C=0\). We have
\[
 \gcd(a,b)=1,\qquad b>0,\qquad v\ne0,\qquad
 \langle u,v\rangle=0,\qquad \|v\|^2=b^2B.
\]
For each \(t\in\{1,2,3,4,5\}\), form
\[
 \beta_+(t)=tb\,u+v,\qquad
 \beta_-(t)=tb\,u-v,\qquad
 h(t)=b^2(t^2A+B).                                \tag{2}
\]
Their common norm is the integer \(h(t)\). In the integral basis \(u,w,z\), their coordinates are
\[
 (tb-a,b,0),\qquad (tb+a,-b,0).
\]
Each coordinate triple has gcd one. They are therefore primitive in \(L\), and saturation makes them primitive in \(\mathbb Z^4\). Their difference is \(2v\ne0\), and their sum is \(2tb\,u\ne0\), proving that they are distinct and nonopposite.

Although \(B\) was written rationally, \(h(t)=t^2b^2A+\|v\|^2\) is an integral quadratic polynomial in \(t\). Its leading coefficient is a unit modulo both input primes, since \(b\mid A\) and \((A,N)=1\). Each prime rules out at most two of the five choices. The five integers are distinct modulo every prime at least five. Therefore at least one choice has \((h(t),N)=1\).

The actual procedure tests the choices in order. If \(1<\gcd(h(t),N)<N\), it returns that factor. If the gcd is \(N\), it skips the choice; that outcome is not a factor. If the gcd is one, it retains the pair. Thus it always factors or retains an eligible pair after at most five tests.

Finally, \(b\le A\), so (1) gives
\[
 \begin{split}
 h(t)&\le A^2(25A+B)\\
     &\le25A^3+\sqrt{2N}\,A^{3/2}
      \le200N+4N=204N.                            \tag{3}
 \end{split}
\]
All intermediate coordinates have \(O(n)\) bits: integer kernel construction and fixed-dimensional LLL have polynomial bit bounds, and (1) also bounds the first two basis lengths. The arithmetic in (2) preserves polynomial written size. No factorization of \(h\), \(A\), or an auxiliary discriminant is assumed.

## 2. The cross-isometry readout

For a retained pair put
\[
 M=Nh,\qquad U_\pm=\beta_\pm\bar\alpha,\qquad
 V_\pm=\bar\alpha\beta_\pm.
\]
These quaternions are pure and have norm \(M\). They are primitive. At a prime outside \(N\), multiplication by \(\alpha\) is invertible, so divisibility of all product coordinates would contradict primitivity of \(\beta_\pm\). At a prime of \(N\), multiplication by \(\beta_\pm\) is invertible, and \(\alpha\) is nonzero. This proves primitivity at every prime.

For a primitive integer three-vector \(U\) of norm \(M\), define
\(K_U=U^\perp\cap\mathbb Z^3\). It is a positive binary lattice of Gram determinant \(M\), with cyclic discriminant group of order \(M\). Choose an integer vector \(z_U\) with \(z_U\cdot U=1\). The class of
\[
 \kappa_U=z_U-U/M
\]
generates that discriminant group and has self-pairing \(-1/M\) modulo \(\mathbb Z\).

Suppose an integral isometry \(\psi:K_{U_+}\to K_{U_-}\) has actually been found. Set
\[
 H_+=Mz_{U_+}-U_+\in K_{U_+},\qquad
 r_\psi=-z_{U_-}\cdot\psi(H_+)\pmod M.           \tag{4}
\]
Then \(\psi[\kappa_{U_+}]=r_\psi[\kappa_{U_-}]\). Indeed, pairing the congruence for \(\psi(H_+)\) with \(z_{U_-}\) reads its coefficient because \(z_{U_-}\cdot(Mz_{U_-}-U_-)\equiv-1\pmod M\). Preservation of the discriminant pairing gives
\[
 r_\psi^2\equiv1\pmod M.
\]
Consequently \(\gcd(r_\psi-1,N)\) is a proper factor exactly when the signs at \(p\) and \(q\) differ. All these computations use only integer kernel bases and rational arithmetic.

The isometry test is also paid. Gauss-reduce both binary Gram matrices. If their first squared lengths differ, they are not isometric. In a reduced target basis \(f_1,f_2\), write its Gram as \((A_0,B_0;B_0,C_0)\), with \(A_0\le C_0\) and \(|2B_0|\le A_0\). A shortest vector \(x=rf_1+sf_2\) satisfies
\[
 A_0(r+sB_0/A_0)^2+s^2(C_0-B_0^2/A_0)\le A_0.
\]
Since the last coefficient is at least \(3A_0/4\), this forces \(r,s\in\{-1,0,1\}\). Test those finitely many nonzero vectors. For each shortest primitive image \(x\), use Bezout to choose a lattice vector \(y_0\) with \(\det(x,y_0)=1\) in this basis. Every possible second image giving an integral basis is \(\epsilon y_0+kx\), with \(\epsilon\in\{1,-1\}\). Its required inner product with \(x\) determines \(k\) uniquely. Test integrality and the required second squared length. This lists every isometry in polynomial bit time. Exact binary reduction is the two-dimensional Euclidean lattice-reduction algorithm; its number of bit operations is polynomial in the Gram entry lengths.

The acquired maps \(\phi_\pm=\operatorname{Ad}_\alpha:K_{V_\pm}\to K_{U_\pm}\) from the [same-pair note](adaptive-three-square-multipliers-and-binary-isometries.md) have identical multipliers: \(+1\pmod h\), \(-1\pmod N\). Therefore \(\phi_-^{-1}\psi\phi_+\) is an acquired cross-isometry between the two \(V\)-lattices with exactly the same multiplier as \(\psi\). This does not make it an automorphism of a single lattice, and it supplies no second independent comparison.

## 3. An explicit reference when the inner-product gcd is small

The construction itself supplies a rational reflection between the two binary spaces. Put \(U_u=u\bar\alpha\) and \(U_w=w\bar\alpha\). Reflection in the normal \(U_u\), followed by negation, is
\[
 T(x)=-x+\frac{2\langle x,U_u\rangle}{NA}U_u.
\]
It sends \(U_+\) to \(U_-\), because the components \(tb\,u\bar\alpha\) and \(v\bar\alpha\) are perpendicular.

For \(x\in K_{U_+}\), the relation
\(U_+=(tb-a)U_u+bU_w\) and \(\gcd(tb-a,b)=1\) show that \(b\mid\langle x,U_u\rangle\). At either input prime, all pure products \(y\bar\alpha\), with \(y\perp\alpha\), lie on a single nilpotent line: their row is fixed by \(\bar\alpha\), and their trace is zero. The vector \(U_+\) is nonzero there. It follows that \(U_u\) is proportional to \(U_+\), so \(N\mid\langle x,U_u\rangle\). Since \((b,N)=1\), we have
\[
 Nb\mid\langle x,U_u\rangle.
\]
Writing this inner product as \(Nb k\), and using \(A=gb\), gives
\[
 T(x)=-x+(2k/g)U_u.
\]
Thus \(g=1\) or \(g=2\) guarantees integrality of the restriction. Equal binary covolumes make it onto. Other values of \(g\) can be tested directly on a basis; no sufficient condition is presumed for them.

When this restriction is integral, its signs at the two input primes are both negative. One way to see the signs is to write, on the binary plane,
\[
 T=\operatorname{Ad}_u\circ\phi_+^{-1}.
\]
The first map extends integrally at primes of \(N\), since \((A,N)=1\), and sends the axis \(V_+\) to \(U_-\); its local discriminant action is positive. The second map has negative action at both primes. Hence this explicit reference is nonmixed.

This observation does not exclude a different mixed cross-isometry. If the reference is integral, any such isometry differs from it by a mixed automorphism of one binary lattice. If the reference fails its integrality test, even that reduction is unavailable. The earlier probability bound with cap \(H\) was \(H N^{-1+o(1)}\); at the present cap \(H=204N\) it gives no useful small upper bound. It is not a reason to discard this policy or to assert a success rate for it.

## 4. The remaining expected-time question

Fix all deterministic choices above, including the first admissible \(t\). Let \(\rho_N\) be the probability, under the actual uniform \(\alpha\) source, that the gcd gates or one of the enumerated cross-isometries produces a proper factor. A trial has polynomial expected bit cost, including acquisition of \(\alpha\), every failed gate, and a negative isometry test. Fresh independent trials therefore have expected cost \(\operatorname{poly}(n)/\rho_N\) when \(\rho_N>0\). This renewal bound does not require the trial cost to be independent of its outcome.

No lower bound of the form \(\rho_N\ge\exp(-O((\log N)^{1/4}(\log\log N)^{3/4}))\) is proved here. The pair-selection law is the explicit pushforward of the original shell source, not a uniform law on equal-norm pairs or on binary ideal classes. The existing clipped three-square sampler has another joint law and is not silently transferred. The statement concerns the stated semiprime inputs; general-input coverage and a complete quarter-exponent factoring theorem remain open.

The pair formula was proposed by the localized-search reviewer. ROOT derived the bound \(204N\); both current reviewers checked it independently. The cross-isometry multiplier and reflection signs were checked by the fiber reviewer and its independent child. No arithmetic instance, factoring run, lattice experiment, solver run, build, or Git operation was used. This is finite source acquisition and readout algebra, not an implemented factoring experiment.
