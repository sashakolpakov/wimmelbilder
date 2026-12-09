# Adaptive three-square multipliers and binary isometries

Let \(N=pq\), where \(p\ne q\) are primes at least five. Use integral quaternion coordinates \(1,i,j,k\), the Euclidean inner product, and quaternion conjugation \(\bar a\). The input \(\alpha\) is uniform on the ordered, signed integral shell \(\operatorname{Nm}(\alpha)=N\). Its cardinality is \(8(p+1)(q+1)\). The earlier [shell sampler](uniform-four-square-and-orthogonal-twins.md) acquires this exact law in unconditional expected polynomial bit time.

After seeing \(\alpha\), one may choose any primitive integral \(\beta\perp\alpha\) with
\[
 h=\operatorname{Nm}(\beta)>0,\qquad (h,N)=1,\qquad h\le H.
\]
No independence or uniformity of this choice is assumed. Put
\[
 U=\beta\bar\alpha=-\alpha\bar\beta,\qquad
 V=\bar\alpha\beta=-\bar\beta\alpha,\qquad M=Nh.
\]
Both products are pure and have norm \(M\). They are primitive: at a prime outside \(N\), multiplication by \(\alpha\) is invertible and \(\beta\) is primitive; at either prime of \(N\), multiplication by \(\beta\) is invertible. For a primitive pure vector \(W\), write
\[
 K_W=W^\perp\cap\mathbb Z^3,\qquad
 L_W=W^\perp\cap\mathbb Z^4=\mathbb Z1\perp K_W.
\]
An isometry has **mixed action** if its induced discriminant actions at \(p\) and \(q\) have opposite signs. The conclusions below concern this discriminant readout, not arbitrary gcd exits or other algorithms.

## The acquired isometry and its exact gluing signs

For a nonzero quaternion \(a\), let \(\operatorname{Ad}_a(x)=ax\bar a/\operatorname{Nm}(a)\) on pure quaternions. Direct multiplication gives
\[
 \operatorname{Ad}_\alpha(V)=\operatorname{Ad}_\beta(V)=U,
 \qquad \beta=\alpha V/N.
\]
Conjugation by the pure quaternion \(V\) fixes its axis and negates its perpendicular plane. Consequently
\[
 \phi:=\operatorname{Ad}_\alpha|_{V^\perp}
       =-\operatorname{Ad}_\beta|_{V^\perp}.
\]
For \(x\in K_V\), the first expression has integral numerator and denominator \(N\), and the second has integral numerator and denominator \(h\). Coprimality makes \(\phi(x)\) integral. The inverse has the corresponding two expressions with \(\bar\alpha,\bar\beta\). Thus
\[
 \phi:K_V\xrightarrow{\sim}K_U
\]
is an explicitly acquired integral isometry, with polynomial bit cost in \(\log N+\log h\).

Here is its gluing action with no sign convention suppressed. Choose \(z_W\in\mathbb Z^3\) with \(z_W\cdot W=1\), and put
\[
 \kappa_W=z_W-W/M\in K_W^*.
\]
Its class generates \(K_W^*/K_W\simeq\mathbb Z/M\), independently of the choice of \(z_W\), and has self-pairing \(-1/M\pmod{\mathbb Z}\). If \(\phi[\kappa_V]=r[\kappa_U]\), then
\[
 \boxed{r\equiv+1\pmod h,\qquad r\equiv-1\pmod N.}
\]
Indeed, at primes dividing \(h\), the integral local extension \(\operatorname{Ad}_\alpha\) sends \(V\) to \(U\), so the discriminant generator is preserved. At primes dividing \(N\), use the integral local extension \(-\operatorname{Ad}_\beta\), which sends \(V\) to \(-U\); the generator is negated. This includes full prime powers in \(h\), and its even part. Thus this particular isometry gives the same sign at both unknown primes, not a proper factor of \(N\).

Any other isometry between these same two binary lattices differs from \(\phi\) by an automorphism of \(K_V\). A mixed readout from such an isometry therefore requires mixed action in \(\operatorname{Aut}(K_V)\), equivalently in \(\operatorname{Aut}(K_U)\). This assertion compares only the single pair arising from this \(\beta\).

## Mixed ternary action forces a binary reflection

For every primitive pure \(W\) of norm \(M=Nh\), the Gram determinant of \(L_W\) is \(M\) and its discriminant group is cyclic. Its local groups at \(p,q\) have order \(p,q\), so an isometry acts there by signs.

A finite-order integral ternary isometry with a nonreal eigenpair has characteristic polynomial
\[
 (X-\epsilon)\Phi_j(X),\qquad \epsilon\in\{1,-1\},\quad j\in\{3,4,6\}.
\]
For a prime at least five, neither possible sign can vanish in the cyclotomic factor. Thus both local discriminant signs must equal \(\epsilon\). A mixed isometry consequently has only real eigenvalues and, up to multiplication by \(-I\), is a reflection.

Let \(v\in L_W\) be its primitive normal and \(D=\operatorname{div}_{L_W}(v)\). The integral-reflection criterion is
\[
 v^2\mid2D,\qquad D\mid v^2,\qquad D\mid M,
 \quad\text{hence}\quad v^2\in\{D,2D\}.
\]
At \(p,q\), the reflection is negative exactly at primes dividing \(D\): if a prime divides \(D\), \(v/\ell\) generates the local discriminant group and is negated; otherwise the reflection is the identity on that group. Mixed action therefore makes \(D\) divisible by exactly one of \(p,q\), in particular \(D\ge5\).

Since the scalar unit belongs to \(L_W\), its pairing with \(v\) gives \(D\mid v_0\). But
\[
 |v_0|\le\sqrt{2D}<D.
\]
Thus \(v_0=0\). The reflection restricts to an integral reflection of \(K_W\). Conversely, every mixed automorphism of \(K_W\) extends by the identity on the scalar line. This proves the equivalence of the mixed-action events in the binary and ternary lattices. The argument does not require \(h\) to be odd or squarefree.

## Counting all adaptive outputs

A positive definite integral binary lattice \(K\) of determinant \(M\) having a reflection has primitive perpendicular eigenvectors \(u,v\). Their span has index \(e=1\) or \(2\): doubling any lattice vector lands in that span, and primitivity excludes either half-axis on its own. If \(a=u^2,b=v^2\), then \(ab=e^2M\). For \(e=1\) the lattice is diagonal. For \(e=2\) its only possible extra coset is represented by \((u+v)/2\). Integrality may exclude this coset but cannot create more choices. Hence there are at most
\[
 \tau(M)+\tau(4M)
\]
isometry classes of reflective binary lattices of determinant \(M\).

Only classes with cyclic discriminant can occur as \(K_W\) for primitive \(W\in\mathbb Z^3\). Fix such a class and a generator of the rank-one lattice \(\langle M\rangle\). The ambient \(\mathbb Z^3\) is obtained by index-\(M\) gluing of \(K\perp\langle M\rangle\) along an anti-isometry of their cyclic discriminant pairings. The possible anti-isometries satisfy one equation \(r^2=c\pmod M\) with \(c\) a unit. There are at most \(4\cdot2^{\omega(M)}\) possibilities, including arbitrary powers of two and odd prime powers. Each glued lattice that is isometric to \(\mathbb Z^3\) has at most \(48\) identifications with it. Other glued lattices contribute nothing. Therefore the number of ordered, signed primitive \(W\) of norm \(M\) with reflective complement is at most
\[
 192\,2^{\omega(M)}\bigl(\tau(M)+\tau(4M)\bigr)=M^{o(1)}. \tag{1}
\]
This is an upper count, not an algorithm enumerating or principalizing all binary classes.

Each possible \(U\) above has at most eight preimages \(\alpha\) of norm \(N\). To see this directly, write \(U=\alpha\lambda=\alpha'\lambda'\), where \(\lambda=-\bar\beta\) and both multiplier norms are coprime to \(N\). At either prime of \(N\), the nonzero rank-one matrices \(\alpha,\alpha'\) have the same image as \(U\). Thus \(\bar\alpha\alpha'\equiv0\) at both primes. The quaternion \(u=\bar\alpha\alpha'/N\) is integral of norm one, so \(\alpha'=\alpha u\); there are exactly eight possible coordinate units.

Sum (1) over \(1\le h\le H\), and divide the preimage bound by \(8(p+1)(q+1)\). For every fixed \(c>0\), uniformly for \(1\le H\le N^c\),
\[
 \boxed{\Pr_\alpha\!\left(\exists\,\beta\text{ satisfying the stated cap and gates, with mixed }\operatorname{Aut}(K_U)\right)
 \le HN^{-1+o_c(1)}.} \tag{2}
\]
The estimate \((Nh)^{o(1)}\) is uniform on this polynomial range by the elementary divisor bound. Since (2) already takes the union over every eligible \(\beta\), it includes arbitrary current-sample-dependent, randomized, or repeated searches under the same cap. It does not condition on a selector returning an output.

## The short primitive multiplier is acquired

The primitive kernel lattice \(\alpha^\perp\cap\mathbb Z^4\) has rank three and covolume \(\sqrt N\). A standard \(\delta=3/4\) LLL basis returns a primitive first vector \(\beta\) satisfying
\[
 0<h=\|\beta\|^2\le2N^{1/3}.
\]
Indeed its Gram--Schmidt lengths obey \(\|b_i^*\|^2\ge2^{-(i-1)}\|b_1\|^2\); multiplying gives \(\|b_1\|\le\sqrt2\,(\sqrt N)^{1/3}\). A basis vector is primitive in the saturated kernel, hence in \(\mathbb Z^4\). Integer kernel construction and LLL have polynomial bit cost here.

Compute \(\gcd(h,N)\). Since \(h<N\) for these inputs, a nonunit gcd is already proper. On balanced inputs, for sufficiently large \(N\), the displayed bound is below \(\min(p,q)\), so coprimality is automatic. This acquires primitive pure \(U,V\), their binary lattices, and the isometry \(\phi\) in polynomial bit time. Nevertheless, (2) with this cap gives at most \(N^{-2/3+o(1)}\) probability for any mixed automorphism, even if the short multiplier is selected adaptively.

## Provenance and scope

The exact shell and quaternion local-line laws are from [uniform-four-square-and-orthogonal-twins.md](uniform-four-square-and-orthogonal-twins.md), read here at SHA256 `f137c8f88c959f86c0302f65cec7004aab802f65d22968a800e7f2ffe132a517`. The primitive-complement discriminant, public isometry readout, and semiprime reflection criterion are from [four-square-complement-automorphism-test.md](four-square-complement-automorphism-test.md), SHA256 `d1d9088d0d8d2a9ce33556687a3dc999b6e0354c943017541904263096a24bf8`. The earlier [orthogonal norm-cone note](four-square-orthogonal-norm-cone.md), SHA256 `0870028eb505c1440003dc48ce9bcd94337ec81178d954e6256008f7ab197bfd`, concerns a different eligible-norm law and is not transferred to the present adaptive source. These three texts were read in full for this note.

ROOT proposed the adaptive binary-count argument; cyclic_completion_review independently checked it and the exact same-pair quaternion gluing signs. No quaternion instance, lattice sample, producer, build, or factoring run was used. The positive acquisition is the short multiplier and explicit binary isometry. The upper bounds concern only mixed discriminant actions for these outputs; they assert neither a factoring runtime lower bound nor an obstruction to other readouts. No comparison involving different choices of \(\beta\) is claimed.
