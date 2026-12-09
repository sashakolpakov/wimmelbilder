# Primitive quaternion pair acquisition for arbitrary odd inputs

This extends only the acquisition theorem in [the primitive equal-norm pair source](primitive-equal-norm-quaternion-pair-source.md), using the [uniform-shell construction](uniform-four-square-and-orthogonal-twins.md) and the prime-power cyclic-ideal conventions in [the prescribed-depth source](fractionally-tilted-quaternion-ideal-intersections.md). It does not acquire a useful twin or prove a mixed-isometry success probability. Write \(\mathcal O\) for the Hurwitz order; integer quaternions have coordinates in \(\mathbb Z^4\).

**Acquisition.** Given odd \(N>1\), put \(L=\lceil\log_2(2N)\rceil\), \(T=2L+1\). Polynomial-time primality, perfect-power and trial-division preprocessing can certify a prime or return a proper factor. Otherwise every prime divisor of \(N\) exceeds \(T\). On this branch the procedure acquires an exactly uniform primitive integer quaternion \(\alpha\) of norm \(N\), or a factor exit from its seed. Given that shell draw, it returns a proper factor or distinct, nonopposite primitive vectors
\[
 \beta_\pm\in\alpha^\perp\cap\mathbb Z^4,\qquad
 \|\beta_\pm\|^2=h,\qquad (h,N)=1,\qquad
 h\le[8(2L+1)^2+4]N.                              \tag{1}
\]
All work is expected polynomial in \(L\). The pair-output law is the explicit pushforward of the shell draw through the written gates, possibly conditioned on passing them; no uniformity after factor-dependent selection is asserted. Repeated prime factors are allowed; the perfect-power check is merely an available early exit.

## 1. Uniformity on the primitive shell

Acquire a verified four-square seed \(\alpha_0\) by the routine cited in the uniform-shell source. If its coordinate content \(c>1\), then \(1<c\le\sqrt N<N\), giving a proper factor. Otherwise \(\alpha_0\) is primitive. At \(p^a\Vert N\), its local matrix has Smith invariants \((1,p^a)\), so its norm-\(N\) ideal is cyclic. This concerns primitive generators, not every generator of norm \(N\).

Draw four uniform residues modulo \(N\), forming \(g\), and reject unless \(\gcd(\operatorname{Nm}g,N)=1\). Since \(N\) is odd, integer coordinates parametrize \(\mathcal O/N\mathcal O\) bijectively. Acceptance is
\[
 \prod_{p\mid N}(1-p^{-1})(1-p^{-2})\ge[2(L+1)]^{-1}. \tag{2}
\]
The second product exceeds \(1/2\); ordering the distinct primes proves \(\prod p/(p-1)\le\omega(N)+1\le L+1\).

Compute a Hurwitz right gcd with \(\mathcal O\delta=\mathcal O(\alpha_0g)+N\mathcal O\). Right multiplication by a uniform unit is transitive, with constant stabilizers, on primitive row lines over each \(\mathbb Z/p^a\). Thus the ideal is uniform among the \(\psi(N)=\prod_{p^a\Vert N}p^{a-1}(p+1)\) cyclic norm-\(N\) ideals. Its index \(N^2\) makes its generator's norm \(N\), and cyclicity makes it primitive. Each such ideal has twenty-four norm-\(N\) Hurwitz generators, exactly eight integral ones. Enumerate its unit associates and choose uniformly among those eight. The law is therefore uniform on the \(8\psi(N)\) primitive integral shell points, independently of the particular primitive seed. No evaluation of \(\psi(N)\) or supplied factorization of \(N\) is needed. The Euclidean gcd and fixed-rank arithmetic are polynomial-cost as in the linked source; (2) includes all rejection work.

## 2. Pair construction and the cap

Since \(\alpha\) is primitive, \(\Lambda=\alpha^\perp\cap\mathbb Z^4\) is saturated of rank three and Gram determinant \(N\). Compute a kernel basis and size-reduced LLL basis \(u,w,z\) with parameter \(3/4\). Put \(A=\|u\|^2\), \(C=u\cdot w\), \(B=\|w\|^2-C^2/A\), and let \(E\) be the third squared Gram--Schmidt length. Then
\[
 B\ge A/2,\quad E\ge B/2,\quad ABE=N,\qquad
 A^3\le8N,\quad B\le\sqrt{2N/A}.                  \tag{3}
\]
Thus \(0<A<N\). A nonunit \(\gcd(A,N)\) is proper. Otherwise set
\[
 g=\gcd(A,C),\quad a=C/g,\quad b=A/g,\quad
 v=bw-au,\quad \beta_\pm(t)=tb\,u\pm v.
\]
Here \(\gcd(A,0)=A\). We have \(u\cdot v=0\), \(v\ne0\), \(\gcd(a,b)=1\), and \(h(t)=b^2(t^2A+B)\). The basis coordinates \((tb-a,b,0)\) and \((tb+a,-b,0)\) are primitive. Saturation makes both vectors primitive in \(\mathbb Z^4\); their sum and difference are nonzero.

Test \(t=1,\ldots,T\). The integral quadratic \(h(t)\) has leading coefficient \(b^2A\) coprime to \(N\). Each prime divisor excludes at most two of these distinct residues because \(p>T\). There are at most \(2\omega(N)\le2L<T\) excluded indices in total. Return any proper gcd found, skip gcd \(N\), and retain the first unit choice. Repeated powers do not change this unit test. Since \(b\le A\), (3) gives
\[
 h(t)\le T^2A^3+A^2B\le8T^2N+4N,                 \tag{4}
\]
proving (1). Coordinates and Gram entries have polynomial bit length, and the candidate count is polynomial in \(L\).

## 3. Primitive products and the prime-power line

Put \(U_\pm=\beta_\pm\bar\alpha\), \(V_\pm=\bar\alpha\beta_\pm\), \(U_u=u\bar\alpha\), \(U_w=w\bar\alpha\). These are pure. The first four products are primitive: outside primes of \(N\), multiplication by \(\alpha\) is invertible modulo the prime; at primes of \(N\), \(\beta_\pm\) are invertible and \(\alpha\) is nonzero. Their norm is \(Nh\). Their primitive binary orthogonal lattices and every integral isometry between a supplied pair are acquired by the fixed-dimensional algorithm in the original pair source.

Fix \(p^a\Vert N\), \(R=\mathbb Z/p^a\mathbb Z\). Under \(\mathcal O/p^a\mathcal O\simeq M_2(R)\), the primitive matrix \(\bar\alpha\) has Smith type \((1,0)\). Its row module is generated by a primitive row \(\ell\). Products \(y\bar\alpha\), with \(y\perp\alpha\), have the form \(v\ell\) and trace zero. The equation \(\ell v=0\) defines a free rank-one module, whose generator gives a primitive nilpotent matrix. Since \(\beta_+\) is invertible over \(R\), \(U_+\) is primitive and generates this trace-zero module. Consequently \(U_u=cU_+\) modulo \(p^a\).

For every integer \(x\perp U_+\), this proves \(p^a\mid x\cdot U_u\). CRT gives divisibility by \(N\) without computing its factors. The integral relation \(U_+=(tb-a)U_u+bU_w\) and \(\gcd(tb-a,b)=1\) also give \(b\mid x\cdot U_u\). Since \((b,N)=1\), write \(x\cdot U_u=Nbk\). The original reference reflection therefore restricts to
\[
 -x+\frac{2(x\cdot U_u)}{NA}U_u=-x+(2k/g)U_u.
\]
For \(g=1\) or \(2\) this is integral, exactly as before. This is a divisibility and acquisition statement, not a favorable-action or trial-success estimate.

## 4. Supplied content in the norm-square proposal

For the same primitive \(\alpha\), an integral twin \(\beta\) corresponds exactly to
\[
 \delta=\beta\bar\alpha,\qquad \operatorname{Re}\delta=0,
 \quad\operatorname{Nm}\delta=N^2,
 \quad\delta\alpha\equiv0\pmod N.
\]
Let \(D\) be the coordinate content of \(\delta\). Then \(D\mid N\). A supplied \(1<D<N\) already gives a proper factor, without requiring a complete factorization. If \(D=N\), then \(\delta/N\) is an integral pure unit and \(\beta\) is a left-coordinate twin.

If \(D=1\), the twin is a right-coordinate twin, including at prime powers. Over each \(R\) above, make simultaneous left/right changes taking \(\alpha\) to \(A=\operatorname{diag}(1,0)\), and call the transformed \(\beta\) matrix \(B\). Purity gives \(B_{22}=0\). Primitivity of \(B\operatorname{adj}(A)\) makes \(B_{12}\) a unit. Since \(\det B=0\), we obtain \(B_{21}=0\) and \(\operatorname{adj}(A)B=0\). Undoing the changes and using CRT proves \(\bar\alpha\beta\equiv0\pmod N\). Thus \(\bar\alpha\beta/N\) is an integral pure unit and \(\beta=\alpha\varepsilon\).

Cyclic norm-\(N^2\) ideal generators are primitive, so cannot provide a nonobvious twin this way. A generator of exact content \(D\) is \(D\) times a primitive generator of norm \((N/D)^2\). This describes its type; it does not sample pure generators or select an unknown useful content. No factor-success inference is added to (1).

ROOT proposed the all-input extension and cap. The convex-integer reviewer checked the prime-power argument and norm-square scope. No arithmetic target, lattice experiment, or factoring run was used.

## 5. Optional exact-gcd-three acquisition

The [exact-gcd-three constructor](forced-three-neighbors-and-quaternion-cross-isometries.md), Section 1, extends to these inputs after trial division through \(4L+1\). Use \(4L+1\) twists \(u(t)=u_0+9t w_0+9t^2z_0\), \(0\le t\le4L\), instead of nine, and \(2L+1\) final quadratic norm tests instead of five. The initial modulo-nine construction and Euclidean basis operations are unchanged.

For completeness, the quartic gate remains justified at repeated primes: the discriminant group of the primitive orthogonal lattice \(\alpha^\perp\) is cyclic of order \(N\), so its Gram matrix has Smith invariants \((1,1,N)\) and rank exactly two modulo every \(p\mid N\). The only quadratic relation on \((1,t,t^2)\) is a multiple of the rank-three form \(XZ-Y^2\). Thus the norm quartic is nonzero modulo each remaining prime. There are at most \(4\omega(N)\le4L\) bad indices among the \(4L+1\) distinct residues. Once \(A\) is a unit modulo \(N\), the gcd of its three Gram-row entries is one: any common prime would divide the determinant \(N\). The existing Euclidean step therefore sets \(C=3\) and \(g=3\) exactly. The final norm gates work as in Section 2.

This branch retains polynomial bit cost and primitive products, and Section 3 supplies its full prime-power divisibility. It has only the constructor's coarser bound \(h\le N^{O(1)}(L+1)^{O(1)}\); it does not retain (1). The LLL policy with (1) and the exact-gcd-three policy are separate acquisitions. The beta support reviewer supplied the exact-gcd construction; ROOT proposed these all-input gate counts. No probability of a useful remaining comparison is inferred.
