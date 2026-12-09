# High-rank short pairs and complete cyclic-discriminant tests

This acquires eligible pairs and prices the complete isometry test in variable rank. It does not prove that a useful isometry exists. The seed and lattice primitives are those in [the uniform four-square source](uniform-four-square-and-orthogonal-twins.md) and [the primitive pair source](primitive-equal-norm-quaternion-pair-source.md). No uniform law on a higher-dimensional sphere is asserted.

Let \(N\ge16\) be odd, \(L=\lceil\log_2(2N)\rceil\), and choose
\[
 3\le r\le\lfloor\log_2N\rfloor,\qquad 4\mid r+1,
 \qquad T=2L+1.
\]
Small inputs, primes and perfect powers can be treated by polynomial-time preprocessing. Trial division through \(T\) either returns a proper factor or leaves every \(p\mid N\) greater than \(T\). All assertions below concern that remaining branch. A supplied primitive \(\alpha\in\mathbb Z^{r+1}\) of norm \(N\) suffices. Alternatively, partition \(N\) into \((r+1)/4\) written positive integers and concatenate one four-square seed for each summand. A coordinate content \(c>1\) of the concatenation gives a proper factor, since \(c^2\mid N\). Otherwise this acquires the required primitive \(\alpha\) in expected polynomial bit work. The resulting seed law is only the written construction.

## 1. Acquiring short eligible pairs

The saturated lattice \(\Lambda=\alpha^\perp\cap\mathbb Z^{r+1}\) has rank \(r\) and Gram determinant \(N\). Compute a kernel basis and size-reduced LLL basis with parameter \(3/4\). Let its first two vectors be \(u,w\), and put
\[
 A=\|u\|^2,\quad C=u\cdot w,\quad
 B=\|w\|^2-C^2/A.
\]
The successive squared Gram--Schmidt lengths grow by factors at least \(1/2\). Their product is \(N\), and \(A\ge1\), so
\[
 A\le2^{(r-1)/2}N^{1/r},\qquad
 B\le2^{(r-2)/2}N^{1/(r-1)}.                       \tag{1}
\]
The chosen range of \(r\) makes \(A<N\). A nonunit \(\gcd(A,N)\) is a proper factor. Otherwise define
\[
 g=\gcd(A,C),\quad a=C/g,\quad b=A/g,
 \quad v=bw-au,\quad \beta_\pm(t)=tb\,u\pm v.
\]
Here \(\gcd(A,0)=A\). The primitive basis coordinates \((tb-a,b,0,\ldots)\) and \((tb+a,-b,0,\ldots)\) prove ambient primitivity. The two vectors are distinct and nonopposite, perpendicular to \(\alpha\), and have common norm
\[
 h(t)=b^2(t^2A+B).
\]
The leading coefficient of this integral quadratic is a unit modulo \(N\). Test \(t=1,\ldots,T\), returning a proper gcd, skipping gcd \(N\), and retaining the first unit value. Each prime excludes at most two indices, and \(2\omega(N)\le2L<T\); thus a retained pair exists if no earlier factor exits.

With \(C_r=2^{r/2}N^{1/(r-1)}\), (1) gives \(A,B\le C_r\), hence
\[
 (h,N)=1,\qquad
 h\le(T^2+1)C_r^3
   =(T^2+1)2^{3r/2}N^{3/(r-1)}.                   \tag{2}
\]
In particular \(r=\Theta(\sqrt L)\) gives \(\log h=O(\sqrt L)\). This is a proved size bound, not a smoothness or useful-isometry assertion. Kernel computation, LLL, the norm gates and their written coordinates cost polynomially in \(r,L\).

## 2. A cyclic discriminant with polynomial-size data

Set
\[
 S_\pm=\mathbb Z\alpha+\mathbb Z\beta_\pm,\qquad
 K_\pm=S_\pm^\perp\cap\mathbb Z^{r+1}.
\]
The rank-two lattices \(S_\pm\) are primitive. Indeed, a dependence \(a\alpha+b\beta_\pm=0\) modulo a prime gives \(aN=bh=0\). Since \((N,h)=1\), at least one coefficient vanishes, and primitivity of the other vector forces the other coefficient to vanish. Thus the two-column matrix has primitive image.

Their Gram matrix is \(\operatorname{diag}(N,h)\). The orthogonal-complement discriminant relation in the unimodular lattice \(\mathbb Z^{r+1}\) gives
\[
 \operatorname{rank}K_\pm=r-1,\qquad
 \det\operatorname{Gram}(K_\pm)=Nh,\qquad
 K_\pm^*/K_\pm\simeq\mathbb Z/(Nh).                \tag{3}
\]
Here the last isomorphism is one of abelian groups. The discriminant pairings on the normal lattice and its complement have opposite signs. No rank-one reduction of the entire quadratic form modulo \(N\) is required.

There is also an explicit order-\(N\) generator. Primitivity of \(S_\pm\) permits SNF to find integer \(z_\pm\) with \(z_\pm\cdot\alpha=1\) and \(z_\pm\cdot\beta_\pm=0\). Then
\[
 H_\pm=Nz_\pm-\alpha\in K_\pm,\qquad
 \kappa_\pm=H_\pm/N\in K_\pm^*,\qquad
 \kappa_\pm^2\equiv-1/N\pmod{\mathbb Z}.           \tag{4}
\]
Their classes have exact order \(N\), since \(\alpha\) is primitive, and generate the unique order-\(N\) subgroup in (3).

Given any supplied integral lattice isometry \(\psi:K_+\to K_-\), compute
\[
 u_\psi=-z_-\cdot\psi(H_+)\pmod N.                 \tag{5}
\]
Indeed, \(\psi H_+\equiv u_\psi H_-\pmod{N K_-}\), and \(z_-\cdot H_-\equiv-1\pmod N\). Preservation of (4) yields \(u_\psi^2\equiv1\pmod N\). For odd prime powers the two roots are \(\pm1\), so \(\gcd(u_\psi-1,N)\) is proper exactly when the signs are not synchronized. The kernel bases, SNF, isometry verification and readout cost polynomially in \(r,L\) and the written size of \(\psi\). They use polynomially many matrix entries; there is no Clifford-algebra expansion.

## 3. What the explicit reference supplies

The ambient rational orthogonal map
\[
 T_0=-I+2uu^{\mathsf T}/A
\]
sends \(\alpha\) to \(-\alpha\) and \(\beta_+\) to \(\beta_-\). For \(x\in K_+\), the primitive relation between \(u,w\) gives \(b\mid x\cdot u\). Writing \(x\cdot u=bk\) gives \(T_0x=-x+(2k/g)u\). Thus \(gT_0(K_+)\subseteq K_-\), and \(g=1,2\) guarantees an integral reference; equal covolumes make it onto.

At every \(p\mid N\), \(A\) is a unit, so this reference is locally integral and its order-\(N\) discriminant action is synchronized \(-1\). This also follows directly from (4): \(T_0\kappa_++\kappa_-\) is locally integral. Composing it with reflections in supplied vectors of \(K_+\) whose squared norms are coprime to \(N\) does not change that sign pattern: each reflection is locally integral in the ambient lattice and fixes both normal vectors, hence acts trivially on the order-\(N\) discriminant. This prices and scopes those explicit maps only; it is not a claim about all lattice isometries.

## 4. A fully priced whole-isometry test and its remaining probability

[Haviv--Regev, *On the Lattice Isomorphism Problem*, Theorem 1.1, printed p. 2](https://arxiv.org/pdf/1311.0366), outputs all isometries between two rank-\(n\) lattices in \(n^{O(n)}s^{O(1)}\) time and polynomial space, for input size \(s\). Definition 2.3 and the accompanying discussion on printed p. 6 explicitly permit Gram-matrix input and exact unimodular verification. Apply this theorem to the two acquired integral Gram matrices in (3), and perform (5) on every output. This is an actual complete comparison test, including a negative result, at expected total cost
\[
                  r^{O(r)}\operatorname{poly}(L,r).     \tag{6}
\]
The expectation is for seed acquisition; the quoted isometry algorithm is the stated full-list algorithm. No factorization of \(h\), \(N\), or a discriminant is supplied.

Two rank choices give different proved tradeoffs. At \(r=\Theta(\sqrt L)\), (2) gives \(\log h=O(\sqrt L)\), while (6) costs \(\exp(O(\sqrt L\log L))\operatorname{poly}(L)\). Put \(Q_L=L^{1/4}(\log(L+2))^{3/4}\). Choosing an admissible rank
\[
 r=\Theta\bigl(Q_L/\log(L+2)\bigr)
   =\Theta\bigl(L^{1/4}(\log L)^{-1/4}\bigr)
\]
for sufficiently large \(L\) gives a complete trial of cost \(\exp(O(Q_L))\), but only \(\log h=O(L^{3/4}(\log L)^{1/4})\). Choose the nearest admissible rank \(r\equiv3\pmod4\); bounded exceptional inputs are handled by preprocessing.

Fix the seed policy, partition, LLL ties and first admissible norm gate. Let \(\rho_N\) be the probability that one complete independent trial returns a proper factor, either at a gcd gate or through some enumerated isometry. If \(\rho_N>0\), renewal gives expected work at most the right side of (6) divided by \(\rho_N\); trial cost and success need not be independent. No lower bound on \(\rho_N\), and no all-input quarter-exponent factoring result, is proved. In particular, the norm-size estimate alone supplies neither smoothness nor favorable isometry existence.

ROOT proposed the variable-rank test and identified the full-isometry primary theorem. The convex-integer reviewer derived the rank-two normal-lattice construction and explicit discriminant readout. No arithmetic target or lattice experiment was run.
