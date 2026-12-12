# A rational Witt chart for a prescribed native root

Proof receipt, 12 December 2026. The rational basis below gives a direct lift of a specified finite isotropic plane. It also determines when a secant can change the supplied square root at only some prime factors of the input.

## The prescribed point

Write \(A_N=\{u/v\in\mathbb Q:\gcd(v,N)=1\}\). Let \(N>1\) be odd and nonsquare. Let \(r,t\equiv3\bmod8\) be distinct known prime units with \(2\max(r,t)<N\). Let \(s\) be a positive odd factored integer coprime to \(Nrt\). Assume \(s\) is a square at \(r,t\) and \(rt\) is a square at each prime dividing \(s\). Take \(e=(N/r)(t/r)\), write \(c=e srt\), and supply \(X^2=r/t\bmod N\). Consider the form in its given split ternary basis
\[
 Q'=2eij+N(ta^2-rb^2)+c l^2.
\]
All rational changes of coordinates below and their inverses have coefficients in \(A_N\).

Set \(D=Ns\). Extend \(X\) to a root \(\widetilde X\) modulo \(D\) by square rooting and Hensel lifting at the supplied odd prime powers of \(s\), followed by CRT. The sign \(e\) gives square units \(eD/t\bmod r\) and \(-eD/r\bmod t\). Indeed \(r/t\) square at \(N\) and quadratic reciprocity give \((N/r)=(N/t)\), and \((s/r)=(s/t)=1\). The signed conic certificate gives the lattice of triples \((B,A,z)\) subject to the prescribed line \(B=\widetilde XA\bmod D\) and the two known-prime lines at \(r,t\). Its quotient is cyclic of order \(J=Drt\). Its bilinear form associated with \(tB^2-rA^2-eDz^2\), divided by \(J\), is integral and unimodular. The parity-sublattice shortest-vector construction gives a rational null direction. Its size hypothesis holds since \(2\max(r,t)<D\), and \(D\) remains nonsquare since \(\gcd(N,s)=1\). [Signed conic certificate](short-representations-of-a-signed-input-from-marked-prime-ratios.md)

Make the direction primitive in this lattice basis. By unimodularity, adjoin a vector pairing to one and add a multiple of the direction so that the second vector's value is \(h\in\{0,1\}\). Split off the orthogonal line of norm \(\epsilon=\pm1\). Write \(M\) for the resulting basis matrix in ambient coordinates. In that basis \(q(u)=(-h-\epsilon u^2,2,2u)\) is null. Its lattice content divides two. Divide it out before applying \(M\). Away from \(J\) ambient primitivity follows from \(\det M=\pm J\). At every odd \(p\mid J\), cyclicity gives \(\operatorname{rank}(M\bmod p)=2\). The projective directions of \(q(0),q(1)\) are distinct at \(p\), so at least one is ambient-primitive there.

One deterministic CRT choice suffices. Let \(g=\gcd(J,(Mq(0))_1,(Mq(0))_2,(Mq(0))_3)\), and take \(J_1=\gcd(J,g^{\lceil\log_2(2J)\rceil})\), using modular powering. Take \(u=1\bmod J_1,\ u=0\bmod J/J_1\). The resulting primitive point satisfies \(tB^2-rA^2=eDz^2\). At \(p^h\parallel D\), if \(p\mid A\) the full prescribed line implies \(p^{h+1}\mid tB^2-rA^2\), so \(p\mid B,z\), contradicting primitivity. Thus \(A,B\) are units at \(D\). This construction has polynomial bit complexity in the inputs, in expectation when computing modular roots at the known primes of \(s\). No balance or squarefreeness assumption on \(N\) enters.

Put \(\alpha=rA/(tB)\) and \(d=z/(tB)\). These belong to \(A_N\), with \(\alpha=X\bmod N\), and satisfy \(t\alpha^2-r+cNd^2=0\).

## The rational basis

In residual coordinates \((a,b,l)\) form three columns
\[
 p_+=(\alpha,1,Nd),\qquad p_-=(-\alpha,1,Nd),\qquad
 w=(0,cd/r,1).
\]
The first two are null. The vector \(w\) is orthogonal to each since \(-Nr(cd/r)+cNd=0\). Their basis determinant is \(2\alpha(1-Ncd^2/r)\), a unit at \(N\). Their Gram coefficients are
\[
 [p_+,p_-]=N\kappa,\quad \kappa=-t\alpha^2-r+cNd^2\equiv-2r\bmod N,
 \qquad Q'(w)=\eta=c-Nr(cd/r)^2\equiv c\bmod N.
\]
Consequently the residual form is \(2N\kappa UV+\eta W^2\), with \(\kappa,\eta\) units at \(N\). The original \(l\)-coordinate is \(Nd(U+V)+W\). Both the global rational isotropic lines and the scaling of their pairing are explicit.

For \(k\ge2\) take a full-tail plane modulo \(N^k\), meaning a totally isotropic rank-two direct summand whose tail image modulo \(N\) is a direct-summand line. Work on the supplied root sheet \(X\). Normalize a smooth first column to \(e_i\) by the split ternary and head shears in the finite-plane construction. Each shear and scaling used in this step is the reduction of an exact rational isometry integral at \(N\). Subtract the \(i\)-component from the other column. Orthogonality forces its \(j\)-component to vanish. In the residual basis above its coordinates have \(U\) a unit and \(V,W\) divisible by \(N\). Indeed the tail vanishes modulo \(N\) so \(W=0\bmod N\), and the binary slope \(X\) selects \(p_+\) alone. [Finite isometry components and uniform planes](finite-isometry-components-and-uniform-planes-on-a-minimized-quinary-form.md)

Use the following exact rational isometry, fixing \(U,i,j\),
\[
 W\longmapsto W+NhU,\qquad
 V\longmapsto V-\frac{\eta}{2\kappa}(2hW+Nh^2U).
\]
Its inverse uses \(-h\). Choose an integer \(h\) with \(hU=-W/N\bmod N^{k-1}\). In the new coordinates \(W=0\bmod N^k\). Divide the second column by \(U\) as a change of its finite generator. The residual equation gives a unique \(\delta\bmod N\) such that the second column is \((1,N^{k-1}\delta,0)\). Its quadratic value divided by \(N^k\) is \(2\kappa\delta\bmod N\). This value is well defined for this generator since its gradient is divisible by \(N\).

The defect vanishes exactly when \(\delta=0\). In that case apply the inverse rational isometries to the rational plane \(\langle e_i,p_+\rangle\). Its reduction is the given finite plane. Its rank remains two at every prime dividing \(N\), so saturation over the integers after clearing denominators preserves that reduction. At nonzero defect an exact rational isotropic plane with the given reduction is impossible, as some native prime obstructs even the next lift. The rational scaling \((U,V)\mapsto(uU,u^{-1}V)\) carries \(\delta\) to \(u^{-2}\delta\) after generator normalization. This realizes every prescribed unit-square change by an exact rational isometry when the unit multiplier is given. The construction uses only polynomially many bits in the public data and \(k\log N\).

## The sign of a secant

Take an affine seed \((a_0,d_0)\in A_N^2\) with \(t a_0^2-r+cN d_0^2=0\). Intersect the conic with a line through this seed of rational slope \(U/V\), where \((U,V)=1\). The new first coordinate is
\[
 \frac{-t a_0 V^2+cN a_0U^2-2cN d_0UV}{tV^2+cN U^2}.
\]
If \(\gcd(V,N)=1\), the new coordinate reduces to \(-a_0\bmod N\). If \(N\mid V\), divide both parts by \(N\); \(U\) is a unit at \(N\) and the coordinate reduces to \(+a_0\bmod N\). This includes the vertical line \(V=0\). Thus any secant with a different relative sign across native primes already has \(1<\gcd(V,N)<N\). Every numerator and denominator of a physical short complementary fraction is a native unit. Taking such a ratio as slope gives the first case. These statements concern secants and leave other uses of the complementary-fraction law open.
