# Divisor search in an affine lattice with an unfactored period

Let \(N>1\) and supply an affine integer lattice of full rank in the physical \((x,y)\) plane. In row Hermite form write
\[
       x=x_0+az,\qquad y=y_0+sz+Bw,\qquad
       a,B>0,\quad z,w\in\mathbb Z,\qquad \Delta=aB .
\]
All data are written in binary. There is a deterministic algorithm, using the lattice and \(N\), that returns a verified proper divisor if the lattice contains a proper pair \(xy=N\). Its bit cost is
\[
       \left(1+\frac{N^{1/4}}{\max(a,\sqrt B)}\right)
                      \operatorname{poly}(\text{written input length}).
                                                               \tag{1}
\]
In particular \(\max(a,\sqrt B)\ge\Delta^{1/3}\), so a supplied factor-containing lattice of index \(\Delta\ge N^{3/4}\) gives polynomial bit work. Computing row Hermite form from the supplied basis is included. The auxiliary vertical period may be composite with unknown factorization.

The earlier receiver lists the separate local quadratic roots using a supplied factorization of \(B\). Here common divisibility by one quadratic is retained inside a univariate small-root lattice. The [factored-period receiver](factor-candidates-from-a-high-index-affine-lattice.md) can be faster when there are few branches and its actual recovered progression step is particularly large. For antecedents, May and Ritzenhofen combine polynomial equations of different degrees at known coprime moduli by taking powers and remaindering coefficients. The present bound combines a known quadratic congruence with a linear one at a divisor of \(N\) whose size is bounded from below. Related local multiplicity rows and the unknown-divisor receiver are already available in the workspace. [May and Ritzenhofen, Section 3](https://www.iacr.org/archive/pkc2008/49390038/49390038.pdf#page=6) · [Weighted local divisibility rows](semiprime-class-masks/weighted-local-factor-predictions.md) · [Exact-length divisor windows](semiprime-recovery-2026-12-01/factor-recovery-from-affine-outside-window-projections.md)

## The large-area-index case

Check each dyadic band \(X\le x<2X\) for proper operands. On a true pair \(N/(2X)<y\le N/X\). If \(\Delta\ge N\), apply the diagonal scaling \((x,y)\mapsto (Nx,X^2y)\). The resulting rectangle has diameter at most \(2NX\), and the scaled integer lattice has determinant \(N X^2\Delta\ge (NX)^2\). Gauss reduction in dimension two gives a basis \(b_1,b_2\) with \(\|b_1\|\le\|b_2\|\) and \(|\langle b_1,b_2\rangle|\le\|b_1\|^2/2\). Hence \(\|b_1\|^2\le (2/\sqrt3)|\det(b_1,b_2)|\). Lines in the coset parallel to \(b_1\) are spaced by \(|\det(b_1,b_2)|/\|b_1\|\), at least a constant times \(NX\). Only constantly many meet the rectangle. Compute their possible second basis coefficients by extremizing a linear form on its four corners, including the given offset. Along each line the original product equation is at most quadratic in the first integer basis coefficient. Check the integer roots, properness, product and membership. A nonconstant line cannot lie in the positive hyperbola \(xy=N\). All these operations have polynomial bit cost. This argument includes \(N\mid B\).

Assume now \(\Delta<N\). Check \(\gcd(N,aB)\); if it exceeds one it is already a proper divisor. Handle even \(N\) directly. Thus \(N,aB\) are coprime for the rest of the proof. There is no restriction on the factorization of \(a\) or on \(\gcd(a,B)\).

## Decreasing the quadratic degree at the exceptional primes

At a true row the following polynomial vanishes modulo \(B\):
\[
     F(z)=f_2z^2+f_1z+f_0
          =(x_0+az)(y_0+sz)-N .
\]
Compute \(g=\gcd(B,f_0,f_1,f_2)>0\). One has \(g\mid a^2\). Indeed at any prime dividing \(g\), \(x_0y_0\equiv N\) is a unit, so both offsets are units. If the valuations of \(a,s\) differ, \(f_1=a y_0+s x_0\) has the smaller valuation. If equal, \(f_2=as\) has twice the valuation of \(a\). This includes \(s=0\) with infinite valuation. It is a proof by local valuations; the computation uses the single gcd. Put \(C=B/g\), and write \(F/g=Az^2+Tz+K\) with integer coefficients. These coefficients together with \(C\) have gcd one. If \(C=1\), use \(U=V=1\).

For \(C>1\), compute
\[
     U=\gcd(C,A^{\,\operatorname{bitlen}(C)}\bmod C),\qquad V=C/U .
\]
Thus \(U\) contains the full prime powers of \(C\) supported on \(A\), \(\gcd(U,V)=1\), and \(A\) is a unit modulo \(V\) when \(V>1\). This formula includes \(A=0\). If \(\gcd(T,U)>1\), at any prime of this gcd the primitive polynomial has nonzero constant and vanishing higher coefficients. The original lattice has no true pair. Otherwise there is a unique root \(z_U\) modulo \(U\), computable without factoring it. For \(U>1\) iterate
\[
                        z\longmapsto -T^{-1}(Az^2+K)\pmod U
\]
from zero. The difference of two image values is a multiple of \(A\) times the difference of their inputs modulo \(U\). Every application gains at least one order at every prime dividing \(U\), up to its full exponent. After at most \(\operatorname{bitlen}(U)+1\) applications the iterate is fixed, and the same comparison proves uniqueness. For \(U=1\) take \(z_U=0\).

The physical row now has the form \(x=c+bz'\) with \(c=x_0+a z_U,\ b=aU\). If \(V>1\), the residual equation for \(z'\), after substituting \(z=z_U+Uz'\), has leading coefficient \(AU^2\), a unit modulo \(V\); multiplying by its inverse produces a monic quadratic modulo \(V\). Translation of \(z'\) by the start of any block preserves monicity. This reduction can succeed even when \(U\) and \(V\) are both large composites. In all cases
\[
                     b\sqrt V=aU\sqrt V\ge\max(a,\sqrt B)
                                                               \tag{2}
\]
because \(B=gUV,\ g\mid a^2,\ U\ge1\).

## A block with both divisibility conditions

Fix a prospective divisor of exact length \(h+1\), \(1\le h<L=\operatorname{bitlen}(N)\). In a block of progression indices write \(0\le t<X\) and \(x=c'+bt\) after shifting its starting index into \(c'\). Choose a monic linear polynomial \(J(t)=t+c'b^{-1}\bmod N\). At an actual divisor \(p=x\), \(p\mid J(t)\). Write \(G(t)\) for a monic lift over the integers of the translated quadratic modulo \(V\). Then \(V\mid G(t)\) at that word. When \(V=1\), use any monic quadratic and omit modulus-one congruences.

Take \(D=4L,\ m=4h,\ v=D/2\). For every degree \(0\le i<D\), form two integer polynomials of degree \(i\):
\[
 \begin{split}
  A_i(t)&=N^{m-e_i}J(t)^{e_i}t^{\,i-e_i},\qquad e_i=\min(m,i),\\
  B_i(t)&=V^{v-j_i}G(t)^{j_i}t^{\,i-2j_i},\qquad j_i=\lfloor i/2\rfloor .
 \end{split}                                                   \tag{3}
\]
Their leading coefficients are \(n_i=N^{m-e_i}\) and \(v_i=V^{v-j_i}\). Write the leading coefficient of a new degree-\(i\) row as exactly \(n_i v_i\). Choose each lower coefficient by ordinary CRT so that the row agrees with \(v_i A_i\) modulo \(N^m\) and \(n_i B_i\) modulo \(V^v\). These moduli are coprime. Evaluation of every row at a true \(t\) is divisible by \(p^m V^v\). Scale coefficient column \(i\) by \(X^i\). The basis is triangular with determinant
\[
       X^{D(D-1)/2} N^{m(m+1)/2} V^{v(v+1)}.                  \tag{4}
\]
In particular the last exponent is \(2(v+(v-1)+\cdots+1)\); no choice among the local roots of \(G\) has been made.

Use the positive integer block width
\[
 X=2^{\max(0,\ \lfloor h^2/L\rfloor+
             \lfloor(\operatorname{bitlen}(V)-1)/2\rfloor-4)} .
\]
A one-index block is checked directly. Otherwise \(\log_2 X\le h^2/L+\tfrac12\log_2 V-4\) and \(X\) is at least an absolute constant times \(2^{h^2/L}\sqrt V\). The latter lower bound with a smaller constant also holds for \(X=1\). LLL returns a nonzero row combination whose scaled Euclidean norm is at most \(K_{\rm LLL}=2^{(D-1)/4}\det^{1/D}\). Undo the coordinate scaling to obtain its nonzero polynomial \(Q(t)\). At any true \(t\), \(\log_2(\sqrt D K_{\rm LLL}/(p^m V^v))\) is at most
\[
   \tfrac12\log_2 D+\tfrac{D-1}{4}-2(D-1)
        +\tfrac h2-\frac{h^2}{2L}+\tfrac14\log_2 V <0 .       \tag{5}
\]
This follows by substituting the radius bound into (4), using \(p\ge2^h,\ \log_2 N\le L\), and \(V<N\). Since \(|t|<X\), Cauchy–Schwarz bounds \(|Q(t)|\) by \(\sqrt D\) times the same scaled norm. Divisibility forces \(Q(t)=0\) in the integers. All coefficients, moduli, scalings, intermediate row constructions and the LLL output have polynomial bit height. Factor \(Q\) over the rationals, test its integer roots in the block, and verify every candidate by division and, when requested, lattice membership. The nonzero constant case has no roots.

The band \(2^h\le x<\min(2^{h+1},N)\) takes \(O(1+2^h/(bX))\) blocks. Since \(h-h^2/L\le L/4\), the search across all bands has bit cost
\[
            (1+N^{1/4}/(aU\sqrt V))\operatorname{poly}(\text{input}) .
\]
This proves (1) and includes every failed block. Known-modulus powers and the lower bound on the unknown divisor are both used in (5); treating \(F=0\bmod B\) as an exact integer equation would lose the stated guarantee.

The remaining arithmetic input is a sufficiently useful lattice containing a proper factor pair. The explicit index-\(m^3\) construction from a known unit residue \(x=c\bmod m\) has \(g=B=m^2\), so (2) gives the effective stride \(m\) on that family. Lattices with smaller content may give a substantially larger effective stride at the same index. No per-input procedure for selecting a successful lattice within the desired general factoring bound has been established here.
