# A rank-three family with a fixed integral trace remainder

For an odd nonsquare composite \(n\), one can sample a monic irreducible \(F\) of degree \(d=2k\) uniformly from an explicit coefficient box in a rational affine space of dimension at most three. Every sampled polynomial has \(F(0)=n,\ 4^dF(-1/4)=1\), and comes with the same integral quadratic norm witness modulo a written monic polynomial \(S\) of degree \(k-2\) within each chart. One can use **any** eligible clean irreducible \(J_q\) with the prescribed positive midpoint value. Every nontrivial factorization compatible with its endpoint values occurs in that chart. A polynomial-size bank covers all nontrivial factorizations, and every rational split in the bank yields a verified proper divisor. The work is expected polynomial in \(\log n\) at the degrees specified below. The three field directions and the endpoint formula arose in discussions with ROOT, the abundance reviewer and the independent quadratic reviewer. [Consecutive-evaluation norm units](norm-one-units-in-consecutive-evaluation-fields.md) · [Blocked-radix affine sections](blocked-radix-affine-sections-for-consecutive-norm-fields.md)

## A common reference and two endpoint parameters

Write \(Z=\xi(\xi-1),\ l=1+4Z,\ k=3^j\ge9,\ d=2k\), with \(d=O(\log(2n))\). These are the centered variables \(\xi=X-s,\ Z=P(X)+s(s+1)\) of the consecutive-evaluation construction. Every monic \(G\) of degree \(d\) has a unique representation \(A(Z)+\xi B(Z)\), with \(A\) monic of degree \(k\) and \(\deg B\le k-1\). Put \(K=2A+B\). The invariant polynomial \(F\) for the reflection \(\xi\mapsto1-\xi\) satisfies
\[
  F(Z)=G(\xi)G(1-\xi)=A^2+AB-ZB^2=(K^2-lB^2)/4.
\]
At the two integer endpoints \(G(0)=U,\ G(1)=V\), we have \(K(0)=U+V,\ B(0)=V-U\). At the fixed point \(\xi=1/2\), the signed condition \(G(1/2)=2^{-d}\) fixes \(K(-1/4)=2^{1-d}\).

Prescribe the binary polynomial \(h(\xi)=\xi^{2k}+\xi^k+1\). Fix an odd prime \(q\nmid n\) and residues \(u,v\) with \(uv=n\bmod q,\ u\ne v,\ u,v\notin\{\pm1\}\). Hold a monic irreducible \(J_q\) of degree \(d\) with values \(u,v,2^{-d}\) at \(0,1,1/2\), respectively. The following reference uses only these public data. Start with
\[
       G^*(\xi)=\xi^d+(1-2\xi)(\xi^k+1).
\]
It reduces to \(h\) modulo two and has the signed midpoint value. Divide \(J_q-G^*\) by \(2(2\xi-1)\) over \(\mathbb F_q\), lift the quotient coefficientwise to centered integers \(T\), and set \(G_0=G^*+2(2\xi-1)T\). The quotient has degree at most \(d-2\); hence \(G_0\) is monic with both prescribed reductions and the exact signed midpoint. Denote its trace coordinates by \(A_0,B_0,K_0\), its norm by \(F_0\), and its (possibly signed) endpoints by \(U_0,V_0\). Write \(a_0=U_0+V_0,\ b_0=V_0-U_0,\ n_0=U_0V_0\).

Choose any monic integral \(S\) of degree \(k-2\) with \(S(0)=1\). For each compatible \(U,V>1,\ UV=n,\ (U,V)\equiv(u,v)\pmod q\), set
\[
\begin{split}
       x&=U+V-a_0,\qquad y=V-U-b_0,\\
       K&=K_0+Slx,\qquad B=B_0+Sy,\qquad A=(K-B)/2.                 \tag{1}
\end{split}
\]
Both \(x,y\) are multiples of \(2q\), and \(x-y=2(U-U_0)\) is a multiple of \(4q\), since the endpoints are odd. Thus \(A-A_0=S((x-y)+4Zx)/2\) and \(B-B_0\) are integral multiples of \(2q\). The degree of \(Sl\) is \(k-1\). Formula (1) preserves monicity, the signed midpoint and both reductions, while giving exactly \(U,V\) at the endpoints. In particular the **entire pair** \((A,B)\bmod S\) is fixed before either factor is specified.

One can also prescribe arbitrary integral remainder representatives of degrees below \(k-2\) compatible with the two local trace reductions, using \(m=k-2,\ S=Z^m+4Z+1\). In \(\mathbb Z[Z]/S\), \(Z^{-1}=-(Z^{m-1}+4)\) and \(W=Zl=-Z^{m+1}\) is a unit. To replace the remainder of \(A_0\) by the prescribed \(a_*\), add \(2qW L_A\), where \(L_A\) represents \(W^{-1}(a_*-\operatorname{rem}_S A_0)/(2q)\) with degree below \(m\). The division by \(2q\) is coefficientwise on the difference before multiplication by \(W^{-1}\). Do the same for \(B_0\), then use these corrected references in (1). The corrections vanish at both evaluation sites \(Z=0,-1/4\) and have degree at most \(k-1\). Multiplication by \(Z^{-1}\) on the monomial basis has maximum row sum at most five, so applying \(W^{-1}\) costs at most \(5^{m+1}\) in coefficient height. Polynomial-bit representatives suffice, for example the centered coefficient CRT lifts modulo \(2q\).

## The public field space and its law

The product equation becomes \(x^2-y^2+2a_0x-2b_0y=4(n-n_0)\). Expanding the norm in (1) and using this identity yields
\[
\begin{split}
 F_c &=F_0+(n-n_0)S^2l,\\
 F &=F_c+\tfrac12Sl(K_0-a_0S)x-\tfrac12Sl(B_0-b_0S)y+ZS^2l\, x^2. \tag{2}
\end{split}
\]
Let \(\mathcal V\) be the rational span of the three displayed coefficient directions. Each has degree below \(d\), and vanishes at \(0\) and \(-1/4\). The center is integral with the prescribed norm evaluations and reductions since \(n_0\equiv n\bmod 2q\). Every field in \(F_c+\mathcal V\) agrees with \(F_0\) modulo \(S\) over \(\mathbb Q\). For integer fields, monic division makes this an integral identity in \(\mathbb Z[Z]/S\), with explicit witness \(A_0+\xi B_0\). Its norm there is the reduction of \(F\). Equation (2) imposes three independent sampling coordinates at most. The further relation between the coefficients \(x,y,x^2\) describes the planted norms and is not needed to sample a field.

For precision, use the coefficient height \(H\) at least \(2\|F_c\|_\infty\) and large enough for the witnesses in (1). For example let \(X=2n+|U_0|+|V_0|+2\), \(M=\|K_0\|_1+\|B_0\|_1+6\|S\|_1 X+1\), where \(\|\cdot\|_1\) sums absolute coefficients. Then \(\|K\|_1,\|B\|_1\le M\), so \(H=\max(2\|F_c\|_\infty,2M^2)\) suffices. Conversion of the reference from \(\xi\) to trace coordinates uses \(\xi(A+\xi B)=ZB+\xi(A+B)\) and costs at most \(2^{O(d)}\) in height. Thus for the displayed \(S\), polynomial-size \(q\) in \(\log n\), and ordinary centered residue lifts, \(H=n^{O(1)}\). For other written \(S\) or larger supplied remainders the cost includes their bit lengths.

Compute the saturated lattice \(\Lambda=2q(\mathcal V\cap\mathbb Z^d)\) in coordinates below the monic term by rational elimination and Smith normal form. The target is exactly \(\{F_c+w:w\in\Lambda,\ \|F_c+w\|_\infty\le H\}\). This includes the integral fields in (2) because they reduce to \(F_0\bmod 2q\). The center is in the target. In lattice coordinates the symmetric body \(\|w\|_\infty\le2H\) contains all eligible differences, and its quarter dilation is entirely eligible. The exact lattice sampler therefore gives the uniform law at rank at most three in expected polynomial bit work, including degenerate rank. The fixed binary norm reduction makes every output irreducible, as follows from the distinct conjugate factors \(h(\xi),h(1+\xi)\) of its binary pullback. [Exact section and union sampler](exact-lattice-sampling-from-integer-support-and-residue-classes.md) · [Binary irreducibility and factor readout](consecutive-evaluations-in-an-exact-quadratic-norm-field.md)

For a bank, set \(L=\lceil\log_2(2n)\rceil\). Take \(10L\) distinct primes prime to \(2n\) in \([Y,2Y]\), \(Y=\lceil C(L+1)^4\rceil\) with a sufficiently large absolute \(C\). They can be enumerated in polynomial time. For each eligible ordered pair at each prime, sample and retain one irreducible \(J_q\) with the three specified values by uniform monic interpolation and irreducibility testing. The three-site count gives \(O(d)\) expected trials per pair. For every nontrivial ordered \(UV=n\), the nonzero integer \((U-V)(U^2-1)(V^2-1)\) has absolute value below \(n^5\), so some retained prime gives an eligible pair, and (1) works for its actual retained \(J_q\). Conversely the two factors of a rationally split pullback in a chart reduce to \(J_q(\xi),J_q(1-\xi)\). Their values at zero avoid \(\pm1\) and multiply to \(n\), hence each gives a proper divisor in absolute value. A uniform draw on the ordinary union for the retained bank is available as well, by the overlap-corrected lattice sampler. These statements give exact sampling and support. A factor-recovery time from repeated draws also requires an incidence bound for rational splitting. [Three-site prime counts](norm-one-units-in-consecutive-evaluation-fields.md) · [Clean-prime bank](blocked-radix-affine-sections-for-consecutive-norm-fields.md)

There is an endpoint obstruction one degree higher. If \(S\) is monic of degree \(k-1\) with \(S(0)=1\), then \(S(-1/4)\ne0\) by the rational-root theorem. Holding both trace remainders \(a_*,b_*\) fixes \(A=a_*+S(Z+c),\ B=b_*+Se\) up to integers \(c,e\). The signed midpoint fixes \(2c+e\), hence fixes \(K(0)=U+V\). Together with the prescribed product, it permits at most one unordered factor pair.
