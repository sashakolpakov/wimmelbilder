# Primitive slope packets on the modular inverse graph

Let \(q=3^e\), \(e\ge1\), and \((N,3)=1\). Write \(U(q)\) for the units and \(G_q=\{(N/t,t):t\in U(q)\}\), with division modulo \(q\). Let \(F\) be a complex weight on the Cartesian grid \((\mathbb Z/q)^2\). For a weight supplied only on pairs of units, set it to zero whenever either coordinate is a nonunit. This choice matters for an individual Fourier contribution. Write \(e_q(s)=\exp(2\pi i s/q)\) and \(\widehat F(u,v)=\sum_{x,y}F(x,y)e_q(-ux-vy)\).

Choose \(H=3^h\mid q\), \(L=q/H\), and a class \(\beta\bmod H\). Consider all frequencies \((u,v)\) with \(u\in U(q)\) and \(v\equiv\beta u\bmod H\). Equivalently their slopes are all \(\beta+Hk\bmod q\). Their **packet contribution** to \(\sum_{G_q}F\) is
\[
 P_q(H,\beta;F)=q^{-2}\!
    \sum_{u\in U(q),\ v\equiv\beta u\ (H)}
       \widehat F(u,v)\sum_{t\in U(q)}e_q(uN/t+vt).
\]
At \(H\ge 3^{\lfloor e/2\rfloor}\) this entire contribution reduces to at most twelve signed affine-lattice sums, uniformly in the numerical number of slopes \(L\). At smaller \(H\) it is a difference of two modular graph sums restricted to specified operand prefixes. These identities retain the original weight on both coordinates. The local stationary calculation is the one used in the [restricted prime-power Fourier sums](binary-operand-strides-and-sampling-of-balanced-divisor-pairs.md).

## The two physical formulas

Set \(B=3^{\lceil e/2\rceil}\), \(C=q/B\), and \(f(t)=N/t+\beta t\bmod q\) for a chosen lift of \(\beta\). With \(c_q(s)=\sum_{u\in U(q)}e_q(us)=q\mathbf1_{q\mid s}-(q/3)\mathbf1_{q/3\mid s}\), expansion gives
\[
 P_q=q^{-2}\sum_{x,y} F(x,y)K(x,y),\qquad
 K(x,y)=L\!\sum_{t\in U(q),\ t\equiv y\ (L)}c_q(x+\beta y-f(t)).
 \tag{1}
\]
Indeed the sum over \(k\bmod L\) of \(e_q(uHk(t-y))\) is \(L\mathbf1_{L\mid t-y}\). The remaining sign reversal leaves \(c_q\) unchanged. The right side is independent of the chosen lift of \(\beta\).

**For \(L\mid B\), or \(H\ge C\),** split \(t=a+Bj\) into its unit classes modulo \(B\). The expansion
\[
 f(a+Bj)\equiv f(a)+Bj(\beta-Na^{-2})\pmod q
\]
is exact since \(q\mid B^2\). In each primitive character in (1), summing \(j\bmod C\) gives \(C\) copies of the phase at \(a\) if \(\beta a^2=N\bmod C\), and zero otherwise. Thus
\[
 K(x,y)=LC\sum_{\substack{a\in U(B)\\\beta a^2=N\ (C)}}
             \mathbf1_{y\equiv a\ (L)}c_q(x+\beta y-f(a)).
 \tag{2}
\]
For \(C>1\) nonunit \(\beta\) gives no roots. For unit \(\beta\) there are at most two roots modulo \(C\), obtained by testing modulo three and lifting the simple roots one digit at a time. Each has \(B/C\le3\) lifts. For \(C=1\) use both units of \(B=3\) directly. Every term in (2) uses the difference of the two affine conditions modulo \(q\) and \(q/3\) in \(c_q\), with their displayed multipliers. At \(H=q\) there is one slope, \(L=1\), and no restriction on \(y\) in (2). At \(H=C\) the packet already contains \(B\) slopes.

**For \(B\mid L\), or \(H\le C\),** a unit \(y\bmod L\) permits \(t=y+Lj\) with \(j\bmod H\). Expansion about \(y\) contributes \(H\) copies when \(\beta y^2=N\bmod H\) and zero otherwise. Nonunit \(y\) has no such \(t\). With \(S_H=\{y\in U(q):\beta y^2=N\bmod H\}\), the result is
\[
 K(x,y)=q\,\mathbf1_{y\in S_H}c_q(x-N/y),\qquad
 P_q=\sum_{y\in S_H} F(N/y,y)
      -\tfrac13\!\sum_{y\in S_H,\ x\equiv N/y\ (q/3)} F(x,y).
 \tag{3}
\]
The formula for \(K\) means zero off \(S_H\), so it uses \(N/y\) only for units. In the second sum \(x\) is taken modulo \(q\). At \(H=1\), \(S_H=U(q)\). At \(H>1\), \(S_H\) is empty or consists of the two prefixes \(\pm a\bmod H\). Formulas (2) and (3) agree at \(L=B\). For (3) one may enumerate the \(O(1+B/H)\) unit lifts of these prefixes modulo \(B\), also at \(H=1\). On each lift the inverse is affine modulo \(q\), hence also modulo \(q/3\). This prices all the affine lattices in (3).

At a fixed depth the slope classes partition the direction chart. Each parent is the sum of its three children. A signed sibling contrast, for example one child minus half the other two, is the same linear combination of their physical formulas, including each lower-modulus term. Under (3) siblings restrict to disjoint pairs of operand prefixes when they are active. To specify \(\{\pm a\bmod H\}\) take \(\beta=Na^{-2}\bmod H\). For a weight invariant under \((x,y)\mapsto(-x,-y)\), the two prefix contributions agree. A signed packet or sibling contrast by itself need not be a positive subtree mass.

## Summing the affine pieces for the two reciprocal weights

Let \(W_j^q(x)=\sum_{k\in\mathbb Z}(x+kq)^{-j}\) for \(j=2,4\) at a unit \(x\). Set \(F_q(x,y)=W_4^q(x)W_2^q(y)\) on pairs of units, zero elsewhere. The two functions are \((\pi/q)^2\csc^2(\pi x/q)\) and \((\pi/q)^4[\csc^4(\pi x/q)-(2/3)\csc^2(\pi x/q)]\) for \(j=2,4\), respectively. The same operations allow the raw weight \((q/\pi)^6 F_q\). [Periodic reciprocal identities and the fixed rational function](semiprime-recovery-2026-12-01/fixed-bivariate-rational-trace-and-factorization.md)

For clarity, each affine-lattice sum above costs \(\operatorname{poly}(\log q,b)\) bit work at absolute accuracy \(2^{-b}\), also after paying the integer multipliers and normalization. Use representatives in \([1,q-1]^2\), with the four possible unit residue pairs modulo three. Split each axis at dyadic distances from its nearer pole \(0\) or \(q\), then subdivide each shell into a constant number of intervals of length at most one eighth its minimum distance from the pole. Assign integer endpoints once. There are \(O(1+\log q)\) intervals per axis. On a complex disk about each midpoint with radius twice its half-width, the real part stays at comparable positive distance from both poles. The identity \(|\sin(u+iv)|^2=\sin^2u+\sinh^2v\) bounds each reciprocal sine there by \(O(q)\). The normalized weights therefore have sup norm polynomial in \(q\). Univariate Taylor expansion in rescaled coordinates through degree \(O(b+\log q+1)\) gives uniform absolute error below \(2^{-b}q^{-O(1)}\), choosing the constant to pay for both factors, all grid sites and multipliers. The coefficients have dyadic approximations of polynomial bit height. They can be obtained by truncated sine and cosine series about the real midpoint and series inversion. The constant sine has modulus \(\gg1/q\), so even \(O((b+\log q)\log q)\) extra bits for repeated inversion losses are polynomial. Single-site intervals permit direct evaluation.

On each rectangle the product of the two approximants is an ordinary polynomial. Intersect the displayed affine congruences and the unit restrictions by integer linear algebra, substitute a lattice basis, and sum this polynomial on the resulting bounded rational polygon. In fixed dimension two the bit cost is polynomial in the description and numerical polynomial degree. This includes the written slope of each physical line through the bit length of its congruence. Thus (2) has polynomial cost, and (3) costs \(O((1+B/H)\operatorname{poly}(\log q,b))\). For a generic Cartesian \(F\), (1)–(3) still hold, with the actual cost of acquiring its affine sums. [Weighted lattice sums on rational polygons](fine-relative-grams-for-real-affine-powers-on-lattice-polygons.md)

## The primitive aggregate and its normalization

Write \(Z_q(S)=\sum_{y\in S}F_q(N/y,y)\) and \(Z_q=Z_q(U(q))\). When \(e\ge2\) and \(H\le C\), the condition defining \(S_H\) descends to \(q/3\). Every unit downstairs has three unit lifts, and summing \(W_j^q\) over these lifts gives precisely \(W_j^{q/3}\) by absolute convergence. The lower-modulus sum in (3) includes independent lifts of both coordinates. Hence
\[
 P_q(H,\beta;F_q)=Z_q(S_H)-\tfrac13 Z_{q/3}(S_H).
 \tag{4}
\]
For the raw rational weight, writing \(T_q(S)=(q/\pi)^6 Z_q(S)\), the corresponding contribution is \(T_q(S_H)-3^5 T_{q/3}(S_H)\). At \(e=1\) formulas (1)–(3) apply on the three-point axes with zero extension. Use the finite Cartesian table there, which avoids a periodized reciprocal at a zero residue modulo one.

For \(e\ge2\) the other primitive chart, \(3\mid u,\ 3\nmid v\), has vanishing graph transform. Summing lifts of the unit \(t\) by \(3^{e-1}\) forces \(v-uN/t^2=0\bmod3\), which fails. Thus (4) at \(H=1\) is the entire primitive contribution \(P=Z_q-Z_{q/3}/3\). Alternatively compute this same number with (2) on all classes modulo \(H=C\). For \(C>1\) exactly \(\varphi(C)/2\) of these classes have a root, since \(\beta=N/a^2\bmod C\). This is \(\Theta(\sqrt q)\) active packets. The resulting explicit enumeration costs \(O(\sqrt q\operatorname{poly}(\log q,b))\). This count charges all active packets.

In fact this primitive aggregate retains the divisor-sum receiver. Let \(N\ge2\), \(3\nmid N\), \(q\ge64N^2\). Both \(q\) and \(q/3\) exceed \(2N\). For either \(Q=q,q/3\), the signed expansion of the two periodizations yields
\[
 (N^4/2)Z_Q=\sigma_2(N)+E_Q,\qquad 0\le E_Q<32N^4/Q^2 .
\]
There are two sign choices per positive pair on the progressions \(kQ\pm N\), and \(\sigma_2(v)<2v^2\) bounds their tail after removing the central product. In particular
\[
 (3N^4/4)P=\sigma_2(N)+\tfrac32(E_q-E_{q/3}/3).
\]
The absolute discrepancy is smaller than \(192 N^4/q^2\le3/64\). Acquiring \(P\) to absolute error \(1/(16N^4)\) adds at most \(3/64\) after scaling, giving total error less than \(1/8\). Rounding recovers \(\sigma_2(N)\). Equivalently a constant-absolute-accuracy reading of the raw difference \(T_q-3^5T_{q/3}\) suffices at the specified modulus, converting with \((\pi/q)^6\) to the indicated accuracy and paying \(O(\log q)\) guard bits. Taking the least such ternary power keeps \(\log q=O(\log N)\). The one-value divisor-sum reduction gives verified complete factorization in expected polynomial additional work after first removing powers of three. This is a statement about the full weighted aggregate, without a claim that a generally sufficient selection of fewer packets is known. [Full bivariate receiver and divisor-sum reference](semiprime-recovery-2026-12-01/fixed-bivariate-rational-trace-and-factorization.md)
