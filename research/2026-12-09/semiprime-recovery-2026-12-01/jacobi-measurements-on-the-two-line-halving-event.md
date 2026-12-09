# What rational-function Jacobi measurements reveal about the two-line halving event

Use the [two-line source](two-horizontal-lines-local-two-characters.md) with uniform public \(r\bmod N\), \(N=pq\). At a prime \(\ell\mid N\), write \(B_\ell\) for the smooth, accepted locus where the cubic has a unique rational root \(\alpha\). Put \(B=B_p\cap B_q\). On \(B_\ell\) define
\[
 s_\ell=\left(\frac{-\alpha}{\ell}\right).
\]
It equals \(+1\) precisely when \(P\in2E(\mathbb F_\ell)\). Thus \(s_p s_q=-1\) detects the local halving disagreement. The earlier count gives \(\Pr(B)=1/4+O(p^{-1/2}+q^{-1/2})\).

Let \(g_1,\ldots,g_m\) be nonzero rational functions of the parameter with public coefficients modulo \(N\). Assume each numerator and denominator remains a nonzero polynomial at each prime. Let \(D\) be one plus the sum of their numerator and denominator degrees. Write \(V\) for the event that all these functions have unit numerator and denominator. On \(V\), all measured signs \(\tau_j=(g_j(r)/N)\) are publicly computable. Coefficients can depend on \(N\) and on independent setup coins. In this first statement they are fixed before \(r\) is drawn.

For any function \(h:\{\pm1\}^m\to[-1,1]\) with Walsh coefficients \(\widehat h(S)=2^{-m}\sum_x h(x)\prod_{j\in S}x_j\),
\[
 \left|\mathbb E\!\left[{\bf1}_{B\cap V}\ s_p s_q\, h(\tau)\right]\right|
 \ \ll\ \frac{D^2}{\sqrt N}\sum_S|\widehat h(S)|.
 \tag{1}
\]
The constant depends only on the fixed two-line family. The same estimate holds for the disagreement of \(Q\) or \(P+Q\). This is a bound on prediction from the listed signs. It does not cover computations using the numerical value of \(r\) to choose or decode the measurement other than through those signs.

## Why the two local errors multiply

Let \(k\) be the algebraic closure of a sufficiently large residue field and \(K=k(r,\alpha)\). This is the geometrically integral cubic field of the [local character proof](two-horizontal-lines-local-two-characters.md). Take \(z=-\alpha\). Its norm to \(k(r)\) is \((rD_0/2)^2\), where \(D_0=(r-1)(r^2+1)\), and \(z\) is nonsquare in \(K\). For **every** \(a\in k(r)^\times\), \(za\) remains nonsquare in \(K\). Indeed if \(za\) were square then its norm forces \(a^3\) to be square in \(k(r)\). This forces \(a\) to be square and contradicts the class of \(z\). The same proof works for \(D_0-\alpha\) and the product of the two classes, using the earlier independence result.

For \(S\subseteq\{1,\dots,m\}\) put \(g_S=\prod_{j\in S}g_j\) and \(w=\operatorname{disc}_U F(r,U)\). At a separable cubic the unique-root indicator is enforced on the cubic root curve by the factor \((1-\chi_\ell(w))/2\). When it is nonzero there is exactly one rational point in the fiber. Thus the local average of \({\bf1}_{B_\ell\cap V_\ell}s_\ell\chi_\ell(g_S)\) is bounded by the two character sums of \(z g_S\) and \(z g_S w\) on that curve, divided by \(\ell\). Both are geometrically nonsquare by the norm argument. Their double covers are geometrically connected, of genus \(O(D)\) by tame Riemann–Hurwitz. The excluded zeros, poles and bad fibers remove \(O(D)\) points. The difference between the double-cover point count and the base point count is \(O(D\sqrt\ell)\) by the Hasse–Weil bound. Hence each normalized local average is \(O(D/\sqrt\ell)\). [Hasse–Weil for curves](https://kskedlaya.org/weil-cohom/Weil-cohom-6.html)

For a Walsh character indexed by \(S\), the composite average is exactly the product of its two local averages, by uniform CRT sampling. This proves (1) by Walsh expansion. It is important here that the target is the *product* of two local signs. An error from just one side would give a different bound.

## Two consequences for public tests

1. A single Jacobi sign, or the parity of any fixed set of such signs, has Walsh coefficient sum one. Even with total degree \(\exp(O((\log N)^{1/4}(\log\log N)^{3/4}))\), its unnormalized correlation with the halving disagreement on \(B\cap V\) is \(N^{-1/2+o(1)}\). More generally the same conclusion holds for a decoder whose Walsh coefficient sum is within that budget. On balanced inputs the conditioning event still has constant mass since \(\Pr(V^c)\le D(1/p+1/q)\).
2. An adaptive binary sign decision tree of depth \(t\), with total degree at most \(D-1\) on each root-to-leaf path, has unnormalized sign correlation \(O(2^tD^2/\sqrt N)\) on \(B\) and paths with only unit queries. To see this, fix a leaf, its list of functions and its required signs. The indicator of that sign pattern has Walsh coefficient sum one. Apply (1) on this path and sum over at most \(2^t\) leaves. The raw probability of any zero or pole in the queried functions is at most \(O(2^tD(1/p+1/q))\), by a union bound over the paths. This also covers a proper gcd found on those gates. Predictions and branch choices here use only the prior signs, the fixed input and independent coins.

In particular, on balanced inputs with \(D=\exp(O((\log N)^{1/4}(\log\log N)^{3/4}))\) and \(t\le(1/2-\varepsilon)\log_2 N\) for fixed \(\varepsilon>0\), successful unit-only paths in \(B\) retain asymptotically fair disagreement even after any one-bit prediction by this kind of tree, averaged over its leaves. Equivalently the absolute prediction advantage conditional on \(B\) tends to zero, allowing arbitrary handling of nonunit queries. The argument places no restriction on what might be obtained from a measurement in the cubic algebra, a high-degree polynomial given by a short circuit, or a different arithmetic source.
