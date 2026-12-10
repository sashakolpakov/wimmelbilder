# Totally real unit fields from a public coefficient parallelepiped

For every odd nonsquare composite \(n\), one can draw a monic irreducible integer polynomial \(F\) of degree \(d\) with **all \(d\) roots real and greater than \(-c/4\)**, while keeping \(F(-b)=n\) and \(4^dF(-c/4)=1\). For each public clean prime the draw is exactly uniform on the eligible integer fields of an explicit full-dimensional parallelepiped in that two-evaluation fiber. It takes expected polynomial bit work. The algorithm needs no test for a rational split. Every nontrivial factorization of \(n\) occurs from a global split in that support for all but the previously specified exceptional primes. This constructs a supported distribution; the frequency of its global splits is open. The symmetric and antisymmetric perturbations and the public coefficient coordinates were developed with ROOT and the independent quadratic auditor. [Norm-one unit and clean-prime source](norm-one-units-in-consecutive-evaluation-fields.md) · [Earlier real-place sampler](real-place-square-tests-on-consecutive-evaluation-fields.md)

## An affine box that contains the desired norms

Use the linked parameters \(d=2k\), \(k=3^j\ge9\), \(b=s(s+1)\ge6\), \(C=2s+1\), \(c=C^2=4b+1\), \(P(X)=X^2-CX\), and \(b^k\ge n\). Hold the chosen clean prime \(q\asymp(\log n)^4\) fixed. All fields have the prescribed irreducible binary reduction. The unit source gives a public monic particular polynomial \(F_1\) of the required binary reduction and both exact evaluations, independent of \(q\). It can have height \(O(b^3)\): in its critical-coordinate construction the rounded particular \(E\) has low coefficients of size \(O(c)\) and top coefficient \(O(c^2)\) when the critical root is 1. Write \(W=(Y+b)(c+4Y)\). All fields of this fiber have unique form \(F_1+2WZ\), \(\deg Z\le d-3\).

For a true nontrivial split \(UV=n\) and any clean prime good for this split, the unit source provides an integral plant \(G_0=A_0(P)+XB_0(P)\). It has the required reductions, \(G_0(s)=U,\ G_0(s+1)=V\), and \(2^dG_0(C/2)=1\). Write \(F_p\) for its integer norm polynomial, so that \(F_p(P)=G_0(X)G_0(C-X)\), and put \(K_0=2A_0+CB_0\). Choose a public integer \(M\ge1\) bounding \(\|F_1\|_\infty,\|K_0\|_\infty,\|B_0\|_\infty\) and \(\|(F_p-F_1)/(2W)\|_\infty\) for **every** such plant supplied by that construction. Its public trace and height bounds permit \(M=(bqk)^{O(1)}\). For the quotient it suffices to use \(\|F_p\|_\infty+\|F_1\|_\infty\), since the constant term \(bc\) of \(W\) exceeds the sum \(c+4b+4\) of its other coefficients by more than one. An index of maximum quotient coefficient proves this bound directly.

Set \(m=k-2\) and let \(D(Y)=U_m(Y/2)\) be the monic integer Chebyshev polynomial given by \(D_0=1,D_1=Y,D_i=YD_{i-1}-D_{i-2}\). It has coefficient one-norm at most \(2^m\), and all its roots lie in \((-2,2)\). Define two public perturbations depending on positive integers \(\sigma,\Lambda\), to be fixed below,
\[
 S=2q\sigma W,\qquad A=2q\Lambda(Y+b)D,\qquad
 F_{\rm cen}=F_1+S^2-(c+4Y)A^2 .                                          \tag{1}
\]
This center is still monic of degree \(d\) and lies in the original two-evaluation and binary fiber. Our field takes the form
\[
       F=F_{\rm cen}+2W(R+DQ),\qquad \deg R<m,\quad\deg Q\le k-1 .          \tag{2}
\]
Euclidean division by the monic \(D\) identifies these coordinates bijectively with the full \(d-2\) dimensional integral fiber.

To verify support, modify the plant to \(G=G_0+S(P)+(2X-C)A(P)\). The additions preserve monicity, both original endpoints, both reductions and the signed critical value. Its field is given by (2), with
\[
 R+DQ=(F_p-F_1)/(2W)+q\sigma K_0-q\Lambda D B_0 .                          \tag{3}
\]
In particular the large last term changes only the quotient \(Q\). For any dividend of degree at most \(d-3\), division by \(D\) gives quotient and remainder heights at most \(2^{6d}\) times its height. Indeed the reciprocal of the reversed monic divisor is \(\prod_{i=1}^m(1-u_i z)^{-1}\) with \(|u_i|<2\). Its coefficient of degree \(a\le d\) is bounded by \(2^a\binom{m+a-1}{a}\le 2^{3d}\). Convolution bounds the quotient, and multiplication back by \(D\) bounds the remainder.

Put \(E=2^{6d}(M+1)\), \(V_R=E(1+q\sigma)\), \(V_Q=E(1+q\sigma+q\Lambda)\). For each symbol \(i=R,Q\) use the integer interval \([-L_i,L_i-1]\) with \(L_i=q\lceil(V_i+1)/q\rceil\). It contains every integer of absolute value at most \(V_i\) and has equal numbers of slots in every class modulo \(q\). Equation (3) and the division bound put every modified plant in this same public parallelepiped.

## Every member has the required real roots

The \(m\) positive-sign test sites are the zeros \(u_j=2\cos(j\pi/(m+1))\) of \(D\), for \(1\le j\le m\). Between them and just outside both extremes use \(m+1\) negative-sign sites \(2\cos((j+1/2)\pi/(m+1))\) for \(0\le j\le m\). The sine formula for \(U_m\) gives \(|D|\ge1\) at these latter sites. Also use \(-b-1/8,-b+1/8\) as negative-sign sites. The two prescribed evaluations at \(-c/4=-b-1/4\) and \(-b\) are positive.

At a zero of \(D\), \(W\ge1\), \(|F_1|\le2^{d+1}M\), and \(|R|\le2^d L_R\). Take \(\sigma\) to be the first dyadic integer \(1,2,4,\ldots\) satisfying
\[
                       4q^2\sigma^2>2^{d+2}(M+L_R).                        \tag{4}
\]
The \(S^2\) term makes (2) positive at every one of these sites, uniformly in \(Q\).

At a negative-sign site put \(a=Y+b,\ v=c+4Y>0\). Divide (2) by \(v a^2 D^2\). For negativity it suffices that \(4q^2\Lambda^2\) exceed
\[
 \frac{|F_1|}{v a^2 |D|^2}+\frac{4q^2\sigma^2 v}{|D|^2}
        +\frac{2|R|}{|a| |D|^2}+\frac{2|Q|}{|a| |D|}.                       \tag{5}
\]
A public common upper bound is \(2^{8d}(b+1)^4(M+q^2\sigma^2+L_R+L_Q)\). On \([-2,2]\) this follows from \(|D|\ge1\), \(|a|\ge b-2\), \(c-8\le v\le c+8\), and geometric-series coefficient bounds at modulus two. At \(-b\pm1/8\), \(|a|=1/8\), \(1/2\le v\le3/2\), \(|Y|\le2b\) and \(|D|\ge(b-17/8)^m\ge(b/2)^m\). Bound \(|F_1|,|R|,|Q|\) by their respective heights times \((d+1)(2b)^d,(d+1)(2b)^{m-1},(d+1)(2b)^{k-1}\). In (5) the largest remaining powers of \(b\) in these three terms are \(b^4,1,b\), respectively, since \(d-2m=4\) and \(k-1-m=1\). This proves the common bound also at these two sites. Choose \(\Lambda\) by doubling until \(4q^2\Lambda^2\) exceeds that bound.

Both doubling tests use only integers. Their left sides are quadratic and their right sides grow at most linearly in the parameter being selected. The displayed bounds give \(\sigma,\Lambda\le (bqk)^{O(1)}\exp(O(d))\), including the ceilings in the radii. No trigonometric numbers need to be evaluated by the sampler.

There are three sign changes from \(-c/4\) through \(-b-1/8,-b,-b+1/8\). Farther right the \(m\) positive Chebyshev sites alternate between \(m+1\) negative sites in increasing order, giving \(2m\) more sign changes. After the final negative site the monic polynomial tends to positive infinity, giving one last change. These \(3+2m+1=d\) disjoint open intervals are all to the right of \(-c/4\). Each contains exactly one simple real root of every polynomial (2) in the box. In particular the norm-one unit \(c+4\alpha\) is positive at all \(d\) embeddings, and the field is totally real.

## Drawing the uniform field and retaining the split

Given the prime \(q\), draw one uniform eligible \(F_q\) by the fixed-critical-unit local sampler, using both possible local signed values. Divide \((F_q-F_{\rm cen})\) by \(2W\) in the prime field. The numerator vanishes at both distinct roots of \(W\). Dividing the resulting polynomial by monic \(D\) gives the unique residue vectors for \(R,Q\), even if \(D\) has repeated roots modulo \(q\). In each public interval draw an independent uniform rank in the prescribed class. All classes have the same slot counts, the coordinates are injective, and the local sampler was uniform. This draws exactly the uniform law on the clean integer fields of the parallelepiped for that prime. It uses no rejection on real roots or any detection of a rational norm factor.

The heights in (1) and (2) are at most \((bqk)^{O(1)}\exp(O(d))\), by coefficient convolution and \(\|D\|_1\le2^m\). All bounds, samples and outputs have polynomial written size. The modified plant has the original integer evaluations \(U,V\), so it belongs to the support for every prime good for that pair. Conversely any rational split gives proper divisors of the original input by the clean-prime rule. At the native radix the output heights are \(b^{O(1)}\). At radix six they are \(\exp(O(d))\). Exponential height is necessary in that fixed-radix comparison: for a totally real algebraic integer of degree \(d>1\), Schinzel's bound gives Mahler measure at least \(((1+\sqrt5)/2)^{d/2}\), while the measure of a monic polynomial of height \(H\) is at most \(\sqrt{d+1}H\). [Schinzel's bound as stated by Smyth](https://doi.org/10.1017/S1446788700016426)
