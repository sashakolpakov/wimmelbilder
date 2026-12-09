# Artin–Schreier packing of integer multiplication

For every positive integer \(N\), its divisor sum is recoverable from the number of affine points on a sparsely described Artin–Schreier hypersurface over a binary field. Its construction and scalar recovery take expected polynomial time in the input length. At fixed dimension, this construction gives an ordinary degree bounded below by a positive power of \(N\). In dimension one, the genus also has this lower bound. The degree estimate applies to every trace representative of the particular circuit phase under an invertible binary affine packing.

## Exact point count

Let \(n=\lceil\log_2(N+1)\rceil\). Use three \(n\)-bit inputs \(x,y,z\), and a Boolean circuit that accepts exactly when

\[
xy=N,\qquad z<x.
\]

The multiplication is an exact \(2n\)-bit product. Schoolbook partial products and additions use \(O(n^2)\) gates, and a bit comparison uses \(O(n)\) gates. Each partial product \(x_i y_j\) has an AND gate with distinct input coordinates. Each input pair with \(xy=N\) has positive \(x,y\le N\), so it contributes exactly \(x\) choices of \(z\). Thus the number of accepted inputs is \(\sigma(N)\).

Write \(w\in\mathbb F_2^s\) for the inputs and gate wires. Impose \(g=O(n^2)\) equations \(G_i(w)=0\), one per gate and one for each required output bit. These have degree at most two. An AND gate with output \(w_o\) contributes \(G_i=w_o+x_i y_j\). The acyclic gate definitions give one wire assignment per accepted input. For binary multipliers \(\lambda\in\mathbb F_2^g\), define the cubic phase

\[
F(w,\lambda)=\sum_{i=1}^g\lambda_i G_i(w).
\]

Summing \((-1)^F\) over the multipliers at fixed \(w\) gives \(2^g\) if all equations hold and zero otherwise. Put \(M=s+g=O(n^2)\). Choose \(1\le b\le M\), \(h=\lceil M/b\rceil\), \(q=2^h\), and \(r=bh-M\). Adjoin \(r\) unused bits and take any invertible binary affine packing of the \(bh\) bits into \(X\in\mathbb F_q^b\). Write \(\operatorname{Tr}\) for the field trace to \(\mathbb F_2\).

Each packed bit is an affine binary linear form in \(X\). The field trace pairing gives such a bit as \(c+\operatorname{Tr}(\sum_j a_j X_j)\). Its polynomial representation has \(O(bh)\) terms of the form \(a_j^{2^i}X_j^{2^i}\), plus a possible constant. To express a nonconstant monomial of \(F\) as one trace, pull one of its at most three affine bit factors inside the trace as an affine field form. For its constant term use a field element with the required trace. Represent each of the remaining at most two bit factors by its trace polynomial and multiply inside the trace. This works because every bit value is a scalar in \(\mathbb F_2\). A constant monomial can also be represented by a constant of the required trace. The procedure gives a polynomial \(P\in\mathbb F_q[X_1,\ldots,X_b]\) with \(\operatorname{Tr}P=F\) at every packed point. It uses \(O(g(b+1)(bh+1)^2)\) sparse terms before combining duplicates, with each exponent written in \(O(h+1)\) bits.

Use the affine equation

\[
Y^2+Y=P(X).
\]

The linear map \(Y\mapsto Y^2+Y\) has kernel \(\{0,1\}\), and its image is the trace-zero subspace. Consequently the number of \(Y\) at a fixed \(X\) is \(1+(-1)^{\operatorname{Tr}P(X)}\). The exact affine count is

\[
\#\{(X,Y)\in\mathbb F_q^{b+1}:Y^2+Y=P(X)\}
=q^b+2^{g+r}\sigma(N).
\tag{1}
\]

One can construct \(\mathbb F_q\) by sampling monic degree-\(h\) binary polynomials and testing irreducibility with Frobenius powers and polynomial gcds. The irreducible fraction is \(\Omega(1/h)\), by the finite-field formula for the number of monic irreducibles. Every test, trace-pairing computation and sparse coefficient operation takes polynomial bit work in \(bh\). For an arbitrary packing, its binary affine matrix can be supplied in \(O((bh)^2)\) bits. The count in (1) has at most \(bh+2\) bits, and its conversion to \(\sigma(N)\) takes a subtraction and an exact binary shift. Direct enumeration of the \(q^b=2^{bh}\) base points, with trace testing and exponentiation by repeated squaring, takes \(2^{bh}\operatorname{poly}(n)\) bit work.

## Degree of the packed phase

Assume \(h\ge3\). For every polynomial \(P\) representing this same phase as a trace on \(\mathbb F_q^b\), put \(d=\deg P\). Then

\[
d\ge 2^{(h-2)/2}.
\tag{2}
\]

Take the AND gate \(G_i=w_o+x_i y_j\). Toggling its multiplier and keeping all other bits fixed translates the packed argument by a fixed vector \(a\). Thus

\[
\operatorname{Tr}(P(X+a)+P(X))=G_i(w).
\]

The polar bilinear form of the right side has binary rank two. Its only quadratic product is that of two distinct input coordinates, and an invertible affine change of coordinates preserves the polar rank.

If \(d\ge q-1\), (2) already holds. Otherwise use the canonical polynomial representation of functions on \(\mathbb F_q^b\) with each exponent in \(\{0,\ldots,q-1\}\). Positive exponents reduce modulo \(q-1\) to positive representatives. Uniqueness follows from the univariate root bound in each variable. Squaring a term whose exponents are all below \(q-1\) rotates the \(h\) binary digits of each exponent under this reduction. Consequently each trace monomial preserves the sum of the binary digit weights of its exponents. The canonical polynomial of a binary quadratic function of the packed coordinates has terms of total digit weight at most two. Indeed, each binary linear form has a linearized trace representation, and a product of two such forms contributes at most two powers of two. A repeated power of two in the same exponent carries to a single bit, including when \(X_j^{2^h}\) reduces to \(X_j\).

Terms of weight greater than two in \(P(X+a)+P(X)\) can therefore be omitted when representing its trace. Their traces cancel separately by canonical polynomial uniqueness. Let \(S=\lfloor\log_2 d\rfloor\). Rotating the two positions in a weight-two monomial by the same Frobenius power, without changing its trace, puts each quadratic term in the form \(\operatorname{Tr}(c X_i X_j^{2^t})\) with \(0\le t\le S\). If the two positions are on one variable their positions are distinct. The same-position terms on distinct variables have \(t=0\).

Using the trace pairing on each coordinate, the polar form defines a block linear operator over \(\mathbb F_2\) with blocks from \(\mathbb F_q\) to \(\mathbb F_q\). Each block is a sum of linearized terms with exponent indices in \(\{0,\ldots,S\}\cup\{h-S,\ldots,h-1\}\). The negative indices come from transposing the trace pairing. Transposing a \(2^t\)-Frobenius term gives a term at \(2^{h-t}\) when \(t>0\). Some block is nonzero because the full polar operator has rank two. If \(2S\ge h\), the claimed bound follows. Otherwise compose that block with output Frobenius \(u\mapsto u^{2^S}\). Its nonzero polynomial function is now given by a linearized polynomial of degree at most \(2^{2S}\). Its kernel therefore has at most \(2^{2S}\) elements and its rank is at least \(h-2S\). The rank of a block is at most the rank of the whole operator, so \(h-2S\le2\). This proves (2).

## Curve genus and source cost

For \(b=1\), eliminate every positive even exponent of \(P\) by repeatedly adding terms \(H^2+H\). In each step a monomial \(c X^{2j}\) is replaced by \(\sqrt c\,X^j\). This is a polynomial change of the \(Y\) coordinate and preserves the trace. The resulting polynomial has odd positive degree \(d'\ge 2^{(h-2)/2}\) by (2). Its odd pole at infinity rules out a rational root of the Artin–Schreier equation even over the algebraic closure of the coefficient field. The corresponding smooth projective curve has one rational point over infinity and genus \((d'-1)/2\). In the extension the single pole of odd order \(d'\) is totally ramified, with different exponent \(d'+1\), yielding the genus by Riemann–Hurwitz. The affine curve is smooth because the derivative in \(Y\) is one. Its count is recovered by subtracting that one point from the projective count. [Lauder and Wan, *Computing Zeta Functions of Artin–Schreier Curves over Finite Fields*, §2.2 and Note 4](https://doi.org/10.1112/S1461157000000681).

For fixed \(b\), \(h\ge3n/b\) from the three inputs alone. Equation (2) gives degree \(N^{\Omega(1)}\), so a dense polynomial presentation already exceeds the desired \(L_N[1/4,O(1)]\) budget. In the curve case the full zeta numerator has degree \(d'-1\). A method that explicitly constructs that many coefficients likewise exceeds the budget. Setting \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\), a packing with degree at most \(\exp(O(Q_N))\) must use \(h=O(Q_N)\) and at least \(\Omega(n/Q_N)\) packed coordinates. This transfers the issue to a growing-dimensional point count.

The [uniform single-count parameter budget](uniform-finite-field-point-counts-and-encoding-costs.md) also fails for this encoding at every packing dimension. Its ambient degree is \(D=\max\{2,d\}\) and its number of variables is \(b+1\). For \(h\ge4\), (2) gives \(\log_2D\ge(h-2)/2\ge h/4\); for \(h\le3\), the same last inequality follows from \(D\ge2\). Therefore
\[
(b+1)\log_2D\ge bh/4\ge M/4\ge3n/4.
\]
This is \(\Omega(\log N)\), exceeding \(O(Q_N)\). Consequently Lauder--Wan's uniform total-degree bound does not certify the target for any such packing. Its Newton-polytope refinement and specialized scalar-count algorithms are outside this conclusion.

A different encoding can impose many trace predicates with degree two by adding variables. The equation \(Y_i^2+Y_i=cX+d_\epsilon\) with \(\operatorname{Tr}(d_\epsilon)=\epsilon\) enforces \(\operatorname{Tr}(cX)=\epsilon\) with exactly two witnesses. Estimate (2) concerns the single packed phase and does not apply to those separate equations. Sparse algorithms for just the scalar count, nonlinear packings, and other exact encodings are also outside the estimate. An isolated count at the target cost remains to be supplied.
