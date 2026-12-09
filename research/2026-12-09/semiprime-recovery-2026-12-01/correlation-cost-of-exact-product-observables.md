# Correlation cost of exact corrected product observables

Let a nonempty written affine chart over \(\mathbf F_2\) give ordinary binary readouts of two integers \(X,Y\). Let their linear bit-readout spans have dimensions \(a,b\), with intersection dimension \(c\). Their joint bit image then has dimension \(a+b-c\). The images of the two integer readouts have exactly \(2^a,2^b\) values, because ordinary binary encoding is injective.

For the factor-search interpretation, \(N>1\), the operands are positive, and \(L\) bounds their widths and the bit length of \(N\). Write \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\) for sufficiently large \(N\). The finite rank statements themselves do not require a factor to exist on the chart.

Choose rational constants \(u,v\), not both zero, and an arbitrary rational-valued function \(G\) on the chart. Put
\[
F=4(XY-N),\qquad Z=uX+vY+GF.
\]
Suppose \(G\) is a function of a \(t\)-dimensional space of binary linear readings and \(Z\) is a function of a \(k\)-dimensional space of such readings. For Walsh expansions one may take the spans of their nonzero frequency labels; a constant has dimension zero. Then
\[
\boxed{\quad t+k\ \ge\ \min\{a,b,\max(a,b)-c\}.\quad}\tag{1}
\]
No sparsity, coefficient-height, support-discovery, or algorithmic assumption is required for (1). It concerns a function identity on the whole affine chart, rather than just equality on the factor solutions.

## Proof by affine fibers

Let \(P\) be the combined space of the readings used for \(G,Z\), and put \(p=\dim P\le t+k\). On any one of its nonempty affine fibers, \(G=g\) and \(Z=z\) are constant. Restricting by \(p\) affine equations decreases the rank of the joint operand readout by at most \(p\). Therefore the fiber's image consists of exactly \(2^r\) distinct operand pairs for an integer
\[
r\ge a+b-c-p.
\]
All these pairs satisfy the same equation
\[
4gXY+uX+vY=z+4gN.\tag{2}
\]

Any nonzero equation of this bilinear form has at most \(2^a+2^b-1\) solutions on the Cartesian product of the two full operand value sets. If \(g=0\), it is a nonzero affine line, since \((u,v)\ne(0,0)\), and this bound follows immediately. If \(g\ne0\), write it as
\[
(4gX+v)(4gY+u)=4g(z+4gN)+uv.
\]
A nonzero right-hand side permits at most one \(Y\) for each \(X\), and at most one \(X\) for each \(Y\). A zero right-hand side gives the union of one possible vertical and one possible horizontal line, with at most \(2^a+2^b-1\) points. The bound includes singleton operand images.

Since
\[
2^r\le 2^a+2^b-1<2^{\max(a,b)+1},
\]
the integer \(r\) is at most \(\max(a,b)\). Thus \(a+b-c-p\le\max(a,b)\), proving the preliminary bound \(p\ge\min(a,b)-c\).

To sharpen it, write \(U,V\) for the original operand row spaces. There is the following trichotomy:
\[
U\subseteq P,\qquad V\subseteq P,\qquad\text{or}\qquad U+P=V+P.\tag{3}
\]
If one residual operand rank on \(P^\perp\) is zero, one of the first two cases holds. Otherwise both are positive on every fiber. If (2) is a nondegenerate hyperbola, each operand determines the other. Two parameter points with the same \(X\) must have the same \(Y\), and conversely. The kernels of their restricted physical bit maps coincide. The same argument applies to a linear level with both operands varying; a linear level involving only one operand would contradict its positive residual rank.

For a degenerate hyperbola, the parameter fiber is covered by the two affine slices \(X=x_0\) and \(Y=y_0\). Both are proper. Two proper affine subspaces can cover a binary affine space only when they are complementary parallel hyperplanes: each must have at least half the points, and their intersection must be empty. Thus the two restricted kernels again coincide. Equality of these kernels is equivalent to equality of their row spaces modulo \(P\), which is the last case of (3).

The first two cases require \(p\ge a\) or \(p\ge b\). In the third, the image of \(U+V\) in the quotient by \(P\) is the common image of \(U,V\), whose dimension is at most \(\min(a,b)\). Hence
\[
p\ge\dim((U+V)\cap P)\ge a+b-c-\min(a,b)=\max(a,b)-c.
\]
This proves (1), including all degeneracies. It also proves the same bound for the actual combined dimension \(p\), rather than only \(t+k\).

## Consequences for sparse correction searches

If \(G\) has at most \(s\) nonzero Walsh coefficients, then \(t\le s\). Hence any corrected observable of frequency-span rank \(k\) satisfies
\[
s+k\ge\min\{a,b,\max(a,b)-c\}.\tag{4}
\]
This holds even when the correction frequencies and coefficients are chosen arbitrarily after reading \(N\) and the chart. An algorithm for discovering the best sparse correction cannot evade the bound. A dense correction depending on only \(t\) character coordinates is governed by the stronger formulation (1), independently of its coefficient count.

The [shifted-product observable algorithm](../optimizing-a-shifted-product-relation.md) enumerates \(2^k\) values of \(Z\), then solves the quadratic equation \(uX^2-zX+vN=0\) on true pairs, or recovers \(Y=z/v\) when \(u=0\). Its small-rank recovery guarantee remains valid. The present result constrains when a sparse correction can supply that rank. For independent raw operand bit coordinates, \(c=0\). On balanced fixed-length odd operand charts, \(a,b=\Theta(L)\). Thus \(s,k=O(Q_N)\), with \(Q_N=o(L)\), cannot both hold on that chart.

More generally, start from independent operand coordinate cubes of dimensions \(a_0,b_0\), and impose at most \(h\) independent affine equations, retaining a nonempty chart. Its joint image rank is at least \(a_0+b_0-h\), while each operand image rank is at most its original rank. Repeating the proof gives
\[
t+k\ge\min(a_0,b_0)-h.
\]
This statement allows data-dependent choices of those affine equations. It does not include further nonlinear restrictions. Ordinary short affine hashes therefore do not provide the missing dimension reduction for this exact-observable family.

The loss can occur even with one correction character. In the explicit two-sign example of the linked note, take \(A=m+2,C=m,N=AC\), \(X=A+2p,Y=C+2q\) for independent signs \(p,q\), with odd \(m\ge5\). Then
\[
-AX-CY+\frac{pq}{4}\,4(XY-N)=4-A^2-C^2.
\]
Here \(a=b=1,c=0,t=1,k=0\), attaining (1). This is an algebraic illustration of the dimension charge, not a difficult factoring family.

## A stronger bound for a multiplier of small frequency rank

If \(G\) is not the zero function and
\[
t<\min(a-c,b-c),
\]
then
\[
\boxed{\quad k\ge a+b-2c-2t-1.\quad}\tag{5}
\]
This statement uses the frequency-span dimension of the multiplier, not its number of coefficients.

First pin its \(t\)-dimensional frequency space at a value with \(G=g\ne0\). Let \(U',V'\) be the projected operand row spaces and let \(c'=\dim(U'\cap V')\). If \(d_U,d_V,d_{UV}\) denote the dimensions of the intersections of the pinned space with \(U,V,U+V\), respectively, then
\[
\dim U'-c'=a-c-d_{UV}+d_V\ge a-c-t,
\]
and similarly \(\dim V'-c'\ge b-c-t\). Pin the common row space \(U'\cap V'\) as well. The remaining operand spaces are disjoint, of positive dimensions \(A\ge a-c-t\) and \(B\ge b-c-t\).

The nonconstant Fourier frequencies of an ordinary integer bit readout span exactly its physical bit-readout space. One way to see this without assumptions about coefficient signs is through translation periods: the integer is unchanged by a translation exactly when every one of its physical bits is unchanged. The period space is also the annihilator of its Fourier support. Thus, on the last fiber, the nonconstant frequency supports of \(4gX+v\) and \(4gY+u\) span the two remaining operand spaces.

Write these supports as \(D,E\). Since their spans are disjoint, every cross pair \(d+e\), \(d\in D,e\in E\), is distinct and its product coefficient is nonzero. It cannot cancel with a single-factor or constant term. Moreover
\[
\dim\operatorname{span}(D+E)\ge A+B-1.
\]
Indeed, this span contains the difference spans \(\operatorname{span}(D+D)\) and \(\operatorname{span}(E+E)\), each of codimension at most one in its own space. If both lose one dimension, any single cross pair adds the missing common dimension; otherwise their dimensions already sum to at least \(A+B-1\).

Finally, on this fiber,
\[
4gZ=(4gX+v)(4gY+u)-uv-16g^2N.
\]
Its frequency rank is therefore at least \(A+B-1\), while affine restriction cannot increase the original \(k\). This proves (5).

If \(G=0\) and \(uv\ne0\), pinning the original common operand space instead gives \(k\ge a+b-2c\). No such near-sum assertion is made for \(G=0\) with one of \(u,v\) zero. The strict hypothesis in (5) is also essential to its proof: it ensures that neither centered factor becomes a constant zero on the chosen fiber.

For independent operands with row spaces of dimensions \(a,b\), (5) leaves rank at least \(a+b-2t-1\) whenever a nonzero multiplier depends on fewer than \(\min(a,b)\) characters. The minus one can be attained at \(t=0\): take a nonzero constant multiplier, and choose \(u,v\) to center both operands whose nonconstant supports are independent coordinate characters. The surviving cross-pair labels have rank \(a+b-1\).

## What remains open

Large overlap between the operand readout spans can make the right-hand side small. A nonlinear clipping procedure can also replace a large chart by a short list of useful regions without preserving its original affine dimension. Alternatively, a corrected observable might have a more efficient representation than enumeration of its frequency-span values, or the multiplier might have a succinct structure with large frequency rank. These possibilities are outside (1).

The result rules out one proposed parameter combination on unreduced independent operands. It does not lower-bound factoring, the approximate matrix-action list method, or direct contraction of the requested scalar. The research target remains a complete classical per-input \(L[1/4,O(1)]\) algorithm; no such acquisition theorem is established here.
