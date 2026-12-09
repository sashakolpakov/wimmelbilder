# Implementing common-address rank comparisons

Let \(N=pq\) with primes \(3<p<q<2p\). The two-row sampler compares each row at two addresses with its value at a shared pivot for that row. Its original address grid has size \(U\). For the deterministic implementation below, replacing that grid by \(D=UC\), where both native label shifts are integral, changes the power at an integer frequency \(k\) by
\[
             O\!\left(\frac{X(1+b)+|k|}{U}\right).
\]
The estimate includes the sampler's address-based tie breaks. Each original-grid query costs polynomially many bit operations in \(\log N\). In particular the grid error is \(O((1+b)/X)\) at factor-sum and factor-gap frequencies. [Two labeled threshold readings](two-labeled-thresholds-for-the-factor-sum.md)

## A deterministic row evaluator

Use the window, native moduli \(T,C\), output grid \(U\), accuracy \(b=10\lceil\log_2 U\rceil+10\), and smoothing order \(J=b+40\lceil\log_2(2UTC)\rceil+40\) specified in the linked construction. In particular \(X=\lceil\sqrt N\rceil\), \(T\mid U\), and the support radius is \(H=\lfloor9X/4\rfloor\). Write \(e(v)=\exp(2\pi i v)\). The two real native functions on the circle are both of the form
\[
 R_{V,s}(v)=\sum_{(x,V)=1} w(x)e(vx)e(sx^{-1}/V).
\]
For the first row use \(V=T,\ s=Nt\bmod T,\ v=u+c/C\). For the second use \(V=C,\ s=Nc\bmod C,\ v=-u+t/T\). Here \(u\) is the address divided by its grid size. Everything in the evaluator for \(R_{V,s}\) is fixed by \(X,V,s\) and its argument.

Partition the circle into \(M_0\) half-open cells of equal length, with \(M_0\) the least power of two at least \(2^{16}X\). In the queried cell write \(v=(j+z)/M_0\), \(0\le z<1\). Take
\[
 d=\left\lceil\frac{b+\lceil\log_2(5X+1)\rceil+10}{9}\right\rceil,
 \qquad b'=b+4d+10 .
\]
At the \(d+1\) nodes \(z=i/d\), obtain deterministic multiples of \(2^{-b'}\) within \(2^{1-b'}\) of the real row. The native completion applies to these rational linear twists. For large \(X\), its discarded contribution is at most \(V(4X+1)2^{-J}\), which is less than \(2^{-b'-3}\) with the displayed parameters. Evaluating the retained terms to absolute error \(2^{-b'-3}\) and rounding their numerical result gives the stated node data. One may use a fixed integer-arithmetic evaluation rule throughout. For \(X=O(J)\) use the direct finite row sum. This keeps the original window in both cases. [Native completion and numerical accuracy](two-labeled-thresholds-for-the-factor-sum.md#the-rows)

Interpolate the node data by the degree-at-most-\(d\) Lagrange polynomial in \(z\), and add \(2^{-b-4}z^{d+1}\). Denote the resulting piecewise polynomial by \(P_{V,s}\).

* The derivative of order \(d+1\) of the exact row in its circle argument has supremum at most \((4X+1)(2\pi H)^{d+1}\). Interpolation of the exact node values therefore costs at most \((4X+1)(2\pi H/M_0)^{d+1}/(d+1)!\) in uniform error. Here \(2\pi H/M_0<2^{-12}\).
* The sum of the absolute Lagrange basis values on \([0,1]\) is bounded by \(d^d2^d/d!\le(2e)^d\), by bounding each factor \(|dz-i|\le d\). The node errors, interpolation error, and added monomial together give \(\|P_{V,s}-R_{V,s}\|_\infty<2^{-b-1}\).
* Every cell polynomial has degree exactly \(d+1\). For any real level, the equation defining that level has at most \(M_0(d+1)\) solutions on the circle. Including cell boundaries, every threshold indicator has \(O(M_0(d+2))\) possible changes. These bounds also cover isolated equalities and jumps at cell endpoints.

For the dyadic output, all arguments used on either grid, including the native shifts, have denominators dividing \(D=UC\). The local coordinate \(z\) has the same property. In the Lagrange basis the term for node \(i\) is
\[
  \frac{(-1)^{d-i}}{i!(d-i)!}\prod_{h\ne i,\ 0\le h\le d}(dz-h).
\]
Thus all exact rational evaluations of \(P_{V,s}\) on these addresses have a common denominator dividing \(H_*=2^{b'}d!D^{d+1}\). Round down on a fixed dyadic grid with spacing below \(\min(2^{-b-2},1/(2H_*))\). This preserves the order of every pair of distinct evaluations and preserves equalities. It supplies a dyadic approximation within \(2^{-b}\) whose rank comparisons on both address grids agree exactly with those for \(P_{V,s}\). Only the queried cell's nodes are needed. Their argument denominators and \(\log H_*\) are polynomial in \(b+\log N\), so interpolation, rational evaluation, and final rounding have polynomial bit cost.

## Comparing the powers on two address grids

Fix the nuisance labels. For each row on a grid of size \(G\), draw an independent uniform pivot address. At any address \(u\), the row indicator is one if the pair (row value at \(u\), address \(u\)) is lexicographically at most the corresponding pair at its pivot. Addresses have their representatives in \([0,1)\). Each pivot selects an exactly uniform rank for that grid. Write \(I(u;v_1,v_2)\) for the product of the two indicators at \(u\) with pivots \(v_1,v_2\). The power of the lag reading at integer frequency \(k\), conditional on the labels, is the four-dimensional grid average of
\[
   e(-kh) I(u;v_1,v_2) I(u+h;v_1,v_2)
\]
over \(h,u,v_1,v_2\), with addresses taken modulo one. This uses the same two pivots at both tested addresses.

Consider the same integrand on the continuous torus using the unrounded \(P_{V,s}\). Put \(B=M_0(d+2)\). Fix three of the four variables. As the fourth varies, each comparison tests a translated or reflected row against a fixed value, or is constant. There are \(O(B)\) threshold boundaries including possible equalities. The address tie break can change values at these points, and wrapping the address adds at most a constant number of cuts. Hence each one-variable section of the indicator product has variation \(O(B)\), uniformly in the other three coordinates and the native labels. The exponential in the lag coordinate adds at most \(2\pi |k|\) to its variation. For a bounded-variation section the error of the uniform \(G\)-point grid average against its integral is at most its variation divided by \(G\), by summing the oscillation on each grid cell. Replace the four averages successively. The resulting grid-to-integral error is \(O((B+|k|)/G)\). On each of the two grids the dyadic implementation has precisely the same comparisons as this integrand. Taking \(G=U,D\), then averaging over labels, proves the asserted comparison.

The argument also applies separately to the ideal exact rows \(R_{V,s}\), with \(B=O(X)\). A real trigonometric polynomial of degree \(H\) meets any level in at most \(2H\) points unless constant. The coefficient at physical index one is nonzero for these rows. The two grid comparisons, for the ideal row and for the implemented row, each use the same corresponding row function on both grids. A pointwise approximation guarantee by itself gives no estimate comparing the two rank orderings.

On the fine grid \(D\), translating the native argument by \(c/C\) or \(t/T\) and reflecting the second address permute the grid exactly. For any fixed rank, taking the prefix after this permutation or permuting the original prefix can differ only inside the tie at the cutoff. That tie contains \(O(B)\) grid points. Thus each prefix has normalized squared \(L^2\) discrepancy \(O(B/D)\) under this change. Its symmetric difference also gives an \(O(B/D)\) bound on the lag correlation error after averaging over the base address and reusing the ranks. This permits native translated orderings on the fine grid while retaining the literal original-grid tie convention.
