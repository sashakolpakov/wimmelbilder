# A cube-root algorithm for the fixed-height product resolvent

Given \(N\ge2\), rational \(|s|\le1/64\), and \(b\ge1\), one can compute
\[
        H_N(s)=\sum_{x,y=1}^N\frac{x}{1+(xy-N-s)^2}
\]
with absolute error \(2^{-b}\) in deterministic bit work \(O(N^{1/3}\operatorname{poly}(L,b,\operatorname{bits}(s)))\), where \(L=\operatorname{bitlen}N\). The same bound holds on an arbitrary supplied axis subrectangle, with mark \(1\) or \(x\). The algorithm integrates across both operands, including sites exactly on the product threshold. Its numerical cube-root cost exceeds the proposed subexponential factoring budget. Sladkey gives the geometric cube-root precedent for ordinary divisor summatory counts. The block construction used here comes from the earlier proof for quotient parities. [Sladkey](https://arxiv.org/abs/1206.3369) · [Rational-line blocks](rational-lines-for-the-free-carry-correlation.md#a-constant-number-of-integer-lines-per-block)

## Exact polynomial moments in a clipped hyperbola prefix

For an integer threshold \(t>0\) and a rectangle of positive integer operands at most \(N\), consider the region \(xy\le t\). Compute all integer monomial sums through a supplied degree \(d\) in \(O((1+t^{1/3})\operatorname{poly}(d,\log(t+2),L))\) bit operations. An empty prefix, including \(t\le0\), contributes zero. Split into \(x\le y\) and \(y<x\), and exchange coordinates in the second region, including the original bounds and the monomial exponents. The smaller coordinate \(x\) is now at most \(\lfloor\sqrt t\rfloor\). All strip computations retain the given bounds and the chosen strict or nonstrict diagonal inequality.

Set \(T=\lceil t^{1/3}\rceil\). For \(x<T\), sum on the clipped interval ending at \(\lfloor t/x\rfloor\) by integer power sums. For a block beginning at \(A\ge T\), let \(h=\lfloor A/T\rfloor\), use the integers in \([A,A+h)\) up to the final endpoint, and choose coprime \(p,q\) by continued fractions with \(1\le q\le h\) and \(|p-qt/A^2|\le1/h\). With \(V(x)=px+qt/x\), set \(K=\lfloor V(A)\rfloor-1\). For \(0\le u<h\),
\[
   V(A+u)-V(A)=(p-qt/A^2)u+\frac{qtu^2}{A^2(A+u)} .
\]
The two terms have absolute values at most one and the second is nonnegative. Consequently \(K\le V(x)<K+4\) throughout the block. All sites in the clipped polygon \(px+qy\le K\) are in the desired prefix. Their polynomial moments are exact fixed-dimensional lattice sums, polynomial in the numerical degree and input bit size. Integer endpoints implement all open facets. Segments and isolated sites admit ordinary one-dimensional or direct evaluation. [De Loera et al., weighted generating functions and evaluation at one](https://arxiv.org/pdf/0706.2354#page=4)

Each other admitted site lies on one of the four listed levels \(px+qy=z\), \(K<z\le K+4\). On this line impose \(px\equiv z\bmod q\) and all the linear clips. The product inequality is exactly \(p x^2-zx+qt\ge0\). Its integer solutions on the progression give at most two intervals with endpoints obtainable by exact quadratic comparisons. Each monomial becomes an ordinary polynomial in the progression index. This includes equality \(xy=t\) and the cases \(q=1\) or \(p=0\). At most \(O(T)\) blocks begin on each dyadic scale since \(h\ge A/(2T)\). Accumulate integer monomial sums as the blocks are processed. Each final moment has \(O((d+2)L)\) bits. This keeps the bit cost of the accumulation independent of any common denominator across blocks.

## Approximating the resolvent on complete regions

Partition both operands into dyadic integer intervals, clipped to the input rectangle. Write \(A,B\) for their original lower dyadic endpoints and \(P=AB\), so \(P\le n=xy<4P\) on their product. If \(P\ge2(N+1)\), put \(c=5P/2\), \(w=N+s+i\). On that entire rectangle
\[
        \frac{|n-c|}{|c-w|}\le\frac{3P/2}{2P}\le\frac34 .
\]
Expand \(1/(n-w)\) and its conjugate as ordinary polynomials in \(n-c\) at \(c\). Taking their difference divided by \(2i\) gives a real rational polynomial approximating \(1/[1+(n-N-s)^2]\). The geometric tail through order \(J\) is at most \(4(3/4)^{J+1}\) pointwise. After expanding \(n=xy\) these polynomials are summed on the whole rectangle by separated integer power sums.

Every remaining rectangle has \(n<8(N+1)\). Put \(r=n-N\), which is integral. Treat \(r=0\) as a singleton using the difference of the prefixes at \(N\) and \(N-1\), with its exact rational weight. For each sign partition the other values by consecutive dyadic bands \(D\le |r|<2D\), \(D=1,2,4,\ldots\). The center \(c\) of the corresponding signed interval is \(\pm3D/2\). Expanding \(1/(r-s-i)\) and its conjugate around that center has ratio at most
\[
      \frac{D/2}{3D/2-1/64}<\frac12 .
\]
The prefactor \(1/|c-s-i|\) is at most one. Thus in all regions it suffices to take, for example, \(J=8(b+3L+4)\). Each kernel has error less than \(2^{-b}/N^3\) at every admitted site. The sum of the marks on the whole input rectangle is at most \(N^3\).

A signed band gives an integer product interval, including the correct lower endpoint. Subtract its two clipped polynomial prefix moments, at the upper bound and at one less than the lower bound. All thresholds used here are \(O(N)\) since only bands meeting \(1\le n<8(N+1)\) are necessary. The degree after substituting \(r=xy-N\) and including the mark is at most \(2J+1\). All the polynomial coefficients are rational with bit heights polynomial in \(J,L,\operatorname{bits}(s)\), by the finite geometric expansions. Coefficients are applied to the already accumulated exact integer moments. There are polynomially many dyadic rectangles and bands in \(L\), so exact rational addition across those final values also has polynomial bit length. These estimates give the claimed absolute precision and work bound. The same evaluation bound consequently holds for the infinite, regularized reading after its polynomial-cost correction. [Finite-to-infinite correction](regularized-divisor-traces-and-finite-product-resolvents.md)
