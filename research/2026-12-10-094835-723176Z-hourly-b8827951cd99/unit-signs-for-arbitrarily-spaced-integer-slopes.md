# Unit signs for arbitrarily spaced integer slopes

Let \(h\ge3\) be odd. Choose any distinct positive odd integers in increasing order starting with \(b_1=1\). The \(b_i\) can depend on the input \(N\). Consider either of the following irreducible polynomials in \(v\):
\[
\begin{array}{ll}
 v^h+(N+cv)\prod_{j=1}^{h-1}(1-b_j^2v), & c>0\ \text{an integer},\\[2mm]
 v^h-N\prod_{j=1}^{h}(1-b_j^2v). &
\end{array}
\]
In both families let \(N>1\) be odd. For both, put \(w^2=v\), \(U=(1+w)/(1-w)\), and mark the order \(\mathbb Z[U]\) by \(U=1\bmod N\). Its entire image of relative norm-one units is \(\{1,-1\}\). The result is uniform in the size and spacing of the slopes, in the unit height, and in the degree. The second family includes the case of a single moving slope with arbitrarily many binary digits. Any finite or adaptive selection from the stated families has the same sign image at every irreducible field selected.

The earlier [integral trace bound for consecutive slopes](an-input-obstruction-to-mixed-signs-across-the-entire-nonmonic-pencil.md) used an affine multiplier at each site. Here a reciprocal variable places all the sites near distinct integers. In the totally real case interpolation in the full power basis supplies one additional degree that would be lost by first taking the relative trace. The doubled factors, the anchor at slope one and the estimates uniform in the number of sites were developed in the joint quadratic, abundance and parameter reviews.

## Reciprocal roots and units

Use \(z=1/w\), \(y=z^2\), and \(Q(y)=\prod_j(y-b_j^2)\). The equations become, respectively,
\[
                 1+(Ny+c)Q(y)=0,\qquad NQ(y)=1.
\]
For \(N=3,5,7\) the assertion follows directly because a square root of one in the residue field is a global sign. The marked quotient is defined by the polynomial evaluation below. Henceforth take \(N\ge9\). Each interval \([b_i^2-1/8,b_i^2+1/8]\) contains a root \(y_i\) in its interior. At the endpoints \(Q\) has opposite signs and \(|Q|\ge 7/8\), since there are at least two slopes and every other factor has magnitude greater than seven. Both equations therefore change sign on the interval. In the first family there is also a negative root \(y_0\), since the degree is odd, the leading coefficient positive, and the constant \(1+cQ(0)>0\). This accounts for all roots, with multiplicity one. The second family has only positive roots. Write \(x_i=\sqrt{y_i}>0\). We have
\[
 |x_i-b_i|\le 1/(8b_i),\quad y_i\ge 7b_i^2/8,\quad
 |x_i-x_j|\ge\tfrac74|i-j|\quad(i\ne j).
\]

In the first family the norm of \(v\) from \(\mathbb Q(v)\) is negative. In the second it is \(N/a\), where \(a=1+N(\prod_j b_j)^2\). Here \(Na=N+(N\prod_j b_j)^2\) lies strictly between consecutive squares. Thus adjoining \(w\) gives degree \(2h\) in both families. The transformation of the polynomial in \(v\) by \(v=(U-1)^2/(U+1)^2\), clearing \((U+1)^{2h}\), gives the monic minimal polynomial of \(U\). Its constant is one since the polynomial in \(v\) has value one at \(v=1\). Its value at \(U=1\) is \(\pm 2^{2h}N\). The involution sends \(z\) to \(-z\) and \(U\) to \(U^{-1}\).

The affine factors \((z\pm b_i)/(z-1)\) belong to \(\mathbb Z[U]\). In fact \((z+b)/(z-1)=((1+b)U+1-b)/2\). Both factors have absolute norm one, since evaluating the polynomial in \(v\) at \(b_i^{-2}\) gives \(b_i^{-2h}\), or directly by evaluating the transformed monic polynomial at the root of the affine factor and clearing its leading coefficient. The constant affine factor for \(b_1=1\) has value one. Hence \(V_i=(z+b_i)/(z-b_i)\) is a relative unit with residue one.

For a positive node set \(A_j=|(x_i+b_j)/(x_i-b_j)|>1\). In the first equation put \(B_i=Ny_i+c\), and in the second \(B_i=N\). Since \(|Q(y_i)|=1/B_i\),
\[
   A_i/\prod_{j\ne i}A_j = B_i(x_i+b_i)^2\prod_{j\ne i}|x_i-b_j|^2>1 .
\]
Here the other sites are distinct odd integers and \(|x_i-b_i|\le1/8\). The matrix \(\log|V_j(x_i)|\) is strictly row diagonally dominant. It is square, with one row per positive node and one column per written unit, so its columns span the real log coordinates of every relative unit. At a negative node the two conjugates have modulus one. Rounding any coordinates by integers preserves the marked residue. The rounding intervals used below are specified for each family.

Two product bounds will be useful. For every fixed \(i\),
\[
 \prod_{j\ne i}\frac{x_i+b_j}{x_i+x_j}
 \le \prod_j(1+1/(7b_j^2))<4/3 .
\]
Indeed \(x_j\ge7 b_j/8\), and the sum of the inverse squares of positive odd integers is at most \(3/2\) by integral comparison. Thus the product is at most \(\exp(3/14)\le14/11\). Also, with \(k\) positive roots and \(G_d=(8/7)^d/d!\),
\[
 \sum_{i=1}^k\frac{1}{\prod_{j\ne i}|x_i-x_j|}\le G_{k-1}
\]
by the factorial bounds on either side of \(i\).


## One complex pair

Put \(m=h-1\), center all logarithmic coefficients in \([-1/2,1/2]\), and use the invariant integral multiplier
\[
         M=\frac{Q(y)}{(y-1)^m}.
\]
Its factors \((z^2-b_j^2)/(z^2-1)\) are products of an affine integral factor in \(U\) and one in \(U^{-1}\), each with residue one. Write the multiplied trace \(M(\gamma+\gamma^\iota)=Y(t)\), where \(t=U+U^{-1}=2+4/(y-1)\). As in the trace bound, \(Y\) has integral coefficients and degree less than \(h\): the invariant ring is \(\mathbb Z[t]\). At the nodes \(t_i\), interpolation at \(t=2\) gives the exact weights
\[
             L_i(2)M(y_i)=\frac{Q(y_i)}{\prod_{j\ne i}(y_i-y_j)}.
\]
For either real orientation, centered rounding gives \(|\gamma(\pm x_i)|\le\prod_j(x_i+b_j)/\sqrt{|Q(y_i)|}\). Consequently the bound on one weighted term is
\[
 \frac{\prod_j(x_i+b_j)}
 {\sqrt{Ny_i+c}\,(y_i+|y_0|)\prod_{j>0,\ j\ne i}|y_i-y_j|}
 \le \frac{10}{3\sqrt N\prod_{j>0,\ j\ne i}|x_i-x_j|}.
\]
Cancel \(x_i+x_j\) against the numerator using the first product bound, and use \((x_i+b_i)/x_i^3\le(15/7)(8/7)<5/2\). At the negative node \(|\gamma|=1\), and
\[
 |L_0(2) M(y_0)|=
 \prod_j\frac{|y_0|+b_j^2}{|y_0|+y_j}
 \le\prod_j(1+1/(7b_j^2))<4/3 .
\]
The integer \(r=Y(2)\) therefore has
\[
 |r|<8/3+\frac{20}{3\sqrt N}G_{h-2}<6\le2\sqrt N ,
\]
since \(h\ge3\) and \(G_d\le8/7\) for \(d\ge1\). Modulo \(2^{2h}N\) it represents twice the residue of \(\gamma\). Hence \(r/2\) is an integral square root of one modulo \(N\) of absolute value less than \(\sqrt N\). This gives the two global signs.


## Totally real fields

There are now \(h\) pairs \(z=\pm x_i\). Center the coefficients of \(V_j\) for \(j>1\) in \([-1/2,1/2]\), then multiply by a power of \(V_1\) to put the actual magnitude \(a=|\gamma(x_1)|\) in \([1,A_1(x_1))\), where \(A_j(x)=|(x+b_j)/(x-b_j)|\). This keeps the centered coefficients fixed. The remaining coefficient satisfies \(-1\le\alpha_1\le2\). Indeed at \(x_1\) each \(A_j(x_1)\le3\) for \(j>1\), and \(A_1(x_1)=N(x_1+1)^2\prod_{j>1}|y_1-b_j^2|\ge7^{h-1}\). Thus the sum of the other centered log contributions has modulus at most \(\log A_1(x_1)\), proving the claim. Multiply the resulting \(\gamma\) by
\[
 M=\frac{(z-1)\prod_{j=2}^h(z^2-b_j^2)}{(z-1)^{2h-1}} .
\]
This product of integer affine factors in \(U\) has residue one. Write \(\gamma M=J(U)\) in the monic power basis with \(J\in\mathbb Z[X]\) of degree less than \(2h\). Interpolating at \(U=1\) gives \(r=J(1)\). At the node \(U=(z+1)/(z-1)\) the weight is exactly
\[
             \frac{(z-1)^{2h-1}}{\prod_{z'\ne z}(z-z')}.
\]
All nodes are finite and distinct since \(Q(1)=0\). At \(i>1\), the absolute value of the weighted term in either orientation is at most
\[
 A_1(x_i)\,\frac{\prod_{j=1}^h(x_i+b_j)\sqrt{\prod_{j>1}|y_i-b_j^2|}}
      {2x_i\prod_{j\ne i}|y_i-y_j|}.                                      \tag{1}
\]
For \(b_1=1\) the single factor times the \(V_1\) contribution is \((x_i+1)A_1(x_i)^{\alpha_1-1}\) or \((x_i+1)A_1(x_i)^{-\alpha_1}\); both are at most \((x_i+1)A_1(x_i)\). For \(j>1\) use centered rounding and \(|y_i-b_j^2|A_j(x_i)^{1/2}=(x_i+b_j)\sqrt{|y_i-b_j^2|}\). The factor \(2x_i\) comes from the opposite node in the same pair.

The radical in (1) equals \(1/\sqrt{N|y_i-1|}\). Since \(x_i>11/4\), one has \(A_1(x_i)<9/4\) and \(\sqrt{y_i-1}>5/2\). Pairing the terms \(x_i+x_j\) as before, then summing over both orientations and \(i>1\), costs at most \((18/(7\sqrt N))G_{h-1}\). The constant is \((15/7)(4/3)(9/4)(2/5)\).

At the remaining pair write \(x=x_1\). The two absolute values together are exactly
\[
 \frac{|x-1|a+(x+1)/a}{2x}
       \prod_{j>1}\frac{b_j^2-y_1}{y_j-y_1}.
\]
For \(1\le a\le(x+1)/|x-1|\) the numerator is convex in \(a\), with common endpoint value \(2\max(1,x)\). Thus the prefactor is at most \(8/7\), regardless of which side of one the node occupies. The last product is at most \(\prod_{j>1}(1+1/(6b_j^2))\le\exp(1/12)\le12/11\). Here \(y_j-y_1\ge b_j^2-5/4\), \(b_j\ge3\), and the sum of \(1/b_j^2\) for \(j>1\) is at most \(1/2\). Altogether
\[
 |r|\le96/77+\frac{18}{7\sqrt N}G_{h-1}<2
\]
by \(N\ge9\) and \(G_{h-1}\le(8/7)^2/2\). This integer represents a unit modulo \(N\), so \(r=\pm1\). The constant units realize both signs.

The interpolation estimates concern the marked equation order \(\mathbb Z[U]\). In particular they give a direct answer for this order even when the slopes occupy an arbitrarily tight cluster relative to their magnitudes. A different order can introduce denominators in the interpolation polynomial; the common-denominator test in the earlier trace bound explains where that additional information enters.
