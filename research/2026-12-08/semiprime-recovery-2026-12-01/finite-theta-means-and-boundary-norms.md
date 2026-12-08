# Finite theta means and boundary norms

Let \(N>1\) be odd, \(H=(N-1)/2\), and work in \(R=\mathbb Z_2[X]/(X^N-1)\). Put
\[
 A=\sum_{|y|\le H}X^{y^2},\qquad B=\sum_{|y|\le H}(-1)^yX^{y^2},
 \qquad A_2=A(X^2),\quad B_2=B(X^2).
\]
Both are units congruent to one modulo two by pairing \(y\) with \(-y\). Write \(\mathcal N\) for the determinant of cyclic multiplication.

## The finite change of variables

The two squared identities have the same finite boundary. Define
\[
 C_\pm=\sum_{\substack{|r|,|s|\le H\\|r|+|s|>H}}
          (\pm1)^{r+s}X^{2(r^2+s^2)}.
\]
Then
\[
 \frac{A^2+B^2}{2}=A_2^2-C_+,
 \qquad AB=B_2^2-C_-.                                      \tag{1}
\]
The first left side selects pairs \((x,y)\) with \(x+y\) even. In \(AB\), the pairs with \(x+y\) odd cancel under interchange of \(x\) and \(y\). For the remaining pairs set \(r=(x+y)/2\), \(s=(x-y)/2\). The finite range becomes \(|r|+|s|\le H\), the exponent becomes \(2(r^2+s^2)\), and \((-1)^y=(-1)^{r+s}\). Over complete residue systems the same linear substitution is invertible modulo \(N\), so \(A_2^2=A^2\) in \(R\). In particular \(C_+=(A^2-B^2)/2\).

Both boundary terms lie in \(4R\), since neither coordinate is zero outside the diamond and the four independent sign choices preserve each summand. At \(X=1\), with \(\epsilon=(-1)^H\), their values are \((N^2-1)/2\) and \(1-\epsilon N\), respectively. Both have valuation two when \(N\equiv3,5\pmod8\). Thus neither disappears uniformly even modulo eight. The ordinary geometric mean has an additional obstruction in these classes. A square root of \(AB\) in \(R\) would evaluate at \(X=1\) to a square root of \(\epsilon N\equiv5\pmod8\), which no dyadic integer has.

## Scalar correction factor

The norms of the bare tails are divisible by \(2^{2N}\). The factors used to correct the squared means are instead the units
\[
 M_+=1-C_+/A_2^2,\qquad M_-=1-C_-/B_2^2.
\]
Substitution by \(X^2\) is an algebra automorphism, so \(\mathcal N(B_2)=\mathcal N(B)\) and \(\mathcal N(M_-)=\mathcal N(A)/\mathcal N(B)\) exactly. Since the squared denominators are one modulo four and the tails are divisible by four, the linear term of the determinant gives
\[
 \mathcal N(M_\pm)\equiv1-N[C_\pm]_0\pmod{16}.            \tag{2}
\]
Here \([\cdot]_0\) refers to the cyclic constant coefficient. In the determinant expansion every term of order at least two in the multiplication matrix of the correction vanishes modulo sixteen.

For squarefree \(N\), put \(s(N)=\#\{p\mid N:p\equiv5\pmod8\}\). Both scalar corrections have the residue
\[
 \mathcal N(M_\pm)\equiv1+8s(N)\pmod{16}.                 \tag{3}
\]
To see this for \(C_+\), let \(E\) and \(O\) be the square sums over positive even and odd indices through \(H\), respectively. The even and odd parts of \(A\) are \(1+2E\) and \(2O\), so \(C_+=4O+8EO\). Squarefreeness gives \([O]_0=0\). Thus \([C_+]_0/8\) counts the edges joining opposite parities in the graph on \(1,\ldots,H\) with an edge when \(x^2+y^2=0\bmod N\). There are no loops, since \(2x^2=0\bmod N\) forces \(x=0\bmod N\).

The prime supports of adjacent vertices agree. On a nonempty support \(S\) consisting of primes one modulo four, every vertex has degree \(2^{|S|-1}\). Each supported prime gives two local choices for \(y\), and global negation pairs the roots to obtain the positive representatives. Supports containing a prime three modulo four have degree zero. The parity of the number of edges across the parity cut equals the sum of the degrees of the odd vertices modulo two. Supports of size at least two therefore contribute zero. On a singleton support \(\{p\}\) the vertices are \((N/p)a\) for \(1\le a\le(p-1)/2\), and there are \((p-1)/4\) odd vertices of degree one. This proves \([C_+]_0\equiv8s(N)\pmod{16}\).

For \(C_-\), the signed-coordinate action including interchange is free on the outer null-conic points contributing to the cyclic constant coefficient. A nontrivial stabilizer would force a zero coordinate or \(r=\pm s\), either of which forces the zero solution for odd squarefree \(N\). Each orbit contributes eight to \([C_+]_0\) and \(\pm8\) to \([C_-]_0\), because the sign is constant on that orbit. The constant coefficients are consequently equal modulo sixteen, proving (3) by (2). The bit in (3) is the same bit as \(\mathcal N(A)\equiv1+4s(N)\pmod8\). A general evaluator of either correction norm modulo sixteen would already supply this digit, including the stated minus-one residuosity decision on distinct semiprimes congruent to five modulo eight. This identifies what that evaluation would have to recover. [Binary norm-count orbit and determinant digit](orbit-parity-of-the-binary-norm-count.md)

## Cost of the finite states

Applying \(X\mapsto X^{2^j}\) to (1) only permutes the cyclic coefficient positions. The corresponding scalar correction norms are unchanged at every step. In a dense representation, forming the pair visits \(N\) square indices. The tails can be formed by (1) with three cyclic products and coefficient permutations, using one extra binary digit for the division by two. There are \(N\) coefficient slots. At precision \(2^k\) their storage is \(O(Nk)\) bits, and packed cyclic convolution uses \(\widetilde O(N(k+\log N))\) bit work per product.

Inverting the squared unit denominators and evaluating the scalar norm by \(\log\mathcal N(M)=N[\log M]_0\) uses \(O(k)\) further cyclic products by truncating the series on \(1+4R\). For a correction written as \(1+4T\), form the logarithm terms \(4^jT^j/j\) by absorbing the power of two in \(j\) into \(4^j\) before inverting the odd part of \(j\). The scalar logarithm can be inverted at polynomial bit cost at the stated precision. This gives a dense cost of \(\widetilde O(Nk(k+\log N))\) bit operations. The finite mean identities do not give a cheaper evaluator of the normalized corrections or their informative digit.
