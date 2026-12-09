# Factor windows at a hard operand cutoff for coherent angular marks

Let \(N\ge2\), \(M=d\,3^j\) with \(3^j\asymp\sqrt N\) between fixed positive multiples, and \((M,N)=1\). Put \(S_0=d\,3^{\lceil j/2\rceil}\), and take two positive integer multiples \(S_x,S_y\) of \(S_0\). Set
\[
  G=S_xS_y\,\frac{M}{\gcd(M,S_x,S_y)},\qquad
  L=\operatorname{bitlen}(N),\qquad
  R_0=128L^2\left(1+\left\lceil\frac{2^{\lceil L/4\rceil}}{S_0}\right\rceil\right).
\]
Give the product graph \(xy\equiv N\bmod M\) the equal hard cutoffs \(x>A,\ y>A\), where \(A\ge0\) is rational. Use the positive heat bump of integer order \(K\ge1\) and any nonnegative affine mark from the nearby-pair theorem. One may use any subset of the pairs of operand residues modulo \(S_x,S_y\). In each allowed pair of residues let the amplitude be a sum of at most \(s\ge1\) angular characters \(e(\alpha_i x+\beta_i y)\), each with a complex polynomial coefficient of degree at most \(D\) in each variable. Frequencies and polynomials can differ between residues. Write \(r=s(D+1)^2\). Let \(Z\) denote the resulting total squared-amplitude energy and \(Z_{\rm prop}\) its part on proper true words \(xy=N,\ 1<x,y<N\). [Coherent energy and the hard-cutoff widths](coherent-angular-mass-on-nearby-guarded-product-pairs.md#grouping-by-the-linear-change-in-the-product)

Supply a rational \(0<\eta\le1\). The efficient cutoff search applies when
\[
             2A\le\sqrt N,\qquad
             \eta>\eta_0=\frac{1152 R_0 r G\,\lceil K^{3/4}\rceil}{N}.      \tag{1}
\]
It returns a verified proper divisor or certifies \(Z_{\rm prop}<\eta Z\) for **every** such choice of marks, frequencies, polynomials, residue sets and coefficients with \(Z>0\). A zero-energy choice also has \(Z_{\rm prop}=0\). The work is
\[
     O\!\left(1+\frac{R_0 r G\,\lceil\sqrt K\rceil}{\eta N^{3/4}}\right)
       \operatorname{poly}(\text{written input length}).                    \tag{2}
\]
The procedure only needs the displayed arithmetic parameters. With \(S_x=S_y=S_0\), \(G=M S_0=O(d^2N^{3/4})\) and \(R_0=O(L^2)\). Additional operand-residue masks may use the enlarged strides from the nearby-pair theorem, with their actual \(G\) charged. All comparisons in (1) can be done with integer arithmetic, using the integer fourth root with ceiling of \(K^3\).

## The interval forced by visibility

Within each residue pair there are at most \(R_0\) true ordered words, even before imposing the cutoff and properness. Indeed all first operands share a single class modulo \(S_0\). In the band \(2^h\le x<2^{h+1}\), \(w=\lfloor h^2/L\rfloor\), this progression fits into at most \(2+2^{h-w}/S_0\) blocks of \(2^w\) indices. Each block contributes at most \(32L\) divisors from its consecutive-interval root polynomials or direct tests. Summing over the at most \(L\) bands and using \(h-w\le L/4+1\) gives the stated \(R_0\). [All-size divisor listing on the supplied congruence](sharp-divisor-heat-sums-in-supplied-operand-residues.md#listing-the-marked-divisors-of-a-retained-product)

If \(Z_{\rm prop}\ge\eta Z>0\), some residue pair of positive energy \(Z_R\) has at least \(\eta Z_R\) in proper true words. Some such word has energy at least \(\eta Z_R/R_0\). Write \(p\le q\) for its two operands, interchanging axes in the following bounds if necessary. Since \(q\ge\sqrt N\ge2A\), the permitted width on its axis is \(b_q=q/(16K^{1/4})\). If also \(b_p=p/(16K^{1/4})\), the tangential estimate in (5) of the nearby-pair theorem gives energy at this word at most \(1152 r G K^{3/4}Z_R/N\), contradicting (1). Therefore
\[
           b_p=(p-A)/2<p/(16K^{1/4}),\qquad A<p<2A .
\]
Both inequalities use the strictly included integer word. For \(A\le1\), every proper word has \(p,q\ge2A\); under (1) the universal certificate then holds directly.

For larger \(A\), the first bound of (5) and \(1+\lfloor t\rfloor\ge t\) give
\[
      \frac{\eta}{R_0}
       \ \le\ \frac{64}{45}\frac{rG(1+2K^{1/4})}{b_p b_q}
       \ \le\ \frac{192 rG\sqrt K}{(p-A)q}.
\]
Here the physical cardinality floors are kept in the cited theorem, so the displayed relaxation is valid also when the smaller offset range has only one possible site. As \(q=N/p>N/(2A)\), the smaller divisor lies in the explicit interval
\[
    p\in(A,\min(2A,A+\Delta,\lfloor\sqrt N\rfloor)],\qquad
    \Delta=\frac{512 R_0 r G A\,\lceil\sqrt K\rceil}{\eta N}.             \tag{3}
\]
The numerator in (3) is rounded conservatively. The interval applies to at least one proper word in a visible direction, without knowing its residue or either frequency.

## Searching every candidate in the interval

Intersect (3) with the integers from \(2\) to \(N-1\), respecting the open lower endpoint. An empty interval immediately gives the certificate. In each intersected band split the integer interval into consecutive blocks of at most \(W_h=2^{\lfloor h^2/L\rfloor}\) physical integers. The cited listing theorem with stride one finds **all** divisors in each such block, including on even inputs. For \(w<3\) there are at most four direct divisions. Otherwise at most eight consecutive subintervals suffice for the degree-\(<4L\) integer root polynomials. Shifting the start to the first integer of the clipped interval preserves the monic linear polynomial and the same lattice bound. Verify roots by direct division. Any verified proper divisor completes the search.

Since (3) lies in \((A,2A]\), it meets at most two nonempty dyadic length bands. For either one, \(2^h>A/2\) and
\[
          W_h\ge 2^{h-1-L/4}\ge c A/N^{1/4},
\]
by \(h^2/L\ge h-L/4\) and \(2^L\le2N\). Thus the number of blocks is \(O(1+\Delta N^{1/4}/A)\), proving (2), including failed tests. If none returns a proper factor, (3) is incompatible with visibility for every eligible direction. Equivalently the proper-word Gram form of any supplied bank within the feature bounds is dominated by \(\eta\) times its full Gram, including its nullspace. Directions with positive full energy satisfy the strict inequality in the theorem.

The support and threshold tests are explicit. At any \(A\), if \((A,\lfloor\sqrt N\rfloor]\cap[2,N-1]\) contains no integer, \(Z_{\rm prop}=0\). This includes \(A\ge\sqrt N\) and small inputs with no possible proper smaller operand. Outside (1), one can always search that entire smaller-operand interval by the same root lists and certify \(Z_{\rm prop}=0\) if it has no divisor. When \(\sqrt N/2<A<\sqrt N\), this alternative has \(O(1+(\sqrt N-A)N^{1/4}/A)\) blocks. For general \(A\ge0\) it uses \(O(L(1+N^{1/4}))\) blocks. Formula (2) asserts its shorter inventory only under (1). The theorem gives a receiver or a bound on physical true-word energy for the specified bank class; it supplies no choice of bank attaining the threshold.
