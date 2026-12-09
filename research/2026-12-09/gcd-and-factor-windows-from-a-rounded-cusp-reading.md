# Testing a rounded resonant cusp sum for a common factor

The input-dependent even modulus supplies a computable signed sum on every sufficiently large odd input after its small-prime tests. Its real part is large on every remaining input. One arithmetic use is to round that real part to an integer, test its gcd with \(N\), and repeat at nearby integers. On a balanced prime-pair rectangle the probability of finding a proper factor this way is \(U^{-1/2+o(1)}\) or smaller for a search radius \(U^{o(1)}\). The same estimate applies to the imaginary part. It permits examining *every* integer in the indicated range.

## The range of the acquired number

Let \(N=pr\in(U,2U]\), \(X=\sqrt U\), with \(p,r\) drawn independently and uniformly from the primes in intervals of lengths and endpoints comparable to \(X\). Choose these intervals so that every product lies in the stated band. Condition on \(p\ne r\). The construction chooses \(q=2(N+M)\asymp U\log U\), with \(M\) fully factored, and a positive interval at \(K\) denominators \(c\asymp X/\sqrt{\log U}\). Here \(K\le 2^{\lceil12\log_2 L\rceil}=O(L^{12})\) for the input length \(L\asymp\log U\). A row uses at most \(c\) addresses, and at each the normalized heat value has bounded modulus: its elementary majorant is \(O((1+U/c^2)/\log U)\), and the transformed remainder is exponentially small in \(L\). Thus the full selected sum \(S(N)\) satisfies
\[
                  |S(N)|\le X\,\operatorname{poly}(\log U).
\]
All prime factors of \(M\) in this construction are bounded by \(\operatorname{poly}(\log U)\), so its preliminary gcd tests encounter no balanced input prime for large \(U\). [Factored resonances with an input-dependent even modulus](semiprime-recovery-2026-12-01/factored-resonances-with-an-input-dependent-even-modulus.md)

On a subpolynomial number of input intervals, the selected phase data are frozen in the coordinate \(y=[(q/2)h]_c\). More explicitly, the native \(L\) has \(O(1)\) choices on the band. For each fixed divisor bin of the small known product, the selected power of three changes \(O(1)\) times as \(\sqrt{N/L}\) ranges over a fixed ratio. The inflated power defining \(M\asymp NL\), the heights, and their bit lengths also have \(O(1)\) changes on each resulting interval. At fixed choices the score of each divisor is fixed. A deterministic tie rule depending on the fixed lists gives a fixed selected family. Even arbitrary input-dependent choices among tied bins or scores can be covered by a polynomial-size list of alternatives, because there are polynomially many bins, exponents, and scores. Their union has the same asymptotic bound below.

On each frozen interval, the elementary sum has a complex extension bounded by \(O(U\log U)\) on disks of radius \(U/10\). The actual transformed remainder on these high rows is less than one. The real part, or separately the imaginary part, is consequently within two of an ordinary real polynomial \(F_i(N)\) of degree \(O(\log U)\), after dividing each interval into \(O(1)\) pieces. The polynomial approximation is used only to count inputs. [Disk estimate and phase indexing](signed-complements-on-plateaus-of-an-input-dependent-even-modulus.md#variation-as-the-input-changes) · [Polynomial transfer and interval rounding](balanced-prime-pairs-and-frozen-even-modulus-cusp-readings.md)

## The gcd test

Suppose an integer \(b\) within distance \(E+1\) of the chosen scalar coordinate has \(1<\gcd(b,N)<N\). This allows an address computed to error at most one before rounding, after an immaterial increase of the constant. Then \(b=k p\) or \(b=k r\) for a nonzero signed integer \(k\). The value zero has gcd \(N\). Write \(E'=E+4\); on the applicable piece one has
\[
        |F_i(pr)-k p|\le E'\quad\hbox{or}\quad
        |F_i(pr)-k r|\le E',\qquad
        1\le |k|\le K'=O(\operatorname{poly}(\log U)+E'/X+1).
                                                                  \tag{1}
\]
More generally the same argument applies to any family admitting such polynomial pieces, enclosing error, and range bound, with the corresponding \(E'\) and \(K'\).

Fix \(k\ne0\) and consider the first test in (1) on real \((x,y)\) in the rectangle. At fixed \(n=xy\), the inequality \(|F_i(n)-kx|\le E'\) gives an \(x\)-interval of length at most \(2E'/|k|\). Since \(dx\,dy=dx\,dn/x\) and \(x\asymp X\), the total area over disjoint \(n\)-pieces is \(O(XE'/|k|)\). On every vertical or horizontal line the test on one piece has \(O(d+1)\) intervals or isolated points, where \(d=\max_i\deg F_i\). The boundaries come from two univariate polynomial equations and the box and \(n\)-interval. An identically vanishing endpoint equation creates no extra cuts. First rounding vertical integer sections, interchanging a finite sum and an integral, then rounding the horizontal sections gives discrepancy \(O(P(d+1)X)\) when there are \(P\) pieces. The second test in (1) follows by exchanging the coordinates.

Summing the areas and discrepancies over both signs and both operands bounds the count of prime pairs by the following count of integer pairs,
\[
          O\bigl(X E'\log(2K')+X P(d+1)K'\bigr).                 \tag{2}
\]
The total number of distinct balanced prime pairs in the specified rectangle is \(\asymp X^2/\log^2X\), by the prime number theorem. Ordered pairs are counted in both numerator and denominator. A subpolynomial number of predeclared readings can be covered by multiplying (2) by their number, even when the choice among them uses the whole input. [Prime number theorem](https://dlmf.nist.gov/27.2.E3)

For \(E=U^{o(1)}\), all factors other than \(X\) in (2) are \(U^{o(1)}\), and the conditional hit probability is at most \(U^{-1/2+o(1)}\). Taking \(E=U^{1/4+o(1)}\) gives at most \(U^{-1/4+o(1)}\). The latter also bounds the event that a true operand lies in any such interval centered on the reading: that event is the \(k=1\) case. The proof concerns nearby integer gcds and actual coverage by the stated factor intervals. A factor found through some other arithmetic operation on \(N\) or on the implementation's intermediate values is outside this count.
