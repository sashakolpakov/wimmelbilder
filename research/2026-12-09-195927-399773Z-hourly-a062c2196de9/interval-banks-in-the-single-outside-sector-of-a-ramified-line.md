# Interval banks in the single-outside sector of a ramified line

Let \(M\ge3\) be odd and squarefree, supply \(h=\omega(M)\), and put \(n=M^3\). Use one critical projective line with weight \(\gcd(v,n)\), and two independent uniform primitive generators on it. Supply \(c_1,c_2\) such that \(c_1,c_2,c_1-c_2\) are units modulo \(M\), and write
\[
                 Q_i=u_i^2+M c_i v_i^2\pmod n.
\]
Condition on both outputs being units and on **exactly one** prime base having depth zero; equivalently, the anonymous positive-depth count is \(h-1\). Let \(T=\lambda^2\pmod n\), where the second generator is \(\lambda\) times the first. Given the actual output pair, there is an exact sampler of any written finite bank of interval-membership bits of one common unit-affine master \([AT+B]_n\), in expected work polynomial in the written data and bank size. It may return the common endpoint cell. It does not return the outside prime or the full scale \(T\).

The initial conditional pair itself is acquired directly: draw two independent uniform units modulo \(n\), and square each. This is its exact physical law in the stated sector. In particular no rejection on a possibly rare depth-count event is required. On a line with \(u\) a unit, each quadratic coefficient relative to \(u^2\) is in \(1+pR\) at every prime, and is a square unit; independent generator scalings make the two outputs independently uniform square units, with the same likelihood on every such line. Conversely a unit output forces this line chart at every prime. Conditioning on the depth sector consequently leaves the square-bank law unchanged. [The all-input ramified bank and its separate count addition](ramified-quadratic-banks-on-an-unfactored-critical-line.md)

The supplied count is used below to aggregate the still-unidentified primes. Its acquisition is not claimed.

## Exact posterior weights and a local interval reading

Set \(r=Q_2/Q_1\pmod n\). At a local prime \(p\), the total critical normalization is \(K_p=4p-2\) after removing the common factor \(p^2\). The positive-depth mass is \((3p-2)/K_p\). The depth-zero mass with \(u\) a unit is \((p-1)/K_p\). Thus, conditional on the output pair and the sector, the outside prime has weights
\[
                 w_p=\frac{p-1}{3p-2},\qquad
                 Z=\sum_{p\mid M}w_p,
                 \Pr(p\text{ outside})=w_p/Z.              \tag{1}
\]
These follow by factoring the product of all positive-depth masses out of each sector weight. The unit-output likelihood is common to every sector component. For every odd prime,
\[
 \frac27\le w_p<\frac13,\qquad
 \frac13-w_p=\frac1{3(3p-2)}\le\frac1{7p},\qquad
                         Z\ge\frac{2h}{7}.                 \tag{2}
\]

If the outside prime \(q\) is supplied, the other components of \(T\) are already known: \(T=r\pmod{(M/q)^3}\). Indeed on a planted component the line chart \((1,t)^t\) has \(p\mid t\), and
\[
            T=r\frac{1+M c_1t^2}{1+M c_2t^2}\pmod {p^3}   \tag{3}
\]
reduces to \(r\). At \(q\), the slope is uniform among the units modulo \(q^3\), since all these depth-zero lines have weight one and the same output likelihood.

For each \(t_0\in\{1,\ldots,q-1\}\), write \(t=t_0+qv+q^2z\). The derivative of the right side of (3) has valuation exactly one at \(q\). Its second derivative is divisible by \(q\). Therefore its values as \(v,z\) vary are exactly a \(q\)-point coset modulo \(q^3\), uniformly distributed; \(z\) has no further effect. CRT with the fixed complementary value \(r\) gives a full-grid arithmetic progression of \(q\) points with spacing \(n/q\). A unit-affine map preserves that spacing and uniformity.

For a canonical cyclic interval \(I\), count its points on this progression by floor differences, splitting a wrapped interval at zero. This costs polynomial bit work per class \(t_0\), without factoring \(M/q\). Averaging the \(q-1\) classes gives an exact rational conditional probability \(F_q(I)\) in \(O(q\operatorname{poly}(\log n))\) work. If \(s(I)=|I|/n\), a single progression has interval discrepancy at most \(1/q\), hence
\[
                         |F_q(I)-s(I)|\le1/q.               \tag{4}
\]
The same uniform center works for every possible outside prime. For cumulative intervals of one common affine master the counts form one exact ordered CDF.

## A certified estimate using only small primes

At a cutoff \(S\ge2\), trial-divide the changing remainder of \(M\) through \(S\). Retain all its prime bases at most \(S\), and let \(h_S\) be their number. This work is \(O(S\operatorname{poly}(\log n))\). Compute the exact \(F_p(I)\) only for these retained primes. Even if a larger prime cofactor is recognized earlier, its numerical class enumeration is deferred until its size is at most the cutoff. Define
\[
 \begin{split}
 Z_S&=\sum_{p\le S,\ p\mid M}w_p+\frac{h-h_S}{3},\\
 F_S(I)&=\frac{\displaystyle\sum_{p\le S,\ p\mid M}w_pF_p(I)
                    +\frac{h-h_S}{3}s(I)}{Z_S}.             \tag{5}
 \end{split}
\]
These are exact rational quantities. Their denominator sizes are polynomial in the written lengths. Computing (5) takes \(O(hS\operatorname{poly}(\log n))\) work; the sum of the enumerated prime sizes is at most \(hS\). The approximation is a positive mixture of exact CDFs and a uniform CDF, so it is itself an ordered CDF.

The actual probability is \(F(I)=\sum_p w_pF_p(I)/Z\). The unknown primes exceed \(S\). Writing \(\Delta=Z_S-Z\ge0\), direct subtraction gives
\[
 F(I)-F_S(I)=
 \frac{\displaystyle\sum_{p>S,\ p\mid M}w_p(F_p(I)-s(I))
                    -\Delta(s(I)-F_S(I))}{Z}.              \tag{6}
\]
By (2)--(4), the absolute numerator is at most \((h-h_S)(1/3+1/7)/S\). Since \(Z\ge2h/7\),
\[
                         |F(I)-F_S(I)|\le\frac{5}{3S}
                                                   <\frac2S. \tag{7}
\]
If \(h_S=h\), (5) is exact. No unknown scalar normalizer has been substituted into the algorithm.

## Exact comparison with moving centers

Generate one uniform random tape \(U\in[0,1]\), and use cutoffs \(S=2,4,8,\ldots\). At each stage compute (5). If \(U<F_S(I)-2/S\), return one; if \(U>F_S(I)+2/S\), return zero. Otherwise continue to the next cutoff. Comparisons outside the certified interval agree with \(U<F(I)\), by (7). Once \(h_S=h\), compare to the exact rational value and finish.

The centers may change. No nesting of the displayed error intervals is required: reaching the next stage implies that the original uniform tape lay in the last interval of length at most \(4/S\). Thus the next \(O(hS\operatorname{poly}(\log n))\) computation contributes only polynomial expected work. There are \(O(\log M)\) stages before all prime bases have size at most the cutoff. The final stage may have numerical cost comparable to \(M\); its reach probability is correspondingly small. This gives a polynomial expected bit invoice, without a worst-case polynomial factoring claim.

Every evaluated threshold is rational of polynomial bit length. Lazy comparisons to the one uniform tape terminate almost surely. There are polynomially many stage thresholds; the usual dyadic-distance bound for a uniform tape gives polynomial expected precision, including the terminal exact comparison. No conversion of an arbitrary-precision relative approximation into an exact sampler is being assumed.

## One coherent finite interval bank

For a list of intervals of the same \([AT+B]_n\), sort all their canonical endpoints and add zero and \(n\). Let there be \(b\) resulting nonempty cells. At each stage compute (5) for all cumulative cuts using the same known-prime class lists. If the one tape lies outside every strip \([F_S(J)-2/S,F_S(J)+2/S]\), its comparisons with all true cumulative probabilities are certified, so return the unique cell and all its membership bits. Otherwise refine the cutoff. At the final exact stage return the cell from the actual CDF.

The unresolved set at a stage has length at most \(4b/S\). Computing the entire CDF costs \(O(bhS\operatorname{poly}(\log n))\); hence the expected total remains polynomial in the written bank size. Overlapping strips, repeated endpoints and empty probability cells cause no issue. This is a joint observation of one scale, not independent resampling for each interval.

A written decision tree can be covered by the union of all its possible cuts. Only a retained adaptive path is insufficient: after conditioning on earlier bits, the same tape need not be uniform, and its next search cannot reuse the unconditional \(4b/S\) bound. The source charges the written collection of cuts, not merely the depth of an unexpanded tree. It does not sample the full \(T\) by a cheap persistent binary refinement.

## Higher ambient powers

The same construction permits an ambient modulus \(M^a\), \(a\ge3\), and observes the scale reduced modulo \(M^3\). The initial outputs are then full independent square units modulo \(M^a\), and their ratio is reduced to \(M^3\) for the lift calculation. The outside slopes remain uniform after reduction; all positive-depth components are still frozen modulo \(p^3\). Replace the weights and their tail baseline by
\[
       w_{p,a}=\frac{p-1}{a(p-1)+1},\qquad \frac1a.
\]
Here \(Z\ge h/(a+1)\) and \(0\le1/a-w_{p,a}\le2/(a^2p)\). The analogue of (6) consequently has absolute error at most \((a+1)(1+2/a)/(aS)<3/S\). Using strips of radius \(3/S\) leaves the expected invoice polynomial. The written ambient modulus is charged.

Direct conditional square-bank generation still avoids rejection. Alternatively, if one wants to start with the actual unconditioned bank plus its count, take \(a=\max(3,h)\). Its unit, unique-outside sector then has probability bounded below by an absolute positive constant. Indeed the positive-depth local probabilities are \(b_p=1-p/[(a+1)(p-1)+2]\), the sector probability is \((\prod_p b_p)\sum_p w_{p,a}\), and \(p/[(a+1)(p-1)+2]\le3/[2(a+1)]\). The bounds \(\prod_p b_p\ge\exp(-3h/(a+1))\) and \(\sum_p w_{p,a}\ge h/(a+1)\) give the claim. This optional implementation uses the already acquired promised count bank and polynomial written-modulus inflation; it is not needed by the direct conditional theorem.

The theorem closes the unique-outside-label integration gap for this explicit sector: a weighted average over unknown prime labels is acquired without sampling a label and without rejecting the initial bank into the sector. The count \(h\), squarefree common-power setting, and common affine master remain part of its contract. It does not establish the all-input \(L_M[1/4,O(1)]\) factoring objective. The moving-center contraction was proposed by ROOT and independently checked against the exact lift progressions.
