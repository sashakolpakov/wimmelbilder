# Rational product weights and the height of an exact source

Let \(N>1\) be odd, \(L=\operatorname{bitlen}(N)\), and let the physical words be distinct positive integer pairs \((X,Y)\), with both operands having at most \(L\) bits. Any specified legal Cartesian box or subset has at most \(2^{2L}\) words. Put
\[
 C=2^{L+2},\qquad
 \phi_N(X,Y)=\frac{1}{1+C(XY-N)}.
\tag{1}
\]
This is an explicit, strongly concentrated, nonperiodic rational amplitude. Its point values are cheap. An exact explicitly written rational tensor source for all its values, however, must have large total coefficient height on a broad factor-containing box. The result concerns that representation; it is not a lower bound on factoring, approximation, or direct scalar evaluation. Here the target work scale remains \(\exp(O(Q_N))\), where \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\); this note supplies no such factoring algorithm.

## Concentration and point evaluation

The denominator in (1) never vanishes at an integer pair. At a true pair \(XY=N\), \(\phi_N=1\). At every false pair,
\[
 |\phi_N(X,Y)|\le\frac1{C-1}.
\]
Consequently, if \(R\) true pairs are present,
\[
 \sum_{XY\ne N}|\phi_N(X,Y)|^2
 \le\frac{2^{2L}}{(C-1)^2}\le\frac19,\qquad
 \frac{\sum_{XY=N}|\phi_N|^2}{\sum|\phi_N|^2}
 \ge\frac{R}{R+1/9}\ge\frac9{10}\quad(R\ge1).
\tag{2}
\]
The second inequality uses \(C-1\ge3\cdot2^L\). The numerator and denominator of each individual value have \(O(L)\) bits, and multiplication, subtraction and exact rational evaluation take polynomial bit work. Negative false values below the hyperbola cause no problem for (2).

Thus concentration alone is not missing for this formula. What remains to be acquired is an affordable joint representation or the required common-word sums of its products. A short rational expression evaluated separately at supplied pairs is not already either operation.

## Exact rank at an operand-separating cut

For distinct positive row values \(X_i\) and column values \(Y_j\), put \(z=N-1/C\). Then
\[
 \phi_N(X_i,Y_j)=\frac1{CX_i}\frac1{Y_j-z/X_i}.
\tag{3}
\]
The row parameters \(z/X_i\) are distinct because \(z\ne0\); the column parameters are distinct, and no cross difference vanishes. The Cauchy determinant formula therefore makes every square minor of the matrix in (3) nonzero. Its exact rational rank is
\[
 \min\{\#\{X_i\},\#\{Y_j\}\}.
\tag{4}
\]
This rules out a small exact bond across a cut separating all \(X\) digits from all \(Y\) digits. It does not address every digit order. The earlier [canonical-bit CRT rank calculation](../round29_crt_parity_rank.md) is a Cauchy-matrix analogue; (3) is the separate calculation for the present arithmetic amplitude.

There is simultaneously a small approximation when few true pairs exist. Let \(T_N(X,Y)=\mathbf1_{XY=N}\) on the supplied box. Its nonzero entries occupy distinct rows and columns, so its matrix rank is \(R\), and
\[
 \|\phi_N-T_N\|_F^2\le1/9.
\tag{5}
\]
This is an existence statement about approximation. Acquiring \(T_N\), or an adequate approximation to (1), has not been priced by writing (1). In particular, (4) is not an approximate-rank obstruction.

## A denominator bound independent of tree and digit order

Consider an explicitly written rational tensor tree or a layered rational read-once matrix program. Include all initial, terminal and output entries in the written data. Each monomial in its contraction uses one entry from each relevant core or layer. The product \(D\) of all positive written entry denominators is therefore a common denominator for every output value. In particular,
\[
 \log_2 D\le\text{total written denominator bits}.
\tag{6}
\]
Using the least common denominator within each core can improve this upper bound, but is unnecessary. This argument does not depend on a physical-bit order or the tree topology.

We need the following elementary primitive-progression bound. Let \(a,a+d,\ldots,a+(n-1)d\) be nonzero integers with \(\gcd(a,d)=1\), allowing negative terms, and let \(M\) be the least common multiple of their absolute values. Then
\[
 \prod_{j=0}^{n-1}|a+jd|\ \mid\ M(n-1)!,
 \qquad
 M\ge\frac{\prod_j|a+jd|}{(n-1)!}.
\tag{7}
\]
To prove it, fix a prime \(\ell\). If \(\ell\mid d\), it divides none of the terms. Otherwise, at any power \(\ell^v\), the divisible indices occupy one residue class and number at most \(\lceil n/\ell^v\rceil\). After removing a term with maximum \(\ell\)-valuation, at most \(\lfloor(n-1)/\ell^v\rfloor\) divisible indices remain. Sum this bound over \(v\); it is exactly the valuation bound supplied by \((n-1)!\). The argument uses valuations of absolute values, so signs do not matter.

Now suppose a true pair \((p,q)\), \(pq=N\), lies on a legal row containing the one-sided progression
\[
 X=p,\qquad Y=q\pm sj,\qquad 0\le j<n,\quad s\in\mathbb Z_{>0}.
\]
Put \(d=Cps\ge2\). The reduced output denominators in (1) are \(|1\pm dj|\), since the numerator is one. For the positive direction,
\[
 \prod_{j=0}^{n-1}(1+dj)\ge d^{n-1}(n-1)!;
\]
for the negative direction, \(dj-1\ge(d-1)j\) for \(j\ge1\). Equation (7) gives respectively
\[
 \operatorname{lcm}_{0\le j<n}|1+dj|\ge d^{n-1},
 \qquad
 \operatorname{lcm}_{0\le j<n}|1-dj|\ge(d-1)^{n-1}.
\tag{8}
\]
All these reduced denominators must divide the source denominator \(D\). Thus every exact source of the stated type requires at least
\[
 (n-1)\log_2(Cps-1)
\tag{9}
\]
written denominator bits.

If the legal row is any progression of \(n_Y\) consecutive sites containing \(q\), one direction from \(q\), including \(q\), has \(n\ge(n_Y+1)/2\) sites. In particular, for \(n_Y\ge2\), (9) is \(\Omega(n_Y\log(Cp))\). On a broad balanced factor-containing box with \(n_Y=\Theta(\sqrt N)\), this is exponential in \(L\), for every tree topology and digit order.

The qualification “explicitly written” is essential. If a core is reused succinctly, its occurrences must be charged in the common-denominator product; the size of the abbreviated description need not bound that product's bit length. Rational circuits with divisions depending on the physical word, including formula (1) itself, are outside this source model. Finite-precision dyadic sources are outside the exact-denominator argument as well.

## Even an exact row sum has large output height

The companion review supplied a stronger scalar refinement of the progression argument. It concerns an exact rational output, without assuming that any tensor representation is written. On one side of a true pair put \(d=Cps\), take \(m\ge1\) false sites, and write
\[
 a_j=1+dj\quad\text{or}\quad a_j=dj-1,
 \qquad S=\sum_{j=1}^{m}a_j^{-2}.
\]
The same conclusion holds for \(1+S\), including the true site. Let \(A=\operatorname{lcm}(a_1,\ldots,a_m)\) and \(B=\operatorname{lcm}(1,\ldots,m)\). If \(p^k\) is the maximal power of a prime dividing \(A\), with \(p^k>m\), exactly one progression term has that valuation: \(p\nmid d\), and divisible indices form one residue class modulo \(p^k\). In the integer numerator
\[
                     A^2S=\sum_j(A/a_j)^2
\]
that term is a \(p\)-unit, and every other term is divisible by \(p^2\). An added true contribution \(A^2\) is divisible by \(p\) as well. Thus the full power \(p^{2k}\) survives in the reduced denominator. The product of the discarded maximal prime powers, those at most \(m\), divides \(B\). Consequently
\[
                       \operatorname{den}(S)\ge(A/B)^2,
\tag{10}
\]
also with \(S\) replaced by \(1+S\).

Equation (7) applied to these \(m\) terms gives \(A\ge m d^m\) in the positive direction and \(A\ge m(d-1)^m\) in the negative direction. An elementary bound is \(\log_2 B<4m\): the ratio \(\operatorname{lcm}(1,\ldots,2n)/\operatorname{lcm}(1,\ldots,n)\) divides \(\binom{2n}{n}\); iterate up to the next power of two above \(m\). Hence
\[
 \log_2\operatorname{den}(S)\ge
 \begin{cases}
 2m\log_2 d-O(m),&a_j=1+dj,\\
 2m\log_2(d-1)-O(m),&a_j=dj-1.
 \end{cases}
\tag{11}
\]
The independent review extends the argument to both sides of a complete row. Let its indices be \(-\ell\le j\le r\), with \(n=\ell+r+1\), and set
\[
 S_{\rm row}=\sum_{j=-\ell}^{r}(1+dj)^{-2},\qquad
 A_{\rm row}=\operatorname{lcm}_{-\ell\le j\le r}|1+dj|.
\]
A maximal prime power greater than \(n\) still occurs at just one index. The same numerator argument gives
\(\operatorname{den}(S_{\rm row})\ge[A_{\rm row}/\operatorname{lcm}(1,\ldots,n)]^2\).
The signed progression bound (7) also gives
\[
 A_{\rm row}\ge
 \frac{(d-1)^{n-1}\ell!r!}{(n-1)!}
 \ge\left(\frac{d-1}{2}\right)^{n-1}.
\]
Consequently
\[
 \log_2\operatorname{den}(S_{\rm row})
 \ge 2(n-1)\log_2(d-1)-O(n).
\tag{12}
\]
Thus a broad complete progression row containing a true pair already has a large exact scalar output, including when the true site lies in its interior.

The proof does not require factoring these denominators algorithmically. It proves a lower bound on the number of bits of an exact reduced numerator/denominator output. Fixed positive integer reciprocal powers obey the same argument with that power in place of two. Cancellation between different rows has not been bounded here. An absolute-error approximation, a symbolic unevaluated sum, or a requested residue has a different output contract and is not subject to these exact-output bounds.

## What the acquired additive-resolvent theorem supplies

The sibling [additive-resolvent theorem](../../morerumor/ADDITIVE_RESOLVENT_TENSOR_PRICE.md) is an actual finite-precision supplier under a different input contract. It starts with an explicitly supplied layered path graph, one path per word, and a denominator \(t\) that is an initial constant plus a sum of written rational edge labels, with \(t\ge1\) on every accepted path. For a polynomial numerator \(P\), it computes prefix sums of \(P/t^m\), and products with two such denominators, by separated exponential approximations and ordinary additive-moment propagation. Signed edge increments are allowed: shortest-path potentials make them nonnegative while preserving the path totals. Its cost is polynomial in the graph and filter sizes, numerical exponent \(m\), requested precision, coefficient and partial-reading bit heights, and its moment count \((D+2J+1)^{r+2}\). Here \(D=\deg P\), \(r\) is the number of additive readings, and \(J=O(u+m\log(m+u+2))\); the pointwise precision \(u\) includes the requested aggregate precision plus the logarithms of the path-count and numerator bounds. For two denominators use their larger truncation degree. It also pays the extra \(\log(1/\gamma)\) precision for a supplied positive signed-Gram margin \(\gamma\). The graph, the additive readings and that margin are substantive inputs.

For a quantitative relative-visibility promise, a separate supplied margin is unnecessary. If a nonzero bank has \(p\) rational features of per-word numerator and denominator height at most \(B\) bits, a basis of independent actual columns and a nonzero minor give \(\lambda_{\min}^+(G)\ge2^{-O(p^2B+p\log p)}\). With relative visibility at least \(\eta\), the small-prime signed test therefore has a known positive absolute margin. The [finite-precision Gram decoder](../product-gram-decoding-at-finite-precision.md) uses \(O(n+p^2B+p\log(2p)+\log(1/\eta))\) accuracy bits for \(n\)-bit words, without forming any global exact denominator. This refines the margin input under those stronger quantitative hypotheses. It still needs a supplier for every requested approximate entry and prefix.

Equation (1) does not supply such a small graph. Its denominator changes sign across the hyperbola, and \(XY-N\) is not an additive reading on the plain independent-bit path. Treating \(X,Y\) as two additive readings permits polynomial numerators but does not make their product an additive denominator. Replacing the residual by its absolute value or square restores positivity but still does not provide the required additive source. A graph retaining an entire operand would be a valid construction, with its numerical state count charged. These facts leave other small graphs and direct approximate contractions open; they identify what the quoted theorem presently requires.

There is a more specialized acquired nonperiodic scalar in [rational lines for the free-carry correlation](../rational-lines-for-the-free-carry-correlation.md): the exact joint parity correlation over an arbitrary odd address interval, including its residue modulo \(2L+1\), costs \(O(N^{1/3}\operatorname{poly}(L))\). It uses continued-fraction lines, exact integer-contact corrections and fixed-degree Euclidean floor moments. This prices a genuine joint sum but is much larger than the target. The [smooth reciprocal-phase supplier](consecutive-quotient-readings-by-reciprocal-phase-blocks.md) has its own explicit quotient and phase-band costs; neither source supplies the real Gram of (1).

The concrete remaining question for this amplitude is an acquired approximate joint source or direct real product-Gram computation that avoids the exact source-height cost. Point evaluation, best-approximation existence and the additive-resolvent theorem do not by themselves provide it.
