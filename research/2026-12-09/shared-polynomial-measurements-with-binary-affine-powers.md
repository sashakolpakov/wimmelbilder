# Positive quadrature for binary affine powers with polynomial numerators

Let \(W(x,y)=\prod_{\nu=1}^k|L_\nu(x,y)|^{-2e_\nu}\), where the \(L_\nu\) are written complex-rational affine forms and the \(e_\nu\) are positive integers written in binary. Assume the factors are nonzero on the bounded real domain being used. On a hard integer rectangle suppose that for each integer \(y\), the values \(W(x,y)\) are monotone in \(x\). The direction can vary with \(y\). There is a deterministic algorithm returning actual operand pairs \(z_j\) and positive weights \(w_j\) such that, **simultaneously for all complex polynomials \(P\) of total degree at most \(d\)**,

\[
 (1-\varepsilon)\sum_{(x,y)}W(x,y)|P(x,y)|^2
 \ \le\ \sum_j w_j|P(z_j)|^2
 \ \le\ (1+\varepsilon)\sum_{(x,y)}W(x,y)|P(x,y)|^2 .
\]

For \(0<\varepsilon\le1/2\), construction, storage and bit work are polynomial in the binary input length, \(d+1\) and \(1/\varepsilon\). The numerical exponents can be exponentially large. The same construction works on supplied disjoint rational slabs of known row orientation at the additional geometric price below. It computes a relative approximation to the **joint two-operand sum**. The nodes are chosen without knowing the polynomial coefficients. The shared-key predecessor uses summation by parts with geometric counts for a different written distribution. [Shared-key monotone tilts](/Users/sasha/morerumor/MONOTONE_SHARED_KEY_TILTS.md)

## One positive rank rule for all polynomial numerators

Number the \(n\) sites of an interval starting at one. Use ranks \(r_1=1\), \(r_{j+1}=\lfloor(1+\delta)r_j\rfloor+1\) through \(n\), with weight \(r_j-r_{j-1}\) and \(r_0=0\). There are \(O(1+\delta^{-1}\log(n+1))\) ranks. For a prefix of length \(s\), its represented count is the largest chosen rank at most \(s\), between \(s/(1+\delta)\) and \(s\). This remains true when a longer rank list is cut off at an unknown row length. Empty prefixes have weight zero. The rule applies from the heavier end of a decreasing sequence.

For fixed \(n\), a single rule handles both orientations. Add cuts \(0,n\), all ranks \(r\le n\), and their reflections \(n-r\). In the common sorted list put the cardinality of each block \((p,q]\) at its right endpoint \(q\). The represented count of a prefix of length \(s\) is still between \(s/(1+\delta)\) and \(s\). The count of a suffix of length \(s\) is between \(s\) and \((1+\delta)s\), since the smallest rank at least \(s\) (including \(n\)) is at most \((1+\delta)s\) by integrality. These statements put the absolute cumulative discrepancy at most \(\delta s\) at every rank starting from either end.

Here is the polynomial error bound that permits coherent numerators. For an initial interval of length \(s\) from a supported end, put \(f(i)=|P(i)|^2\) and \(A=\sum_{i=1}^s f(i)\). Summation by parts bounds the absolute error on this interval by

\[
            \delta s \left(f(s)+\operatorname{TV}_{[1,s]}(f)\right).
\]

If \(s-1\ge 8(d+1)^2\), then
\[
 \operatorname{TV}(f)\le 2\|P\|_2\|P'\|_2
       \le \frac{4(d+1)^2}{s-1}\int_1^s f .
\]
For the second inequality expand in orthonormal Legendre polynomials on \([-1,1]\). The derivative matrix entry in degrees \(i>j\) is \(\sqrt{(2i+1)(2j+1)}\) when \(i-j\) is odd and zero otherwise. This follows by integration by parts, orthogonality, and the endpoint values of the ordinary Legendre polynomials. Its squared Frobenius norm is at most \((d+1)^4\). Rescaling the interval gives the stated \(L^2\) derivative bound, also for complex coefficients. Comparing the integral with the left endpoint sum on the \(s-1\) unit intervals costs at most \(\operatorname{TV}(f)\), so \(\int f\le2A\). Also \(f(s)\le\int f/(s-1)+\operatorname{TV}(f)\). Thus the relative prefix error is at most \(80\delta(d+1)^2\). For shorter intervals take \(\delta\le1/[32(d+1)^2]\). The integer cumulative discrepancies there have magnitude less than one, so every rank of that interval is represented exactly. The same proof works from the opposite end for the reflected rule.

For any nonnegative monotone envelope \(v\) on this interval, its superlevel sets are prefixes or suffixes. Integrating the preceding inequality over their thresholds gives a relative bound for \(\sum v(i)|P(i)|^2\) using the identical nodes with each weight multiplied by \(v(i)\). This holds also when the polynomial vanishes identically on the sites. Taking, for example, \(\delta=\varepsilon/[2000(d+1)^2]\) leaves room for applying the rule twice and rounding positive weights.

## Computing the joint sum

On the rectangle use the reflected rule in \(x\). Its ranks and integer weights are the same at every \(y\). After the first approximation, each selected \(x\) requires a sum over integer \(y\) of \(W(x,y)|P(x,y)|^2\). On this slice write \(Q_\nu(y)=|L_\nu(x,y)|^2\). Its positive denominator implies that the sign of \(\partial_y\log W\) is the sign of the rational polynomial numerator

\[
              -\sum_\nu e_\nu Q_\nu'(y)\prod_{\mu\ne\nu} Q_\mu(y).
\]

Its degree is at most \(2k-1\). Its coefficient heights after clearing denominators are polynomial in the written inputs, including the binary exponent lengths. Isolate its real roots and split into \(O(k+1)\) consecutive integer intervals of monotonicity, giving each integer root at most one site. Identically zero gives a constant envelope. Exact rational polynomial root isolation, comparisons with integers, and rounding these cut points have polynomial bit cost. On each interval apply the one-dimensional rule. The restriction of \(P\) to every slice still has degree at most \(d\). The two relative inequalities compose by positivity. The number of sampled pairs is \(O((k+1)[1+\delta^{-1}\log(n_x+1)][1+\delta^{-1}\log(n_y+1)])\) for axis lengths \(n_x,n_y\).

The integer-row monotonicity promise suffices. A sufficient certificate on a real rectangle can be tested by excluding two points with the same \(y\) and strictly opposite signs of \(\partial_x\log W\). Clearing its positive denominator gives a fixed-variable real polynomial decision problem, polynomial in the numerical degrees and binary coefficient sizes. No direction flag is needed for the reflected rule. [Renegar's existential decision algorithm](https://www.sciencedirect.com/science/article/pii/S0747717110800033)

At every selected pair the \(Q_\nu\) are positive rationals of polynomial height. Evaluate \(-\sum e_\nu\log Q_\nu\) to absolute error \(O(\varepsilon)\) using an extra \(O(\log(2+\sum e_\nu))\) bits for the individual logs. This gives \(W\) to relative error \(O(\varepsilon)\) in compact mantissa and binary-exponent format. One can use dyadic upper estimates for \(\log 2\) to adequate precision in range reduction. The exponent of a returned weight has polynomial bit length. Multiply by the known rank multiplicities. With sufficiently small rounding constants these positive weights retain the displayed guarantee. For a supplied rational \(P\), evaluate \(P(z_j)\) by exact rational arithmetic. Positive contributions can be summed relative to the largest binary exponent, dropping a total tail bounded by the requested relative tolerance. For a written polynomial basis, the node list represents a simultaneous relative Gram approximation even for singular Grams. It requires no entrywise rounding of a dense matrix with poorly conditioned directions.

## Moving row boundaries

A more general priced domain is a disjoint list of bounded rational slabs, each between two affine functions of \(y\) on an interval of rows, with specified open or closed edges. On each slab assume that the envelope is monotone in \(x\) from a known heavier end. Uniform direction on the real slab can again be certified by the polynomial derivative sign. Use the one-ended rank list up to an upper bound on all row lengths. Retain a rank \(r_j\) whenever the row contains its \(r_j\)-th point, weighting it by \(r_j-r_{j-1}\). At that rank the sampled \(x\) is the appropriate floor or ceiling of the heavy boundary, plus an integer shift. For an included lower boundary \(x=\alpha y+\beta\), for example, the \(r\)-th point satisfies

\[
            \beta+r-1\le x-\alpha y<\beta+r .
\]

Intersect this unit strip with the original slab. This enforces the far boundary and handles empty rows. Reversing the inequalities and shifting the included endpoint covers the other endpoint conventions.

For each rank the integer points in this polygon may be obtained on parallel lines. Let \(D\ge1\) bound the number of consecutive rows. For any primitive integer pair \((v,u)\), the integer \(c=vx-uy\) ranges over at most \(O(1+|v|+D|v\alpha-u|)\) levels inside the strip. Compute outward-rounded endpoints, enumerate all such levels, parametrize the linear Diophantine equation on each, and clip to the slab and the unit strip. Each nonempty level gives an interval in an integer progression. Along it each \(L_\nu\) is affine and each \(P\) is an ordinary polynomial of degree at most \(d\) in the progression parameter. The derivative test and second quadrature apply exactly as on a vertical slice.

One available choice for \((v,u)\) uses the reduced denominator and numerator of the anchor slope \(\alpha\). Its invoice depends only on that slope's numerical denominator. Alternatively, two-dimensional Gauss reduction on \(\{(v,D(v\alpha-u)):v,u\in\mathbb Z\}\) gives a shortest Euclidean vector after rational scaling. The corresponding primitive pair has \(\ell_1\) cost within \(\sqrt2\) of the best such choice. This includes \(v=0\), which prices individual rows. The number of visited levels is charged for each slab and rank. Half-open ownership of shared edges and one visit per level preserve multiplicity.

The construction permits any coherent linear combination of polynomial numerators sharing the envelope. Distinct complex denominator profiles can be brought into this result when a common-denominator rewrite with affordable **numerical** numerator degree is supplied. In the 36-factor product bank, any full proper row containing a proper interior divisor can have tiny values on both sides of its true pair. Such a row violates the rectangle monotonicity premise, and affordable moving boundaries that capture all those peaks are still missing. [All-input product bank](semiprime-recovery-2026-12-01/binary-powers-of-affine-factors-and-product-concentration.md)
