# Testing a whole interval of factor gaps with one secant

Let \(N\ge16,\ L=\operatorname{bitlen}(N)\). On integer sites \(2\le x<y<N,\ xy\ge N\), put \(d=y-x\) and \(A=4xy/d\). A true word has \(xy=N\). The symmetric-derivative construction supplies \(g(h)=\min(A+hd)\) and one minimizing word in polynomial bit work for the rational slopes used below. It uses \(E=N^{32}\), exact reconstruction from a constant-relative-accuracy reading, and a neighboring slope to identify an extreme minimizer in case of a tie. Exponent lengths and required precisions are charged there. Squares can also have a diagonal pair, found by a direct integer square test. [Secant support theorem](secant-search-from-symmetric-product-derivatives.md)

## An exact interval predicate

For a supplied integer interval \(1\le a\le b\le N-3\), read the support at
\[
             h=\frac{4N}{ab},\qquad c=4N(1/a+1/b).
\]
Here \(h\le4N\), with reduced denominator at most \(N^2\), so the exact support theorem applies even at \(a=b\). Both endpoints of the true curve \(A=4N/d\) have score \(c\). At **any** legal site, clearing the positive denominator gives
\[
 A+hd\le c\quad\Longleftrightarrow\quad
          0\le xy-N\le \frac{N(d-a)(b-d)}{ab}.                    \tag{1}
\]
The lower inequality is legality. The right side forces \(a\le d\le b\). Thus \(g(h)>c\) certifies the entire interval empty of true gaps. If \(g(h)\le c\), a support minimizer supplies a physical word in the indicated interval with integer residual at most
\[
                         R(a,b)=\left\lfloor\frac{N(b-a)^2}{4ab}\right\rfloor .
\]
Verify it by multiplication. When \(R(a,b)=0\), the predicate is exact for existence of a factor in the interval; for larger residual bounds a false word may pass. At a singleton a pass always returns its true pair. Scalar comparison alone suffices for a pruning decision. Finding all factors requires resolving the other gaps after any individual success.

For a geometric alternative, the continuous region in (1) on the ordered box is convex: \(xy\ge N\) is a convex epigraph, and the upper bound is the sublevel \(4x+4x^2/d+hd\le c\), a linear function plus a quadratic-over-linear convex function for \(d>0\). Use the integer-equivalent closed box \(2\le x,\ x+1\le y\le N-1\). Clearing \(d\) gives a bounded rational semialgebraic description of fixed degree and dimension. Exact integer feasibility or linear support on this set, including its intersection with a rational line, therefore also prices the interval test. This identifies the geometric information supplied by the scalar. [Convex integer optimization, Khachiyan and Porkolab, Theorem 1.2](https://www.math.ucdavis.edu/~deloera/MISC/LA-BIBLIO/trunk/Khachiyan/00230207.pdf#page=2)

## Disjoint recursion and its invoice

Start with \([D,\min(2D-1,N-3)]\) for successive powers of two \(D\le N-3\). Test each nonempty interval, pruning it on a failed predicate. Split a passing nonsingleton into two disjoint integer intervals by its midpoint, unless an exact terminal below resolves it. For witness search a verified pair permits an immediate return. For a full list one may simply record and deduplicate successes and continue down to the singletons. Integer bins at any one depth are disjoint, including their boundaries.

Let \(P_{D,l}\) count the passing bins actually tested in the \(D\) block at depth \(l\), with the root at zero. The number of support-value calls for the predicate is at most the number of initial bins plus \(2\sum_{D,l}P_{D,l}\), including negative calls. The exact count for a completed traversal is the number of roots plus twice the number of passing bins which were split. Retrieving a minimizing word for a passing bin costs at most one additional neighboring support-value call; each value itself uses a constant number of scalar readings. This charges occupied **intervals of the physical region (1)**, regardless of how many vertices lie on the lower chain. To bound that invoice, a depth-\(l\) bin has diameter at most \(D/2^l\), since its site count is at most \(\lceil D/2^l\rceil\). Its residual bound is at most \(R_l=\lfloor N/(4\cdot4^l)\rfloor\). Disjoint gaps let us assign distinct physical words to the passing bins at that depth. Thus
\[
               P_{D,l}\le \min\!\left(2^l,\ \sum_{r=0}^{R_l}\tau(N+r)\right).
\]
This estimate requires no acquisition of nearby divisor counts. For any fixed \(\epsilon>0\), \(\tau(m)\le C_\epsilon m^\epsilon\): for primes \(p\ge2^{1/\epsilon}\) use \(e+1\le 2^e\le p^{\epsilon e}\), and take a finite product of the maxima of \((e+1)p^{-\epsilon e}\) for the smaller primes. Up to \(2^l=N^{1/3}\) the first term therefore gives a geometric bound, and beyond it the second contributes \(O_\epsilon(N^\epsilon(1+N/4^l))\) per level. There are \(O(L)\) blocks and levels per block. This gives \(N^{1/3+o(1)}\) calls for the elementary complete traversal without alternative terminals. It is a coarse all-input bound. Classical unconditional factoring algorithms already achieve smaller numerical exponents. [Earlier comparison of priced integer-line ranges](shared-exponent-intervals-for-factor-witnesses.md#balanced-tangent-intervals)

## Exact terminals on a passing interval

**Ordinary rows and columns.** The smallest legal first coordinate at gap \(d\) is \(x_d=\lceil\phi(d)\rceil\) with \(\phi(d)=(\sqrt{d^2+4N}-d)/2\). In the specified gap range this gives \(2\le x_d,\ x_d+d<N\). Indeed \(\phi\) decreases with derivative between \(-1/2\) and zero, and at \(N-3\) its ceiling is two. Thus \(x_d\) is nonincreasing and \(x_d+d\) is nondecreasing. A support minimizer at gap \(d\), and every true word there, must use \(x_d\). If either physical coordinate agrees at the endpoint minimal words, a single division checks the entire interval for all factors, with a gap and box check on the quotient. A single oblique physical line cannot contain the minimal words at two consecutive gaps: their displacement is either \((0,1)\) or \((-1,0)\). Other gap residue classes require a certificate if an oblique line is used.

**An arbitrary physical line or a short family.** Apply exact integer supports to (1) with the box and gap constraints. A fixed \(x\) is immediate. Otherwise take integer endpoints at the minimum and maximum \(x\) and maximize the absolute determinant against the segment joining them, using two linear objectives. A zero maximum certifies that *all* integer sites in (1) lie on that physical line, including when its primitive step skips many gaps. In the planar case the support-triangle and Gauss-reduction procedure supplies an integer primitive normal. Query the actual minimum and maximum levels of that normal on (1). The count \(J\) of integer levels in this range is known before enumerating any of them. One may also test a supplied primitive normal or the two coordinate directions and take the smallest count. For each enumerated level, extended Euclid gives a particular integer solution and a primitive parametrization of every lattice site on the line. Substitution into \(xy=N\) gives a polynomial of degree at most two in the parameter. Solve it with rational arithmetic and integer square roots and check all roots, the box and gap. A nonconstant line meeting the positive box cannot lie on \(xy=N\). Every level, including one giving no solution, costs polynomial bit work in the written data. An unsuccessful bounded-width trial costs the support and reduction operations only if enumeration was declined. [Support triangle and Gauss reduction](fine-relative-high-symmetric-jets-on-the-full-product-cap.md#why-few-integer-lines-suffice)

**Aligned divisor windows.** A true gap in \([a,b]\) has integral first coordinate in
\[
    [\,\lceil\phi(b)\rceil,\ \lfloor\phi(a)\rfloor\,]
       \cap[2,\lfloor\sqrt N\rfloor].
\]
Integer square-root comparisons give the exact endpoints. Split by \(2^h\le x<2^{h+1}\) and put \(U=L+1,\ w_h=\lfloor h^2/U\rfloor\). For a nonempty clipped subinterval \([A,B]\), precisely
\(1+\lfloor B/2^{w_h}\rfloor-\lfloor A/2^{w_h}\rfloor\)
aligned windows of width \(2^{w_h}\) meet it. The small-root theorem lists every divisor in each such window in polynomial bit work, even if there are none. Filter the reported divisors by the interval, product, and gap, since either end window may extend outside it. The sum of these counts over terminal intervals pays all attempts; repeated windows may be memoized. A direct scan over gaps with square tests or over this smaller-coordinate interval with divisions is another fully priced option. [All-divisors window theorem and the eight subintervals used in its proof](summing-binary-affine-powers-on-short-factor-windows.md#listing-every-retained-pair-in-a-window)

A budget for a hybrid traversal must include the failed support tests, interval conversions and geometric width trials actually made, plus the levels, windows or sites at every terminal. The new pruning rule permits an entire gap interval to be discarded from its exact secant reading. It gives an input-dependent cost certificate, without establishing a quarter-exponent or other subexponential all-input bound.
