# Dyadic product filters by area and occupied residue classes

Let \(N\) be a positive odd integer and \(m\ge1\). In a bounded convex region \(C\subset\mathbb R^2\), retain the integer sites with \(xy\equiv N\bmod 2^m\). Suppose the input prices integer feasibility and linear optimization, with attaining sites, after rational affine lattice substitutions of ranks one and two. A bounded convex semialgebraic set with a fixed-variable rational polynomial description has these operations. Encode a bounding box, charge all coefficient heights and degrees, and allow polynomial bit work in \(m\) for arithmetic modulo \(2^m\). The secant lens below is one such region. [Convex integer optimization, Khachiyan–Porkolab, Theorem 1.2](https://www.math.ucdavis.edu/~deloera/MISC/LA-BIBLIO/trunk/Khachiyan/00230207.pdf#page=2)

For each \(h=2^k,\ 0\le 2k\le m\), the filtered sites have a disjoint description by finite arithmetic progressions, constructible in
\[
              O\bigl((1+h+\sqrt{V/h})\operatorname{poly}(\text{input},m)\bigr)
\]
bit work. Here \(V\) is an upper bound on the area of the convex hull of the original integer sites. The proof gives a computable bound from three sites. The resulting progressions give exact counts, witnesses and extrema of a linear objective. A positive weight whose restriction to a progression has a priced sum can also be summed by adding the progression costs. For signed binary powers of written rational univariate polynomials, fine relative accuracy on each nonzero progression suffices and all terms are positive. [One-dimensional power sums](fine-relative-sums-of-signed-binary-powers-on-an-integer-interval.md)

## A coarse affine condition and an exact line condition

For \(h\ge2\), loop over the odd \(0\le c<h\). In the class \(x\equiv c\bmod h\), put \(y_c=[Nc^{-1}]_{h^2}\) and \(b_c=[-Nc^{-2}]_h\). The condition \(xy\equiv N\bmod h^2\) gives exactly
\[
                x=c+hu,\qquad y=y_c+h b_c u+h^2v,\qquad u,v\in\mathbb Z .
\]
In fact \(1/(c+hu)\equiv c^{-1}-huc^{-2}\bmod h^2\). The determinant of this affine parametrization is \(h^3\), and the classes are disjoint. For \(h=1\), take the full original lattice as the single class. Only this coarse test is imposed at this stage. [Earlier affine pieces of the dyadic inverse graph](polynomial-covers-of-a-dyadic-inverse-graph.md)

Use the following support calculation in each class, in its own integer coordinates. An empty class takes one feasibility test. A singleton or collinear class fits on one line, with endpoints found by support. In the planar case choose integer sites \(a_0,a_1\) at the horizontal extremes and \(a_2\) maximizing \(|\det(a_1-a_0,a_2-a_0)|\) by two support calls. A constant horizontal coordinate gives a vertical line, and a zero determinant with distinct extrema gives collinearity. Otherwise form \(B=[a_1-a_0,\ a_2-a_0]\). In coordinates \(z=B^{-1}(a-a_0)\), determinant extremality bounds \(|z_2|\le1\); horizontal extremality gives \(0\le z_1+\gamma z_2\le1\) for \(0\le\gamma\le1\), hence \(|z_1|\le2\).

The physical triangle belongs to the hull of the original integer sites. Its area is \(h^3|\det B|/2\), so \(|\det B|\le2V/h^3\). Gauss-reduce the row lattice of \(B\), tracking the unimodular row operations. If the shorter reduced row is \(w^\top B\), then \(w\) is a primitive integer normal and \(\|w^\top B\|\le(2|\det B|/\sqrt3)^{1/2}\), by the reduced angle and the determinant. Every site has \(|w^\top(a-a_0)|\le3\|w^\top B\|\). Enumerate that many levels up to a constant factor, preferably using the actual integer minimum and maximum, and charge the empty ones too. On each nonempty line convexity and its two integer extrema give one contiguous interval in a primitive integer parameter. This uses \(O(1+\sqrt{V/h^3})\) levels per class. The same initial triangle on the original lattice provides \(V=8|\det B_0|\), since the integer hull lies in the image of \([-2,2]\times[-1,1]\). An originally collinear set can go directly to the next step. [Support triangles and planar reduction](fine-moments-of-quasiconvex-polynomial-energies.md#testing-for-a-nonzero-mark-on-a-cap)

On a line the original physical coordinates \(x=x_0+u_0 n,\ y=y_0+v_0 n\) are affine in its parameter. Impose the *full* product condition by solving \(An^2+Bn+C_0\equiv0\bmod 2^m\). The physical step may have a common factor. The following procedure still returns at most four disjoint dyadic residue classes of \(n\).

* If all coefficients vanish modulo \(2^m\), keep the entire interval. Otherwise divide their common power of two out of the coefficients and modulus. Write \(2^s\) for the remaining modulus.
* For odd linear coefficient the derivative is odd. Test the two residues modulo two. Every root has exactly one lift at each successive bit since adding \(2^i\) changes the polynomial by \(2^i\) modulo \(2^{i+1}\) for \(i\ge1\). For even quadratic and linear coefficients the remaining constant is odd, giving no root.
* For odd quadratic coefficient and even linear coefficient, multiply by \(A\) and complete the square:
\[
                 (An+B/2)^2\equiv (B/2)^2-AC_0\bmod 2^s .
\]
  A zero right side requires \(An+B/2\equiv0\bmod 2^{\lceil s/2\rceil}\). A nonzero right side of odd valuation gives no root. At valuation \(2j<s\), divide by \(2^{2j}\) and lift the odd roots \(v\) of the resulting odd unit modulo \(2^{s-2j}\). There are at most four at every precision: for precision \(t\ge3\), ratios of two odd roots square to one, and \(2^t\mid(w-1)(w+1)\) implies \(w\equiv\pm1\bmod 2^{t-1}\). The smaller precisions are direct. Test both children of each current root. Pull each final class \(An+B/2\equiv2^j v\bmod 2^{s-j}\) back by the inverse of \(A\). This representation includes all free upper bits of a repeated square-root fiber.

Clipping each returned class to the integer parameter interval gives one finite progression, with a count and endpoints by division. Different classes, line levels and coarse cells have disjoint sites. This proves the work bound and the stated operations. The quadratic step uses the same compressed square-root fibers as the earlier affine-swap calculation. [Dyadic square-root fibers](parity-of-inverse-rectangles-near-multiplicative-translates.md)

## Choosing the cutoff and the scope of the improvement

When \(1+V^{1/3}=O(2^{m/2})\), one can take an allowed \(h\) within constant factors of \(1+V^{1/3}\), capping at \(2^{\lfloor m/2\rfloor}\). The cost is \(O((1+V^{1/3})\operatorname{poly}(\text{input},m))\). For a square of side \(\Theta(2^{m/2})\), for example, \(V=O(2^m)\) and \(h=2^{\lfloor m/3\rfloor}\) gives \(O(2^{m/3}\operatorname{poly}(\text{input},m))\) for an exact count. The general algorithm may instead use the original measured number of line levels with \(h=1\).

For feasibility and linear support there is also the full affine alternative with \(2^{\lceil m/2\rceil-1}\) classes: specify \(c\bmod 2^{\lceil m/2\rceil}\), use the inverse linearization modulo \(2^m\), and optimize directly on each transformed region. Thus these operations may use the smaller of the full-affine and cube-root-area costs, up to polynomial factors. Exact lattice counts on rational polygons are also polynomial per full affine class in fixed dimension. An arbitrary curved convex lens has been supplied with a support operation; using the full-affine cost for *counting* on that lens would require a separately priced counting operation. The progression algorithm above gives counts on curved lenses at its own \(h+\sqrt{V/h}\) price. [Fixed-dimensional rational-polytope sums](https://arxiv.org/pdf/0706.2354#page=4)

For the secant lens \(a\le d=y-x\le b\), \(N\le xy\le N+r(d)\) where \(r(d)=N(d-a)(b-d)/(ab)\), one may choose the area bound
\[
                    V= \frac{N(b-a)^3}{6ab\sqrt{a^2+4N}} .
\]
At fixed \(d\), the positive solution for \(x\) at product \(p\) has derivative \(1/\sqrt{d^2+4p}\) in \(p\). Integrate the resulting thickness \(r(d)/\sqrt{a^2+4N}\) over \(d\); the coordinate change \((x,d)\mapsto(x,y)\) has determinant one. A zero-width lens can be handled on one line. The uniform bounds above concern the explicitly clipped geometry. A whole modular period in both coordinates can have much larger area. [Exact secant lens and physical gap bounds](testing-factor-gap-intervals-with-a-single-secant.md)

## Refining only occupied residue classes in a product band

There is a second algorithm on any such convex positive region with \(N\le xy\le N+R\) at every integer site, for a known integer \(0\le R\le N^{O(1)}\). Start at \(k=0\). Test the children of each occupied class \(c\bmod 2^k\), using the affine condition at modulus \(4^{k+1}\). Each child lies inside its parent. At the first level only the odd class is needed. Stop at \(k=\lfloor m/2\rfloor\); if \(m\) is odd, test the at most two refinements with \(c\) specified one bit further but the product congruence imposed only modulo \(2^m\). For \(m=1\) this is the single class of odd \(x,y\). The leaves are exact for the full requested congruence. Use support on each leaf and combine extrema or witnesses, as needed.

Let \(A_k\) denote the number of occupied coarse classes at level \(k\). Distinct occupied classes contain distinct actual words. Their products have the form \(N+4^k j\), giving
\[
             A_k\le\min\!\left(2^k,\
                     \sum_{j=0}^{\lfloor R/4^k\rfloor}\tau(N+4^k j)\right).
\]
One test at the root and at most two tests per expanded nonempty class charge the entire traversal, including failed children and the last partial lift. For any fixed \(\epsilon>0\), \(\tau(n)\le C_\epsilon n^\epsilon\); a proof via the small and large prime factors is given in the secant note. Splitting the sum of the displayed bounds near \(2^k=(1+R)^{1/3}\) gives
\[
 O\!\left((1+\min\{2^{m/2},R^{1/3}\})N^{o(1)}
                    \operatorname{poly}(\text{input},m)\right)
\]
for feasibility and linear support. The measured sum of the occupied counts can be used without the divisor-function relaxation.

If \(4^k>R\) before the final requested precision is reached, every remaining site's product is already exactly \(N\). Stop the congruence refinement. For a complete list within those classes, bisect the physical \(x\) interval, testing affine-class feasibility in each visited subinterval. At an occupied singleton \(x\) the only possible \(y\) is \(N/x\). Over the occupied classes this adds at most \(O((1+\tau(N))\log(2+N+R))\) tests. More generally if \(2^m>R\), the same listing works at the exact leaves. When several product values are possible at a leaf, the support test alone does not count all the sites there.

Both algorithms price their modulus choices, every tested residue and any final line or listing work. The first preserves convexity through affine changes and solves the remaining quadratic equation only on integer lines. The second uses witnesses of the coarse congruences to pay for refinement. Neither estimate supplies a subexponential all-input bound for locating a factor of \(N\).
