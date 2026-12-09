# Explicit dimension costs for joint folded-label sources

This is a uniform cost audit of the source in [joint folded labels](../joint-folded-labels-at-slopes-with-a-common-dyadic-factor.md), not a visibility theorem. The number of retained labels may grow. A deliberately conservative implementation has cost
\[
                  C\,I^{\,O((n+1)^4)},                         \tag{1}
\]
where \(C\) is the explicitly constructed chart count and \(n\le J+3\) is the largest affine-lattice dimension. The constant in \(O(\cdot)\) is absolute. In particular, this is not an assumption that exact lattice counting is fixed-parameter tractable.

Here \(I\ge2\) includes \(n\), the total number and bit lengths of the rational domain coefficients, lattice bases, written polynomial coefficients and binary power parameters on one chart; the number of written features; all **numerical** polynomial degrees; requested accuracy \(b\) for relative error \(2^{-b}\); \(\log(C+1)\); and the numerical inverse of any separately supplied complex regularity radius. Coordinate magnitudes and lattice indices enter by their bit lengths. Finite input partitions, substitutions, extra clips, and certificates must be written and charged. Sparse input polynomials may be expanded at cost \(I^{O(n)}\); an unwritten exponentially large bank is not part of this contract.

The eligible weights are the positive one-sided polynomial classes and the certified mixed-log class already proved in [one-sided bounds](../fine-polygon-sums-from-one-sided-polynomial-bounds.md) and [mixed logarithmic gradients](../mixed-log-gradients-and-fine-polygon-sums.md). Shape and positivity are required on each supplied real convex chart. Regularity must hold on every dimension-\(n\) padded barycentric box actually used below, including marked-support hulls and any newly acquired boxes in a clipped-relative refit. The conclusions are fine positive scalar sums, exact zero tests, the acquired common polynomial Gram frame and its clipped additive sums, and normalized sampling in expected cost of the form (1). If a weight has no eligible shape/regularity source, (1) supplies none.

## Exact lattice moments with a uniform dimension invoice

Put each supplied affine lattice into integer coordinates by Hermite/Smith normal form. Restrict to its actual affine span and reject an inconsistent coset. This is polynomial bit work; it does not average over a number of characters equal to the lattice index.

For a rational polytope in \(\mathbb R^n\), a uniform conservative short generating-function construction costs
\[
       2^{O(n^3)} I^{O(n^2)}\ \le\ I^{O((n+1)^3)}.             \tag{2}
\]
The primary reference for the signed cone decomposition is Barvinok, *A polynomial time algorithm for counting integral points in polyhedra when the dimension is fixed*, Lemma 5.3, Theorem 5.4 and Section 7, printed pp. 776–778. Section 7 explicitly records an input-size \(I^{O(n^2)}\) bound for its simplex problem. The rational-apex generating-function construction is Barvinok–Pommersheim, Theorem 4.4 and its proof, printed pp. 109–110. We use the slower bound (2), not the sharper dimension dependence stated there. [Barvinok 1994](https://www.math.ucdavis.edu/~deloera/MISC/LA-BIBLIO/trunk/Barvinok/barvinokpolytime.pdf#page=8) · [Barvinok–Pommersheim](https://library.slmath.org/books/Book38/files/barvinok.pdf#page=20)

Here is explicit accounting for the dimension-dependent integer-programming step in the cone proof. After restriction to the actual affine span, use the **dual normal-cone construction** of Barvinok–Pommersheim, Remark 4.3 and Theorem 4.4, printed pp. 108–110. Split full-dimensional simplicial normal cones, discarding lower-dimensional normal terms: after polarity those terms contain lines and have zero rational generating function. For a full-dimensional integer normal cone with generator matrix \(B\) and index \(D=|\det B|\), the coefficient lattice \(B^{-1}\mathbb Z^n\) has determinant \(1/D\). Lattice basis reduction gives a nonzero coefficient vector \(\lambda\) with
\[
       \|\lambda\|_\infty\le 2^{O(n)}D^{-1/n}.
\]
The integer split vector \(B\lambda\) therefore gives full-dimensional child indices at most \(2^{O(n)}D^{1-1/n}\). For \(D>2^{c n^2}\), with an absolute sufficiently large \(c\), this is at most \(D^{1-1/(2n)}\). Stop otherwise. There are at most \(2^n\) retained children per split, and depth \(O(n\log I+n\log(n+1))\). Generator bit heights increase additively by \(O(n+\log n)\) per level, since \(B\lambda\) has coordinates at most \(n2^{O(n)}\|B\|_\infty\). No shrinking-index assertion about lower-dimensional face lattices is needed.

At a terminal normal cone, primitive dual generators are obtained by dividing the columns of \(\operatorname{sgn}(\det B)\operatorname{adj}(B)^T\) by their positive integer contents. The normal-cone formula then applies its prescribed overall sign to these rays. Their index is at most
\[
                   D^{\,n-1}\le 2^{O(n^3)}.
\]
Enumerate that many representatives in the dual cone's translated half-open fundamental parallelepiped by HNF. This gives the factor in (2), without treating a fixed-dimensional Lenstra call as free. The reduction estimate follows from the product-of-basis-lengths bound in Lenstra, Section 3, printed pp. 544–545; taking a shortest vector among that reduced basis is enough. [Lenstra's primary lattice-reduction account](https://pub.math.leidenuniv.nl/~lenstrahw/PUBLICATIONS/1983i/art.pdf#page=8)

Real vertices, normal generators and initial simplicial decompositions can be found by enumerating subsets of at most \(n+1\) defining objects and exact rational linear algebra. For \(F\) written facets this costs \(F^{O(n^2)}\), with polynomial individual coefficient heights. A translated dual leaf has a rational apex; its integer parallelepiped representatives are computed by floors in lattice coordinates. Lower-dimensional polytopes are first pulled back to their actual affine integer lattice; inconsistent affine spans contribute zero. Consequently the construction gives an actual signed list
\[
 \sum_{\nu}\epsilon_\nu
 \frac{z^{a_\nu}}{\prod_{\ell=1}^{n_\nu}(1-z^{b_{\nu\ell}})},
 \qquad n_\nu\le n,                                         \tag{3}
\]
whose total written size satisfies (2). Lower-dimensional pieces and strict lattice inequalities are handled explicitly, not discarded.

The polynomial-weighted specialization does not require adding one lattice variable per unit of degree. For a numerical degree bound \(D_0\), substitute \(z_i=\exp(s\xi_i)\) into (3), with \(\langle\xi,b_{\nu\ell}\rangle\ne0\). Laurent expansion through degree \(D_0\), after allowing pole order \(n\), gives all moments \(\sum_x\langle\xi,x\rangle^j\), \(j\le D_0\). Choose \(v=(1,t,\ldots,t^{n-1})\) avoiding every denominator vector: if there are \(R\) vectors, at most \((n-1)R\) integers \(t\) are forbidden. Choose integer \(A>D_0\max_{\nu,\ell}\|b_{\nu\ell}\|_1\) and use
\[
                   \xi=A v+\gamma,\qquad
                   \gamma\in\{0,\ldots,D_0\}^n.              \tag{4}
\]
Each direction still avoids every pole, since \(\langle v,b\rangle\) is a nonzero integer. For fixed \(j\), the directional moment is a polynomial of degree \(j\) in \(\xi\); tensor interpolation recovers the ordinary monomial moments, including their multinomial factors. The overhead is \((D_0+1)^{O(n)}\) times polynomial series and rational-arithmetic work in the written size of (3). Factorials, Bernoulli coefficients and interpolation denominators through order \(D_0+n\) have polynomial bit lengths in that order and the existing coefficient heights. The exact output has the usual polynomial height bound from the coordinate box and the written mark. Thus (2), enlarged to include \(D_0\) and the mark, also prices exact moments. This is an explicit version of the fixed-dimensional weighted statement in De Loera–Hemmecke–Köppe–Weismantel, Lemma 3.1, printed p. 149. [Weighted generating functions](https://www.math.ucdavis.edu/~deloera/RECENT_WORK/fptasNLIP.pdf#page=3)

## Marked support hulls and fine analytic summation

The source needs the convex hull of sites where a written polynomial mark \(P\) is nonzero, not an oracle for an unknown integer hull. Start with the original supplied rational real polytope: triangulate it and retain all faces with disjoint relative-interior ownership. The choice \(P=1\) will acquire its integer hull as a special case, so this construction is not circular. A simplex with polynomial-height rational vertices has barycentric coordinates of polynomial height at every integer site in the bounded domain. Hence there is an acquired \(\Gamma=\operatorname{poly}(I,n)\) such that every nonzero barycentric coordinate is at least \(2^{-\Gamma}\).

On a simplex, bin all \(n+1\) barycentric coordinates into zero or positive half-open geometric bins of ratio \(1+1/(d_P+1)\). There are
\[
                 [O((d_P+1)(\Gamma+1))]^{n+1}                \tag{5}
\]
cells. If distinct nonzero-mark sites \(a,b\) occupy one cell, all \(d_P+1\) integer sites \(a+t(a-b)\), \(1\le t\le d_P+1\), remain in the simplex. The restriction of \(P\) to their line is not identically zero, because \(P(a)\ne0\), so at least one of these sites has nonzero mark. It follows that \(a\) cannot be an extreme marked site. Thus each extreme marked site is the sole nonzero-mark site in its bin. An exact \(|P|^2\) moment, followed by coordinate bisection when positive, acquires a witness in every occupied bin and therefore acquires all marked vertices.

All face ownership is kept during this argument: a zero barycentric coordinate remains zero, and a positive one remains positive under the stated extrapolations. Strict rational inequalities can be tightened exactly on the current integer lattice. Within each original chart, across its initial decomposition there are at most \(I^{O(n^2)}\) acquired witness sites. Enumerating their faces and a pulling triangulation costs at most \(I^{O(n^3)}\). One may instead keep separate marked hulls within original simplices. The common global frame below does not require merging those hulls.

No later moment call is made on a giant accumulated facet list. Each call is on one resulting simplex/face intersected with its \(O(n)\) barycentric bands and the explicitly supplied clips. Its individual coordinates and facet coefficients still have polynomial bit heights in \(I\). Calling (2) on these pieces, rather than substituting the total inventory length for the per-piece input length repeatedly, is essential to the bound. Dense affine pullbacks and Taylor marks are likewise contracted after the geometric generating function has been built: their actual \(I^{O(n)}\) list length is charged, but is not fed back into the geometric input size in (2). Different charts' hulls are never merged; only pivot maxima and sums are global.

On each nonzero-dimensional face choose a largest barycentric coordinate, at least \(1/(n+1)\). Use real semiaxes \(c_i/[4(n+1)]\) in the independent coordinates, and bins of ratio \(1+\rho/[16(n+1)]\), where \(\rho\) is the acquired regularity radius. These real boxes stay inside the simplex; each bin lies at half the relevant complex radius. The one-sided polynomial and mixed-log proofs work on real diameters of these boxes. Their polarization bounds are uniform in the ambient dimension; the displayed barycentric padding accounts for the dependent coordinate.

The number of analytic cells is \(I^{O(n)}\) per simplex. A rectangular Taylor cutoff \(T\) has \((T+1)^n\) terms, total degree at most \(nT\), and tail at most \(n2^n2^{-T}\) times the acquired vertex bound. Taking
\[
 T=O\bigl(b+n+\log(\#\text{pieces})+
             \log(\#\text{sites})+\text{mark-height budget}\bigr)
                                                                    \tag{6}
\]
is polynomial in \(I\). Exact moments acquire the polynomial part. The normalized center scalar is evaluated with guarded logs and underflow truncation, as in the linked sources; no numerator or denominator of numerical binary-power length is expanded. Finite jets have degree \(nT\), and their coefficient bit heights are polynomial in \(I,T,n\). This proves the positive scalar part of (1), including rational compact scientific output.

## Shape decisions, global frames and repeated clips

The real shape conditions need no integer optimization oracle. A failure of positivity is an existential formula \(z\in P,\ F(z)\le0\). A failure of quasiconvexity of a polynomial or a positive-denominator rational function can be written using two points and their convex combination, with at most \(2n+1\) real variables. Clear only denominators already proved positive. For a mixed logarithm \(\ell=H+\sum_i e_i\log p_i\), put \(Q=\prod_i p_i\) and \(G=Q\nabla\ell\). With all \(p_i>0\), the two-point failure test is
\[
       x,y\in P,\qquad
       G(x)\mathbin{\cdot}(y-x)>0>
       G(y)\mathbin{\cdot}(y-x).                             \tag{7}
\]
It is an existential polynomial formula in \(2n\) variables. The degrees are numerical degrees of \(H,p_i\); binary \(e_i\) enlarge coefficient heights, not polynomial degrees. Quasiconcavity reverses the appropriate signs. The one-sided classes have acquired polynomial inverse radii. For mixed weights, a nonnegative Bernstein certificate can instead supply the stated regularity; its exact basis conversion has at most \((D+1)^{O(n)}\) coefficients. A mere real shape test does not replace the separate mixed-weight regularity condition.

Renegar's primary Theorem 1.1, printed pp. 260–261, gives bit complexity \(H(\log H)(\log\log H)(sD)^{O(v)}\) for a single existential block with \(v\) variables, \(s\) atomic polynomials, degree at most \(D\), and integer coefficient bit length \(H\), with Boolean formula evaluation charged. Hence these tests cost \(I^{O(n)}\) on a supplied chart. Even if a test is repeated on a marked hull with \(I^{O(n^3)}\) explicitly enumerated facets, the bound is \(I^{O(n^4)}\). No quantifier-elimination output formula is requested. [Renegar 1992, Theorem 1.1](https://doi.org/10.1016/S0747-7171(10)80003-3) ([readable primary text](https://www.researchgate.net/publication/200018947_On_the_computational_complexity_and_geometry_of_the_first-order_theory_of_the_reals_Part_I_Introduction_Preliminaries_The_geometry_of_semi-algebraic_sets_The_decision_problem_for_the_existential_theor))

For a written polynomial feature bank, use the acquired weighted pivot construction in [real-affine polygon Grams](../fine-relative-grams-for-real-affine-powers-on-lattice-polygons.md). At each of at most the written bank size many stages, an ordinary polynomial mark describes evaluations outside the previous span. Scan all marked-hull vertices over **all** charts and choose a point within a factor two of the largest eligible weight. The rational evaluation matrices and their minors have polynomial bit heights. The resulting rational cardinal polynomials have the original degree bound, with polynomially enlarged coefficient heights. Scientific pivot scales are retained in binary. The normalized Gram has an explicit positive eigenvalue floor supplied by the pivot rows.

The cross-entry calculations use positive scalar calls for squares and polarization. For a cross entry, first acquire the hull of the actual sites where the product of its two cardinal polynomials is nonzero, and normalize the scalar calculations on that product-cardinal support hull. The pivot bounds control the weight there before squares and polarization are used. These product marks have degrees and heights polynomial in \(I\). Thus the precision needed for a relative error in the acquired global frame is \(b+\operatorname{poly}(I)\), not the reciprocal of an unknown smallest eigenvalue. This is the existing frame argument applied to the acquired higher-dimensional pieces; a separate frame for each chart is not substituted for it.

Clipping by written affine inequalities preserves the per-piece moment representation, and the original real shape is inherited. Additive clipped calculations may retain the original certified Taylor pieces. A clipped Gram is additive at the common global scale; a clipped-relative assertion requires refitting on that clipped domain, pays another execution, and requires the mixed regularity certificate to cover all newly used padded boxes. A radius proved only for the old boxes is not silently reused on new ones. A list of \(R_{\rm query}\) requests costs at most \(R_{\rm query}\) times (1), with the actual largest clipped input size used for \(I\).

For positive laws, successive coordinate clipping and certified cumulative masses give exact normalized sampling by lazy comparisons. The logarithm of the total number of possible lattice sites and cumulative thresholds is polynomial in \(I\). The probability that a fresh uniform coin needs an additional \(s\) bits beyond this guard is \(O(2^{-s})\). A polynomial-in-precision source with exponent \(O(n^4)\) therefore has expected cost \(I^{O(n^4)}\) as well: the factorial moment factor is \(\exp(O(n^4\log(n+1)))\), absorbed because \(I\ge n\). The same reasoning applies to leverage sampling in the common frame. This is an expected bit-cost statement, not a constant-time random-real oracle.

## The resulting growing-label range

The conservative stages can be summarized without multiplying exponents unnecessarily:

| Acquired operation | Uniform bound |
|---|---|
| Congruence coordinates and individual rational heights | \(\operatorname{poly}(I)\) |
| Initial real triangulation | \(I^{O(n^2)}\) |
| A polynomial lattice-moment call | \(I^{O((n+1)^3)}\) |
| Marked witnesses across the initial triangulation | \(I^{O(n^2)}\) calls |
| Their explicit faces and triangulation | \(I^{O(n^3)}\) |
| Analytic bins and dense jets on each simplex | \(I^{O(n)}\) |
| Existential shape checks, including an enumerated hull | \(I^{O(n^4)}\) |
| A common weighted frame and its fine entries | \(I^{O((n+1)^4)}\) |

All elementary linear algebra, cone splitting, polynomial expansion and real-decision algorithms used here are uniform; their dimension factors were retained above. Products of the displayed call counts and per-call times remain within (1). Zero-dimensional faces are direct evaluations; empty supports are detected exactly. The argument makes no claim that the exponent four is optimal.

For the high-digit source \(h_i=[u+k_i v]_B\), one has a single affine-lattice cube in dimension \(J+2\), and setting \(u=0\) decreases that dimension. Under the linked source's assumption \(B>N\) and the proper physical operand bounds, every true pair lies on \(u=0\); this is only a necessary condition, and the slice also contains false candidates. Thus (1) prices genuinely growing joint banks on that public slice without scanning \(B\), but does not certify divisibility there. Full labels retain the explicit \(O(1+\sqrt D)\) chart multiplier from the linked source, and partial low precision retains its \(O(1+\sqrt{\gcd(A,D)})\) multiplier. These costs have not disappeared into \(I\). The separate planar construction with \(O((1+D)(J+1))\) charts remains available and can be cheaper.

Let \(L=\lceil\log_2N\rceil\) and
\[
              Q_N=(\log N)^{1/4}(\log\log N)^{3/4}.
\]
The sufficient budget condition furnished by this implementation is
\[
           \log(C+1)+(J+4)^4\log I=O(Q_N).                   \tag{8}
\]
For \(I=L^{O(1)}\), this permits, for example, \(J=O((Q_N/\log L)^{1/4})\). If instead the numerical degrees, precision or inverse regularity radius already make \(\log I=\Theta(Q_N)\), this invoice generally allows only bounded \(J\). It does not justify \(J\asymp Q_N/\log L\).

This extends the actually acquired joint source. It still does not construct, for every \(N\), an eligible bank of this size whose proper-divisor words carry an affordable energy fraction. Fixed or growing dimension alone supplies no such arithmetic concentration.
