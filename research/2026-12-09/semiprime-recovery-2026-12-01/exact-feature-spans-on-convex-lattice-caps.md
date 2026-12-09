# Exact feature spans on convex planar lattice caps

This extends [the Cartesian polynomial-exponential rank theorem](exact-rank-of-polynomial-exponential-banks.md) to convex lattice caps by using the **already acquired integer support triangle and Gauss reduction** from [fine quasiconvex polynomial-energy moments](../fine-moments-of-quasiconvex-polynomial-energies.md). The extension supplies a polynomial-size set of admitted words spanning every actual feature row, and a randomized exact minimum-energy search outside a previously acquired row span. It makes no conditioning or fine-Gram claim.

## Input and paid cap operations

Work in the supplied injective affine integer parametrization of a lattice of rank at most two. Pull every polynomial back to these integer coordinates. A known bounding box has polynomial coordinate bit length. The feature bank is
\[
 f_i(z)=P_i(z)e^{-q_i(z)/2},\quad i=1,\ldots,k,                 \tag{1}
\]
where \(q_i\) are real rational polynomials of numerical degree at most \(D\), and \(P_i\) are rational or Gaussian-rational polynomials of numerical degree at most \(d\). Let \(K\) be the line-zero threshold from the linked theorem:
\[
 s=k\ \text{(real numerators)},\quad s=2k\ \text{(complex numerators)},\qquad
 R=\frac{s(s+1)d}{2}+\frac{(D-1)_+s(s+1)(s-1)}6,
 \qquad K=s(R+1).                                           \tag{2}
\]
A linear combination not identically zero on a real line has fewer than \(K\) zeros there. Degrees are unchanged by affine substitution. Empty banks return rank zero.

The cap \(C\) is bounded and convex, and its physical support is exactly \(C\cap\mathbb Z^r\). Assume exact integer linear optimization, including emptiness and a maximizing word, is paid for \(C\) and for its intersection with a supplied rational line. All returned coordinates have the stated bit bound. These are actual source operations for
\[
 C=P\cap\{g\le t\},                                        \tag{3}
\]
where \(P\) is a supplied bounded rational convex polygon, \(g\) is a rational polynomial quasiconvex on \(P\), and \(t\) is rational: the linked energy source explicitly invokes fixed-dimensional convex semialgebraic integer optimization for these caps and sections. Its numerical degree, coefficient heights, and quasiconvexity certificate/decision cost are charged. See also [Khachiyan–Porkolab, Theorem 1.2](https://www.math.ucdavis.edu/~deloera/MISC/LA-BIBLIO/trunk/Khachiyan/00230207.pdf#page=2). An arbitrary nonlinear guard does not become paid merely by being called a cap.

The deterministic geometric construction below returns at most \(O(K^2)\) actual cap words \(T_C\) whose evaluation rows span every row on \(C\cap\mathbb Z^r\). The common-exponent finite-field procedure then returns always-sound independent words, with the full rank and span obtained with probability at least \(1-\delta\). Total expected bit work is polynomial in the written data, numerical \(k,d,D\), \(\log(1/\delta)\), and the actual support-operation invoice.

## The same support triangle, with the exponential zero threshold

An empty cap needs no words. In rank zero inspect its sole possible word. For collinear integer support, acquire its two endpoints and parameterize their segment by a primitive integer direction. Convexity makes every intervening lattice site admissible. Take its first \(\min(K,n)\) sites, where \(n\) is its binary-encoded site count. The line-zero theorem says these rows span the entire segment. No numerical segment length is enumerated.

For planar support, choose integer sites \(a_0,a_1\) at the horizontal minimum and maximum. Zero horizontal width gives a vertical line. Otherwise choose \(a_2\) maximizing the absolute determinant \(|\det(a_1-a_0,z-a_0)|\), by two integer linear optimizations. A zero maximum gives the collinear case. In the remaining case write
\[
 B=[a_1-a_0,\ a_2-a_0],\qquad v=B^{-1}(z-a_0),
 \qquad H=\operatorname{conv}\{B^{-1}(z-a_0):z\in C\cap\mathbb Z^2\}.
\]
The acquired triangle gives \(0,e_1,e_2\in H\). Determinant extremality gives \(|v_2|\le1\). Horizontal extremality gives \(0\le v_1+\gamma v_2\le1\), where \(\gamma=(a_{2x}-a_{0x})/(a_{1x}-a_{0x})\in[0,1]\). Thus
\[
 \operatorname{conv}\{0,e_1,e_2\}\subset H\subset[-2,2]^2,
 \qquad B(o,1/6)\subset H,\quad o=(1/3,1/3).                 \tag{4}
\]
Every integer site whose triangle coordinate lies in \(H\) belongs to the original cap, because the cap is convex. Constructing the complete hull or listing its vertices is unnecessary.

Gauss-reduce \(B^\top\mathbb Z^2\), keeping a unimodular integer matrix \(U\) such that the rows of \(J=UB\) are a reduced basis. Let \(s_0\) be the shorter row's Euclidean length. The reduced angle has sine at least \(\sqrt3/2\); the determinant and Frobenius-norm bounds therefore give
\[
 \|J^{-1}\|_2\le 2/s_0.                                    \tag{5}
\]
The integer grid coordinates are \(Jv=U(z-a_0)\).

If \(s_0\le64K\), the first grid coordinate ranges over at most \(6\lceil s_0\rceil+1=O(K)\) integer values, using \(\|v\|_2\le\sqrt8\). Enumerate those values, test each corresponding rational line, and acquire its integer endpoints. Take the first \(\min(K,n)\) sites on each nonempty section. Each section is a complete segment; its first \(K\) sites test all restricted combinations, even if some phases or features become dependent on that particular line. Their union therefore spans every cap row and has \(O(K^2)\) sites.

If \(s_0>64K\), round \(Jo\) to a nearest integer vector and add every offset in \(\{0,\ldots,K-1\}^2\). By (5), the resulting triangle coordinates lie within \(4K/s_0<1/16\) of \(o\). They belong to \(H\) by (4), hence are actual cap words. In the unimodular coordinates they form a complete \(K\)-by-\(K\) Cartesian grid. The two successive line-zero arguments show that a combination vanishing on this grid is identically zero on the whole real parameter plane. In particular it vanishes at every cap word. This proves the spanning property on the thick branch.

All thresholds are compared exactly by squaring rational/integer quantities. Gauss reduction, primitive line directions, coordinate substitution, and the grid coordinates have polynomial bit cost. There are \(O(K)\) support/section calls and \(O(K^2)\) retained words. These are the same geometric operations already proved in the energy source; the only change is replacing its ordinary-polynomial zero count by (2).

## Exact rank and sound augmentation

On the retained words, the linked rank procedure clears all rational exponent coefficients to powers of \(\xi=e^{-1/H_0}\) for an integer \(H_0\), clears coefficient denominators, and shifts columns to nonnegative exponents. Hermite's transcendence of \(e\) identifies actual rank with formal monomial-matrix rank. A sufficiently large random prime and a random nonzero finite-field argument then give the full rank with the stated probability, using binary exponentiation. Gaussian-rational coefficients use a field extension of degree at most two. The large numerical exponent range is never expanded.

Suppose \(A\) is a stored set of \(r_0\) genuinely independent feature rows, possibly acquired on previous caps. To test whether the current cap contains a row outside their actual span, concatenate \(A\) with the new spanning set \(T_C\). Use fresh field randomness and the degree/coefficient bounds for this combined matrix. If the stored rows lose rank modulo the current evaluation, retry rather than infer a new independent row from that loss. A fixed nonzero \(r_0\)-minor survives with probability bounded away from zero, so this retry has expected polynomial cost.

When the stored rows have modular rank \(r_0\), any augmentation to rank \(r_0+1\) yields a genuinely outside word: its nonzero modular minor is a nonzero actual minor. If no augmentation occurs, the answer “the cap has no outside row” can be wrong only through the finite-field test. For a desired conditional error \(\varepsilon\), choose the single-evaluation root bound at most \(\varepsilon/4\). Conditioning on survival of the stored minor then leaves error at most \((\varepsilon/4)/(1-\varepsilon/4)<\varepsilon\). Thus returned outside words are always sound, while a negative answer has one-sided error at most \(\varepsilon\). No exact dependence certificate is asserted.

## Minimum energy outside the stored span

Let \(g\) in (3) be the requested rational quasiconvex energy on the base polygon. First run the outside-span test on the full base domain. If it finds a word, keep that certified outside word as an upper witness. Clear a common denominator \(D_g\) of the pulled-back coefficients of \(g\). At integer words, \(D_g g\) is an integer; coefficient and coordinate bounds give a binary interval containing all its values. Binary search this integer interval, testing each convex cap \(\{D_g g\le j\}\) for an outside word. Positive answers supply certified witnesses and upper bounds; negative answers update the lower bound.

If every rank test is correct, the final rational threshold is exactly
\[
 \min\{g(z):z\in P\cap\mathbb Z^r,\ (f_1(z),\ldots,f_k(z))
                   \notin\operatorname{span}A\}.                 \tag{6}
\]
Every returned word is outside the span even on a failure event; only minimality or a negative existence conclusion can fail. The number of binary-search calls has a known polynomial bound. Give each fresh test error at most \(\delta/Q\), where \(Q\) bounds all tests in the complete procedure, including any subsequent at-most-\(k\) pivot searches. Conditional union bounds apply to this adaptive search. With probability at least \(1-\delta\), all existence decisions and exact minima are correct. The expected retry work and the additional precision \(\log(Q/\delta)\) remain polynomial.

This removes an exact outside-span and minimum-energy pivot oracle for the stated rational polynomial-exponential banks on **paid convex lattice caps**. It does not turn their signed products into polynomial marks, control cancellation in a coherent packet, or provide a conditioned Gram merely from the pivots. Ordinary polynomial support masks can be included as common numerator factors: zero feature rows automatically belong to every stored span. Arbitrary discontinuous masks, unspecified support oracles, and unknown profile parameters remain separately charged. No all-input factor-visibility statement is inferred.
