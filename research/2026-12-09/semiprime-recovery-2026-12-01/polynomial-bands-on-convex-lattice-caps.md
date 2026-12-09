# Polynomial bands on a convex lattice cap

This is a constructive planar cap operation. Let E be a bounded convex set in a supplied affine lattice of rank at most two. Integer feasibility and exact integer linear support on E are paid operations, with polynomial-bit outputs; for example E may be a rational polygon intersected with a quasiconvex rational polynomial sublevel set. Let S be its lattice sites and K=conv(S). Supply m≥1 ordinary real rational polynomials P_1,...,P_m of total degree at most d, with the promise
\[
 S\subseteq\bigcup_{j=1}^{m}\{z:|P_j(z)|\le1\}.                 \tag{1}
\]
The promise concerns every cap site, not a separately filtered subset. Numerical degrees are charged. For d≥1 put
\[
 B=(2^{14}m)^{2d}.                                           \tag{2}
\]
There is a deterministic algorithm which returns either at most 1+48d²B explicit parallel lattice lines covering S, or an index j and a written rational outer parallelogram O_phys on which |P_j|≤B. In the latter branch K is two-dimensional and, for a supplied rational point o_phys,
\[
 K\subseteq O_{\rm phys}\subseteq o_{\rm phys}+20(K-o_{\rm phys}).       \tag{3}
\]
Thus both the number of lines and the uniform polynomial bound are at most (2^{20}m)^{2d}. This is not a stable-Gram theorem or a useful-parameter selection theorem.

Empty, point, and collinear sets are handled by support queries and at most one line. If d=0 and S is nonempty, (1) supplies a constant polynomial of absolute value at most one; it is found by reading the constants. A zero polynomial gives this outcome immediately. All statements below concern the remaining full-dimensional case with d≥1.

## Support geometry and a rational norm certificate

First pull the supplied lattice back to Z² by its integer affine coordinates. Acquire a at minimum first coordinate and b at maximum first coordinate. If this width is zero the sites are collinear. Otherwise acquire c maximizing |det(b−a,z−a)| by two integer linear supports. A zero maximum again gives a line. Put A=[b−a,c−a], and use normalized coordinates v=A^(−1)(z−a). The normalized lattice is Λ=A^(−1)Z², translated by the actual site a. Its basis is explicit and rational.

In these coordinates K contains the unit triangle. Determinant extremality gives |v_2|≤1 on K. First-coordinate extremality gives 0≤v_1+γv_2≤1 for some 0≤γ≤1. Consequently
\[
 K\subset[-1,2]\times[-1,1]\subset O=[-2,2]^2.
\]
Write o=(1/3,1/3). The unit triangle contains the ball of radius 1/5 about o. Every point of K is within distance 3 of o, and every point of O is within distance 4 of o. Hence O satisfies (3) in normalized coordinates. Also
\[
 I=o+[-1/12,1/12]^2=[1/4,5/12]^2\subset K.                  \tag{4}
\]
The output O_phys is the exact inverse affine image of O. This construction does not enumerate the integer hull. Real lattice-free protrusions of E do not affect it.

Compose each polynomial with this affine coordinate change. Expand it exactly in the tensor Chebyshev basis on O:
\[
 P_j(2u,2v)=\sum_{a,b}c_{jab}T_a(u)T_b(v),\qquad
 U_j=\sum_{a,b}|c_{jab}|.                                  \tag{5}
\]
All coefficients are rational. Orthogonality of the Chebyshev basis bounds each coefficient by 4 sup_O|P_j|, while |T_a|≤1 on [-1,1]. There are at most (d+1)² coefficients. Thus
\[
 \sup_O|P_j|\le U_j\le4(d+1)^2\sup_O|P_j|.                 \tag{6}
\]
In particular U_j≤B is an explicit rational certificate for the second output. Computing (5) requires only polynomial work in the written coefficients and numerical degree, not polynomial maximization on lattice points.

## An elementary sublevel estimate

We record the needed interpolation bound. If a univariate degree-at-most-d polynomial p obeys |p|≤A on a measurable subset of [-1,1] of fractional length θ>0, then for R≥1
\[
 \sup_{[-R,R]}|p|\le[2e(R+1)/\theta]^d A.                  \tag{7}
\]
To see this, choose d+1 equally spaced mass quantiles of the subset, taking limits in its closure when necessary. Consecutive quantiles are separated by at least 2θ/(d+1). The denominator of the ith Lagrange polynomial is at least [2θ/(d+1)]^d i!(d−i)!, and every numerator factor on [-R,R] is at most R+1. Sum the Lagrange bounds and use (d+1)^d/d!≤(2e)^d. The same proof works for real or complex p; here only the real case is used.

For a bivariate degree-at-most-d polynomial on [-R,R]², let M be its supremum there, and let α be the fractional area in [-1,1]² on which |P|≤εM. Rows whose small-value set has fractional length at least α/2 occupy fractional y-length at least α/2, by Fubini. Apply (7) first in x on those rows, and then in y for each fixed x∈[-R,R]. This gives
\[
 M\le[4e(R+1)/\alpha]^{2d}\varepsilon M,
 \qquad \alpha\le4e(R+1)\varepsilon^{1/(2d)}                \tag{8}
\]
when P is nonzero. No multivariate Remez oracle is used.

In coordinates w=12(v−o), I becomes [-1,1]², and the R=28 outer square contains the image of O. By (6), U_j is at most 4(d+1)² times the supremum on that larger square. Since [4(d+1)²]^(1/(2d))≤4 for d≥1, (8) implies the explicit estimate
\[
 \frac{|\{v\in I:|P_j(v)|\le tU_j\}|}{|I|}
 \le 2048\,t^{1/(2d)}.                                   \tag{9}
\]
If the right side exceeds one the inequality is simply loose. A zero P_j was already handled separately.

## Rounding thick lattices into the covered cap

Let λ be the length of a shortest nonzero vector in Λ*. Two-dimensional Gauss reduction acquires it exactly, with comparisons made by squared rational norms. A Gauss-reduced primal basis b_1,b_2 satisfies
\[
 |b_1|\le|b_2|,\quad \sin\angle(b_1,b_2)\ge\sqrt3/2,
 \quad |b_2|\le2/(\sqrt3\lambda).
\]
The last inequality also follows from the planar identity Λ*=det(Λ)^(−1) times a rotation of Λ. Rounding the two coefficients in this basis sends any real v to a lattice site z with |z−v|≤2/λ.

Suppose λ>8d²B. This is greater than 48. For v∈I the rounded site lies in the unit triangle: each coordinate changes by at most 1/24, so it is positive and their sum is at most 11/12. Thus z∈K∩Λ⊂E∩Λ. The band promise (1) supplies some j with |P_j(z)|≤1.

The ordinary Markov inequality on [-2,2] gives |∂_i P_j|≤d²U_j/2 throughout O. The segment from v to z lies in O. In particular the deliberately loose bound
\[
 |P_j(v)-P_j(z)|\le4d^2U_j/\lambda                       \tag{10}
\]
holds. If every U_j>B, each v∈I therefore belongs to at least one sublevel set
\[
 |P_j(v)|/U_j<1/B+4d²/\lambda<3/(2B).
\]
By (9) each such set occupies less than
\[
 2048(3/2)^{1/(2d)}/(2^{14}m)<1/(4m)
\]
of I. Their union cannot cover I. This contradiction proves that λ>8d²B forces some exact certificate U_j≤B. The covering promise has been used only in this implication.

If there is no such certificate, λ≤8d²B. A shortest dual vector η defines an integer-valued linear coordinate on the normalized lattice. Since K is within radius 3 of o, its width in this coordinate is at most 6λ≤48d²B. Pull η back to the original integer coordinates; its coefficients are explicit integers. Two supports give the exact minimum and maximum integer levels. Listing every intermediate level yields at most 1+48d²B parallel lattice lines covering all cap sites. Empty levels may be retained; no equality-level count is needed. Since d²≤4^d, the coarser bound (2^{20}m)^{2d} stated above is valid for every d≥1.

## Acquisition, invoice, and limits

The algorithm tests emptiness and affine rank, acquires the support triangle, computes the exact U_j, and returns any U_j≤B. If none exists, it computes the shortest dual normal; before listing, if λ>8d²B, it reports “band-cover premise false” by the proved contrapositive, without claiming an uncovered-word oracle, while otherwise it lists the integer levels (under (1), this third outcome never occurs). Under (1), the preceding proof bounds that literal inventory. All geometry, coefficient conversions, normal forms, and Gauss operations have polynomial bit cost in the written input and numerical degrees. The number of support calls before listing is constant. Listing costs its actual number of lines times polynomial bit work; there is no numerical lattice-index factor. In particular the total invoice is polynomial in input size, m, d, and B, plus the separately paid feasibility/support calls. The bit length of B is O(d log(m+1)).

Both possible outputs carry directly checkable data: a covering integer-level interval with its support endpoints, or the rational Chebyshev bound (5). The band-cover premise itself is not acquired here. If it is false, the two promised outputs are not guaranteed; the guard may instead certify this failure of the premise. Arbitrary nonlinear guards, pointwise masks, and incomplete lattice sections cannot be silently substituted for the full convex cap. Lower-dimensional sets are covered by the direct point/line branch rather than a full-dimensional norm certificate.

The exact cap-support and affine-lattice contracts are the same as in [fine moments of quasiconvex polynomial energies](../fine-moments-of-quasiconvex-polynomial-energies.md). The zero-band limit has a sharper degree-linear cover in [finite integer-phase exponential banks](fine-frames-for-integer-phase-exponential-banks.md). Here positive-width rational polynomial bands instead give a paid alternative: a controlled line inventory or an explicitly bounded polynomial on a constant-factor outer polygon. Further merging, conditioning, or useful-bank acquisition requires a separate argument.
