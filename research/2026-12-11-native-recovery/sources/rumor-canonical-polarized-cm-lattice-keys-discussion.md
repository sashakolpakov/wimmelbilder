# Canonical polarized CM lattice keys from cosets modulo two

Local discussion record, 10 December 2026. This is a canonicalization operation for a supplied lattice, not for its extension to an unspecified maximal order. It supplies no small class-image bound or useful relation incidence.

## Input and equivalence

Fix an explicitly represented CM field K of degree d, with complex conjugation and a fixed rational basis. An input is a full rational lattice I in K and a totally positive element w of its real fixed field. The lattice may, in particular, be an invertible ideal of a written order. The equivalence relation is
\[
 (I,w)\sim(J,v)
 \quad\Longleftrightarrow\quad
 I=\alpha J,\quad w=\alpha\bar\alpha\,v
 \quad\text{for some }\alpha\in K^\times.
\]
The positive rational quadratic form on I is
\[
 q_w(x)=\operatorname{Tr}_{K/\mathbb Q}(x\bar x/w).
\]
Multiplication by such an \(\alpha\) is an isometry between the two weighted lattices. Using the unweighted trace form when w varies would not give this property.

There is a deterministic \(d^{O(d)}\operatorname{poly}(S)\)-bit algorithm, with S the total binary input size, producing an exact sortable key for this equivalence relation and a scalar witness for every key match. It needs no unit generators, regulator bound, maximal order or discriminant factorization.

## Complete shortest-vector list with \(2^d-1\) closest-vector calls

Use any input lattice basis to enumerate the nonzero cosets of I/2I. For each coset represented by c, solve exact closest vector in the lattice 2I toward c, with the metric \(q_w\). The difference gives a shortest vector \(v_c\) in that coset. Let
\[
 \lambda=\min_{c\ne0} q_w(v_c).
\]
This is the squared length of a shortest nonzero vector of I. Indeed, a shortest vector cannot belong to 2I, since division by two would give a smaller nonzero vector.

For each coset attaining \(\lambda\), keep \(v_c\) and \(-v_c\). This is the *complete* set of shortest vectors. If two shortest vectors u and v lie in the same coset and are not opposites or equal, then both \((u+v)/2\) and \((u-v)/2\) are nonzero members of I and
\[
 q_w((u+v)/2)+q_w((u-v)/2)=\lambda.
\]
At least one is strictly shorter than a shortest nonzero vector, a contradiction. Thus at most \(2(2^d-1)\) shortest vectors occur, and one closest-vector output per nonzero coset suffices even if that output routine has arbitrary deterministic tie breaking.

Exact closest vector is available in \(d^{O(d)}\operatorname{poly}(S)\) bit time; Kannan's Theorem4.5 states the arithmetic-operation and rational bit-size bounds. The same proof works from a positive rational Gram matrix: Gram–Schmidt, projections and squared comparisons are rational inner-product operations. No algebraic Cholesky factor or numerical comparison oracle is necessary. The coset factor \(2^d\) is absorbed in \(d^{O(d)}\).
[Primary source: Kannan, *Minkowski's Convex Body Theorem and Integer Programming*, Theorem4.5, printed page430](https://www.math.ucdavis.edu/~deloera/MISC/LA-BIBLIO/trunk/Kannan/Kannan1.pdf#page=16).

The output vectors have polynomial bit height. An input basis vector bounds the minimum from above, and a rational lower bound for the least eigenvalue of the positive Gram matrix bounds the coordinates of every shortest vector. Both bounds have polynomial bit length.

## Key and witness

For every shortest vector \(\mu\), compute the pair
\[
 \left(\operatorname{HNF}(I/\mu),\,\mu\bar\mu/w\right),
\]
using canonical rational Hermite normal form and the fixed field coordinates for the second entry. Choose the lexicographically least pair under a fixed exact encoding. Retain one attaining \(\mu\) as a witness. Field inversion, HNF and the comparison of these finitely many rational data have polynomial bit cost per vector.

If \((I,w)=(\alpha J,\alpha\bar\alpha\,v)\), multiplication by \(\alpha\) bijects their complete shortest-vector sets. Corresponding vectors \(\mu=\alpha\nu\) have identical pairs:
\[
 I/\mu=J/\nu,\qquad
 \mu\bar\mu/w=\nu\bar\nu/v.
\]
The key is therefore invariant.

Conversely, equality of two chosen pairs gives
\[
 I/\mu=J/\nu,\qquad
 \mu\bar\mu/w=\nu\bar\nu/v.
\]
The scalar \(\alpha=\mu/\nu\) satisfies both required equalities. Thus the key has neither false matches nor omitted equivalent inputs. It retains the field action and its orientation through the normalized lattice; an unoriented Euclidean-lattice isometry or a common norm spectrum alone would not suffice.

The pair also specifies a canonical polarized representative:
\[
 \left(I/\mu,\;w/(\mu\bar\mu)\right).
\]
Different attaining witnesses change neither entry. This is an actual representative of the supplied polarized lattice class.

## Scope at the native degree

At \(d=O((\log N/\log\log N)^{1/4})\), the degree cost is within \(\exp(O(Q))\), with \(Q=(\log N)^{1/4}(\log\log N)^{3/4}\), whenever the input heights are polynomial in \(\log N\). Large unit regulators do not enter this operation.

The positive form is essential. For the native mixed-signature involution, a relative norm-one scalar can have real conjugates with reciprocal unequal absolute values. It need not act isometrically on a positive trace form, and the proof does not transfer to that setting.

Nor does the algorithm construct the lattice \(IO_K\) when only an equation order and I are supplied. A maximal-principality equality predicate or membership tests for \(IO_K\) do not provide the basis required by these closest-vector calls. In the quadratic case with an explicitly known maximal order, this specializes to an ordinary class-key operation; it does not reduce the number of possible classes. No all-input factoring cost follows from this key alone.

## Ordinary keys for a written quartic order containing \(\mathbb Z[\sqrt2]\)

Let \(K=\mathbb Q(\sqrt2,\sqrt{-sN})\) be a quartic CM field and put \(F=\mathbb Q(\sqrt2)\). Fix a conjugation-stable order \(O\) containing \(O_F=\mathbb Z[\sqrt2]\). For every written invertible fractional \(O\)-ideal \(I\), compute the relative determinant ideal
\[
 \mathfrak n_I=\det_F(I)/\det_F(O).
\]
The determinants denote fractional \(O_F\)-ideals in the one-dimensional exterior-power space. They can be computed from the written lattices by relative minors and ideal arithmetic in \(O_F\). This real quadratic ring is norm Euclidean. Choose any generator \(w_I\) of \(\mathfrak n_I\), and make it totally positive using \(-1\) and \(\epsilon=1+\sqrt2\), whose signs generate all four sign patterns.

Local principality of \(I\), after localizing at a prime of \(O_F\), shows
\[
 I\bar I=w_I O.
\]
Indeed, a local generator \(a\) has determinant ratio \(a\bar a\); a local generator of the same relative determinant ideal differs from this by an \(O_F\)-unit. The semilocal localized order makes its invertible ideal principal, so this argument covers every base prime.

The polarized key of \((I,w_I)\) is an **ordinary** \(\operatorname{Pic}(O)\) key, independent of the choice of the positive generator. To check this, suppose \(J=\alpha I\). Then
\[
 w_J/(\alpha\bar\alpha\,w_I)\in O_F^{\times,+}
    =\{\epsilon^{2k}:k\in\mathbb Z\}.
\]
Multiplication by \(\alpha\epsilon^k\) carries \((I,w_I)\) to \((J,w_J)\), because \(\epsilon\in O^\times\). Conversely a polarized key match is already an ordinary ideal equivalence. There is no unit-index menu to enumerate and no canonical choice of \(w_I\) to acquire. All additional work has polynomial bit cost in this fixed field degree.

The assumption \(O_F\subseteq O\) is substantive: replacing an arbitrary order by \(O\,O_F\) changes its class problem. This corollary gives ordinary keys in the fixed supplied order, not in an unspecified maximal order, and makes no assertion about the size of that class group.
