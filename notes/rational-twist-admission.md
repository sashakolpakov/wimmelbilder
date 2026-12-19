# Testing a supplied product up to a rational squareclass

Let \(K=\mathbb Q(\alpha)\) be a supplied number field of degree \(d\),
and let \(A\in K^\times\) have written rational coordinates. There is an
unconditional polynomial-bit algorithm to decide
\[
 A\in\mathbb Q^\times K^{\times2}
\]
and, on success, return \(c\in\mathbb Q^\times\), \(y\in K\) with
\(y^2=cA\). This tests one supplied product. It supplies no lower bound
on the frequency of that condition in a generated family.

**Which subfields are needed?** First factor \(X^2-A\) over \(K\).
If it has a root, return that root and \(c=1\). Otherwise form the field
\(L=K(w)\), \(w^2=A\), of degree \(2d\) over \(\mathbb Q\). Then
\[
 A\in\mathbb Q^\times K^{\times2}
 \quad\Longleftrightarrow\quad
 \exists F\subset L:\ [F:\mathbb Q]=2,\ F\not\subset K.
\]
Indeed, if \(A=q u^2\) with \(q\in\mathbb Q^\times\), then
\(w/u\) generates such a quadratic field. It cannot lie in \(K\)
on the nonsquare branch. Conversely, choose a nonzero trace-zero
\(z\in F\) and put \(c=z^2\in\mathbb Q^\times\). The nontrivial
\(K\)-automorphism \(\sigma\) of \(L\) preserves the quadratic
\(\mathbb Q\)-field \(F\). Since \(F\not\subset K\), it acts
nontrivially there, so \(\sigma z=-z\). The anti-invariant space is
\(Kw\). Write \(z=bw\), obtaining \(c=b^2A\), and return
\(y=bA\). Thus \(y^2=cA\).

**Can all the relevant quadratic fields be found at the stated cost?**
Theorem 9 of van Hoeij–Klüners–Novocin computes all quadratic subfields
in polynomial time when field-polynomial factorization and rational
linear algebra are polynomial. Both hypotheses hold for number fields.
The method first computes a polynomial-size generating set for the
subfield lattice; it does not enumerate the entire lattice.
[Generating Subfields, §2.3, Theorem 9](https://www.math.fsu.edu/~hoeij/papers/issac11/ext/subfields.pdf#page=6)

Here is an explicit input conversion. Use the basis
\(1,\alpha,\ldots,\alpha^{d-1},w,\alpha w,\ldots,\alpha^{d-1}w\)
of \(L\). Among the integers \(0\le j\le\binom{2d}{2}\), some
\(\tau=\alpha+jw\) is primitive: each pair of distinct embeddings
can agree on \(\alpha+jw\) for at most one value of \(j\). Test
primitivity by the rank of \(1,\tau,\ldots,\tau^{2d-1}\) in this
basis. Its characteristic polynomial and change-of-basis matrices have
polynomial written size and are computed by rational linear algebra.
This supplies a simple defining polynomial for the cited algorithm.

Test \(F\subset K\) by rational subspace inclusion in the retained
\(L\)-basis. A nonrational generator \(\beta\) of a returned
quadratic field gives \(z=\beta-\operatorname{Tr}_{F/\mathbb Q}(\beta)/2\).
Recover \(b\) from the \(w\)-coordinates of \(z\). Every step has
polynomial bit cost in the original written field and element. The
algorithm requires neither an integer factorization nor a maximal order,
normal closure, or zero-free-region theorem.

**What changes for simultaneous original anchors?** In that source put
\(A=\prod_{i\in S}(a_i-\alpha)\), where \(S\) is a fixed nonempty
even subset. The product has polynomial written size. The algorithm
above either rejects or acquires the rational-twist certificate. The
normalization and specialization argument in the source gives public
\(z_j\) satisfying
\[
 z_j^2=cR_j^{-1}\prod_{i\in S\setminus\{j\}}(a_i-a_j)\pmod N.
\]
After making \(c\) an \(N\)-unit, or obtaining a proper factor while
doing so, the private comparison value obeys
\[
 \left(\frac{\prod_{j\in S}h_jz_j}
 {c^{|S|/2}\prod_{i<j,\ i,j\in S}(a_j-a_i)}\right)^2
 =(-1)^{\binom{|S|}{2}}\pmod N.
\]
The construction and admission test use only the public squares and
independent public coins. The conditional full private-root fibers
therefore survive. For \(S=\{1,2,3,4\}\) the sign is positive, so
each admitted trial gives a proper gcd with probability \(1/2\).
[Source, denominator normalization, and root law](simultaneous-original-anchors.md)

For the four-anchor field source \(d=18\). Let \(\eta_N\) be the
actual raw probability that its fourfold product lies in
\(\mathbb Q^\times K^{\times2}\), with earlier factor exits counted
as misses. Fresh complete trials, including fresh node-generation coins,
give
\[
 \mathbb E T_N\le\frac{\operatorname{poly}(n)}{\eta_N}
 \qquad(\eta_N>0).
\]
This fixed-product admission test is unconditional. The required source
rate would be \(\eta_N\ge\exp(- (\log n)^{O(1)})\) for every
sufficiently large fixed semiprime. The canonical four-anchor coefficient
law instead satisfies \(\eta_N\le\operatorname{poly}(n)/\sqrt N\)
for \(O(n)\)-bit nodes, even after allowing every nonempty subset and
every rational twist. Its desired lower bound is therefore ruled out.
[Canonical coefficient density theorem](canonical-four-anchor-twist-density.md)
Deliberately selected coefficients or a different source need their own
acquisition rate. If several subsets are tested, their
number must be charged: enumerating all subsets is quasipolynomial when
\(t=(\log n)^{O(1)}\), but not polynomial for general growing \(t\).

For this degree-18 source, further source questions have exact reductions.
The [elliptic norm certificate](elliptic-global-admission.md) describes
admission by a polynomial identity with a linear square multiplier.
Within \(\deg G\le4\), [bounded multiplier enumeration](bounded-multiplier-exceptional-values.md)
finds every eligible positivity coefficient from at most 480 rational
candidates. The [two-twist modification](degree-eighteen-rational-twists.md)
restricts the scalar to the classes \(1,-3\). For a fresh uniform
coefficient window of length \(T\), the
[uniform-coefficient estimate](positivity-family-twist-density.md) instead
bounds admission above by \(\operatorname{poly}(n)/\sqrt T\).
For the canonical high coefficients and independent tags, even allowing
an arbitrary adaptive integer \(C\), witnesses with \(\deg G\le6\)
occur with probability \(O(1/N)\).
[Degree-six obstruction](degree-six-anchor-obstruction.md)
The finite 480-candidate search is
proved only through degree four. Each assertion uses its stated
coefficient law; none supplies a lower bound for an arbitrary targeted
source.

The constant-multiplier case now has an \(O(1/N)\) bound through the
full degree-eight representation, together with a finite exceptional-
coefficient compiler under its stated critical-value condition.
[Constant multiplier audit](constant-multiplier-exceptional-pencil.md)
Fixed finite trace sets also impose an \(O(1/N)\) admission bound,
including the scaled-derivative rank-zero proposal.
[Finite traces and coefficient-height bounds](finite-trace-source-mass.md)
These close source branches; they are not reductions in the factoring
exponent.
