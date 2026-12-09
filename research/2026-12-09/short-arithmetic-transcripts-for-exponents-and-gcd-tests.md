# Short arithmetic transcripts for exponents and direct gcd tests

Consider balanced inputs \(N=pq\) from distinct primes in \([R,2R)\), \(R=2^n\). Two public inputs to an arithmetic program will be used separately. The first consists of \(N\) and \(Z=\lceil2\sqrt N\rceil\). The second consists of the \(k\) equal-width binary limbs of \(N\) with radix \(M=2^{\lceil2(n+1)/k\rceil}\). Write \(L=\log R\) and \(s=\sqrt{L\log L/2}\), and take \(k\le(1+o(1))L/s\) for the limb interface. Two questions are whether a computed integer supplies a local order multiple and whether taking its gcd with \(N\) directly returns a factor. The direct gcd estimate depends on the operand range and the number of limbs.

## Programs selected by a bounded transcript

For each dyadic band, fix at most \(2^b\) possible records. A record specifies at most \(m\) scalar outputs of rational arithmetic circuits with binary addition, subtraction, multiplication and division, depth at most \(D\), and rational constants whose integer numerators and denominators each have bit length at most \(T\). The circuit and its constants are fixed by the record and the band. Record selection may use the entire input and arbitrary branch predicates. A numerical input to the arithmetic must be one of the indicated public readings or a constant specified by the record. Every intermediate gcd argument to be covered counts among the \(m\) outputs. A realized output is used where all its divisions are defined and its value is an integer.

At any gate represent its value by an unreduced ratio of integer polynomials. Keep the maximum degree of each of the numerator and denominator. This maximum at most doubles per layer. If \(h\) bounds the base-two log of the larger of one and each coefficient \(\ell_1\) norm, the next layer has bound \(2h+1\), by multiplying norms and adding the two products for a sum. Thus each numerator and denominator has degree at most \(2^D\) and log norm at most \(2^D(T+1)\). A division by a formally zero function has no defined evaluation on that expression. A formally zero output can be discarded in a nonzero exponent test and gives gcd \(N\) at every defined evaluation. Include both polynomials for each remaining expression in a finite catalog. Write \(d\) for its total degree and \(A_0\) for the sum of the logs of the larger of one and each coefficient norm. Then

\[
 d\le 2^{b+1}m\,2^D,\qquad
 A_0\le 2^{b+1}m\,2^D(T+1).
\]

These are bounds for a population proof. They require no expansion of the monomials by the tested algorithm.

An integer division \(\lfloor V/U\rfloor\) with nonzero integer \(U\) can also occur on the paths being counted if the record specifies the exact remainder \(r=V-U\lfloor V/U\rfloor\). Replace the gate with \((V-r)/U\). The divisor may depend on earlier computed values. Charge the joint record inventory, the description or arithmetic of every remainder, and the depth after this substitution. For instance, a remainder known only to satisfy \(|r|\le J\) on a successful path costs at most \(\lceil\log_2(2J+1)\rceil\) record bits. This restriction may be imposed only on paths whose success is being counted.

## Coverage of local divisibility tests

At a defined evaluation a nonzero integer quotient divides the evaluated integer numerator. Both population estimates for polynomial catalogs therefore apply to the prime support of every such output. Set \(Y=e^s\). If \(\log(2+A_0+d)=o(s)\), the fraction of pairs on which the catalog supplies all primes above \(Y\) in some \(p-1,p+1,q-1,q+1\) is at most \(e^{-(1-o(1))s}\). Counting numerical zeros of catalog entries as exceptions gives the same bound. Extra factors with prime support at most \(Y\) are allowed. [Limb polynomial count](polynomial-exponents-in-the-digits-of-a-product.md) · [Rounded-square-root polynomial count](polynomial-exponents-in-a-product-and-its-rounded-square-root.md)

On every remaining pair, for each \(r=p,q\) there is a prime \(\ell_r>Y\) dividing \(r-1\) that misses the support of every nonzero exponent in the catalog. If a uniform unit \(g\bmod N\) satisfies \(g^E=1\bmod r\) for any nonzero supported integer \(E\), its image in the cyclic quotient of order \(\ell_r\) must be trivial. The probability of either local event is at most \(2/Y\). This single necessary event covers all records, even if bits of \(g\) select the record. For a fixed number \(J\) of potential draws with uniform marginals the union bound costs \(2J/Y\). Independent catalogs with the same budgets can be conditioned upon when the base law remains uniform. [Local hits for a tested unit](semiprime-recovery-2026-12-01/local-order-hits-from-rounded-fermat-exponents.md#fresh-base-probabilities-and-their-amplification)

In particular any record whose integer output is a proper factor on a balanced semiprime also supplies the exponent \(E=\text{output}-1\) with \(r-1\mid E\). One extra subtraction suffices. Thus the coverage bound applies to directly listed factor candidates under the same resource bounds.

## Direct gcds for the rounded-square-root interface

Now test \(\gcd(N,E)\) directly for each defined integer output. For each formally nonzero polynomial \(P(X,Z)\) in the numerator and denominator catalog, write

\[
 P(X,Z)=X^a\big(P_a(Z)+XW(X,Z)\big)
\]

using its first nonzero coefficient polynomial in \(X\). If \(P_a(Z(N))\ne0\bmod p\), then \(v_p(P(N,Z(N)))=a\), since \(v_p(N)=1\). The same exponent \(a\) works at \(q\) outside the corresponding exceptional event.

Across the entire catalog at most \(O(A_0/L)\) band primes divide the content of one of the \(P_a\). This uses the coefficient norms, since a first coefficient can have larger content than the whole polynomial. On any remaining fixed \(p\)-row the polynomial \(P_a\) has at most \(\deg P\) roots modulo \(p\). The values \(Z(pq)\) occupy an integer interval of length \(O(R)\), so each root has \(O(1)\) representative values there. Each integer \(Z\) has at most two integer \(q\)'s as preimages because the derivative of the unrounded \(2\sqrt{px}\) is at least \(1/\sqrt2\). Summing over the catalog gives \(O(d)\) exceptional \(q\)'s per remaining row.

Consequently the fraction of pairs where any listed integer yields a proper gcd with \(N\) is at most

\[
 O\big((A_0+d L)/R\big).
\]

Indeed there are \(\asymp R/L\) primes in each operand band. Outside the exceptions in both orientations, every nonzero numerator and denominator has matching valuations at \(p\) and \(q\). The rational quotient inherits equality of the two valuations, including when its denominator has a factor of \(N\). An integer with equal valuations has gcd \(1\) or \(N\). Taking \(\gcd\) or \(\operatorname{lcm}\) of already computed nonzero integers as a final step also preserves this equality, by taking a minimum or maximum of their valuations.

## Direct gcds for the limb interface

Write the limbs \(v=(v_0,v')\) and \(S(v')=\sum_{j=1}^{k-1}M^j v_j\). Make the invertible change of variables \(v_0=X-S(v')\), so \(X=N\) on the actual tuple. For each catalog polynomial \(P\) take the first nonzero coefficient \(P_a(v')\) in

\[
 P(X-S(v'),v')=X^a\big(P_a(v')+XW(X,v')\big).
\]

Its degree is at most \(\deg P\). Its log coefficient norm is at most the log norm of \(P\) plus \(\deg P\,\log_2(1+\|S\|_1)\), with the same bound after taking the maximum with one. Summed over the catalog this gives \(A=A_0+O(d(L+k))\). Exclude the \(O(A/L)\) primes in the band dividing the content of any \(P_a\). For \(k=1\), every first coefficient is a constant and these are all the exceptional rows.

For \(k\ge2\), the [radix lattice and average basis bound](polynomial-exponents-in-the-digits-of-a-product.md#radix-lattices-on-a-prime-row) apply. In this use the modulus is \(p\) itself. Although the basis matrix \(V\) of the radix lattice has determinant \(\pm p\), the projection of \(V\mathbb Z^k\) onto the last \(k-1\) coordinates is **surjective over the integers**. For any \(v'\) the choice \(v_0=-S(v')\) gives an integer lift. The projected map thus has a right inverse modulo \(p\). Substitution of the projected affine tile map in \(P_a\) preserves formal nonvanishing modulo every nonexcluded \(p\), including when the tile offset is zero modulo \(p\).

Use the whole-tile proof with side \(\min(p,\lfloor M/(k^2 b_p)\rfloor)\), where \(b_p\) bounds the sup norms of the chosen lattice basis. Each nonconstant \(P_a\) restricts the row to at most \(O(2^k \deg(P)\,R)(1/p+k^2 b_p/M)\) possible integer \(q\)'s. A nonzero constant has no exceptional \(q\)'s. The zero-side case uses the trivial \(R\) row bound. Summing over all catalog polynomials and primes with \(\sum_p b_p\le k C^k R^{1+1/k}\), then allowing both orientations, gives the exceptional fraction

\[
 O(A/R)+e^{O(k)}(k+1)^3(L+1)^2 d\big(R^{-1}+R^{-1/k}\big).
\]

On all remaining tuples both valuations again equal the same formal order \(a\) at each numerator or denominator. This proves the direct gcd claim on limbs. [Whole-tile volume and averaging proof](polynomial-exponents-in-the-digits-of-a-product.md#counting-zeros-on-whole-tiles)

For example, with \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\), suppose \(b+D+\log(2+m)+\log(2+T)=O(Q_N)\). The rounded-interface direct-gcd bound is \(\exp(O(Q_N))/R\). On \(k=O(Q_N)\) limbs the second bound is at most \(\exp(O(Q_N)-L/k)\). The order-hit bound is controlled by the larger smooth-order population. A general Euclidean algorithm on arbitrary intermediate values, or use of a new input-dependent numerical constant outside the record catalog, requires a separate analysis of its possible outputs.
