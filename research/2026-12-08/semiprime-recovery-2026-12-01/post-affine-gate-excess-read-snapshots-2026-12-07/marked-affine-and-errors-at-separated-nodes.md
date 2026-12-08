# Marked affine AND errors at arbitrary evaluation nodes

Suppose the valid affine chart, including the output constraints, has \(n\) free binary coordinates \(w\). Each of the remaining \(g\) gate errors has the written form
\[
 f_i(w)=C_i(w)\mathbin{\mathrm{XOR}}\big(A_i(w)\mathbin{\mathrm{AND}}B_i(w)\big),
\]
where \(A_i,B_i,C_i\) are affine forms over \(\mathbf F_2\), read as ordinary zero-one values. Dense affine forms, constants, dependencies and repeated operands are allowed. Define the integer error count \(E(w)=\sum_i f_i(w)\) and the marked polynomial \(P(X)=\sum_w X^{E(w)}\). The constant coefficient \(P(0)\) counts assignments satisfying every gate.

For integer precision \(\nu\ge1\), put \(k=2g-n+\nu-1\). If \(k<0\), the entire polynomial vanishes modulo \(2^\nu\). Otherwise one can compute it in the form
\[
 P(X)\equiv\sum_{0\le u\le\min(g,\lfloor k/2\rfloor)} c_u(X-1)^{g-u}\pmod {2^\nu}
\]
in \((1+g)^{O(1+\nu+\max(0,2g-n))}\operatorname{poly}(n,g,\nu,\text{written size})\) bit work. This representation can be evaluated at any supplied node in any explicitly represented algebra over \(\mathbb Z/2^\nu\mathbb Z\), charging the arithmetic in that algebra. It includes nodes with different residues in an extension of \(\mathbf F_2\), as well as \(X=0\) itself.

## Computing the coefficients

For each wire assignment, expand \(X^{E(w)}\) as the product of the local factors
\[
 1+(X-1)(C_i+A_iB_i-2C_iA_iB_i).
\]
This equality holds over the integers because the arguments of the XOR are bits. Choose \((X-1)A_iB_i\) as the default term. Let \(u\) gates instead use the constant one, \(l\) use \((X-1)C_i\), and \(c\) use the cubic term. The scalar coefficient is \((X-1)^{g-u}(-2)^c\). The remaining product of bit values is one precisely when every selected affine form equals one. Their system has
\[
 t=2g-2u-l+c
\]
equations counted with multiplicity. Gaussian elimination gives either inconsistency or the integer count \(2^{n-r}\), where \(r\le\min(t,n)\) is the rank of the linear parts. This computation uses the affine forms directly and requires no monomial expansion of a dense substituted operand.

An individual consistent term vanishes modulo \(2^\nu\) unless \(c+n-r\le\nu-1\). As \(r\le n\) and \(r\le t\), this requires **both** \(c\le\nu-1\) and \(2u+l\le k\). Enumerate just the disjoint labeled exception sets satisfying these two integer bounds. Each call to elimination contributes a signed power of two to \(c_u\). The number of nondefault gates in any retained choice is at most \(k+\nu-1\), giving the stated work bound. This is an identity of polynomials in \(X\) modulo \(2^\nu\). No assumption on the valuation of \(X-1\) is used.

At \(n=2g\) and \(\nu=1\) only the default survives. Its coefficient is the determinant over \(\mathbf F_2\) of the square matrix formed by the linear parts of all \(A_i,B_i\). For a selected form \(a\cdot w+\alpha\), the equation has right side \(1+\alpha\). A full-rank system has a unique solution for these right sides. A consistent lower-rank system has even cardinality. Thus \(P(X)\bmod2\) is this determinant times \((X-1)^g\), irrespective of the \(C_i\).

## Getting a witness from one-bit marginals

Suppose the chart has specified affine output forms for an address. For each address \(a\), its *fiber* is the set of accepting assignments reporting \(a\). If exactly one address has an odd fiber, its \(j\)-th bit is \(P(0)\bmod2\) after pinning that output bit to one. Each pin is imposed on the original chart independently, so it removes at most one free dimension. An inconsistent pin gives zero. One solve per address bit recovers the address, with an explicit final verification of the application predicate.

In the least-prime band of an odd composite \(N\), there are at most \(L=\operatorname{bitlen}(N)\) proper divisors, since all divisors there are prime. Suppose a constructible presentation gives each true divisor an odd fiber and every other address an even fiber. Some set of at most \(\lfloor\log_2 L\rfloor\) literal address pins isolates an odd-fiber address. Indeed choose a differing bit whenever more than one such address remains, and keep its smaller nonempty branch. Enumerating all such patterns costs \(\exp(O((\log L)^2))\). For each pattern, the independent one-bit marginals require at most one additional pin; they do not successively remove one dimension for every recovered bit. Verify each proposed divisor by division. [Least-prime band](semiprime-recovery-2026-12-01/small-residue-moments-for-exact-factor-rectangles.md)

For example, with polynomial written size and affine address readouts, a proved bound \(\max(0,2g-n)\log(2+g)=O((\log N)^{1/4}(\log\log N)^{3/4})\) on such a nonempty band chart suffices. The extra sparse pins cost at most \(O((\log L)^2)\) in the logarithm of the work. One can scan the polynomially many bands and cap the work, including unsuccessful charts and patterns, at a supplied bound. The qualifying chart must be supplied or constructed within the stated quarter-exponent bit-work budget. That budget includes all attempted constructions, failed bands, and calls for pinned marginals. The construction must preserve the stated fiber parities and physical outputs, and the parameter bound must hold after the required initial pins. The displayed finite algorithm establishes neither structural property for the general arithmetic input. [An actual output-constrained divisor chart](semiprime-recovery-2026-12-01/random-affine-isolation-of-the-divisor-core.md)

Adding \(s\) unconstrained auxiliary bits multiplies the polynomial by \(2^s\). Recovering its old precision after this padding requires at least \(\nu+s\) binary digits of the padded count. The quantity \(2g-n+\nu-1\) is unchanged by these simultaneous replacements, and the surviving contributions acquire the same common factor. This prevents a spurious small-parameter claim based only on a padded variable count.
