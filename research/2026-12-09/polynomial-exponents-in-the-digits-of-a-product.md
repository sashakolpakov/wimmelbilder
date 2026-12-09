# Order multiples from polynomials in the digits of a product

Consider distinct primes \(p,q\in[R,2R)\), where \(R=2^n\), and write \(N=pq\) in \(k\) equal-width binary limbs. A search may inspect all of \(N\) to select any entries from a fixed catalog of integer polynomials in those limbs. We count the fraction of balanced semiprimes on which their values can supply all large prime divisors of any one of \(p-1,p+1,q-1,q+1\). Taking a different polynomial in the high and low limbs allows operations such as extracting the high limb itself. The congruence \(pq\equiv \pm q\bmod\ell\) alone gives no substitution for that limb.

Use natural logarithms and put

\[
 L=\log R,\qquad s=\sqrt{L\log L/2},\qquad Y=e^s,\qquad
 M=2^{\lceil 2(n+1)/k\rceil}.
\]

Take \(1\le k\le (1+o(1))L/s\), with the upper bound understood along the chosen sequence of bands. Let \(v(N)\in\{0,\ldots,M-1\}^k\) be the unique padded radix-\(M\) representation, least significant limb first. Indeed \(4R^2\le M^k<4R^2 2^k\). Require every catalog entry to be formally nonzero. Let \(d\) be the sum of the total degrees, and \(B\) the sum of the base-two logs of the positive contents of the catalog polynomials. Content means the gcd of the integer coefficients. Suppose \(\log(2+B+d)=o(s)\).

The fraction of ordered distinct prime pairs covered by the catalog is at most

\[
 \exp(-(1-o(1))s)
 =\exp\!\left(-(\tfrac12-o(1))\sqrt{\log N\,\log\log N}\right).
\]

Coverage here includes any pair at which a catalog value vanishes. Otherwise it means that every prime divisor above \(Y\) of at least one of the four shifted primes divides a catalog value. Consequently the bound applies to products of selected nonzero values with arbitrary multiplicities, additional prime divisors at most \(Y\), and a residual index at most \(Y\) in the shifted prime. The index is the shifted prime divided by its gcd with the proposed positive multiple. The count also applies to unordered pairs, by symmetry.

## Radix lattices on a prime row

Fix \(p\), and define the full-rank lattice

\[
 \Lambda_p=\{z\in\mathbb Z^k:\ z_0+Mz_1+\cdots+M^{k-1}z_{k-1}
                              \equiv0\bmod p\}.
\]

It has determinant \(p\) since the coefficient of \(z_0\) is one. Every candidate \(v(pq)\) belongs to \(\Lambda_p\), and different integers \(q\) give different tuples. Let \(\lambda_i(p)\) be its successive minima for the sup norm. Minkowski's second theorem for the unit cube gives \(\prod_i\lambda_i(p)\le p\). Mahler's basis bound gives a lattice basis whose vectors have sup norm at most \(b_p=k\lambda_k(p)\). Using a basis ensures that its determinant is exactly \(\pm p\). [Minkowski and Mahler bounds, equations (2.3) and (2.5)](https://doi.org/10.1007/s00454-021-00310-7)

We need the average of \(b_p\), since the shape of this lattice can vary with \(p\). Write \(A=(2R)^{1/k}\). Then \(1\le\lambda_1(p)\le A\). In each dyadic range \(u\le\lambda_1(p)<2u\), with \(1\le u\le A\), some nonzero integer vector \(z\) has \(\|z\|_\infty<2u\). For large \(R\) we have \(2A<M\), uniformly in the stated range of \(k\). Its signed radix evaluation is nonzero, since reducing a zero evaluation modulo \(M\) and dividing by \(M\) successively would force every limb to vanish. The absolute evaluation is at most \(2k A M^{k-1}<R^4\) for large \(R\), using \(M^k<4R^2 2^k\) and \(k=o(L)\). It can have at most three distinct prime divisors in the band. There are at most \((4u+1)^k\) vectors to consider. Therefore

\[
 \sum_{p\in[R,2R)}\lambda_k(p)
 \le 2R\sum_{\substack{u=2^j\le A\\j\ge0}}
                  \frac{3(4u+1)^k}{u^{\,k-1}}
 \le C^k R^{1+1/k}
\]

for an absolute \(C\), where the sum on the left is over primes. The final sum uses \((4u+1)^k/u^{k-1}\le5^ku\). This estimate also covers \(k=1\).

## Counting zeros on whole tiles

Fix a prime \(\ell>Y\) dividing \(p-\epsilon\), where \(\epsilon\in\{-1,1\}\). Suppose \(F\), the formal product of the catalog entries, is nonzero modulo \(\ell\). Let \(V\) be an integer basis matrix of \(\Lambda_p\) with the bound above. Since \(\ell\ne p\), it is invertible modulo \(\ell\). For a positive integer

\[
 m=\min\big(\lceil Y\rceil,\lfloor M/(k^2 b_p)\rfloor\big)
\]

tile space by the half-open parallelotopes \(V(m a+[0,m)^k)\), \(a\in\mathbb Z^k\). Each has volume \(p m^k\) and contains precisely \(m^k\) lattice points. Every tile meeting the digit cube fits inside its enlargement by \(mk b_p\) on each side in every coordinate. The total number of lattice points in all such whole tiles is at most

\[
 \frac{(M+2mk b_p)^k}{p}
 \le e^2\frac{M^k}{p}.
\]

On each whole tile \(F(V(ma+t))\) remains a nonzero formal polynomial of total degree at most \(d\) modulo \(\ell\). The tested coordinates \(t_i=0,\ldots,m-1\) are distinct modulo \(\ell\), since \(m\le\lceil Y\rceil\le\ell\). At most a \(d/m\) fraction of this grid consists of zeros. To see this, write the polynomial in its last variable with leading degree \(j\). Where its leading coefficient is nonzero there are at most \(j\) roots in that variable. The leading coefficient has total degree at most \(d-j\), and induction bounds the fraction of grid points where it vanishes by \((d-j)/m\). Counting before clipping gives an upper bound on all admissible \(q\)'s.

For \(d\ge1\), the number of integers \(q\in[R,2R)\) on this row that pass the test is therefore at most

\[
 O(2^k d R)\left(Y^{-1}+k^2 b_p/M\right).
\]

For positive \(m\) this follows from the volume bound and \(1/m\le 1/Y+2k^2 b_p/M\). If the floor in the formula for \(m\) is zero, \(k^2 b_p/M>1\), so the trivial count \(R\) suffices. For \(d=0\) the nonzero constant modulo \(\ell\) gives zero passing \(q\)'s. The proof uses a hidden prime's lattice to count inputs. Applying it requires no construction of that lattice from the public \(N\).

## The prime-pair count

Let \(P_R\asymp R/L\) be the number of primes in the band, and let \(\Psi(3R,Y)\) count \(Y\)-smooth positive integers up to \(3R\). For a fixed orientation and sign, at most \(\Psi(3R,Y)\) choices of \(p\) have \(p-\epsilon\) smooth. At most \(B(1+R/Y)\) choices have \(p-\epsilon\) divisible by some prime \(\ell>Y\) dividing the content of a catalog polynomial. For every remaining \(p\), select one \(\ell>Y\) dividing \(p-\epsilon\) as a function of \(p\) alone. All catalog entries remain nonzero formal polynomials over the field, so their product does too. Every covered pair for this orientation and sign has \(F(v(pq))=0\bmod\ell\). This also holds at numerical zeros. [Prime number theorem](https://dlmf.nist.gov/27.2.E3)

Sum the tile bound over the remaining rows, divide by \(P_R(P_R-1)\), and include both signs and orientations. Since \(M\ge R^{2/k}\) and \(\sum_p b_p\le kC^kR^{1+1/k}\), the resulting fraction is at most

\[
 O\!\left(\frac{\Psi(3R,Y)+B(1+R/Y)}{P_R-1}\right)
 + e^{O(k)}(k+1)^3(L+1)^2 d\big(Y^{-1}+R^{-1/k}\big).
\]

The elementary smooth-number estimate gives \(\Psi(3R,Y)/R\le e^{-(1-o(1))s}\). The two grid terms satisfy \(Y^{-1}=e^{-s}\) and \(R^{-1/k}\le e^{-(1-o(1))s}\). Finally \(k=o(s)\), so every prefactor above is \(e^{o(s)}\) under the stated degree and content budgets. This proves the claimed fraction. [Smooth-number estimate and local order-multiple receiver](local-order-multiples-and-polynomial-exponent-coverage.md#size-of-the-exceptional-prime-population)

In particular \(k=O(Q_N)\) equal-width limbs are allowed for \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\). Catalogs with \(B+d=\exp(O(Q_N))\) fall within the bound. A random catalog drawn independently of the pair with uniform budgets obeys the same estimate by averaging. A family with per-input coverage probability at least \(\exp(-O(Q_N))\) on every balanced pair would exceed it. Input-specific selection from the counted catalog is included. Arbitrary bitwise exponents, coefficients chosen from outside that catalog using \(N\), and gcd exits independent of the stated divisibility event require other arguments.
