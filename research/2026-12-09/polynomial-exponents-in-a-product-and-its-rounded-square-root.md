# Polynomials in a product and its rounded square root

Let \(p,q\) be distinct primes in \([R,2R)\), \(N=pq\), and \(Z(N)=\lceil2\sqrt N\rceil\). The rounded Fermat exponents \(N+1-Z(N)-u\) admit a direct count using the gap between \(p\) and \(q\). Here we allow arbitrary mixed terms in \(N,Z(N)\). On each fixed-\(p\) row, unimodular integer grids give a count of polynomial zeros along the rounded curve. [Direct count for rounded Fermat exponents](semiprime-recovery-2026-12-01/local-order-hits-from-rounded-fermat-exponents.md)

## Polynomial zeros along a rounded curve

Let \(f\) be twice continuously differentiable on \([R,2R]\). Suppose \(|f'|\le C\) and \(c/R\le|f''|\le C/R\) there for fixed \(c,C>0\). Let \(z(x)\) be any one integer within a fixed distance of \(f(x)\) at each integer \(x\) in the interval. Fix a prime \(\ell\), an integer \(2\le H\le\ell\) with \(H^6\le R\), and a nonzero polynomial \(P\in\mathbb F_\ell[X,Z]\) of total degree at most \(d\), where \(d\ge1\). Then

\[
 \#\{x\in[R,2R)\cap\mathbb Z:\ P(x,z(x))=0\bmod\ell\}
 \ll_{c,C,\sup|z-f|} dR/H .
\]

A nonzero constant \(P\) gives zero solutions. The count is uniform in the coefficients and the prime \(\ell\).

Set \(K=H^2\) and \(T=H^3\). Partition \([R,2R)\) into consecutive blocks of length \(T\), with the last one shortened as necessary. At a block midpoint \(x_0\), write \(\alpha=f'(x_0)\). Choose neighbors \(a/b<c'/b'\) of Farey order \(K\) containing \(\alpha\) in their closed interval. Integer translates of the ordinary Farey sequence handle the entire bounded slope range. At a rational endpoint choose either adjacent interval. These fractions satisfy

\[
 bc'-ab'=1,\qquad b,b'\le K,\qquad b+b'>K .
\]

For example, for a reduced left endpoint \(a/b\), take the largest \(b'\le K\) for which \(ab'\equiv-1\bmod b\), and put \(c'=(1+ab')/b\). This includes \(b=1\). The two integer direction vectors form a basis. Any fraction strictly between them is represented by a positive integer combination of the two primitive vectors and therefore has denominator at least \(b+b'>K\). [Farey neighbors and their determinants](https://mason.gmu.edu/~emerrima/CharlotteMathClubFeb18.pdf#page=2)

On a block with \(b,b'\ge H\), the basis vectors \((b,a),(b',c')\) each have horizontal displacement at most \(K\). Their displacements in the transverse coordinate \(w=z-f(x_0)-\alpha(x-x_0)\) have absolute value at most \(1/H\), since \(|a-b\alpha|\le1/b'\) and \(|c'-b'\alpha|\le1/b\). Taylor's theorem on the original block places every rounded point at \(|w|=O(1+T^2/R)=O(1)\).

Let \(V\) be the matrix with these two columns. Take every half-open parallelogram \(V(Hu+[0,H)^2)\), \(u\in\mathbb Z^2\), that contains a rounded point from this block. Their entire union has horizontal extent \(O(T+HK)=O(T)\) and transverse extent \(O(1)\). This enlargement uses the fixed tangent line even at the two endpoints of the domain. The change from \((x,z)\) to \((x,w)\) preserves area. Each whole tile has area \(H^2\) and contains exactly \(H^2\) integer points because \(\det V=1\). The tiles are disjoint, so their combined integer-point count is \(O(T)\).

The affine change \(t\mapsto V(Hu+t)\) is invertible over \(\mathbb F_\ell\), including when \(H=\ell\), because \(H\) appears in the offset only. Thus \(P\) remains a nonzero formal polynomial of degree at most \(d\). On \(t\in\{0,\ldots,H-1\}^2\) the coordinate values are distinct modulo \(\ell\), and at most a \(d/H\) fraction of the full grid are zeros, by the polynomial root bound in each variable. These complete tiles give \(O(dT/H)\) candidate points per block. Summing over at most \(1+R/T\) blocks costs \(O(dR/H)\). The same count includes a rounded point at which the polynomial vanishes over the integers. [Proof of the polynomial grid bound](polynomial-exponents-in-the-digits-of-a-product.md#counting-zeros-on-whole-tiles)

It remains to count the blocks for which a Farey denominator \(b<H\) occurs, allowing either endpoint to be the small one. Its neighbor has denominator \(>K-b\ge K/2\), hence \(|\alpha-a/b|\le2/(bK)\). There are \(O_C(b)\) possible numerators for each such \(b\). The exceptional slope set lies in \(O_C(H^2)\) intervals with total length \(O_C(H/K)\). The derivative \(f'\) is strictly monotone and its inverse is \(R/c\)-Lipschitz. The preimages of these intervals have total length \(O(RH/K)\). Charging a whole block whenever its midpoint is exceptional adds at most \(O(H^2T)\) in total length, also covering the possible last short block. The corresponding number of integer positions is \(O(RH/K+H^2(T+1))=O(R/H)\) because \(H^6\le R\). This completes the incidence estimate.

## Coverage on balanced semiprimes

Fix a catalog of formally nonzero integer polynomials \(F_j(N,Z)\) for the band. Let \(d\) be the sum of their total degrees, \(B\) the sum of the base-two logarithms of their positive integer contents, and

\[
 L=\log R,\qquad s=\sqrt{L\log L/2},\qquad Y=e^s .
\]

Suppose \(\log(2+B+d)=o(s)\). Count a pair if some menu value is zero, or if every prime divisor above \(Y\) of one of \(p-1,p+1,q-1,q+1\) divides a menu value. The fraction of distinct balanced prime pairs so counted is at most

\[
 \exp(-(1-o(1))s)
 =\exp\!\left(-(\tfrac12-o(1))\sqrt{\log N\,\log\log N}\right).
\]

For a fixed sign and orientation, take \(p-\epsilon\), \(\epsilon=\pm1\). As in the ordinary polynomial count, exclude the at most \(\Psi(3R,Y)\) smooth rows and the at most \(B(1+R/Y)\) rows where a prime above \(Y\) divides both the shifted prime and some coefficient content. On every remaining row choose one \(\ell>Y\) dividing \(p-\epsilon\) independently of \(q\). Each \(F_j\) remains formally nonzero modulo \(\ell\). On this row the required zero is of the polynomial

\[
 P(X,Z)=\prod_j F_j(\epsilon X,Z)\pmod\ell
\]

at \(X=q\), \(Z=\lceil2\sqrt{pq}\rceil\). The change \(X\mapsto\epsilon X\) is invertible. For \(f(x)=2\sqrt{px}\), we have \(f'(x)=\sqrt{p/x}\) and \(f''(x)=-\sqrt p/(2x^{3/2})\), so the constants of the curve estimate are uniform. Taking \(H=\lceil Y\rceil\le\ell\) gives \(H^6\le R\) for sufficiently large \(R\). Hence the number of possible integer \(q\)'s is \(O(dR/Y)\) on each remaining row, with zero possibilities for a nonzero constant.

If \(P_R\asymp R/\log R\) denotes the number of primes in the band, division by \(P_R(P_R-1)\) and inclusion of both signs and orientations give the upper bound

\[
 O\!\left(\frac{\Psi(3R,Y)+B(1+R/Y)+dR/Y}{P_R-1}\right).
\]

The stated rate follows from the smooth-number estimate \(\Psi(3R,Y)/R\le\exp(-(1-o(1))s)\). The numerator counts every integer \(q\) passing the congruence, so it needs no assumption about primes on the rounded graph. [Smooth-number estimate and local order multiples](local-order-multiples-and-polynomial-exponent-coverage.md#size-of-the-exceptional-prime-population)

Selection among catalog entries may use the full input. The estimate applies at the quarter-scale budgets \(B+d=\exp(O((\log N)^{1/4}(\log\log N)^{3/4}))\), and to independent random catalogs satisfying the same bounds. The curved graphs and their tiles enter the population proof. Enumerating those tiles, evaluating a divisor sum on them, or constructing coefficients outside the catalog would each require a separate cost analysis.
