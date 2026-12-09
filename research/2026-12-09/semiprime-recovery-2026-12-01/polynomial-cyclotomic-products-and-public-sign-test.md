# Which polynomial changes preserve a cyclotomic unit?

Let \(N=pq\) be a product of distinct odd primes, and put \(Q=(\log N)^{1/4}(\log\log N)^{3/4}\) for large \(N\). The [earlier deformation](damped-cyclotomic-measurements.md) preserves the desired modular signs while producing a large principal ideal. Here the polynomial used at each root can depend on the input and can have coefficients in an auxiliary number field. Two conclusions follow. There is a public test for the sign difference of a rational polynomial product on Blum inputs. For the bounded-index cosets used in the [pointwise construction](pointwise-odd-cyclotomic-unit.md), the global-unit requirement restricts all low-degree integral polynomials to polynomials with zero or root-of-unity roots and unit leading coefficient.

## A public test on Blum inputs

Suppose \(p,q\equiv3\bmod4\), \(H=\ker(\cdot/N)\) in \((\mathbf Z/N)^\times\), and \(B(P)=\prod_{a\in H}P(\zeta_N^a)\) for \(P\in\mathbf Z[X]\). This is an algebraic integer in \(\mathbf Q(\sqrt N)\). Work first with the coefficients of \(P\bmod N\). Trim leading zero coefficients and take a gcd on the surviving leading coefficient. Divide repeatedly by \(X-1\) for as long as the remainder at 1 is zero modulo \(N\). A proper gcd of the leading coefficient or the first nonzero remainder gives a factor. The zero polynomial gives zero reductions. Otherwise this yields
\[
 P(X)\equiv (X-1)^rL(X)\pmod N,\qquad
 \gcd(\operatorname{lc}(L)L(1),N)=1 .
\]
With \(S_N=(X^N-1)/(X-1)\), compute the single public residue
\[
 C=\operatorname{Res}(L,S_N)\pmod N .
\]
For a nonconstant \(L\) use the free algebra modulo the monic normalization of \(L\). Obtain \(S_N\bmod L\) by binary powering while keeping geometric sums. Take the determinant of multiplication by this element and multiply by \(\operatorname{lc}(L)^{N-1}\). A constant \(L=c\) gives \(c^{N-1}\) directly. These operations take polynomial bit work in the expanded input length and \(\log N\), even when \(L\) has repeated roots.

In characteristic \(p\), \(S_N=(X-1)^{p-1}S_q^p\), so \(C=\operatorname{Res}(\Phi_q,L)\bmod p\). The factor \(L(1)^{p-1}\) is 1. The symmetric statement holds at \(q\). Reduction of the indices of \(H\) modulo \(q\) covers every nonzero index exactly \((p-1)/2\) times. Hence, when \(C\) is a unit, the two local values of \(B(P)\) are
\[
 (q/p)^r(C/p),\qquad (p/q)^r(C/q).
\]
The factor \(q\) comes from \(\Phi_q(1)\). If \(C\) is a nonunit, its gcd detects a factor or zero at both primes. Otherwise the signs differ exactly when
\[
                         (-1)^r(C/N)=-1 .
\]
This computes the yes/no test without constructing the residue that carries the two signs.

## Norm bound for an auxiliary coefficient field

Let \(f\) be an input-bearing conductor from the pointwise product formula, including \(f=N\) on the Blum branch. Thus \(N\mid f\), \(f=N^{O(1)}\), and at most five rational primes divide \(f\). Let \(H\) be the intersection of the kernels of at most four quadratic characters on its unit group. Fix a number field \(F\), a nonzero \(P\in\mathcal O_F[X]\), and \(s=[F:\mathbf Q]\max(1,\deg P)\le\exp(C_0Q)\) for a fixed \(C_0\). Write
\[
 A(X)=\prod_{\sigma:F\to\mathbf C}P^\sigma(X)\in\mathbf Z[X],\quad
 M(A)=|\operatorname{lc}(A)|\prod_{A(\alpha)=0}\max(1,|\alpha|).
\]
Set \(L=F\,\mathbf Q(\zeta_f)^H\), \(t=[L:F]\), and \(B=\prod_{u\in H}P(\zeta_f^u)\in\mathcal O_L\). The field intersection is unrestricted. For all sufficiently large \(N\), if \(M(A)>1\), then
\[
             \frac1t\log|N_{L/\mathbf Q} B|
                      \ \ge\ \tfrac12 |H|\log M(A)
                      \ \gg\ \frac{f}{\log^3(3s+3)}.               \tag{1}
\]
This statement is uniform in the coefficients, even when \(P,F\) are selected using the input. It extends the ordinary cyclotomic resultant calculation to the selected cosets and correlated embeddings of a coefficient field. For the ordinary norm of \(\Phi_f(\alpha)\) at an algebraic integer, Stewart gives a stronger degree threshold. [Stewart, Theorem 1.1 and proof](https://uwaterloo.ca/pure-mathematics/sites/default/files/uploads/documents/exceptional_units-5_0.pdf#page=4)

**Grid estimate.** For every interval of consecutive integers in \([0,f)\), the count of members of a fixed coset \(aH\) differs from its length times \(|H|/f\) by \(O(\sqrt f\log(2f))\). Expand the indicator in the characters of the quotient. The trivial character contributes the unit count, with \(O(2^{\omega(f)})\) discrepancy by inclusion and exclusion. For a nontrivial character, exclude multiples of the primes dividing \(f\) outside its primitive conductor by the same formula. Each resulting interval sum is bounded by the Pólya–Vinogradov inequality at that primitive conductor. The number of terms is bounded by an absolute constant. Also \(|H|\gg f\), since both its index and the number of prime divisors of \(f\) are bounded. [Pólya–Vinogradov estimate](https://math.dartmouth.edu/~carlp/pv.pdf#page=1)

Remove all zero and torsion roots of \(P\) as one monic factor. Its roots are stable over \(F\), its coefficients lie in \(\mathcal O_F\), and monic division leaves integral coefficients. A root of unity of order \(m\) has \(\varphi(m)\le s\), hence \(m\le2s^2\), using \(\varphi(m)^2\ge m/2\) prime power by prime power. In particular \(m<f\) eventually. The removed product is a nonzero algebraic integer and contributes absolute integer norm at least one. Its polynomial norm has Mahler measure one. Retain the old leading coefficient in the remaining polynomial.

For a remaining root \(\alpha\), let \(D\le s\) be its degree and \(G\) its primitive minimum polynomial. Then \(M(G)\le M(A)\). Choose \(z=\alpha\) for \(|\alpha|\le1\) and \(z=1/\alpha\) otherwise. At the \(f\) grid points the correction to \(\log^+|\alpha|\) is \(g_j=\log|1-z\zeta_f^{\pm j}|\). Its full-grid sum is \(\log|1-z^f|\). There is an absolute polynomial bound
\[
 |\log |1-z^f||\ \le\
 C_1(s+1)^4\log(2s+2)\log(2M(A))\log(3f)=E .
\]
Indeed if \(|1-z^f|<1/2\), its principal logarithmic comparison is the nonzero form \(f\log z-2k\log(-1)=\log(z^f)\), with \(|2k|\le f+1\). Then \(|\log(z^f)|\le2|1-z^f|\). Apply the complex two-logarithm bound, with \(h(z)=\log M(G)/D\), \(|\log z|\le\log M(G)+\pi\), and \(\log(-1)=i\pi\). A zero coefficient can be dropped. The other case follows from \(|z|\le1\). [Baker–Wüstholz bound as stated by Wüstholz, §5](https://assets.cambridge.org/97805218/07999/excerpt/9780521807999_excerpt.pdf#page=6)

Every \(|1-z\zeta_f^{\pm j}|\ge |1-z^f|/f\) by the geometric sum. On the circle the distance to a fixed point increases and decreases on two arcs. The discrete cyclic variation of \(g_j\) is therefore \(O(E+\log(2f))\). Partial summation with the grid discrepancy bounds the difference between \(\sum_{u\in aH}g_u\) and \((|H|/f)\log|1-z^f|\) by \(O(\sqrt f\log(2f)(E+\log(2f)))\). This holds for every coset independently of how an embedding chooses it.

Every embedding of \(L\) sends the product to a coset product using the corresponding conjugate of \(P\). Every embedding of \(F\) occurs exactly \(t\) times. After division by \(t\), the leading coefficients and the \(\log^+|\alpha|\) terms sum to \(|H|\log M(A)\). The error just bounded occurs at most \(s\) times. If \(M(A)>1\), an integer scalar of absolute value at least two or an irreducible factor of positive logarithmic Mahler measure occurs. Voutier gives \(\log M(A)\gg\log^{-3}(3s+3)\), including linear factors by a direct check. Thus \(\log(2M(A))/\log M(A)=O(\log^3(3s+3))\). Since \(s=f^{o(1)}\), the total error divided by the main term tends to zero uniformly. This proves (1). [Voutier, Corollary 2](https://matwbn.icm.edu.pl/ksiazki/aa/aa74/aa7417.pdf#page=4)

**Unit classification.** After trial division up to \(2s^2\), a remaining input has \(p,q>2s^2\). Then \(B\) is a global unit exactly when \(P\) has an algebraic-unit leading coefficient and every root is zero or a root of unity. Necessity follows from (1), multiplicativity of Mahler measure and Kronecker's theorem for the integer polynomial \(A\). For sufficiency, each \(\zeta_f^u/\xi\) at a torsion root \(\xi\) has order divisible by both \(p,q\), so its difference from 1 is a unit. The zero-root factors are already units. The trial-division work is within the stated quarter envelope.

For \(F=\mathbf Q\) on the Blum branch, this is also an exact description of the surviving product. Write \(U=\prod_{u\in H}(1-\zeta_N^u)\). If \(P=\pm X^k\prod_m\Phi_m^{a_m}\), then
\[
 B=U^{\sum_m a_m E(m)},\qquad E(1)=1,\quad
 E(m)=\chi_N(m)\prod_{\ell\mid m}(1-\chi_N(\ell))\quad(m>1).
\]
Indeed \(U'=1/U\), since \(\Phi_N(1)=1\), and all indices \(m\le2s^2\) are coprime to \(N\). Möbius inversion in \(\Phi_m\) gives the formula. The monomial and sign factors have product 1 by pairing \(u,-u\) and by even cardinality. All \(m>1\) give even exponents. The opposite-sign test on these units reduces exactly to odd multiplicity of \(X-1\).

In particular, an integral rational-coefficient polynomial of the stated degree that preserves \(1-\zeta_N\) factor by factor modulo \(N\mathcal O_{\mathbf Q(\zeta_N)}\) and yields a global unit must itself be \(1-X\). The power basis and \(\deg P<\varphi(N)\) give coefficientwise congruence. The leading coefficient of a surviving polynomial is \(\pm1\), forcing degree one and leading coefficient \(-1\). Its allowable constant coefficients are \(0,\pm1\), forcing \(+1\). This conclusion concerns the integral polynomial before any division. Rational functions can cancel ideals, and a hidden modular residue can remain hard to evaluate even with an exact test for its two signs.
