# Two computable readings and a separating local ratio

Let \(N=pq\) with distinct odd primes and \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\). The observations below are computed from \(N\) and written integer polynomials. The one-sided ratio condition in the factoring result is a promise. Its acquisition probability on every input remains open.

## The folded measurement

For odd \(n\) define the monic polynomial \(V_n\) by
\[
 V_n(z+z^{-1})=z^{-(n-1)/2}(1+z+\cdots+z^{n-1}).
\]
For \(F\in\mathbb Z[Y]\) with \(F(2)\) a unit modulo \(N\), set
\[
 E_N(F)=\operatorname{Res}_Y(V_N,F)\bmod N,\qquad
 D_N(F)=(F(2)/N)E_N(F)-1\bmod N .
\]
The symbol in parentheses is Jacobi. A proper gcd of \(F(2)\) or of a leading coefficient is already a factor. For computing \(E_N\), reduce and trim the coefficients modulo \(N\). For a nonconstant polynomial with surviving degree \(d\) and unit leading coefficient \(c\), work modulo its monic normalization. The recurrence \(W_0=1,\ W_1=1+Y,\ W_{j+2}=YW_{j+1}-W_j\) has \(W_j=V_{2j+1}\). Binary matrix powering computes \(V_N\) in this degree-\(d\) algebra. Take the determinant of multiplication by \(V_N\), multiply by \(c^{(N-1)/2}\), and include the sign \((-1)^{d(N-1)/2}\) to put \(V_N\) first. Monicity of \(V_N\) ensures that trimming the degree of \(F\) modulo \(N\) preserves this resultant in the indicated order. A constant \(c\) gives \(c^{(N-1)/2}\). These operations, including a division-free determinant, have polynomial bit cost in the expanded input size and \(\log N\).

Write \(R_\ell=\operatorname{Res}(V_\ell,F)\in\mathbb Z\) and \(\epsilon_\ell=(F(2)/\ell)\). In characteristic \(p\),
\[
 V_N(Y)=(Y-2)^{(p-1)/2}V_q(Y)^p .
\]
This follows in the Laurent polynomial ring by the \(p\)-th-power identity and \((z-1)^2/z=Y-2\). The substitution \(Y=z+z^{-1}\) is injective. Also \(V_\ell=(Y-2)^{(\ell-1)/2}\) in characteristic \(\ell\). Consequently
\[
 D_N(F)\bmod p=\epsilon_qR_q-1,\qquad
 D_N(F)\bmod q=\epsilon_pR_p-1,\qquad
 R_\ell\equiv\epsilon_\ell\pmod\ell .
\]
Define the integer \(h_\ell(F)=(\epsilon_\ell R_\ell-1)/\ell\). The identity
\[
                 D_N(F)\equiv p h_p(F)+q h_q(F)\pmod N                 \tag{1}
\]
holds without global-unit or Blum hypotheses. For the [earlier Blum half-product](real-cyclotomic-sign-and-shifted-jacobi-observations.md) with real filter \(F\) the residue over \(p\) is \(R_q^{(p-1)/2}\), by the constant multiplicity of its projected indices. When \(E_N\) is a unit this is \((F(2)E_N/p)\), and likewise over \(q\). The public Jacobi symbol tests whether these signs differ. Equation (1) retains the value of the modular measurement.

## Recovery from one or two readings

Suppose \(a\equiv h_p(F)\bmod q,\ b\equiv h_q(F)\bmod p\) have representatives \(|a|,|b|\le K\). Trial-divide through \(4K\). On the remaining inputs the centered reading is exactly \(s=ap+bq\), since \(K(1/p+1/q)<1/2\). If precisely one coefficient vanishes, \(\gcd(s,N)\) separates. If both are nonzero, enumerate \(|u|\le K^2\); at \(u=ab\), \(s^2-4uN=(ap-bq)^2\). For each square, check the two gcds with \(s\) plus and minus its integer square root and accept only a proper divisor. This costs \(O((1+K)^2\operatorname{poly}(\log N+\log(2+K)))\) apart from the filter. If both coefficients vanish, \(s=0\). The discriminant test is classical. [Account of Lehman's identity](https://publications.sba-research.org/publications/042021_Hittmeir_A%20time-space%20tradeoff%20for%20Lehman%27s%20deterministic%20integer%20factorization%20method.pdf#page=3)

For two filters put \(D_i=D_N(F_i)\). If \(D_2\) gives a proper gcd, return it. If \(D_2=0\bmod N\), this division is unavailable. Otherwise compute \(x=D_1/D_2\bmod N\). A reduced fraction \(A/B\) with unit denominator separates whenever it fits just one prime component. For example the component at \(q\) is \(h_p(F_1)/h_p(F_2)\bmod q\) by (1). Enumerating \(|A|\le K,\ 1\le B\le K\) and testing \(\gcd(BD_1-AD_2,N)\) costs at most a polynomial in \(K,\log N\); the second local ratio can be arbitrarily large.

A polynomial-time list calculation tolerates a larger height at a large prime component. Fix \(0<\beta\le1\) and \(0<\alpha<\beta^2/2\). Suppose some prime divisor \(\ell\ge N^\beta\) satisfies \(Bx=A\bmod\ell\), with \(A/B\) reduced, \(1\le B\le N^\alpha,\ |A|\le N^\alpha\), and \(Bx-A\ne0\bmod N/\ell\). These conditions suffice to factor \(N\) deterministically in polynomial bit time given \(x\). Neither the prime nor the fraction is supplied.

Choose fixed integers \(1\le m\le d\) with
\[
 \alpha d+\frac{m(m+1)}{2(d+1)}<\beta m .
\]
They exist by taking \(d\) large and \(m/(d+1)\) close to \(\beta\). In the coefficient lattice of degree-at-most-\(d\) integer polynomials use the basis \(N^{\max(m-i,0)}(T-x)^i,\ 0\le i\le d\), with \(0\le x<N\). Its triangular determinant is \(N^{m(m+1)/2}\). The LLL bound gives a nonzero \(Q\) with Euclidean coefficient norm at most \(2^{d/4}N^{m(m+1)/(2(d+1))}\). For each basis polynomial homogenized at \((A,B)\), the factor \((A-Bx)^i\) supplies at least \(\ell^i\), and the power of \(N\) supplies all remaining required factors of \(\ell\). Therefore
\[
 \ell^m\mid B^dQ(A/B),\qquad
 |B^dQ(A/B)|\le\sqrt{d+1}\,\|Q\|_2 N^{\alpha d}<\ell^m
\]
for all sufficiently large \(N\). Hence \(A/B\) is a rational root. Factor \(Q\) over the rationals and test the gcd for each rational root in reduced form. The parameters \(d,m\) are fixed, the coefficients have polynomial bit length, and the finite initial range can be handled directly. This applies the small-root lattice argument in homogeneous coordinates. When \(\ell\ge\sqrt N\), any fixed \(\alpha<1/8\) is allowed. [LLL, lattice bounds and rational factorization](https://pub.math.leidenuniv.nl/~lenstrahw/PUBLICATIONS/1982f/art.pdf) · [Small-root method](https://cr.yp.to/bib/2001/coppersmith.pdf)

At \(\beta=1/2\) the reader also reaches a constant fraction of the boundary height. In the same construction set \(d=2m+1\). For a height bound \(H=cN^{1/8}\) the ratio of the absolute-value upper bound to \(N^{m/2}\) is
\[
                 \sqrt{d+1}\,(2^{1/4}c)^d\,N^{1/8}.
\]
Here \(m(m+1)/(2(d+1))=m/4\). For any fixed \(0<c<2^{-1/4}\), choose an odd \(d\) greater than a sufficiently large constant times \(\log N\) and of order \(\log N\). The ratio tends to zero. LLL and rational factorization are polynomial in dimension, degree and input bit size; the basis entries still have only \(O((\log N)^2)\) bits. Thus this version has polynomial bit cost too.

The two height bounds need not be equal. Given positive integer bounds \(H_A,H_B\), multiply the \(j\)-th coefficient coordinate of the lattice by \(H_A^j H_B^{d-j}\). The determinant gains \((H_AH_B)^{d(d+1)/2}\). After LLL, undoing this diagonal scaling gives a nonzero polynomial of the original lattice. For \(|A|\le H_A,\ B\le H_B\), the absolute value of its homogenized evaluation is bounded by \(\sqrt{d+1}\) times the Euclidean norm of the scaled short vector. Thus the previous calculation holds with \(H\) replaced by \(\sqrt{H_AH_B}\), including the polynomial bit bounds. For example, at the larger prime one can find any separating reduced fraction with
\[
                            \max(1,|A|)\,B\le N^{1/4}/16 .
\]
Try power-of-two bounds for both coordinates up to \(2N^{1/4}\). Rounding both up multiplies the product by at most four, hence \(\sqrt{H_AH_B}\le N^{1/8}/2\) on at least one tried rectangle. There are polynomially many rectangles, even allowing both indices to vary independently. Rational roots are always tested against the original residue.

## Actual filters and the acquisition probability

For \(F=c^2\) constant we get \(D_N=c^{N-1}-1\bmod N\). For the sine filter \(F_t(z+z^{-1})=(z^t-z^{-t})/(z-z^{-1})\) with positive \(t\) coprime to \(N\), \(R_\ell=(t/\ell)\) by Gauss's lemma, \(F_t(2)=t\), and both \(h_\ell\) vanish. A mixed sign of the selected half-product can therefore coexist with \(D_N=0\). The endpoint \(F=Y-2\) gives \(|R_\ell|=\ell\) but has \(F(2)=0\), outside (1).

For a monic integral filter form \(P(Z)=Z^{\deg F}F(Z+Z^{-1})\). It is monic with constant term one and \(R_\ell^2=\operatorname{Res}(\Phi_\ell,P)\). Write \(s=\max(2,2\deg F)\). For \(\ell>2s^2+2\), cyclotomic factors of \(P\) contribute absolute resultant one provided \(F(2)\ne0\): their orders are at most \(2s^2\), and raising their primitive roots to the \(\ell\)-th power permutes them in \(\Phi_\ell(Z)=(Z^\ell-1)/(Z-1)\). Order one is excluded by \(F(2)\ne0\). If all factors are cyclotomic the diagonal congruence forces \(R_\ell=\epsilon_\ell\). If there is a non-torsion root, Stewart's Theorem 1.1 for its minimal polynomial and the Mahler lower bound give \(\log|R_\ell|\gg \ell/\log^3(3s)\) beyond an effective polynomial threshold in \(s\). Other irreducible factors contribute nonzero integer resultants of magnitude at least one. Thus for \(s,K\le\exp(O(Q_N))\) a polynomial-in-\(s,K\) presieve excludes nonzero *ordinary integer* drifts of magnitude at most \(K\) for monic filters. This leaves their reductions at the opposite primes and ratios of pairs unrestricted by this estimate. [Stewart, Theorem 1.1](https://uwaterloo.ca/pure-mathematics/sites/default/files/uploads/documents/exceptional_units-5_0.pdf#page=3) · [Mahler lower bound and earlier product estimates](polynomial-cyclotomic-products-and-public-sign-test.md)

A uniform \(x\bmod N\) has a ratio at a specified \(\ell\) of height at most \(H<\ell\) with probability at most \((2\lfloor H\rfloor+1)\lfloor H\rfloor/\ell\), by counting fractions. At \(\ell\ge\sqrt N\) and \(H=N^{1/8}\) this is \(O(N^{-1/4})\). This comparison applies to uniform residues only. The ratio of two folded readings has its own distribution. To reach quarter-exponent factoring, a paid source must yield a separating short ratio or another factor exit with probability at least \(\exp(-O(Q_N))\) per \(\exp(O(Q_N))\)-cost trial on every input. That lower bound is open.
