# Small-degree radix banks and complete two-form lists

This note supplies an exact bounded-carry coefficient enumeration and complete two-form candidate lists. It does not assert that a useful descendant or enough independent relations exist.

Let \(N\ge3\), \(L=\log N\), and
\[
 Q_N=L^{1/4}(\log L)^{3/4},\qquad
 R_N=L^{3/4}(\log L)^{1/4}.
\]
Take an integer \(d\asymp(L/\log L)^{1/4}\), and use the **ceiling** convention \(m=\lceil N^{1/d}\rceil\ge2\). Asymptotic assertions below concern sufficiently large \(N\); the finite initial range is handled directly. The constructions, list formulas and exact support inequalities work for \(d\ge2\); the final exponent comparison uses \(d\to\infty\). Then
\[
 \log m=\Theta(R_N),\qquad
 d\log(2d)=O(Q_N),\qquad
 \frac{\log m}{d^2}=O(Q_N).
\]
All arithmetic below is on binary integers or dense polynomials. No arithmetic experiments are used.

## The entire bounded-carry family is enumerable

Write \(N=\sum_{i=0}^d\nu_i m^i\) in base \(m\). Since \(N\le m^d\), either \(\nu_d=0\), or \(N=m^d\). Define the monic polynomial
\[
 F_0(X)=X^d+\sum_{i=0}^{d-2}\nu_iX^i+
             \bigl(\nu_{d-1}+m(\nu_d-1)\bigr)X^{d-1}.       \tag{1}
\]
It satisfies \(F_0(m)=N\) and every nonleading coefficient has absolute value at most \(m\). In the exact-power case \(F_0=X^d\).

Fix an integer \(C\ge1\), with \(C\le d^{O(1)}\). Every monic integral \(F\) of degree \(d\), with \(F(m)=N\) and nonleading coefficient height at most \(Cm\), has the unique representation
\[
                    F=F_0+(X-m)H,\qquad \deg H\le d-2.     \tag{2}
\]
Write \(e_i\) for the coefficient difference \(F-F_0\), and \(h_i\) for the coefficients of \(H\). Bottom-up division gives
\[
 h_0=-e_0/m,\qquad h_i=(h_{i-1}-e_i)/m,\qquad
 e_{d-1}=h_{d-2}.
\]
Since \(|e_i|\le(C+1)m\), induction using \(m\ge2\) yields \(|h_i|\le2(C+1)\). Enumerate these integer carry vectors, form (2), and filter by the actual coefficient bound. This lists the entire family without repetitions, in
\[
                  (4C+5)^{d-1}\operatorname{poly}(L)
                      =\exp(O(Q_N))                       \tag{3}
\]
bit work. Each polynomial has \(O(d(\log m+\log(2C)))=O(L)\) written bits. Any exact old-value, inherited-root or mod-\(3\) condition can be checked on this list; this does not assert that a given extra slice is nonempty. Monic mod-\(3\) irreducibility is an exact polynomial-time filter, using Frobenius powering and polynomial gcd tests. Enumerating all ordered pairs still costs \(\exp(O(Q_N))\) times polynomial written overhead.

## The exact two-form listing parameter

Supply two coprime homogeneous degree-\(d\) forms \(\mathcal F_1,\mathcal F_2\), their nonzero resultant \(\mathcal R\), a primitive old row \(v\), and a supplied prime \(q\mid\mathcal F_1(v)\). The inherited projective root lattice is
\[
                 \Lambda=\{w:\det(v,w)\equiv0\pmod q\}.
\]
Choose \(u\in\mathbb Z^2\) with \(\det(v,u)=1\); the columns \(v,qu\) are an explicit basis of index \(q\). Every vector in this lattice has first-form value divisible by \(q\). This construction does not assume an affine root denominator is invertible.

For the actual unequal caps
\[
                  |\mathcal F_1(w)|\le qX,\qquad
                  |\mathcal F_2(w)|\le X,                  \tag{4}
\]
the [complete projective two-form theorem](semiprime-recovery-2026-12-01/projective-resultant-count-and-complete-listing-2026-12-05.md), 10419 bytes, SHA-256 8997ce3eab6745ff18e9d7e617e4b05853332e02a7c37b1a09b1e94dd6237c63, has parameter
\[
 \Xi=q^{-1+1/d}X^{2/d}|\mathcal R|^{-1/d^2},\qquad
 \log\Xi=\frac{2d\log X-\log|\mathcal R|-d(d-1)\log q}{d^2}. \tag{5}
\]
It lists every qualifying lattice-primitive projective row, at every height, in \((1+2d+\Xi)\) times a polynomial in the written input length. Filter by the ambient gcd and \(\det(v,w)\ne0\) to retain exactly the primitive independent rows. Its computable Sylvester-adjugate height bound has polynomial binary length; no denominator scan or factorization of the resultant is required. In particular,
\[
 \binom{2d}{d}X^{2d}<|\mathcal R|q^{d(d-1)}
           \quad\Longrightarrow\quad\#\text{slopes}\le2d-1. \tag{6}
\]

The exact quarter-cost condition is \(\log_+\Xi=O(Q_N)\), with polynomial-bit supplied data. Merely knowing \(N\mid\mathcal R\) and \(\log X=O(R_N)\) does not settle it. For example, if \(d\sim c(L/\log L)^{1/4}\) and \(\log X\sim C_XR_N\), using only \(|\mathcal R|\ge N\) leaves the upper bound
\[
 (2C_X/c-1/c^2)\sqrt{L\log L}
                   -(1-1/d)\log q+o(\sqrt{L\log L})
\]
for \(\log\Xi\). The constants, actual resultant and lattice index all matter.

## A guaranteed irreducible pair with a large resultant

If \(3\mid N\), this divisor is already supplied by division; treat the prime case directly. Assume \(3\nmid N\). There exists a monic irreducible \(h\in\mathbb F_3[X]\) of degree \(d\) with \(h(m)=N\bmod3\). To verify existence, in \(\mathbb F_{3^d}\) the specified nonzero norm fiber has \((3^d-1)/2\) members. The union of the proper subfields has at most \(\sum_{e=1}^{\lfloor d/2\rfloor}3^e\) members, strictly fewer. Choose an element \(\beta\) in the norm fiber of degree exactly \(d\); the minimal polynomial of \(m-\beta\) has the required value at \(m\). Enumerating all \(3^d\) monic degree-\(d\) polynomials and testing the two conditions is therefore an actual \(\exp(O(d))\operatorname{poly}(L)\) construction.

The polynomial \(\bar H=(h-F_0)/(X-m)\) exists over \(\mathbb F_3\) and has degree at most \(d-2\). Lift its constant coefficient into \(\{-3,-2,-1\}\), and every other coefficient into \(\{0,1,2\}\). Put
\[
 F_1=F_0+(X-m)H,\qquad
 F_2=F_1+3(X-m)X^{d-2}.                                  \tag{7}
\]
Both are monic, evaluate to \(N\) at \(m\), and reduce to the same irreducible \(h\). They are consequently irreducible over \(\mathbb Q\). Their nonleading heights are at most \(10m\), and
\[
                       c_0=F_1(0)\in[m,4m).
\]
They are distinct. With the usual monic univariate resultant convention,
\[
                      \mathcal R=3^dN c_0^{\,d-2}>0.      \tag{8}
\]
Indeed, at a root \(\alpha\) of \(F_1\), the second value is \(3(\alpha-m)\alpha^{d-2}\); multiply over all \(d\) roots. The sign is \((-1)^{d+d(d-2)}=1\). Homogenizing the difference adds a factor \(Y\), whose resultant contribution is \(F_1(1,0)=1\).

For the natural small-argument cap
\[
                 1\le X\le m\exp(C_1d\log(2d)),           \tag{9}
\]
with fixed \(C_1\), (5) and (8) give
\[
 \log\Xi\le
 \frac{2\log m+O(d/m)}{d^2}+O(\log(2d))
                    -(1-1/d)\log q.                       \tag{10}
\]
Here \(N>(m-1)^d\), including the harmless exact-power endpoint, controls the ceiling error. In particular \(\log_+\Xi=O(Q_N)\). Thus this explicitly irreducible pair has a complete \(\exp(O(Q_N))\)-cost two-form list even at index one, and at every supplied inherited index \(q\). The bound \(\log X=O(R_N)\) with an unrestricted leading constant is broader than (9); it must still be checked through (5). For every fixed polynomial row-height bound, a sufficiently large fixed \(C_1\) puts its form values within (9); this does not assert simultaneous smallness at an inherited independent row.

## A support restriction for the whole bounded-carry bank

The following stronger estimate concerns every pair of distinct monic forms in (2), not just (7). It was derived by ROOT and checked independently with the implicit-center and biased-conic reviewers. Suppose both carry polynomials have coefficient height at most \(K\ge1\), so their nonzero difference \(H=H_2-H_1\) has height at most \(2K\). Homogenizing to degree \(d-2\),
\[
       \mathcal F_2(a,b)-\mathcal F_1(a,b)
                       =(a-mb)b\,H(a,b).                  \tag{11}
\]
Let the primitive old row have height at most \(A\), and let a primitive independent \(w=(a,b)\) in its index-\(q\) lattice satisfy (4). Write \(H_w=\max(|a|,|b|)\). Its nonzero determinant gives
\[
                             q\le2A H_w.                   \tag{12}
\]
Axes have \(H_w=1\), hence \(q\le2A\). Below take \(ab\ne0\).

The ceiling convention controls the next-to-leading coefficient throughout this bank. If \(N<m^d\), then \(N>(m-1)^d\) and Bernoulli's inequality give \(m-d\le\nu_{d-1}\le m-1\). Thus \(F_0\)'s \(X^{d-1}\) coefficient lies in \([-d,-1]\); the exact-power case has coefficient zero. Each \(F_i\) consequently has next-to-leading coefficient of absolute value at most \(d+K\), while all remaining coefficients have absolute value at most \((2K+2)m\).

Put
\[
 R_1=4K+2,\qquad
 R_0=\max\{4(d+K),\ 4\sqrt{(2K+2)m},\ 2\},                 \tag{13}
\]
and assume \(R_0\le m/2\). This guard holds eventually at the stated scales when \(K\) is polynomial in \(d\). The three regions give explicit necessary inequalities.

* If \(|a/b|\ge R_0\), the monic leading term dominates: its next term has relative size at most \(1/4\), and the remaining geometric tail has relative size at most \(1/8\). Hence \(|\mathcal F_1(w)|\ge |a|^d/2=H_w^d/2\), and
\[
                    q^{d-1}\le2(2A)^dX.                    \tag{14}
\]
* If \(|a/b|\le R_1\) and \(H(w)\ne0\), its nonzero integer value has absolute value at least one. Since \(R_1<R_0\le m/2\), (11) has absolute value at least \(m|b|^2/2\ge mH_w^2/(2R_1^2)\). Its upper bound is \((q+1)X\le2qX\), so
\[
                        q\le16A^2R_1^2X/m.                \tag{15}
\]
* If \(R_1<|a/b|<R_0\), let \(\ell\le d-2\) be the actual degree of \(H(T,1)\). Its nonzero leading coefficient is an integer, and the coefficient bound gives \(|H(a/b,1)|\ge |a/b|^\ell/2\ge1/2\). This includes a constant dehomogenization. Thus \(|H(w)|\ge |b|^{d-2}/2\), and (11) has absolute value at least \(m|b|^d/4\ge mH_w^d/(4R_0^d)\). Consequently
\[
                    q^{d-1}\le8(2AR_0)^dX/m.              \tag{16}
\]

The omitted case \(H(w)=0\) has \(H_w\le2K\). Indeed remove zero initial and terminal coefficients from the dehomogenized polynomial and apply the rational-root theorem to the reduced fraction \(a/b\); its nonzero end coefficients have absolute value at most \(2K\). Hence this case requires \(q\le4AK\). No squarefreeness of the carry polynomial is assumed.

For \(K=d^{O(1)}\), \(A\le L^{C_A}\), and the natural cap (9), one has \(R_0\le m^{1/2}\operatorname{poly}(d)\). Equations (14)--(16), together with the zero and axis cases, give
\[
 q\le m^{\,d/(2(d-1))}\operatorname{poly}(L)
                              +\exp(O(Q_N)).               \tag{17}
\]
The implied constants can depend on the fixed coefficient, old-height and cap exponents. Since \(d\to\infty\), \(Q_N=o(\log m)\), and \(\log L=o(\log m)\), for every fixed \(\delta>0\) this excludes all independent candidates with \(q\ge m^{1/2+\delta}\), for sufficiently large \(N\). The exact inequalities (14)--(16) remain the statements at any smaller degree where the guard in (13) holds. The finite initial asymptotic range is treated directly. Thus the entire bounded-carry bank, including the guaranteed large-resultant pair, has a genuine high-prime support restriction. This does not cover coefficient width \(O(m^2)\), nonmonic replacements, or field-changing relation transfers.

## A scoped repeated-quadratic check

The small carry difference \(H\) and the much larger field polynomial \(F\) must be distinguished. If a nonzero carry polynomial has degree at most \(d-2\) and height \(d^{O(1)}\), Jensen's formula followed by the mean-square bound on the unit circle gives
\[
 M(H)\le\left(\sum_i|h_i|^2\right)^{1/2}=d^{O(1)},
\]
where \(M\) is Mahler measure. For a primitive integral irreducible real quadratic \(Q\), \(M(Q)\ge(1+\sqrt5)/2\): leading or constant coefficient of absolute value at least two already gives measure at least two, and the remaining monic constant-\(\pm1\) cases follow from the integer trace and the quadratic formula. If \(Q^k\mid H\), Gauss's lemma makes the remaining quotient integral, with Mahler measure at least one; multiplicativity therefore forces \(k=O(\log d)\). Specifically \(M(X^2-D)=D\) for nonsquare \(D\ge2\), so \(k\log D=O(\log d)\).

A full-degree carry \(H=(X^2-D)^{(d-2)/2}\) is consequently outside this polynomial-height bank for large \(d\). A smaller multiplicity leaves a high-degree remainder whose actual values still need checking. This is not a restriction on repeated factors inside an arbitrary height-\(O(m)\) field polynomial, nor a lower bound on other relation constructions. The acquired results here are the entire bounded-carry enumeration, the explicitly irreducible large-resultant pair, and its complete two-form candidate lists with their exact support boundary.
