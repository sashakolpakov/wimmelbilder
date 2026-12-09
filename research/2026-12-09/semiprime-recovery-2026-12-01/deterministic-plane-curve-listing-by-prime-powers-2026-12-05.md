# Deterministic plane-curve listing by prime powers

Two bounded listing problems admit deterministic algorithms with polynomial written overhead. Throughout, the equations are irreducible over \(\mathbb Q\), have integer coefficients, and have degree \(d\ge1\). The coefficient length is \(\ell\).

| Supplied equation and bounds | Bit work, up to a polynomial in \(d,\ell,\sum_i\log(B_i+1)\) |
| --- | --- |
| Homogeneous \(F(X_1,X_2,X_3)=0\), primitive representatives with \(|X_i|\le B_i\), \(B_i\ge1\) | \(\left((B_1B_2B_3)^d/T\right)^{1/d^2}\), with \(T=\max_{X^a\text{ in }F}\prod_i B_i^{a_i}\) |
| Affine \(f(X,Y)=0\), integers with \(|X|\le B_1,\ |Y|\le B_2\), \(B_1,B_2\ge2\) | \(2^{\lambda_1\lambda_2/m_0}\), with \(\lambda_i=\log_2 B_i\) and \(m_0=\max_{X^iY^j\text{ in }f}(i\lambda_1+j\lambda_2)\) |

The projective algorithm retains the unequal-box scale. The affine algorithm uses the additional integrality information in the fixed chart. Heath-Brown's unequal-box bound and its fixed-coordinate specialization give the corresponding counting scales with an epsilon loss. Small-prime lifting and lattice reduction also occur in earlier point-search algorithms. Here full prime-power residue enumeration is paired with the coefficient lattice to give a complete list with an explicit uniform bit bound. [Heath-Brown, Theorem 3](https://arxiv.org/pdf/math/0405392#page=3) · [Browning–Heath-Brown, equations (2) and (3)](https://arxiv.org/pdf/math/0506497#page=2) · [Womack, §2.9](https://johncremona.github.io/theses/womack.pdf#page=65) · [Fisher, §6.1](https://arxiv.org/pdf/0711.3774#page=25)

## Enumerating smooth residue classes deterministically

Normalize the defining form by its content. In the projective case set \(H=\max_i B_i\) and \(K=1+\lceil\log_2(1+d\|F\|_1 H^{d-1})\rceil\). Choose \(K\) distinct primes in \((M_0,2M_0]\), where \(M_0\) is the smallest power of two at least \(64(K+1)^2\). Enumerate this interval and use trial division or sieve marking to certify all the primes. This has polynomial work in the written equation and bounds because \(M_0\) does. The dyadic prime bound used in the global listing proof gives more than \(2K\) primes in the interval. The derivative-product argument from that proof shows that every smooth bounded point has a smooth reduction at some bank prime. Characteristic-zero singular points are acquired by the same rational derivative intersection. [Prime bank and gradient coverage](complete-bounded-plane-curve-listing-by-auxiliary-primes-2026-12-05.md#prime-size-and-coverage) · [Singular-point listing](complete-bounded-plane-curve-listing-by-auxiliary-primes-2026-12-05.md#computing-the-residue-classes-and-integer-points)

At a bank prime \(p\), test all \(p^2+p+1\) projective residues and keep the smooth zeros. For each one, fix a coordinate that is a unit and normalize it to 1. In the remaining two coordinates at least one partial derivative is nonzero modulo \(p\). Otherwise Euler's identity, evaluated at this zero with the chosen coordinate 1, would make the entire gradient zero. The choice of a unit partial stays valid throughout the lifts, even when \(p\mid d\).

Every smooth zero in this chart modulo \(p^e\) lifts to exactly \(p\) zeros modulo \(p^{e+1}\). Choose the next digit of the coordinate other than the one with unit partial, then solve the Taylor congruence for the remaining digit. All lifts reduce to the same chart and require only arithmetic modulo powers of the known prime. The enumeration includes every primitive projective reduction above the original smooth class because normalization in the chosen unit coordinate is unique. There are at most \(2dp+p+1\) starting curve residues by the slice count in the global listing proof. Hence walking the tree through level \(j\) costs \(O((d+1)p^j)\) records, including internal nodes. The initial brute scan costs polynomial written work since \(p\le2M_0\). The same argument in an affine chart starts from all affine pairs modulo \(p\) and at most \(2dp\) curve residues.

Let \(P_*=((B_1B_2B_3)^d/T)^{1/d^2}\). The unequal-box coefficient lattice works for a modulus \(q=p^j\) with its smooth unit chart. Its jet congruences and determinant proof use the general residue-ring construction, with the bound \(q^{t(t+1)/2}\) on the congruence index. The weighted LLL proof therefore applies with \(q\) in place of its displayed prime \(p\). Set \(j\) to the least positive integer with \(q>8\lceil P_*\rceil\). Then \(q\le8p\lceil P_*\rceil\), and each leaf clears the strict local threshold. Apply the local listing to all leaves from all bank primes, then add the singular list, verify the original bounds and suppress duplicates. The log of the candidate count is polynomial in the written inputs, so sorting takes polynomial work per record. There are \(P_*\) times polynomially many records, with polynomial work per leaf and listed point. This proves the projective bound with entirely deterministic arithmetic. [Residue-ring coefficient lattice](listing-plane-curve-points-in-a-smooth-residue-class-2026-12-05.md) · [Unequal-box cutoff](unequal-box-plane-curve-listing-2026-12-05.md#a-finite-cutoff-at-the-unequal-box-scale)

## Affine integer bounds from a weighted set of monomials

The affine equation is a polynomial \(f(X,Y)\). If the input starts with a rationally irreducible projective form \(F\) and the target coordinate is \(Z=1\), the affine equation is \(f=F(X,Y,1)\). A form proportional to \(Z\) has an empty slice. Otherwise \(f\) is irreducible over \(\mathbb Q\) and has the same degree as \(F\), by homogenization. The algorithm below assumes the stated bounds \(B_1,B_2\ge2\).

Put \(k=1+\lceil\log_2(B_1B_2)\rceil\) and use integer weights
\[
       u=\lceil k\lambda_1\rceil,\qquad v=\lceil k\lambda_2\rceil.
\]
Compute these ceilings by exact comparisons of \(B_1^k,B_2^k\) with powers of 2. Let \(X^aY^b\) lead \(f\) in the monomial order that first compares \(ui+vj\) and uses a fixed monomial order for ties. The positive integer weights ensure finite sets of monomials below each bound. Let
\[
     m=au+bv>0,\qquad U=\max(u,v),\qquad E=m+U,\qquad L=E(1+2U).
\]
Take all monomials \(X^iY^j\) of weight at most \(L\) that are outside the leading monomial ideal \((X^aY^b)\). Their numerical degree, their number \(r\), and every working integer length are polynomial in the written inputs. They consist of \(a\) disjoint strips \(i<a\) with fixed \(i\), first weight \(ui\), step \(v\), and \(b\) disjoint strips \(j<b,\ i\ge a\) with fixed \(j\), first weight \(ua+vj\), step \(u\). All starts are at most \(m\) and each strip is truncated at weight \(L\).

Write \(R\) for the sum of the weights of those monomials and \(C=a/v+b/u=m/(uv)\). A strip of first weight \(c\) and step \(s\) has \(\lfloor(L-c)/s\rfloor+1\) monomials and average weight at most \((L+c)/2\). Thus \(r\ge C(L-m)\), and \(2R\le r(L+m)\). Since \(C\ge1/U\), one has \(r-1\ge C(L-E)>0\). Therefore
\[
  \frac{2R}{r(r-1)}\le\frac{L+m}{C(L-E)}
       =\frac1C+\frac{E+m}{C(L-E)}\le\frac{uv}{m}+1 .             \tag{1}
\]

In a smooth affine residue class at \(q=p^j\), choose the coordinate whose partial is a unit as dependent. Translate both variables by representatives of the class and compute the local series in the free translated variable to precision \(t=r-1\) by the same unit-derivative recursion. Impose the same coefficient congruences on combinations of the selected monomials in the original \(X,Y\). The proof of divisibility by \(q^t\) only uses the local series and the free translated variable being zero modulo \(q\), so it applies without homogeneity. Weight each coefficient by the positive integer \(B_1^i B_2^j\). The product \(W\) of these coordinate weights is at most \(2^{R/k}\). Consequently the scaled coefficient lattice and LLL give a nonzero auxiliary vanishing on all bounded integer targets in the class when
\[
     q>\sqrt2\,r^{1/(r-1)} W^{2/[r(r-1)]}.
\]
By (1), the last threshold is less than \(8P'\) for \(P'=2^{uv/(km)}\). The auxiliary has no common component with \(f\), by the leading monomial rule and rational irreducibility. A nonzero constant auxiliary gives an empty list. Otherwise its affine rational intersections with \(f\) can be computed in polynomial work by homogenizing each polynomial at its own degree and using the rational projective intersection routine, then keeping the integer points in the required affine box and class. Neither homogenization introduces a factor \(Z\), so the intersection remains finite. [Exact rational intersection](automatic-line-and-conic-listing-from-lattice-covers-2026-12-05.md#projective-directions-shared-by-several-factors)

The ceiling of \(P'\) is computed by integer \((km)\)-th power comparisons with \(2^{uv}\). Moreover \(m/k\ge m_0\). With \(\lambda'_1=u/k\) and \(\lambda'_2=v/k\),
\[
       \lambda'_1\lambda'_2-\lambda_1\lambda_2
           \le(\lambda_1+\lambda_2)/k+1/k^2\le1 .
\]
Since \(m_0\ge1\), it follows that \(P'\le2\cdot 2^{\lambda_1\lambda_2/m_0}\). There is no numerical precision assumption in choosing the modulus.

For affine smooth-point coverage use the derivative bound \(d\|f\|_1H^{d-1}\), with \(H=\max(B_1,B_2)\), in the same small prime bank. Enumerate each smooth leaf modulo the least \(p^j>8\lceil P'\rceil\) and apply the affine local calculation. To list the affine singular points choose one nonzero partial derivative. A constant partial gives an empty singular list. Otherwise intersect the derivative with \(f\) and check both partials. Primitive normalization, enumeration of affine residues, termination and deduplication are deterministic. This proves the second bound in the table. For equal sides \(B_1=B_2=B\) the affine scale is \(B^{1/d}\). If one bound is 1, the three slices in that coordinate are handled directly by univariate rational root listing. An identically zero slice forces the irreducible equation to be that line, in which case the full interval in the other coordinate is charged to the output.

The input for both bounds is a supplied irreducible equation and explicit boxes. In the original expected-time problem, the probability of acquiring suitable data jointly with a usable saved root still requires a separate argument. [Outstanding joint probability](interruption-recovery-and-joint-bound-status-2026-12-05.md#what-the-probability-work-still-needs)
