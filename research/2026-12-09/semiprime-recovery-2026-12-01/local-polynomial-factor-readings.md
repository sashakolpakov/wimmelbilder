# A polynomial reading can carry an unsplit local factor

Let \(N=pq\) be squarefree and let \(U\) be a public monic polynomial of fixed degree \(h\). Suppose a primitive irreducible integer polynomial \(f\) of fixed degree \(k\) has a gcd with \(U\) of degree at least \(s>0\) at an unknown prime \(\ell\mid N,\ \ell\ge N^\beta\). If the gcd degrees at \(p,q\) differ and \(M(f)\le N^\gamma\) with fixed
\[
                      \gamma<\frac{s^2\beta^2}{2kh},
\]
there is a polynomial-bit factorization algorithm given \(N,U\) alone and these fixed parameters. In particular a common irreducible residual quadratic carries the same weight as two distinct common scalar roots. The [scalar version](short-polynomial-relations-at-one-prime.md) is the case where the individual exposures are supplied.

Use the polynomials \(N^{(m-\lfloor j/h\rfloor)_+}U^{\lfloor j/h\rfloor}T^{j\bmod h}\) for \(0\le j\le d,\ d\ge hm\). Their triangular coefficient basis has determinant \(N^{hm(m+1)/2}\). Reduce the coefficients of \(U\) modulo \(N\) before forming this basis. The height range makes the leading coefficient of \(f\) an \(\ell\)-unit.

Here is a local proof allowing repeated residual factors. Over \(\mathbb Z_\ell[T]/(f)\), use the monic normalization and let \(C\) be multiplication by \(U\) in the power basis. The reduction of \(C\) has nullity equal to the residual gcd degree. Integral invertible row operations make at least \(s\) rows of \(C\) zero modulo \(\ell\). The same row operations on \(\ell I+ZC\) make those rows divisible by \(\ell\), so every coefficient of its determinant is divisible by \(\ell^s\). In the splitting field of \(f\), this determinant is \(\prod_\alpha(\ell+Z U(\alpha))\), over roots with multiplicity. The minimum coefficient valuation of a product is the sum of the minimum coefficient valuations of its factors (Gauss's lemma). Therefore
\[
          \sum_\alpha\min(1,v_\ell(U(\alpha)))\ge s .
\]
Every lattice polynomial \(P\) has \(v_\ell(P(\alpha))\ge m\min(1,v_\ell(U(\alpha)))\). It follows that \(\ell^{sm}\mid\operatorname{Res}(f,P)\). The [same LLL and archimedean estimate](short-polynomial-relations-at-one-prime.md) forces this resultant to vanish when
\[
 M(f)^d[\sqrt{d+1}\,2^{d/4}]^k
         N^{khm(m+1)/(2(d+1))}<N^{s\beta m}.
\]
Optimize with \(m/d\) approaching \(s\beta/(kh)\); this respects \(hm\le d\). Factor the resulting \(P\) over \(\mathbb Q\). For each primitive irreducible factor first test its leading coefficient against \(N\); for the desired factor it is a unit at \(\ell\), so any nonunit exposes the other prime. Otherwise compute its principal subresultant coefficients with \(U\). Over each residue field, the first nonzero principal subresultant has index equal to the local gcd degree, including degree zero. A coefficient at the smaller index exposes a proper divisor. Equivalently compute polynomial Euclidean gcds modulo \(N\), testing every prospective leading pivot by scalar gcd: a run using only unit pivots would specialize to the same degrees and termination at both primes. This extraction covers the case where both ordinary resultants vanish modulo \(p\) and \(q\).

## Testing the norm-one quadratic

The torus quadratic \(U_a=T^2-aT+1\) can be written down from a public trace \(a\), with no modular root computation. Full quadratic overlap with an irreducible short cubic cannot occur in the stated height range. For \(f=AT^3+BT^2+CT+D\), take \(A,D\ne0\bmod\ell\), as holds for large \(\ell\) at the promised height. The third root would be \(-D/A\bmod\ell\), by the product of roots. Substituting into \(f\) gives
\[
                   \ell\mid A^2-AC+BD-D^2 .
\]
The absolute value of the integer is at most \(8M(f)^2\) by the coefficient bounds. In the strict balanced threshold for this cubic it must vanish. This would make \(-D/A\) an actual rational root.

More generally full overlap of \(U_a\) with \(f\) forces at least a degree-two common divisor of \(f\) and its reciprocal \(f^*=T^kf(1/T)\) modulo \(\ell\), since \(U_a\) is reciprocal. For \(k\ge2\), both end coefficients are units at \(\ell\) at the applicable height. The two common degrees give \(\ell^2\mid\operatorname{Res}(f,f^*)\) by rank deficiency in the resultant matrix. The root product bound gives \(|\operatorname{Res}(f,f^*)|\le 2^{k^2}M(f)^{2k}\), which is below \(\ell^2\) for fixed \(\gamma<\beta^2/k\) and large \(N\). Hence \(f\) is globally reciprocal up to sign. A primitive irreducible polynomial of degree greater than one of this kind has even degree, is reciprocal with plus sign, and is of the form \(T^{k/2}g(T+T^{-1})\) for integral \(g\). Pairing reciprocal roots shows \(M(g)\le 2^{k/2}M(f)\). Now \(U_a\mid f\bmod\ell\) precisely when \(g(a)=0\bmod\ell\). A proper non-full overlap at the other prime is impossible for this form, because reducing \(f\) modulo \(U_a\) gives the unit \(T^{k/2}\) times \(g(a)\) in the quotient. The single-trace height exponent for degree \(k/2\) is already \(\beta^2/k\).

For the particular choice \(a=2+u^2\) with \(u\) a uniform unit, one fixed nonzero degree-\(k\) polynomial modulo \(\ell\) permits at most \(k\) traces having any common root with \(U_a\). A nonzero root \(\alpha\) requires \(a=\alpha+\alpha^{-1}\); each trace has at most two preimages \(u\). Thus the unconditional mass under the unit draw of any such overlap with a primitive degree-\(k\) polynomial of Mahler measure at most \(B\) is \(O_k((1+B)^{k+1}/\ell)\), by counting its coefficients. Direct raw-draw factor exits are separate. A public polynomial with a more suitable local factor law is still required for a general factoring bound.
