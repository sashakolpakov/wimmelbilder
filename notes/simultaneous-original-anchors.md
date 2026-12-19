# A square relation among simultaneous original anchors

Let \(N=pq\) have distinct odd prime factors, \(n=\operatorname{bitlength}(N)\), and \(1\le t=\operatorname{poly}(n)\). Sample independent uniform units \(h_i\) and publish \(R_i=h_i^2\bmod N\). Write \(\delta_N\) for the probability of a nonempty square relation among the \(t\) field elements below, over the public squares and any independent node-generation coins. For \(\delta_N>0\) the expected bit cost through a proper factor is \(\operatorname{poly}(n,t)/\delta_N\), using the supplied-element square-kernel reader under its stated analytic input. A consecutive-node example has \(\delta_N=0\). [Supplied square-kernel theorem](polynomial-number-field-square-kernel.md)

## Can one field realize \(t\) independent derivative conditions?

Let the integers \(a_1,\ldots,a_t\) be divisible by 96, of polynomial bit length, with pairwise differences invertible modulo \(N\). One choice is \(a_i=96i\). Preprocess the factors 2 and 3 and test differences by gcd. For consecutive nodes, trial division through \(96t\) also suffices. Put \(L(T)=\prod_i(T-a_i)\). Choose \(d=2\cdot3^k\) with \(3^k\ge t+1\) minimal. Thus \(2t<d\le6(t+1)\). Construct monic \(f_0=N^2+LH\) with \(H\) monic of degree \(d-t\).

* Modulo \(N\), require \(H(a_i)=R_i^{-1}/L'(a_i)\). Subtract the monomial \(T^{d-t}\) before interpolating the residual values in degree \(<t\).
* Modulo 32 take \(H=(D-N^2)/T^t\), where \(D(T)=((-T)^{d/2}+N)^2+T^{2t+1}\). Its integral quotient is monic of degree \(d-t\). Since \(L\equiv T^t\bmod32\), this gives \(f_0\equiv D\bmod32\).
* Modulo 3 take \(H=((T-1)^d-1)/T^t\) in \(\mathbb F_3[T]\). By Frobenius, \((T-1)^d=(T^{3^k}-1)^2\); also \(N^2\equiv1\bmod3\). Hence \(f_0\equiv(T-1)^d\bmod3\).

Below the leading coefficient take the least nonnegative CRT lifts modulo \(96N\). Add \(96Nc\) to the constant coefficient of \(H\), choosing \(c\in\{0,1,2\}\) so that \(f_0(1)\equiv3\bmod9\), since \(L(1)\equiv1\bmod3\) and \(v_3(96N)=1\).

Set \(U=2+\lVert f_0\rVert_1\), \(M=\lVert H\rVert_1 U^{d-t}\), \(C=1+M^2\), and \(f=f_0+288NC L^2\). This preserves \(f(a_i)=N^2\), \(f'(a_i)\equiv R_i^{-1}\pmod N\), monicity, and the congruences modulo 32 and 9. For \(|x|\ge U\), the positive leading term of \(f_0\) exceeds the sum of the absolute lower terms. For \(|x|\le U\), \(N^2+H(x)L(x)+288NC L(x)^2>0\) since \(H(x)^2\le M^2<4N^2\cdot288NC\). The polynomial \(f(T+1)\) is Eisenstein at 3. Hence \(K=\mathbb Q(\alpha)\), \(f(\alpha)=0\), is totally complex of degree \(d\). With \(b\) the maximum node bit length, \(\log U=O(n+t(b+1)+\log d)\) and \(\log C=O(d\log U+n+\log d)\); all operations have polynomial written cost.

## In which group do the atoms lie?

Let \(\gamma_i=a_i-\alpha\). Its norm is \(f(a_i)=N^2\). At each prime \(v=p,q\), Hensel factorization at the simple root \(a_i\bmod v\) gives one degree-one \(\mathbb Q_v\) branch with root reducing to \(a_i\). On all other branches \(\gamma_i\) is a unit. By the norm its valuation on the degree-one branch is \(v_v(N^2)=2\). Thus \((\gamma_i)\) is an ideal square in the maximal order, and \(K(\sqrt{\gamma_i})/K\) is unramified at odd finite places.

At every dyadic place \(\alpha\) is a unit since \(f(0)\) is odd. The congruence \(f\equiv D\bmod32\) yields
\[
 \left(\frac{(-\alpha)^{d/2}+N}{\alpha^t}\right)^2
       \equiv -\alpha\equiv\gamma_i\pmod {32}.
\]
This unit square lifts since \(v(32)>2v(2)\). There are no real places. By Artin reciprocity the everywhere-unramified quadratic Kummer classes form \(\operatorname{Hom}(A/2A,\mathbb F_2)\), where \(A=\mathrm{Cl}(\mathcal O_K)\), of dimension \(r_2=\dim_{\mathbb F_2} A[2]\). If \(r_2<t\), some nonempty \(S\) satisfies \(\prod_{i\in S}\gamma_i=y^2\) in \(K\). The reader on the \(t\) atoms detects every such dependence and returns a root of a basis product. [Artin reciprocity](https://www.jmilne.org/math/CourseNotes/CFT.pdf) · [Square-kernel input and output](polynomial-number-field-square-kernel.md)

## What does an arbitrary nonempty relation reveal?

Choose \(S,y\) by a public rule. For every \(j\in S\) put
\[
 W_j(T)=\frac{N^2-f(T)}{a_j-T},\qquad y'_j=\frac{Ny}{a_j-\alpha}.
\]
The integral polynomial satisfies \(W_j(a_j)=f'(a_j)\), and \((y'_j)^2=W_j(\alpha)\prod_{i\in S,\ i\ne j}\gamma_i\) is integral. Hence \(y'_j\) is integral. Write
\[
 T_j(X)=\operatorname{Tr}_{K/\mathbb Q}
      \left(y'_j\,\frac{f(X)}{X-\alpha}\right)\in\mathbb Z[X].
\]
Summing over embeddings gives \(T_j(\alpha)=f'(\alpha)y'_j\). Squaring gives a polynomial congruence modulo \(f\). Thus the public unit \(z_j=T_j(a_j)/f'(a_j)\bmod N\) satisfies
\[
 z_j^2=R_j^{-1}\prod_{i\in S,\ i\ne j}(a_i-a_j)\pmod N.
\]
All inverses are justified by the unit derivatives. The traces and evaluations have polynomial bit cost in the written field and reader output. [Integral specialization at a simple root](original-seed-square-anchor-source.md#4-positivity-ideal-certificates-and-legal-original-readout)

Put \(s=|S|\), \(V_S=\prod_{i<j,\ i,j\in S}(a_j-a_i)\). Each unordered pair contributes \(-(a_j-a_i)^2\) to the directed product. Hence
\[
 Z=\frac{\prod_{j\in S}h_jz_j}{V_S},\qquad
 Z^2=(-1)^{s(s-1)/2}\pmod N.
\]
Conditional on all public data, the \(h_j\) are independent and uniform on their four-element root fibers. Fixing all but one participating root makes \(Z\) uniform on the four roots of its sign. For positive sign, \(\gcd(Z-1,N)\) splits with probability \(1/2\). For negative sign keep \(Z\) until the next independent admission. Use the next root alone for positive sign; multiply the two roots for negative sign. This gives a uniform root of 1. Each fresh comparison consumes at most two admissions and the mean trial count through a factor is at most \(4/\delta_N\). Early sampling gcds can only shorten the search. [Lean signed-product identity](../formalization/Wimmelbilder/OriginalAnchorVandermonde.lean)

## Does an even relation up to a rational squareclass suffice?

Suppose a public computation supplies a nonempty even set \(S\), \(c\in\mathbb Q^\times\) and \(y\in K^\times\) with \(y^2=c\prod_{i\in S}\gamma_i\). At a simple degree-one branch of either \(p\) or \(q\), every \(\gamma_i\) has even valuation. Hence both \(v_p(c)\) and \(v_q(c)\) are even. In the reduced numerator and denominator of \(c\), repeatedly take a gcd with \(N\) and strip a full factor \(N\) when the gcd equals \(N\). A proper gcd finishes the factorization. Otherwise the common valuation is an even integer \(2e\); replacing \((c,y)\) by \((cN^{-2e},yN^{-e})\) makes \(c\) a unit in \(\mathbb Z_{(N)}=\{u/v:\gcd(v,N)=1\}\). This normalization takes polynomial work in the supplied coefficient length.

The modified \(y'_j=Ny/(a_j-\alpha)\) now has square \(cW_j(\alpha)\prod_{i\in S,\ i\ne j}\gamma_i\), integral over \(\mathbb Z_{(N)}\). Thus \(y'_j\) is integral there, and the trace coefficients used above lie in \(\mathbb Z_{(N)}\), where reduction modulo \(N\) is defined. Writing \(s=|S|\) gives
\[
 z_j^2=cR_j^{-1}\prod_{i\in S,\ i\ne j}(a_i-a_j),\qquad
 \left(\frac{\prod_{j\in S}h_jz_j}{c^{s/2}V_S}\right)^2=(-1)^{s(s-1)/2}\pmod N.
\]
Evenness makes \(c^{s/2}\) computable by integer powering. Conditional on the public certificate, the private roots retain their four-element fibers, so the same sign comparison applies. The scalar case requires acquisition of a certificate with some rational \(c\). The ordinary supplied-element square-kernel test on just the \(\gamma_i\) certifies \(c=1\). [Lean scalar cancellation](../formalization/Wimmelbilder/OriginalAnchorVandermonde.lean)

For a fixed even subset, the rational scalar can be acquired, or its
nonexistence proved, in unconditional polynomial bit time by computing
the quadratic subfields of \(K(\sqrt{\prod_{i\in S}\gamma_i})\).
For the four-anchor source this gives the broader fixed-product test
without the square-kernel reader's analytic input. For the canonical
four-anchor coefficient law, the probability of any nonempty rational
twist is at most \(\operatorname{poly}(n)/\sqrt N\) with \(O(n)\)-bit
nodes. Thus this particular source does not meet the desired
quasipolynomial admission rate.
[Canonical density theorem](canonical-four-anchor-twist-density.md)
[Rational-twist decision and extraction](rational-twist-admission.md)

## Can a local character exclude every relation?

The Eisenstein prime above 3 has residue field \(\mathbb F_3\) and \(\alpha\equiv1\), so every \(\gamma_i\) reduces to \(-1\). A square relation therefore has even weight. For a prime \(p\mid N\), define \(A_p\) over \(\mathbb F_2\) with zero diagonal and entry \([(\frac{a_i-a_j}{p})=-1]\) in row \(j\), column \(i\ne j\). A relation vector \(e\) satisfies \(A_p e=0\). At a nonparticipating node reduce the original square on its simple degree-one branch. At a participating node reduce the modified square and use that \(R_j^{-1}\) is a square. The same holds at \(q\).

Take \(N=839\cdot853=715667\) and \(t=8\) consecutive nodes. Both factors exceed the optional trial bound \(96t=768\). At \(p=839\), \(-1\) is a nonsquare and \(2,3,5,7\) are squares by quadratic reciprocity. Thus every \(96k\) with \(1\le k\le7\) is a square. The matrix \(A_p\) has ones precisely below the diagonal; its kernel consists of zero and the last singleton. Even weight excludes that singleton. Consequently every field produced by these nodes has \(r_2\ge8\) and \(\delta_N=0\) for this input.

## Can four public nodes pass both hidden-prime tests by construction?

For \(t=4\) the following law gives explicit square roots of every full-set product \(\prod_{j\ne i}(a_j-a_i)\bmod N\). The full set has even cardinality, so it passes the prime above 3 as well. The construction uses the favorable-class estimate in the one-or-two-prime sampler. [Favorable-class estimate and complete trial cost](two-prime-target-record-source.md)

First acquire \(u^2+v^2=-1\bmod N\). Set \(M_0=4N\) and choose \(a\equiv-1\bmod N,\ a\equiv1\bmod4\). In the sampler's one-prime branch the desired prime is \(1\bmod4\). In the two-prime branch additionally require the first prime to equal \(1\bmod4\), so the second does too. If the target class is unfavorable for an exceptional real character \(\chi\), restrict the first prime to the classes with \(\chi=-1\) and the mod-four character \(+1\). These occupy one quarter of the unit classes since \(\chi\) is nonprincipal and differs from the mod-four character. Indeed the latter's Dirichlet \(L\)-function is strictly positive for real \(s>0\) by its alternating series, and its omitted Euler factors at primes dividing \(N\) are positive there. Summing the favorable-class bound over that quarter reduces the first-prime lower bound in the source by at most two. The second class is then favorable. Thus the modified algorithm succeeds with probability \(\gg 1/\log^2 M_0\) per trial. Every returned prime has \(O(\log N)\) bits. Represent each as the sum of two squares by obtaining a root of \(-1\) using a random quadratic nonresidue and taking a Gaussian Euclidean gcd with the prime. Multiplying the one or two Gaussian integers yields a norm congruent to \(-1\bmod N\).

Test the coordinates \(u,v\) by gcd. A proper gcd is a factor. If either coordinate vanishes modulo \(N\), the other is a unit and multiplication by \((3+4i)/5\) makes both coordinates units after preprocessing 2, 3 and 5. Work now over \(B=\mathbb Z/N\). The vectors
\[
 x_0=(1,0,u,v),\qquad y=(0,1,-v,u)
\]
span a totally isotropic plane for the dot product. All two-column determinants are units. Put \(x=x_0+ky\), scanning \(k=0,\ldots,6\) until every coordinate is a unit. At either prime divisor of \(N\) at most three residues are forbidden; trial division handles all primes through 7. Hence at least one \(k\) works. Set \(b_i=y_i/x_i\); their differences are units by the minors. Writing \(P(T)=\prod_{i=1}^4(T-b_i)\), isotropy gives \(\sum_i x_i^2 b_i^j=0\) for \(j=0,1,2\). Lagrange interpolation of \(1,T,T^2\) gives the same three equations for \(1/P'(b_i)\). Their coefficient matrix contains an invertible three-column Vandermonde, so its kernel is a free line. Thus \(c=x_i^2P'(b_i)\) is a common unit. Set \(a_i=-cb_i\bmod N\) and choose the simultaneous lift \(a_i\equiv0\bmod96\) of \(O(n)\) bits. Directly,
\[
 \prod_{j\ne i}(a_j-a_i)=c^3 P'(b_i)=\left(c^2/x_i\right)^2\pmod N.
\]
This proves membership in the kernels of \(A_p,A_q\) for the vector \((1,1,1,1)\) at every fixed input. Dependence of the four *global* Kummer classes remains a separate field equation. Other node laws have their own local probabilities. [Local admission for multiple anchors](multi-anchor-local-admission.md)

For example, enforcing a global relation by \(f=Y^2-L Z^2\) gives \(Y(a_i)=\pm N\) and \(f'(a_i)=-L'(a_i)Z(a_i)^2\bmod N\). For the four nodes above, \(-L'(a_i)\) has a known square root. Thus supplying \(Z(a_i)\) for a prescribed derivative \(R_i^{-1}\) gives a root of \(R_i^{-1}\) modulo the original input. This identifies the additional modular equation in that parametrization.

For general \(t\), a sufficient dimension bound uses the quotient of
\(A/2A\) by the classes of the dyadic prime ideals, since the associated
characters split at every dyadic prime. Dimension below \(t\) suffices
on an individual field. For the canonical four-anchor law, the density
theorem above rules out the desired acquisition rate; a deliberate
alternative coefficient law needs a separate estimate. The field,
valuation and probability arguments are ordinary proofs. Lean proves
the finite signed-product and normalized-root identities.

For four anchors, the [elliptic norm equation](elliptic-global-admission.md)
and [bounded multiplier enumeration](bounded-multiplier-exceptional-values.md)
make deliberate global admission more explicit. The
[uniform positivity-coefficient bound](positivity-family-twist-density.md)
prices fresh uniform coefficient windows. The
[compositional construction audit](compositional-anchor-source.md)
records the derivative restrictions imposed by quadratic composition.
These ordinary proofs do not strengthen the Lean statement into a
general acquisition-rate theorem.
