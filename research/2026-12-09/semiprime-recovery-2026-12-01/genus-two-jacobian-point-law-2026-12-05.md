# Affine point sums and congruence bounds for genus-two Jacobians

Take a smooth projective geometrically connected genus-two curve \(C/\mathbb F_q\) with a rational point \(P_0\). Write \(J=\operatorname{Jac}(C)(\mathbb F_q)\), \(m=|J|\), \(j(P)=[P-P_0]\), and let \(U\) be uniform on \(J\). For a nonempty subset \(A\subset C(\mathbb F_q)\), put \(n=|A|\) and let \(\mu\) be the image of uniform \(A\) by \(j\). A single mark admits an explicit coset bound. When \(A\) omits only boundedly many rational points, three independent marks give \(O(q^{-1/2})\) total variation error and five marks give \(O(q^{-1/2})\) *relative error at every Jacobian element*. This concerns the conditional point law on a fixed curve. A separate matrix calculation below gives a sufficient modular Frobenius estimate for bounding short scalar tests on a random curve.

## Exact fibers and cosets

Write \(\iota\) for the hyperelliptic involution, \(K_C\) for the canonical class, and \(\kappa=[K_C-2P_0]\). The symmetry is \(j(\iota P)=\kappa-j(P)\). If \(D\) is a degree-two class, Riemann–Roch gives \(h^0(D)=1+h^0(K_C-D)\), so its effective divisor is unique unless \(D=K_C\). Indeed a nontrivial degree-zero class has no nonzero section. Thus every value of \(j(P)+j(Q)\) except \(\kappa\) has at most two ordered representations, and the fiber at \(\kappa\) consists of the pairs \((P,\iota P)\). The identity
\[
 j(P)-j(Q)=[P+\iota Q-K_C]
\]
shows that the difference fiber at zero consists of the \(n\) diagonal pairs in \(A^2\). Each nonzero difference has at most two representations, related by \((P,Q)\mapsto(\iota Q,\iota P)\). [Milne, *Jacobian Varieties*, §§2 and 5](https://www.jmilne.org/math/xnotes/JVs.pdf)

For a subgroup \(H\le J\) and a coset \(x+H\), let \(t=|j(A)\cap(x+H)|\), using injectivity of \(j\). The \(t(t-1)\) ordered differences of distinct points all lie in \(H\setminus\{0\}\), so
\[
 t(t-1)\le2(|H|-1),\qquad
 \mu(x+H)\le\min\left(1,\frac{1+\sqrt{8|H|-7}}{2n}\right).
\tag{1}
\]
If \(2x-\kappa\notin H\), the reflection \(z\mapsto\kappa-z\) sends the coset to a disjoint coset. Then at most one of the two representations of each nonzero difference is in the chosen coset, improving \(t(t-1)\le |H|-1\). No restriction on the size of the subgroup or on the choice of \(A\) is needed for (1).

## Pointwise mixing on each fixed curve

In this section assume \(|C(\mathbb F_q)\setminus A|\le b\) for a fixed constant \(b\). The usual Weil bounds give \(n=q+O_b(\sqrt q)\) and \(m=q^2(1+O(q^{-1/2}))\). For the finite abelian Fourier transform \(\widehat\mu(\chi)=\sum_{x\in J}\mu(x)\chi(x)\), the unramified character-sum bound gives
\[
  \max_{\chi\ne 1}|\widehat\mu(\chi)|\le\frac{2\sqrt q+b}{n}\ll_b q^{-1/2}.
\tag{2}
\]
For this bound, the degree-one base point defines the geometric unramified class field with Galois group \(J\), and the Frobenius at \(P\) maps to \([P-P_0]\). A nontrivial character can be restricted to the quotient cut out by its kernel, where the character is faithful and still geometric and unramified. The complete rational-point sum is bounded by \((2g-2)\sqrt q=2\sqrt q\). Deleting the at most \(b\) points adds at most \(b\). This uses no conjectural zero-free input. [Kosters, Proposition 2.1 and Theorem 2.3](https://arxiv.org/pdf/1402.6579#page=4) · [Character sum and convolution precedent, §4 and Theorem 2](https://www.normalesup.org/~tibouchi/papers/welldistributed.pdf)

Let \(r(g)\) count the ordered differences in \(A^2\) equal to \(g\). Since \(r(0)=n\), \(r(g)\le2\) off zero, and \(\sum_g r(g)=n^2\), Parseval gives
\[
 \sum_\chi |\widehat\mu(\chi)|^4
    =\frac{m}{n^4}\sum_g r(g)^2
    \le\frac{m(3n^2-2n)}{n^4}=O_b(1).
\tag{3}
\]
Use (2) twice with (3) to bound \(\sum_{\chi\ne1}|\widehat\mu(\chi)|^6\ll_b q^{-1}\). Parseval and Cauchy–Schwarz bound \(d_{\mathrm{TV}}(\mu^{*3},U)\) by half the square root of this sum. Use (2) once with (3) instead to bound \(\sum_{\chi\ne1}|\widehat\mu(\chi)|^5\ll_b q^{-1/2}\). Fourier inversion gives the pointwise estimate
\[
  \sup_{x\in J}|m\mu^{*5}(x)-1|\ll_b q^{-1/2}.
\tag{4}
\]
This bound is uniform in the curve and in the choice of rational base point. It also holds for any larger fixed number of marks by convolution with another probability law. In particular any event determined by the sum and the fixed curve has its probability under uniform Jacobian sampling preserved to a factor \(1+O_b(q^{-1/2})\), even when that event is rare. It also applies after averaging over other randomness if the five marks have their stipulated independent law conditional on that randomness and on the curve. This comparison does not describe the distribution of the individual marks given their sum.

The five-mark result cannot in general be shortened to four for pointwise relative error tending to zero. For example, take \(A=C(\mathbb F_q)\), or an \(\iota\)-invariant subset satisfying the bounded-deletion condition. Write \(w\) for the number of fixed points of \(\iota\) in \(A\), which is at most six. Every nonzero difference fiber of size one arises from a fixed pair of the representation involution, namely \((P,\iota P)\) with \(P\ne\iota P\). All other nonempty nonzero fibers have size two. Hence there are exactly \(n-w\) singleton nonzero fibers, and
\[
   \sum_g r(g)^2=3n^2-3n+w.
\]
Since \(\mu^{*2}(x)=\mu^{*2}(2\kappa-x)\), we have \(\mu^{*4}(2\kappa)=\sum_x(\mu^{*2}(x))^2=\sum_g r(g)^2/n^4\). The ratio to the uniform mass thus tends to three. For three marks, take any nonfixed \(P\in A\). The degree-three linear system of \(K_C+P\) is exactly \(P+|K_C|\), since both section spaces have dimension two by Riemann–Roch and inclusion. The triples giving \(\kappa+j(P)\) consist of \(P\) and a hyperelliptic pair. Choosing the position of \(P\) and the ordered pair gives \(3n\) counts, with the three permutations of \((P,P,\iota P)\) each counted twice. Thus \(m\mu^{*3}(\kappa+j(P))=m(3n-3)/n^3\to3\), consistent with the total variation bound. For two marks the mass at \(\kappa\) is \(1/n\), and one mark is supported on only \(n\) elements.

## A finite symplectic bound and its conditional consequence

For \(d\ge2\) and a fixed unit multiplier \(a\bmod d\), choose \(F\) uniformly in the multiplier-\(a\) fiber of \(\operatorname{GSp}_4(\mathbb Z/d\mathbb Z)\). Then
\[
 \mathbb E|\ker(1-F)|=\tau(d),\qquad
 \Pr(d\mid\det(1-F))\le\frac{\tau(d)}{d}.
\tag{5}
\]
The fiber is a coset of the symplectic group. Over \(\mathbb Z/\ell^e\mathbb Z\), a primitive vector extends to a symplectic basis by choosing a partner pairing to one and completing their orthogonal complement. Every vector of exact order \(\ell^j\) is \(\ell^{e-j}\) times a primitive vector, so these vectors form one orbit. The Chinese remainder theorem gives one orbit for each exact additive order dividing \(d\), including the zero vector's orbit. A fixed representative of the multiplier coset preserves these orbit sets. For a given vector its probability of being fixed is the reciprocal of its orbit size, proving the expectation. Over each local ring the Smith exponents of \(1-F\), truncated at \(e\), sum to at least \(e\) when its determinant vanishes modulo \(\ell^e\). The kernel then has size at least \(\ell^e\). Applying this at every prime and using Markov's inequality proves (5). One can also subtract the always-fixed zero vector in each local expectation to bound the probability by \(\prod_{\ell^e\parallel d}e/(\ell^e-1)\).

Here is the exact additional arithmetic input that would extend the small-prime-support estimate to a random family of genus-two curves over \(\mathbb F_p\). Suppose, for some fixed \(A_0\ge0\), \(c>0\) and \(\rho>0\), the law of the curve satisfies uniformly for \(2\le d\le p^\rho\), \((d,p)=1\),
\[
   \Pr(d\mid m)\ll \frac{\tau(d)}d + d^{A_0}p^{-c} .
\tag{6}
\]
An effective Frobenius comparison to the matrix law in (5) with that error would suffice. Only moduli in the range of (6) occur below. This is a hypothesis on the curve law. The point-law and matrix arguments alone do not acquire it.

Let \(Q_p=(\log p)^{1/4}(\log\log p)^{3/4}\) and \(B=\exp(KQ_p)\) for a fixed \(K>0\). Write \(s\) for the largest \(B\)-smooth divisor of \(m\), and choose \(Y=p^\eta\) with \(0<\eta<\min(\rho/2,1/2,c/(2(A_0+1)))\). If \(s\ge Y\), accumulating its prime factors gives a divisor \(d\mid m\) with \(d\) smooth and \(Y\le d\le YB\). For large \(p\) this range fits (6) and is below \(p\). Summing the error terms in (6) gives \(O((YB)^{A_0+1}p^{-c})=O(p^{-c/2})\). The sum of the main terms is bounded by
\[
 \frac1Y\sum_{\substack{d\le YB\\ d\ B\text{-smooth}}}\tau(d)
    \le \frac{(YB)^\sigma}{Y}\prod_{\ell\le B,\ \ell\ \mathrm{prime}}(1-\ell^{-\sigma})^{-2}.
\]
Take \(u=\log p/\log B\) and \(\sigma=1-(\log u-\log\log u)/\log B\). As in the [fixed scalar support proof](curve-method-quarter-scale-scope-2026-12-05.md#upper-bound-for-a-prescribed-set-of-scalar-relations), the product has logarithm \(O(u)\). Thus the main-term sum is at most \(\exp[-(\eta-o(1))u\log u]\).

On the event \(s<Y\), consider any list of \(\exp(O(Q_p))\) linear relations, chosen using the curve but without observing independent uniform affine marks. Each relation has one nonzero coefficient with absolute value \(B\)-smooth. After fixing the other marks, its solutions for that mark lie in at most one coset of the kernel of multiplication by that coefficient. The kernel size is at most \(s\). Equation (1) gives a per-test bound \(O(\sqrt Y/p)\) since the number of affine points is \(\asymp p\) for such quintics. The union bound on these low-support orders is power-small in \(p\). Consequently under (6) the overall success probability is at most \(\exp[-\Omega((\log p)^{3/4}(\log\log p)^{1/4})]\). This is conditional on (6), concerns the stated relation tests, and supplies no all-input factoring estimate.

The literature check for an alternative pointwise bound on the entire fixed-order fiber did not acquire such a theorem. LPP's published result is a lower bound, and Howe's ordinary estimates cover specific endomorphism strata. The latter cannot be transferred by treating every endomorphism order as the minimal order. The modular estimate (6) provides a distinct sufficient condition, without claiming that either fiber bound has been proved in the needed full law. [LPP II, pp. 106–107](https://math.dartmouth.edu/~carlp/PDF/paper129.pdf#page=2) · [Howe, Theorems 1.1 and 1.3](https://arxiv.org/pdf/2005.14365)
