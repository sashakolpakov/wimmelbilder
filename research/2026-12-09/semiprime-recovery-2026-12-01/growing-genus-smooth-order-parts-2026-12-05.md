# Large smooth parts of random hyperelliptic Jacobian orders

Let \(p\) be a sufficiently large odd prime and put \(L=\log p\) and \(Q_p=L^{1/4}(\log L)^{3/4}\). Fix \(K>0\). For
\[
        1\le g\le \sqrt L/\log L,\qquad B=\exp(KQ_p),\qquad D=p^{1/(16g)},
\]
sample \(f\) uniformly among squarefree polynomials of degree \(2g+1\) over \(\mathbb F_p\), either with fixed nonzero leading coefficient or with every nonzero leading coefficient allowed. Write \(C_f\) for the curve \(y^2=f(x)\) including its point at infinity, \(J_f\) for its Jacobian, and \(S_B(m)\) for the largest divisor of the integer \(m\) supported on primes at most \(B\). Then
\[
 \Pr\bigl(S_B(\#J_f(\mathbb F_p))\ge D\bigr)
    \le \exp\left[-\Omega_K\!\left(\frac{L^{3/4}(\log L)^{1/4}}{g}\right)\right].       \tag{1}
\]
It holds also for the polynomial law weighted by the number of affine rational points. In this range the exponent on the right divided by \(Q_p\) grows at least on the order of \(\sqrt{\log L}\). The estimate applies to the entire smooth part, including its dyadic portion.

## Integral monodromy and the number of torsion-vector orbits

Write \(n=2g+1\) and split the coefficients into \(f=a(h(x)+t)\), where \(a\ne0\) and \(h\) is monic of degree \(n\) with zero constant term. A Morse \(h\) has distinct critical points and distinct critical values. Its good parameter line is \(\mathbb P^1\) minus the \(2g\) negative critical values and infinity. The twist by \(a\) leaves geometric monodromy unchanged.

Over \(\mathbb C\), the open set of Morse \(h\) is path connected. The punctures move along a path in this set without collision. Local isotopies of the punctured parameter lines and the corresponding homotopy of root configurations show that the braid images are conjugate. For \(h=x^n-nx\), use base parameter zero. For every \((n-1)\)-st root of unity \(\omega\), the roots on the radial segment from zero to \(n^{1/(n-1)}\omega\) coalesce at \(\omega\) as the parameter approaches \((n-1)\omega\) along that ray. In fact on this ray the equation is \(s^n-ns+r=0\) with \(0\le r\le n-1\). It has just the two positive branches on the segment for \(0<r<n-1\), since its derivative changes sign at \(s=1\). These segments form an embedded spanning tree at the base, and its half twists generate \(B_n\). The odd-strand braid image on integral homology contains the principal level-two subgroup \(\Gamma(2)\subseteq\operatorname{Sp}_{2g}(\mathbb Z)\). This follows from A’Campo's pure braid theorem. [Banerjee–Salter, proof of Lemma 4.5](https://nsalter.science.nd.edu/research/CImonodromy.pdf#page=18) · [A’Campo, Théorème 1](https://www.e-periodica.ch/cntmng?pid=com-001%3A1979%3A54%3A%3A28#page=3) · [Brendle–Margalit–Putman, the odd-strand statement](https://link.springer.com/article/10.1007/s00222-014-0537-9)

The action on \(J_f[2]\) identifies with permutations of the even subsets of the \(n\) finite branches \(W_i\). The corresponding divisor class of a subset \(I\) is \(\sum_{i\in I}[W_i-\infty]\), which is killed by two. The sum over all branches is principal by the divisor of \(y\). A nonempty even subset has size at most \(2g\) and cannot give a principal divisor. A function of pole order at most \(2g\) with no other pole is a polynomial in \(x\), by the affine coordinate ring and the pole orders \(2\) and \(2g+1\) of \(x,y\). Its orders at the branch points are even. This proves injectivity on the even subsets by symmetric difference, and their number \(2^{2g}\) proves surjectivity. Thus the full braid image has \(g\) nonzero parity orbits, one per positive even cardinality up to \(2g\).

To pass to a general level, use integral symplectic transvections \(x\mapsto x+t\langle v,x\rangle v\) with even \(t\), all lying in \(\Gamma(2)\). At an odd prime power, any primitive vectors \(x,y\) can be joined by taking \(z\) outside the two hyperplanes of vectors pairing to zero with \(x\) or \(y\) modulo that prime. The transvection along \(z-x\), with parameter \(\langle z-x,x\rangle^{-1}\) at that prime power, sends \(x\) to \(z\). The transvection along \(y-z\) sends \(z\) to \(y\) by the same formula. At \(2^a\), primitive vectors of the same parity can be joined by matching bits successively. For a correction from modulo \(2^j\) to modulo \(2^{j+1}\) with \(j\ge1\), transvections of parameter \(2^j\) add all first-order corrections in the span of \(v\) satisfying \(\langle v,x\rangle=1\) modulo two. This affine hyperplane spans the full binary space. Products add their corrections modulo \(2^{j+1}\). Chinese remaindering of the parameters makes each local operation trivial on the other primary parts and still even. Nonprimitive vectors of additive order \(s\) are \(d/s\) times primitive vectors modulo \(s\), which reduces to the same argument.

Write \(d=2^a d_o\) with \(d_o\) odd. The full image has exactly
\[
                     R_g(d)=(1+ga)\tau(d_o)\le(g+1)\tau(d)               \tag{2}
\]
orbits on \((\mathbb Z/d)^{2g}\). The odd part has one orbit per additive order. At each nontrivial dyadic order there are the \(g\) divided-vector parity orbits. A braid can first match the divided-vector parity in its orbit and then the level-two operations match the remaining coordinates. The orders and divided-vector parity cardinality are invariants, which proves the reverse bound as well.

## Specialization at torsion level \(d\)

Assume \(p>2g+1\). For a Morse polynomial over \(\mathbb F_p\) lift its coefficients to integers. Its deleted finite parameters remain disjoint sections over a strict henselization above \(p\), by Hensel lifting, and are disjoint from infinity. On the complement the smooth relative curve gives its relative Jacobian and \(d\)-torsion. Assume every prime \(\ell\mid d\) satisfies \(\ell^{2g}<p\). Then
\[
 |\operatorname{Sp}_{2g}(\mathbb Z/\ell^b)|
   =\ell^{(b-1)g(2g+1)+g^2}\prod_{i=1}^g(\ell^{2i}-1)
\]
is prime to \(p\). The field order counts symplectic bases. Each successive lift has kernel of size \(\ell^{g(2g+1)}\), from symmetric matrices after multiplying the infinitesimal transformation by the symplectic form. The lifting equation is solvable also at two since every alternating matrix is \(M-M^{\mathsf T}\) for a suitable \(M\). The formula and Chinese remaindering give a prime-to-\(p\) group even when the crude bound \(d^{4g^2}\) exceeds \(p\).

Trivialize the finite roots of unity of order \(d\) over the strict henselian trait. The symplectic frame torsor of the relative \(d\)-torsion now has structure group of this prime-to-\(p\) order. The prime-to-characteristic specialization isomorphism identifies the compatible geometric images on the two parameter lines. It justifies counting components by (2) and ensures tame ramification for their compactifications. [SGA 1, Exposé XIII, §§2.8, 2.10 and Corollaire 2.12](https://arxiv.org/pdf/math/0206203#page=307)

The torsion-vector cover has total degree \(d^{2g}\). For a component of degree \(n_i\), tame Riemann–Hurwitz with \(2g+1\) deleted points gives \(2g_i\le(2g-1)(n_i-1)\), where \(g_i\) is its compactification genus. Only Frobenius-stable components can contain rational points on the cover. Apply the Weil bound to each of those and divide by the number of good parameters, at least \(p-2g\). This gives, in each Morse pencil,
\[
 \mathbb E_t|J_f(\mathbb F_p)[d]|
 \le \frac{R_g(d)(p+1)+(2g-1)d^{2g}\sqrt p}{p-2g}.
\]
If \(d\mid\#J_f(\mathbb F_p)\), then \(|J_f(\mathbb F_p)[d]|\ge d\). In each primary cyclic decomposition, truncating its cyclic exponents at \(v_\ell(d)\) leaves exponent sum at least \(v_\ell(d)\) when the order is divisible by that power. Consequently, in the stated range,
\[
 \Pr_t(d\mid\#J_f(\mathbb F_p))
   \ll \frac{(g+1)\tau(d)}{d}+\frac{g\,d^{2g-1}}{\sqrt p}.                \tag{3}
\]
The constants here are absolute.

The bad pencil fraction contributes \(O(g^2/p)\) only once to a union event. The discriminant in \(t\) of \(\operatorname{disc}_x(h(x)+t)\) is a polynomial of degree \(O(g^2)\) in the coefficients of \(h\), by the two resultant determinant sizes and the nonzero constant leading coefficient in \(t\). It is a nonzero polynomial because \(x^n-nx\) remains Morse for \(p>n\). The polynomial zero bound over \(\mathbb F_p\) gives the claimed fraction. Conditioning on squarefreeness changes it by a bounded factor, because each Morse pencil is good on at least \(p-2g\) parameters.

## Smooth parts and independent affine marks

If the smooth part is at least \(D\), take successive prime factors with multiplicity until their product first reaches \(D\). The resulting \(B\)-smooth divisor lies in \([D,DB]\). Uniformly in the asserted range, \(DB\le p^{1/(8g)}\) for all sufficiently large \(p\), so every prime in every such divisor obeys the specialization condition. Summing the errors in (3) over the entire numerical interval costs \(O(g(DB)^{2g}/\sqrt p)=O(gp^{-1/4})\), in addition to the one bad-pencil fraction.

The first terms in (3) are estimated over *all* smooth divisors at least \(D\). Set \(\delta=(\log L)/(8\log B)\). Rankin's bound gives
\[
 \sum_{\substack{d\ge D\\P^+(d)\le B}}\frac{\tau(d)}d
    \le D^{-\delta}\prod_{\ell\le B\ {\rm prime}}(1-\ell^{-1+\delta})^{-2}.
\]
The logarithm of the product is \(O(L^{1/8}\log L)\), by \(B^\delta=L^{1/8}\), the harmonic sum over primes and the bounded higher prime powers for \(\delta<1/4\). On the other hand
\[
    \delta\log D=\frac{L^{3/4}(\log L)^{1/4}}{128Kg}.
\]
This absorbs the Euler product and the prefactor in (3), uniformly up to \(g=\sqrt L/\log L\). It dominates \(Q_p\) by the stated factor. Combining the three estimates proves (1). The Hasse–Weil lower bound \((\sqrt p-1)^{2g}\) for the order exceeds \(D\) throughout this range, so (1) also bounds the probability of a fully \(B\)-smooth order. Weighting by affine point count changes the probability by a factor at most \((p+2g\sqrt p)/(p-2g\sqrt p)\) and preserves the estimate.

For a conditional uniform affine mark \(P\), the map \(P\mapsto[P-\infty]\) is injective for \(g\ge1\). Equality for distinct points would produce a function of degree one on the curve. In a requested linear relation among independent conditional uniform affine marks, fix all but one mark whose coefficient is nonzero and \(B\)-smooth in absolute value. That mark's solutions in the Jacobian form an empty set or a coset of a kernel of size at most \(S_B(\#J_f(\mathbb F_p))\). On the complement of (1) its chance is at most \(D/(p-2g\sqrt p)\). Even a list of \(\exp(O(Q_p))\) such relations keeps the same upper bound scale as (1), provided the list is fixed conditional on the curve independently of the marks. This proof is about the named finite-field law and specified tests. It makes no assertion about other ways of selecting curves or relations.

The genus-two special case at smaller numerical level is in the [previous pencil count](genus-two-moderate-torsion-count-2026-12-05.md). Realization of prescribed group orders for unrestricted polarized abelian varieties provides no lower probability for the present family. Indeed even at fixed genus greater than six the fraction of ambient isogeny classes that contain a hyperelliptic Jacobian tends to zero as the field grows. [Van Bommel et al., Theorem 1.1](https://link.springer.com/article/10.1007/s00208-024-03084-4) · [Costa et al., Remark 3.4](https://arxiv.org/pdf/2002.02067#page=8)

No root or matching witness is acquired here. The original joint matching and saved-root incidence and the all-input \(L_N[1/4]\) bound remain open.
