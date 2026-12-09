# Paired anchors in the norm-two family: what the involution actually supplies

Date: 6 December 2026. Status: finite algebra and a separate forward sampling law. This is not a new complete factoring source or an admission estimate.

The question was whether pairing the anchors of the calibrated norm-two family forces a useful square relation. The answer below is exact under a stated nonsquare hypothesis: it transfers the existence question to the lower-degree field. A completed circle sampler supplies the paired modular labels with retained root fibers, but this is not a lower bound for the field's square kernel.

## 1. The fields and the finite kernel statement

Let k >= 1, let b_1,...,b_k be distinct positive even integers, and let w be a positive integer. Define

    H(X) = product_i (X^2 - b_i^2),
    f(X) = 2 + H(X)^2 (X^2 + 2w),
    g(Y) = 2 + product_i (Y - b_i^2)^2 (Y + 2w).

Thus f(X)=g(X^2). Both polynomials are monic. The coefficients below the leading coefficient of H are divisible by four. All nonleading coefficients of f are even, and f(0) is 2 modulo 4. Eisenstein at two proves that f is irreducible of degree 4k+2. If g were reducible over Q, substitution Y=X^2 would factor f. Thus g is irreducible of degree 2k+1.

Set K=Q(theta), f(theta)=0, eta=theta^2, and F=Q(eta). Then K=F(sqrt(eta)) is genuinely quadratic, with involution theta -> -theta. No field construction or maximal-order algorithm is used by these identities.

The real-root description is also explicit. Write J(Y)=product_i(Y-b_i^2). For Y >= -2w, g(Y) is positive. For Y < -2w,

    g'(Y) = J(Y)^2 [1 + 2(Y+2w) sum_i 1/(Y-b_i^2)] > 0.

Here each denominator and Y+2w are negative. Since g tends to minus infinity as Y tends to minus infinity and g(-2w)=2, it has exactly one real root, lying below -2w. Hence F has signature (1,k). Also f is positive on the real line, so K has signature (0,2k+1).

Put

    xi_i^- = theta-b_i,     xi_i^+ = theta+b_i,
    P_i = eta-b_i^2,
    A = 1 + w H(0)^2.

All these atoms are nonzero. Assume for the remainder of this section that A is not a square in Q. Let V_F be the binary square-product kernel of the k atoms P_i in F. Let V_K be the binary square-product kernel of the 2k atoms xi_i^-,xi_i^+ in K. The exact claim is

    dim V_F <= dim V_K <= 2 dim V_F.

In particular, V_K is nonzero if and only if V_F is nonzero.

To prove this, take a binary word in V_K with exponent vectors a,b, and let c=a XOR b. The relative norm of either xi_i^- or xi_i^+ is -P_i. Removing the evident even powers gives

    N_{K/F}(word) = (-1)^{|c|} product_i P_i^{c_i} times a square in F.

A square in K has square relative norm. Moreover

    N_{F/Q}(P_i) = -g(b_i^2) = -2,

because deg(g) is odd. The rational norm of the displayed normalized relative norm is 2^{|c|}. It can be a rational square only when |c| is even. The sign is then positive, so c belongs to V_F. This defines a linear map V_K -> V_F.

The kernel of that map has a=b. Its word is exactly P_J=product_{i in J} P_i for a subset J. For any a0 in F*, the elementary quadratic-extension criterion says that a0 is square in F(sqrt(eta)) if and only if a0 or eta*a0 is square in F. Indeed, writing a proposed root u+v sqrt(eta), its cross coefficient is 2uv; characteristic zero forces u=0 or v=0. Multiplying or dividing by eta gives the same squareclass criterion.

The twisted possibility cannot occur here. Since

    N_{F/Q}(eta) = -g(0) = -2A,

we have

    N_{F/Q}(eta P_J) = (-1)^{|J|+1} 2^{|J|+1} A.

For even |J| this is negative. For odd |J| the power of two is a rational square, and A is nonsquare. In either case it is not a rational square. Consequently ker(V_K -> V_F) is exactly the diagonal copy of V_F. Rank-nullity gives the upper bound, and the diagonal inclusion gives the lower bound. This includes the empty word correctly; it introduces no extra relation.

This argument specializes the scalar test in the completed quadratic-tower square-kernel note. It is not a new square-kernel algorithm. The nonsquare-A hypothesis is essential to the argument: its failure is not excluded or priced by this statement.

## 2. The available paired-label law and its transcript

This is a separate sampling observation, obtained from Sections 1-2 of the completed cycle-conic source. Fix N=pq with distinct primes p,q >= 13. Sample a private unit-coordinate point (h,a) uniformly on h^2+a^2=1 modulo N, using that note's rational parametrization and rejection rules. Before publishing any of its old labels, set

    x=h+a,   y=h-a,   b=-2ha.

Keep x and y only when both are units; each failed gcd can instead return a proper factor. Publish only b and public functions of b. Then

    x^2=1-b,   y^2=1+b,   x^2+y^2=2.

The inverse linear change is h=(x+y)/2, a=(x-y)/2. Since ha=-b/2, unit b ensures that the recovered h and a are units. Thus this change is a bijection between the accepted circle points and the paired roots over

    S_N = {b in (Z/NZ)^*: 1-b and 1+b are unit squares}.

For each b in S_N, all sixteen root pairs (x,y) occur with equal mass. Thus b is uniform on S_N, and independent row retries give independent copies of this actual restricted law.

For clarity, the acquisition cost remains constant per row. At a prime ell >= 13, the original unit-coordinate circle has ell-4-chi_ell(-1) points. Requiring x and y to be units excludes the disjoint cases h=a and h=-a, a total of 2(1+chi_ell(2)) points. The retained count is therefore

    ell - 6 - chi_ell(-1) - 2 chi_ell(2) >= ell-9.

The rational parametrization is a bijection on this subset. A raw uniform parameter passes at both primes with probability at least (4/13)^2. Ordinary independent retries consequently cost polynomial expected work per row. This is the reject-all reference law; returning a verified proper factor is an additional earlier success, not a reason to condition the reference distribution incorrectly.

Set P=(xy)^2=1-b^2. For each attained P, its unit b-preimages are exactly the four CRT square roots of 1-P; local negation preserves membership in S_N. Consequently P is uniform on its actual image C_N={1-b^2:b in S_N}. It is not asserted to be uniform on all QR_N. Conditional on b, the saved product xy is uniform on all four roots of P.

The transcript restriction matters. The old label h^2 would disclose

    xy = h^2-a^2 = 2h^2-1.

Publishing it would consume precisely this product-root direction. Neither the old circle label nor the old cross-products are part of the new paired-label transcript. This is a use of the completed private point sampler before its publication step, not a modification of a previously published transcript.

## 3. What this does not prove

Lifting the public b-values to even integer anchors does not by itself prove a complete field-source theorem. The modular root condition, unit derivative, distinct-anchor gates, choice of w, written costs, and any subsequent selection still require their own joint accounting. In particular this note supplies no probability that A is nonsquare or that V_F is nonzero under any such complete source.

Even when all those preparation conditions are available, the finite theorem says that anchor pairing does not force a relation independently of the lower-degree kernel. The projected mark distribution is the stated C_N law; a success estimate for another source cannot be substituted for it. The statement neither upper-bounds factor exits nor gives a general factoring lower bound. There is no claim of an exponent improvement or of a completed L_N[1/4] algorithm.

ROOT derived the finite candidate and kernel argument. The shared-field agent checked the entire algebra independently of the source-law work, and the expected-lattice agent checked the existing forward circle law and identified the disclosure issue. ROOT then read the three completed provenance notes and checked the signs, count and inverse maps. This is ordinary mathematics, not formal verification.

Completed provenance inputs (relative to /Users/sasha/rumor):

- wimmelbilder/notes/quadratic-tower-square-kernel.md; SHA-256 bb38cd7eea63d5a365ba1bdc65a0115cd90afca2d8cf1bb665fbea218de6a9ff.

- wimmelbilder/notes/compositional-anchor-source.md; SHA-256 baa46914461b76c17a50bf56360ff65b21335956b57aa8ca64bfcea491460a53.

- wimmelbilder/notes/cycle-conic-known-root-source.md; SHA-256 15d721f78ef528524390106dec03e13c52769e3f3dfd80e29b12cd996f81dd0f.

No source or factoring instance, numerical experiment, build, Git operation, C optimization, or historical stopped-task access was used.
