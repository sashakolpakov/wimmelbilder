# The exceptional square-A kernel in the paired norm-two family

Date: 2026-12-06. Status: ordinary finite algebra; no new source, sampler, extractor, incidence estimate, or factoring exponent.

## 1. Scope and completed provenance

The predecessor, paired-norm-two-involution-audit-2026-12-06.md, proves a kernel comparison under a nonsquare-A hypothesis and separately records an existing forward paired-label law. This note removes that hypothesis from the finite comparison and gives an exact cubic criterion for one pair. It does not extend or complete the source law.

The scalar test used below is already proved in §4 of quadratic-tower-square-kernel.md. The completed pair-norm-completion.md was read for provenance concerning literal norm certificates; it concerns a different polynomial source and a stronger certificate ansatz. No source, incidence, denominator gate, or necessity claim from that note is imported here.

ROOT proposed the augmented-list extension. The shared-field agent derived and checked the kernel sequence, cubic coordinate and trace criteria, and parity corollary; ROOT independently checked the parity and trace calculations. This is ordinary mathematics, not formal verification or a new computation theorem.

Exact completed input pins, relative to /Users/sasha/rumor:

| Input | SHA-256 |
|---|---|
| semiprime-recovery-2026-12-01/paired-norm-two-involution-audit-2026-12-06.md | 87e21505b7fd2ed4fe49e68dbbf9a551c851f1cd9ff0492e10fd149ee05d2898 |
| wimmelbilder/notes/quadratic-tower-square-kernel.md | bb38cd7eea63d5a365ba1bdc65a0115cd90afca2d8cf1bb665fbea218de6a9ff |
| wimmelbilder/notes/pair-norm-completion.md | 9773ca2df23dc3bce94f3c751380d876b29c236f21e59852bf3b1155be1ad4ef |

The predecessor is unchanged. Only completed material is used; no historical stopped task or partial result is used.

## 2. Fields, atoms, and norms

Let k≥1, let b_1,...,b_k be distinct positive even integers, and let w be a positive integer. Set

    H(X)=product_i(X²−b_i²),
    f(X)=2+H(X)²(X²+2w),
    g(Y)=2+product_i(Y−b_i²)²(Y+2w).

Then f(X)=g(X²). All nonleading coefficients of f are even, and its constant coefficient is 2 modulo 4. Eisenstein at two makes f irreducible of degree 4k+2. Reducibility of g would imply reducibility of f, so g is irreducible of degree 2k+1.

Let K=Q(theta), f(theta)=0, eta=theta², and F=Q(eta). Then K=F(sqrt(eta)) has degree two over F; eta is nonsquare in F. Write

    xi_i^- = theta−b_i,    xi_i^+ = theta+b_i,
    P_i = eta−b_i²,        A = 1+w H(0)².

All these atoms are nonzero, and A is a positive integer. No nonsquare assumption on A is made.

For completeness, g has exactly one real root, below −2w. It is positive for Y≥−2w. For Y<−2w, with J(Y)=product_i(Y−b_i²),

    g'(Y)=J(Y)² [1+2(Y+2w) sum_i 1/(Y−b_i²)] > 0.

Its limit at negative infinity is negative infinity. Hence F has signature (1,k), and eta is negative at its real place. Also f is positive on the real line.

The exact norms are

    N_{K/F}(xi_i^-)=N_{K/F}(xi_i^+) = −P_i,
    N_{F/Q}(P_i)=−2,       N_{F/Q}(eta)=−2A.                 (1)

The first uses theta→−theta; the others use the odd degree of g, g(b_i²)=2, and g(0)=2A.

## 3. The exact augmented-kernel statement

All products below use binary exponents. Define

    P_j = product_i P_i^{j_i},
    V_F = {j in F₂^k : P_j is square in F},    nu=dim V_F,
    U = {(j,e) in F₂^k × F₂ : P_j eta^e is square in F}.

Let V_K⊆F₂^k×F₂^k be the square kernel of the ordered rows (xi_i^-,xi_i^+). These are vector spaces: reducing exponent sums modulo two changes a product by an explicit square.

Projection of U onto its first k coordinates is injective, since eta is nonsquare. Put D=pr_{1,...,k}(U). The last-coordinate map on U has kernel V_F×{0}. Consequently

    dim U=dim D=nu+eps,    eps in {0,1},                     (2)
    eps=1 iff [eta] lies in span([P_1],...,[P_k])
             inside F*/F*².                                (3)

Since [eta] is nonzero, (3) means an actual twisted relation, not that eta itself is square.

Define q:V_K→F₂^k by q(a,b)=a XOR b. Its image lies in V_F. Indeed, put c=a XOR b; in the next formula a_i,b_i denote binary exponents, not anchors. Formula (1) gives

    N_{K/F}(product_i (xi_i^-)^{a_i}(xi_i^+)^{b_i})
       = (−1)^|c| P_c (product_i P_i^{a_i b_i})².

A square has square relative norm. The rational norm of (−1)^|c| P_c is 2^|c|, so |c| is even. Thus P_c is square in F and c∈V_F.

The exact kernel is

    ker q = {(j,j): j in D}.                                (4)

When a=b=j, the literal word is P_j. For x∈F*, the elementary quadratic-extension criterion is

    x square in K iff x square in F or eta*x square in F.   (5)

Writing a proposed root r+t sqrt(eta), its irrational square coefficient is 2rt, forcing r=0 or t=0. Multiplication and division by eta have the same squareclass. Criterion (5) is exactly membership in D, proving (4). The kernel is the diagonal of D, not U literally in 2k coordinates; the injective projection identifies the spaces.

If rho=dim q(V_K), rank-nullity gives the exact formulation

    dim V_K=nu+eps+rho,       0≤rho≤nu,
    nu+eps≤dim V_K≤2nu+eps≤2nu+1.                           (6)

In particular V_K is nonzero if and only if U is nonzero. A nonzero element of U has nonzero first coordinate j and supplies the nonzero diagonal word (j,j). Conversely, a nonzero word of V_K either has nonzero XOR, supplying a nonzero element of V_F⊆U, or belongs to (4). No surjectivity of q onto V_F is asserted.

For any subset J,

    N_{F/Q}(eta P_J) = (−1)^{|J|+1} 2^{|J|+1} A.            (7)

A twisted square therefore requires odd |J| and square A: even |J| gives a negative norm; for odd |J| the power of two is already a rational square. Thus nonsquare A forces eps=0 and recovers the predecessor. Square A alone need not give eps=1; the finite counterfamily in §6 demonstrates non-sufficiency.

## 4. One pair: the cubic and its invariants

Take k=1, write b=b_1, and put a=b², c=a+2w, u=eta−a. Then

    u³+c u²+2=0,       F=Q(u).                              (8)

Its degree is three by the preceding irreducibility. Here P_1=u has norm −2, so V_F=0. Since eta=u+a is nonsquare, the only possible nonzero element of U selects both u and eta. Therefore

    V_K nonzero iff v:=u(u+a) is square in F.                (9)

If this holds, dim V_K=1 and its nonzero word selects both theta−b and theta+b. Their product is u, not v; it is the scalar test (5) that makes v=eta*u the correct base-field criterion.

The element v=u²+au is not rational, since otherwise u would satisfy a nonzero rational polynomial of degree two. As [F:Q]=3, v has degree three.

Its characteristic, hence minimal, polynomial is

    Z³−p Z²+q Z−r,
    p=c(c−a)=2wc,    q=6a−4c,    r=4A,    A=1+wa².          (10)

To check all coefficients, let u_1,u_2,u_3 be the conjugates of u. Their elementary symmetric functions are −c,0,−2. Thus

    sum_i u_i²=c²,
    sum_{i<j}(u_i u_j)²=−4c,
    sum_{i<j}u_i u_j(u_i+u_j)=6.

The trace of v is c²−ac=p. The second elementary symmetric function of the three values u_i²+au_i is −4c+6a=q; its a² term vanishes because sum_{i<j}u_i u_j=0. Finally

    N(u)=−2,
    N(u+a)=−[ (−a)³+c(−a)²+2 ]=−2A,
    N(v)=4A.

These prove (10) without a sampling or square-root hypothesis.

## 5. Necessary and sufficient integral trace criterion

The exact criterion for (9) is:

    A=sigma² for a positive integer sigma, and there exists
    tau in Z such that (tau²−p)²−16 sigma*tau−4q=0.          (11)

For necessity, suppose gamma∈F and gamma²=v. Since v is integral, gamma is integral too: it satisfies a monic polynomial over the algebraic integers. Its trace and norm are integers. The norm identity N(gamma)²=4A forces A=sigma² with sigma a positive integer. Replacing gamma by −gamma if necessary makes

    N(gamma)=2sigma,       tau=Tr(gamma),

because the degree of F is odd. Let kappa be the second elementary symmetric function of gamma's three conjugates. Squaring those conjugates gives

    p=tau²−2kappa,       q=kappa²−4sigma*tau.                (12)

Eliminating kappa proves (11), with integral tau.

For sufficiency, suppose (11) and set kappa=(tau²−p)/2. The element v+kappa is nonzero because kappa is rational and v has degree three. Define the finite field certificate

    gamma=(tau*v+2sigma)/(v+kappa).                          (13)

The quartic gives kappa²−4sigma*tau=q. Therefore

    (tau*v+2sigma)²−v(v+kappa)²
       =−[v³−p v²+q v−4sigma²]=0,

by (10). Hence gamma²=v. There is no denominator exception. Formula (13) is a certificate identity on supplied field parameters, not an inverse sampler, source construction, or new extraction algorithm.

One may equivalently ask for a rational root tau of the quartic: it is monic with integer coefficients, so every rational root is integral. No existence or frequency of such a root is assumed. Although kappa is initially defined rationally in the sufficiency proof, the resulting gamma is integral by the same integrality argument as above.

## 6. Square A is not sufficient: a finite parity corollary

Restrict now to b≡2 modulo 4. Write b=2r_0 with r_0 odd. Then

    a=4r_0²,     p=4P,     q=8Q,
    P=w(w+2r_0²),          Q=r_0²−w.

If A=sigma², sigma is odd because A=1+wb⁴ is odd. Reduction of the quartic (11) modulo four first forces tau even. Put tau=2t and divide by sixteen. The exact equation becomes

    (t²−P)²=2(sigma*t+Q).                                  (14)

Modulo two, t≡P≡w. But Q≡1−w modulo two and sigma is odd. The right side of (14) is consequently 2 modulo 4, while the left side is 0 modulo 4. This is impossible.

Thus for b≡2 modulo 4 the paired kernel is zero for every positive integer w, including square-A cases. Square A does occur symbolically in this parameter class: taking w=2+b⁴ gives

    A=1+(2+b⁴)b⁴=(1+b⁴)².

This is a finite algebraic witness that square A is not sufficient; no source or input instance is executed. The corollary is limited to b≡2 modulo 4. It does not settle 4|b, beyond the exact criterion (11).

## 7. Direct coordinate equations and scope

As an independent check, write any gamma∈F as x+yu+zu², with x,y,z rational. From (8),

    u³=−cu²−2,          u⁴=c²u²−2u+2c.

Expanding gamma²=u²+au in the basis 1,u,u² gives exactly

    x²−4yz+2cz²=0,
    2xy−2z²=a,
    y²+2xz−2cyz+c²z²=1.                                   (15)

These three rational equations are jointly necessary and sufficient. No coordinate is assumed nonzero, so all zero-coordinate cases are retained. The trace argument obtains (11) from the actual cubic invariants, rather than a restricted root ansatz.

The exact augmented kernel may still be zero. Even when A is square, this note supplies no successful-trace distribution, compatible modular map, or joint original-root acquisition law. All statements are finite algebra on supplied parameters. They prove no expected L_N[1/4] bound or other factoring exponent.

No factoring/source instance, experiment, build, Git operation, C optimization, or historical stopped-task access was used. The new file was created exclusively; the frozen predecessor and other input files were not modified.
