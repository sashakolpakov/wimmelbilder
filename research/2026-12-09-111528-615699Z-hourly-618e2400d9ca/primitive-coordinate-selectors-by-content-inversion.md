# Primitive coordinate selectors by content inversion

9 December 2026. Publication manuscript. For every positive odd N and supplied odd prime ell coprime to N, the actual ORDER-PRIMITIVE physical frame law C*C=N I_2 has an exact coordinate-residue conditional in expected work polynomial in the input bit lengths and numerical ell. The algorithm returns EMPTY exactly when the prescribed fiber is empty. It does not require a factor exit. Coordinate prefixes and written nonnegative rational residue weights have the same contract. The numerical polynomial degree is a large absolute constant. No useful complement-class match probability or factoring algorithm is inferred.

The full-frame estimate is [Odd coordinate residues in quaternion frame laws](odd-coordinate-residues-in-quaternion-frame-laws.md),16313 bytes,SHA256 `9c67db9c2db78ed1a2df9741a651444bcdadfed84321da32373c05ada5704bd6`. The primitive physical supplier is Section1 of [Real complement comparisons for physical quaternion companions](real-complement-comparisons-for-physical-quaternion-companions.md),9568 bytes,SHA256 `e1ff393fcb38582cbfb25b05c6f5bd918b49d83225bbe46f322ec0a5fc5be6c2`. The [rough-input selector](primitive-coordinate-selectors-after-small-prime-trials.md),7127 bytes,SHA256 `0cbbaea48bbdb6732766baca5c8ad2efafeb1517bcb0c7ebff982f5428668f22`, remains a separate, simpler factor-or-draw operation. No arithmetic experiment was used.

## 1. Finite measures and the correct convolution identity

Use the Hurwitz order O, its physical suborder O_L, and the finite similitude group G_ell=GU_2(O/ell O), isomorphic to GSp_4(F_ell). Let nu be its multiplier and M=|ker nu|. All integers indexing measures below are positive, odd and coprime to ell. Put

    H(n)=n^3 product_(p|n)(1-p^-2), H(1)=1,
    F(n)=sum_(g|n) sigma_1(g)^2 H(n/g).                 (1)

Write mu_n for the uniform full physical frame residue law, and pi_n for the uniform ORDER-PRIMITIVE physical frame residue law. Their underlying sets have128F(n) and128H(n) points. Order primitivity is h(v,O^2)=O for the first column; it is not scalar gcd primitivity. Define finite measures

    A_n=F(n) mu_n, P_n=H(n) pi_n.                       (2)

Let Q8={+/-1,+/-i,+/-j,+/-k}, Gamma_0=diag(Q8,Q8), and e_0 its uniform probability measure. All measures in(2) are bi-Gamma_0 invariant. Work in the real signed-measure convolution algebra e_0 R[G_ell] e_0, whose identity is e_0, NOT the point mass at the identity matrix. The reduction of Gamma_0 is injective at odd ell. This distinction is needed even at n=1.

For g, draw q,t independently and uniformly from the physical four-square shell of norm g, of size8 sigma_1(g). Let nu_g be the residue law of diag(conjugate(q),t), and set

    B_g=sigma_1(g)^2 nu_g.                              (3)

It is bi-Gamma_0 invariant, has total mass sigma_1(g)^2, and B_1=e_0.

Every physical frame C=(v,w) with first-column content norm g has exactly64 presentations

    C=C_0 diag(conjugate(q),t),
    C_0 primitive physical, C_0*C_0=(n/g)I_2,
    Nm(q)=Nm(t)=g.                                     (4)

The content ideal h(v,O^2)=qO has24 generators of norm g, exactly8 of them physical because g is odd. Choose one such q and write v=v_0 conjugate(q). Integrality of v_0 follows from the content ideal. Modulo Pi O, a physical odd-norm quaternion has residue1 in F_2 inside F_4. Division by this q therefore preserves physical coordinates of v_0. Its primitive quaternion kernel has exactly8 physical generators w_0 of norm n/g. Each determines integral t by w=w_0 t; the nonzero residue of w_0 and physicality of w force t modulo Pi O to be1, so t is physical. Conversely every presentation(4) gives the required frame and content. These8 choices at each stage give exactly64, including non-squarefree g.

Counting presentations as measures gives the exact ordered Dirichlet-convolution identity

    A_n=sum_(g|n) P_(n/g)*B_g.                          (5)

A primitive frame has weight1/128 in P, a pair(q,t) has weight1/64 in B, and each resulting frame occurs64 times. No hidden-class conditional is used.

## 2. Coprime multiplication and the signed inverse

For coprime positive odd m,n, every physical quaternion q of norm mn has exactly8 factorizations ab with Nm(a)=m,Nm(b)=n. The intermediate Hurwitz right ideal of norm m is unique: localizing at primes of m or n prescribes respectively the whole relevant ideal part or the unit part. It is principal in O. Its24 generators have exactly8 physical members; for each such a, the integral b=a^(-1)q is physical because a and q have residue1 modulo Pi O. This does not require q to be scalar-primitive. Uniform multiplication of physical norm-m and norm-n quaternions therefore gives the uniform norm-mn law.

Apply this to both diagonal entries. Reversing the order under conjugation does not change the resulting uniform law. Hence

    B_m*B_n=B_n*B_m=B_(mn), gcd(m,n)=1.                 (6)

Let D be the Dirichlet inverse of B in the algebra with identity e_0. Thus D_1=e_0, and

    D_(p^a)=-sum_(j=1)^a B_(p^j)*D_(p^(a-j)).           (7)

Prime-local coefficient algebras commute with each other by(6). Consequently D is multiplicative across distinct primes, and B*D=D*B is the Dirichlet identity. Formula(5) yields P=A*D. No commutativity between A and B is assumed; the displayed right-convolution order is retained. Every D_g is supported on multiplier g modulo ell.

We need a uniform total-variation bound on this signed inverse. Put

    delta=1/1000, s=3-delta.

By(7) and submultiplicativity of total variation, ||D_(p^a)||_1 is bounded by the coefficient of z^a in

    [1-sum_(j>=1) sigma_1(p^j)^2 z^j]^(-1).             (8)

For p>=3, the sum evaluated at z=p^(-s) decreases with p: expanding sigma_1(p^j)^2 gives powers p^(u+v-sj),0<=u,v<=j, all with negative exponent. At p=3, Bernoulli's inequality gives (501/500)^1000>3, and hence3^delta<501/500. Therefore z<=167/4500. The elementary generating function is

    sum_(j>=0) sigma_1(3^j)^2 z^j
       =(1+3z)/[(1-z)(1-3z)(1-9z)].                    (9)

At z=167/4500 its value minus1 is less than31/32. For example this is exactly the positive-integer inequality

    32 times5001 times4500^2
       <63 times4333 times3999 times2997.

Thus(8), evaluated at p^(-s), is at most32, uniformly in the prime. Its nonnegative coefficients imply

    ||D_(p^a)||_1<=32 p^(s a), a>=1,
    ||D_g||_1<=32^omega(g) g^s.                         (10)

The g=1 bound is1. This is an analytic bound on a formal inverse, not an instruction to factor n or enumerate its divisors.

## 3. Transfer of the full-frame estimate

Let U_n be the uniform probability measure on the multiplier-n component of G_ell. It is bi-Gamma_0 invariant, and convolution with any measure of mass c supported on multiplier g sends U_n to c U_(ng), on either side. Set

    A'_n=A_n-F(n)U_n, P'_n=P_n-H(n)U_n.

The scalar count identity F=H*sigma_1^2 and(5) give A'=P'*B, hence

    P'_N=sum_(g|N) A'_(N/g)*D_g.                       (11)

The full-frame source proves, at EVERY n coprime to ell, a level-independent coordinate bound

    ||mu_n-U_n||_infinity<=K/(128 sqrt(n)), K=2^32768.   (12)

This is its Hecke matrix-entry estimate and128-basis-fiber identity, before imposing the large-n rejection threshold. In particular it holds at n=1. No assumption about the primitive Hecke distribution is imported.

For completeness all divisor estimates used next have effective constants. For fixed A>=1,B>=0 and epsilon>0,

    A^omega(n) tau(n)^B<=C_(A,B,epsilon) n^epsilon.      (13)

One elementary proof separates primes above a fixed threshold, where A(e+1)^B<=p^(epsilon e), and takes a finite product of the maxima A(e+1)^B p^(-epsilon e) for the remaining primes. Each maximum is found by a finite search because its successive-term ratio is eventually below1, with an explicit cutoff from (1+1/(e+1))^B p^(-epsilon). Thus the constants are computable independently of n and ell; no ineffective asymptotic threshold is used.

Also sigma_1(g)<=g tau(g) gives F(n)<=n^3 tau(n)^3. Choose epsilon=delta/2. Combining(10)--(13), the inequality ||f*D||_infinity<=||f||_infinity||D||_1, and s-5/2-epsilon>0 gives

    ||P'_N||_infinity
      <=C N^(5/2+epsilon)
           sum_(g|N)32^omega(g)g^(s-5/2-epsilon)
      <=C N^s 32^omega(N)tau(N)
      <=C' N^(s+epsilon).                              (14)

Different effective constants are allowed in(13) and(14). Since H(N)>=N^3/zeta(2), division yields a computable absolute C_0 such that

    ||pi_N-U_N||_infinity<=C_0 N^(-1/2000).              (15)

The constants do not depend on ell, and the statement includes arbitrary prime powers in N. The convolution proof does not identify primitive frames with a spherical full Hecke operator.

## 4. Exact original-input primitive sampling

First test a named residue R against R*R=N I modulo ell. Failure gives EMPTY. A passing residue is invertible because ell is coprime to N. If

    N>=(2C_0 ell^10)^2000,                              (16)

then M<ell^10 and(15) give

    pi_N(R)>=1/(2M).                                   (17)

Call the acquired exact uniform primitive physical frame sampler independently and reject every wrong residue. This supplies the actual normalized conditional, retaining the whole frame, with at most2M calls in expectation. The primitive supplier uses a uniform physical eight-sphere, order-content rejection with constant acceptance, and the fixed-rank quaternion-kernel generator followed by its8 physical companions. It requires no prime factorization. Renewal prices the repeated calls even when individual call cost correlates with the sampled frame.

When(16) fails, enumerate all sixteen integer coordinates in the norm-N box and test Gram, order primitivity and residue exactly. Uniform sampling from the retained list, or EMPTY when it is empty, is exact. Its O(N^8 poly(input bits)) cost is polynomial in numerical ell with an effective absolute constant and degree. Thus the theorem covers every input, without replacing N by a rough residual and without a factor exit.

For a coordinate prefix enumerate its at most ell^16 compatible full residues and test the finite Gram equation. At large N every passing residue has(17); filter primitive frames by the prefix directly. At small N enumerate the actual frame fiber. This does not choose allowed residues uniformly, since their true populations need not be equal.

For a written nonnegative rational weight W on residue classes, find W_max over the compatible classes. If it is zero, return EMPTY. At large N the primitive expected weight is at least W_max/(2M), and rejection with probability W(C modulo ell)/W_max gives the exact weighted primitive law in at most2M calls on average. At small N use the exact weighted enumeration. Bit lengths of weights and their written description are charged.

For ell=exp(O(Q)), Q=(log N)^(1/4)(loglog N)^(3/4), and an exp(O(Q))-bit description of the condition or weights, the expected invoice is exp(O(Q)). The large fixed polynomial exponent in ell affects only the O(1) constant in this invoice.

This acquires original-input primitive coordinate selection. It does not supply a normalized nonneutral content mark, an unknown-prime gluing condition, or a useful real complement-class return probability. The quarter-exponent factoring goal remains open.

Review receipt: the structured-frame reviewer derived the content-inversion proof. ROOT and the independent primary-supplier reviewer checked the physical64-fiber decomposition, coprime8-fiber multiplication and local inverse bound; ROOT identified the necessary Gamma_0 idempotent identity. Author, ROOT and both independent primary-supplier and dyadic reviewers read the complete11747-byte draft, SHA256 `ca6abb8b8828754ae8cf2d57b4b48aa68461c6431571efe1b5f636f6776c3bc6`. All whole-file reviews passed. Publication changes only the opening status and this receipt. The complete final bytes were read back and all local links checked. Frozen sources remain unchanged.
