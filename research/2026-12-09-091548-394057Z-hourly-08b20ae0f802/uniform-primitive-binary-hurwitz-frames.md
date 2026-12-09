# Uniform primitive binary Hurwitz frames in three quaternion coordinates

9 December 2026. Reviewed source. This gives an exact sampler and a known equal-point ticket for the PRIMITIVE part of a binary quaternionic Gram fiber. It does not sample all nonprimitive frames or identify a deterministic representation with this law. No arithmetic experiment was used.

Let O be the Hurwitz order, with right-module convention and Hermitian product <x,y>=sum conjugate(x_i)y_i. Supply a positive definite Hermitian matrix

    G=[[A,q],[conjugate(q),B]], A,B in Z, q in O,
    delta=AB-|q|^2>0.                                   (1)

The based right O-lattice S=O^2 has Gram G. Its Hermitian dual is S#=G^(-1)O^2. The algorithm first decides whether its finite right O-module D(S)=S#/S is cyclic and isomorphic to O/delta O, by the deterministic tests below. If not, the primitive fiber is empty and the algorithm returns failure. In the cyclic case a supplied class v generating D(S) is a verifiable certificate; without one, the algorithm finds a generator in expected polynomial work.

A frame C in O^(3 by 2) is called primitive when its column module is saturated in O^3, equivalently when its underlying rank-eight Z-lattice is primitive. Let F_prim(G) be ALL such labeled frames with C* C=G. In the cyclic case F_prim(G) is nonempty, and one can sample it exactly uniformly in expected polynomial bit work in the written input. There is also an equal-point ticket which succeeds with probability at least a positive absolute constant and assigns every C in F_prim(G) the known one-attempt probability

    1/(3456 c_2 delta^3),
    c_2=1 if delta is odd, c_2=3/2 if delta is even.       (2)

All half-integral quaternion coordinates are retained. No simultaneous Lipschitz-coordinate finish is claimed for a general G.

The constructive inputs are [uniform special-orthogonal and unit-sphere sampling over unfactored odd moduli](special-orthogonal-sampling-modulo-unfactored-integers.md), [the uniform four-square source](semiprime-recovery-2026-12-01/uniform-four-square-and-orthogonal-twins.md), and the rank-three integral unimodular Hurwitz-lattice reduction in [Three-block quaternionic integralization](three-block-quaternionic-integralization-with-an-unfactored-denominator.md), 10019 bytes, SHA256 `2afe7d8acd11cea9be64afc832011a90e3c7f773885fd21b4ea2800639ac110c`. The latter is used as an actual fixed-dimensional lattice algorithm, not as a distributional assertion.

## 1. Deciding cyclicity and acquiring the discriminant generator

Both cyclicity tests use fixed-rank integer normal forms. Let delta_odd be the odd part of delta. Compute the additive Smith invariants of D(S) and remove their powers of2. The odd local modules have the required type exactly when the resulting nontrivial invariants are four copies of delta_odd, with all others1. When delta_odd=1 this means all invariants are1. Indeed O tensor Z_p is M_2(Z_p) for each odd p. Morita equivalence duplicates the additive invariants of its associated Z_p-module twice; hence the four equal invariants are precisely the regular module O/p^(v_p(delta))O. This argument checks all odd primes at once by equality of the written integers, without finding those primes.

For the2-part put Pi=1+i and compute

    index_2=[S#:S+S# Pi].

The two-sided identity Pi O=O Pi makes S# Pi a right O-lattice, so this is one rational HNF index. Odd components of D(S) vanish in the quotient because Pi is invertible there. At2 the maximal order is a division valuation ring with uniformizer Pi and residue field F_4. Thus index_2 is4 raised to the minimal number of local generators, by the usual valuation-ring row reduction or Nakayama lemma. It must equal1 if delta is odd, and4 if delta is even. In the latter case the single cyclic summand has cardinality2^(4v_2(delta)), forcing exponent Pi^(2v_2(delta)); since Pi^2 is associated to2, it is O/2^(v_2(delta))O. Together the two tests are necessary and sufficient for D(S) to be O/delta O. Their written-bit cost is polynomial. Section4 proves that failure excludes every primitive embedding, not just this construction.

In Hurwitz integer coordinates S# and S are rational/integer lattices of real rank eight. Integer Smith form samples a uniform class in D(S). Test whether the four right multiples of a sampled v by a Hurwitz Z-basis, together with S, generate all of S#. This is an exact Hermite/Smith-form equality test. The size of D(S) is delta^4, and delta S# is contained in S by the adjugate formula for G.

Under the cyclic promise a uniform class is a generator precisely when its coordinate in O/delta O is a unit. At an odd prime p the order splits as M_2(F_p), so the local unit proportion is (1-1/p)(1-1/p^2). At2 the proportion is12/16=3/4. Lifting preserves each proportion. Thus the total success probability is at least c/(1+log_2 delta): the product of the (1-p^(-2)) factors has an absolute positive lower bound, and the product of (1-1/p) over the distinct prime divisors is at least1/(1+omega(delta)). The factors are used only in this proof; no factorization is performed.

For a verified generator, write

    |v|_G^2=u/delta, u in Z.                             (3)

This is integral after multiplication by delta because delta v is in S and v is in S#. Moreover gcd(u,delta)=1. The discriminant pairing is perfect; in generator coordinates its value is conjugate(a) u b/delta modulo O. A prime dividing both u and delta would give a nonzero radical, contradicting perfectness. For delta=1 the discriminant module is zero and the gluing below is empty; this case is treated directly.

## 2. Exact uniform norm-one quaternions at every modulus

Put

    H(delta)={z in O/delta O: |z|^2=1 mod delta}.          (4)

This is a finite group. Its exact uniform law is available without factoring delta. Separate only the power of2. On the odd part, O/delta_odd O is the ordinary four-coordinate quaternion module because2 is invertible. Apply the existing exact unit-norm sphere sampler to the standard four-square form and reference vector1.

For the2-part use the basis1,i,j,omega, omega=(1+i+j+k)/2. Its norm polynomial is

    Q(a,b,c,d)=a^2+b^2+c^2+d^2+d(a+b+c).                 (5)

There are exactly12 norm-one classes modulo2: when d=0 require a+b+c=1, and when d=1 all eight choices work. At any odd-norm point, a coordinate of the gradient

    (2a+d,2b+d,2c+d,2d+a+b+c)

is odd. If d is odd this is immediate; if d is even, odd norm implies a+b+c odd. Therefore every norm-one class modulo2^j has exactly eight norm-one lifts modulo2^(j+1). Choose three next bits uniformly and solve the remaining linear bit using an odd gradient coordinate. This is uniform by equal fibers and costs polynomially in j. CRT in the four Hurwitz integer coordinates combines the two parts.

The group order follows from the same local counts:

    |H(delta)|=c_2 delta^3
                 product_(odd p|delta)(1-p^(-2)).        (6)

At an odd p the four-square norm-one sphere has p^3-p points, by the elementary finite-field quadratic-form count, and each further digit has p^3 lifts. The2-power count is12 times8^(a-1). The empty modulus has H(1) of order1.

## 3. Constructing and sampling all anti-isometries

Adjoin a perpendicular quaternion line K=eO with |e|^2=delta. Its discriminant module K#/K is identified with O/delta O by b mapping to eb/delta, and has pairing conjugate(a)b/delta modulo O.

For delta>1 let t be the least positive integer congruent to -u modulo delta. It is a unit modulo delta. Acquire an ordinary integer quaternion q_0 of norm t by the existing four-square algorithm. Draw z uniformly from H(delta) and put eta=q_0 z modulo delta O. Then eta is exactly uniform among all classes satisfying

    |eta|^2=-u mod delta.                                (7)

Indeed q_0 is invertible modulo delta, with inverse conjugate(q_0)/t, so multiplication by q_0 is a bijection from (4) to (7). The map v a mapping to e eta a/delta is an anti-isometry from D(S) to D(K), and every right O-linear anti-isometry is obtained uniquely this way.

Glue its graph:

    Lambda_eta=(S perpendicular K)+(v+e eta/delta)O.      (8)

The squared norm of the added generator is (u+|eta|^2)/delta, an integer. Its pairings with S and K are integral. Right multiplication then proves that the whole lattice is Hermitian-integral. Its right O-span has cardinality delta^4 modulo S perpendicular K because v generates D(S). Since the real covolumes of S and K are delta^2/4 and delta^2/2 respectively, the real covolume of Lambda_eta is1/8. It is therefore an integral unimodular Hurwitz lattice of quaternion rank three. The source S is primitive in it: if an added class has zero K-component, invertibility of eta modulo delta forces that class to be zero.

All of (8) is acquired with polynomial written height. To embed its rational quadratic space in standard H^3, choose ordinary integer quaternions alpha,beta of norms A,delta. Realize the two source basis columns and the complement generator by

    s_1=(alpha,0,0),
    s_2=(alpha q/A, beta conjugate(alpha)/A,0),
    e=(0,0,beta).                                       (9)

Their Gram is G perpendicular <delta>. Convert (8), using these columns, to a rational Z-basis by Hermite form in fixed real dimension12. The published rank-three lemma finds an orthonormal O-basis of Lambda_eta by exact fixed-dimensional SVP and integral kernels. In its coordinates the two labeled source columns give an actual primitive C with Gram G. For delta=1 use S perpendicular <1> directly. All calls have polynomial expected bit cost; numerical delta is never scanned.

Finally apply an independent uniform element of Aut(O^3): a permutation of the three coordinates and an independent Hurwitz unit on the left of each coordinate. This group has order24^3 times6. The next section proves that this last step produces the uniform law on ALL primitive frames, not only one chosen gluing class.

## 4. Completeness and the exact fiber count

Every right O-lattice of quaternion rank one is principal. For completeness, identify its rational line with H and choose a shortest nonzero element a of the resulting fractional right ideal. The Hurwitz nearest-point property has squared error at most1/2. For any x, choose q in O with |a^(-1)x-q|^2<1; then x-aq is either zero or shorter than a. Thus the ideal is aO. Its generators of the same norm differ by the24 Hurwitz units.

Now take any primitive C with Gram G in O^3. Its perpendicular integral right lattice K_C has rank one. Since the based source is primitive, the free quotient permits extension of its O-linear dual functionals; self-duality of O^3 consequently makes restriction onto S# surjective. Hence O^3/(S perpendicular K_C) is the graph of a full anti-isometry of discriminant modules. Its projections onto D(S) and D(K_C) are isomorphisms. If K_C=fO and |f|^2=k, then |D(K_C)|=k^4, whereas |D(S)|=delta^4. Thus k=delta. Choosing any of its24 generators identifies K_C with K and gives an anti-isometry listed in Section3. This proves completeness, including every primitive local type.

Let Q=|H(delta)|. Anti-isometries number Q. The group Aut(K) has order24 and acts on them by postcomposition. An orbit corresponding to a labeled embedding class has size24/s, where s is the order of that embedding's stabilizer in Aut(O^3). The corresponding ambient orbit of actual frames has size(24^3 times6)/s. Uniform anti-isometries, followed by uniform ambient automorphisms, therefore assign each particular frame the same probability

    [24/(s Q)]/[24^3 times6/s]=1/(3456 Q).               (10)

This remains valid when stabilizers are nontrivial and when delta=1. In particular,

    #F_prim(G)=3456 |H(delta)|.                          (11)

Neither this integer nor its prime factorization is needed by the sampler. A deterministic choice of lattice reduction in Section3 does not alter (10), because ambient randomization is performed afterward.

## 5. A factor-free equal-point ticket

Let delta_odd be the odd part of delta. Draw two independent uniform residues a,b modulo delta_odd and accept when gcd(a,b,delta_odd)=1. The probability is exactly

    P_delta=product_(odd p|delta)(1-p^(-2)),              (12)

which is bounded below by an absolute positive constant. On acceptance run the normalized primitive-frame sampler; otherwise return failure. Combining (6),(10),(12) gives the known probability (2) for every accepted point. Thus a caller may use ONE such attempt in a larger mixture and preserve weights; repeatedly normalizing this component is a different operation. All internal sampling retries remain paid.

## 6. Native orthogonal Gram and the unresolved full fiber

For G=diag(h,N), gcd(h,N)=1, the discriminant generator is explicit:

    v=(1/h,1/N), |v|_G^2=(h+N)/(hN).                    (13)

Its right O-span gives both discriminant coordinates by CRT. In particular h=4^e and odd N satisfy the cyclic hypothesis on every input. The construction samples the entire primitive Hurwitz frame sublaw for this native Gram, and its raw ticket has denominator3456 c_2(hN)^3.

When h=4^e, normalize the short column by2^e, align that quaternionic unit vector to the first axis with the dyadic quaternion-preserving compiler, and integralize the remaining long column while fixing that axis. This gives ordinary integer coordinates for the selected native pair. The law after this state-dependent map is its exact pushforward; it is not asserted uniform on physically integral native pairs.

Nonprimitive frames can occur even when N is squarefree. For example the native pair supported on separate coordinate blocks can use one quaternion of norm N for the long column. Over an odd prime dividing N the corresponding split quaternion matrix has rank one, so its column module need not be saturated. The sampler above does not include those frames. A general residual Gram in a prefix construction may also have noncyclic discriminant and no primitive embedding in O^3; Section1 detects this case exactly. Mixing all saturation overmodules with their correct representation multiplicities remains a separate supplier problem. No all-input factoring algorithm or full two-column free-completion theorem is inferred.

Review receipt: author, ROOT, and primary-supplier independent whole reads passed the12575-byte predecessor `2423e51db6f340a5e34d664e5589095cb8af2c18a79f2cd92ff67abbfbb60448`. ROOT and primary then passed the complete deterministic-eligibility and wording diff to14270 bytes, SHA256 `203b57c2b5b017f78b36a305da44bb9c96c972b8637de7f9e831bccb2b0f6728`. Final publication changes only status, a dependency link, and this receipt.
