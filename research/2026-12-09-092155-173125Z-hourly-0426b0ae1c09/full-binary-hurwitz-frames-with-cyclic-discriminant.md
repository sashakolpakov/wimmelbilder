# Full binary Hurwitz frames with cyclic discriminant

9 December 2026. Reviewed source. This extends the primitive three-coordinate frame law to ALL frames with a supplied positive binary Hurwitz Gram matrix whose initial discriminant module is cyclic. The sampler includes nonprimitive frames, even on squarefree native inputs. Its cost is polynomial in the written bits in expectation. Rare prime-discovery branches may be expensive individually; their full expected cost is charged. No arithmetic experiment was used.

Use the right Hurwitz-module conventions of [the primitive frame source](uniform-primitive-binary-hurwitz-frames.md), 14713 bytes, SHA256 `90dd1491f39d04c495e2fad53e7c4bb91ffda9dc90a5f66fb9ddd9f28e3b4d35`. Let S=O^2 have positive Hermitian Gram G and Moore determinant delta. Assume D(S)=S#/S is O/delta O; the predecessor decides this condition without factoring delta and acquires a generator v with

    |v|^2=u/delta, gcd(u,delta)=1.                       (1)

Let F(G) be ALL labeled C in O^(3 by 2) with C* C=G, without a primitivity restriction. We acquire its exact uniform law and a one-attempt ticket assigning each C the known probability

    1/(13824 delta^3).                                  (2)

The ticket succeeds with probability at least1/4. A noncyclic INITIAL discriminant remains outside this theorem. Cyclicity of the intermediate saturated lattices is proved below, not assumed.

## 1. Exact saturation labels

Every frame determines a unique saturation S' of its source inside O^3. This is an integral right O-overlattice S subset S' subset S#, and H=S'/S is an isotropic right O-submodule of D(S). Conversely a primitive embedding of any such S' restricts to a frame of S whose saturation is exactly that S'. Thus the sets of primitive embeddings of these actual overlattices form a disjoint decomposition of F(G).

Use v to identify D(S) with O/delta O. Let I be the inverse image of H in O. It is a right ideal with delta O subset I subset O. Hurwitz right ideals are principal, so write I=aO. The discriminant pairing on I is integral exactly when delta divides |a|^2, since u is a unit modulo delta. Containment of delta gives a quaternion q=a^(-1)delta in O. Set

    f=|q|^2=delta^2/|a|^2.

Then f divides delta and

    a=(delta/f) conjugate(q),
    I=(delta/f) conjugate(q) O, |q|^2=f.                 (3)

Conversely every f dividing delta and every Hurwitz q of norm f gives an ideal(3) containing delta O and isotropic modulo delta. The subgroup H has cardinality f^2, and the resulting S' has determinant delta/f.

For each f the number of distinct ideals(3) is

    C(f)=sigma_odd(f)=sum_(d|f,d odd) d.                 (4)

Indeed two choices q give the same ideal precisely when they differ by left multiplication by a Hurwitz unit. Each fiber has24 elements. The Hurwitz four-square count is24 sigma_odd(f), so (4) follows. This is a counting identity; no divisor enumeration is requested.

There is also an exact description of the new discriminant. In generator coordinates, the numerator ideal for H perpendicular is conjugate(q)O: the condition conjugate(a)b/delta in O becomes q b/f in O. Consequently

    H perpendicular/H
       =conjugate(q)O / ((delta/f) conjugate(q)O)
       isomorphic to O/(delta/f)O.                      (5)

Thus D(S') is cyclic at every prime, including2. Its induced Hermitian pairing is perfect, so the primitive source applies to S'.

## 2. Actual construction from a sampled label

Given f and q, form S'=S+v I by adding the four right Hurwitz multiples of v (delta/f) conjugate(q). All generators have polynomial written height. A right O-basis of this rank-two lattice is computable without factoring: clear a rational scalar denominator, use norm-Euclidean column operations to reduce the first coordinate ideal to one generator, and then reduce the remaining second-coordinate ideal. Hurwitz division has norm remainder at most half the divisor norm, so the number of divisions is logarithmic in the written heights. The input has fixed quaternion rank two and a fixed number of generators. Extended Euclidean coefficients and the resulting basis therefore have polynomial bit length, as do the integral coordinate expressions of the old S-basis in the new S'-basis.

Compute the integral Gram G' of this basis and use the primitive frame sampler for G'. If its output is C', and the old two labeled columns have coordinate matrix T in the new basis, return C=C'T. This keeps the original labeled quaternions, with C* C=G. The primitive embedding of S' makes its image the full saturation of the old columns. No two distinct saturation labels can produce the same C.

To draw q uniformly on the Hurwitz norm-f shell one may use the existing ordinary uniform four-square source. For odd f, draw a uniform ordinary integer-coordinate quaternion of norm f and multiply it on the left by a uniform one of the24 Hurwitz units. Every Hurwitz quaternion of odd norm has exactly eight such preimages, because modulo Pi=1+i its nonzero residue can be moved into the nonzero Lipschitz residue in exactly eight ways. Thus the result is exactly uniform on O's shell. For f=2^a f_0 with f_0 odd, draw the latter shell at f_0 and multiply on the left by Pi^a. Every norm-f Hurwitz quaternion is divisible by Pi^a, by the local valuation in the division quaternion algebra at2, and division introduces no odd denominator. This is a bijection of shells. These operations have polynomial expected bit cost. Uniform q gives uniform ideals(3), since their fibers all have24 elements.

## 3. The full count and the desired saturation distribution

Write H(d) for the norm-one group size from the primitive source. That source counts the primitive frames of determinant d as3456 H(d). Therefore

    #F(G)=3456 F(delta),
    F(delta)=sum_(f|delta) C(f) H(delta/f).              (6)

Both factors in this convolution are multiplicative. At odd p, with a>=1,

    H(p^a)=p^(3a)(1-p^(-2)),
    C(p^b)=1+p+...+p^b,
    F(p^a)=1+p^3+...+p^(3a).                            (7)

For example the last identity follows by multiplying the local generating functions: that of H is (1-pX)/(1-p^3X), and that of C is1/((1-X)(1-pX)). At2,

    C(2^b)=1,
    H(1)=1, H(2^a)=12 times8^(a-1),
    F(2^a)=(12 times8^a-5)/7.                           (8)

To produce a uniform whole frame it suffices to choose f with probability

    C(f)H(delta/f)/F(delta),                            (9)

then choose uniformly among its C(f) ideals, then choose a uniform primitive frame of S'. The probability of each final C is1/(3456F(delta)) by direct cancellation. The next section acquires (9) without factoring delta or evaluating F(delta).

## 4. Factor-free rare discovery of the selected primes

The distribution(9) has independent local exponents. For an odd prime power p^a exactly dividing delta, let theta_p be its probability of a positive exponent in f. From(7),

    theta_p=1-H(p^a)/F(p^a)
       <=p^(-2)+p^(-3)-p^(-5)
       <2p^(-2)-p^(-4).                                (10)

The inequality uses F(p^a)<=p^(3a)/(1-p^(-3)). Only a selected prime needs to be identified.

Draw two independent PAIRS of uniform residues modulo delta_odd. For each pair compute g=gcd(U,V,delta_odd), factor g by ordinary trial division, and propose the union of the primes found. For each odd p dividing delta, the proposal probability is

    pi_p=1-(1-p^(-2))^2=2p^(-2)-p^(-4).                 (11)

These proposal indicators are independent across the primes, by CRT. For each proposed p, obtain a=v_p(delta) by division and retain p with the exact rational probability theta_p/pi_p. The resulting indicators are independent with exactly the required positive-exponent probabilities. For each retained p choose b in1,...,a with relative weights

    C(p^b) H(p^(a-b)).                                  (12)

The sum has only a<=log_2 delta terms; all weights are explicit integers of polynomial bit length. At2, its exponent a is known by division, and one directly chooses b in0,...,a using(8),(12), with no rare gate. Multiply the selected prime powers to obtain the fully factored f. All omitted odd primes contribute exponent zero and need never be discovered.

The trial division on g has polynomial EXPECTED bit cost, including when a ticket is zero. Indeed, for p^a dividing delta_odd,

    Pr(v_p(g)>=j)=p^(-2j), 1<=j<=a.

Independence gives

    E sqrt(g)=product_(p|delta_odd) E p^(v_p(g)/2)
       <=product_(p odd)(1+C p^(-3/2))<infinity.          (13)

The factors follow by summation by tails. Trial division takes at most O(sqrt(g)) divisions of polynomial-size integers. The displayed absolutely convergent product is a uniform constant, so two such factorizations have polynomial expected bit work. There is no uncharged worst-case factorization of delta. Equations(10)–(12) then give the exact independent local law(9).

After drawing f, Section2 obtains the uniform ideal and the primitive frame. Each stage has polynomial expected bit cost conditional on the written data it receives; those data have polynomial length. The whole normalized sampler therefore has polynomial expected bit work and exactly the uniform distribution on F(G).

## 5. A known rational equal-point ticket

Let delta=2^a delta_odd. Define the explicit rational number

    k_2=1 if a=0,
    k_2=(12-5/8^a)/7 if a>=1.

By(7)–(8),

    F(delta)/delta^3=k_2 sigma_(-3)(delta_odd),
    1<=k_2<2,                                         (14)

where sigma_(-3)(n)=sum_(d|n)d^(-3). Its divisor sum is NOT evaluated.

Here is a literal subprobability draw of an integer n with mass1/(2n^3). Choose j>=0 with probability(3/4)4^(-j), draw n uniformly in[2^j,2^(j+1)), and accept it with rational probability

    (2/3)(2^j/n)^3.

The product is exactly1/(2n^3). This is a geometric random-bit operation with bounded expected written length. If j is at least bitlen(delta_odd), reject that bundled geometric tail immediately, since no such n can divide delta_odd. After this subprobability draw, test n|delta_odd and accept an independent rational coin of probability k_2/2. Thus the total probability of the combined coin is

    sigma_(-3)(delta_odd) k_2/4=F(delta)/(4delta^3).      (15)

It lies between1/4 and1. On success acquire one normalized full frame by Sections1–4; otherwise return failure. Its per-point probability is(15) divided by3456 F(delta), giving exactly(2). All coins have finite-bit exact implementations, and every numerical loop is bounded by written size or has the charged expectation(13). A caller can therefore use ONE whole ticket in a larger weighted mixture without acquiring a scalar representation count.

## 6. Scope and native use

The initial cyclicity requirement is decided by the predecessor's integer Smith and Pi-image tests. If the initial module is noncyclic this note makes no claim about the whole frame fiber, even though it may be nonempty. This distinction matters for a general residual G-X*X in a higher-rank prefix construction.

For G=diag(h,N) with gcd(h,N)=1, the explicit v=(1/h,1/N) makes the initial module cyclic. Hence the theorem gives the FULL exact Hurwitz three-coordinate two-column law for every h=4^e and odd N, including every nonprimitive saturation. The resulting completion is a written Hurwitz quaternion frame. If a later dyadic compiler makes the selected native pair Lipschitz, its output law is the actual state-dependent pushforward and is not silently replaced by a uniform coordinate shell.

More generally the theorem acquires a complete binary Gram terminal wherever its initial cyclicity test passes. It does not yet supply weighted integer-prefix sampling on the matrix ball, a uniform bound for the frequency of eligible residuals, or a post-deletion reconditioning law. Those are separate operations. No useful discriminant event or all-input quarter-exponent factoring algorithm is inferred from this new sampler.

Review receipt: author, ROOT, and structured-frame independent whole reads passed the12003-byte/142-line draft, SHA256 `105f57e492cce6e218659714a73f507d1fc6ab2d9694d85217877ecb60563540`. The structured reviewer also whole-read the published primitive dependency `90dd1491`. Publication changes only status, this receipt, and the agreed Section6 wording from physical to Hurwitz quaternion frame; no mathematical claim changed.
