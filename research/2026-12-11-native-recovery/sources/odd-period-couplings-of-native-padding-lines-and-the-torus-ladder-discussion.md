# Odd-period couplings of native padding lines and the torus ladder

This LOCAL static note gives a concrete public coupling for the [common-padding contractor](/tmp/common-principal-padding-kernels-and-native-determinant-ratios-discussion.md), 9140 bytes, SHA256 2a90d03f11b5976778f8023010f7156978fde57c4636923a44081503a0fc2864. It prices the source, the line matching, and its exact conditional capture law. It does not acquire an exponent with an all-input useful capture rate. The dyadic-ladder variant below is ordinary p-minus-one/p-plus-one torus factoring; that variant does not need the original native rows.

## 1. Actual padded lines and their uniformization

Preprocess small factors and exact prime powers as in the native receiver, and let N be the remaining odd composite prime to 34. Retain the ORIGINAL random primitive paired label, with theta^2=-n, n=2N or 34N. For each of two inputs take three distinct independent canonical private-half rows, all in the same held order. Form their public direct-sum selfdual Hermitian lattice and append two known principal identity-metric summands. The resulting K-rank is five. The two determinants D_1,D_2 have nonzero distinct parity incidences in the six original rows. Matching-label acquisition keeps the original averaged source invoice; no arbitrary rare label is conditioned for free.

Over R=Z/N, the acquired Witt split of each unknown ternary discriminant is a hyperbolic plane plus [delta_i], with delta_i a unit. The unit modular norm algorithm supplies b_i,c_i with

    b_i^2+c_i^2=-delta_i mod N.

In [delta_i] direct-sum I_2, (1,b_i,c_i) is primitive isotropic. Together with one isotropic vector from the earlier hyperbolic plane, it defines the actual rank-two partial glue. Known helper places are completed independently and combined by CRT, as in the existing source. Its kernel on the two principal coordinates is exactly the free unit line

    L_i = R v_i,       v_i=(-c_i,b_i),
    t_i=v_i^t v_i=-delta_i mod N.

The earlier hyperbolic gluing vector has no principal component. The remaining principal constraint is b_i x+c_i y=0, giving the displayed line because b_i^2+c_i^2 is a unit. Thus these kernels are acquired, rather than presumed from a generic output.

Let T be the norm-one group of the etale quadratic algebra R[j], j^2=-1, identified with SO_2(R) by its multiplication matrices. Sample a uniformly random algebra unit U by rejection and use U/bar(U). This is exactly uniform in T: the map is onto, with constant kernel R^times. The unit density at each odd prime is at least (1-1/p)^2, so rejection has inverse-polynomial global acceptance. Surjectivity, equal fibers and all-prime-power validity are proved in the uniformization paragraph of [the native congruence source](/tmp/ramified-congruence-conditions-on-binary-hermitian-unit-vectors-discussion.md). That paragraph requires only an odd modulus and a unit quadratic parameter. Proper gcds encountered during rejection may be returned as additional factors; the stated law is the counterfactual completed sampler that simply rejects nonunits.

Multiply each conic point b_i+j c_i by an independent such rotation. This leaves its norm and every original input unchanged and makes the two conic points uniform on their actual norm fibers. The isotropic vectors and glues are updated accordingly. All operations and all choices use public data; no private half is used to choose an axis.

## 2. The compatible odd-period coupling

For each acquired line define its orthogonal reflection

    s_i=I-2 v_i v_i^t/t_i,       g=s_1 s_2 in SO_2(R).

The reflection has minus-one eigenspace exactly L_i and plus-one eigenspace its orthogonal complement. Since the line norm is a unit and two is invertible, equal unit lines give equal reflections, not reflections differing by a sign.

Supply any positive odd integer E, with the cost of constructing and writing it charged. Put m=(E+1)/2. Binary exponentiation computes g^m in polynomial work in log E and log N. Rotate ONLY the principal coordinates of the second finite glue by g^m, acting identically on its unknown ternary part. This is an actual finite isometry. Complete it by the identity at the known helpers, and lift the new isotropic summand to an actual partial glue by the already paid HNF construction.

The relation s_2 g s_2=g^(-1) gives

    g^m s_2 g^(-m)=g^(2m) s_2=g^(E+1)s_2.

If g^E=I, the right side is s_1, so the second kernel line becomes L_1. If g^E=-I, it is -s_1, so the line becomes L_1^perp. In the latter case the additional KNOWN quarter-turn J=[[0,-1],[1,0]] sends it to L_1, preserving the identity metric. In either case the common-padding reader gives public units R_1,R_2 and the same positive integer t with

    R_1^2 t=Norm D_1,    R_2^2 t=Norm D_2 mod N.

The integer t need not be small or factored. Their ratio gives a public root of Norm D_1/Norm D_2. Comparing it with the private product uses six distinct original rows with nonzero parity incidence. Conditional on the public transcript, the private-root receiver gives a verified factor with probability at least one half when N has at least two distinct prime factors.

Partial local matching is itself a factor test. Write the rotated second vector in the unit basis (v_1,Jv_1) as a v_1+b Jv_1. Its norm implies a^2+b^2 is a unit. The entries of g^E-I generate the same ideal as (b^2,ab), which equals (b), and det(v_1,g^m v_2)=t_1 b. Hence the entrywise gcd with N of g^E-I equals the gcd of this line determinant with N, at ALL powers. A proper value is a verified factor, not merely a failure to find a common vector. The analogous test for g^E+I uses the additional quarter-turn. Coherent global signs give the root branch just described; mixed or partial signs give a proper gcd.

## 3. Exact capture law for the actual source

Choose E before the fresh independent torus rotations, although it may depend on previous public history and the fixed current input data. Conditional on these data, g is exactly uniform on T^2. To see this, rotating v_i by u_i in T changes its reflection to u_i^2 s_i, so g is uniform on a fixed square coset. That coset is T^2 itself. The radical reader gives a public relation R_i^2 t_i=Norm D_i, and the original private-square inputs ensure Norm D_i is a square modulo N. Thus t_1/t_2 is a square. In quadratic-algebra notation g=z/bar(z), with Norm z=t_1/t_2; a proof-only square root r of this norm gives g=(z/r)^2 with z/r in T. The algorithm neither requests nor publishes this root.

At p^a exactly dividing N, put chi_p=(-1/p) and

    m_p=(p-chi_p)/2.

The reduction of T^2 modulo p is cyclic of order m_p. Indeed the split norm-one group is {(z,z^(-1))} in the product of two copies of F_p^times, while the nonsplit group is the cyclic norm kernel from F_(p^2)^times of order p+1; taking squares halves either even order. Its principal-unit kernel is a p-group of exponent dividing p^(a-1). Choose E=N E_0 with E_0 a supplied positive odd integer. Then every capture modulo p is already a capture modulo the FULL p^a: the p-power in N kills the principal-unit component. The same holds for capture at -I because the exponent is odd.

For a fixed such E the exact probability of g^E=I at that prime-power sector is

    q_p(E)=gcd(E,m_p)/m_p.                          (1)

The CRT sectors are independent. Since m_p is even for chi_p=(-1/p), capture at -I has the same probability, and the two local events are disjoint. Thus the probability of a local sign capture is 2q_p(E). Proper sign-sector gcds succeed immediately. When every sector has the same sign, the original-incidence coupling succeeds with probability at least one half. Consequently, ignoring additional earlier factor exits, the verified success probability is at least

    (1/2) [1-product_(p|N)(1-2q_p(E))].             (2)

This is a theorem for the actual uniformized construction. It is not a uniform-torus assumption about the unmodified modular norm algorithm, and (1) is an analysis formula, not an algorithm requiring the factors of N. An E chosen after inspecting the current g has the algebraic guarantees of Section 2, but needs its own probability analysis.

## 4. The dyadic ladder is an ordinary torus terminal

There is a simpler factor terminal with no original-row requirement. It can sample a uniform element of T^2 directly by squaring a uniform torus element. Keep E=N E_0 odd and choose ell with 2^ell>=N. Compute the successive squares of g^E through g^(E 2^ell). Let o_p be the odd part of m_p. The exact probability that the final power is the identity at p^a is

    r_p(E)=gcd(E,o_p)/o_p.                          (3)

Partial final capture gives a proper unitary gcd. After the stated prime-power exits, N has at least two distinct prime factors. Conditional on capture at every prime, the remaining two-primary components are independent and uniform in cyclic groups of orders at least two: m_p is always even. In a uniform cyclic two-group no single element-order atom has probability greater than one half. Therefore the probability that all local orders are equal is at most one half. Unequal orders are detected by an intermediate squaring step, whose identity gcd separates the prime-power sectors. The ladder's verified success probability is at least

    (1/2) [1-product_(p|N)(1-r_p(E))].              (4)

The full period, all matrix powers and the gcds have polynomial work in log E and log N. This is the usual p-minus-one/p-plus-one mechanism on the circle torus. It does not produce an additional native incidence theorem and does not need the original classes. The odd-period or global perpendicular branches of Section 2 instead retain an explicit original-row certificate, including cases where an ordinary ladder has no proper gcd.

## 5. Remaining exponent acquisition

The total source and readout cost is polynomial in the written native inputs and log E, together with the charged work of constructing E_0. The original random paired-label averaging is retained. Independent complete restarts, including fresh original rows for the private-incidence comparison, can use the stated single-epoch bounds. A quarter-budget all-input result would require an actual public exponent or correlated-support supplier of quarter cost for which the relevant expression in (2) or (4) is at least exp(-O(Q_N)), Q_N=(log N)^(1/4)(log log N)^(3/4). No such supplier is proved here.

For example, a written smooth odd exponent may capture a favorable neighbor order, but no all-input smoothness statement follows from the source. Multiplying by the known N handles its prime powers; it does not acquire the unknown odd neighbor orders. The conditional coupling, the exact source law and the period readouts are paid. Their missing all-input capture rate remains separate. Static mathematics only; no arithmetic experiments, executable mathematical tests, archive edits or Git operations were used.
