# Odd coordinate residues in quaternion frame laws

9 December 2026. Publication manuscript. Let N be positive and odd, and let ell be a supplied odd prime not dividing N. There is an exact uniform sampler, including an exact EMPTY answer, for all physical two-row frames C with C* C=N I_2 and a supplied coordinate residue C=R modulo ell. Its expected bit cost is polynomial in logN and numerical ell. The same holds for a written coordinate-prefix condition at this level. The proof uses unconditional local matrix-coefficient bounds and the actual finite Hecke correspondence; it does not assume Ramanujan, GRH, factorization of N, or an inherited class distribution. The Gram is specifically N I_2, not an arbitrary binary Gram. No arithmetic experiment was used.

Write O for the Hurwitz order, O_L for the integer-coordinate Lipschitz order, Pi=1+i and P=Pi O. The acquired [physical frame supplier](uniform-physical-two-row-quaternion-frames.md),17537 bytes,SHA256 `3977ce193c9419be6e429814dced4632e839d94f71b2c575f2d1c96615cc87d3`, supplies the full normalized law without the odd residue. Its underlying [odd full-frame source](full-two-row-hurwitz-frames-with-odd-determinant.md),14743 bytes,SHA256 `7050d7dc4e1b082ff5d06b73b9ed16b75a7df366c94b1c63e063a736e384900c`, proves the exact counts and factor-free sampler used below. Frozen sources remain unchanged.

## 1. The physical finite-level class set

Let B be the rational Hamilton algebra and G=GU_2(B) its positive quaternion similitude group, with multiplier nu. Its derived group is the simply connected inner form Sp_2 of type C_2. At every odd prime p it is split, and G(Q_p)=GSp_4(Q_p). At infinity its derived group is compact. Let K_p be the stabilizer of O_p^2. At2 replace it by

    K_2^phys={g in K_2:g(O_L tensor Z_2)^2=(O_L tensor Z_2)^2}.

The reduction O/P=F_4 carries the Hurwitz conjugation to the field involution. The reduction of K_2 is U_2(F_4), of order18; a physical invertible matrix reduces to an orthogonal matrix over F_2, hence one of the two permutation matrices. Thus K_2^phys has index9. Its multiplier map is onto Z_2^*: a local unit of any prescribed odd norm can be multiplied by a Hurwitz unit to have residue1 modulo P, and diagonal multiplication then preserves the physical lattice.

The ordinary unimodular Hurwitz rank-two class set has one class, as used by the frozen frame sources. The1152 global automorphisms of O^2 are independent Hurwitz-unit phases and row permutations. They surject onto U_2(F_4), so act transitively on the nine physical flags at2. Consequently the compact open K^phys=K_2^phys product_(p odd)K_p also has ONE global class. Its rational stabilizer is

    Gamma_phys=G(Q) intersect K^phys, |Gamma_phys|=2 times8^2=128.       (1)

These automorphisms are precisely permutations and independent Lipschitz norm-one units. This is a statement about the physical flag in the Hurwitz lattice, not a replacement of its right-O module by O_L.

At ell impose the principal congruence subgroup instead of K_ell. The finite adelic class set is then

    Y_ell=Gamma_phys backslash GSp_4(F_ell).                  (2)

For clarity, a local similitude adele determines a global lattice with all norms locally divisible by a positive rational multiplier n. Dividing its metric by n gives a unimodular Hurwitz lattice. Standardizing it gives a rational similitude; the transitivity just proved imposes the physical flag as well. This proves the one-class identification underlying(2).

Reduction modulo any odd ell is injective on Gamma_phys. For instance a finite-order integral matrix in the principal congruence kernel modulo ell is trivial: if I+ell^t A has prime order, the lowest nonzero term of its prime-th power survives, with the usual one-extra-valuation calculation when that prime is ell. Thus every point of(2) has trivial stabilizer and the mass measure is uniform. Put

    M_ell=|Sp_4(F_ell)|=ell^4(ell^2-1)(ell^4-1),
    h_ell=M_ell/128.                                      (3)

There are ell-1 multiplier components, each with exactly h_ell points. At ell=3 and5 these sizes are405 and73125. This is the physical level set; forgetting the physical flag gives sizes45 and8125 instead.

## 2. The exact full-frame Hecke correspondence

For p odd and e>=1 let Omega_(p,e) be the set of integral local similitudes with multiplier in p^e Z_p^*, modulo right K_p. Give its finitely many right cosets equal mass. These are the p^e-modular sublattices of O_p^2. Choosing such local lattices independently for all p^e exactly dividing N, and retaining the standard lattice elsewhere, gives a global sublattice Lambda. Its metric divided by N is unimodular, and its physical flag at2 is standardizable by Section1. Hence

    Lambda=C O^2, C in O_L^(2 by2), C* C=N I_2.

There are exactly128 physical choices of C for each Lambda: they differ by RIGHT multiplication by Gamma_phys. Conversely each physical frame gives this unique lattice. Thus the normalized product of the local Hecke measures is exactly the acquired full physical frame law after forgetting this128-element basis fiber. This is a bijective finite correspondence, not a count used as a sampler.

The number of local right cosets is

    a(p^e)=sum_(g divides p^e) sigma_1(g)^2 H(p^e/g),
    H(n)=n^3 product_(r|n)(1-r^-2).                       (4)

In particular a(p)=(p+1)(p^2+1), the Siegel p-correspondence, and a(p^e)>=p^(3e)(1-p^-2). Formula(4) is the full, possibly nonprimitive count from the frozen odd source. It need not be evaluated by the sampling algorithm. At distinct primes the choices multiply exactly.

The endpoint convention matters. If an integral local adelic representative g is standardized as g=C k, then its finite-level class is

    Gamma_phys (C modulo ell)^(-1),                     (5)

in the multiplier N^(-1) component. It is not Gamma_phys C under this right-coset convention. For a named R with R*R=N I modulo ell, the target state is Gamma_phys R^(-1). Each lattice ending there has exactly ONE of its128 physical bases congruent to R, because reduction of Gamma_phys is injective. Consequently

    Pr(full physical frame C=R modulo ell)
       =Pr(Hecke endpoint=Gamma_phys R^(-1))/128.          (6)

This identity retains the final physical frame and its actual normalization.

## 3. Derived invariants and unconditional local decay

We use [Hee Oh, Uniform pointwise bounds for matrix coefficients of unitary representations and applications to Kazhdan constants](https://bpb-us-w2.wpmucdn.com/campuspress.yale.edu/dist/5/5177/files/2025/11/mat.pdf),Theorem1.1 on printed page2 and its displayed nonarchimedean Xi formula. It applies to every unitary representation without a nonzero G^+-invariant vector. For split GSp_4(Q_p), G^+=Sp_4(Q_p), the compact Cartan correction is trivial, and two spherical unit vectors have matrix coefficient bounded by the product of the PGL_2 Xi functions of any strongly orthogonal roots. This is an unconditional local theorem, not a Ramanujan assertion.

There is no missing invariant subspace in the finite-level application. Work in the unitary adelic representation, quotienting the positive real scalar center and taking the real compact invariants. If a vector is invariant under the derived group at p, strong approximation for the simply connected type-C_2 group makes it invariant under the derived group at all finite places. One can take S={infinity,p}; the split p-adic factor is noncompact, so compactness at infinity is harmless. The exact theorem is [Kneser--Platonov strong approximation, Rapinchuk Theorem2.3, printed page281](https://library.slmath.org/books/Book61/files/70rapi.pdf). Its use here is not strong approximation with S={infinity} alone.

On Y_ell such invariant functions are exactly the functions constant on each multiplier component. Indeed the multiplier of a rational quaternion similitude ranges over the positive rationals, all unmarked finite stabilizers have the full unit multiplier image, and at ell the principal subgroup has multiplier1 modulo ell. The remaining quotient is F_ell^*. Let E denote orthogonal projection onto this component-constant space. All the local Hecke operators preserve its orthogonal complement. The local multiplier p^e moves the component by p^(-e), as in(5).

Here are explicit bounds for the FULL p^e measure, including nonprimitive local strata. In a symplectic basis its integral Cartan representatives have exponents

    (a,b,e-b,e-a), 0<=a<=b<=floor(e/2).                    (7)

The positive-root exponents are b-a,e-a-b,e-2a,e-2b, with sum3e-4a-2b. The right-coset degree of this Cartan class is at most

    8 p^(3e-4a-2b).                                     (8)

One elementary index calculation justifies this bound on the walls as well. Reduction of K_p intersect g K_p g^(-1) is the parabolic determined by the zero root pairings. Its finite flag index is at most |W(C_2)| p^r=8p^r, where r is the number of positive root pairings that are nonzero, by Bruhat cells. The successive congruence layers contribute p to the power sum of those pairings minus r. Multiplying gives(8).

Take the two long, strongly orthogonal roots. Oh's exact spherical bound at exponents n_1=e-2a,n_2=e-2b gives

    Xi(p^n)=p^(-n/2)[1+n(p-1)/(p+1)],
    Xi(p^n_1)Xi(p^n_2)<=(e+1)^2 p^(-e+a+b).             (9)

The formula also includes n_i=0 and the central Cartan class. Integrate the coefficient bound against the positive Cartan mixture, use(4),(8), and sum the geometric series. Its operator norm on the component-mean-zero subspace is at most

    8(e+1)^2 p^(-e)/(1-p^-2)
       times sum_(0<=a<=b) p^(-3a-b)
      <=16(e+1)^2 p^(-e).                              (10)

The infinite sum used for the upper bound is1/[(1-p^-1)(1-p^-4)]. For every odd p the numerical constant in(10) is valid. No local stratum was deleted. In particular an even-e scalar class is included with its actual single-coset weight, rather than assigned a decay estimate it does not satisfy.

At distinct primes the measures and operators commute. Multiplying(10) yields the explicit full-N bound

    ||T_N on(component means)^perp||
       <=16^omega(N) tau(N)^2/N <=K N^(-1/2),            (11)

with an effective absolute K. There is no factorization in the algorithm: the prime factorization only proves this identity and bound. A completely crude written choice is K=2^32768. To check it, for p>=4096 and e>=1 use(e+1)^2<=4^e to get16(e+1)^2<=p^(e/2). For smaller odd primes,16(e+1)^2 p^(-e/2)<=256 for all e: check e=1,2,3, after which the left side decreases. There are fewer than4096 such primes. This proves the stated constant without an ineffective equidistribution threshold. The sharper familiar divisor bound gives O_epsilon(N^(-1+epsilon)), but is not needed for the algorithm.

All states have equal mass. Apply(11) to the point indicators after subtracting their component means. From the identity starting state x_0, every y in the multiplier N^(-1) component therefore satisfies

    |T_N(x_0,y)-1/h_ell|<=K/sqrt(N).                    (12)

This is a matrix-entry consequence of the operator bound, not an assumption that the sampled gluing labels are independently uniform at ell.

## 4. The actual exact selector and its cost

First check R*R=N I modulo ell; if it fails, return EMPTY. At odd ell the physical coordinate reduction identifies O_L/ell O_L with O/ell O, so this is a literal finite quaternion calculation. Since ell does not divide N, a passing R is invertible.

If N>=(2K h_ell)^2, equations(6),(12) give

    Pr(full physical frame C=R modulo ell)>=1/(2M_ell). (13)

Run the acquired exact full physical frame sampler and retain only the stated residue. Every output has the same pre-rejection point mass, and(13) bounds the mean number of full draws by2M_ell. This is exact normalized sampling, including the written final frame. It uses no numerical approximation to the Hecke coefficients, no eigenvalue calculation, and no list of prime divisors.

For N<(2K h_ell)^2, enumerate the sixteen ordinary integer coordinates in[-floor(sqrt(N)),floor(sqrt(N))], test C*C=N I and the residue, and select uniformly from the retained list, or return EMPTY. Exact reservoir sampling can avoid storing the whole list. This costs O(N^8 poly(logN)); because h_ell<=ell^10, its cost is polynomial in numerical ell with an absolute constant. It completes the all-input algorithm rather than leaving a small-height local-to-global exception. The asymptotic constant is deliberately crude but effective and charged.

For a coordinate-prefix condition, enumerate its compatible full residues modulo ell and test the finite Gram identity. There are at most ell^16 candidates. If none pass, return EMPTY. At large N at least one passing residue gives the same lower bound(13); simply filter the full frame draw by the prefix. At small N use the same exact coordinate enumeration. Both branches sample the actual conditional law, not a uniform list of residue classes whose global populations may differ.

More generally a written nonnegative rational weight on these finitely many residues is allowed, with its bit length charged. Find its largest value among compatible residues, use it as the rejection envelope, and retain a frame with its actual weight divided by that maximum. At large N the normalizer is at least the maximum/(2M_ell), giving the same expected bound. At small N enumerate the actual weighted frame list. This acquires genuinely nonconstant coordinate marks even when they delete some whole residue classes; it is not an unknown-divisor-residue oracle.

## 5. What has and has not been selected

The finite-level class really matters. For N=1 the full physical frames are just Gamma_phys. At ell=3 take b=1+i+j; at ell=5 take b=1+2i. In both cases |b|^2=ell, and

    R=[[1,b],[-conjugate(b),1]] modulo ell

has Gram I but is nonmonomial. It cannot lift to a physical norm-one frame. Thus local feasibility alone would not justify universal rejection. The explicit small-height branch and the effective Hecke bound are both substantive parts of the acquired source.

Nor is a coordinate residue identical to content modulo ell. For odd t, put

    a=1+i, b=ell t, q=1+i+ell t j, N=2+ell^2 t^2.

The two physical frames

    [[a,b],[-b,conjugate(a)]] and diag(q,conjugate(q))     (14)

have Gram N I and the same full residue modulo ell. The first column of the first is order-primitive because gcd(2,ell^2 t^2)=1. The first column of the second has order-content norm N. These content norms are respectively1 and2 modulo ell. Hence even the whole coordinate residue does not deterministically reveal or specify the content residue.

On balanced squarefree N=pq, the full frame law's proper-content probability is O(1/p+1/q), by the exact local probabilities(p+1)/(p^2+1) in the frozen odd source. Conditioning on any nonempty named residue, prefix, or nonnegative coordinate weight covered above raises that probability by at most2M_ell at large N. Thus at ell=N^o(1) this particular factor statistic still has probability N^(-1/2+o(1)). This bound concerns content readout, not every possible real-complement comparison or arithmetic use of the conditioned frames.

The new operation is an exact all-input odd-level coordinate selector for the native two-column scalar Gram. The general-G level-class problem, arbitrary odd-gluing-label constraints, and normalized nonneutral content marks are distinct. No mixing claim for an iterative block chain, useful comparison probability, or quarter-exponent factoring conclusion follows solely from this selector.

Review receipt: author, ROOT and the independent structured-frame reviewer read the complete15954-byte draft,SHA256 `83a5cfda0131000603c4bc4d4cf32b82bc5347f53e30d13fc6aaa2ceab01592c`. Both whole-file reviews passed the physical class-one dictionary, inverse endpoint, full Cartan mixture, explicit operator bound, all-input exact selector and scope. Oh Theorem1.1 and its Xi formula were checked in the primary paper, and Rapinchuk Theorem2.3 was reopened for the exact strong-approximation hypothesis. Publication changes only the opening status and this receipt. The complete final file was read back and its local links and frozen dependency pins checked. Frozen sources remain unchanged.
