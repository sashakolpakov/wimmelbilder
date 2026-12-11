# Native quartic prime transport with an exact unit sector

LOCAL symbolic discussion. This is a native fixed-degree specialization of the supplied prime-transport and logarithmic-corridor sources, not a second arbitrary-order theorem. No arithmetic experiment, class-number evaluation or factorization of the input is used.

Let N>1 be odd and nonsquare; perfect squares can first be split by an integer-root test. Put F=Q(sqrt2), R=Z[sqrt2], pi0=2-sqrt2, K=F(w), w^2=-N pi0, and S=R[w]. Supply a nonzero integral invertible S-ideal B by an integer basis. A Las Vegas polynomial-bit algorithm returns either

    B Q=alpha S,       or       B P Q=alpha S,                     (1)

where P,Q are explicit invertible S-primes of distinct rational prime norms in one common interval (X,2X], away from2N and any supplied finite forbidden support. The element alpha is explicit and integral. One may take log X=O(log(2N)+log(s+2)), with an effective absolute implied constant, where s is total written input bit length. Output and principalizer bits are polynomial in s+log N. The two rational prime norms differ by less than a factor two. No maximal order or class group is computed.

A single-class branch has an exact law: conditional on returning a prime, it is uniform among the eligible primes in the supplied inverse class and interval. Its polynomial acceptance guarantee holds for every analytically good class; an unknown exceptional class need not be good. The complete one-or-two-prime algorithm has polynomial expected work in all cases. Neither statement supplies a canonical class key or an odd-image reduction.

## 1. Sources and original-order data

Read source pins:

- `/tmp/logarithmic-sampling-for-power-residue-symbols-with-varying-cyclotomic-degree-discussion.md`,11849 bytes, SHA256704756568e31f45da5537f4ab91bab74651e99bf82c362005d9723d3332b48ba.
- `/tmp/prime-ideal-ray-transport-with-unit-powers-and-algebraic-numerators-discussion.md`,14492 bytes, SHA256af6a96fe2fbb661981fc77c5077dfbf050e75b6bf5ad88891c1dd83db7525a1a.

Native order facts come from `/tmp/positive-character-values-and-the-written-class-number-at-all-input-primes-discussion.md`,12359 bytes, SHA256b503da1f8a8ac15f3d068f490d4b4cc1d89dc690793ac15ddf5b9f5821fb826d. In particular

    disc(S)=2^11 N^2,
    S^times=O_K^times=R^times={+-epsilon^j:j in Z}, epsilon=1+sqrt2,
    h_S=|Pic(S)| <= C N log^2(2N).                                (2)

The last inequality is a bound, not an acquired value: 2h_S=(16N/pi^2)|L(1,kappa_written)|^2, and periodic partial summation bounds the L-value by O(log(2N)).

K is cyclic quartic with unique quadratic subfield F and roots of unity +-1. A maximal-order unit u has u/tau(u) a root of unity by the CM absolute values. The minus case puts u in wF. At the dyadic place w has odd valuation and every F element has even valuation, so it cannot be a unit. Thus all maximal units are real, giving the original-order unit equality. The relative discriminant of1,w is4(-N pi0); its norm gives disc(S)=8^2*32N^2.

In the proof write N=n f^2, n squarefree. The maximal order D is R[w/f], and the conductor of S in D is fD. Thus ND is contained in that conductor. The ring class field for Pic(S) is a quotient of the maximal-order ray class field modulo ND; all its Hecke-character conductor norms are at most N^4, and disc(D)<=disc(S). These are proof bounds; neither D nor f is computed. [Kopp--Lagarias, Theorems1.2--1.3](https://arxiv.org/pdf/2212.09177#page=4).

## 2. Short ideals and the exact sector

All operations stay in S. Check invertibility by computing B^-1 and verifying B B^-1=S. The positive rational trace form is Tr_(K/Q)(x tau(y)). Four-dimensional LLL on B^-1 gives a nonzero gamma with

    J=gamma B integral and invertible, Norm(J)<=C0 sqrt(disc S)<=C1 N. (3)

The trace-metric covolume of B^-1 is sqrt(disc S)/Norm(B). The LLL length bound, followed by |Norm(gamma)|<=(Tr(gamma tau(gamma))/4)^2, proves(3). J and gamma have polynomial bit length. Only rational Gram matrices and original-order lattice arithmetic are used.

For nonzero alpha write alpha tau(alpha)=a+b sqrt2. Both real embeddings are positive. Multiplication by epsilon changes this norm by epsilon^2=3+2sqrt2. The half-open sector

    0 <= 3b < 2a                                                (4)

is a fundamental domain: the ratio of the positive embeddings lies in[1,epsilon^4). Every principal ideal therefore has exactly two generators +-alpha satisfying(4). Boundaries use the half-open convention. The test is exact rational arithmetic in F, without logarithms or regulator computation.

Fix a reduced integral invertible ideal J, b_J=Norm(J). Sample alpha in J and accept only when(4) holds and Q=alpha J^-1 has rational prime norm ell in(X,2X], outside the forbidden support. The quotient and its norm are checked exactly. A prime Q in class -[J] has exactly two accepted alpha: principalizers of JQ differ by S-units.

Use one complex embedding over each real place and their four real coordinates. An HNF basis for J has coefficient entries bounded by b_J, and the S embedding matrix has entries O(sqrt N). Its fundamental cell has diameter O(sqrt N b_J) and volume det_J=sqrt(disc S)b_J/4. The norm band and sector bound accepted alpha coordinates by epsilon(2Xb_J)^(1/4). Choose a power-of-two H within fixed constant multiples of(Xb_J)^(1/4), exceeding this bound. Take X large enough that cell diameter<=H; by(3), X>=C N^6 suffices. Every cell anchored at an accepted alpha lies entirely in[-2H,2H]^4.

Draw a uniform point in that cube by random binary expansions, floor its coordinates in the J-basis, and return the lattice point alpha. Every accepted alpha has probability det_J/(4H)^4. Thus every eligible prime in the inverse class has the same probability

    2 det_J/(4H)^4 >= c sqrt(disc S)/X.                            (5)

Reject other points. Conditional on success, this is exact uniformity without a prime-count normalizer.

Certified interval arithmetic on explicit quadratic radicals implements the floor. Basis and inverse-basis sizes have polynomial bit length. Conditioning on three cube coordinates bounds the probability that a row value lies within2^-t of an integer by2^(P-t), for a public polynomial P in the written bit sizes. Polynomial starting precision and refinement therefore have polynomial expected cost. Sector, norm and primality tests are exact. This is the source's equal-cell argument with an exact algebraic sector.

## 3. Good-class counting and two-prime completion

Apply [Thorner--Zaman, Theorem1.4](https://msp.org/ant/2019/13-5/ant-v13-n5-p02-s.pdf#page=5) to the ring class field over K, with its whole abelian group Pic(S). The base degree is4, base discriminant<=2^11 N^2, and maximum Hecke conductor norm<=N^4. This bounds the analytic parameters without constructing that field.

If there is a nontrivial exceptional real character xi on Pic(S), call xi(c)=-1 good. At both endpoints the relative error can be made a sufficiently small absolute constant with X a sufficiently large fixed power of2N. Every good class then contains at least c X/(h_S log X) prime ideals in(X,2X]. If the exceptional character is trivial, its zero comes from zeta_K. In the Dirichlet factorization of this cyclic quartic zeta, the nonreal quartic factors occur in a conjugate pair and cannot supply the single simple exceptional zero. The only possible real quadratic factor is the fixed L(s,chi8), which has an absolute effective zero gap. Increasing the same absolute window constant makes its contribution negligible, so all classes are good. Absence of a zero also makes every class good.

Prime ideals of rational residue degree greater than one contribute O(sqrt X) in total. Excluding primes over2N and over any supplied integer of bit length<=s removes O(s+log N) ideals. By(2), these losses are smaller than the good-class bound when X is a sufficiently large fixed power of2N(s+2). Hence the rational-prime-norm eligible count in each good class is still at least c X/(h_S log X). Combining with(5) gives

    Pr(single trial succeeds in a good class)
      >= c sqrt(disc S)/(h_S log X)
      >= c/(log^2(2N) log X).                                   (6)

To handle every class, use two bounded arms, chosen with equal probability per round. Keep J=gamma B from(3). The first arm makes one trial on J. The second proposes one uniformly random rational integer ell in(X,2X], rejects forbidden support, tests primality and full splitting in K, and if successful chooses one of its four degree-one primes P uniformly. Away from2N, factor W^4+4NW^2+2N^2 modulo ell; each root r gives sqrt2=(r^2+2N)/N and hence the explicit S-prime. Finite-field factoring in degree4 is Las Vegas polynomial-bit work.

In the nontrivial exceptional case, summing the good-class prime bound over half the classes gives at least c X/log X good degree-one primes. Every one has raw proposal probability1/(4X), with dyadic integer X. Thus a favorable P occurs with probability at least c/log X, without identifying xi. If the first target class is adverse, xi([B])=1 and such a P makes the target inverse class of BP good.

Reduce JP again by(3): J2=delta JP has norm<=C1 N. Make ONE sector trial on J2 in the same window, excluding the already chosen rational ell. If it returns Q with J2 Q=eta S, then

    B P Q = (eta/(delta gamma))S.

The quotient element is computed in K and checked by exact ideal equality; since BPQ is integral, it is in S. The first arm similarly returns BQ=(eta/gamma)S. Both corrections have polynomial bits, and both prime norms use the same window. No second-arm loop is allowed to remain attached indefinitely to a possibly adverse P.

The overall success probability per bounded round is at least c/(log^2(2N)(log X)^2). Each round uses polynomial-bit work, and all random floor refinements have polynomial expected work. Hence the total expected work is polynomial in s+log N. The raw P and returned Q need not have a uniform joint pair law; the exact conditional uniformity claim is for the single-class trial with its fixed reduced input. The nontrivial exceptional-character sign is never assumed known.

## 4. What the operation supplies

The relation(1) is a concrete support compression. It replaces a supplied ideal class by the inverse class of a prime or a balanced product of two primes, with an explicit original-order principalizer. The quotient Norm(alpha)/Norm(B) is exactly the returned rational prime or product of two primes. Repeated input-prime multiplicities and an unknown maximal order cause no omitted conductor relation: all identities are checked in S.

If the incoming class is Haar, the class of the returned product is its inverse and is therefore Haar as well. This is a pathwise class equality, not a claim that the individual returned primes are Haar classes. The algorithm terminates for each input class, so it does not condition the input bank by discarding adverse classes. Conditioning afterwards on one-prime versus two-prime output is not asserted to preserve that law.

The operation does not shrink an odd image. Keeping the prime product as one class variable merely replaces c by -c. If a relation uses m newly added prime columns, m=1 or2, its coefficients on those columns are1. It increases the written relation rank by one while increasing support by m. Eliminating that row recovers the previous class problem, together with a free new prime direction when m=2. A reused prime may close a relation, but no reuse or useful rank probability is inferred.

Uniform single-class prime labels are not canonical labels. If a class has M_C eligible primes in the window, two independent accepted draws coincide with probability exactly1/M_C. In a good class M_C is comparable to X/(h_S log X); neither its size nor the unknown equality of unrelated input classes disappears. The present window and rejection proof therefore do not give class hashing or an image-birthday improvement. Likewise the success-rate bounds can inform coarse statistical class-number estimates, but do not evaluate h_S, its odd part, or its residue modulo N. The remaining all-input L[1/4] odd-residual acquisition requirement is unchanged.

## 5. Native dyadic degree: a separately priced corollary

This section applies the already supplied logarithmic-corridor proof to the native dyadic family. It does not repeat the arbitrary-field construction, nor extend the exact uniform sector law beyond h=2. Its additional input source is `/tmp/dyadic-real-cyclotomic-bases-and-polynomial-degree-invariant-class-sampling-discussion.md`,23751 bytes, SHA2567b32f53415e01516bdd686edc2c1f30cc0a18bec206694e92632c940c6a781c0.

Let h=2^(t-2)>=2, F=Q(zeta_(2^t))^+, B=O_F=Z[theta], pi0=2-theta, K=F(w), w^2=-N pi0 and S=B[w]. Here [K:Q]=2h, N is odd and nonsquare, and supplied ideals are integral and invertible in S. The held field is unchanged during transport. The native source proves

    Delta_S=Delta_B^2*4^h*2*N^h,   log Delta_B=O(h log(2h)),
    D^times=S^times=B^times,       mu(K)={+-1}.                    (7)

Proof-only N=n f^2 gives D=B[w/f], conductor fD and [D:S]=f^h. As before ND is contained in the conductor, so every ring-class Hecke conductor has norm at most N^(2h). The base degree in Thorner--Zaman is2h. K/Q is cyclic with unique quadratic subfield Qsqrt2, so its possible trivial-class simple exceptional zero again has the fixed quadratic gap. Nontrivial adverse classes use the same bounded second arm.

Real norms of circular units from Q(zeta_(4h)), including conductor divisors, give a full-rank B-unit sublattice. The source's even-character argument proves the spanning statement; each embedding logarithm is O(log(2h)). Taking real norms only doubles these logarithms. An independent subfamily therefore gives a covering radius polynomial in h times log(2h). No independent subfamily, full unit presentation, circular-unit index or regulator needs to be computed by the sampler: this bound is used to set the corridor width. The full unit log lattice contains the sublattice.

Use u_i=log|sigma_i(alpha)|^2, one complex embedding per pair. The covolume of the full unit lattice in the first h-1 coordinates is the standard CM regulator R_K. Since the shared unit group is B^times,

    R_K=2^(h-1) R_B,                                             (8)

under the usual real regulator convention. In particular R_B cannot silently replace R_K in the following equality.

Choose T polynomial in h and log(2h), exceeding the source's Voronoi-cell margin by a sufficiently large multiple of h. For any prime Q in the inverse class of an ideal I, with norm in(5X/4,7X/4], the number of eligible generators alpha of IQ is at least c(2T)^(h-1)*2/R_K. In the source corridor, the exact region volume is pi^h X Norm(I)(2T)^(h-1), while a lattice cell has volume2^(-h)sqrt(Delta_S)Norm(I). Thus the good-class success probability is at least

    c sqrt(Delta_S)*2 / ((2pi)^h h_S R_K log X)
      = c / (kappa_K E_S log X),                                (9)

where kappa_K is the residue of zeta_K at1 and E_S=h_S/(h_D f^h). The constants2, (2pi)^h and R_K in this cancellation are retained explicitly: the maximal analytic class-number formula is kappa_K=(2pi)^h h_D R_K/(2 sqrt(Delta_D)), and sqrt(Delta_S)=f^h sqrt(Delta_D). All these quantities are used only in the proof.

There is no hidden unit index. The original and maximal unit groups agree, so the conductor exact sequence gives

    E_S=product_{p|f,p not|n} product_{lambda|p in B}
                 (1-epsilon_lambda/Norm(lambda)),                (10)

where epsilon_lambda is1 for splitting and -1 for inertness in K/F. Primes dividing n are ramified and contribute exactly the removed factor f^h. Since odd rational primes are unramified in B,

    0<E_S <= product_{p|N}(1+1/p)^h <= (1+log N)^h.               (11)

The last inequality follows already by bounding the reciprocal-divisor sum by the full harmonic sum. K is abelian of degree2h and conductor O(hN). Each of its2h-1 nontrivial primitive Dirichlet factors has |L(1,chi)|<=C log(ChN), by periodic partial summation. Therefore

    kappa_K <= (C log(ChN))^(2h-1).                              (12)

The full dimensional constants of the corridor cancel in(9); no unpriced volume ratio exponential in h log N is inserted.

Trace-form LLL in dimension2h reduces any supplied invertible ideal to integral norm at most2^(O(h^2))*sqrt(Delta_S). Its LOGARITHM, and all correction bit lengths, are polynomial in h and the written input bits. The power-basis embedding entries are at most2^(O(h))*sqrt N. HNF cell diameters, the corridor's last logarithmic coordinate, and inverse-basis interval bounds therefore have polynomial bit length. The source's guarded-cell and floor-refinement argument applies with log X polynomial in h, log N and log(s+2). Minkowski's ideal bound and the elementary divisor-count bound give a polynomial bound for log h_S as well, so removal of higher-degree and forbidden primes fits that same window. The norms of the actual primes may be numerically large; their written bit length is charged.

Reduce both I and IP to that common norm cap. A common window then works in both arms. The favorable raw degree-one prime has probability at least c/(h log X); finite-field factoring in degree2h and all interval/arithmetic costs are polynomial in the written bits. Equations(9)--(12) yield the conservative expected invoice

    exp(O(h log(2h)+h log log(ChN))) * poly(total written bits).    (13)

The output remains a prime or a balanced pair with an explicit S-principalizer. In particular(13) fits the quarter exponent Q_N=(log N)^(1/4)(loglog N)^(3/4) when h log(2h)+h loglog(ChN)=O(Q_N) and the supplied data have polynomial bit length in log N. This does not enlarge the field's coefficients or hide a CRT parameter redesign. It enlarges only ideal and prime descriptions to their stated polynomial bit size.

The corridor counts many generators and supplies a lower probability bound, not the h=2 exact uniform-prime law. The class-preserving and relation-rank scope from Section4 remains unchanged in every degree. In particular no bound on the surviving odd image, or new initial full-rank relation lattice, follows from(13).
