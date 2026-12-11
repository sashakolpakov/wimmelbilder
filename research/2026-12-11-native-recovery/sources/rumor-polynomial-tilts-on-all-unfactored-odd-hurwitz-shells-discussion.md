# Polynomial tilts on all unfactored odd Hurwitz shells

LOCAL constructive corollary. Given any odd positive binary integer n and a rational complex polynomial F in four physical quaternion coordinates, of numerical degree D, one can draw EXACTLY from the norm-n Hurwitz shell with weights |F|^2 in expected poly(D,log(n+2),coefficient data) bit work, or report that its total weight is zero. No factorization of n is supplied. The same statement holds for a rational real polynomial G supplied with the premise of nonnegativity on the whole real radius-sqrt(n) sphere. This is an actual positive physical sampler, not an exact acquisition of its scalar normalizer, a hard trace conditional, or an all-input L_N[1/4,O(1)] factoring algorithm.

## 1. The two acquired dependencies

The uniform reference source is [Primitive seeds and uniform four-square conditionals](/tmp/rumor-primitive-seeds-and-uniform-four-square-conditionals-v2.md), 11557 bytes, SHA256 75887683cb40a4185471ed506adf54e9790ba6aa2ad9267bd967da8582b1e053. It gives an unconditional expected-polynomial exact integer four-square draw for every n, with the full cost of its rare trial-division branches included. For odd n, multiplying such a draw by a uniform Hurwitz unit yields the uniform FULL Hurwitz shell

    S_n={alpha in O: Nr(alpha)=n},  |S_n|=24 sigma_1(n).          (1)

Every target has the same eight preimages under that unit-completion map. The scalar sigma_1(n) in (1) is used only to prove the law and is not computed.

The primitive-seed point in that dependency was checked directly in [Pollack--Treviño, Section 4, Lemmas 2 and 5](https://campus.lakeforest.edu/trevino/finding4squares.pdf). The accepted auxiliary quaternion has two coprime coordinates, which prevents a central odd-prime divisor of its right gcd with the target. Reinserting the removed Gaussian prime powers in a single orientation preserves primitiveness because the cofactor norm is coprime to their norms. The dependency's paired gcd ticket samples each potential content prime with probability p^(-2), then thins to the exact local content probability. Its expected trial work is bounded by poly(log n)(1+sum_(p|n)1/p). Thus the reference source does not conceal a complete factorization on its usual path.

The angular dependency is [Physical angular Grams and polynomial tilts on Hurwitz shells](/tmp/rumor-physical-angular-grams-and-polynomial-tilts-on-hurwitz-shells-discussion.md), 16015 bytes, SHA256 6137b4e44bfb4f05415593e3131a473adbd4c9d4a25597500ca2190c4dfc3c2f. Its unit-projector proof, Haar reproducing kernels, rational sphere moments and exact rejection mechanism remain fixed. We extend only its good-index operator bound from prime or distinct-semiprime norms to every odd norm. No duplicate primitive-seed or content-mixture construction is asserted here.

## 2. The all-odd spectral estimate

Let nu_n be the uniform measure on alpha/sqrt(n), alpha in S_n, and let rho_j=Sym^j(C^2). As in the angular dependency, its homogeneous Brandt coefficient is B_j(n), and B_j(1)=Pi_U is the projector to Hurwitz-unit invariants. For j>0, its weighted-theta entries are cuspidal of weight j+2 at level 2. The full good-index Hecke relations, including prime powers and coprime multiplicativity, follow from [Pizer, Propositions 2.22--2.23](https://wstein.org/papers/bib/pizer-algorithm_for_computing_modular_forms_on_gamma0.pdf). These operators commute and are Hermitian on im(Pi_U), so use a simultaneous eigenvector there. Its scalar theta series has first coefficient one and the corresponding Hecke eigenvalues. Deligne's good-prime bounds therefore imply, for every odd n,

    ||B_j(n)||_op <= tau(n) n^((j+1)/2),
    ||nu_hat_n(j)||_op <= tau(n) sqrt(n)/sigma_1(n)
                       <= tau(n)/sqrt(n), j>=1.                (2)

Indeed at p^a the usual two Satake roots have absolute value p^((j+1)/2), so the coefficient is a sum of a+1 terms of that size to the ath power. Multiply these inequalities over p^a||n. Odd j vanish by -1 in the unit group; the constant representation is exactly one. The prime factors and simultaneous eigenbasis occur only in the proof. The algorithm computes neither. Peter--Weyl consequently gives the same bound for the full mean-zero convolution operator on L2(SU(2)).

For a public bound that does not require tau(n), use the elementary inequality

    tau(n) <= 32 n^(1/4), n odd.                              (3)

For each p>=17 and a>=1, a+1<=2^a<=p^(a/4). For each of the five remaining odd primes 3,5,7,11,13, use a+1<=2 p^(a/4). The latter follows by checking a=0,1,2,3 and then noting that successive ratios are at most 5/4<3^(1/4). Multiplying at most five exceptional factors proves (3). Thus the fully input-computable spectral bound is

    epsilon(n)=32 n^(-1/4).                                   (4)

This deliberately coarse inequality suffices for the exact algorithm. Sharper divisor bounds improve the displayed asymptotics but are unnecessary for its resource invoice.

## 3. Relative Gram bound and an exact public gate

Let V_D be the restrictions of degree-at-most-D coordinate polynomials to S^3, and put

    K_D=(D+1)(D+2)(2D+3)/6,
    A_D=K_D (K_(2D)-1),
    eta_D(n)=32 n^(-1/4) sqrt(A_D).                            (5)

The angular proof applies without change to give, simultaneously for every f in V_D,

    |nu_n(|f|^2)-sigma(|f|^2)| <= eta_D(n) sigma(|f|^2).        (6)

Hence every written coordinate bank has a relative PSD Gram comparison, uniformly over every complex coefficient direction, whenever the right side is informative. In particular eta_D<=1/2 is equivalent to the exact integer comparison

    n >= (4096 A_D)^2.                                        (7)

No floating-point bound or unknown tau(n) is needed to test this sufficient gate. For D=0, A_D=0 and the comparison is exact. For globally nonnegative G in V_D, its relative error is bounded by epsilon(n)sqrt(K_D(K_D-1)), which is no larger than (5), so the same gate works.

## 4. Exact sampling in both size regimes

Suppose first that (7) holds. Compute exactly the rational Haar integral

    Z_0=int_(g in S^3) |F(sqrt(n)g)|^2 d sigma(g).

The even-monomial formula in the angular dependency prices this in polynomial bit work. If Z_0=0, F vanishes on the sphere and the requested shell law is zero. Otherwise K_D Z_0 bounds |F|^2 pointwise on that sphere. Draw alpha uniformly from (1) using the acquired all-input source and accept with rational probability |F(alpha)|^2/(K_D Z_0). Equation (6) proves acceptance at least 1/(2K_D). This gives the exact law in O(K_D) expected reference draws. In the globally nonnegative case use Z_0=int G and the rational probability G(alpha)/(K_D Z_0), with the positivity premise explicitly retained.

If (7) fails, then n<(4096 A_D)^2=poly(D). Enumerate the actual Hurwitz shell in its containing coordinate box, using integer or half-integer coordinates with the correct parity condition, and retain exact norm n. This has polynomially many sites in D; even enumerating the four-coordinate box costs O((n+1)^2)=poly(D). Evaluate the rational nonnegative weights exactly. Return the zero-law report if their sum is zero; otherwise draw from the finite rational categorical distribution. All coordinates, weights, common denominators and output lengths have polynomial bit size in D, log(n+2) and the written coefficient data. This fallback is allowed precisely because D is a numerical parameter; a sparse binary exponent is not free.

These two regimes prove the stated expected polynomial-cost sampler for every odd n and every numerical D. The large-input branch never evaluates sigma_1(n), a shell moment or an unknown-index Hecke coefficient. The small-input branch may compute its finite normalizer by enumeration because that entire inventory is already polynomial in the charged degree. The zero-law branches are exact, including the possibility that a nonzero polynomial vanishes on the finite shell in the small regime.

## 5. What the source does and does not concentrate

Under (7), every individual point in the square-tilted shell has probability at most

    2K_D/[24 sigma_1(n)] <= K_D/(12n).                         (8)

Every prescribed reduced-trace slice has at most r_3(4n-t^2) elements when 4n-t^2>0, at most one when it is zero, and none when it is negative. The angular dependency's uniform r_3 bound therefore gives slice probability O(K_D log^2(2n)/sqrt(n)), including square n and the possible two central endpoint slices. A list of slices is charged by its length. These bounds include arbitrary full-input-dependent polynomial coefficients chosen before the physical draw.

For log n=Theta(log N) and D=exp(O(Q_N)), where Q_N=(log N)^(1/4)(log log N)^(3/4), the gate eventually holds and the algorithm has exp(O(Q_N)) expected work. It is an acquired all-input operation at that budget. Nevertheless its individual-point probabilities are at most n^(-1+o(1)), and its single trace-slice probabilities at most n^(-1/2+o(1)). It therefore supplies no useful concentration theorem for the factoring target by itself. Signed fine readouts, special non-polynomial laws, and separately acquired conditional restrictions remain different operations.

All work is LOCAL and symbolic. The cited dependency bytes were read in full, and the primitive-seed primary passages were inspected directly. No arithmetic experiments, executable mathematical tests, Git changes or publication were performed.
