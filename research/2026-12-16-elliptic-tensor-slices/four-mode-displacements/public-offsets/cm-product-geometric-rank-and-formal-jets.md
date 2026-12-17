# Product-group rank, finite supersingular points, and a formal coefficient that separates them

Let N=rs be an odd squarefree semiprime of good reduction for the written elliptic models. A Jacobi choice can certify that a CM curve is supersingular of trace zero at r and ordinary at s. Distinguish geometric statements over the algebraic closure, identities on the actual finite points, and identities in nilpotent algebras. The following bounds apply to different interfaces.

## 1. Geometric rank of a written homomorphism

Let a fixed public N determine abelian schemes A and B and a *global* homomorphism f between them on a base where they have good reduction. These may be products of curves or restrictions of scalars through a finite étale quadratic algebra; written matrices may depend arbitrarily on N. For a prime l different from r and s, smooth good reduction identifies the geometric l-adic Tate modules before and after specialization and identifies the map on them. In every characteristic the rational Tate-module rank of f equals twice the dimension of its abelian image. Consequently its image and kernel dimensions agree in both good fibers. In particular, specialization of a nonzero isogeny cannot create a positive-dimensional kernel. Its kernel *scheme* can become nonreduced; inseparability changes the differential without changing that dimension. Additional endomorphisms in a supersingular endomorphism algebra do not by themselves make an unchosen local endomorphism available as a global numerical operation.

For one quadratic conjugation σ on a restriction of scalars, its geometric action exchanges two factors. In the simplest real-coefficient case a polynomial in [N],σ reduces to a(N)+b(N)σ. Up to 2-primary groups its two actions are multiplication by a+b and a−b on rational trace and twist components. For a CM chart with σασ=bar(α), an explicit adjugate gives

    (bar(α)−βσ)(α+βσ) = [Norm(α)−Norm(β)].

A nonzero integer on the right annihilates the kernel; reduced norm zero is already a globally deficient endomorphism. The same conclusion for general integral homomorphism matrices follows from the Tate-module rank argument. This does not bound an additional rank-dependent nonlinear observation outside that algebra. A proper divisor on a product is already positive-dimensional in many examples; the issue for comparison is identically vanishing on the tested subvariety or an excess dimension of vanishing.

**N-dependent coefficients.** A regular scalar section can specialize identically to zero on just one fiber when its coefficient content vanishes there. In a common flat monomial basis after reduction by the written curve equations and clearing only unit denominators, a polynomial restricts to zero on the whole geometric source exactly when all its reduced coefficients vanish. A genuine one-sided zero gives gcd(N,c_1,...,c_t) equal to that prime. For a unit-regular chart of y_i²=f_i(x_i) the basis with each y_i-degree at most one makes the check explicit. If the source/image subvariety, coordinate ring or divisor specializes differently, an independent regular model or a local defining-ideal test is needed. Generating its reduced coefficients can consume the entire cost of the intended acquisition. The assertion is an arithmetic test for explicitly obtained coefficients; it is not a bound on their extraction.

## 2. Native rational points

For trace-zero reduction over F_r, Frobenius π satisfies π²=−[r]. On E(F_(r²)) this gives [r]P=−P and [N]P=−[s]P. Geometrically [r] has degree r², while [−1] has degree one. A written unit step [N]±σ need not vanish on the finite group either. At N=1007=19·53, E:y²=x³−x has Frobenius traces 0 at 19 and 14 at 53. On the rational, order-10 point (2,5) over F_19, conjugation is the identity and [1007](2,5)=(12,5), different from (2,5) and (2,14). This checks, for example, by the following PARI/GP commands.

    E=ellinit([0,0,0,-1,0],19);
    P=[Mod(2,19),Mod(5,19)];
    [ellap(E,19),ellorder(E,P),lift(ellmul(E,P,1007))]
    ellap(ellinit([0,0,0,-1,0],53),53)

A rational-coefficient operator a(N)+b(N)σ annihilates the entire odd part exactly when the exponents of its rational and anti-invariant summands divide a+b and a−b respectively. In a trace-zero fiber both corresponding F_r curve groups have cardinality r+1. Exact 2-parts can require another check. For independently varying product lanes the restrictions must hold on every lane. This leaves open nongeneric special starts, nonhomomorphic observables, selected nonlinear slices and maps using genuine local data absent from the given global correspondence.

## 3. A single high-order formal coefficient

Use a uniformizer T at the identity with an integral smooth formal group. In characteristic r with a supersingular elliptic reduction, [N](T) factors through T↦T^(r²); this uses height two or the factorization of the p-multiplication morphism through the second relative Frobenius. In the ordinary characteristic s the reduction is Σ_{j≥1} A_j T^(s j) with A_1 nonzero. The height assertions here concern the Frobenius *factorization* of the full endomorphism in integral coordinates, beyond the leading order by itself.

Consider the original scalar with input substitution only, [N](U/(1−cU)). The coefficient of U^N on the r-side is identically zero for every c, because exponents still occur only in multiples of r². On the ordinary side

    [U^N] = Σ_{j=1}^r A_j binom(r−1,j−1) (c^s)^(r−j).

Indeed U^s/(1−c^sU^s) is the s-th power of the input chart. As a polynomial in c^s the expression is nonzero of degree r−1 with leading coefficient A_1. This proof permits either ordering of the two primes. On F_(s²), c↦c^s is a bijection. A uniformly drawn monic quadratic over F_s is irreducible with probability (1−1/s)/2. Conditional on an irreducible algebra and a uniform scalar c in it, the ordinary coefficient is nonzero with probability at least max(0,1−(r−1)/s²). If a bare procedure actually supplies the coefficient as two numerical basis entries mod N, taking their joint gcd with N recovers r on that event. On balanced inputs the conditional nonvanishing probability approaches one. No routine for computing this sparse high coefficient within the desired budget follows from the release theorem.

## 4. Exact obstruction for ordinary small jets, including arbitrary tensor products

Let a black box report [N](z) only for z in the augmentation ideal of

    (Z/N)[t_1,...,t_k]/(t_1^(J_1+1),...,t_k^(J_k+1)),

or in a quotient of this algebra preserving the augmentation. Auxiliary finite étale coefficients, arbitrary many tensor lanes and feedback are allowed. If every J_i<min(r,s), **every such response is exactly zero**. At either native prime p, every monomial of z contains some t_i. Raising z to its p-th power raises the exponents in each individual monomial by p, so each term vanishes, independently of total degree and the number of terms. The full [N] then factors through Frobenius. More generally, at the supersingular prime the same argument requires only J_i<r², while the ordinary prime already becomes accessible at J_i=s: its U^s coefficient in the one-lane identity chart is A_1. Unrestricted pointed substitutions cannot improve the all-zero transcripts on the uniformly small jets. Direct products, adaptive choices and ordinary postprocessing preserve this exact equality with a zero-response oracle. This proves an interface-specific degeneracy, and does not imply a running-time lower bound for compressed algorithms that access higher coefficients directly. A nonzero translation, division by a positive power of the uniformizer retaining formerly unavailable coefficients, or a sparse high Hasse derivative is an additional observation.

## 5. A lower bound on one proposed rational-series shortcut

For E:y²=x³−x in characteristic zero let T₀=(0,0) and t=−x/y. The degree-two t-map identifies exactly P and T₀−P: the latter has coordinates (−1/x,−y/x²). An odd multiplier m preserves this involution since [m]T₀=T₀, so t([m]P)=R_m(t(P)) is rational of degree m². The fiber of t=∞ consists of the two nonzero 2-torsion points (±1,0), with a simple pole at both. No preimage P of these points under [m] is a branch point of t: otherwise [2]P=T₀ implies [2][m]P=T₀, a contradiction. Since [m] is unramified in characteristic zero, R_m has m² distinct geometric poles on the parameter line, one of which is ∞. Thus its coprime polynomial denominator has degree m²−1. Precomposing by any Möbius substitution fixing the origin moves at most one of these poles to infinity, leaving denominator degree at least m²−1.

In particular the Taylor coefficients of this single rational formal series cannot obey an *eventual constant-coefficient linear recurrence* of order less than m²−1 over the coefficient field: multiplying its generating series by a recurrence polynomial produces a polynomial. This rules out a bounded-order rational recurrence for the complete coefficient sequence in characteristic zero, even on an explicit class-number-one CM curve. It does not rule out evaluating one prescribed index, a recurrence whose coefficients vary with the index, or operations special to a composite modulus. Fixed low ordinary jets and a uniformly short constant-coefficient recurrence therefore have precise obstructions of different kinds.

For the underlying abelian variety and formal group facts see Joseph H. Silverman, *The Arithmetic of Elliptic Curves*, 2nd ed., Chapters IV–V; James S. Milne, *Abelian Varieties*, sections on isogenies, torsion and Tate modules.
