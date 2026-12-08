# Modulo-three unit counts and selected residuosity

Modulo three, a variable quadratic unit count has a simple exact zero test. After a fixed twist, it decides whether the parameter is a square at every input prime that is two modulo three. On a corresponding semiprime promise this is exactly quadratic residuosity. It supplies no count evaluator and does not assume that a residuosity decision yields a factorization. [Variable unit count](variable-quadratic-unit-counts-factor-every-input.md)

Let N>1 be odd with gcd(N,3)=1. For a unit a modulo N put

    K_a(N) = #{x mod N : gcd(x^2-a,N)=1}.

Only in the proof, write D for the product of the distinct primes p dividing N with p=2 mod3, and E for the product of those with p=1 mod3. Thus DE=rad(N). Empty products are one. These products are not assumed known to the algorithm. Let chi_p denote the Legendre character, and set c=-3 mod N. Quadratic reciprocity gives chi_p(c)=(p/3), so this one public twist is nonsquare at every prime in D and square at every prime in E.

The local count at p^e is p^e if the parameter is nonsquare modulo p, and p^(e-1)(p-2) otherwise. Consequently K_c(N) is always nonzero modulo three. For any unit b, one has the exact equivalence

    K_(cb)(N) != 0 mod3  <=>  chi_p(b)=+1 for every p dividing D.
                                                        (1)

Indeed, for p in D the selected local factor p-2 vanishes modulo three, and selection for cb occurs precisely when chi_p(b)=-1. At primes in E both local alternatives are nonzero modulo three. Multiplicities do not affect (1). A zero-test oracle for the count at cb therefore gives exactly the square-residuosity decision modulo the unknown squarefree divisor D, including when N itself has repeated prime factors.

The nonzero value also has a precise description. On the right-hand event in (1), the local factors at primes in D agree with the factors for c. At a prime in E they differ only when b is nonsquare, in which case their ratio is p/(p-2)=-1 mod3. It follows that

    K_(cb)(N) / K_c(N)
       = chi_rad(N)(b) * 1[b is a square modulo D]  mod3.   (2)

The denominator here is a unit modulo three. The indicator is zero when (1) fails. On its nonzero branch, chi_D(b)=+1, so chi_E(b)=chi_rad(N)(b). Equation (2) holds for every odd N coprime to three. It must not replace chi_rad(N) with the Jacobi symbol (b/N) on general repeated-prime inputs.

For squarefree N the character in (2) is the public Jacobi symbol. Moreover,

    K_c(N) = (-1)^omega(N) = mu(N)  mod3.                 (3)

Each prime contributes -1: p in D contributes p=-1, and p in E contributes p-2=-1. Thus a supplied normalized ratio is exactly the selected residuosity indicator times a public character. Computing the raw count for an arbitrary squarefree input additionally requires the constant mu(N), unless it is supplied or obtained from the baseline query. This constant is not assumed cheaply computable.

On distinct-prime semiprimes N=pq with p,q=2 mod3, D=N and mu(N)=1. If b is a square modulo N then its Jacobi symbol is +1. Hence the exact identity specializes to

    K_(-3b)(N) = 1[b is a square modulo N]  mod3.          (4)

Both directions of this promised source equivalence use polynomial bit work outside the given decision: compute b=-a/3 mod N for an arbitrary unit count parameter a, or query the count at -3b for a residuosity parameter. Nonunit parameters are detected by the defining gcd and are outside the unit-query promise. For Jacobi-negative units the right side of (4) is already zero; the unresolved case is the usual Jacobi-positive residuosity decision. No square root, prime factor, or target-time decision procedure follows from (4). The distinction between deciding residuosity and factoring is explicit in [Voight, section 8](https://jvoight.github.io/articles/quatalgs-051919.pdf#page=34).

The other semiprime residue branches illustrate the scope. If p,q=1 mod3, D=1 and every unit count modulo three is simply the public Jacobi symbol (a/N). If exactly one prime is two modulo three, (1) is the Legendre decision for that unnamed prime; (2) gives the remaining nonzero sign. These statements concern the fixed input and all its unit parameters, not every possible transformation to a new input integer.

Finally, using many small odd moduli can trivially reconstruct an exact count: residues at pairwise coprime moduli with product greater than N determine the unique integer K_a in [1,N]. Ordinary CRT then feeds the existing exact-count receiver. This explains why a more elaborate Walsh or residue-list decoder is unnecessary for that particular conditional interface. It does not provide the small-modulus counts, and (4) identifies a substantive decision problem already present at the first odd prime.

Eight fixed odd inputs, including repeated prime powers, checked 322 unit parameters by direct gcd counting against the zero and normalized-ratio identities. Forty of these checks also lie in the promised two-prime branch of (4). These are subsets of the same fixed fixture, not additional growing-input computations.
