# Independent projection audit and exact finite check

This is a temporary research receipt, not a publication. The public least-prime probe source was read in full. No arithmetic target was run or factored. The two synthetic fixtures and all tested projections were fixed in PLAN.md before the exact check.

## Outcome of the finite check

All assertions in check.py passed. The first fixture has 192 units modulo 520, split equally between the two sign fibers. The second has 172032 units modulo 769080, split equally between four fibers. Every projected distribution agrees exactly with the F2 character-restriction rank formula, and every periodic lift agrees with that formula as well. Multiplicative sign correction has exactly 2^t preimages per target unit in both fixtures.

The checks distinguish two important qualifications. In the second fixture, modulus 65 contains both private primes of the first row but still has an exactly uniform projection: containing a private pair is necessary for bias, not sufficient. In the first fixture, the periodic lift modulo 25 is uniform, while reducing the canonical representative in [0,520) modulo 25 has TV 17/240 from uniform. Thus a theorem about arbitrary canonical residue projections needs a boundary estimate.

The run took 4.604857958154753 seconds. It did not test asymptotic prime-pool frequencies. The synthetic private primes need only be 1 modulo 4 and do not model the original pool's 5 modulo 24 constraint.

| File | Bytes | SHA-256 |
|---|---:|---|
| PLAN.md | 1661 | 16fe6b835626d6a5341f2fdc893815d1cd50992063a8fac62ffa74bbf8f729aa |
| check.py | 5180 | 6f5780e62f79ea3221db16a31e02042d0be23341d52aa2eb1d83659f00ffb312 |
| results.json | 64773 | f0aa27302de789c88d6f51b6ee6f7a9624234520a455ca401abac01f65e62752 |

## Private-prime projection statement

Write t for the number of rows. Conditional on the held unit u, the saved sampler gives pair probabilities O(m^-2), and its eligible R cells have size at least C_min=N^(1/2-o(1)). Endpoint collisions cost O(t^2/m). A pool endpoint ell>T can divide R in [T,2T] only when R=ell, so endpoint-versus-R collisions cost O(t^2/C_min), including the endpoint's own row. Thus all endpoints are private with failure N^(-1/2+o(1)) when t=O(log N).

On that event, choose P=8 rad(product H_i), or any known multiple such as 8 product H_i. Each row has a private odd character coordinate. The characters are independent. Uniform units conditioned on any specified t-sign vector project to Haar units modulo g|P whenever at least one private endpoint per row is omitted from g.

More generally, write the t characters as rows over the Legendre coordinates and the two 2-adic coordinates. If the matrix on unobserved coordinates has rank r, the observed pushforward is uniform on a fraction 2^(-(t-r)) of the unit residues. Its TV from Haar is exactly 1-2^(-(t-r)). Equivalently, bias occurs exactly when a nonempty product character has conductor dividing g. Bias therefore requires both private primes of at least one row to divide g, giving g>N/64.

For arbitrary J, this exact assertion applies to g=gcd(P,J), or to a uniform periodic lift to lcm(P,J). Same-word readings at J_1,...,J_s are controlled by their lcm. Independent marginal samples erase the correlations; one cannot replace coupled samples by them merely because every individual marginal is Haar. The exact full conditioned law itself remains efficiently samplable.

## Unfactored long-row alternative

Fix a held unit 1<=u<N and independently choose H_i=u+Nk_i, 0<=k_i<K=N^B. Each H_i<NK. Every native prime sign is fixed by u. For an odd r<=sqrt(N) with an external prime in its squarefree core, the complete k-period of (H_i/r) has mean zero. Consequently its negative probability is at most 1/2+O(sqrt(N)/K). This is elementary periodicity, and sufficiently many O(log N) rows eliminate all external-core candidates with high probability.

For any fixed nonempty subset, expose all rows except one and denote their product by A. The condition sf(AH_i)<=D puts H_i into at most D square classes. Each class contains at most sqrt(NK) positive integers below NK. Thus

    Pr(exists nonempty S: sf(product_{i in S} H_i)<=D)
       <= (2^t-1) D sqrt(N/K).

For t<=C log N and any fixed polynomial D=N^d, increasing the fixed constant B makes this probability an arbitrarily small inverse power of N. No row factorization is used in this argument. The primitive quadratic conductor of a nonsquare positive integer is at least its squarefree part.

Set P=8 product H_i. Exact sampling of its full hard sign law needs no factorization either. Draw uniform units modulo P by gcd rejection, evaluate their t Jacobi signs, and collect t+s such words. If the sign vectors span F2^t, retain a basis; otherwise restart or report acquisition failure under the declared cap. On the good event above, failure to span has probability less than 2^-s. For a fresh Haar unit r, multiply by the appropriate product of retained basis words to change its sign vector to the requested one. Each initial sign coset maps bijectively onto the target coset, so the output is exactly uniform on the target fiber. Full rank is directly certified. Unit rejection, Gaussian elimination and all Jacobi evaluations take expected polynomial bit work; phi(P)/P>=1/(1+omega(P)) suffices for the rejection bound. A factored-numerator reader premise does not automatically extend to this unfactored source.

## Arbitrary canonical projections on the nonminimal period

Let mu_sigma be this sign-conditioned law on canonical units 0<=r<P and mu_0 the unconditioned Haar unit law. Suppose every nonempty product character has primitive conductor f>D. Then, uniformly in the integer J>=1,

    TV(mu_sigma mod J, mu_0 mod J)
       <= C J(2^t-1) log^2(2P)/sqrt(D),

with the right side capped at one. This is a bound, not exact Haar.

To prove it, for a primitive quadratic character of conductor f inducing a character on U(P), every normalized additive Fourier coefficient has magnitude at most sqrt(f)/phi(f). Prime-power factorization proves this directly: conductor primes give lifted primitive Gauss sums, while additional primes give normalized Ramanujan factors of magnitude at most one. Also sqrt(f)/phi(f)<=(1+log_2 P)/sqrt(D). The normalized additive Fourier l1 norm of a canonical residue-class indicator r=a mod J on [0,P) is O(log(2P)). Indeed its support is a finite progression; after gcd(P,J) reduction this is the standard Dirichlet-kernel sum. Expand the sign-conditioned density as product_i(1+sigma_i chi_i), bound each nonconstant character term, and sum over the J residue classes.

For comparison with the uniform admissible lift modulo J, put g=gcd(P,J). Inclusion-exclusion gives, for every residue a coprime to g,

    #{0<=r<P: gcd(r,P)=1, r=a mod J}
       = phi(P) g/(J phi(g)) + O(2^omega(P)).

Thus baseline TV is at most J 2^omega(P)/(2 phi(P)). The good event makes P large; the elementary estimate 2^omega(P)/phi(P)=P^(-1+o(1)) then makes this negligible for fixed-polynomial J with sufficiently large fixed d. In particular, choosing d and then B large enough makes all J<=N^c have inverse-polynomially small canonical TV. Exact Haar modulo gcd(P,J) already follows from sf(product)>2J, because otherwise all odd conductor primes could not fit into J.

None of these results supplies conditioning on a short interval such as [3,sqrt(N)]. The global periodic sampler and the short-window witness search remain different operations.
