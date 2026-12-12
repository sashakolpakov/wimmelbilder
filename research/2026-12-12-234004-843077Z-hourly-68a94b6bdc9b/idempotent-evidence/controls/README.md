# Independent idempotent tensor controls

Both protocols were saved before executing their respective scripts. All filter inputs are public integers; factorization appears only in explicitly named reference grading. These files are public-clear for the parent's authorized checkpoint. They do not implement a global quadratic-tilt sampler.

Replay with python-flint:

```sh
python3 -B check.py
python3 -B sharp_check.py
```

At 192-bit precision each script completed twice with byte-identical output. Main output SHA-256: `07e315d587d6f2b29823fbee3ef8b5e88ab6f62f361a16ae2cffd07f3272a82e`. Sharp output: `0fe5f44e1571ececa9f568ae8bd12a8009f3dadcd3c4008415f3e82b9530f3e8`.

The main suite covers seventeen odd inputs, including primes, prime powers, nonsquarefree products and three-prime products. It checks 35,655 literal binary-product/geometric-amplitude pairs and the same number of normalized CDF cuts, plus 426 direct residual-period sums. Every chosen H is the least power of two with H²>=16n³. For n=35 its actual proper-gcd probability is approximately 0.49998394; n=105 gives approximately 0.74999992. Prime powers have no nontrivial idempotents, though off-root words may still yield proper gcds; these outcomes are retained.

There are 252 unit-difference sparse banks. Direct Gauss averages pass 404 off-diagonal squared-magnitude checks and 1,312 sign-vector lower/upper bounds. For each bank, certified inversion computes the optimal nontrivial-idempotent probability over all complex coefficients. A separate full-site evaluation of the maximizing vector verifies this value. Maxima are only over the declared small frequency menu, not all possible banks. The long tensor's H-term Fourier expansion is never subjected to a sparse bound with a negative denominator. The nonunit pair (0,5) at n=35 has Gauss squared magnitude 1/7, rather than 1/35, and its public frequency difference immediately exposes factor 5.

The sharp addition checks nine squarefree inputs at the first dyadic H>=n. It verifies the exact full Dirichlet Parseval total and the fiber leakage bound. Five nonsquarefree countercontrols exhibit fibers larger than 2^omega, so the squarefree premise cannot be silently removed. Across 949 heights on seven balanced distinct semiprimes, every actual proper-gcd probability satisfies 60 sqrt(H/n), including proper gcds from off-root words. The largest measured ratio in this cohort is approximately 1.91346 at n=437,H=1. This is an observed value, not a sharper universal theorem.

The initial sharp numerical attempt failed from rectangular complex-ball wrapping in repeated unit-circle multiplication. `initial-sharp-attempt.md` preserves the issue. The correction uses exact residue-indexed roots in the same literal sum. No fixture, assertion or precision was changed. Both final replays use the corrected code.

Proof scope independently checked: for squarefree n, every Q-fiber has at most R=2^omega(n) points, so off-root mass is at most R*s*(n-s)/H². For n<=H<2n this is at most R/8, yielding nontrivial-root probability at least (8/9)(1-2/R). For balanced n=pq, p>=sqrt(n)/2, the raw proper-gcd numerator is at most 4+2(p+q)/H. Small H uses the consecutive unit-difference Gram bound. At larger H the integer sites 0<=u<=floor(sqrt(n/H)/2) each have weight at least 8/pi², giving total at least (4/pi²)sqrt(n/H). The resulting constant 6pi² is less than 60. These are forward bounds on the fully specified law, not acquisition or runtime lower bounds for arbitrary factoring algorithms.
