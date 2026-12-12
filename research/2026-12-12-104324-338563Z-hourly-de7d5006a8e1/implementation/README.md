# Exact Fejer-aligned quadratic sampler

`fejer_aligned_sampler.py` is a standalone Python implementation. The
default needs only the standard library and uses `SystemRandom`.

```python
from fejer_aligned_sampler import sample

draw = sample(n=35, g=2, h=3, D=5)
print(draw.values)   # S_i = f_i(U), full residues
print(draw.reports)  # f_i(1) + independent Fejer noise, modulo n
```

```sh
python3 -B fejer_aligned_sampler.py 35 2 3 5
python3 -B fejer_aligned_sampler.py 35 2 3 5 --seed 20261212
python3 -B check.py
```

The seeded mode is for reproducible checks. The mathematical exactness
statement assumes independent unbiased bits, not a pseudorandomness claim
about a fixed seed. The optional `--backend flint` uses python-flint/Arb
for certified sine comparisons and is imported only when a nontrivial
noise coin is reached. `check_backend.py` requires that optional package.

## Input and output contract

The input promises that n is a product of two **distinct odd primes** and
that D is at most the prime q on which the Jacobi-minus public unit g has
negative Legendre sign. Neither factor is an input. The code checks the
Jacobi sign, integer ranges and row count. It does not certify the
semiprime or bandwidth promise on its usual fast path. A bandwidth
violation exposed on a rare branch raises `ValueError`; passing a larger
bandwidth otherwise carries no exact-law guarantee. No balance condition
is needed: both orientations of unbalanced inputs satisfy the theorem.

The source is the *likelihood-averaged* tagged law: each row has targets
1 and g raised to an independent hidden fair bit, and these bits are
averaged in the likelihood **before normalization**. All rows share one
uniform unit parent in the underlying model. The implementation returns
only the S values and Fejer reports. It does not return hard bins, the
target bits, coefficients, or the parent. Its diagnostics, if explicitly
requested through `stats={}`, describe work rather than posterior data.

The noise has exactly

    P(E=e) = |sum_{j=0}^{D-1} exp(2*pi*i*j*e/n)|^2 / (n*D).

There is no floating-point approximation in the default sampler. Finite
dyadic enclosures decide a comparison to a continuing random binary
stream. Probability-zero ties do not need a convention.

## Construction and cost

Each S row uses a uniform-residue gcd ticket. At the positive prime a
shared coincidence type is drawn only if needed by a zero proposal;
negative-prime proposals are retained. Outside zero components the value
is the square of a uniform unit. This gives the exact joint S marginal.

Two fresh independent tickets propose negative-prime coincidence with
probability (2q-1)/q^2, followed by the exact acceptance probability
q^2/((2q-1)(q-1)). Thus the rare branch has probability 1/(q-1), independent
of S. A proper gcd supplies both prime factors; a zero ticket permits
trial division. This work is charged: zero-ticket events have probability
at most (h+2)/n and trial division costs O(sqrt(n)) numerical iterations.
All other required factor information comes from proper gcds. The
expected work is polynomial in h and log n; worst-case paths are longer.

On the rare branch the conditional positive-prime coincidence odds are

    2^(number of S_i nonzero modulo p) / (2^(that number) + p - 2).

One type and, if necessary, one generic parent are drawn for the entire
bank. Interpolation produces its conditional Y values; independent exact
Fejer errors are then added. On the common generic-negative branch,
convolution is exactly uniform because D<=q, so reports are independent
uniform residues. At D=1 this holds on both branches and the rare gate is
skipped entirely.

For noise, the envelope is D/n on radii up to floor(n/(2D)), followed by
dyadic radius bands bounded by n/(4*D*r_min^2). Total envelope mass is
less than four. Its rational probabilities are sampled exactly. The
standard-library sine enclosure uses Machin's formula for pi, alternating
rational series and a Lipschitz error bound. The requested comparison
precision has a geometric tail; all guard precision and arithmetic bit
lengths are polynomial in log n. D=n is a separate deterministic-noise
shortcut in the standalone noise API (outside the joint sampler's valid
semiprime bandwidth range).

## Finite evidence

`protocol.md` was written before the first run. `check.py` proves the
small exact local and cyclotomic identities and exercises the concrete
implementation. `results.json` is its recorded stdout; `replay.json`
is a second replay. The empirical total variation statistic is only a
seeded smoke check, not an exactness proof. `backend-protocol.md` declares
the separate optional-backend and unbalanced tests before their execution.

The first run caught an overly strict test constant for the originally
looser envelope. Moving its central cutoff from ceil(n/D) to the natural
crossover floor(n/(2D)) made the claimed bound below four valid. No
posterior formula or output law changed.

Source theorem: `canonical-bins-of-an-aligned-quadratic-evaluation.md`,
18840 bytes, SHA-256
f8b8b449114d02e216578c914bb5bf10577c9a4424f75a0f859a19042a85aacb.
This implementation is staged under /tmp, without a Git or publication
operation. The finite input list consists only of the declared small
fixtures; there is no target-sized factoring experiment.
