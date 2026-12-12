# Exact two-tag quadratic sampler

This is a runnable implementation of `two-squareclass-tags-on-one-hidden-quadratic-parent.md`. It takes no factors. The input promise is **n = pq for distinct odd primes**; balance is not required. Every row tag must have Jacobi sign minus. The two panels share one hidden parent and one normalization. Only the first values and noisy reports are returned, not the parent, coefficients, hidden fair bits, or sampled types.

## Dependencies and execution

Python 3.10 or later, standard library only. Reuse these two previously reviewed modules by import:

* `fejer_aligned_sampler.py`, SHA-256 `3075e0196a2299dbed8f0989f01f988d02e69c6ed6361e1fde81d71093f520f0`, from `/tmp/semiprime-fejer-aligned-implementation`. This implementation uses its exact single-tag sampler, rational coins, unit sampling, Jacobi symbol, and gcd-ticket context.
* `haar_tilted_quadratics.py`, SHA-256 `5a4cb4128ef2b3d7d2b438cf75aeadfc013edbb1ee740bc165cb4ef107ff81e8`, from `/tmp/20261212-haar-second-tilted-quadratic/implementation`. Its `bandwidth_two_noise` uses certified rational sine intervals and lazy random-bit comparisons to sample the mass `(1 + cos(2*pi*e/n))/n` exactly.

No noise or imported sampler implementation is copied here. The import paths can instead point to relocated, hash-matched copies of the two modules. In this workspace:

```sh
export PYTHONPATH=/tmp/semiprime-fejer-aligned-implementation:/tmp/20261212-haar-second-tilted-quadratic/implementation
cd /tmp/semiprime-two-tag-residuosity/implementation
python3 -B two_tag_sampler.py 15 7 2 opposite --m 2 --seed 19
python3 -B check.py
```

Omit `--seed` for `SystemRandom`. The exact-law statements use ideal independent uniform randomness. Explicit PRNG seeds are for replay and smoke checks, not a mathematical exact-randomness guarantee.

## Public functions

```python
from two_tag_sampler import sample_pair, sample_values, FreshTags

# Here 2 is a nonsquare of Jacobi sign +1 modulo 15.
bank = sample_pair(15, 7, 2, "opposite")

# Arbitrary list of Jacobi-minus tags, with one shared parent throughout.
values = sample_values(15, [7, 11, 7, 14])

# A true supplied pseudosquare gives an exact fresh-tag experiment.
source = FreshTags(15, pseudosquare=2)
fresh = source.draw(g=7)
```

`sample_pair(n, g, x, relation, m=None, rng=None, stats=None)` returns `PairSample(values, reports)`, each tuple of length `2*m`, first panel followed by second. Its tags are `g` and `g*x mod n`. Both are Jacobi-minus because `x` must be a Jacobi-plus unit. `relation="square"` promises that x is a square modulo n; `"opposite"` promises that it is a nonsquare. The relation is supplied, not computed or verified by this program. Numerical target representatives with the same two native signs induce the same posted law.

The default is `m = 512*ceil(log2(2*n))` per panel. At this count both relations have polynomial expected bit cost. A smaller explicit positive m still gives the exact supplied-relation law, but the opposite branch has the larger public gate

`eta = min(1, 2*n*(3/5)**m)`,

except that it uses `1/n**2` when the displayed bound is no larger. The resulting bound is polynomial overhead plus `eta*sqrt(n)` times polynomial bit work. Thus small-m examples do not demonstrate the canonical asymptotic cost. The gate trial-divides n only on that branch. The first-value gcd tickets also have the existing rare globally-zero-ticket trial path, of probability `1/n` per ticket.

`sample_values(n, tags, ...)` returns the exact unconditional first-value marginal for any finite list of Jacobi-minus tags, with polynomial expected work. It does not need a squareclass relation. Each prime's parent type is chosen once, on first exposure by a gcd ticket, and is shared across the list. The empty list returns an empty tuple. This routine does not cover arbitrary Jacobi-plus tags: their shared fair bit can couple the two native sites.

`FreshTags(n, pseudosquare=b)` requires a genuine supplied Jacobi-plus nonsquare b for its exact-law claim. Each `draw(g=...)` returns fresh numerical x, g, and the corresponding bank. g can depend on earlier public outputs; if absent, a fresh Jacobi-minus g is generated. The setup b and exponent bit are not returned. Across calls, no new orientation guess is made.

If b is omitted, the object draws one private uniform Jacobi-plus unit. It is a nonsquare with probability exactly one half. **Only conditional on that one good setup is the entire adaptive transcript exact.** Unconditionally this gives the paper's verified-search domination: a capped client which verifies every proposed divisor retains at least half its genuine success probability, with polynomial expected sampling overhead. It is not an unconditional exact chosen-tag sampler. The wrong setup runs the same formal `(m,m)` correction distribution without checking the actual relation; all its branches still terminate almost surely. A caller supplying a false nonsquare promise gets the same mechanical behavior and no exact-law guarantee. An external numerical x not generated in this fashion still needs its own correct relation.

Optional `stats` records algorithmic work, such as gcd-ticket and correction-gate counts. These diagnostics are not additional posterior observables and should not be given to a client as though they belonged to the mathematical source. The distinct-prime promise itself is not certified by the API.

## Implementation checks

The prespecified scope is in `protocol.md`. `check.py` uses rational exhaustive field laws, exact correction identities, and separately labeled seeded smoke paths. The frozen `results.json` records 24 literal local row laws (320 joint entries), 42 shared-parent first-value bank laws (926 entries), 20 residual mixtures, 160 squareclass relation cases, and 16 exact fresh-generator pairs. Executable controls include 36 S-only banks, 48 small-count paired banks, 20 known-type helper banks, both canonical n=15 banks, and 24 fresh-tag banks including a deliberately wrong setup.

The exact checks support the algebra and implementation structure. Seeded output ranges and termination are smoke checks, not empirical evidence for exact distributions. The companion mathematical manuscript separately proves the full posterior and expected-work bounds. No target-size factoring experiment or Git operation is included.
