# Relation acquisition: five current investigations

## Scope and current repository state

This note investigates the five proposals discussed after the spectral experiments. The repository checkout is pinned at commit `a33367d68a72ae601455b01ccdd9b9d6975db3b6`. Its [critical path](https://github.com/sashakolpakov/wimmelbilder/blob/a33367d68a72ae601455b01ccdd9b9d6975db3b6/notes/crown-jewel-critical-path.md) distinguishes acquired operations from their still-unproved useful-relation rates. In particular, it already describes a compatible family of factored values in one field, and a degree-13 source with two unramified classes. The earlier statement that the repository only has one point per field is no longer an accurate summary of that checkout.

All experiments here are finite local diagnostics. The quadratic-sieve toys are not the repository's number-field algorithm. The balanced-field toy intentionally uses an input below the original source's guard and a different anchor-selection law. None establishes a new complete factoring bound, a production success rate, or L_N[1/4]. No full algorithm or external research claim has been independently verified by these experiments.

## 1. Multiple planted points in one field

The repository already has an exact [two-value sampler](https://github.com/sashakolpakov/wimmelbilder/blob/a33367d68a72ae601455b01ccdd9b9d6975db3b6/notes/planted-two-smooth-values.md) with explicit compatibility and conditioned-law caveats. Its [two-block source](https://github.com/sashakolpakov/wimmelbilder/blob/a33367d68a72ae601455b01ccdd9b9d6975db3b6/notes/balanced-two-block-unramified-source.md) produces a degree-13 field and two seed-incidence directions; what is not supplied is a lower bound for a useful squareclass-rank drop under that actual law. The acquisition of the field and the acquisition of a useful relation are distinct costs.

`src/relation_study/balanced_field.py` builds a **toy algebraic specialization** of the displayed polynomial construction. For N=101*113, it explicitly enumerates the private-root search and chooses the first matching balanced anchor quadruple; this is neither the original randomized source distribution nor an asymptotically efficient anchor sampler. Since N is below the original N>=2^200 guard, the real complete algorithm would use its finite fallback. We report all toy field/auxiliary irreducibility attempts and direct-factor exits.

The code verifies the degree-13 polynomial, its irreducibility modulo 10009, the four target values, F(0)=0 mod N, a unit derivative, and two norm identities. For each odd prime with squarefree reduction and each degree-one root, it checks quadratic-residue signs of the two written elements. If these signs span rank two, every nonempty binary product is certified nonsquare: a global square would reduce to a square at each such good prime. This is a one-sided certificate; rank less than two does not imply a relation.

For one fixed toy anchor batch and seeds 100..199, 100 trials produced 97 fields and three verified direct-factor exits. All 97 fields had rank-two local certificates with test primes <=1000. The total 1323 irreducibility proposals includes those preceding the factor exits. One field has independent witnesses at prime/root (23,5) with sign row (0,1), and (31,2) with row (1,0). `relation_study.verify_report` reconstructs each field and checks each saved independent witness. These deliberately conditioned, tiny examples cannot estimate the class-rank distribution or any source probability. They do show that the toy instances are not made useful merely by putting the two classes in the same field. A second exploratory run fixes five different small semiprimes and the first enumerated anchor batch for each, then tries 20 seeds each. It produces 97 fields and three verified direct-factor exits; every constructed field again has independently checked rank-two witnesses up to 1000. These inputs also lie below the source guard and share the same selection bias, so the additional run checks several examples, not the actual-law frequency.

## 2. One-large-prime partial relations

`src/relation_study/large_prime_qs.py` uses Q(x)=x²-N for consecutive x>sqrt(N), factors Q(x) over a small prime base, and either retains complete smooth relations or pairs two partial relations with the same verified large prime. The shared cofactor is then an exact square contribution. Binary parity dependencies are reconstructed and every congruence of squares and returned proper factor is verified. This is a quadratic-sieve teaching baseline, not an algebraic-ideal or common-field relation implementation.

On 20 small inputs in each of three ranges, with B=31, large-prime limit 1000 and exactly 2000 candidates per input, median relation counts for smooth-only versus one-large-prime were 14 versus 67.5, 1 versus 5, and 0 versus 0. Unmatched partials, rejected candidates, prime-table setup, lookups, divisions, gcd exits and dependencies are included in the saved JSON. The full fixed candidate budget was run even after a factor appeared, so these numbers measure relation yield, not time to factor. Matching candidates or sparsity does not by itself prove a better exponent; a transfer to the repository must match algebraic prime-ideal labels and retained seed incidence and charge every unmatched cofactor.

## 3. Geometry and congruence restriction

`src/relation_study/lattice_qs.py` is a one-dimensional CRT sublattice control, not the repository's angular-cluster construction. It publicly finds two small-prime roots of Q(x)=x²-N, builds the corresponding CRT progressions and scans only that subset of a fixed 2000-integer interval. Root searching, CRT construction, all sampled candidates, gcds and trial divisions are charged. A proper small-factor gcd is reported separately.

Across the same three groups of 20 inputs, median tested counts were 2000 versus 533, 2000 versus 242, and 2000 versus 176; median smooth counts were 14 versus 8.5, 1 versus 0.5, and 0 versus 0. The selected set can improve yield *per tested candidate* while losing some total relations in the same interval. These observations do not show a more efficient complete factoring epoch. The actual [angular source](https://github.com/sashakolpakov/wimmelbilder/blob/a33367d68a72ae601455b01ccdd9b9d6975db3b6/notes/angular-cluster-point-source.md) requires its stated fixed eligible-set density promise and does not by itself create compatible field values or independent original incidences.

## 4. Shared smoothness screening and complete record cost

`src/relation_study/batch_smooth.py` compares independent division against a shared modular product tree for the same positive Q(x) values. It builds the prime base and primorial, builds the product tree, propagates gcds, removes all powers of base primes, and then reconstructs exact factor records for every smooth value. The comparison checks the entire residual list and all returned smooth records for equality. Candidate construction is measured separately and must be added to either timed method. The method does not factor nonsmooth residuals, acquire ideal labels or reconstruct a full number-field relation.

In 20 toy inputs at 2000 values each, a recorded run had median independent/tree times of about 0.00136/0.00139 s at B=31, 0.00258/0.00165 s at B=97, and 0.00504/0.00182 s at B=251, excluding the separately reported common candidate-generation time. Every residual and smooth record agreed. The product tree, primorial and extra memory are included in each tree time. These Python timings are small-instance engineering evidence, not a proof of an asymptotic improvement or of the complete descent's relation rate. A second comparison, `batch_smooth_partials.py`, also returns and reconstructs exact factor records for candidates with one prime cofactor <=1000, rather than only for completely smooth values. On the same 20 inputs at B=97 it returned a median of 12 smooth and 69.5 partial records; recorded median trial/tree times including setup and these records were approximately 0.00286/0.00193 s, plus the separately reported candidate-generation time. All accepted/rejected decisions and records agreed. The prime-cofactor bound and primality table are explicit, and the result still lacks number-field ideal labels.

## 5. More useful relations from acquired units or classes

The current [full-pool recombination](https://github.com/sashakolpakov/wimmelbilder/blob/a33367d68a72ae601455b01ccdd9b9d6975db3b6/notes/full-pool-unit-recombination.md) already gives a polynomial-time kernel/readout within its certified factor-presentation scope; newer refinement enlarges what can be captured. It explicitly does **not** prove that the pool contains a useful dependency or that a useful odd-incidence relation appears at a paid rate. Repeating an existing unit, its inverse or its square does not create an independent squareclass direction.

The two-class finite witnesses in section 1 directly check that bottleneck on the selected toy fields: two independent local character rows rule out all three nonempty binary class dependencies for each certified field. The global reader is not being reimplemented or benchmarked here. The meaningful next mathematical task is to bound the rank-drop probability for the *actual* source law, including initialization, rejected source proposals, sign-fiber preservation and useful incidence. A useful relation-rate lemma would have to survive those conditions; the finite negative toy samples do not refute it.

## Reproduction

Run from the checkout root after setting up the project-local environment as documented in [the overview](../README.md):

```sh
var/local-research/venv/bin/python local-research/run.py test
var/local-research/venv/bin/python local-research/run.py module relation_study.balanced_field
var/local-research/venv/bin/python local-research/run.py benchmark benchmark_balanced_field_study
var/local-research/venv/bin/python local-research/run.py benchmark benchmark_balanced_field_multiinput
var/local-research/venv/bin/python local-research/run.py module relation_study.verify_report
var/local-research/venv/bin/python local-research/run.py benchmark benchmark_large_prime_qs
var/local-research/venv/bin/python local-research/run.py benchmark benchmark_lattice_qs
var/local-research/venv/bin/python local-research/run.py benchmark benchmark_batch_smooth
var/local-research/venv/bin/python local-research/run.py benchmark benchmark_batch_smooth_partials
```

Generated data, including all 100 toy field outcomes and local certificates, live in ignored `var/local-research/results/relations/`. The private toy roots in those generated files are experimental state and are not needed to run an application. Benchmarks and result files may be regenerated, and repository source files were not moved or modified.
