# Independent ordinary review: exact factored smooth sampling

Date: 2026-12-06. Reviewer: `shared_field_retained_measure`.

**Verdict: PASS.** I read the entire subject, independently checked its finite reduction, exact distribution, and complete expected bit-cost argument, and found no mathematical correction necessary. I did not edit the subject, run a sampler or a factoring instance, inspect another review or preflight, or run a build or Git operation. This is an ordinary mathematical review, not formal verification or an implementation audit.

## Exact subject and read scope

- `/Users/sasha/rumor/semiprime-recovery-2026-12-01/all-cutoff-exact-factored-smooth-sampling.md`: 10,171 bytes; SHA-256 `b844b9b056ecd14b727358a5c4f69e331a8540126b95387cdceb075cd28ffd08`. Read ENTIRE, including a fresh entire reading after the final two editorial clarifications.
- `/Users/sasha/rumor/wimmelbilder/notes/tilted-smooth-shell-source.md`: 9,181 bytes; SHA-256 `155724ef03847f393940e9fae7c1189653355d1e602f145929b1719dcceda629`. Read ENTIRE to check the existing-sampler comparison and its declared range. I did not freshly revalidate its analytic primary imports.
- Martin Dyer, *Approximate Counting by Dynamic Programming*, STOC 2003, Section 2.1: read the complete section in the [primary PDF](https://www.math.cmu.edu/~af1p/Teaching/MCC17/Papers/knapsack.pdf), including its rounded capacity, deletion map, dynamic-programming recurrence, and exact uniform rejection sampler. The paper's nearby footnote explicitly counts arithmetic operations. I did not audit the rest of that paper or the linked Bach–Sorenson comparison paper. No priority claim is certified here.

The subject correctly credits Dyer's method. Its own argument supplies the integer-product separation, factor labels, fair-bit implementation, and polynomial bit accounting needed for this application.

## Checks

1. **Items and edge cases.** For `X=1` or `y<2`, the target set is exactly `{1}`. Otherwise `X,y>=2`, prime 2 is present, and `m>=1`; thus no division by zero occurs in the rounded-instance formulas. Binary prime exponents give a bijection between feasible item subsets and smooth integers, not merely a surjection. The bound `m<=y(1+floor(log_2 log_2 X))` holds also at `X=2`. The first excessive repeated square has only twice the preceding bit length. No unknown integer is factored. The abstract zero-item knapsack, if desired separately, is just its empty subset; the application never passes it to the formulas containing `m` in a denominator.

2. **Exact logarithmic boundary.** The two gaps about `log(X+1/2)` are at least `1/(4X)`, including the stated small inputs. Scaling by `16(m+1)X` leaves at least `4(m+1)` separation, versus at most `m+1` accumulated rounding error. This proves both directions of the original feasibility equivalence for every subset, including the empty subset and an exactly boundary-valued product. Certified approximation followed by nearest-integer rounding does not need an irrational-floor decision. Range reduction and the displayed convergent rational series give polynomial bit work at the required precision. Equation (1) and `q_i>=2` give positivity; singleton feasibility in (3) gives `w_i<=C`. The numerical size of the scaling factor is not the dynamic-programming capacity.

3. **Rounded rejection.** For a nonempty rounded-feasible subset, its original weight is strictly below `C+C/m`. If it is infeasible, a largest item has weight greater than `C/m`; deleting it gives an originally feasible subset. The deterministic tie rule makes this a map, and each feasible subset has at most `m+1` preimages. This proves the acceptance lower bound without a boundary-position or density assumption. Zero rounded weights are allowed and do not invalidate the argument or the recurrence.

4. **Counts, ranks, and random bits.** The prefix table counts subsets exactly even when item weights coincide or round to zero. It has `O(m^3)` cells/additions and counts of at most `m+1` bits. Unranking a uniform integer in its exact range gives a uniform rounded-feasible subset. Fair-bit rejection uses fewer than two draws in expectation for a nonsingleton range; a singleton is deterministic. Original-feasibility rejection then preserves equal probabilities on all feasible subsets and needs at most `m+1` proposals in expectation. These bounds include failed proposals; they do not assert a deterministic bound on random-bit consumption or retries. Almost-sure termination follows from positive acceptance.

5. **Complete written cost.** Sieve work is polynomial in numerical `y`; all weights, capacities, item labels, logarithm precision, and intermediate arithmetic have length polynomial in `y` and `log(2X)`. In particular, sums used for rejected subsets have at most the item bit bound plus `O(log(m+1))` bits. The table can be reused, and each retry uses only polynomial space, so unbounded repetition does not require unbounded storage. Accepted exponents are read directly from binary item choices, and the accepted product has the claimed length. Exact shell comparisons can use integer multiplication, for example `2a>X`; no real boundary oracle is needed.

6. **Dyadic shell.** With `y>=2`, each odd-part chain has exactly one largest element in `(X/2,X]`, including when `X` itself is a power of two. Chain length is at most `1+floor(log_2 X)`, proving nonemptiness and the stated probability bound. Rejection from the exactly uniform full set, or directly from the rounded proposal, gives the exactly uniform shell law. `X=1` is handled directly and also satisfies the shell statement. The proof does not extend this guarantee to arbitrary short intervals or residue classes.

## Scope

The polynomial is in numerical `y` and the written size of `X`, not in `log y` alone. Substituting the stated quarter-scale bounds into a fixed polynomial gives the claimed `exp(O(Q_N))` marginal sampler cost. The existing tilted shell sampler is explicitly acknowledged in its own range; its lower-endpoint notation and analytic hypotheses are not silently treated as an all-cutoff theorem here.

Nothing reviewed supplies a saved modular root, a conditional root-fiber law, a modular matching lower bound, or a factoring exponent improvement. Those exclusions in the subject are correct. No correction to the frozen subject is requested.

## Final editorial delta and preservation

The initially reviewed subject was 10,148 bytes, SHA-256 `a816637a68ecc654a44cc995dd93b5953fc8bb5c93db40a12610463e114e2240`. The author preserved those exact bytes at `/Users/sasha/rumor/semiprime-recovery-2026-12-01/versions/exact-smooth-sampling-2026-12-06/a816-before-positivity-wording.md`; I verified that hash and compared the complete old and final bytes. The only changes are (i) attributing weight positivity to (1) and the upper bound to singleton (3), and (ii) explicitly stating `m>=1` in the generic knapsack paragraph. Both clarifications are correct and introduce no algorithm or distribution change. I then read the final subject ENTIRE. Final verdict remains PASS.

The original review is preserved unchanged at `/tmp/all-cutoff-exact-smooth-sampling-independent-review-a816-before-wording.md`: 6,258 bytes, SHA-256 `1ea7230915ab6034b0699c5a5fc60ba03e11ff1384415bc0c35eadcd8c242c67`. The present review updates only the exact subject binding, the corresponding positivity wording, and this delta record. I made no edit to either subject version.
