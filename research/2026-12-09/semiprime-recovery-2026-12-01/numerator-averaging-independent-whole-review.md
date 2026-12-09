# Independent whole review: numerator averaging of local primitive readings

Date: 2026-12-06. Reviewer: `shared_field_retained_measure`.

**Verdict: PASS for the final subject below.** I independently read the entire initial manuscript, checked every displayed identity and estimate, compared the complete final delta, and then read the entire final manuscript. No further correction is requested. This is an ordinary mathematical review, not formal verification or a numerical experiment. I did not consult the other agent's finite preflight or edit the subject.

## Exact subject and read scope

- Final subject: `/Users/sasha/rumor/semiprime-recovery-2026-12-01/numerator-averaging-of-local-primitive-readings.md`, 9,229 bytes, SHA-256 `ebce5a868fa7b21754881446506559deb8023c30f451fd904bff6f70ca636dbc`. Read ENTIRE.
- Original subject: `/Users/sasha/rumor/semiprime-recovery-2026-12-01/versions/numerator-averaging-2026-12-06/728a-before-mean-square-scope.md`, 8,917 bytes, SHA-256 `728afcb4ea9ad1e3ed458d727ded222a45b1456831a856e95db64a54b9894c39`. These are exactly the originally read bytes; their hash and the literal whole-file delta were checked.
- Completed primitive source: `/Users/sasha/rumor/semiprime-recovery-2026-12-01/primitive-angular-readings-and-the-factor-coefficient.md`, 9,525 bytes, SHA-256 `47fe1504ec4a7a26e4957442bc2a98ce06594b3dfc4f7615ebcd883dda84a2c0`. Read ENTIRE earlier in this review sequence; its current hash was rechecked for this audit.
- Completed sharp-interval evaluator: `/Users/sasha/rumor/semiprime-recovery-2026-12-01/sharp-local-intervals-for-primitive-angular-readings.md`, 9,856 bytes, SHA-256 `30d72bcb969205800befd0de75781732e90f6066bcd71b7ba12a4d337042fb31`. Read ENTIRE in this audit, including the derivative-radius and retained-mode dependencies.

No fresh whole-primary-proof audit is claimed for the older evaluators' analytic imports. The new row laws, moment identities, and elementary counts were checked directly. I did not use stopped materials, another source law, or another evaluator as an undeclared oracle.

## Mathematical checks

1. **Wrap law and exceptional row.** For fixed `h>1`, the exponential angle gives unwrapped probability `(1-q_h)q_h^l`. Summing `l=r+th` gives exactly the displayed `p_(h,r)`. Both the primitive gate and the phase are invariant under a wrap because the numerator `aN` is an integer. The excluded residue zero is nonprimitive for `h>1`. For `h=1`, every numerator including zero is primitive and its phase is one, so `f_1(a)=1` is essential and correct. The multiplier `a=0` presents no singularity.

2. **Divisor projection and factor coefficients.** For an admitted residue, `h|Nr` iff `h|N`. Bounded row multipliers and the summability of `A_h` justify the Cesaro limit. The resulting coefficient is `A_h s_h`, not the uniform-angular coefficient in the older source. For a factor row `p`, the unwrapped range `1<=l<=floor(p/2)` has the exact retained mass `q_p(1-q_p^floor(p/2))`. Balance, `1<=V<=H`, and the compact range of `p/H` give the claimed positive constant. The analogous `q` row works too. No infinite uniform-integer sampler is inferred.

3. **Exact second moment.** The survival condition is `h|N(r-r')`, equivalently equality modulo `d_h=h/(h,N)`. Grouping the positive weights by this residue gives precisely equation (3), including collisions of distinct residues. Divisor rows are constant and contribute zero variance. Parseval removes distinct spatial-row cross terms; it does not require independence across the multiplier's row phases. Dominated convergence is justified by `|f_h|<=1` and summability of `A_h^2`.

4. **Uniform balanced estimate.** For `(h,N)=1`, the grouped moment reduces to `sum p_(h,r)^2`. The denominator is bounded away from zero because `q_h^h=e^(-H/V)<=e^-1`; the geometric upper bound gives `v_h<=C H/(Vh)`. Summation costs `O(H/V)`. Noncoprime nondivisor rows are multiples of `p` or `q` and contribute `O(1)`, absorbed since `H/V>=1`.

   For the lower bound, central rows and `r<=floor(V)` have each admitted weight at least `c/V`. The coprime-pair count has main term at least `c H floor(V)` and error `O(floor(V) log(2 floor(V)))`. This error is uniformly negligible for `floor(V)<=H`; deleting the bounded number of rows divisible by `p` or `q` costs only `O(floor(V))`. If `r=h` occurs at an endpoint, it is not admitted for `h>1`, so no forbidden residue is counted. With `floor(V)>=V/2`, the result is `S` of order `H/V`. No replacement of the primitive gates by independent probabilities is made.

5. **Finite-bank error.** Every nonintegral frequency has reduced denominator dividing `h`, so the geometric bound `min(1,h/K)` is valid. The first-moment error has coefficient-weight sum at most one, giving `O(H^3/K^2)` in squared label norm. In the second moment, resonant pairs agree exactly with their limiting value; only nonresonant pairs incur error. Their total positive product-weight sum is at most one, giving `O(H^2/K)`, without a spurious factor for the number of residues.

6. **Finite-bank centering and independent samples.** The Hilbert-space identity subtracts the squared finite-bank bias from the second moment about the limiting signal. For `K>=C HV`, a sufficiently large fixed `C` leaves variance at least `cH/V`, uniformly over `1<=V<=H`. For independent uniform samples from that finite bank, mean-square error about the divisor signal is variance divided by sample count plus squared bias. Equation (8) follows. Its lower bound requires this stated bank regime; equations (6) and (7) do not prove a necessary bank size for all policies.

7. **Cost and conclusion.** The old evaluator uses the scale ratio `N/H^2<=1`. Holding `H` fixed while replacing the numerator by `aN` changes that ratio to `aN/H^2`; the derivative and Poisson-mode bounds therefore cannot be imported with only a logarithmic input-length change. Cheap exact sampling of `a<K` does not pay for evaluating its reading. The proved limitation is a label-averaged mean-square statement for ordinary iid averaging, even granting exact readings. Large variance alone is not a high-probability failure theorem or a factoring-worker lower bound.

## Final delta and unchanged scope

The exact final delta consists only of defining `Q_N`, stating explicitly which second-moment terms agree with the limit, and restricting the concluding implication to the proved mean-square guarantee. All three changes are correct; no displayed formula changed. The initial derivation had already passed the mathematical check, and the final wording removes the possible overbroad success-probability reading. The final subject was read ENTIRE after those changes.

No quarter factoring bound, new saved-root law, row filter, spatial shear, or general complexity lower bound is certified. No source/factoring instance, numerical experiment, build, Git operation, or stopped-task output was used. The subject and its preserved predecessor were not modified by this reviewer.
