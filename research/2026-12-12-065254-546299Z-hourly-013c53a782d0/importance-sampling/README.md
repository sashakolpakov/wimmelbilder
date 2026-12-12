# Original-law covariance importance sampler

The sampler estimates the complete-period covariance matrix of
(S_H((A,U]), S_H((A/4,U/4])), where the sum uses positive odd nonsquares
and H=1+Nk. The mathematical premise is 0 <= A < U < 2p, where p is
the least prime divisor of the odd input N. The program does not factor
N to verify this premise. This is a covariance calculation, not an
evaluation of an individual Jacobi interval sum or its mean.

Requires Python and python-flint. A live call uses SystemRandom:

    python3 sampler.py --N 13231 --A 57 --U 115 --draws 32768

Supply --seed for illustrative deterministic replay. Run the frozen
calibration with "python3 sampler.py --calibrate". The absolute external
reference path is optional: the compact exact reference scalars are
already pinned in cases.json, whose hash is enforced.

## Exact sampler and work

For each odd squarefree core d>1, coprime to N, count the odd integers
h with A < d*h*h <= U by integer square roots. For the quarter interval,
use endpoints A//4, U//4. The covariance contribution of a pair h,k
at the same core is phi(d*h*k)/(d*h*k). It is sampled exactly by a uniform
z in [0,d*h*k) and the bit gcd(z,d*h*k)==1.

Choose a dyadic core stratum uniformly, then a uniform integer in that
stratum together with its factorization. Kalai's decreasing-uniform chain
generates that factorization using primality tests; no input is passed
to a factorization algorithm. The product acceptance coin and the
subsequent dyadic conditioning use integer randrange, not floating
probabilities. The full final stratum is retained and cores beyond the
cap contribute zero. Non-squarefree, even and nonunit cores likewise
contribute zero; they are not silently conditioned away.

The weight is number of strata times stratum size times pair count.
All pairs are sampled in macroscopic windows. If W=U-A<U/2, diagonals
are instead sampled from uniform odd candidates in each interval;
perfect-square and gcd tests exclude zero-variance terms. Distinct
same-interval pairs and the cross term need only
d <= min(U,ceil(8*W*W/U)). For the cross term, d*h*h and 4*d*k*k
lie in the original interval and odd h cannot equal even 2k; their
separation proves the cap. Same-interval distinct odd multipliers have
still larger separation. Ordered distinct-pair multiplicity is n(n-1).

There are O(log U) strata. Each individual importance weight is
O(W log U), including in a narrow window: once the cap includes an
admissible core, it is O(W^2/U), and the multiplier-count products give
the same bound after weighting. Exact literal per-draw ranges are
computed from the interval endpoints, one bound per stratum, and checked
against every realized draw.

Thus additive epsilon*W accuracy takes polynomially many draws in
log U, 1/epsilon, log(1/failure). Each draw uses expected polynomially
many primality calls and bit operations. The abstract polynomial bit
bound uses a polynomial-time primality decision routine. This practical
implementation uses FLINT fmpz.is_prime, which returns proved answers;
no polynomial worst-case bound for FLINT's chosen large-integer
primality-proving implementation is asserted. All actual calibration
primality inputs are word-sized.
[FLINT primality guarantee](https://flintlib.org/doc/fmpz/fmpz_is_prime.html)

Only primality booleans are cached (maximum 100000 entries). No
factorizations, candidate cores, native factors or totient tables are
cached. The existing reference data are used only for validation after
sampling.

## Certified accuracy and clipped fit

The certified_draws function computes a conservative simultaneous
Hoeffding bound for all three entries. Fractions and integer bit shifts
compute the entire decision:
ceil(log2(6/failure)) >= ln(6/failure).
Printed floating diagnostics do not affect this count or sampling coins.
Precision parameters may be decimal strings or rational strings.

The estimate_covariance function fits S(I)-lambda*S(I/4), lambda in [0,2].
It clips C/V_child and chooses 2 when the sampled child variance is zero,
including a sampled positive cross term. The exact reference fit uses the
same convention. Reported excess is the actual exact quadratic objective
difference, including boundary optima and flat ties.

If every matrix entry has additive error at most delta*W, the objective
on [0,2] differs uniformly by at most 9*delta*W. Therefore the empirical
minimizer has exact excess at most 18*delta*W. Using entry tolerance
epsilon/18 gives a conservative fitted-variance guarantee. This does
not assert uniform accuracy of lambda itself when the child variance is
small. Empirical standard errors are diagnostics, not these guarantees.

## Calibration provenance

PLAN.md and cases.json were fixed before the first run. REVISION.md
records the review corrections; sampler-v1.py and results-v1.json
preserve the original state. The corrected run repeats the same ten seeds
and 32768 draws per case. Its covariance entries and every sampling
counter agree exactly with the first run. The replay also checked the
clipping/tie cases, rejection of nonpositive draw counts, and exact-rational
certified counts at ordinary and very small precision parameters.

The receipt summarizes the observations. hashes.json binds all retained
source, plan, case and result files. No source manuscript or archive
checkout was modified.
