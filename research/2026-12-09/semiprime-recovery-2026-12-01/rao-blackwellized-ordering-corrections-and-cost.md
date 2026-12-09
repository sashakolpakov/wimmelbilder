# Conditional expectation of the ordering correction: a cost–variance tradeoff

The objective remains classical expected L_N[1/4,O(1)] factoring. This note tests variance reduction inside the exact prime-mixture sampler, beyond the information in its reported residue alone. It gives a computable unbiased estimator with a smaller second moment, and identifies precisely why this construction still requires numerical-in-N work.

Let N=pq with distinct primes 5<=p<q and (2/N)=-1. Use the exact equally weighted prime-row proposal from [the two-prime construction](two-prime-angular-readings-modulo-four.md), without any nondivisor rows. Let Z=(2/(2k+1)) and mu=E[Z]. The [exact ordering calculation](exact-ordering-signal-in-the-two-prime-reading.md) gives

    mu = (2/p) [kappa(p)-kappa(q)]/2,
    (q-p)/(6N) < |mu| < (q-p)/N.                              (1)

In particular mu is nonzero and |mu|>1/(3N). The unknown factors in this formula are not treated as input to the estimator.

## Conditioning on the existing divisor sweep

Run the original sweep: at most four distinct uniform positions in each dyadic shell of [2,N-1], testing whether each position divides N. Let A be the event that a proper divisor is found and beta=Pr(A). Both prime shells are complete. If K_r is the shell length at prime r, its chance to be hit is min(1,4/K_r), where r/2<=K_r<r. Therefore

    4/p <= beta <= 8(1/p+1/q) <= 16/p.                        (2)

After a hit, division gives both factors and beta is exactly computable as a rational number using the shell occupancy formula in the cited construction. Before a hit neither quantity is needed.

On failure the sampler uses the equally weighted two-class reference. Its character mean is exactly zero: under a shared odd alias J the two reference character values are (2/J) and -(2/J). On a hit let m_hit be the conditional mean of the sampler's returned character, averaging its remaining random choices. Since the complete sampler is exact,

    mu = (1-beta)*0 + beta*m_hit,
    m_hit = mu/beta.                                          (3)

Thus the Rao–Blackwellized estimator is

    X = 0 off A,
    X = mu/beta on A.                                         (4)

It is executable as a computable real: on A the factors have already been obtained, so (1) and the rational beta may be evaluated to any desired precision. It satisfies

    E[X]=mu,
    E[X^2]/mu^2 = 1/beta,
    Var(X)/mu^2 = (1-beta)/beta.                               (5)

By (2), the normalized second moment is Theta(p). For balanced factors this improves the raw observation's numerical scale, but it is still much larger than the target. Every nonzero X already comes with the factorization.

This is an optimal second moment among estimators supported on the same event A: if Y=0 off A and E[Y]=mu, Cauchy–Schwarz gives

    mu^2 <= beta E[Y^2],                                      (6)

with equality for (4). Coupling the two reference signs antithetically cancels the no-hit random sign pointwise, but does not change beta or this bound.

## Exact finite rational output

No exact-real output primitive is required. Set m=ceil(log_2(12N)) and delta=2^(-m). On A, put x=mu/beta and unbiasedly round x to the grid delta Z using independent uniform dither: output

    X_delta = delta * floor(x/delta + U),  U uniform in [0,1).

Off A return zero. Conditional on x, the rounded value has mean x and variance at most delta^2/4. By (1), delta<=1/(12N)<|x|/4. Therefore

    E[X_delta]=mu,
    E[X_delta^2]/mu^2 <= 65/(64 beta).                         (7)

Also |x|<1/4, by (1) and beta>=4/p, so the output has O(log N) bits. Certified evaluation of kappa(p), kappa(q) and refinement of the independent uniform bits implement the randomized rounding with polynomial expected bit work. Computing x to a fixed number of additional output bits requires O(log N) guard bits: mu may be as small as order 1/N, while beta is at least 4/p. The random dither avoids needing to decide whether an exact computable real lies on a grid boundary. The probability of an unresolved rounded value after b extra comparison bits is O(2^(-b)), giving polynomial expected work.

The rounded nonzero output has the sign of mu. Hence waiting for one such output immediately reveals the correct ordering bit, but that same event has already revealed both factors. This does not bypass the divisor sweep.

## Random budgets, signed weights and roulette

The support restriction extends to a larger family than a fixed number of sampler calls. Allow a procedure to choose adaptively whether to start another fresh original sweep, and stop according to its complete previous transcript. Let C count sweeps started and A_* be the event of at least one hit. If E[C]<infinity, then

    Pr(A_*) <= beta E[C] <= 8(1/p+1/q) E[C].                  (8)

The first inequality follows by summing the conditional hit probabilities over started sweeps. Stopping at a hit only reduces the needed counts. Any real signed estimator Y with finite second moment satisfying Y=0 outside A_* and E[Y]=mu obeys

    E[C] * E[Y^2]/mu^2 >= 1/[8(1/p+1/q)].                    (9)

This includes random-level and roulette weights when every nonzero correction term requires a hit in one of these sweeps. Heavy-tailed weighting cannot remove (9); an infinite second moment does not provide the proposed relative mean-square guarantee. For balanced inputs the right side is Theta(sqrt N). Independent averaging to constant relative mean-square error retains this total sweep scale, even if work per individual estimate is reduced by random truncation.

Equation (9) is not a lower bound for arbitrary estimators using N. A control variate that has a useful nonzero expectation on no-hit paths, a different arithmetic candidate generator, or a direct divisor-sum computation lies outside it. It identifies the change required for those proposals: they must acquire new information before the explicit factor-hit event rather than only reweight or average the existing correction.

For example, the leading new arithmetic quantity is not the publicly cancelling reference. With chi_2(d)=(2/d), multiplicativity gives

    sum_{d|N} chi_2(d)d = 1-N + chi_2(p)(p-q).

Its residual after subtracting 1-N has the desired ordering sign. This identity does not supply an evaluator of that twisted divisor coefficient. Such an evaluator, or an informative no-hit control variate, remains an acquisition task.

Verification: finite floating-point diagnostics checked all 2,160 mixed-character pairs of distinct primes from 5 through 499, including pairs in the same dyadic shell. The shell occupancy formula obeyed (2), the rounding step obeyed its stated size bounds, and (7) had no violation. The largest computed ratio beta*E[X_delta^2]/mu^2 was below 1.000596, compared with the proved upper bound 65/64. These are finite consistency checks; the identities and bounds above supply the argument for arbitrary inputs.
