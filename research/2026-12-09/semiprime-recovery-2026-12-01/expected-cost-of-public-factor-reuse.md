# Expected cost of literal square relations under public factor reuse

This is an expected-cost consequence for the specific acquisition and relation policy in [public-factor-reuse-in-prescribed-residue-sampling.md](public-factor-reuse-in-prescribed-residue-sampling.md), frozen SHA256 `32560a9ae084668c2f1741772121a4f12ccfea114ae2482e524b09f3bbb812cb`. It does not require a deterministic runtime bound. It also does not assert a lower bound for factoring by other means.

Fix a composite integer input `N >= 4`. Write

    d0 = 0.019,
    Lambda_N = sqrt(7 N^21),
    a_N = (2/d0) (1/Lambda_N + 1/(3 N^19)).

The completed application proves that the full square kernel of the offsets from the first `t` calls is nonzero with probability at most `a_N t(t-1)`. Its proof uses a pointwise bound on each next call, conditional on the chosen admissible inputs. In particular it does not need the calls' inputs, heights, or forced factors to be independent. The distinct-largest-prime argument also applies at different heights.

## Started calls, including suppressed outputs

Consider a controller which chooses admissible inputs for each invocation of that exact sampler. A start is charged before any of that invocation's new random bits are read. Its inputs then remain fixed, and its tape is independent of the controller's initial randomness and all other invocation tapes. The controller may abandon an invocation, suppress its output, or stop the whole routine based on observed prefixes, elapsed work, private data, or completed outputs. If it releases an output, that output must be the final output of the unchanged exact sampler on those fixed inputs and that tape. Returning an internal candidate, changing the sampler within a call, or sharing unseen random bits between calls is a different model.

This model can be analyzed without performing any abandoned computation. Include the initial private state and controller randomness in a variable `Xi`. At invocation `i`, its inputs are measurable functions of `Xi` and the already observed prefixes of earlier tapes. They are therefore also measurable functions of the *entire* earlier tapes. Assign a fresh independent infinite tape `Omega_i`, and define `D_i*` to be the eventual output of the exact sampler on that tape. It exists almost surely for every fixed admissible input. If invocation `i` is never started by the real controller, including because it stops or stalls, use the default admissible inputs `A_+=A_-=1`, `rho=1`, `Y=N^20` for these purely mathematical additional records.

Conditional on `Xi, Omega_1, ..., Omega_(i-1)`, the next inputs are fixed and `Omega_i` is fresh. Consequently `D_i*` has exactly the eligible-uniform law required by the collision proof. This statement remains true even though the controller usually sees much less than the conditioning information. The original conditional collision bound thus holds for the entire latent sequence.

Every actually released record is a member of this latent sequence. Index offsets by their original invocation and sign. A square relation here means a nonzero binary exponent vector on those labels, after cancellation. Copying one invocation's output twice does not create another independent label. Under that convention, a nonempty relation among released offsets is also a nonempty relation among the latent offsets of all started invocations. No latent output is executed or charged as real work; it is only a probability-space definition.

## The first-moment bound

Let `U` be the number of started invocations, including abandoned calls and calls whose outputs were later discarded. Suppose `B = E U < infinity`. Let `S` be a declared success event which requires a nonempty square relation among these literal offsets, and put `delta = Pr(S)`. No claim that every square relation is useful is needed. For every integer `t >= 1`,

    delta <= Pr(a relation in the first t latent calls) + Pr(U > t)
          <= a_N t(t-1) + B/t.                         (1)

The second term is Markov's inequality. There is no assumption that success, stopping, and work are independent.

If `delta>0`, success requires at least one started call, so `delta <= B`. Take `t = ceil(2B/delta)`. Then `B/t <= delta/2` and `t <= 3B/delta`. Equation (1) gives

    delta/2 <= a_N t(t-1) <= 9 a_N B^2/delta^2,

and hence the finite bound

    delta^3 <= 18 a_N B^2.                            (2)

The case `delta=0` is immediate. Since `a_N = Theta(N^(-21/2))`, a fixed positive success probability requires

    E U = Omega(N^(21/4)).                            (3)

In particular, writing `Q_N = (log N)^(1/4)(log log(3N))^(3/4)`, an expected call budget `B <= exp(C Q_N)` for fixed `C` implies

    delta <= N^(-7/2 + o(1)).                         (4)

Each started invocation requires at least one computational step. Thus (3) also excludes expected-quarter *bit work* for a constant-success routine whose only declared successes require these relations. Repeated trials and long tails do not invalidate (1); all their started calls must be counted. The argument says nothing adverse about the sampler's positive, polynomial expected acquisition bound.

## Exact scope

This includes adaptive choices of the supplied factors and heights, discarded completed outputs, and output- or time-dependent suppression of unchanged sampler invocations. It does not cover factors obtained by input validation, internal sampler diagnostics, or other arithmetic routines; additional independently calibrated rows; different relation targets; modified acquisition laws; or access to intermediate candidates as new outputs. Those could be investigated separately. In particular this is not a general factoring lower bound.

The estimate does not use a uniform private-root law after private stopping. The earlier exact half-success comparison for an odd word retains its own public-selection hypotheses and must not be transferred to a differently conditioned transcript. Here the only implication needed is that the declared success requires a literal nonempty square relation.

ROOT read the entire completed source application and its saved whole review before deriving this consequence. `shared_coefficient_joint_yield` and `shared_field_retained_measure` separately checked the stopping argument, constants, latent-tape filtration, and scope before this file was written. Their contributions are disclosed; any subsequent whole review is not independent invention. This is an ordinary probability proof, not formal verification. No actual sampler invocation, factoring instance, resumption of an interrupted process, build, Git operation, coefficient optimization, or historical stopped-task material was used.
