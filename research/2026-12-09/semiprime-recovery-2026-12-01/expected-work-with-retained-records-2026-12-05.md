# Expected work with a retained record

The target in this note is a randomized, verifiably correct result on each fixed input, with cost averaged over its internal coins. Write \(Q_{\alpha}(N)=(\log N)^\alpha(\log\log N)^{1-\alpha}\). An expected \(\exp(O(Q_\alpha(N)))\) bound permits paths taking longer than that scale. By Markov's inequality it gives a randomized clocked procedure at the same scale that returns a verified result with probability at least one half. A deterministic algorithm, or an average over a chosen distribution of inputs, is a separate statement. The all-input quarter-scale goal remains open, including in this expected-work sense.

Hadamard's affine search uses cheap exact rejection before full verification. Its capped classification checks retain branches when a check is inconclusive. These give useful ways to stage work, and their recorded timings are for the particular searches. The attained-key construction in morerumor retains a genuine first draw and completes a second draw conditional on its key. That example uses a separately priced conditional law. The calculation below asks what such a retained-record policy can buy once its child law and observable gates really are supplied. [Hadamard affine discovery](/Users/sasha/hadamard/docs/AFFINE_DISCOVERY_METHOD.md#L65) · [Hadamard order scaling](/Users/sasha/hadamard/docs/ORDER_SCALING.md#L42) · [Morerumor attained-key construction](/Users/sasha/morerumor/RESIDUE_PAIR_PREPARATION.md)

## Exact cost with a retained hidden state

Fix the problem input. One fresh trial has a setup of mean cost \(a>0\) producing a full state \(Z\) with observable part \(X\). Subsequent child attempts, using independent fresh coins, are identically distributed conditional on \(Z\). Let \(p(Z)\) be their conditional success probability and \(c(Z)\) their conditional mean work, including verification. Cost and success within an attempt may be dependent. The setup and any cheap acceptance test are included in \(a\). For simplicity the setup supplies a state and the child attempts are the only success events in this model.

Choose a finite cap \(k(X)\) on the number of children to try on the retained state. Stop on the first success, and otherwise discard the state and draw a fresh setup. The cap may be zero. Conditional on \(Z\), the probability of success and the mean number of launched children in the cycle are
\[
  h_Z=1-(1-p(Z))^{k(X)},\qquad
  n_Z=\sum_{j=0}^{k(X)-1}(1-p(Z))^j.
\]
Use \(n_Z=k(X)\) at \(p(Z)=0\). A state from which no child is launched has zero child cost, even if a child on that state would have infinite mean cost. A reached child has mean cost \(c(Z)\), since its coins are fresh conditional on the state and on preceding failures. Consequently when the success denominator is positive, the expected work to a verified success is exactly
\[
                  \frac{a+\mathbb E[c(Z)n_Z]}{\mathbb E h_Z}.       \tag{1}
\]
This renewal calculation pays the unsuccessful cycles. It follows from summing expected cost conditional on reaching each cycle, so it also gives the bound when the displayed numerator is infinite.

In particular, the expectation of \((1-p(Z))^k\) conditional on \(X\) must be kept when retries share hidden state. For \(k\ge2\) it is at least \((1-\mathbb E[p(Z)\mid X])^k\) by convexity. Replacing \(p(Z)\) by its observable conditional mean can overstate the success of retained retries. For example, suppose one half of the hidden states have \(p=0\) and one half have \(p=1\), all with the same observable value. Arbitrarily many children on the same state still succeed with probability one half. The mean-one-half formula would predict a probability approaching one.

## Two certificates for an exponent improvement

Suppose a paid observable gate accepts with probability \(\pi>0\). If on admitted states \(p(Z)>0\) almost surely and the conditional mean of \(c(Z)/p(Z)\) is finite, discard rejected setups and keep the first admitted one until a child succeeds. The exact expected cost is
\[
                    a/\pi+\mathbb E[c(Z)/p(Z)\mid\text{admit}].    \tag{2}
\]
The first term is the setup renewal cost, with no independence between setup cost and admission needed. The second is the actual mean after drawing an admitted full state. If the setup and gate cost \(\exp(O(Q_\alpha))\), and both \(1/\pi\) and the conditional mean in (2) have that bound uniformly on fixed inputs, the resulting expected exponent is at most \(\alpha\). There is no uniform deterministic bound on how long an individual admitted continuation can take.

When admitted states can have zero success chance, suppose instead that their mean child cost is at most \(b\), and at least a fraction \(r>0\) of their hidden states have \(p(Z)\ge p_*>0\). Try \(k=\lceil1/p_*\rceil\) children at every admitted state. The denominator of (1) is at least \(\pi r(1-e^{-1})\), since every high-success state succeeds within the cap with at least that probability. The expected cost is at most
\[
                    \frac{a/\pi+kb}{r(1-e^{-1})}.                \tag{3}
\]
This certificate can use a tail estimate rather than a per-state positive lower bound. The cap keeps the cost of zero-success states in the invoice. When \(a,1/\pi,1/r,1/p_*,b\) are all \(\exp(O(Q_\alpha))\) uniformly on the intended fixed inputs, (3) gives the expected exponent \(\alpha\).

For an idealized comparison, suppose the full-state ratio \(\rho(Z)=c(Z)/p(Z)\) is observable at the checkpoint, with \(\rho=+\infty\) on states that cannot succeed. Assume it is finite with positive probability and that setup cost is the only cost of choosing the retention rule in this comparison. The best attainable expected work in the retain-or-discard model is the unique \(R\) with
\[
                         \mathbb E[(R-\rho(Z))_+]=a.             \tag{4}
\]
Indeed the left side is continuous, grows without bound, and is strictly increasing when positive. At a fixed state a child policy that succeeds within the cycle with probability \(h\) expends expected child cost \(\rho h\) on finite-ratio states. This follows from conditional freshness and \(p\) times the expected number of launches being the success probability. Its contribution to expected cost minus \(R\) times the cycle success probability is at least \(- (R-\rho)_+\), since \(0\le h\le1\). A policy can discard infinite-ratio states. Equation (4) proves the lower bound. It is attained by discarding whenever \(\rho\ge R\) and retrying the other states until success. This has positive admission and bounded mean downstream work on the admitted states. The comparison concerns this specific model with complete child calls. An unobserved ratio is not an implementable selector.

## What would have to change in the factoring proof

The existing complete menu already prices expected work as mean attempt cost divided by actual success probability, with arbitrary dependence inside the attempt. The fixed portfolio already handles scheduling when a useful mean is unknown. Independent restart by itself therefore supplies no new exponent in that proof. A usable change would be a paid observable rejection test and an acquired child law that satisfy (2) or (3) at a lower rate on each fixed input, or an independent useful route at that rate. A conditional sampler must preserve the full retained-state law used in (1), including any already drawn private information. The examples in the two other projects do not establish such a gate, conditional law, or tail bound for the factoring source. [Existing expected retry cost](variable-gap-positive-word-menu-2026-12-04/actual-positive-word-source-and-complete-quarter-menu.md#5-actual-factor-or-menu-policy-and-its-joint-success-quantity) · [Existing fixed portfolio](harmonic-parameter-optimization-2026-12-04/harmonic-fixed-portfolio-infimum-attainment.md) · [Classical universal restart result](https://doi.org/10.1016/0020-0190(93)90029-9)
