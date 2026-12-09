# Certifying a joint event from weighted records and a one-sided test

Suppose \(X\) is the observable part of a draw from the original law. Let \(F\) be an event which may depend on information beyond \(X\). Let \(C=C(X)\ge0\) be a count of witnesses and set \(E=F\cap\{C>0\}\). Use any nonnegative score \(W=W(X)\) with \(W=0\) when \(C=0\), and suppose \(\mathbb E W^2\le M<\infty\), where \(M>0\). All the claims below are under the same original law, with additional randomness for a test when stated.

The [equal-parent collision note](../../morerumor/BALANCED_OVERLAP_MOMENTS.md#L25) charges errors on the witness weights. The [nonnegative defect Gram](../../morerumor/HALF_BALL_VARIANCE_GUARD.md#L53) gives a probability in a reweighted law. These ideas combine to give a lower bound in the original law after paying a second moment.

## A corrected witness score

Let \(T\in[0,1]\) be an observable randomized test. Suppose there is a certified \(\delta(X)\in[0,\bar\delta]\), with \(\bar\delta<1\), such that
\[
                \mathbb E[T\mid X,F^c]\le\delta(X)
\tag{1}
\]
whenever the conditional failure event has positive probability. Define the signed score
\[
          Z=W\frac{T-\delta(X)}{1-\delta(X)}.
\]
Then
\[
             \Pr(E)\ \ge\ \frac{(\mathbb E Z)_+^2}{M}.
\tag{2}
\]
In fact, writing \(p=\Pr(F\mid X)\), the upper bounds \(T\le1\) and (1) give \(\mathbb E[T\mid X]\le p+(1-p)\delta(X)\). Thus \(\mathbb E[Z\mid X]\le Wp\), and \(\mathbb E Z\le\mathbb E[W\mathbf 1_E]\). Cauchy–Schwarz gives (2). The test may miss some true gates. No independence between the test, count, and latent gate is needed. For constant \(\delta\) the lower witness mass before Cauchy–Schwarz is \((\mathbb E[WT]-\delta\mathbb E W)/(1-\delta)\).

If the test uses only \(X\) and fresh coins independent of \(F\) given \(X\), its conditional mean agrees with \(\mathbb E[T\mid X,F^c]\) whenever \(\Pr(F^c\mid X)>0\). Condition (1) then forces a nonpositive corrected conditional score at those records. An informative test on a partially observed fiber therefore needs an additional observation that carries information about \(F\), or a different certified estimate such as the conditional defect below.

If only the **unconditional** false acceptance bound \(\mathbb E[T\mathbf 1_{F^c}]\le e\) is available, every threshold \(u\ge0\) gives the distinct, still valid bound
\[
  \mathbb E[W\mathbf 1_E]\ge \mathbb E[WT]-e u-\mathbb E[(W-u)_+].
\]
Indeed \(0\le T\mathbf 1_{F^c}\le1\), so its product with \(W\) is at most \(uT\mathbf 1_{F^c}+(W-u)_+\). This puts the error budget on the tail of the actual witness weights. In particular, an ordinary small marginal test error can still consume the whole weighted signal.

## Using a nonnegative defect

Alternatively suppose an observable \(D(X)\ge0\) satisfies \(D(X)\ge\Pr(F^c\mid X)\). For observable real features \(\phi(X)\), take \(W=C(v^{\mathsf T}\phi)^2\), with fixed \(v\), and put
\[
  G=\mathbb E[C\phi\phi^{\mathsf T}],\qquad B=\mathbb E[CD\phi\phi^{\mathsf T}],\qquad
  M_v=\mathbb E[C^2(v^{\mathsf T}\phi)^4].
\]
If these moments are finite and \(M_v>0\), then
\[
            \Pr(E)\ge \frac{\bigl(v^{\mathsf T}(G-B)v\bigr)_+^2}{M_v}.
\tag{3}
\]
Indeed \(\mathbb E[W(1-D)]\le\mathbb E[W\mathbf 1_E]\), and the same Cauchy–Schwarz argument applies. A certified lower matrix bound for \(G\), upper matrix bound for \(B\), and upper bound for \(M_v\) can replace the exact moments. When using a bounded score, \(0\le W\le U\) with \(U>0\), the linear lower bound \(\Pr(E)\ge(\mathbb E[W(1-D)])_+/U\) is also available. These bounds account for the rarity of the weighted support. A unit success rate under the reweighting alone gives no such information. For an observable event \(E\) of arbitrarily small positive original probability, choosing \(W=\mathbf 1_E\) puts every weighted draw on that event.

## Resolution of a fixed-law check

If independent original draws and evaluations of \(Z\) are available, a finite-confidence check for (2) needs only a certified second moment. We have \(\mathbb E Z^2\le M'=M/(1-\bar\delta)^2\). Fix a resolution \(a>0\) and a failure probability \(0<\zeta<1/2\). A block mean on \(\lceil128M'/a^2\rceil\) draws has probability at most \(1/8\) of error greater than \(a/4\), by Chebyshev. Taking the median of \(O(\log(1/\zeta))\) independent block means gives an estimate \(\widehat z\) with that error at confidence at least \(1-\zeta\), by the binomial tail bound. Consequently
\[
              \Pr(E)\ge\frac{(\widehat z-a/4)_+^2}{M}
\]
at the same confidence, and the numerator is at least \(a^2/4\) on that confidence event if \(\mathbb E Z\ge a\). This uses \(O((1+M'/a^2)\log(1/\zeta))\) full observations. The score and all its hypotheses are fixed before these observations. The confidence statement pertains to the given law.

## What this leaves to the arithmetic

In the existing counting formulation, \(C\) is the admissible catalogue count, and \(F\) is the endpoint and saved-root-fiber gate. The formulas specify exact sufficient evidence for their joint probability without replacing the original reference record by an auxiliary one. At the desired scale one would need a certified positive signal with its squared size divided by the second moment at least \(\exp(-O(Q_N))\), where \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\). For a numerical check one also has to pay for full observations and the factor \((1-\bar\delta)^{-2}\).

No test satisfying (1), defect dominating the failure gate, or lower bound for the corresponding weighted signal has been established for that source. A fixed-law confidence check is not a uniform theorem across inputs. [Current joint-count formulation](interruption-and-morerumor-review-2026-12-05.md)
