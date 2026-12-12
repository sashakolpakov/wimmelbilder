# Independent whole review and replay

Mathematical PASS for `unbiased-estimates-of-a-rare-collision-failure-from-unit-gcds.md`, 11,881 bytes / 84 lines, SHA-256 `534051b5c92af7ba4fda313b418d99cec6a5c02da7d20332d46fcf6d522149a4`. No required correction was found.

The uniform-unit gcd flags have independent probabilities 1/(p-1), including prime-power moduli. This proves the expectation and variance in (3); trial-factor cost is paid by the same inverse-prime incidences. The nonnegativity proof is sound: all p<=sqrt(n) satisfy the required u_p^h>=p^2, and at most one remaining prime can make a product factor negative. The returned estimate is not bounded by one, as the manuscript explicitly states.

The smooth control calculation holds with its first two logarithmic derivatives uniformly on a fixed balanced range. Expanding f(x) gives x+h/2-4-r*x^2 plus O((h+1)^2/X), with the same derivative bounds. The scaled pair's second derivative is 2X cosh(t)+O(1+(h+1)^2/X). Integrating the even function gives the positive gap-squared correction for sufficiently large inputs. The two-branch controlled estimator has precisely the variance (5), and the conditional-mean argument proves its stated minimum within the fixed-miss-value class.

The same-parent exponent ticket formula is exact. Conditional on both E-th powers being one, the two independent cyclic-subgroup coordinates have the displayed two-adic height laws; the Miller ladder splits exactly at unequal heights. Every height atom is at most one half, giving the stated lower bound. Computing the hit probability after a verified split needs only the written exponent and the two now-known primes.

The addressed divisor-block proposal uses the original full-shell ticket count even on clipped shells. Thus the genuine factor lies in exactly one ticket in its shell and has probability 1/A_j. The prescribed block width is within the acquired divisor-window bound in every operand band encountered. All attempted windows, including misses, are polynomially priced. Its variance exponent and the G=O(X^(9/10)) regime follow from the exact two-branch formula. The final lower statement is appropriately restricted to these empirical means: all misses return F0, so when the required tolerance is asymptotically smaller than F-F0, a constant success probability requires a hit and therefore Omega(1/pi) independent trials. It is not a lower bound on arbitrary scalar algorithms.

I read the preregistration and checker and ran a fresh replay. All 22 exact unit-ticket cases, 30 exponent cases comprising 2,424 unit proposals, and 12 stated 90-digit smooth controls pass. The replay is byte-identical to the frozen results. The smooth controls are correctly identified as numerical checks, distinct from the analytic proof.

Evidence SHA-256:
- protocol.md: e042beca2bbc90e1d077d8740b1620aa6a9e1d87eaf80ee069493acb1d5971c5
- check.py: f7973f7ba3be58a5dfcfb1a03103ec7629a70594838774fd7798028fe35a9a83
- results.json and independent-replay.json: db403167b61af884f90cc6790eea01aca17e8fd4762e2100da6774c0958582bb

This receipt and replay are public-clear. No manuscript, Git, or publication queue changes were made by this reviewer. These positive estimators do not by themselves acquire the fine canonical scalar required for all-input quarter-scale factorization.
