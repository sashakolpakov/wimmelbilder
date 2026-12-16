# Native incidence of the eight-curve comparison

The frozen modulus-only search tested two windows of 8,193 addresses on a 48-bit control, a size-matched 928-bit control, and one challenge. All three returned unit gcds throughout. The retrospective below measures what fraction of uniformly chosen addresses can pass on the two known controls. The completed search receipt has SHA-256 `c6606b2a75c7ac547932c834991292858a5894736b40263583b55816e570f673`. [Blind search](cm-horizontal-cross-center.json) · [Frozen section](cm-horizontal-cross-center-protocol.md)

| Control | Left targets on the inert field | Distinct regular preimages | Targets with 0, 1, 2, 3, 4, 5 preimages | Single address, log₂ probability | Two windows, log₂ probability |
|---|---:|---:|---|---:|---:|
| 48-bit | 70 | 63 | 26, 30, 9, 5, 0, 0 | −17.3 | −3.4 |
| 928-bit | 70 | 77 | 24, 22, 20, 2, 1, 1 | −457.3 | −443.3 |

The split field supplied zero left targets in both controls. After all exceptional-value checks the original linear eight-curve comparison had 70 addresses on each inert field. The doubled comparison changed that count by factors of 0.90 and 1.10. On the size-matched control its extra seven addresses have little effect on the probability of finding a divisor.

The left norm polynomial has 1,190 distinct geometric roots on each of the four native fields. Frobenius fixes a target only if it fixes its labeled anchor. Computing the anchors and evaluating the four-of-eight trace sums gives all rational left targets. For the frozen right map write its numerator and denominator as A and B. Both have degree 16 and their gcd is 1. For each left target t on the field of order r, the grader takes the monic gcd of A−tB and Xʳ−X and extracts its distinct roots. It removes every address where one of the eight curve invariants is 0 or 1728, verifies the rational map at each remaining root, and checks that different targets have disjoint sets. No preimage in these controls needed removal. [Earlier left-target audit](cm-horizontal-eight-curve-local-grade.json) · [Preimage grader](cm-horizontal-cross-preimage-grade.py) · [Count receipt](cm-horizontal-cross-preimage-grade.json)

The last column uses one common uniform additive translate of the two frozen windows. On the active field the grader counts the union of all intervals centered at the preimages minus each window center. This covers 977,887 possible translations on the smaller control and 1,261,722 on the size-matched control. The active-field coverage bounds the success probability above. For a lower bound, choose the first active hit. Its address must also clear 16 exceptional residues in the independent silent field. Both bounds round to the displayed value. The pregrade search used fixed windows.

As an incidence check, shifting all output values of a fixed right map by one uniform field offset gives an exact average of 70(1−16/r) regular preimages. Each of the r−16 regular addresses lands in the 70-element left target set with probability 70/r. A degree-16 upper bound alone therefore supplies no average gain under uniform output shifts.
