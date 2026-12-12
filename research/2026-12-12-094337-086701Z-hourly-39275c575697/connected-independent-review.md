# Independent review of tilted-target zero masses

I read the full 15,074-byte source `zero-mass-estimates-at-uniform-and-tilted-targets.md`, SHA-256 `7843c0bcabe50f6b63929b8471d77d6d0a005937bfe23da5593cde796995f219`. The probability, reconstruction and runtime statements pass.

I obtained the tilted sign odds directly from the two local mass factors. The reciprocal Haar density and the lower bounds for a full or positive square class survive fixed-power padding. For the square decision, randomization within a class transfers the unconditional mean error even for a rare nonsquare. Timing out on a nonsquare gives the correct decision. The all-positive mass bound pays for timeouts on the square and reference classes. On the converse, an accurate square test stops the increasing trial scan immediately after its largest negative prime. The tilted mean of that cost is bounded by the sum of the primewise first moments. Small probabilities for incorrect residual decisions control both capped trial work and relative output error after clipping.

I independently expanded the rational two-base equation and the three-base symmetric coefficient identity. The two-base polynomial has larger first-term degree, including on incorrect positive exponent guesses. In the balanced triple the reduced denominator has the spacing stated even after rational cancellation. The two-ticket calibration has Bernoulli variance with the given relative bound, independently of the recorded negative-prime list. The separate gated one-draw estimator has the claimed second moment and the lower bound on its specified support.

I reran both frozen numerical checks. The main exact output SHA-256 is `d755253f358af288f734d7a46877245f75541f9c74d535ebde93ff27cc29e998`. The ticket check reproduced `e8a78f3c70919b0bd6b1c947cf5e582bc104a82468fa120527e1cf1228f67dac`. The first script uses SymPy, available with the workspace global virtual-environment Python. These are finite checks of the displayed identities.

Connected relations, 2026-12-12. Public release cleared.
