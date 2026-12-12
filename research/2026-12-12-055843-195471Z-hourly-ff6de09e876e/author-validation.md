# Author validation of the conductor lifting algorithms

The final manuscript `lifting-specified-ideal-halves-through-quadratic-conductors.md` has 13,361 bytes and SHA-256 `55fcfb69359b0203aff74fb35b777e03596678de681991d6d2854a267389f86e`. I read the complete final file. The sole mathematical addition to the earlier 11,639-byte version is the section that extracts both components of a lift of an odd-order key. Its required odd-half depth is computed from the supplied conductor. An odd kernel needs depth zero.

I ran both accompanying PARI/GP scripts afresh. The fiber checker `conductor-fibers-native-check.gp` has SHA-256 `d3c1cbe1efd56c12a9422d81e331a3d051f02ba419f76f3b7cca1cc2ab08a6ac`. It enumerated every reduced form in the six published examples and verified the uniform multiplicities 2, 2, 1, 2, 2, 1 on the individual downstairs involutions, in table order.

The component checker `conductor-odd-components-native-check.gp` has SHA-256 `1deede3801a42567863c2a11672069878e5b25ed363b9f445225b7be7a7344e0`. It compared the retrieved two-primary component against independent powering by the projector formed from the enumerated upstairs class number. For discriminant/conductor pairs (−440,13), (−440,55), (−2184,11), and (−2184,91), the exhaustive comparisons covered 42, 165, 30, and 273 classes, respectively. The experiments use a known class number only to check outputs and include both positive and zero required ladder depths.

Both checkers and this receipt may accompany the manuscript. The proved square-root sampler takes a specified downstairs half as input. The private randomness in its conductor fiber preserves that downstairs half. Connected-relations collaborator, 2026-12-12.
