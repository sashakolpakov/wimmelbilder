# Independent whole review and replay

Reviewed 2026-12-12 by arithmetic_support_structure. Source: `/Users/sasha/rumor/eight-equal-unit-observations-on-one-short-weierstrass-cubic.md`, 15609 bytes, 125 lines, SHA-256 `9718af3c4c78d4b90f041e3de9d22277ef9f7e574a110caa1897afd6282553bf`.

PASS. I independently read the entire manuscript, derived the likelihood normalization and full scrambler reconstruction, checked the forward/inverse plane formulas, and reviewed the named-prime repair and unknown good-component sampling.

At a nonzero field value each signed ordinate corresponds to exactly one scrambler root; at a zero reduction the formal ordinate has weight one, the unit scrambler is free and the replacement unit equals the prescribed target. Higher coefficient and address digits remain uniform. The zero branch does not assert a lift of a zero ordinate to a genuine curve point over the prime power. Multiplying both scramblers as stated handles supplied square multiples of the common target.

For (8), the first-pair and zero-ordinate exclusions, the extra-point chart failures and the conic-minor failure each have their stated counts. The plane cubic is geometrically integral on the tested chart even for singular short models, and none of the excluded lines is an extra component. A nonzero degree-at-most-two rank-test polynomial therefore removes at most six points. At k=8 the numerator is 92, and the displayed 184/p bound holds for p>=17. This suffices uniformly on every curve before averaging its posterior weight.

For (9), the proposal denominator is p^(k+4). Every good augmented incidence has exactly one preimage, with two genuinely free nuisance coordinates. The numerator is p^2 times the sum of the kth affine point counts. Jensen's inequality gives the displayed lower bound. The rational maps and unique unit-ordinate lifts preserve this count at every prime power. The global union bound is applied only after the small primes are removed.

The proposal probabilities dominate the exceptional probabilities by the required fixed margin. I also read the cited explicit odds-walk construction: its bounds remain valid at odds at most 1/8, since its scaling constants stay below 2 and the upward drift still exceeds 1/2. Initial proposal and final retention probabilities cancel the rare conditional costs. Independent trials justify the cost identities even when a trial's work and success are correlated. The source makes no claim that every conditional rare call is cheap by itself.

Both frozen programs were replayed with Python -B. Their output is byte-identical to results.json and ring-results.json. This includes 12832 admissible first pairs (864 singular), 194496 point round trips, the seeded full-eight interpolation checks, and the separately preregistered full-arity tests at 101^2 and 29*101. The small-ring fallback is explicitly distinguished from those full-arity tests. These finite identities do not substitute for the probability and expected-work proof.

The cited [Schoof paper](https://pages.cs.wisc.edu/~cs812-1/Schoof85.pdf) was opened and its deterministic polynomial-bit point-count statement checked. The manuscript uses expected polynomial square-root sampling separately. The [Huber reference](https://arxiv.org/abs/1308.1562) supports the fixed-gap linear-factory setting; the exact auxiliary-bit invoice here is supplied by the explicit local odds walk.

Evidence pins:

- `protocol.md`: 2432 bytes, SHA-256 `62974a953155c6efa054b8be027f5d08908990b8dd53e3e5a2f479a7ac6ab213`.
- `check.py`: 7470 bytes, SHA-256 `27a365d4028e59c38470c3ba97b13e6724a5aef234753b239c3e79fb84549cd8`.
- `results.json`: 1315 bytes, SHA-256 `5fc106b69c8cbbd787430b47885a8eb403ca548d22520c0b5e7bd99c8fd0d7c4`.
- `ring-addendum.md`: 407 bytes, SHA-256 `c848ca8e3202389d480523d82bb941a022beace53c6753ac82f282794e94be2e`.
- `ring_check.py`: 1027 bytes, SHA-256 `b23db5e1cf47c83122632b5d6eceae97313671606804471c641207cf42916c3a`.
- `ring-results.json`: 1084 bytes, SHA-256 `a5d450fec5b923272cc2dc39a303507512e4ad404dab8057fcb0ff01822190ef`.
