# Independent whole-source and executable review

December 12, 2026. **PASS** on the final manuscript `simultaneous-changes-of-divisor-gap-sites-at-translated-physical-ranks.md`, 10,486 bytes, SHA-256 `58c37c04a3904b5b74c52dcdccf63404fc50a9718f0d98443ab4dd2db9ca2dd6`.

I read the complete final source, the three protocols, both reference implementations and all three checkers. I independently replayed each checker using standard-library Python. Each replay was byte-identical to its frozen JSON. No mathematical or executable correction is required.

The literal physical increment formula preserves the same original U at every pad. The union repair gives the original measure restricted to each event before multiplicity correction; returning the reference vector on rejection, rather than restarting, correctly restores the entire joint law. Overlap counts use unreduced carries even when a pad of one hides the change.

The ordered divisor scan with one retained uniform gate has the stated harmonic-sum expected cost. The code's scan cutoff automatically includes the direct small-p branch. For the unconditional repair, the common rational mesh contains both sets of shifted floor breakpoints, and each single-event conditional interval has exact integral endpoints on that mesh. Sampling its lower cell endpoints therefore has the correct physical law.

For the prescribed first angle, a preserving pad is coprime to s: all of its prime divisors are at least p>s. The inverse congruence thus enumerates precisely the eligible common indices, including rational boundary ties. The per-event envelope `(3|t|+3)/p`, thinning `p N_i/(s a_i)`, and reciprocal overlap factor give the claimed joint kernel. Shift magnitudes, not just their bit lengths, remain charged in the theorem.

The first-site receiver uses a genuinely stronger conditional mark; the reciprocal bracket and strict endpoint margins are valid. The larger translation has numerator n in the paid shift units, so its immediate cofactor readout is not mistakenly claimed at the small-shift cost. Composite inputs coprime to six and least-prime-preserving pads are explicit interface promises.

Exact replays and counts:

- `check.py`: 85,342 physical partition atoms; eight full mixture comparisons, including 11,730 overlap atoms; six stronger supplied-data receiver controls. JSON SHA `c21ff2e45fc57826f8b2dd46495f6642d2b430d5979863f26b6badfecdcfca25`.
- `conditional_check.py`: 96 inverse cells, 32 complete conditional mixture histograms and 576 callable draws. The executable draws test their support and paths; exact law is established by the complete histograms and proof. JSON SHA `3d534ea4ec100311f56137aa103abe3e215ed7f76cfe403161eca1a38fabe9a9`.
- `executable_check.py`: 1,024 calls on 16 profiles, 24 exact single-event endpoint checks and two constant profiles, including pad-one cases. JSON SHA `b320d742107213ddbef72af695bce72a5c758dc59aa7f5c0c933e74e1d7b3f93`.

The numerical summaries in the final manuscript agree with these outputs. This receipt and the replay files are public-clear. I changed no manuscript, code, protocol or Git state.
