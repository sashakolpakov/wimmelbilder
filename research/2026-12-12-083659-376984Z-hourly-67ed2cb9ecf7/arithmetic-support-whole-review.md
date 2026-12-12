# Independent whole review and finite replay

Reviewed 2026-12-12 by arithmetic_support_structure. The complete source is `/Users/sasha/rumor/conditioning-polynomial-observations-at-hidden-addresses.md`, 20317 bytes, 93 lines, SHA-256 `4daf053679b10eb83dba745bf9683e93d2bf6b5595b9e53dd4376bd2ccecdcf2`.

The mathematical claims pass. I independently checked the labeled partition recurrence, interpolation and prime-power lifts, collision domination and independent gcd tickets, expected dynamic trial-division cost, exact reverse value sampler, and the near-one interval product coin for a coarse sign observation. The reverse sampler must retain the original residue on its saturated zero component, as the text does.

The two-site receiver correctly uses odd-exponent prime bases and the ordinary gcd. Its event has zero probability for a square input, which the receiver excludes. The sparse-atom proof uses one shared address-type flag, preserves independence of the fresh local signs after conditioning on the atom value, and changes at most the defective visits. The stated cutoff makes the defect base below 1/16. The posterior is close to, rather than exactly, uniform on random-sign atom values; the total-variation formulation in this final source is correct. The weak-regime source also passes: the no-defect probability is bounded below uniformly for every fixed type pattern, so averaging those patterns yields the displayed binomial lower bound without conditioning bias. Exact forward rejection then gives the claimed posterior.

Bit-cost qualification: for an arbitrary written rational lambda, the invoice includes its input length. The last displayed work bound should be read as polynomial also in that length, or with an explicit assumption that it is polynomial in k and log n. The target choices lambda=2^{-O(Q_n)} have short descriptions and satisfy the intended invoice. This is an accounting clarification, not a change to either probability proof.

Both predeclared deterministic checkers were replayed after the final implementation edit. Their stdout is byte-identical to the frozen JSON. `check.py` verifies 531189 coefficient/address pairs and 15256 address/sign likelihoods for the declared degree-3 and degree-4 field cases, plus exact ticket domination, composite reverse singleton laws, and modulus-9 higher-digit controls. `check_coarse.py` exhausts all evaluation pairs for n=9,45,77,125 with exact binomial integer weights. The n=9 event is impossible. For n=45,77,125, the one-random/one-plus posterior exceeds 0.999999 and the exact proper-gcd probabilities exceed respectively 0.925925, 0.941176, and 0.959999. The exact fractions, including even-exponent-zero controls at 45, are saved in the JSON.

No Monte Carlo estimates, arithmetic search targets, or asymptotic experiments were used. The exhaustive checks validate the stated finite identities and do not replace the proofs. `posterior.py` implements the local named-prime posterior only; it is not presented as an implementation of the full unknown-factor sampler.

Evidence pins:

- `protocol.md`: 2683 bytes, SHA-256 `5939886b1531606b8201ba65c4aa7a5dbbfae0a5b5858d16eb22f28ef103b065`.
- `posterior.py`: 6662 bytes, SHA-256 `1bd4ee590b26657d833ed8a16a37df8b70bdce39e1bb212e9df8f457be484206`.
- `check.py`: 4408 bytes, SHA-256 `49b30cbe2fd33496a8cbfed5000fef1dfe89cd52ffc00ff1f1a0708f4d38be7a`.
- `results.json`: 11764 bytes, SHA-256 `6ca35f2a5c307867bb080d5c4ace0a6364a9ec6894d7e0d0db6a2a18863b5940`.
- `check_coarse.py`: 2205 bytes, SHA-256 `d5e0cde31ab800f6ad0e909731b4c4c499f3fced38a916886a6be225a7295463`.
- `coarse-results.json`: 18811 bytes, SHA-256 `0d49a00aa3efcc1bfe57bf0f95297ff2db36ae935e8d6f66684dab318f2d774b`.
