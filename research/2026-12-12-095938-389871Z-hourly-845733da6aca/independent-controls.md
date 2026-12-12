# Independent exact-law controls

All preregistered checks pass. The protocol was written before execution. A second execution is byte-identical to the frozen output. This receipt records finite controls of the mathematical laws; it does not certify a not-yet-supplied complete sampler implementation or an asymptotic factoring runtime.

There were 63,386 enumerated parent/coefficient pairs across n=9,15,25,45. Their local observation likelihoods include independent uniform unit-square scramblers and independent fills: after removing the common phi(n)^(-2) factor, each evaluation has weight 1 at a zero field residue, 2 at a nonzero square, and 0 at a nonsquare. Every conditional coefficient probability agrees with the field construction and independent uniform higher digits. The first-coefficient marginals pass 14,780 additional exact comparisons at h=1,2,3,L,2L, as do all parent laws and product-law collision probabilities. Independence of the rows conditional on the parent extends this single-row conditional check to the coefficient word.

At n=15 the exact collision probability is 2119815/2400542 at h=L=5 and 1427848153945695/1439348012258501 at h=2L=10. The corresponding probability that both field parents equal one is 61509375/76817344 and 11350209638671875/11514784098068008.

The repeated-support controls distinguish the higher-digit law from the literal parent U=1. Conditional on all field parents being one, gcd(U-1,45) is 15 with probability 2/3 and 45 with probability 1/3. The gcd of two or three independent differences recovers the radical with probabilities 8/9 and 26/27. The analogous probabilities at 9 are the same, and at 25 are 4/5,24/25,124/125. The unconditional high-count gcd distributions differ from the conditioned distributions by at most the exact noncollapse probability; this was checked with rational arithmetic, with floating approximations used only for the small reported summary values.

All 2,303 complete complement bands recover precisely the true prime bases whose complements lie in [S,2S). The 2,303 deliberately incomplete-list controls produce no spurious candidates; 13 allowed missing primes demonstrate that the test is not asserting coverage for incomplete acquisition. A residual is admitted only after a primality test and every candidate is filtered by its actual complement.

Evidence SHA-256:
- protocol.md: f2aee47d3ffa2a282d9b8b58b2f8e3a894c1cd5ba99b12d5f2987106c0e21611
- check.py: 6f76b1333320696928b5adbfd10c990942c20c41281298e8f0da256c515d495c
- results.json and replay.json: d0edec70f9beb5fbaf9c3d1f9bb988af5a0863a50196fc8eb0fc3df16645fcd4

This package is public-clear. No manuscript, Git, or publication queue changes were made by this reviewer.
