# Predeclared finite scope

This protocol is written before the checker. It tests finite posterior identities, not a factoring target or a numerical claim about an untested asymptotic family.

For monic degree k with k independent free coefficients, exhaust every coefficient word and every ordered address word over F_p for (p,k)=(3,3),(5,3),(7,3),(3,4),(5,4). For each address word, compare the entire evaluation-vector multiplicity with interpolation on its distinct addresses. For every one of the 2^k prescribed sign words, compare its zero-filled likelihood with the product of the proposed block weights. Compare the total normalization and collision mass with an independent weighted-partition DP. Repeated addresses and all-mixed sign blocks are included.

The DP will also check the collision bound and divisibility-ticket domination exactly, using rational arithmetic, for k=3,4, p=101,257,1009 whenever p>=8k^2. These are scalar DP checks, not enumerations of p^k address words.

For the reverse singleton-value sampler, exhaust all uniform residues and every target unit at N=9,25,15,45. On the full-prime-power zero block retain the raw residue; on the complement use the target unit times its square. Compare the exact output multiplicities with the full-ring posterior density product. This specifically tests that higher zero digits are not erroneously replaced by a square.

At modulus9 and degree3, use address words (0,1,2),(0,3,6),(0,1,4). Enumerate all729 coefficient words and verify the evaluation constraints modulo3 and equality of the likelihood across all lifts of each coefficient word modulo3, for prescribed output units (1,2,1).

The implementation will expose an exact local posterior sampler using its partition DP and modular interpolation. Validation is exhaustive identities; no Monte Carlo frequency test is planned. No unpublished posterior oracle or target factorization is used.

## Additional coarse-event scope, declared before its checker

At root request, add n=9,45,77,125. Enumerate every pair (z0,z1) of residues, classify the actual zero-filled global Jacobi sign as deterministic minus, fair, or deterministic plus using the odd-exponent primes, and compute the probability of the event [5/8,7/8] by exact binomial integers with k=256 ceil(log2(n+1)). Weight all residue pairs by this likelihood. Record the exact posterior mass of the one-fair/one-plus case and the exact probability that one of the two RAW gcds is proper. The square n=9 must have event probability zero and is excluded from the receiver. Explicitly verify that zero at the even-exponent prime3 of45 alone is not a wildcard. No sampling or simulation is involved.
