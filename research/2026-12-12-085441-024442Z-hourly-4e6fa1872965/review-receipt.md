# Exact coherent-orbit checks and mathematical audit

Completed 2026-12-12 by arithmetic_support_structure at root's request. Both protocols were written before their checkers. All displayed probabilities were computed by integer or rational arithmetic; no random sampling was used. Both final checkers were replayed and reproduced their frozen JSON byte-for-byte.

The hidden addresses are U^1,...,U^k. The main check exhausts 552146 coefficient/parent pairs over p=3,5,7,11,13 and k=2,3,4. For every prescribed sign word, the literal polynomial likelihood agrees with both the address-partition calculation and the order-divisor formula. There are 952 sign/parent comparisons after the polynomial cubes are summed. The average of each local normalizer over all sign words is exactly one, and the normalized mass of U=1 agrees with direct counting.

For independent all-square readings at k=ceil(log2 p_min), the exact proper-gcd probabilities at n=35,55,77,91 are respectively 293/594, 329/675, 2203/4950 and 1471/3366. The repeated-prime examples n=175 and45 give 7/11 and11/16. Direct enumeration of all parent units agrees with the CRT expression 1-product(1-alpha_p)-product(alpha_p/p^(e_p-1)); the higher lift digits therefore matter correctly when every prime base is selected.

For targets C^B_i X_i^2 with independent fair bits, both Jacobi-minus orientations were checked separately on all four semiprimes. Exact averaging over every bit word agrees with direct parent enumeration. In particular the larger-prime pure orientations have pure-prime extraction probabilities 745/2376 (n=35), 434031939/1296243200 (55), 2604303/7360000 (77) and 364891787/1231718400 (91), using k=ceil(log2 p_pure). These are finite census values, not a uniform asymptotic estimate.

The full posterior conditioned on all local orders being >=k is the exact all-generic reported posterior. Its total variation from the full posterior is exactly the posterior probability of the complementary event, not just a bound on the parent marginal. Writing g for the prior generic mass and Z(s) for the output density relative to Haar, this is 1-g/Z(s). The code checks the global sign sum and the factorized reciprocal-normalizer expression. Its actual-output average equals1-g, while its Haar average is <=1-g by E_Haar Z=1 and Jensen. All-plus targets are recorded separately. Both primes must admit generic parents for this conditional comparison; unsupported cases are omitted explicitly.

The uniform order-two audit also passes analytically. For a=1-1/p, c=1/p, A=2^(ceil(k/2)-1), B=2^(floor(k/2)-1), W1=c+2aAB and W2=(c+aA)(c+aB). Their difference W2-(a/2)W1=c^2+ac(A+B-1/2) is positive. Both orders have one parent, so the normalized order-two mass is at least (1-1/p)/2 times the U=1 mass. Therefore Pr(U=1)<=2p/(3p-1)<=3/4 for every k>=2. Exact weight checks cover all declared primes through k=32.

The separate sparse-controls checks cover (b,1,...,1) at n=77,143,323 in both local orientations, reporting simultaneous anomalies as well as pure-prime and total split masses. Its seven exact two-child discovery cases include genuine empty-child and empty-parent cases. Every nonempty status vector has per-attempt mass P_independent(vector)/(2theta); total success is q/(2theta). A parent with q=0 has zero success and must never be invoked as positive. No numerical approximation to a probability is used in these checks.

These files are finite evidence and proof checks only. No manuscript was published, no git operation performed, and no arithmetic target search or timing benchmark was run.

Evidence pins:

- `protocol.md`: 3159 bytes, SHA-256 `8332fd06d08b3c3793e7b08fc754323d9be71d04c4d19c59c57cc05a360898d0`.
- `orbit.py`: 2871 bytes, SHA-256 `3324288c72f89452cd52a672dfabeefa1f3a7df02f0b95abddccf1486b2391cd`.
- `check.py`: 4912 bytes, SHA-256 `719e4f801b680dc8cb055b7ffcba8a0113edadf47c0ca915ce2184f10f4c83d7`.
- `results.json`: 72262 bytes, SHA-256 `c18afd8da25c6abdb336b94b33ab8b55f568e4a72cfc4e0832d72723944376b0`.
- `sparse-controls/protocol.md`: 1317 bytes, SHA-256 `d1371f1f00a258717e3be342d28b102b6fab3f9ecaae21642673537785c2e54d`.
- `sparse-controls/check.py`: 2466 bytes, SHA-256 `f7716b0df781df8172d35cc7402ff9e5fafb40f5b2bff0456f71e92a0538b487`.
- `sparse-controls/results.json`: 7921 bytes, SHA-256 `ec24d977a71ee25a168795d69322e13c50aa37653206fd4a486ce30d2f09d4bc`.
