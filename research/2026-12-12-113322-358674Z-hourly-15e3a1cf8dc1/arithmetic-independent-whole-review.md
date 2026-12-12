# Independent whole-source and finite review

12 December 2026. I read the complete 14,801-byte source `linear-coordinate-fibers-of-a-masked-modular-quadric.md`, SHA-256 `5c488225447cc18dfa52d82807e2779f0cd531caf20a1a6c13cba2e25d7adfe8`, both finite protocols, and both checker programs. No mathematical correction was necessary.

The rotation has unit determinant w and gives the stated binary norm equation. For a regular right side, the norm is onto on units over each odd prime power. The map v/bar(v) has scalar-unit kernel and therefore gives the entire norm-one group uniformly. The imported AEM operation is used only with unit norm parameter and unit right side; the resulting seed is directly verifiable. This review does not implement or benchmark that solver.

The primitive-pair ticket probabilities are 1/(p+1) on one axis and 2/(p+1) on the union of the axes. They give the claimed mask rejection weights and the reciprocal-divisor score. Trial division factors only the ticket gcds; the expected sum of exposed prime bases is polynomial, including globally zero tickets. The independent geometric estimator has the stated relative variance. The kernel expansion and rotated sign in (4) are correct. Gaussian norm conditioned to be a unit is Haar on the unit group, which supplies the fair sign in the proper-support recovery argument. Its setup probability, integer recovery precision, and explicit rare informative-score event all check.

For singular fibers, the split equation becomes a product of two coordinates. Each nonterminal valuation layer contributes phi(p^e); at zero the extra all-zero first coordinate contributes p^e. In the inert case, a nonzero norm has even valuation and the stated shell size; a zero norm forces both coordinates to be divisible by p^{ceil(e/2)}. The uniform-external-coordinate algorithm charges the named-prime table, every mask rejection, and the factor search in expectation over the prescribed independent coordinate. It does not confuse that coordinate law with the true marginal law.

For the free-coefficient endpoint at p^{2e}, each layer below e has phi(p^{2e-k})^2 p^{2k} tuples and the terminal layer has relative weight p/(p-1). The resulting probabilities of no prime in the gcd and of the full local exponent are at most 1/2 and 3/5. The 39/100 split bound on an input with at least two native bases follows. The squarefree direct sampler, its uniform completion multiplicities, and the factor-known extension to arbitrary powers also check.

I independently ran `python3 -B check.py` and `python3 -B even_support.py`. Their stdout was byte-identical to the frozen reports:

* `results.json`: 248 bytes, SHA-256 `3bd9aeab3206d06d9b53f7427ee0078177e202be9c384be63bcea2150545a74a`.
* `even-support-results.json`: 207 bytes, SHA-256 `ce2c38596d9561b99e3c067ecadeafc23d62a4600f0223949f8abc5a069f8d4e`.

These reproduce the 6,860 slices, 3,420 regular slices, 310 masked rotated counts, 5,580 free-coefficient triples, 34 informative odd-support cases, and three square-input probability controls stated in the text. The separate even-support test gives readings 1 and 7/8 at both moduli, with exactly 24/48 and 72/144 informative unit norms. The tests are finite algebra and distribution checks, not runtime evidence for the asymptotic theorem.

The replay outputs are `arithmetic-replay.json` and `arithmetic-even-support-replay.json`. This receipt is public-clear. No manuscript or Git state was changed.
