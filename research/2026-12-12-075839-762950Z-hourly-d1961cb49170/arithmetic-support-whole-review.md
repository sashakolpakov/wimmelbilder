# Independent whole-file review and replay

Date: 2026-12-12. Reviewer: arithmetic_support_structure.

**PASS.** I read the entire manuscript `calibrating-odd-square-contributions-in-jacobi-prefix-means.md`: 10,302 bytes, SHA-256 `285f7ce537f18ef4e785981e64fb3a046bf2ddf473e97012d037254eae149605`. No mathematical correction was found. This is an independent review of the whole proof; I contributed the related expected-cost observation for supplied-row square subtraction in the research discussion.

The review checked the exact accepted inverse-prime law, conditional progression tickets, the uniform finite-period error, and the prefix threshold for arbitrary odd composite inputs including unbalanced factors and prime powers. After the first prime the claim is correctly one-sided: complete nonsquare means are nonnegative, and square means can exceed the universal background. The first dyadic-band identity likewise correctly excludes composite multiples of native primes.

For the calibration, I checked the Mobius identity, odd Euler product, absolute tail, stratified factored-integer proposal, bounded ticket and confidence cost. For periodic marks, squarefree odd d decomposes as g e with e a unit modulo 2h, so the stated finite Euler coefficient is correct. Computing the remainder from only the incomplete period prevents large cancellation; the stated guard bits suffice for its ticket and the A-scaled main term. Numerical h and inverse accuracy remain charged. This computes the correction, not the missing signed ensemble prefix mean.

I read the frozen protocol and checker and independently replayed `check.py` with the global Python environment. The output is byte-for-byte identical to `results.json`, saved as `independent-replay-results.json`.

- Protocol: 1,734 bytes, SHA-256 `0f7ccd385d52dc0b21461c7df51b31839d20ff33d1763fecb473e7a7f0cab435`.
- Checker: 5,297 bytes, SHA-256 `12482f01c61237fae67f73c7328c45bb941b60c9d06868057f97844b6059e335`.
- Saved and replayed results: each 2,331 bytes, SHA-256 `7885d181b9ed022ff36f3586c1c95b7784e34eed9bc451a001933cf94ca68020`.

All 110 prefix checks, the direct-lift comparison at N=25, three certified endpoint-correction comparisons, and the declared 8,192-ticket demonstration passed. Maximum prefix/model error was `8.720238095238095e-06`; the smallest post-prime calibrated mean was `0.9999912797619047`. The ticket replay retained 208,984 raw proposal chains, observed error `0.0029841009186384326`, and its much larger stated 95% budget `0.30487258628027497`. The original checker does not numerically test periodic marks; that extension was checked algebraically here. These are the expressly requested frozen finite checks, not a factoring performance claim. No manuscript, publication queue, or Git state was changed.

## Final binding and marked supplement

The final manuscript is **11,095 bytes**, SHA-256 **`ef4cd5b98a3f2897d0dc4fe547b704bfb30c9948f8987b670b1468e923053307`**. I reviewed both changes from the whole-read version: the companion-title sentence correctly distinguishes the retained-lift law from the filtered nonprincipal variant, and the appended paragraph accurately reports the supplemental marked checks. The mathematical PASS carries to these final bytes.

I read the marked protocol, checker, and results and independently replayed them. All 87 singleton-mark calibration comparisons and all 116 first-band residue identities passed. The maximum certified calibration discrepancy is `0.00011866966185684042`, below the manuscript's `0.000119`; each first-band identity is exact. Saved and replayed JSON bytes agree.

- Marked protocol: 1,198 bytes, SHA-256 `f62ca1bf73022be3784e0041f5212b04431cc0259663b511ace4a686589762bd`.
- Marked checker: 3,505 bytes, SHA-256 `b329909bdc217a4b7076268c431df93b6c5253c3db4f3289f67b10f516bf6d9e`.
- Marked results and `independent-marked-replay-results.json`: each 3,213 bytes, SHA-256 `d1b62915e8abdb0ee766c87747eeef52f41beb6dfcc7ed39e9a812039b47d1bd`.
