# Independent whole-file and numerical audit

Reviewed source: what-public-class-norms-can-recover-without-factoring-them.md, 12,048 bytes, SHA-256 e6319cb0417d180b952d00faec82096620d0366eecbc527a3a77ab065832be63.

Verdict: whole-file mathematical and numerical PASS. No correction requested.

The complete proof was read. The gcd-free refinement preserves all rational square-product relations and has the stated finite potential. A nonsquare coprime basis element imposes exactly one parity equation, regardless of its unknown prime factorization. The native sign map is linear modulo global sign. The primitive ideal construction J=H+tO works at every relevant prime; in nonmaximal orders its conductor-unit hypothesis is explicitly present. The saturated exponent charges its full written length and tests exactly the supplied odd prime support. The order-prime incidence estimate is correctly quantified on uniform odd classes in a fixed maximal order, including the shifted-divisor error term and possible bounds exceeding one. The finite results are identified as retrospective.

The independently written independent_audit.py imports no study implementation. It completely factored all 9,215 distinct leading norms appearing at 9,216 positions, verified primality and reconstruction of every factorization, and rebuilt all 144 parity kernels from the prime-valuation vectors. All norms are native units. Exactly five kernels are nonzero, each one-dimensional, with singleton positions 45, 63, 5, 29 and 40 in the five reported fields.

The same checker independently used PARI to regenerate every canonical square-power form, certify the exact orders of all 144 residual elements by prime-divisor tests, check the five exponent inventories by order-certified powers, and recompute every private terminal's proper gcds. Relations by arm are 17, 18, 18, 19, 19; splitting draws are 14, 14, 15, 15, 15; distinct inputs split are 9 in every arm. Every stored field record matched.

The connected-relations reviewer separately constructed number-field ideals and HNF products, without importing the study's tag routine. All five singleton certificates and the separate N=2419 demonstration passed, including (H+sqrt(Norm H)O)^2=H, the exact principal ideal generator, its norm, and its native scalar. Three panel ratios are synchronized (-1). The two mixed ratios are exactly 183978437543455 and 119287805257087, with the factors in the manuscript. The demonstration ratio is 1887, giving 41 and 59. That computation and its scope are recorded in independent-native-certificate-review.md.

Reproduction:

    python3 independent_audit.py PANEL_DIRECTORY SPREAD_HELPER_PACKAGE

Python with SymPy and PARI/GP is required. Standard output must match independent_audit.json. This audit uses true prime factorizations only after the outcomes, as verification; the study's proposed test does not require them.

Public verification pins:

* independent_audit.py: 6,746 bytes, b30aa5c6f348e7805bc591f9313008df6505c446dd9e275d55f6e217bbf1dac5.
* independent_audit.json: 1,418,191 bytes, 14ead32ac4631f1fd2f353cd1267941d0373964725b6ae29402476e5192873c0.
* independent_native_certificates.py: 2,997 bytes, eec12b64562732762f1c5db1b28a53cd53516c60aba50f87769a543ba4a9c367.
* independent_native_certificates.json: 1,516 bytes, 71be5a779031f07db28ef18223c66b0efa80ab0a02e634dda6071e3c2f402a19.
* independent-native-certificate-review.md: 1,540 bytes, ee7f0ecbbb5dd3762313890c66a59762e8e163000999791d664635758021e645.

All audit files are team-authored public material based on the already public matched panel. No original study file was modified. This audit does not establish an all-input success rate.
