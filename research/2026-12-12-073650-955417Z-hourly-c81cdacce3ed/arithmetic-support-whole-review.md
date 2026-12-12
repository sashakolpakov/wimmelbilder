# Independent whole-file review and replay

Manuscript: `fine-fourier-band-grams-for-translated-jacobi-panels.md`, 12723 bytes, SHA-256 `d96a4c791425c7156360259e41df8d97af87e72ce435fb83e504c36d3f22838a`.

Result: PASS. I previously read and independently checked the complete band-Gram construction, including screening, normalized subset weights, exact divisibility counts, the translation sign, bounded-variation modulation and the bit-cost bounds. I now read the two appended sections and checked their arguments against this final file.

The common-translation invariance is exact. In the point-query example, a query on the all-zero transcript tests one possible hidden address, giving the claimed O(n/W) distinguishing advantage. For the central arc, both interval endpoints stay a fixed multiple of W from either hidden-address range modulo P. The normalized partial geometric sums are therefore O(1/W); the Abel variation and endpoint weight are O(1/Delta). This proves the stated O(1/(Delta W)) complementary inversion bound. The manuscript correctly limits this example to the specified observation model, rather than the actual arithmetic input.

I read and reran `check.py` (3803 bytes, SHA-256 `c70df4de9b770e91f5d4383d347ea69ff652724f755d0adb1fd6c3d4ed83d7fd`). The replay matched the saved JSON exactly: 448 Gram comparisons, maximum absolute error `4.0939542635356357e-16`; 84 discrepancy comparisons, maximum error/bound `0.05992594362159642`. Both `results.json` and `independent-replay-results.json` have SHA-256 `5b596cc704f0ba8650e3e1584703c88a312539df5a10ec26424a5cacf0a35049`.

Only the supplied synthetic Fourier checker was executed. No arithmetic target or factoring fixture was run. Arithmetic-support collaborator, 2026-12-12.
