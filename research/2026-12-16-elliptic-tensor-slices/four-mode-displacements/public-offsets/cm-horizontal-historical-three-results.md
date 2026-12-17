# Eight-curve search on three supplied historical decimal controls

**0/3 historical controls split.** RSA-100, RSA-250 and RSA-896 each had an eligible CM discriminant. All six policies completed both shifts and both windows. Every setup guard cleared. All 72 policy/window records returned zero proper divisors and zero whole-modulus hits. [Three decimal inputs](cm-horizontal-historical-three-decimals.tsv) · [Frozen protocol](cm-horizontal-historical-three-protocol.md) · [Per-input receipt](cm-horizontal-historical-three.json)

| Historical control | Modulus bits | Selected discriminant | Scalar addresses per policy | Verified divisors | Wall seconds |
|---|---:|---:|---:|---:|---:|
| RSA-100 | 330 | −1663 | 32,772 | 0 | 6.320 |
| RSA-250 | 829 | −383 | 32,772 | 0 | 17.457 |
| RSA-896 | 896 | −383 | 32,772 | 0 | 17.771 |

Each section was generated from the modulus alone. At each shift the solver tested both 8,193-address windows, one centered on the shift and one on the shift plus the integer square root. The first shift was zero and the second was the first offset from the previous public SHA-256 schedule. Each eight-curve policy evaluated 70 subsets per scalar, giving 2,294,040 named subset/address comparisons per historical control per coordinate choice. The original and doubled eight-curve sections, the two base unary sections and the two pair-trace unary sections all used the same offsets.

For comparison, a separate 48-bit control split on 9/64 fresh shifts using either eight-curve section. Earlier runs on one independently generated 928-bit control and one 928-bit challenge gave zero on the unshifted windows and zero on two fresh shifts each. These scores retain their own input and shift denominators. [Fixed windows](cm-horizontal-eight-curve-window-results.md) · [Fresh common translations](cm-horizontal-translation-repeat-results.md)

The isolated historical run staged five Python sources, the three decimals and the frozen protocol. Reproduce it with `python3 cm-horizontal-historical-three.py` from a scratch copy of this directory with python-flint installed. The per-input results include runtime. Their discovery SHA-256 is `2e0f5860e4bddc085d11778a7e43191c025626b9bfab77a4770d397c844fa683`. [Historical runner](cm-horizontal-historical-three.py) · [Section builder and common-translation code](cm-horizontal-translation-repeat.py)
