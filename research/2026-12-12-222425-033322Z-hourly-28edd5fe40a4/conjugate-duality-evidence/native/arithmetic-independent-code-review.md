# Independent code and replay review

Reviewer: arithmetic_support_structure. Date: 2026-12-12. Result: PASS within the finite known-field scope below.

I read both registered protocols, the complete standard-library checker, the coefficient provenance and the accompanying scope statement. A fresh `python3 -B check.py` replay was byte-identical to `results.json`. I checked the quadratic-extension arithmetic, independent counts of each curve and its conjugate, symmetric expansion of the pinned modular-polynomial tables, native-characteristic exclusions, squarefree-part bounds and the equal-parity shortest-vector enumeration.

The bound files are:

| File | SHA-256 |
|---|---|
| `protocol.md` | `101031b8061836aeaef072568de88bc149c8ba53271fa284721ac43577f911b1` |
| `primitivity-protocol.md` | `1c6a50cd3aacf0b216ea10744d63e74e820b95953a6cda2c9f8f1946cc829944` |
| `check.py` | `f172f09c524bac418e3b0d0b500d18e798fea6174cb6af64819d0fd3867895df` |
| `results.json` | `c94c07e6218221575f8c9dfda6ef1a32410e4a6d74e16f867d063e039ae60d1f` |

The complete survey contains 1,543 quadratic-extension j-invariants, of which 1,531 chosen models are ordinary. There are 290 positive and 4,279 negative prime-to-characteristic correspondence tests; 24 native-characteristic tests are explicitly skipped. The 282 squarefree-eigenray cases with |T|<p pass the four-shortest-vector check, and all 840 tested degrees below their certified shortest degree miss. The preselected mixed level-25 and CM discriminant -15 level-two examples are disclosed as targeted controls rather than random discoveries.

These are native forward checks over supplied small prime fields, including one deterministic model per j. The squarefree condition is a sufficient primitivity certificate, not a classification of every primitive Hom lattice. The controls do not acquire native traces, endomorphisms or shortest isogenies from a bare composite, and the observed finite proportions are not asymptotic estimates. No mathematical or implementation correction was needed in this scope.
