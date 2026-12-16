# Eight CM curves per section across 16,386 scalar addresses

The doubled elliptic section returned zero proper gcds and zero whole-modulus zeros on the three prespecified inputs. It used 70 choices of four reflected pairs from the 17-vertex horizontal isogeny cycle. Each choice sums the abscissas of actual doubled points on eight curves. The original j-coordinate section, the base unary checks, and the reflected-pair unary checks all cleared the same windows. [Frozen protocol](cm-horizontal-eight-curve-window-protocol.md) · [Per-input receipt](cm-horizontal-eight-curve-window.json) · [Solver](cm-horizontal-eight-curve-window.py)

| Input | Bits | CM discriminant | Tested addresses | Doubled subset/address choices | Verified divisor | Seconds for all six policies |
| --- | ---: | ---: | ---: | ---: | --- | ---: |
| fresh-24-00 | 48 | −383 | 16,386 | 1,147,020 | None | 0.75 |
| matched-hard-0 | 928 | −383 | 16,386 | 1,147,020 | None | 20.16 |
| hard-0 | 928 | −1663 | 16,386 | 1,147,020 | None | 18.15 |

These are three individual probes, covering one small control, one independent size-matched control and one corrected challenge. The sealed three-input receipt has SHA-256 `60fb82345d50315891a323cb137ce7799231a60ad69659679073db738e1f16f2`.

An independent Python process in an isolated directory received only the three decimal integers, the window solver, the horizontal compiler and the arithmetic trace helper. It computed its comparison digests from the decimal inputs. All three records matched the sealed receipt field by field after removing the elapsed time. The sealed receipts were available only to the verifier outside that process.

For each input the solver rebuilt the class polynomial and the horizontal two-isogeny relation from the modulus. It checked the hashes of the original and doubled traces against the prior cycle receipts. For both coordinate systems the product of the 70 characteristic polynomials had degree 1,190. Guarded Euclidean division proved its derivative coprime over both native fields, certifying 1,190 distinct geometric values on each. The corresponding unary degrees were 17 and 136, both squarefree. [Pure arithmetic trace helper](cm_horizontal_registered_traces.py) · [Doubled-coordinate identity](cm-horizontal-kummer-extension-protocol.md)

Each eight-element support has a unique center of reflection on the 17-cycle. A second center would give a nonzero translation preserving that support, which would then be the entire cycle. Distinctness therefore identifies rational roots with fixed supports. A reflection fixes 70 supports centered at its sole fixed vertex. A nonidentity rotation fixes zero supports and the identity fixes all 1,190. For a common uniformly random translation of these addresses, if both native primes are at least \(2^{463}\), the union bound is at most \(16{,}386(70+1{,}190)/2^{463}<2^{-438.7}\). The deterministic address windows were checked by the run itself.

Retrospective grading on both known controls found 70 rational targets on the inert prime and zero on the other prime, for each coordinate. The original and doubled coordinates yielded disjoint target sets on the active prime. On the 928-bit matched control the probability of a hit after one common uniform translation of the whole window program was approximately \(2^{-443.4}\) for the doubled coordinate alone and \(2^{-442.4}\) for either coordinate. [Native target counts and exact coverage calculation](cm-horizontal-eight-curve-local-grade.md)
