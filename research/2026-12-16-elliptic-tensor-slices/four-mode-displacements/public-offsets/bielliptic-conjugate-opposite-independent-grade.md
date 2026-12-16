# Native group verification for the opposite-parity conjugate sections

Independent PARI arithmetic reconstructed all 432 literal or doubled grids on the 160 ordinary holdouts and the 28+28 gradeable high panels. The finite/witness and first-proper-hit decision agreed on all 432. The 28 hard inputs had complete, negative modulus-only scans in both modes; their local fields remain unknown. None of the 244 production inputs hit a group-arithmetic guard. Each of the three actual reports below matched in just one of two split embeddings. The sign refers to the comparison of the full elliptic points. The inert cofactor had no equality in any case.

| Input | Multipliers as written | Scale | Verified divisor | Cofactor | Local equality |
|---|---:|---:|---:|---:|---:|
| 33,331,432,817,663 | (132,189) | 1 | 4,639,771 | 7,183,853 | + |
| 33,331,432,817,663 | (132,189) | 2 | 4,639,771 | 7,183,853 | + |
| 44,790,214,109,687 | (462,287) | 2 | 5,466,359 | 8,193,793 | − |

Over a gradeable prime r, use either of the two actual F_r roots of D when it splits; at the inert prime use F_r[s]/(s²−D). The code explicitly evaluates both split embeddings by swapping the two points and checks the inert Frobenius conjugates. It uses PARI elliptic point operations from the printed native curve, with ordinary integer comparison of the induced row and column indices, signed coordinate partners, tested-row counts and whole norms. For a second implementation a finite case with h=9,k=4,D=2 and fields of size 13 (inert) and 103 (split) exhausts the two cap-12 signed grids using explicit pair arithmetic and scalar double-and-add. It includes actual matches in both types of field.

## Exact criterion for the inert prime

Write π for Frobenius and U=[l]Z with l=1 or 2. The trace and anti-invariant difference of Z are B=(0,c) and S=(−h²,−kh²s). These follow from the two chord slopes h and zero. Under the standard D-twist (x,y)↦(Dx,Dsy), the latter becomes an ordinary rational point (−Dh²,−kh²D²). The PARI checks verify both identities, both identities' doubled point equations, and doubling after the twist.

For even i and odd j, [i]U=ε[j]πU is impossible if U has even order: Frobenius preserves its order and the left and right 2-primary orders differ. For odd-order U the equality holds exactly when

    ord([l]B) divides i−εj,    ord([l]S) divides i+εj.

Applying 1+π and 1−π gives necessity. Conversely, twice the proposed difference vanishes if both divisibilities hold, and that difference has odd order. This is an input-grading test once the inert prime is known. It makes no assumption that the two conjugate points have equal native orders on the split side.

Of the 160 inert holdout fields, 92 had even ord(Z), and the other 68 had at least one of the two orders outside the entire coefficient window. At doubled scale 54 still had even ord([2]Z); the remaining 106 all had an order exceeding the window. Thus these two exclusions account for all 320 inert-side negatives. The largest observed 2-adic order valuation was 15. The order test used the ordinary and twisted base-field orders and the 2-primary component of Z in F_(r²), checked independently against the full grids. It took 0.079 seconds of wall time with PARI on this run. For the full grid grade the observed wall times were 12.14 seconds for the ordinary holdout, 3.54 seconds for the historical high panel and 6.64 seconds for the high generated panel, executed in parallel.

## Reproduction

Use Python's standard library and a PARI/GP executable named `gp` on the path. In one directory place `bielliptic-conjugate-opposite-grade.py`, its matching `.gp` source, `bielliptic-conjugate-opposite-protocol.md`, the four original conjugate solver JSONL files, the four corresponding `bielliptic-prescribed-row-{holdout,known,matched,hard}.jsonl` setup receipts, and the previously published `bielliptic-horizontal-grading-keys.json`. Run the Python grade once with each panel argument `holdout`, `known`, `matched`, `hard`, `toy`. Add `bielliptic-conjugate-opposite-inertia.py` and its matching `.gp` file and run the Python script for the native-order partition. These are graders for the recorded solver and the stated group laws; the grading keys do not enter its candidate choices.
