# Independent replay of the two divisor windows

The replay used the frozen protocol cc162bdd and redacted input d92c051c. I ran it with Python 3 and PARI/GP 2.17.4. It constructs helper roots using prime certificates and finite-field square roots, independently generates and lifts every multiplier orientation, and uses CRT to form the lattice with modulus M=Cm². The primary search code is never imported.

For each lattice the replay reduces the relative norm form by a determinant-one change of binary basis and checks the Gram identity. PARI qfminim enumerates the complete positive disk in that reduced basis up to negation. An additional exact integer check independently counts its lattice points. For a Gram matrix with first row (A,B) and determinant N, fixing y leaves the integer interval given by (Ax+By)² ≤ A k² − N y². The integer interval counts include both signs and zero. The replay verifies the corresponding cardinality, membership and uniqueness of every sign-pair returned by PARI before selecting primitive directions.

At the region's outer radius the two panels respectively gave 8,120 and 1,764 disks, with 30,696 and 6,838 primitive directions up to sign. Undoing reduction, checking exact square norm, and restoring all signs yielded the same record sets as the primary search at both cutoffs. The comparisons cover the multiplier, absolute coordinates, residual and full denominators, native root, reference, both gcds and mixed flag. Independent sign changes of both ambient coordinates are realized in the aggregate of all helper and multiplier orientations before the absolute-coordinate quotient.

| N | Residual bound | Rectangles with points | Distinct points | Rectangles splitting N | Mixed points |
|---|---:|---:|---:|---:|---:|
| 730838514073 | 924 | 8/10 | 17 | 4/10 | 4 |
| 730838514073 | 1848 | 9/10 | 23 | 4/10 | 6 |
| 187594291747441 | 3700 | 1/1 | 1 | 0/1 | 0 |
| 187594291747441 | 7400 | 1/1 | 1 | 0/1 | 0 |

The multiplier-one controls were empty. Both forty-bit rows concern the same native factorization. The follow-up used eleven rectangles from two moduli with previously known empty controls. Its outcomes apply to those finite inputs and the specified residual cutoffs. The archive may include this receipt, the independent script and its complete output. Reproduce in this directory with python3 pari_window_replay.py.

| File | SHA-256 |
|---|---|
| protocol.txt | cc162bdd364308da0071e7067f35ff8a8a5cb47b671a462c7355811e56c68a8d |
| inputs.json | d92c051c132136d4520b9b82a499a1646fac9217956a1b34714b5f8e1619950e |
| results.json | bfcab68389c83d33ae363f5c9aa923b80bdc9686239af81087e552a21128be6d |
| pari_window_replay.py | 1e193e5336d4cb2f29974b756e2a1d76c9ab0bb5c1d90ad6cb6b2e1aebcbdc9b |
| pari_window_replay.json | 2110c5e3cfd96d95a092fa453ace6565d65927afbf19cc1c6ecf747206fe7c1d |
