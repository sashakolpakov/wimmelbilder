# Comparing sums on two groups of eight elliptic curves

The fixed parameter windows gave **0/3 verified splits** on one small control, one matched hard control and one hard challenge. Every input had 16,386 regular parameter values. The two eight-against-eight comparisons and the two unary comparisons each returned gcd one throughout. The solver received the decimal modulus and rebuilt the left CM cycle. It computed the right curves directly from the parameter. [Frozen protocol](cm-horizontal-cross-center-protocol.md) · [Solver](cm-horizontal-cross-center.py) · [Sealed outputs](cm-horizontal-cross-center.json)

| Input | Bits | CM discriminant | Window addresses | Wall seconds |
|---|---:|---:|---:|---:|
| fresh-24-00 | 48 | −383 | 16,386 | 1.46 |
| matched-hard-0 | 928 | −383 | 16,386 | 124.54 |
| hard-0 | 928 | −1663 | 16,386 | 128.87 |

Each left subset comprises eight CM curve positions, with 70 subsets registered at each of 17 vertices. The eight public right invariants are \(j_i=c+6000+17i\), \(0\le i<8\). For the doubled section put \(k=j/(j-1728)\) and \(f=8(1-k)\). On the twist \(y^2=x^3-3kf^2x-2kf^3\), the point \((2f,f^2)\) doubles to the abscissa \(\lambda(j)=4+14k+9k^2/4\). The code independently checked the tangent formula on all eight right curves at three parameters in each window. The two large cases ran concurrently. [Left sections, finite-field counts and original one-scalar benchmark](cm-horizontal-eight-curve-local-grade.md)

For the original coordinates the right sum is affine of slope eight in \(c\). For the doubled coordinates, \(u(c)=\sum_i\lambda(j_i)\) has degree 16 because its eight distinct poles all have order two in characteristic greater than 1728. A given rational target has at most 16 preimages. Grading **after the search** counted the regular preimages of the 70 inert-prime targets by finite-field polynomial gcds. The other prime had zero targets on either control.

| Control | Distinct regular preimages over the active prime | Number of targets having 0, 1, 2, 3, 4, 5 preimages |
|---|---:|---|
| 48-bit | 63 | 26, 30, 9, 5, 0, 0 |
| 928-bit matched | 77 | 24, 22, 20, 2, 1, 1 |

Thus adding eight curves on the right changed the scalar incidence by factors of 0.90 and 1.10 on these two inputs. On the matched control a uniform common translation of the full parameter windows would succeed with probability about \(2^{-443.3}\) on the doubled section. The deterministic windows tested here missed. [Preimage grade](cm-horizontal-cross-preimage-grade.json)

The blind search output has SHA-256 \(\texttt{c6606b2a75c7ac547932c834991292858a5894736b40263583b55816e570f673}\). To reproduce a row run \(\texttt{python3 cm-horizontal-cross-center.py N}\) in this directory, replacing \(N\) by its decimal value from the modulus-only manifest. [Public inputs](torsor-four-slot-inputs.jsonl)
