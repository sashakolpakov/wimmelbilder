# Edge contrast in a 7,571-pixel signed scan

At any width \(n\) below a known Hadamard order \(h=n+d\), keep \(n\) columns of a real Hadamard matrix. Using all \(h\) masks gives exactly orthogonal columns. Dropping any \(D\) rows, with \(D=d\) for a square crop or \(D=d+b\) after \(b\) further losses, gives a matrix \(A\) satisfying
\[
 (h-Dk)\|x\|_2^2\ \le\ \|Ax\|_2^2\ \le\ h\|x\|_2^2
\]
for every difference image \(x\) supported on at most \(k\) pixels. Each omitted signed row takes away at most \(k\|x\|_2^2\) by Cauchy–Schwarz. This applies when the only difference between two ideal strips is the displacement of an edge by \(k\) pixels. In the [arithmetic scan](short-signed-scans-of-square-point-directions.md), differences of possible histograms have support at most 32. The same inequality controls the decoder once actual mask readings are available.

## The saved matrix at a width one below its order

Use the [certified 7,572 matrix](/Users/sasha/butson_towers/artifacts/hadamard-7572/README.md). Multiply each column by the sign in its last row, making that row all ones. Delete the last row and last column. In the remaining physical column order the resulting square has
\[
                  A^\mathsf T A=7572 I-\mathbf1\mathbf1^\mathsf T .
\]
Every zero-mean contrast has full squared gain 7,572 and constant brightness has squared gain one. The crop has condition number \(\sqrt{7572}\). A condition number for the whole image and the ability to see a particular feature give different assessments of this same design.

For each start \(j=0,\ldots,7563\), form \(y_{ij}=\sum_{v=j}^{j+7}A_{iv}\), the difference of signed readings for two unit-contrast edges eight pixels apart. The squared norm of every column \(y_{\cdot j}\) is \(7572\cdot8-8^2=60{,}512\). In each row order delete every possible nonwrapping block of 100 readings in turn. The table gives the worst case over all \(7{,}564\times7{,}472=56{,}518{,}208\) choices per order. Each row uses the same signs, images, exposure count and number of losses.

| Mask order | Largest squared signal lost | Minimum fraction retained |
|---|---:|---:|
| Saved row order | 2,004 | 96.6883% |
| Shuffle, seed 0 | 1,416 | 97.6600% |
| Shuffle, seed 1 | 1,440 | 97.6203% |
| Shuffle, seed 2 | 1,496 | 97.5278% |

The shuffles are NumPy Generator(PCG64(seed)).permutation(7571), applied to the retained rows. To reproduce the table, take sliding sums of eight signed columns and square them entrywise. In each row order take consecutive sums of 100 rows and find the largest entry. In the saved order a maximizing zero-based pair is lost-block start 5,014 and changed-pixel start 2,082. The packed sign bits used in this calculation have SHA-256 bc3cb6fca9243a6ef01c82de2a446080c8866e0f30d76c0f23ef0508ae5e2e9b.

This is a noiseless signed-measurement experiment at registered integer positions. Squared signal separation also applies to equal independent Gaussian noise after scaling by its variance. Translating it into a localization error under photon noise requires optical throughput, scene brightness, registration and a count model. A sequential implementation with complementary masks must charge both exposures. The permuted sequence is a possible new layout when the instrument permits that physical order.
