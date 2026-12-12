# Combining native square roots across twelve prime twists

The square roots produced by different quadratic fields in the prime-twist experiment all live modulo the same input \(N\). This permits an exact comparison even when the corresponding ideal classes live in different groups. On the six 48-bit inputs in the reused panel, pooling the roots split all six. On the six 64-bit inputs it yielded no square dependency. No exponent test or class-number computation entered this readout.

For each input use the 64 successive public square powers in each of the twelve held fields, with a native root \(r_i\) for each leading norm \(a_i\). The 768 pairs form one bank. The square-dependency test needs only the equalities \(r_i^2=a_i\bmod N\). Refine the rational norms into pairwise coprime bases using integer gcds, find a basis of the binary combinations with square product, and divide the product of the roots by the ordinary integer square root for each basis vector. Every mixed sign gives a verified gcd; the readout covers the entire space regardless of which basis binary elimination returns. The number of mixed **basis vectors** in the table refers to the recorded elimination order. The presence of a mixed sign is independent of this order. [Original matched field panel](https://github.com/sashakolpakov/wimmelbilder/blob/2681a1d9a75e56fb64ffd077a3da1e33d033308b/research/2026-12-12-052621-436806Z-hourly-ebf2e85fd73c/spreading-a-fixed-odd-order-test-across-twelve-prime-helpers.md) · [Public modular roots from odd halves](https://github.com/sashakolpakov/wimmelbilder/blob/d66f2421345c1a73267136f7bb793b53ad563760/research/2026-12-12-053048-138728Z-hourly-162747d1310a/public-odd-halves-and-oriented-conic-returns.md).

| 48-bit input | Pooled dimension | Mixed basis vectors | Verified proper divisor |
|---:|---:|---:|---:|
| 175674564248723 | 13 | 5 | 12986783 |
| 209477389952009 | 3 | 1 | 13738297 |
| 184578607050307 | 13 | 9 | 13107767 |
| 197135467717351 | 5 | 1 | 13071887 |
| 259857296668243 | 8 | 6 | 15788023 |
| 194371673179553 | 5 | 3 | 13809937 |

All six 64-bit rows had dimension zero. Pooling gave 47 independent dependencies in total and 25 mixed vectors in the recorded bases. Testing each field on its own had recovered only two of the 48-bit inputs with this readout. Both individual-field hits arose from a single square leading coefficient. The original fixed-exponent spread study had already recovered all six 48-bit inputs and three of the six 64-bit inputs. The pooled calculation adds four input hits to the within-field square test and no input hits to that earlier nine-input result.

The collaborating researcher also asked whether two norms in a common field had a quadratic-integer norm reference beyond rational square parity. For reduced leading norms \(a_i,a_j\le\sqrt{|\Delta|/3}\), such a reference must satisfy
\[
             4a_i a_j=u^2+|\Delta|v^2.
\]
The bound forces \(|v|\le1\). The case \(v=0\) is rational square parity. For \(|v|=1\) the criterion is that \(4a_i a_j+\Delta\) be a nonnegative square. The parity of \(u\) then agrees with the quadratic order discriminant, and comparison to \(2r_i r_j\) reads the native sign. This checks all integral norm references for the pair's numerical product. It has no orientation or principality requirement on the two specified ideals themselves.

On the separate selected example supplied by the collaborating researcher, \(N=2501\), \(\Delta=-47519\), \(a_1=102\), \(a_2=118\), \(r_1=1502\), and \(r_2=937\). The ordinary product is nonsquare; \(4a_1a_2+\Delta=25^2\), and comparing \(2r_1r_2\) with \(\pm25\) gives 41 and 61. On the matched panel the square test had **zero** hits among all \(144\cdot64\cdot65/2=299520\) within-field unordered position pairs, including the diagonals. In particular the two earlier productive singleton square norms had no such partner in their respective banks.

This is a follow-up on known inputs and known per-field parity outcomes. The new design was recorded before the pooled calculation and pair enumeration (SHA-256 prefix af527be2b57dedc8). To reproduce the calculation pass the original spread package and the companion public-norm package, in that order, to the script. It checks every reported factor against the input and records the positions (helper, squaring index) of every mixed basis comparison. A probability of finding a mixed dependency for arbitrary inputs at quarter-scale bank sizes remains unknown. [Design](design.txt) · [Replay](compare.py) · [Per-input dependencies and gcds](comparison.json).
