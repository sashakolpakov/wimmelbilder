# Small-denominator norm conics on a prospective four-modulus panel

The search found a factor on four of 27 retained prime rectangles at denominator bound \(D_0=\lfloor N^{1/4}\rfloor\), and on seven at \(2D_0\). At the larger bound, six successful rectangles came from the 24-bit modulus and one from the 32-bit modulus. The ten rectangles at 40 bits and the single rectangle at 48 bits gave no primitive points in any of their four channels. These are descriptive counts on four fixed inputs. Several rectangles share a lower row, and the number of rectangles varies with the search caps.

## Protocol and input isolation

The 3,647-byte protocol was frozen at SHA-256 `2df226383ff0e547bf922b74d36ff78a3ff444bd0cd3fb02658df514d5db8538` before generating the moduli or observing search outcomes. Its nominal product sizes were 24, 32, 40 and 48 bits. For each size \(m\), set \(Y=2^{m/2}\). Two fixed SHA-256 labels selected starting integers in the intervals \([23Y/32,25Y/32)\) and \([27Y/32,29Y/32)\). The first prime at or above each start, taken cyclically within its interval, supplied a factor. The separate fixture constructor wrote the four products into a modulus-only input file and the factors into a verification key. Acquisition read only the products. After acquisition, the key checked each discovered factor and the generation rule.

For each \(N\), the first center was the least \(b\ge 2^{24}N\) with \(b\equiv11\pmod{24}\). Subsequent centers advanced by 24. A lower row consisted of \((b-72,b,b+72)\), with all three entries prime and all three symbols \((N/\ell)=-1\). The lower search stopped at eight such rows or 250,000 centers. For each retained row, the program tested shifts \(144Nv^2\) with \(v=1,\ldots,4096\) and retained the first two eligible upper rows, or all it could find by the cap. It continued after zero-upper rows. The primary program used a primality screen followed by PARI/GP primality certification on every accepted prime. Every modulus, capped search and retained rectangle appears in the full data.

| Bits | Modulus | Lower centers tried | Eligible lower rows | Upper shifts tried | Lower rows without an upper | Rectangles |
|---:|---:|---:|---:|---:|---:|---:|
| 24 | 10,805,027 | 108,915 | 8 | 23,412 | 0 | 13 |
| 32 | 2,775,475,883 | 250,000 | 3 | 8,727 | 1 | 3 |
| 40 | 730,838,514,073 | 195,827 | 8 | 24,519 | 1 | 10 |
| 48 | 187,594,291,747,441 | 250,000 | 6 | 24,576 | 5 | 1 |
| **Total** | | **804,742** | **25** | **81,234** | **7** | **27** |

The 32- and 48-bit inputs exhausted the lower-center cap. At 48 bits all six upper searches exhausted the 4,096-shift cap. The protocol kept these shortfalls and used the original bounds throughout.

## Points and gcd outcomes

Write \(L_i,U_i\) for the lower and upper primes in column \(i=0,1,2\). For each rectangle the channels were the three products \(C=L_iU_i\) and the crossed product \(C=L_0L_2U_0U_2\). For every auxiliary root \(v_0^2\equiv-N\pmod C\), the program listed the ambient-primitive integer points
\[
 a^2+N b^2=Cd^2,\qquad a\equiv v_0b\pmod C,\qquad 0<d\le2D_0.
\]
It Gauss-reduced the binary lattice and tested the primitive vectors in the exact norm ellipse. Only the auxiliary helper root entered the enumeration. Both signs of \((a,b)\) were retained with \(d>0\). Each listed point was assessed at both prescribed thresholds. All returned denominators were invertible. A point counted as a hit if \(\gcd(a/d-h,N)\) or \(\gcd(a/d+h,N)\) was a proper factor, with the inherited reference \(h=L_i\) or \(L_0U_2\) modulo \(N\). A rectangle counted once when any of its channels succeeded. The earlier denominator-eight example motivated the method and is outside this panel. [Listing theorem and earlier fixture](https://github.com/sashakolpakov/wimmelbilder/tree/d72496b048ebeb34b07a890f5507268c2e155075/research/2026-12-12-041036-148810Z-hourly-2c764c43f150)

| Bits | Denominator bound | Rectangles without points | Rectangles with points but no hit | Hit rectangles | Listed points | Hit points |
|---:|---:|---:|---:|---:|---:|---:|
| 24 | 57 | 8 | 1 | 4 | 28 | 20 |
| 24 | 114 | 5 | 2 | 6 | 60 | 28 |
| 32 | 229 | 2 | 1 | 0 | 4 | 0 |
| 32 | 458 | 1 | 1 | 1 | 8 | 4 |
| 40 | 924 | 10 | 0 | 0 | 0 | 0 |
| 40 | 1,848 | 10 | 0 | 0 | 0 | 0 |
| 48 | 3,700 | 1 | 0 | 0 | 0 | 0 |
| 48 | 7,400 | 1 | 0 | 0 | 0 | 0 |
| **Total** | \(D_0\) | **21** | **2** | **4** | **32** | **20** |
| **Total** | \(2D_0\) | **17** | **3** | **7** | **68** | **32** |

Of the 108 channels, 100 were empty at \(D_0\) and 95 at \(2D_0\). The 24-bit split gave 2,953 and 3,659. Its distinct successful denominators through the larger threshold were 6, 18, 37, 38, 74 and 114. On the 32-bit input the crossed channel at lower center 46,564,758,397,525,691 and \(v=535\) gave both factors, 48,091 and 57,713, at denominator 359. The full output retains signs, helper roots, point coordinates and gcds for every channel, including unsuccessful points.

## Reproduction

Run the following from the evidence directory using Python with SymPy and PARI/GP available on PATH.

```sh
python3 make_fixtures.py .
python3 acquire.py moduli.json > local-results.json
cmp local-results.json results.json
python3 verify_and_summarize.py . > local-summary.json
cmp local-summary.json verified_summary.json
```

The archive keeps the protocol, the factors used to verify the fixed fixtures and the separate modulus-only file. In `results.json` each attempted center or upper shift has a status byte recording acceptance, the first composite position or the first failing color. The lossless compressed streams, their checksums and deterministic candidate order reconstruct every attempt. The primary output is 486,469 bytes with SHA-256 `e8889d254a12f478dae2def47cb1cb8558b808162594a7fa3469121e102578e8`.

An independent implementation repeated all 885,976 candidate decisions from the four moduli using PARI/GP. It used prime-field square roots, CRT, lattice reduction and a separate short-vector enumerator at 256 decimal digits. It matched all 756 auxiliary-root lattices, the full primitive point lists including signs, and the two comparison gcds. Its initial 8 MB PARI stack overflowed while serializing status arrays. A repeat with a 128 MB stack completed under the same frozen search limits. The separate verification took the primary output only at the comparison stage.

```sh
python3 independent/verify.py 10805027 2775475883 730838514073 187594291747441 > local-independent.json
python3 independent/compare.py local-independent.json results.json protocol.txt > local-comparison.json
cmp local-comparison.json independent/comparison.json
```
