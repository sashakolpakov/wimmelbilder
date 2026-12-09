# First harmonics after thresholding a weighted square window

Across the 27 balanced inputs below, the first target harmonic of the thresholded chart had magnitude between 0.0143664 and 0.2329778. Multiplying by \(N^{1/4}\) gave 1.03814 to 2.04730, with median 1.50623. The four largest inputs gave scaled values between 1.06241 and 1.71972. The measurements are consistent with decay on the \(N^{-1/4}\) scale over the observed range. The [fixed-order theorem](dyadic-weighted-threshold-fixed-order.md) now proves a power-saving upper bound; the observed exponent and a matching lower bound remain unproved.

## Fixed study design

Before running the sweep, we set \(k=6,\ldots,12\). In each of the residue classes 1 and 3 modulo 4, take the least prime \(p\ge 2^k\). For each \(p\), take the least prime \(q\) in the opposite class with \(q\ge 5p/4\) or \(q\ge 7p/4\), respectively. This gives 28 prescribed slots, all with \(N=pq\equiv 3\bmod 4\). For \(p=67\) the second choice gives \(137>2p\). The table includes this measurement, marked “out.” The balanced summary uses the other 27 rows.

Each chart uses the public width \(B=\lfloor\sqrt N/2\rfloor\), scale \(S=4\lceil\sqrt N\rceil\), and largest power of two \(d\) with \(d^2B\le N\). Let \(W\) be the sum of four independent uniform draws from \(\{0,\ldots,S-1\}\), set \(V=1+2W\), and let the two arms use the sites \(\pm(V/d)^2\bmod N\) with equal weights. For each start \(x\), an integer comparison gives the sign of \(N\Pr[\text{site}\in[x,x+B)]-B\), with zero at a tie and a cyclic interval. The full control takes \(V/d\) uniform on the whole ring, with the same arm mixture and threshold.

The target period \(C\) is whichever of the two synthetic primes is 1 modulo 4. For the full law, the average of the two square-root counts at a site \(t\) is \(1+\chi_C(t)\), including when \(t\) is a nonunit. The full control can thus use a length-\(B\) rolling sum of the known reference character before thresholding. For either set of threshold signs \(s(x)\), the reported magnitude is \(\big|N^{-1}\sum_{x=0}^{N-1}s(x)e^{-2\pi ix/C}\big|\). This calculation uses the known period to measure one specified harmonic. [Weighted-window construction](weighted-square-windows-and-hidden-factor-harmonics.md)

## All study inputs

| p | q | N | B | d | C | Full magnitude | Chart magnitude | Scaled chart | Balance |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|:---|
| 73 | 103 | 7519 | 43 | 8 | 73 | 0.6184876 | 0.1556055 | 1.44899 | in |
| 73 | 131 | 9563 | 48 | 8 | 73 | 0.6190607 | 0.1296579 | 1.28218 | in |
| 67 | 89 | 5963 | 38 | 8 | 89 | 0.5845625 | 0.2329778 | 2.04730 | in |
| 67 | 137 | 9179 | 47 | 8 | 137 | 0.5598295 | 0.1283831 | 1.25663 | out |
| 137 | 179 | 24523 | 78 | 16 | 137 | 0.5686948 | 0.1608654 | 2.01306 | in |
| 137 | 251 | 34387 | 92 | 16 | 137 | 0.5647647 | 0.0762354 | 1.03814 | in |
| 131 | 173 | 22663 | 75 | 16 | 173 | 0.5048971 | 0.1307241 | 1.60393 | in |
| 131 | 233 | 30523 | 87 | 16 | 233 | 0.5172255 | 0.1071156 | 1.41582 | in |
| 257 | 331 | 85067 | 145 | 16 | 257 | 0.5602361 | 0.0819720 | 1.39993 | in |
| 257 | 463 | 118991 | 172 | 16 | 257 | 0.5485919 | 0.0796393 | 1.47913 | in |
| 263 | 337 | 88631 | 148 | 16 | 337 | 0.6229878 | 0.0884439 | 1.52603 | in |
| 263 | 461 | 121243 | 174 | 16 | 461 | 0.5426087 | 0.0873500 | 1.62996 | in |
| 521 | 659 | 343339 | 292 | 32 | 521 | 0.5682450 | 0.0650860 | 1.57550 | in |
| 521 | 919 | 478799 | 345 | 32 | 521 | 0.5612720 | 0.0516609 | 1.35894 | in |
| 523 | 661 | 345703 | 293 | 32 | 661 | 0.6288568 | 0.0726065 | 1.76056 | in |
| 523 | 929 | 485867 | 348 | 32 | 929 | 0.5601998 | 0.0517444 | 1.36613 | in |
| 1033 | 1303 | 1345999 | 580 | 32 | 1033 | 0.6247517 | 0.0385685 | 1.31369 | in |
| 1033 | 1811 | 1870763 | 683 | 32 | 1033 | 0.5955303 | 0.0317497 | 1.17421 | in |
| 1031 | 1289 | 1328959 | 576 | 32 | 1289 | 0.6111844 | 0.0486077 | 1.65038 | in |
| 1031 | 1861 | 1918691 | 692 | 32 | 1861 | 0.5771277 | 0.0405201 | 1.50807 | in |
| 2053 | 2579 | 5294687 | 1150 | 64 | 2053 | 0.5935695 | 0.0251531 | 1.20657 | in |
| 2053 | 3607 | 7405171 | 1360 | 64 | 2053 | 0.6102985 | 0.0204445 | 1.06650 | in |
| 2063 | 2593 | 5349359 | 1156 | 64 | 2593 | 0.6192464 | 0.0313195 | 1.50623 | in |
| 2063 | 3613 | 7453619 | 1365 | 64 | 3613 | 0.6130011 | 0.0308827 | 1.61364 | in |
| 4129 | 5167 | 21334543 | 2309 | 64 | 4129 | 0.6255450 | 0.0229341 | 1.55867 | in |
| 4129 | 7243 | 29906347 | 2734 | 64 | 4129 | 0.5599168 | 0.0143664 | 1.06241 | in |
| 4099 | 5153 | 21122147 | 2297 | 64 | 5153 | 0.5386154 | 0.0229103 | 1.55316 | in |
| 4099 | 7177 | 29418523 | 2711 | 64 | 7177 | 0.6059590 | 0.0233508 | 1.71972 | in |

## Computation and checks

A square site \(t\) enters the window at start \(t-B+1\) and leaves at \(t+1\), modulo \(N\). The sweep accumulates those events for both arms at each possible \(W\), sorting them by start. It uses arbitrary-precision integer tuple counts and integer threshold comparisons. It folds the signed label jumps modulo \(C\). To recover the first coefficient of the labels from that of their jumps, divide by \(1-e^{-2\pi i/C}\). Only this final Fourier evaluation and the reported magnitudes use floating point.

For four draws the sweep has at most \(4[4(S-1)+1]\) events before combining equal starts. The sweep and full control take \(O(S\log S+C+B)\) arithmetic operations and store \(O(S+C)\) integers per case. The 28-slot grid uses \(N\le29{,}906{,}347\), \(S\le21{,}876\) and at most 350,004 events for one input. The script also checks the four smallest inputs by independent dense convolution at every start. It reproduces the earlier \(1009\cdot1223\) benchmark at its original \(B=550,d=32\), yielding 0.04707439 for the chart and 0.63181224 for the full control. A run including all checks took 3.13 seconds and 65,454,080 bytes maximum resident memory on the study machine.

Run `python3 -B study_weighted_threshold_harmonics.py` in this directory to print the table and repeat the checks. The script uses the Python standard library. [Study script](study_weighted_threshold_harmonics.py) · [Earlier benchmark](verify_weighted_window_reading.py)

