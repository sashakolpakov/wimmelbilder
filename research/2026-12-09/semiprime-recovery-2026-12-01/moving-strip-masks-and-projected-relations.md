# What a moving-strip mask can measure

## A sign mask at the requested strip width

Let a donor \(H\) be a real Hadamard matrix of order \(h=n+d\). Keep any \(n\) columns. With all \(h\) readings the resulting rectangular matrix has column Gram \(hI_n\). For an \(n\)-reading square also remove any \(d\) rows. Every off-diagonal row or column inner product of that square has magnitude at most \(d\), by cancellation in the full donor. A power-of-two donor always exists. The [short-interval corollary](../../butson_towers/manuscripts/hadamard_orders_in_short_intervals.tex) supplies a much smaller asymptotic gap for every sufficiently large integer width, and the [symmetric construction](../../butson_towers/theory/proofs/symmetric_hadamard_orders.md) states the crop calculation. This is an existence bound on the gap. At a chosen engineering width, use a specific donor with known data.

There is a stronger all-large-orders spectral guarantee. A sign square of order \(n\) can have condition number at most \(1+n^{-1/4+\delta}\) for each fixed \(\delta>0\) and all sufficiently large \(n\). The construction repairs a crop in real orthogonal coordinates and randomly rounds to signs. The repository's regular-margin construction has the additional restriction \(4\mid n\). Its border normalization fixes the number of open cells in each binary core row and column. [Mark, Corollary 7.2](https://aixiv.online/pdf/2611.00465#page=10) · [Alexeev, Jasper and Mixon, §2](https://arxiv.org/html/2511.14653v2#S2) · [Fixed-margin construction](../../butson_towers/theory/proofs/biased_matching_walk.md)

A finite example distinguishes the two guarantees. Normalize the order-7,572 sign matrix and remove its first row and column. The \(7{,}571\)-square signed core \(S\) satisfies \(S^\top S=7572I-J\), with \(J=\mathbf1\mathbf1^\top\). Every zero-sum real contrast has exact squared gain 7,572, while the constant direction has squared gain one. One all-open row restores exact full column Gram \(7572I\). For literal on/off masks \(A=(J-S)/2\), direct real multiplication instead gives \(A^\top A=1893(I+J)\). Each mask opens exactly 3,786 pixels, and all zero-sum contrasts again have identical gain in this physical alphabet.

Suppose another \(e\) rows are lost, and let \(M\) contain the retained rows. For any real contrast \(v\) on at most \(k\) pixels, extend \(v\) by zeros on the donor's other columns. Orthogonality gives full squared separation \(h\|v\|_2^2\). Each missing signed reading removes at most \(\|v\|_1^2\le k\|v\|_2^2\). Hence
\[
 \max(0,h-k(d+e))\|v\|_2^2\ \le\ \|Mv\|_2^2\ \le\ h\|v\|_2^2.
\]
Two proposed positions of a step edge separated by \(k\) pixels differ on just those \(k\) pixels. For a width of 7,560, a donor of order 7,572 and eight further lost readings, every contrast on at most four pixels retains at least \(7492/7572\), or 98.94%, of the donor's squared separation. The model assumes a common registered strip and signed readings. Complementary on/off exposures must be charged, including exposure time and shot noise. The percentage is a deterministic signal-norm comparison.

With photon counts, a directly usable score for two edge hypotheses \(a,b\) is \(S=\sum_{t\in I}(\sqrt{\mu_t(a)}-\sqrt{\mu_t(b)})^2\), where \(\mu_t\) includes the actual mask, exposure, background and motion at reading \(t\). The affinity of the two independent Poisson records is \(\exp(-S/2)\), by summing the geometric mean of the two Poisson masses at each reading. Compare at equal dwell time and incident photons. Known registration errors can enter each \(\mu_t\); with unknown jitter one must specify whether it is shared, independently fitted or averaged under a motion law. [Pushframe prototype](https://doi.org/10.1364/AO.399227) · [Satellite motion study](https://www.mdpi.com/2072-4292/14/2/333)

## A check on the actual order-7,572 cyclic construction

The following separate calculation concerns ideal **binary parity** observations. Normalize the donor's first row and column to plus signs and delete them. In the core of size 7,571 let \(A_{ij}=1\) for a minus sign. Every row has weight 3,786, every distinct pair meets in 1,893 places, and the same holds for columns. Thus \(A^\top A=AA^\top=I+J\) over \(\mathbf F_2\), and both null spaces are spanned by the all-ones vector.

For the pair feature \(w^\top x=x_i+x_j\bmod2\), \(w=e_i+e_j\), the two linear decoders from \(y=Ax\) are \(Aw\) and \(Aw+\mathbf1\). The weight of \(Aw\) is 3,786. After erasing a set \(E\) of readings, the feature remains identifiable for all \(x\) exactly when \(Aw\) is constant on \(E\). For two uniformly erased distinct readings this has probability \(3785/7571\). For two consecutive erased readings with uniform cyclic start it is one minus the fraction of transitions in \(Aw\). More generally for a burst of length \(e\ge1\), if \(l_j\) are its cyclic run lengths, survival is \(\sum_j\max(l_j-e+1,0)/7571\).

For one explicit order, take the T631 Williamson construction with width 3, the lexicographic index \(3(631g+u)+s\), and core columns 1 and 4 in one-based indexing. Reconstructing the two columns and the normalizing column from the orbit data gives 3,176 cyclic transitions. The resulting two-reading burst survival is \(4395/7571\), about 58.05%, compared with about 49.99% for two uniformly erased distinct readings. The three columns have exact Gram \(7572I_3\). This observation is specific to those columns and that order. Optical binary intensities use ordinary addition, so the parity result alone gives no optical accuracy or photon-noise estimate. [Kolpakov, Proposition 2 and Appendices A.1 and C.1](https://hexagonmath.org/pdf/2611.01070v3)

## Short optical scans with the actual binary masks

Consider the normalized binary core of the [stored 7,572-square matrix](../../butson_towers/artifacts/hadamard-7572/README.md). Its 7,571 rows are alternative on/off exposures. Each opens 3,786 strip pixels. Compare three ways to arrange these same rows. For each order and window length, count the open exposures at each pixel for **every** cyclic start, including windows that cross the end of the row list. The entries below are the minimum and maximum over all 7,571 pixels and all 7,571 starts.

| Arrangement of the rows | Open counts in 64 exposures | Open counts in 256 exposures |
|---|---:|---:|
| Stored order | 0–56 | 0–211 |
| Fixed stride 4,679 modulo 7,571 | 12–52 | 84–168 |
| One fixed permutation, NumPy PCG64 seed 7,572 | 11–52 | 87–170 |

The stride is the nearest integer to \(7571(\sqrt5-1)/2\). It is coprime to 7,571. It requires only a stride and a counter. A pushframe layout can place the masks in this order along the direction of travel. The result refers to that proposed placement.

The calculation uses the archived packed sign bits, SHA256 of the archive file \(\texttt{cb0541a9019643d1e76698405c260731458627c01c8516bcb6d4d13c626d6364}\). With zero-based indices and \(B\) the negative sign indicator, core bit \(A_{ic}\) is \(B_{i+1,c+1}\mathbin\oplus B_{0,c+1}\mathbin\oplus B_{i+1,0}\mathbin\oplus B_{00}\). Row and column sums are 3,786. At stride \(s\) the count is \(\sum_{j=0}^{m-1} A_{s(t+j)\bmod7571,c}\). Cumulative sums on a periodic extension give all counts in integers. Direct summation confirmed the extremizers. For the stored order, window start 5,047 and column 2,523 attain zero at both lengths. The minima at stride 4,679 occur at start and column \((7102,2217)\) for 64 and \((4345,2744)\) for 256. The stored order and stride data were computed using two different array layouts.

For two registered edge hypotheses differing in the brightness of exactly one pixel, an exposure distinguishes their noiseless predicted readings precisely when it opens that pixel. In a 64-reading stride window, even eleven arbitrary erasures leave at least one distinguishing reading. The counts hold at equal exposure duration and equal open area. Expected detected photons also depend on scene brightness. Actual localization error under shot noise or unknown pointing jitter requires the corresponding observation model.

There is a stronger check that allows a one-pixel displacement at each exposure. Use interior pixel centers \(c=1,\ldots,7569\) in the stored core column order. For each row \(i\), form \(J_{ic}=A_{i,c-1}A_{ic}A_{i,c+1}\). For a common integer pointing shift in \(\{-1,0,1\}\) applied to the two edge hypotheses, \(J_{ic}=1\) guarantees that their differing pixel is transmitted for every shift. If the shifts can vary freely between exposures, the sum of \(J_{ic}\) over a window is the exact worst-case count of transmitting exposures for that window and center. Scanning all centers and cyclic starts by the same integer sum gives:

| Arrangement | Worst-case count over 64 exposures | Worst-case count over 256 exposures |
|---|---:|---:|
| Stored order | 0 | 0 |
| Fixed stride 4,679 | 0 | 9 |
| Fixed seeded permutation above | 0 | 9 |

For the stride, \((7213,6)\) and \((1345,520)\) attain the two minima respectively. The code used direct three-column summation to confirm the extremizers. Every full cycle has between 899 and 993 triple-open rows per interior center. Thus as many as eight arbitrary erasures in a 256-reading stride window still leave a guaranteed distinction in the noiseless shared-shift model. Unknown absolute geolocation presents a different ambiguity: a shift in the proposed boundary can be offset by the opposite change in the assumed pointing.

## An exact two-pixel contrast from on/off exposures at any strip width

Let the strip have width \(n\ge2\) and choose two pixel positions \(i,j\). Take the least \(h\ge n\) congruent to four modulo eight and write \(h=4m\). The [matched-pair construction](../../butson_towers/theory/proofs/exact_packet_subspace.md) supplies a sign square at every multiple of four. Choose a matching containing the two positions, then flip column \(j\). For the resulting matrix \(H\) and \(w=e_i-e_j\), we have \(H^\top Hw=hw\). The two columns are orthogonal, so \(s=Hw/2\) has exactly \(2m\) nonzero entries, all signs.

Use row sign flips to make \(m\) of the nonzero entries positive and \(m\) negative. Denote the new square and vector by \(H'\) and \(s'\), and put \(A=(\mathbf1\mathbf1^\top+H')/2\). This is a literal on/off mask bank. Its integer identity is

\[
 A^\top s'=\tfrac12 H'^\top s'=m(e_i-e_j).
\]

The first equality uses \(\sum s'_r=0\), so a separate all-open brightness exposure is unnecessary. Restrict the masks to the physical \(n\) columns. Place the \(2m\) selected rows first. Subtract the counts for the negative group from those for the positive group and divide by \(m\). In the noiseless linear model with a common registered scene and equal exposure gain this gives exactly \(x_i-x_j\) for arbitrary brightness at all other pixels. A common additive offset also cancels. Shot noise from the illuminated scene remains. Each chosen pair can have its own ordering. The all-width padding uses at most seven unused columns. For the optical identity alone, one can pad just to the next multiple of four.

Since \(m\) is odd, reducing the same identity modulo two gives a second consequence. The XOR of the selected on/off masks is exactly \(e_i+e_j\). If an arithmetic source actually supplies the parity observation for each such mask, XOR of its outputs recovers this one pair parity. The integer identity specifies the masks and decoder. The cost and probability of acquiring arithmetic observations must be established separately.

For a finite check, use the packed 7,572-square donor described above directly. Take its first two columns and their difference. Keep the 3,786 rows where they differ, in stored order. Flip each selected row as needed to give the first 1,893 decoder signs plus and the remaining 1,893 minus. Direct integer summation of the on/off masks produced the coefficient vector \((1893,-1893,0,\ldots,0)\), checking every one of the other 7,570 pixels. This calculation checks one registered feature. It does not estimate localization accuracy under unknown motion.

## Which part transfers to the factoring question

For the [direct public source with independent root choices](fourth-power-class-mixing-2026-12-04/direct-public-full-kernel-reader.md), fix a public prefix of retained columns \(I\). Write \(B_I\) for the complete signed rational-squareclass map and \(T_I\) for the map recording which original calls occur. The exact feature score is
\[
 d_I=\operatorname{rank}\binom{B_I}{T_I}-\operatorname{rank} B_I
     =\dim T_I(\ker B_I).
\]
Under the source's root-blind selection hypotheses, the probability of a factor conditional on this public record is at least \(1-2^{-d_I}\). Thus the first prefix with \(d_I>0\) already suffices for a fair-bit test. The two ranks can be updated on arrivals; the cost of producing the rows still belongs in the time budget. An invertible binary change of coordinates \(S\) sends \((B,T)\) to \((BS,TS)\) and leaves the full space \(T(\ker B)\) unchanged. A gain would require a cheaper actual measurement or an earlier informative prefix.

For a concrete check on cyclic shifts, let \(f(x)=(x/N)\) be the public Jacobi symbol for \(N=pq\) with distinct odd primes. For every unit shift \(s\), \(\sum_{x\bmod N}f(x)f(x+s)=1\). At either input prime the corresponding sum is \(-1\), since \(x\mapsto x/(x+s)\) runs over every field element except one on its domain. The Chinese remainder theorem multiplies the two sums. A nonzero nonunit shift yields a factor by a direct gcd. Moreover a translated, unit-scaled three-point pattern has cubic correlation equal to the original correlation times the publicly computable sign \(f(s)\), with \(s\) now the scale. Translation is absorbed into the summation index. The full sum itself generally charges for many symbol evaluations. These identities explain why repeating shifts of a fixed mask does not supply a new \(L_N[1/4]\) source.
