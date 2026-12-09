# Locating a feature with a short mask sequence

## A check on the stored 7,572 matrix

Take one bright pixel of fixed intensity on a dark strip. Treat each stored row of the [unmodified 7,572 matrix](../../butson_towers/artifacts/hadamard-7572/README.md) as a binary exposure. Each candidate pixel gives a bit string on the selected rows. A minimum distance of \(d\) between these strings allows unique noiseless localization after any \(d-1\) known erasures. The count assumes exact on/off readings and registered positions.

| Mask sequence | Number of distinct strings among 7,572 locations | Minimum Hamming distance |
|---|---:|---:|
| First 64 stored rows | 5,048 | 0 |
| First 25 rows in the hash order below | 7,571 | 0 |
| First 64 rows in the same hash order | 7,572 | 11 |

The stored block form is \((-P,Q,Q)\) in its first 2,524 rows. Consequently the locations \(2524+j\) and \(5048+j\) agree on that entire block, for every zero-based \(0\le j<2524\). The hash order sorts the row numbers \(r=0,\ldots,7571\) by the raw SHA-256 digest of the ASCII string formed by concatenating `strip-mask-v1/` and the ordinary decimal representation of \(r\). I checked the archived packed-bit hash, counted the distinct column strings and compared every column pair for the positive minimum. Columns 6,202 and 6,595 attain distance 11. Complementing all the exposure bits preserves these counts.

This test changes the physical order of masks. Fabrication or projection must support that order. It assumes no photon or pointing noise. A [separate ground-strip calculation](cyclic-strip-short-window-distance.md) uses balanced binary exposures, a translated 64-pixel strip, pointing offsets and a Poisson model.

## What a bank of arithmetic masks can measure

Let \(N=pq\) for distinct odd primes and write \(\chi_p\) for the Legendre symbol at \(p\), extended by zero. The [subgroup sampling identity](a-labelled-sample-for-one-mixed-root.md) supplies bounded estimates of normalized correlations with a publicly evaluable mask, or returns a proper factor.

Choose a public assignment of residues \(b(x)\) to \(k\) bins. The mask row \(A_{i,*}\in\{\pm1\}^k\) has correlation
\[
 y_i=\frac1N\sum_{x=0}^{N-1}\chi_p(x)A_{i,b(x)}
     =\sum_j A_{ij}\Delta_j,\qquad
 \Delta_j=\frac1N\sum_{x:b(x)=j}\chi_p(x).
\]
All rows use the same sampled bin indices. The best possible sign weighting has correlation \(\sum_j|\Delta_j|\), by taking the sign separately in each bin. Thus a concrete design question is which publicly computable partition puts a detectable local quadratic-character bias into those bins. The complete matrix controls how faithfully its measurements preserve that bias. A factor algorithm also needs an efficient way to decode a divisor from the successful measurements.

Two direct translations of a physical mask give a small upper bound. For \(k\) contiguous strips in the ordinary integer ordering, the sum over any strip has magnitude at most \(p\), since each complete period of \(\chi_p\) sums to zero. For repetition of a length-\(k\) pattern, each bin is an arithmetic progression with step \(k\). When \(\gcd(k,N)=1\), consecutive groups of \(p\) terms likewise sum to zero. Both constructions therefore have
\[
  |y_i|\le\sum_j|\Delta_j|\le\frac{kp}{N}=\frac{k}{q}.
\]
An invertible affine permutation of the residue line before binning gives the same bound, since a nonzero affine change modulo \(p\) preserves cancellation over a complete period. For balanced factors and \(k=L_N[1/4,O(1)]\) this gives \(N^{-1/2+o(1)}\). It bounds the signal of these specific masks under this correlation measurement. It leaves other partitions, joint statistics and decoding algorithms open.
