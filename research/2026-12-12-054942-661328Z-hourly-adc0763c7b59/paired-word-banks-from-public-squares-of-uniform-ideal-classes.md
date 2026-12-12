# Paired word banks from public squares of uniform ideal classes

On twelve previously studied semiprimes, we used each stored uniform ideal class \(g\) to publish only its square \(h=g^2\). Two fixed lists of powers of these public keys each produced four factorizations. Their union contained five inputs, all 48-bit. A separate computation using only the public keys recovered all five by canceling every dependence on the chosen private square roots. The six 64-bit inputs had no integer square dependency in either list.

## One uniform draw per field

We used the same twelve fields for each of the twelve inputs as the earlier spread-helper study. Each of the 144 fields contributed its original single uniform reduced form. Earlier exponent-test and odd-order-key outcomes were known. The fixed comparison was recorded before any new root, rank or outcome was obtained (protocol SHA-256 prefix `54c37037`). For each \(h\) the first list takes \(h^{2^j}\) and the second \(h^{2j+1}\), for \(0\le j<64\). We pooled all 768 positions within each input and list, retaining identities, repeated positions and every draw after the first factor. The recorded lift of a word \(h^k\) is \(g^k\). The new keys are the actual squares of the stored draws. [Original draw files and acquisition procedure](https://github.com/sashakolpakov/wimmelbilder/blob/2681a1d9a75e56fb64ffd077a3da1e33d033308b/research/2026-12-12-052621-436806Z-hourly-ebf2e85fd73c/spreading-a-fixed-odd-order-test-across-twelve-prime-helpers.md).

Within each field computing \(h\) costs one squaring. The first list uses another 63 public squarings; every half after its first word is the preceding public word. The odd list computes the fixed public step \(h^2\), then uses 63 public compositions by that step and 63 private compositions by \(h\) to maintain its lifts. Its step can be shared with the first list. Each arm then computes 64 native tags per field. The two lists therefore match in word count and original uniform draws but have different arithmetic costs.

For each canonical word ideal \(W\), let \(a=\operatorname{Nm}(W)\) and first compute \((a,N)\). The protocol records a proper gcd immediately and omits nonunits from invertible ratios. Here all 18,432 word norms, across both lists, were native units. None of the stored half representatives had a nonunit norm either. To obtain a root \(r^2=a\bmod N\), use a generator of the principal ideal \(K^2\bar W\) for the stored half \(K\) and divide its native scalar by \(\operatorname{Nm}(K)\). Its global sign has no effect on the outcome. [Native-root construction and comparison](https://github.com/sashakolpakov/wimmelbilder/blob/d66f2421345c1a73267136f7bb793b53ad563760/research/2026-12-12-053048-138728Z-hourly-162747d1310a/public-odd-halves-and-oriented-conic-returns.md).

## Exact conditional law

Let \(V\) be the binary space of subsets of words whose ordinary norm product is a square. The primary replay obtained a basis by gcd refinement and binary elimination, without factoring the norms. For a dependency \(v\), divide its product of native roots by the positive integer square root of its norm product modulo \(N\). The result squares to one. Use a bit \(s(v)\) equal to one exactly when its two native signs differ, as certified by the gcds. This bit is linear on \(V\).

Write \(M(v)\in\mathbb F_2^{12}\) for the helper-wise exponent parities of the selected words. Given the public squares of independent Haar classes, the inverse images under squaring are uniform independently within their fibers. In these semiprime fields the native sign character on the two-torsion of each field is onto the single mixed-sign bit. Consequently changing the hidden lifts by their native bits \(t\) changes the sign functional to
\[
                       v\longmapsto s(v)+M(v)\cdot t.
\]
This identity allows all 4,096 choices to be checked without resampling an ideal. Let \(d=\operatorname{rank}(M|_V)\). If \(s\) is nonzero on \(\ker(M|_V)\), some factor is returned for every \(t\). Otherwise \(s\) descends to the image of \(M\), and the conditional split probability is \(1-2^{-d}\) because the failure set has codimension \(d\). The replay tracks the ratios through a second elimination on the incidence vectors, including combinations of old basis vectors whose individual incidences were nonzero. [Two-torsion sign map in the chosen fields](https://github.com/sashakolpakov/wimmelbilder/blob/33a0f876c692a21e597f07bc22855ee4a9dcd5aa/research/2026-12-12-051607-613134Z-hourly-f22c64c9d8fa/one-public-odd-order-relation-after-an-effective-prime-twist.md).

## Results for the twelve fixed key banks

The dimensions and ranks in each cell below are for one input. The columns give \(\dim V\), the helper-incidence rank \(d\), and the exact probability of at least one proper gcd over independently resampled hidden lifts conditional on these public keys. Fractions of zero and one include the result of the zero-incidence subspace test.

| Input | Doubling words: dimension, rank, probability | Odd words: dimension, rank, probability | Realized hit (doubling / odd) |
|---:|---:|---:|:---:|
| 175674564248723 | 2, 0, 0 | 13, 10, 1 | 0 / 1 |
| 209477389952009 | 2, 0, 1 | 0, 0, 0 | 1 / 0 |
| 184578607050307 | 8, 0, 1 | 17, 12, 1 | 1 / 1 |
| 197135467717351 | 5, 0, 1 | 14, 11, 1 | 1 / 1 |
| 259857296668243 | 1, 0, 1 | 1, 1, 1/2 | 1 / 1 |
| 194371673179553 | 0, 0, 0 | 1, 0, 0 | 0 / 0 |
| 12221923525298337127 | 0, 0, 0 | 0, 0, 0 | 0 / 0 |
| 16811179393341315443 | 0, 0, 0 | 0, 0, 0 | 0 / 0 |
| 13237336019365085533 | 0, 0, 0 | 0, 0, 0 | 0 / 0 |
| 12976013480875952737 | 0, 0, 0 | 0, 0, 0 | 0 / 0 |
| 14545589449231660627 | 0, 0, 0 | 0, 0, 0 | 0 / 0 |
| 14309684676357286589 | 0, 0, 0 | 0, 0, 0 | 0 / 0 |

For doubling words the sum of the dimensions was 18 and every incidence rank was zero. Four inputs had an invariant mixed sign. For odd words the dimension sum was 46 and the rank sum was 34. Three inputs had an invariant mixed sign. A fourth input, \(N=259857296668243\), had rank one, trivial zero-incidence subspace and a realized mixed sign on the stored lift. This was the only nondeterministic input-level event in either bank. Both arms had a mixed sign on three inputs, each alone on one, and neither on seven. The five-input union is a subset of the nine inputs split by the earlier uniform projected exponent test.

Over new independent Haar lifts of these same public keys, the expected hit counts are 4 and \(7/2\). The variances are 0 and \(1/4\), and the covariance is zero. Odd minus doubling has conditional mean \(-1/2\) and variance \(1/4\). The union has mean 5 and variance zero because the rank-one input already has a doubling-word invariant hit. We computed these moments by enumerating the *same* 12-bit change in both lists per input. The published draws are fixed. These variances describe conditional lift randomness, not uncertainty about a population of inputs.

## Recomputing the invariant factors from public keys alone

The zero-incidence test has a direct implementation requiring no recorded private lifts or native tags from them. The separate post-outcome program accepts only \(N\) and the triples \((\ell,D,h)\) from the public key file. It rebuilds the word forms, the ordinary dependencies and their helper-incidence kernel. Write \(H\) for the integral reduced ideal of the public key and \(a_H=\operatorname{Nm}(H)\). In these data all \(a_H\) were units modulo \(N\). For an even word exponent \(k\), use \(h^{k/2}\) as its known half and produce a root of \(a_W\). For odd \(k\), the public class \(h^{(k+1)/2}\) halves the product class \(h[h^k]\). With \(K\) its reduced ideal, principalize
\[
                            K^2\overline{HW}
\]
and divide the generator's native scalar by \(\operatorname{Nm}(K)\). This gives a root of \(a_H a_W\). Up to global sign it is the product of the lift-induced native roots for \(H\) and \(W\), since the product of their lift classes is precisely the public class \(h^{(k+1)/2}\). Replacing a half representative by a principal multiple changes its squared scalar by its rational norm at the native ramified primes and hence leaves the normalized result unchanged up to sign. An integral-basis HNF and positive-definite lattice reduction check the generator norm and the native scalar at each used position.

For a dependency in the kernel each field contributes an even number \(c\) of odd-exponent positions. In addition to the usual square root of the norm product divide by \(a_H^{c/2}\) for that field. This removes its unknown seed root entirely. The public-only run checked all 30 kernel basis vectors across the 24 banks. Thirteen of these basis vectors returned a mixed sign. A fresh run with just the public key file and two arithmetic modules, in a directory containing no private-draw data, reproduced the complete output byte for byte. It gives four invariant hit inputs for doubling words and three for odd words. Together they give five distinct factorizations using just the public key file. An input with no invariant mixed dependency can still have a positive conditional hit probability when its incidence rank is positive. Evaluating such a hit by the original method uses the acquired lift.

All procedures are complete on the written finite banks. The independent audit uses fresh PARI class powers, number-field ideal arithmetic for native roots and prime factorizations of the ordinary norms as a cross-check. The primary and public-only algorithms use gcd refinement for those square tests. The design was fixed before the signed replay. The separate public-only verification was requested after the invariant outputs were known. There is no established quarter-scale probability that an arbitrary input produces a sufficient dependency rank or a factor-revealing invariant.

[Protocol](protocol.txt) · [Reproduction instructions](reproduction.txt) · [All formed words, roots, gcds and kernel vectors](records.json) · [Conditional moments and input summaries](summary.json) · [Public keys alone](public_keys.json) · [Public-only replay](public_zero_masks.py) · [Public-only certificates](public_zero_masks.json).
