# A prescribed pixel pair needs half the signed exposures

The [earlier moving-strip calculation](moving-strip-masks-and-projected-relations.md) already gives the half-scan pair contrast, an on/off implementation and an order-7,572 check for a chosen pair. Here the uniqueness of the decoder determines the exact loss condition, the common-prefix limit and the last required reading for every adjacent contrast. A separate fixed-brightness test compares physical sequences under the same motion.

For \(n=4m\), use the [invertible sign matrix with prescribed pixel pairs](/Users/sasha/butson_towers/theory/proofs/exact_packet_subspace.md). Choose two columns \(c_u,c_v\) as a prescribed pair and put \(s=e_u+e_v\). The construction has \(H^\mathsf THs=ns\) and \(c_u^\mathsf Tc_v=0\). Let \(x\) be any fixed scene and \(y=Hx\) its signed exposures. Then
\[
            x_u+x_v=\frac{1}{n}(c_u+c_v)^\mathsf T y
                    =\frac{2}{n}\sum_{i:\,H_{iu}=H_{iv}} H_{iu}\,y_i .
\]
Exactly \(n/2\) rows enter. For one chosen pair, placing those rows first recovers the pair sum after half a scan, in the static noiseless model. At an off-grid width one can append up to three known dark pixels to reach a multiple of four. The number of exposures is relative to the padded dimension. Reordering the mask presumes freedom to set the physical sequence for this feature.

Since \(H\) is invertible, \(Hs/n\) is the unique vector of weights representing this functional. For an unrestricted scene, deletion of readings leaves the pair sum uniquely determined exactly when every index with \(H_{iu}=H_{iv}\) survives. If a missing row \(j\) has nonzero weight, the scenes \(x\) and \(x+tH^{-1}e_j\) have identical retained readings and distinct pair sums for \(t\ne0\). A positive background and small enough \(t\) give nonnegative examples. For \(r\) uniformly missing distinct rows, the exact recovery probability is \(\binom{n/2}{r}/\binom{n}{r}\), interpreted as zero for \(r>n/2\). After arranging the needed rows first, early stopping and uniformly scattered erasures therefore have quite different effects.

For calibrated, independent, zero-mean errors in the signed measurements, with common variance \(\sigma^2\), the pair-sum estimator has variance \(2\sigma^2/n\). For a moving strip write \(y_i=h_i^\mathsf T(x+\Delta_i)+\epsilon_i\); its displacement error equals \((2/n)\sum_{i:\,H_{iu}=H_{iv}} H_{iu}h_i^\mathsf T\Delta_i\). Even a full exact Gram identity alone gives no cancellation of this term. In a complementary-channel implementation one signed exposure denotes one simultaneous difference, or two physical exposures if the hardware collects them sequentially. An exact Hadamard square has the same pair identity for every pair. The all-order result provides it for chosen pairs at widths where no exact square has been supplied. The result concerns fixed pair brightness; identifying a coastline requires a scene model and a separate localization metric.

## A local edge contrast and a common deadline

Negate the second column of each prescribed pair when making the physical masks. Multiplication of the scene by this diagonal sign matrix converts each protected pair sum into its brightness difference. For one adjacent pair this measures the signed contrast across a specified prospective boundary. Its required half-scan can be put first. The same order need not put the required readings first for every pair.

In fact, there is a sharp condition for all \(n/2\) protected pair sums to be recoverable from the same \(n/2\) rows on every scene, when choosing an invertible sign matrix subject to the stated pair Gram identity and zero within-pair column dot. Their supports of size \(n/2\) must coincide by uniqueness. On those rows each pair of columns agrees; on the others it disagrees. The \(n/2\) common-support sign vectors, one representative per pair, must be pairwise orthogonal: the two transformed pair indicators have inner product zero by the Gram identity and are twice these sign vectors on their common support. This gives a real Hadamard matrix of order \(n/2\). Conversely if \(A\) is Hadamard of that order, the block matrix with top blocks \(A,A\) and bottom blocks \(A,-A\) supplies the desired common prefix. Column signs transfer the criterion to contrasts. In particular for \(n=4\bmod8\), \(n>4\), a different schedule for different pairs is unavoidable if each is to be read in precisely half the exposures, since \(n/2=2\bmod4\) exceeds two.

For order \(7{,}572\), this yields a stronger numerical statement. At most **two disjoint protected pairs** can have all their weights in the same \(3{,}786\) rows. Three such pairs would give three pairwise orthogonal sign vectors of length \(3{,}786\). Switch coordinate signs to make the first all positive. Each of the other two must then have \(1{,}893\) negative entries. Their Hamming distance is even, while orthogonality requires it to be \(1{,}893\). This obstruction concerns exact recovery for every unrestricted scene under the stated pair construction and exposure count.

I also counted the supports for all 7,571 nonwrapping adjacent contrasts in the [published H7572 physical row and column order](/Users/sasha/nanoeye/masks.py:95). For this exact matrix no column switches are needed: \(H(e_j-e_{j+1})/7572\) is the unique decoder. Each contrast needs the 3,786 rows where the adjacent columns disagree. The earliest last required row across all contrasts is **7,559** (one-based, first attained by pixels 201 and 202). The median is **7,572**, and 3,790 contrasts need row 7,572. To reproduce, for every adjacent column pair count unequal entries and record one plus the largest zero-based row index of a disagreement. This is an exact check of a static-scene measurement schedule. Localization with a prior on the scene can need fewer readings; detector motion and photon noise are separate experiments.

## A moving feature of fixed brightness

Take a bright strip 64 pixels wide on a dark cyclic line of 7,572 pixels. Its starting pixel \(j\) is unknown; the width, intensity, and drift \(v\) are known. Every possible position gives the same total brightness. For \(t=0,\ldots,23\) form the ideal signed reading
\[
          y_t(j)=\sum_{d=0}^{63} H_{r(t),(j+vt+d)\bmod 7572}.
\]
The published schedule uses \(r(t)=t\); the interleaved schedule uses \(r(t)=631(t\bmod12)+\lfloor t/12\rfloor\), visiting all twelve blocks before advancing to their next rows. Both can be extended to permutations of the same full set of mask rows. I enumerated the 7,572 positions and counted the multiplicities of the exact integer vectors. A position is uniquely identified precisely when its vector occurs once. For one known erasure, drop the selected coordinate in all vectors, recount, and take the minimum over the 24 possible coordinates.

| Schedule | Drift, pixels per reading | Distinct vectors | Unique positions | Largest group with identical readings | Worst unique count after one known erasure |
|---|---:|---:|---:|---:|---:|
| Published | 0 | 5,111 | 2,650 | 2 | 2,650 |
| Interleaved | 0 | 7,569 | 7,566 | 2 | 7,562 |
| Published | +1 | 4,063 | 2,147 | 217 | 2,140 |
| Interleaved | +1 | 7,572 | 7,572 | 1 | 7,572 |

For the published schedule the first 24 rows are successive shifts in the first block row. In a circulant column block, while the strip remains inside that block, drift by one moves its pixels exactly with the mask shift. Every exposure then reads the same strip sum at that starting position. Interleaving changes the patterns encountered in the same elapsed time. The computation holds the mask bank, brightness, width, and exposure count fixed. It tests exact identifiability with registered motion. It does not estimate accuracy at a stated photon count or with uncertain pointing or speed.

### Photon noise, pointing jitter and one missed reading

In a separate [reproducible simulation](moving-strip-mask-orders.py), both detector outputs count photons simultaneously and their expected total per exposure is 6,400, independent of position. Conditional on a strip sum \(y\), the proportion directed to the positive channel is \((64+y)/128\). Independently at each reading, the true strip has an additional offset \(-1,0,+1\) pixel with probabilities \(0.1,0.8,0.1\). One uniformly selected reading is lost and its index is known. The decoder knows these distributions, the nominal drift \(+1\), the width and the brightness; it marginalizes over the unknown jitter. The 4,096 trials share starts, jitter, total photon draws and lost indices across schedules. Channel assignments have independent noise streams. Maximum likelihood uses the lowest starting index to break ties. Two controls use one fixed random subset of H7572 in random order and one fixed bank of balanced random sign masks.

| 24-exposure design | Correct starting pixel | Within one pixel |
|---|---:|---:|
| Published H7572 order | 2,199 / 4,096 | 2,245 / 4,096 |
| Interleaved H7572 | 4,047 / 4,096 | 4,096 / 4,096 |
| Shuffled H7572 | 4,058 / 4,096 | 4,096 / 4,096 |
| Balanced random masks | 4,048 / 4,096 | 4,096 / 4,096 |

The large change is between the published prefix and the three more varied prefixes. The finite trial is for one synthetic strip with dark background, ideal complementary optics and a specified motion law. A comparison on Earth imagery requires a different scene and detector model.

An independent finite-sum check is available for registered drift with no jitter. Define \(w_t(j)=(\sqrt{(64+y_t(j))/128},\sqrt{(64-y_t(j))/128})\). With independent Poisson counts of total mean \(\lambda\) per exposure, the affinity of two position hypotheses equals \(\exp[-\lambda\sum_t(1-w_t(j)\cdot w_t(k))]\). Sum this over alternatives \(k\ne j\), clip at one and average over uniform \(j\) to upper-bound the exact-position error probability of maximum likelihood. For the interleaved prefix at \(\lambda=6400\) the numerical bound is below \(0.001101\) with all readings and \(0.001491\) if the first reading is lost. These are numerical evaluations of a bound under the specified model, separate from the jitter trial.

## Arbitrary detector widths

Let \(w\) be a detector width and \(h=4\lceil w/4\rceil\). The [spectrally near-flat construction](/Users/sasha/butson_towers/theory/proofs/conditioned_symmetric_clean_rows.md) supplies a sign square at sufficiently large \(h\) with every singular value \((1+o(1))\sqrt h\), uniformly. Keeping just the \(w\) physical columns preserves both extreme singular-value bounds: this restricts the input to a coordinate subspace. Thus any sufficiently large width has a well-conditioned binary-sign design with at most three extra signed exposures.

If an exactly square sign design is required at every width, there is a separate bulk guarantee. Take the [invertible square of order \(h\) with Gram defect of rank \(O(h^{2/3})\)](/Users/sasha/butson_towers/theory/proofs/exact_bulk_cubic_balance.md). Keep \(w\) columns, then choose \(w\) linearly independent rows, which exist by full column rank. The resulting sign square \(C\) is invertible. Taking a principal Gram block does not increase defect rank, and deleting \(h-w\le3\) rows modifies its Gram by a sum of at most three rank-one terms. Consequently
\[
        \operatorname{rank}(C^\mathsf TC-hI_w)=O(w^{2/3})+3 .
\]
All but \(O(w^{2/3})\) singular values equal \(\sqrt h\), within relative \(O(1/w)\) of \(\sqrt w\). This square construction does not bound the conditioning of its exceptional directions. The rectangular construction above controls every direction.
