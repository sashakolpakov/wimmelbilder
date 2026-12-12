# Independent reciprocal-line and Fourier-rectangle review

Reviewer: arithmetic_support_structure. December 12, 2026.

**PASS** for the following precise statement. Let `m>=2`, let `L` be a homogeneous additive subgroup of `(Z/mZ)^2`, and use canonical centered representatives. Put `h(x)=max(1,abs(x))`. If every nonzero `r` in `L` has `h(r1)h(r2)>H`, for `H>0`, then

\[
 \sum_{0\ne r\in L}\frac1{h(r_1)h(r_2)}
 \le \frac{4(1+2\operatorname{bitlength}(m))^2}{H}.
\]

In particular this applies to the inverse image of a homogeneous line under an invertible two-by-two matrix over a prime field. Primality and dimension one are not needed for this particular inequality. The zero frequency must be omitted. The proof below does not silently replace a homogeneous line by an affine translate.

Partition each centered coordinate into `{0}` and signed dyadic bins. Every bin has at most `A` consecutive integer sites and all its points have height at least `A`, for a positive dyadic integer `A`; take `A=1` for `{0}`. There are at most `1+2 bitlength(m)` bins per coordinate. In a two-coordinate box write `B=A1*A2`. Every point in it has height product strictly below `4B`, so the box is empty when `4B<=H`.

Assume `H>=1`. If `B<=H`, two distinct subgroup points in the box would have a nonzero difference of height product at most `B`, including when one coordinate difference is zero. Thus the box contains at most one point. If `B>H` and `A1<=H`, partition its second coordinate into blocks of length `floor(H/A1)+1`. Each subbox contains at most one subgroup point, and the number of blocks is at most `B/H+1<2B/H`. If `A1>H`, partition its first coordinate into blocks of length `floor(H)+1` and its second into singletons. This gives fewer than `2B/H` subboxes, again each containing at most one point. Centering a difference can only reduce its absolute coordinates, so modular wrapping causes no exception.

Consequently a nonempty box contains at most `max(1,2B/H)<=4B/H` points. Each point has reciprocal weight at most `1/B`, proving the bound `4/H` per box. Summing the boxes proves the displayed inequality. For `0<H<1`, the unrestricted reciprocal mass of each bin is at most one; the full square has mass at most `(1+2 bitlength(m))^2`, which is an even stronger bound.

For the normalized indicator of a cyclic interval, its finite Fourier coefficient at a nonzero centered frequency `r` has absolute value at most `1/(2|r|)`; at zero it is at most one. For a rectangle the coefficients multiply. Orthogonality for a uniform physical line, with any translation, leaves its homogeneous annihilator line, with a unit-modulus phase. Subtracting the uniform-square rectangle mass removes precisely the zero coefficient. The remaining discrepancy is therefore at most the reciprocal sum proved above. Care is needed to use the transpose/annihilator appropriate to the physical linear map; invertibility alone does not identify that line with an arbitrary row of the map.

The preregistered exact census passed 503 projective lines in 15 prime fields through 127, 1,188 line thresholds, 48,656 dyadic box/threshold comparisons, 15,950 invertible frames and 187,018 frame-line preimages. It also directly counted 240,260 cyclic rectangles in fields through 11, including empty and full intervals and all translations. The largest ratio of `minimum_height * reciprocal_sum` to the proposed numerator was `49/1944`, at `m=13`. These are rational arithmetic checks, not numerical estimates of complex exponentials. Larger-field rectangle results are marked null because that part of the census was not run there.

The earlier archived common-quantile residue source remains frozen at SHA-256 `85a200c7b635c2f46b7f8a00e9dcc1ced4dd36c74f1a9bbdc43d72b15434fc69`. Its three independent archived replays at commit `ef7d6318720ca8a8f4f94c015180099ab97dd62e` matched `4c107233...`, `139be71e...`, and `4f7fb817...`. This review does not assert a sampler theorem beyond the stated Fourier estimate, and no new manuscript was published or queued.

Public artifacts from the stopped decoder work are limited to `/tmp/20261212-common-quantile-decoder/{protocol.md,decoder.py,check.py,results.json}`. Their registered run finished before the stop request. Its results have not been analyzed for this review, and no decoder manuscript was saved or queued. They are separate from the present proof and census.
