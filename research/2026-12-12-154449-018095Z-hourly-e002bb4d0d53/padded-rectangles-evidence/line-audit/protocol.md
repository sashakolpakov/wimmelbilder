# Independent finite audit of the reciprocal Fourier line bound

December 12, 2026. Written before running these controls.

For every prime `m` in `2,3,5,7,11,13,17,19,23,29,31,43,61,97,127`, enumerate every one-dimensional linear subspace of `F_m^2`. Use canonical centered representatives, weights `1/(max(1,abs(r1))*max(1,abs(r2)))`, and omit `(0,0)`. Compute the minimum product height `lambda` and exact rational reciprocal sum. Check the stronger limiting inequality `lambda*sum <= 4*(1+2*bitlength(m))^2`, which implies the proposed bound for every positive `H<lambda`.

For every qualifying integer threshold among `1,floor(lambda/2),lambda-1`, independently form the signed dyadic boxes. Check the empty-box rule at `4*box_product<=H`, the point-count bound `max(1,2*box_product/H)`, and the weighted contribution bound `4/H` on every occupied box.

Enumerate every invertible 2-by-2 matrix over each of `F_2,F_3,F_5,F_7,F_11`. For every target line, explicitly invert the matrix on its generator and compare the entire resulting point set to the corresponding cached line. In each larger listed field, use the written determinant-one families `[[1,t],[0,1]]`, `[[0,-1],[1,t]]`, and `[[1,t],[u,1+u*t]]`, with `t,u` in `0,1,2,3`. Deduplicate matrices. Verify the same preimage statement for every target line. This tests coordinate and transpose-independent algebra, not a random frame heuristic.

For fields through 11, enumerate every physical line, every translation, and every pair of prefix lengths from 0 through `m`. Directly count its rectangle mass and compare the discrepancy from the uniform square to the reciprocal sum on the orthogonal frequency line. Varying the translation covers all cyclic starting positions, including wrapping intervals. All arithmetic is integral or rational; no floating-point Fourier estimate is used.

The claim tested is for homogeneous Fourier lines with the zero frequency omitted. No oracle, factor sampler, large-input runtime, or joint sampling theorem is inferred from these finite checks. Record a deterministic JSON summary with the exact largest ratios and case counts.
