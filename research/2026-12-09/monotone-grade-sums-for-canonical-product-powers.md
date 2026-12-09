# Monotone grade sums for canonical product powers

On an ordered operand cap, the negative-binomial expansion of a product weight assigns a mass to each pair \((j,z)\) of a nonnegative integer grade and a lattice word. Two parts of this expansion can be summed to any relative tolerance with cost polynomial in the **binary length** of the cutoff grade. Each also admits exact joint sampling in expected polynomial bit work. These results quantify the difference between a grade cutoff and an angular halfspace with additive error measured against the mass crossing the cutoff.

## Two positive sums and a signed difference

Use the domain \(\Omega\) of a written rational polygon intersected with \(2\le x\le y<N,\ xy\ge N\), in integer coordinates, \(N\ge4\). Let \(z=(x,y)\), \(v=x\) or \(v=y\), and let \(E>F\ge0,\ J\ge0\) be binary integers. Write

\[
 r=1-x/y,\qquad c_j=\binom{E+j-1}{j},\qquad
 a_j(z)=c_j v^F y^{-2E}r^j,\qquad T(U)=\sum_{z\in U}v^F(xy)^{-E}.
\]

Use \(r^0=1\) including on the diagonal. The binomial series gives \(\sum_j a_j(z)=v^F(xy)^{-E}\). For any individual binary grade, its mass on \(\Omega\) with additional rational halfspaces has a deterministic relative evaluator. Indeed \(a_j/c_j=v^F(y-x)^jy^{-2E-j}\) has convex upper levels by the weighted geometric mean inequality. For \(j>0\) discard the zero diagonal, imposing \(y-x\ge1\). At \(j=0\) retain it and omit that factor. Integer feasibility detects empty support. The individual-grade theorem also supplies exact conditional word draws and polynomial-bit approximation of \(\log c_j\) without expanding the binomial coefficient. [Single-grade queries and their beta expansion](semiprime-recovery-2026-12-01/beta-mixture-of-convex-affine-queries.md)

Partition the integer words at the ratio cutoff.

\[
 H_J=\{z\in\Omega:(E-1)y\ge(E+J)x\},\qquad L_J=\Omega\setminus H_J .
\]

The strict comparison on \(L_J\) is an integer inequality and can be closed with a unit offset. Off the diagonal \(a_{j+1}/a_j=r(E+j)/(j+1)\), which is at least one exactly when \((E-1)y\ge(E+j)x\). Thus on \(H_J\) the prefix through \(J\) is nondecreasing. On \(L_J\) the tail starting at \(j_*=J+1\) is nonincreasing, also when that tail vanishes on the diagonal. The two positive masses of interest are

\[
 A_H=\sum_{z\in H_J}\sum_{j=0}^J a_j(z),\qquad
 A_L=\sum_{z\in L_J}\sum_{j\ge j_*}a_j(z).
\]

If \(P_J\) denotes the grade prefix through \(J\) on **all** words, then

\[
                         P_J-T(L_J)=A_H-A_L .                         \tag{1}
\]

This identity includes ties by the stated convention. The procedures below approximate \(A_H,A_L\) separately without knowing the full sum \(T(\Omega)\), \(P_J\), or \(T(L_J)\). Subtraction then gives absolute error at most \(\varepsilon(A_H+A_L)\) in (1), allowing guard bits for the final subtraction. Relative accuracy for a nearly cancelling difference would require another estimate.

## Grouping grades and truncating the tail

For a finite monotone interval of grades, number ranks from its heaviest end, starting at one. At rank \(l\) take a block of \(1+\lfloor\eta l\rfloor\) grades, shortened at the end, and replace each grade by the block's first value. For an initial segment of \(s\) ranks this overcounts its size by at most \(\eta s\). Integrating over level sets proves, for each word individually, that the positive block sum is between the exact sum and \(1+\eta\) times it. The same inequalities hold after summing words. There are \(O((1+\log n)/\eta)\) blocks for \(n\) grades, since successive starting ranks grow by a factor at least \(1+\eta\). The prefix on \(H_J\) uses decreasing indices starting at \(J\). [Scalar one-sided quadrature](canonical-power-tails-by-row-integration.md)

For the tail on \(L_J\), set \(K=\max\{j_*,8N(E+1)\}\). For \(j\ge K\), uniformly over the ordered cap,

\[
 r(1+(E-1)/(j+1))\le (1-2/N)(1+1/(8N))\le1-1/(2N).
\]

Hence from any integer \(M\ge K\), the omitted mass starting at \(M\) is at most \(2N\exp(-(M-K)/(2N))\,a_{j_*}(z)\) on \(L_J\). For \(0<\eta\le1/4\) take \(M=K+2N\lceil\log_2(4N/\eta)\rceil\). The omission is at most \(\eta a_{j_*}(z)/2\). Group grades from \(j_*\) to \(M-1\) starting at the lower end. The cutoff \(M\) is used in binary. Its numerical size never enters the number of single-grade evaluations except through a logarithm.

At each first grade evaluate the positive sum of \(a_j\) over the specified halfspace, multiply by the integer block length, and sum in guarded scientific notation. With \(\eta=\varepsilon/16,\ 0<\varepsilon\le1/2\), relative error at most \(\eta\) in the individual sums and a further relative rounding budget of \(\eta\) give relative error below \(\varepsilon/2\) for both \(A_H,A_L\). Zero is detected exactly. This leaves room to form (1) to its stated additive accuracy, for instance by scaling to the larger of the two estimates and rounding absolutely at that scale. The bit cost is polynomial in the polygon encoding, \(\log N,\log(E+1),\log(J+2)\), the written tolerance and \(1/\varepsilon\). The accumulator needs a signed binary exponent and mantissa guard bits for the number of positive terms. A large exponent gap can be discarded with its error charged.

For a finite block \([i,j]\) with \(i<j\), a word has a nondecreasing block if the ratio at \(j-1\) is at least one, and a nonincreasing block if the ratio at \(i\) is at most one. These are two affine tests, using \(r(E+g)/(g+1)\) as the test at grade \(g\) even on the zero diagonal. If all words satisfy one or both tests, assign ties to the first set and restrict the second to its complement. This prices the entire block using two monotone sums. Emptiness of the uncovered region can be tested by integer feasibility with affine guards. Single grades require only the original evaluator.

## Exact sampling of the grade and the word together

On either positive mass \(A_H\) or \(A_L\), the following samples \((j,z)\) exactly with probability proportional to \(a_j(z)\) on its stated range. This uses the single-grade sampler's **proposal envelope**, whose volume is known before rejection. For an anchor grade \(g\) on the given word domain, construct the vertical envelope for \(a_g/c_g\). It encloses, for every positive site \(z\), the full interval of heights from zero to \(a_g(z)/c_g\). It has a uniform draw in counting measure times height and a known dyadic volume within an absolute constant factor of \(\sum_z a_g(z)/c_g\). In the source the volume is \(M_gV_g\), with \(M_g\) a binary power near the maximum and \(V_g\) the normalized dyadic sum of the cap-envelope volumes. The exponent of \(M_g\) is stored in binary. Use a binary power \(C_g\in[c_g,4c_g]\) from a certified constant-width log bracket and multiply all heights by \(C_g\). The resulting envelope has a known compact dyadic volume \(U_g=C_gM_gV_g\). It encloses \(a_g\) and satisfies \(U_g\le c'\sum_z a_g(z)\) for an absolute constant \(c'\). Zero anchors are skipped. All support, scale and sampling costs are included in the cited constructions. [Envelope volumes and exact vertical proposals](exact-sampling-from-convex-lattice-levels.md) · [Binary-grade support and pointwise scale](semiprime-recovery-2026-12-01/beta-mixture-of-convex-affine-queries.md)

For finite monotone blocks use a fixed \(\eta=1/4\). Give every grade in a block one copy of its anchor envelope. A block of length \(n_l\) with first grade \(g_l\) has proposal mass \(n_l U_{g_l}\). Conditional on the block, choose a uniform grade from it and draw from the anchor envelope. Its heights cover all the desired weights by monotonicity. The sum of the finite block volumes is at most \(c'(1+\eta)\) times their true total by the rank bound.

For an infinite tail use this finite scheme up to, but excluding,

\[
                 M_0=K+2N\lceil\log_2(16N)\rceil .
\]

For grades \(j=M_0+4Nk+i,\ k\ge0,\ 0\le i<4N\), the tail-ratio bound gives

\[
          a_j(z)\le (16N)^{-1}2^{-k}a_{j_*}(z)\qquad (z\in L_J).
\]

Cover these grades by anchor envelopes at \(j_*\) with heights scaled by \((16N)^{-1}2^{-k}\). Their combined volume is exactly \(U_{j_*}/2\), since each \(k\) has \(4N\) grades. Use this entire part as one additional choice. Conditional on it, draw \(k\) with probabilities \(2^{-k-1}\) by fair coin flips, choose \(i\) uniformly, and sample the correspondingly scaled anchor envelope. The extra volume is at most \(c'A_L/2\).

Choose among the finitely many block choices with probabilities proportional to their specified volumes. There is an exact implementation even for very disparate signed exponents. Let \(P\) be a power of two between the largest positive volume and twice that volume. Select a block uniformly and retain it with probability equal to its volume divided by \(P\), repeating if necessary. The expected number of these trials is at most twice the number of choices. The dyadic Bernoulli comparison can use a lazy uniform binary fraction, stopping when separated from the compact threshold. Its expected bit count is bounded by a constant, since ambiguity after \(b\) bits has probability at most \(2^{-b}\). Comparison of the binary prefix with a compact dyadic uses work polynomial in the prefix length and the stored encoding. This avoids a common denominator extending across the exponent gaps.

The resulting proposal is uniform on the envelopes with respect to counting measure on grade and site times height. Reject a proposed site outside the required domain or support. Otherwise retain it just when the proposed height is at most \(a_j(z)\). Accepted volume at \((j,z)\) is exactly \(a_j(z)\), and the total proposal volume is within a constant of the desired mass. The height comparison uses the anchor sampler's normalized coordinates. For example, on the infinite part compare its normalized height with \(16N\,2^k a_j(z)/(C_{j_*}M_{j_*})\), which lies in \([0,1]\) on the support. For a finite block use \(a_j(z)/(C_{g_l}M_{g_l})\). Zeros are explicit. Positive ratios have certified absolute approximations from their logarithms with guard bits for the binary arguments and precision. The logarithm of a very small ratio can certify rounding to zero within the current error interval. Within a chosen dyadic layer, refining to \(b\) random relative-position bits leaves ambiguity with probability \(O(2^{-b})\) when the threshold error is charged in units of the layer width. Layer indices are polynomially bounded by the box bit length. The random \(k\) has a geometric tail and all grade encodings and evaluation costs are polynomial in the input and the requested comparison bits and \(k+1\). Thus all refinements, label selection and rejected draws together cost expected polynomial bit work in the domain encoding and binary \(N,E,J\).

These operations give access to the two masses on the specified sides of the cutoff. A relative approximation or exact sample of the full unconditioned product weight would also need to handle the portions containing the interior grade modes.
