# Where fresh labeled binary readings begin to depend on the hidden period

Let \(N=pq\) be a product of distinct odd primes. A folded address \(m=[qj]_D\) uses a uniform odd \(j\) in \(1,\ldots,p-1\) and a public power of two \(D\ge p\). Given an attainable odd residue \(r\bmod L\), where \(2\le L\mid D\) is dyadic, the quotient \(z=(m-r)/L\) is uniform on a set of \(s\) distinct residues modulo \(M=D/L\). Indeed multiplication by \(q\) is injective on the admissible \(j\)'s, and \(s\ge\lfloor(p-1)/L\rfloor\). A public dyadic band \(P\le p<2P\) with \(L\le P\) gives \(s\ge P/L\). All bin counts below are dyadic.

An initial reading \(Y\) may use a **prescribed displacement**, with at most \(B\) possible continuing answers at fixed public coins and \(r\). Each subsequent exposure draws a new independent uniform odd \(t\bmod M\) and uniform offset \(c\bmod M\). Its reading consists of the high bits of \([tz+c]_M\). Both seeds accompany the answer. At most \(b\) new bits are returned, \(S=2^b\). The number of bits on an exposure can depend on earlier seeds and replies and must be chosen before its own seeds are disclosed. For a positive-width exposure take at most \(\log_2 M\) bits; for \(M=1\) only zero further bits can be requested.

Consider a comparison experiment with the **true initial reading** and fresh, independent fair bits at every continuing exposure. Its distance from the true joined experiment, including the initial reading and all disclosed seeds, is bounded by
\[
                    \frac12\sqrt{\frac{B(S-1)}s}.                           \tag{1}
\]
An available sampler for the initial reading with error \(\delta_0\) adds at most \(\delta_0\) to (1). One example is the [single-rectangle sampling theorem](rotation-spacing-for-joint-folded-harmonic-bins.md). An early divisor exit there ends the transcript and retains prior replies; the comparison to the original unstopped experiment permits a verified divisor in place of remaining readings.

## The finite collision calculation

For a range of \(A\ge2\) bins put \(W=M/A\). For \(x\ne x'\), let \(d=\gcd(x-x',M)\). If \(d\ge W\), the nonzero cyclic difference between the two affine images has distance at least \(W\). The two outputs always differ. For \(d<W\), put \(K=W/d\), an even power of two. The difference divided by \(d\) is uniform over the odd residues modulo \(M/d\). Given a signed representative \(k\) with \(|k|<K\), the random offset puts the images in the same bin with probability \(1-|k|/K\); larger distances contribute zero. Summing over the positive and negative odd \(k\) gives \(K/2\), and there are \(M/(2d)\) equally likely residues. Thus the collision probability is exactly \(1/A\) in this case. This is the classical multiply-add-shift universal hash family. The exact collision computation applies at the original word width. [Walzer and Katzmann, multiply-shift family, slide 20](https://scale.iti.kit.edu/_media/teaching/2023ws/randalg/hashing1-handout.pdf#page=20)

For preassigned independent exposures multiply their collision bounds. Adaptive widths with a fixed total \(b\) give the same bound \(1/S\). Fix the initial history, policy coins and distinct candidate addresses. Until their answers differ the policy chooses the same widths. Before each fresh seed is drawn, a width \(w\) has collision probability at most \(2^{-w}\). Conditional on any shared answer and seed, the induction bound for the remainder is \(2^{-(b_{\rm rem}-w)}\). Once answers differ, their padded output words cannot agree. Supply a tape of independent seed pairs indexed by exposure number before the analysis, keeping future seeds hidden from the policy. One may pad early-stopping paths to \(b\) bits with extra independent exposures and erase the padding at the end. The visible schedule and stopping time are reproduced by parsing the bits using the policy and the seeds revealed in order.

For fixed \(Y=y\), let \(\pi_y\) denote the posterior distribution of \(z\), and \(C_y=\sum_x\pi_y(x)^2\). For a fixed seed tape the padded word has a distribution \(\lambda\) on \(S\) strings. Apply the pairwise collision bound to two independent posterior draws. It gives \(\mathbb E_{\rm seeds}\sum_w(\lambda(w)-1/S)^2\le(1-1/S)C_y\). Cauchy–Schwarz bounds the joint distance, seeds included, by \(\tfrac12\sqrt{(S-1)C_y}\).

For a possibly random initial observation with \(w_y(x)=\Pr(Y=y\mid z=x)\), direct substitution gives
\[
 \sum_{y\ {\rm continuing}}\Pr(Y=y) C_y
   =\frac1s\sum_{y\ {\rm continuing}}
      \frac{\sum_x w_y(x)^2}{\sum_x w_y(x)}
   \le B/s .
\]
Omit null histories. Another Cauchy–Schwarz inequality yields (1), weighting the continuing histories before normalization. An individual rare, selected \(y\) instead incurs its actual posterior collision cost. Independent public coins of the initial sampler may be conditioned on throughout. No future seed is used when forming that initial sample. To implement the comparison, append fair bits to the available public prefix by the same postprocessing; no hidden progression is enumerated.

## A prescribed block followed by randomized binary masks

On balanced inputs choose, for example, the least power of two \(D\ge 2\lceil\sqrt N\rceil\), so the rotation theorem’s modulus condition holds. Take \(L=2\), \(P\asymp\sqrt N\) in the promised size band and any fixed small error. First choose the displacement of a fixed contiguous block with \(B\asymp c_1\sqrt P\) bins, with \(c_1>0\) small enough for the rotation theorem. One can then obtain another \(\log_2 S\) independent-seed binary readings of the **same** ideal address with \(S\asymp c_2\sqrt P\), using (1) with \(c_2\) chosen for the target error. Both parts individually have about \(\tfrac14\log_2 N\) output bits. The first block has its specified interpretation in the undilated address. The new binary measurements ask whether an affine image falls in the first or second half of the circle. They can be written as bins of the original \(m\) at modulus \(D\), for example with public offset \(Lc-tr\), since \([tm+Lc-tr]_D=L[tz+c]_M\). They are labeled measurements, not specified binary digits of \(m\). Sampling costs polynomial bit work, including the seed labels.

A separate [common-dilation argument](random-dilations-for-joint-folded-harmonic-readings.md) permits unrelated preassigned displacement templates with one shared multiplier, even without offsets. Here fresh multipliers and offsets allow a prescribed initial measurement with arbitrary conditional conductor and subsequent widths chosen from the disclosed history.

## What changes beyond the population size

With no initial observation and \(k\) one-bit exposures, each fixed seed tape maps the \(s\) admissible addresses to at most \(s\) answer words. Consequently the distance from uniform independent answers, with the seeds included, is at least \(1-s/2^k\) whenever \(2^k>s\). At \(k=\lceil\log_2 s\rceil+a\) this is at least \(1-2^{-a}\). For any specified actual address the probability that another admissible address gives the same word is at most \((s-1)2^{-k}\), by pairwise collisions. This is uniqueness within the hidden support, not an algorithm for listing that support. In particular, a fair-bit simulator that is adequate several bits below \(\log_2 s\) cannot provide a high-accuracy continuation several bits above it by the same rule.

There is a public statistical test if the admissible support itself is supplied: accept exactly when the observed word has an admissible preimage. It accepts every true record and at most \(s/2^k\) of the fair records. Factoring supplies the support at once; no inexpensive implementation of this test from \(N\) alone is used here. The lower bound is a distance statement, not a lower bound on other classical sampling algorithms or on factoring.
