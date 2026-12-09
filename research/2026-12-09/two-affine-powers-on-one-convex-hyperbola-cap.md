# Two affine powers on one convex hyperbola cap

On the proper operand box, a factor-two approximation to one sum of two reciprocal powers recovers the largest proper divisor of a composite integer. The guard is \(xy\ge N\). For general positive integer affine forms \(u,v\), approximating the corresponding sum on \(uv\ge T\) is NP-hard even when the two powers are equal. This second reduction uses a change of lattice. Both results charge the binary encoding of the powers and specify the scale of the answer.

## Coordinate forms on the proper operand box

Let \(N\ge4\) be composite and \(L=\lfloor\log_2 N\rfloor+1\). Use both orientations of every proper factor pair. For integers \(E>F\ge0\) define

\[
 S_{F,E}=\sum_{\substack{2\le x,y<N\\ xy\ge N}}
 x^F\left(\frac{N}{xy}\right)^E
 =N^E\sum_{\substack{2\le x,y<N\\ xy\ge N}}x^{-(E-F)}y^{-E}.
\]

The guard is convex over the positive real box since it is the epigraph of \(N/x\). On integer sites with \(xy>N\) one has \(xy\ge N+1\). Using \(\log(1+1/N)\ge1/(2N)\), their total normalized contribution is at most \(N^{F+2}\exp(-E/(2N))\). With \(E=16N(F+10)L\) this is less than \(1/100\).

Take \(F=16N\), and let \(d\) be the largest proper divisor of \(N\). Each proper divisor raised to the power \(F\) occurs exactly once at \(xy=N\). For \(1\le j\le d\), \(j^F\le d^F\exp(-(d-j)F/d)\). Hence

\[
 d^F\le S_{F,E}\le\frac{d^F}{1-\exp(-F/d)}+\frac1{100}<2d^F.
\]

If \(S_{F,E}/2\le A\le 2S_{F,E}\), then \(d\,2^{-1/F}\le A^{1/F}\le d\,4^{1/F}\). Both endpoints lie within \(1/4\) of \(d\), using \(e^t-1\le2t\) for \(0\le t\le1\) and \(d\le N/2\). Approximating the root to absolute error \(1/8\) and rounding gives \(d\) and the least prime factor \(N/d\). Reapplying the receiver to composite quotients gives complete factorization, with primality tests and at most \(L\) calls.

Two other readouts use the same guard. With \(F=0,\ E=160NL\), a subbox with a proper pair has normalized mass at least one. Every subbox without a pair has mass below \(1/100\). Given factor-two answers for requested subboxes, testing at threshold \(1/4\) and bisecting the \(x\)-interval isolates a proper divisor in \(O(L)\) calls on a composite input. With \(F=1,\ E=176NL\) the single global sum satisfies

\[
 0\le S_{1,E}-(\sigma(N)-N-1)<1/100 .
\]

An absolute \(1/4\)-approximation to this **normalized** sum therefore recovers the exact integer by rounding. Its integer part takes \(O(L+\log(L+1))\) bits since \(\sigma(N)\le N(1+\log N)\). Complete factorization from \(N\) and this single divisor sum is a separate randomized polynomial-time reduction. [Bach, Miller and Shallit, Theorem 2 and §4](https://www.cs.cmu.edu/~glmiller/Publications/Papers/BMS86.pdf) · [Earlier weighted-sum receiver](semiprime-recovery-2026-12-01/one-global-weighted-binary-power-sum-and-factorization.md)

All input integers and exponents above have polynomial binary length in \(L\). For the factor-two receivers, a raw positive estimate may use a binary mantissa and signed binary exponent, with a separate zero for an empty sum. For the global estimate, add \(E\log N\) to its logarithm, divide by \(F=16N\), and exponentiate. The raw exponent has magnitude \(O(E L)\), and \(2^{-O(L+\log(E+1))}\) absolute precision in the logarithms with a sufficiently large constant suffices for the stated root tolerance. This costs polynomial bit work in the input and returned encoding. The scale \(N^E\) is specified by its base and exponent. The divisor-sum receiver requires the stated additive accuracy after scaling.

## A quadratic decision problem with two equal reciprocal powers

Manders and Adleman proved NP-completeness of deciding whether \(a x^2+b y=C\) has a solution in nonnegative integers, for binary nonnegative input. When \(C=0\) there is a solution at the origin. When one or both coefficients vanish, division, square testing, or testing the constant equation decides the instance. Thus positive \(a,b,C\) suffice, with any degenerate input mapped to a fixed instance of the corresponding answer. Every solution for positive data is in the integer box \(0\le x,y\le C\). [Manders and Adleman, Theorem 1](https://www2.eecs.berkeley.edu/Pubs/TechRpts/1976/Archive/ERL-m-615.pdf) · [Journal version](https://doi.org/10.1016/0022-0000(78)90044-2) · [Earlier reduction using complex forms on a box](constant-accuracy-complex-affine-power-sums-for-quadratic-equations.md)

Set \(G=(C+1)^2\), \(\lambda=4(\lfloor\log_2 G\rfloor+7)\). Choose \(R\) as the least power of two at least \(16(\lambda+1)(b+1)(C+1)\). Define

\[
 K=aR^2,\qquad D=K/2,\qquad T=D^2-KC,\qquad E=\lceil\lambda T/K\rceil.
\]

Here \(T/K=K/4-C\ge1\) is an integer and \(K\ge100(\lambda+1)b^2 C^2\). The affine readings are

\[
 u=D+aRx-by,\qquad v=D-aRx-by .
\]

Both are positive throughout the real box, since \(aRC\) and \(bC\) are each at most \(K/16\). Put \(H=a x^2+b y\). Multiplication gives the exact identity

\[
 uv=T+K(C-H)+b^2 y^2 .
\]

The sole additional guard is \(uv\ge T\). Its real feasible set is convex by taking the affine preimage of the positive epigraph \(v\ge T/u\) and intersecting with the box. On integer sites the guard holds exactly when \(H\le C\). Indeed \(H\ge C+1\) makes \(uv\le T-K+b^2C^2<T\), while \(H\le C\) gives \(uv\ge T\).

Sum the weight \((T/(uv))^E\) on this guarded box. If \(H=C\), a single such site contributes at least

\[
 \exp(-E b^2 C^2/T)\ge\exp(-1/100)>0.9.
\]

This uses \(E/T\le(\lambda+1)/K\) and \(\log(1+t)\le t\). For a site with \(H\le C-1\), \(uv\ge T+K\). Since \(K/T\le1\), its contribution is at most \(\exp(-EK/(2T))\le\exp(-\lambda/2)\). All these sites together contribute at most \(G\exp(-\lambda/2)<0.01\). Consequently a two-sided factor-two estimate distinguishes the decision cases at threshold \(1/4\). A normalized absolute-error \(1/4\) estimate also suffices at threshold \(1/2\).

Equivalently, ask for the raw sum of \(u^{-E}v^{-E}\) within a factor of two. The term at \((0,0)\) bounds the raw sum below by \(D^{-2E}\), and each site has \(uv\ge1\). Hence the magnitude of a raw factor-two answer fits scientific notation with \(O(\log(E+1)+\log\log(D+2)+\log\log(G+2))\) bits in its signed exponent. Add \(E\log T\) to the log estimate. Total numerical error at most \(1/8\) in this calculation preserves the decision gap, since the scaled estimate is below \(0.02\) in the NO case and exceeds \(0.45\) in the YES case. Computing \(\log T\) to absolute error at most \(1/(32E)\), and accounting for the bit length of the returned exponent when converting its base, costs polynomial bit work. All affine coefficients, \(R,K,D,T,E\) and the box have polynomial binary length in the input. A normalized additive guarantee uses \(T^E\) as a compact scale. An absolute tolerance on the raw sum would need corresponding rescaling.

In the \((u,v)\) coordinates the image is a parallelogram on a translate of a sublattice of index \(2abR\), the absolute determinant of the linear change. The NP-hardness result allows these integer affine forms in the original box. The coordinate-form divisor receiver uses the full physical lattice in its box and assumes an evaluator for its guarded sum. The existing fine-relative evaluator for real affine powers uses a rational polygon as its integration domain. Here the curved guard enforces the integer boundary used by both reductions. [Real affine powers on lattice polygons](fine-relative-grams-for-real-affine-powers-on-lattice-polygons.md)
