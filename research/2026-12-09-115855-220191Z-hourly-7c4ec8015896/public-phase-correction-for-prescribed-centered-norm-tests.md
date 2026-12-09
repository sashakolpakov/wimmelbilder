# Public-phase correction for centered-norm tests at prescribed low digits

Let \(M=n^2\), \(n>1\) odd, \(r=\omega(n)\), and let \(u\) be any supplied residue modulo \(n\). For the stationary scalar \(U=u+nj\) conditional on its low \(u\), the high digit of \([U^2]_M\) is \(y=[\lfloor u^2/n\rfloor+2uj]_n\). The density on \(j\bmod n\) relative to uniform is
\[
 H_u(j)=\sum_Z 2^{-a_Z}e_M(uZ)e_n(jZ).
\]
At each whole \(p^{2e}\parallel M\), \(Z\) has value \(0,2,-2\), and \(a_Z\) counts nonzero labels. The addresses have distinct reductions modulo \(n\). [Conditional spectrum](coarse-high-digit-bins-of-the-centered-conic-norm.md)

Supplying only the integer \(r\) allows a factor-or-transcript procedure at **every prescribed low digit**, with arbitrary efficiently chosen strides, endpoints and offsets along adaptive paths. A verified factoring reduction can guess this count at polynomial loss. The procedure charges the transcript depth.

## Three reference terms

Use the reference density on \(j\)
\[
 H^0_u(j)=1+2^{1-r}\cos(4\pi(u+nj)/M).
\]
It contains exactly the terms for \(Z=0,2,-2\) in the expansion. Its mean is one since \(2\) is a unit modulo \(n\), and it lies in \([0,2]\). Uniform rejection costs two attempts on average. Rational-angle phase comparisons use binary uniform randomness and certified interval approximations at polynomial expected bit cost. Since \(M\) is odd it is positive at all sites, including for \(r=1\). The true density satisfies \(H_u(j)\ge n^{-4}\) from the odd-prime cosine bound. Hence every leaf of a deterministic test tree has true mass \(t\ge q/(2n^4)\), where \(q\) is its reference mass. This holds on the \(j\)-grid for every \(u\).

On a proposed path of \(d\) strided interval comparisons, use the dyadic envelope \(a_s=2^{-\lfloor\log_2\|s\|_n\rfloor}\) at nonzero scalar frequencies and \(a_0=1\). Put \(L=\lceil\log_2(2n)\rceil\), \(A=(\sum_s a_s)^d\le(1+2L)^d\). Draw \(d\) indices independently from the normalized envelope; their weighted sum modulo \(n\), using the path's strides, is \(k\). Write \(w=[-2uk]_n\). Mark a hit if \(n\mid w(w-2)(w+2)\) and \(w\) differs from every global value \(0,\pm2\bmod n\). Every hit gives a proper factor by the gcds with \(w,w-2,w+2\). Write \(b\) for its probability.

The difference of the leaf masses satisfies \(|t-q|\le A b\). Expand the leaf indicator as the product of interval indicators or their cyclic complements. At the combined frequency \(k\) on \(y\), averaging over \(j\) retains only the address \(Z\equiv-2uk\bmod n\), with the same carry phase in both laws. The three global matches cancel, including when \(k\ne0\) but \(uk=0\bmod n\). Only mixed matches remain, each with modulus at most one. The product of the interval coefficient bounds gives the claim. [Interval envelopes and the visit race](factor-or-transcript-sampling-of-hard-centered-norm-comparisons.md)

## A conditional simulator and a direct recovery test

Draw the proposed word \(o\) by running the tree at \(y\) from the reference draw. Set \(T=\lceil32AL\rceil\). In each round run one probe for this path. On a hit return the gcd factor. Otherwise run the tree on a separate fresh reference draw with the same low and count a visit when its word equals \(o\). On the \(T\)-th visit return \(o\). Fix any public seed for the entire tree across these draws.

For completeness the miss probability is \(s=[q(1-b)/(b+q(1-b))]^T\le(1+b/q)^{-T}\). Set \(x=Ab/q\). If \(x\le1/2\), then \(s\le e^{-2x}\le1-x\le t/q\). If \(x>1/2\), then \(s\le e^{-T/(4A)}\le1/(2n^4)\le t/q\). Consequently every word returned without a factor has subprobability \(qs\le t\). Assign the remaining nonnegative masses on the factor branches to obtain a coupling with the ideal experiment at this low. No cell cardinality is required. The expected number of rounds is at most \(2^d T\) because each proposal of probability \(q\) takes at most \(T/q\) rounds in expectation. The exact probability guarantee is conditional at the supplied \(u\), with no average over lows. It therefore composes over adaptively selected lows and programs: until a verified split, choose at each call the coupling at the realized history. The cost charges the calls actually required; for a bounded number of calls one may use the sum of their uniform expected-cost bounds. [Fixed-depth exact conditional word sampler on distinct semiprimes](arbitrary-low-dependent-strides-for-exact-centered-norm-tests.md)

A simpler test suffices for one invocation seeking a factor. For each path \(o\) let \(b_o\) be its probe hit probability and choose a path uniformly from the \(2^d\) binary strings (padding shorter paths if needed). Put \(\beta=2^{-d}\sum_o b_o\). The joint output word under the true and reference experiments has total variation distance at most \(2^{d-1}A\beta\), by summing the cell discrepancies at this same \(u\). Thus any verified postprocessing with ideal success \(\eta\) has reference success at least \(\eta-2^{d-1}A\beta\). If this is too small, probing uniformly chosen paths gives a factor directly. For example, if reference success is below \(\eta/2\), then \(\beta\ge\eta/(2^d A)\). This bound holds for any strides, even if they track \(u^{-1}\) wherever it exists.

To use the simulation for factoring without a supplied count, choose an integer uniformly from \(1,\ldots,L\) for the count at the current input. The reference density is nonnegative and normalized for every guess, the race terminates at the same uniform expected cost, and all proposed factors can be verified. When the count is correct the coupling guarantees the ideal verified success or better. The guess is correct with probability \(1/L\). Reuse one guess for all calls at that input and choose afresh at a new cofactor. Off the correct guess there is no claimed exact transcript law. At \(\smash{d=O(Q/\log\log(3n))}\), \(Q=(\log n)^{1/4}(\log\log(3n))^{3/4}\), the per-call overhead fits \(\exp(O(Q))\) for programs within that same budget. Identifying a program with sufficient ideal split probability on all composites remains open.
