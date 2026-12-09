# How much can a sequence of labeled scans change the factoring odds?

For every sufficiently large balanced semiprime, \(O(\log N)\) labeled scans can change the odds by a factor of order \(\sqrt N\) in a particular Fourier experiment. The exact conditional address distribution then yields a divisor with probability at least \(2/3\). The forward experiment is computable in expected polynomial bit time per transcript. Straight rejection has a larger cost than the quarter-exponent budget. Both calculations use the same probability law. Earlier shared-frequency work used an all-plus event to test an aperture against a hidden prime. Here the event distinguishes proper gcds from units across the full numerical grid. [Earlier binary transcripts](adaptive-shared-phase-binary-transcripts.md)

## A public arithmetic realization

Take \(N=pq\), \(p<q<2p\), with distinct odd primes. Use the public balanced width \(D\) and the first two masks \(A,B\) at \(m=8,r=1\). In particular \(5D\le p,q\le12D\) and \(8\mid D\). Write \(V(k,z)=|\widehat A(k)+z\widehat B(k)|^2\), \(z=\pm1\), on the frequency grid \(k/N\). [The masks and width](constant-contrast-factor-bit-masks.md) · [The public full-grid power law](public-jacobi-power-and-factor-difference.md)

Choose one numerical address \(K\) uniformly in \(\{1,\ldots,N-1\}\) and retain it across the whole transcript. For each reading use the two averaged powers
\[
             W_z(K)=\frac1N\sum_{a\bmod N}V(aK,z).
\]
Here the dilation is common to both arms of a single reading. All residues \(a\), including zero and nonunits, are in the average. The reading draws \(z\) with probabilities proportional to the two \(W_z(K)\). Use fresh independent readings conditional on \(K\). This specifies power averaging before normalizing. Independently drawing a uniform dilation and then normalizing its two powers has a different law in general.

Set \(C=17D/4\). If \(K\) is a unit, \(aK\) is exactly uniform on the full grid, and the zero spatial overlap of \(A,B\) gives \(W_z(K)=C\) for both labels. If \(1<g=\gcd(K,N)<N\), write \(\ell=N/g\). The random frequency \(aK/N\bmod1\) is uniform on the full \(\ell\)-grid. The folded energies computed for the masks give
\[
             W_z(K)=C\left(1+\frac{2z}{17}(2/\ell)\right).
\]
Here \((2/\ell)\) denotes a Legendre symbol. The sum of the two powers is \(2C\) at **every** allowed address. The probability of a plus label is therefore \(1/2\) at a unit address and either \(19/34\) or \(15/34\) at a proper nonunit address. To simulate the forward transcript, draw \(K\), compute its gcd, and use independent rational coins from the indicated law. Only the proper-gcd path uses the prime \(\ell\), which that gcd supplies. This is an actual classical simulation of \(K\) and its labels.

## Conditional and unconditional factor probabilities

Let \(f=(p+q-2)/(N-1)\) be the original probability of a proper gcd. In a transcript of length \(t\ge1\) retain \(K\) if all labels coincide, keeping both possible signs. A unit address passes with probability \(2^{1-t}\). A proper nonunit address passes with probability \((19/34)^t+(15/34)^t\), independent of which prime divides it. Thus the odds multiplier is exactly
\[
       R_t=\tfrac12\left[(19/17)^t+(15/17)^t\right].
\]
In particular, the conditional law weights each nonzero unit by one and each proper nonunit by \(R_t\). It is also the averaged unnormalized product-power law summed over the two constant label strings: the common total \(2C\) at every \(K\) makes the normalizations agree. This calculation does not fix a single tape of dilations and normalize its spectrum.

Choose \(t=\lceil\log(4\sqrt N)/\log(19/17)\rceil\). Then \(R_t\ge2\sqrt N\) and \(f\ge1/\sqrt N\), so
\[
 \Pr(\text{proper gcd}\mid\text{all labels coincide})
       =\frac{fR_t}{1-f+fR_t}\ \ge\ \frac23 .
\]
The exact retention probability is \(2^{1-t}(1-f+fR_t)\). In the balanced range \(f=\Theta(N^{-1/2})\) and \(R_t=\Theta(\sqrt N)\), so this is \(\Theta(2^{-t})=N^{-3.11595\ldots+o(1)}\), with exponent \(-\log 2/[2\log(19/17)]\). Directly sampling this event by rejection is expensive even though one unconditioned transcript is cheap.

A less wasteful retention policy tests whether the absolute sum of labels is greater than \(t/17\). At a unit address the pass probability is at most \(2e^{-t/578}\) by Hoeffding. At a proper nonunit address the failure probability is at most \(e^{-t/578}\). Taking \(t=\lceil578\log(12\sqrt N)\rceil\) gives posterior success at least \(2/3\) and retention \(\Theta(f)\) for balanced inputs. The expected number of fresh addresses is still \(\Theta(\sqrt N)\). More generally, any rule that only keeps an initial address and attains posterior success at least \(2/3\) must have retention at most \(3f/2\). This follows directly from the joint probability being at most \(f\), regardless of the likelihood calculation or the number of reads.

The remaining arithmetic question is a direct draw, in quarter-exponent cost, from a law with the enhanced proper-gcd mass. For example, sampling within total variation \(1/6\) of the all-equal conditional **address** law above would already yield a verified divisor with probability at least \(1/2\) on balanced inputs. The positive pointwise weight \(1+(R_t-1)\mathbf1_{\{1<\gcd(K,N)<N\}}\) is efficiently evaluable. Its evaluation accepts an address as input; sampling from its normalization has to produce the address.

## A fixed label predicate for arbitrary odd composites

The same all-equal test gives a reduction for every odd composite \(N\), without a balance or squarefreeness promise. Test widths \(D\ge8\) that are powers of two with \(5D\le\sqrt N\), using the same \(m=8\) pair. A bounded set of small primes can be tried directly. If \(p\) is the least remaining prime factor, the largest such power of two at most \(p/5\) has \(5D\le p<10D\). In particular \(13D<N\) for large \(N\). Every unit address still has equiprobable labels. Each of the \(p-1\) addresses of additive order \(p\) has probability \((19/34)^t+(15/34)^t\) of the all-equal event. Its gcd with \(N\) is \(N/p\), a proper divisor, also when \(N\) is a prime power. All other nonunit addresses with a retained transcript also give a proper divisor.

Use \(t\) equal to the least integer with \(19^t\ge4N\,17^t\). The ratio of retained weight from the order-\(p\) addresses to that from **all** unit addresses is \((p-1)R_t/\varphi(N)\ge2\). Thus the conditional proper-factor probability is at least \(2/3\) at this width. No evaluation of \(\varphi(N)\) or knowledge of the correct width is required.

At every attempted width the forward address and transcript can be generated exactly in expected polynomial bit time. Given \(K\), compute its odd additive order \(c=N/\gcd(K,N)>1\). The dilated frequencies are uniform on the full \(c\)-grid. To evaluate the two pooled powers, fold the integer mask coefficients modulo \(c\) and apply Parseval. For fixed \(m=8\) the masks are unions of constantly many signed progressions of step 8. After multiplying address indices by \(8^{-1}\bmod c\), a progression of length \(L\) covers the ring \(\lfloor L/c\rfloor\) times plus a cyclic interval of length \(L\bmod c\). Sorting the constantly many interval endpoints gives the exact two sums of squared folded coefficients with polynomial bit work. Their sum is positive: at frequency \(1/c\), the first mask sums \(\sum_{j<D/4}(-e^{2\pi i4/c})^j\), which is nonzero since \(D\) is a power of two and \(c>1\) is odd. These formulas also apply when the width misses all prime factors. Independent rational coins now simulate the stipulated labels.

A direct conditional-address sampler with total variation error at most \(1/6\) on a good width and \(L_N[1/4,O(1)]\) expected work at every attempted width would give an all-input classical factoring algorithm. Try all \(O(\log N)\) widths and accept only verified proper divisors. Repetition has constant expected rounds on composite inputs. Even inputs and primes are handled by division by two and a primality test, and recursive verified splits give the full prime factorization with polynomially many calls. The forward transcript, the bit-length of \(t\), and the test on its labels are all accounted for. The direct conditional draw is the open operation.

Direct integer folding verified 750 exact comparisons with the interval-endpoint calculation across odd additive orders and six widths. Eight exact posterior calculations included comparable and unequal primes, prime powers, and three-prime products.
