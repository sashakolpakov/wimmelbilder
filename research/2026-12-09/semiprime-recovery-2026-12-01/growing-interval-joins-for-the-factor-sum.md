# A growing tree of interval joins for the factor sum

Let \(N=pq\), with primes \(3<p<q<2p\), \(n=\lceil\log_2(2N)\rceil\), \(X=\lceil\sqrt N\rceil\), and \(I=[1,L]\cap\mathbb Z\), \(L=3X\). Write \(Q=(\log N)^{1/4}(\log\log N)^{3/4}\). We give a capped \(\exp(O(Q))\)-work randomized batch with a proved probability of checking the *specific* sum \(s_*=p+q\) on every input passing its preliminary trial divisions. At the same bit-work scale its verified-hit rate improves on the direct short-modulus trace sieve by a factor \(S^{3/4+o(1)}\), where \(\log S=\Theta(Q)\). The absolute expected work to factor by repeating this procedure remains \(N^{1/2+o(1)}\).

The arithmetic residue sets come from Hittmeir's hyperbolic sieve, and the binary tree of modular interval joins comes from Wagner's generalized birthday algorithm. The required additional estimates here concern the actual CRT distribution for a fixed \(N\) and survival of its distinguished trace through the work cap. [Hittmeir, §§3–6](https://arxiv.org/html/2205.10074v2#S3) · [Wagner, §2, especially p. 293](https://www.enseignement.polytechnique.fr/profs/informatique/Francois.Morain/Master1/Crypto/projects/Wagner02.pdf#page=6) · [Sampled two-list sieve and interval discrepancy](sampling-trace-sieve-halves-beyond-the-interval.md)

## The modulus and the leaf lists

Use a power of two \(m=2^d\asymp n^{3/4}/(\log(2n))^3\) for the number of leaves. These parameters can use integer comparisons, for example taking the largest power of two with \(m^4\lceil\log_2(2n)\rceil^{12}\le n^3\). The claims are asymptotic; bounded inputs can be handled directly. Put \(B=2^{\lceil(n\lceil\log_2(2n)\rceil^3)^{1/4}\rceil}\). Let \(M\) be the largest initial product of odd primes at most \(L B^d\). Trial divide by these primes, returning any verified proper divisor. On the remaining branch \(M\) is coprime to \(N\). Set \(S=\lfloor(M/L)^{1/d}\rfloor\), by integer powering and comparison. Then
\[
 L S^d\le M<L(S+1)^d,\qquad \log S=\log B+O(1),\qquad d/S=o(1).
\]
Indeed the next sieve prime is \(O(\log M)=O(n)\); the loss in \(\log M\) from the primorial endpoint is \(O(\log n)\), and \(d\asymp\log n\).

For every sieve prime let \(H_\ell=\{u+N/u\bmod\ell:u\in\mathbb F_\ell^\times\}\), of size \(h_\ell=(\ell+\chi_\ell(N))/2\). Partition the primes into \(m\) disjoint blocks by assigning the next prime to the currently smallest product. For the resulting moduli \(P_i\), the largest-to-smallest product ratio stays bounded by the largest sieve prime. Thus \(\log P_i=(\log M)/m+O(\log n)\). Write \(H_{P_i}\) for the CRT product image and \(h_i=|H_{P_i}|\); set \(h_M=\prod_i h_i\), \(\Delta_M=h_M/M\). For a residue \(u\in H_{P_i}\), its additive CRT contribution on the unit circle is
\[
                z_i(u)=[(M/P_i)^{-1}u]_{P_i}/P_i .
\]
The sum of the contributions, modulo one, is the CRT residue divided by \(M\). In particular the true trace determines one specific entry at every leaf.

Independently in each leaf choose a uniform subset of exactly \(S\) distinct entries. A uniform subset of mixed-radix table indices can be drawn by the first \(S\) steps of a random permutation, storing only indices moved so far. The tables for all individual primes have polynomial total size. Each \(h_i=P_i^{1-o(1)}\) uniformly: every local density is at least \(1/3\) and \(\omega(P_i)=o(\log P_i)\) by the elementary factorial bound. In particular \(S<h_i\). The probability all \(m\) true entries were selected is exactly \(S^m/h_M\). Conditional on this event the other \(S-1\) entries of each leaf form a uniform subset of the other \(h_i-1\), still independently across leaves.

## Filtering the internal sums

Use a complete binary tree of depth \(d\), with root at level \(d\) and leaves at level zero. The root accepts the residues in \(I/M\) and has as center the midpoint rounded to the nearest multiple of \(1/M\). Each nonroot internal vertex of level \(j\) accepts sums at circular distance at most \(\lfloor M/(2S^j)\rfloor/M\) from its center. Choose a uniform center for the left child on the \(1/M\) grid and set the right center to the parent center minus the left center, modulo one. Use fresh independent choices at distinct splits, down to children of level one. Leaves have no interval filter. The algorithm sorts child lists and finds the pairs summing into the parent arc by binary searches, using at most two ordinary intervals for wraparound. At the root each surviving residue has a unique lift in \(I\). Test the discriminant \(s^2-4N\), verify the two positive integer factors, and return a proper divisor on success.

Fix the true CRT tuple and suppose its level-\(j\) partial sum is accepted. Its signed displacement \(e/M\) from the center satisfies \(|e|\le M/(2S^j)+1\), also at the root by the choice of \(S\). For \(j\ge2\) the two child displacements sum to \(e/M\). The first is uniform on the \(1/M\) circle. Both lie in their arcs for exactly \(2r+1-|e|\) choices of the random center, where \(r=\lfloor M/(2S^{j-1})\rfloor\). This overlap count holds at large \(N\) because the arcs and the accepted displacement do not reach half a circle. Uniformly over already accepted parents, the conditional probability equals
\[
      S^{-(j-1)}\big(1+O(1/S+S^d/M)\big).
\]
There are \(2^{d-j}\) splits at level \(j\). Multiplying the conditional estimates is valid with the true tuple fixed and uses \(m/S+mS^d/M=o(1)\). Since \(\sum_{j=2}^d (j-1)2^{d-j}=m-d-1\), the survival probability of its **centers** is \((1+o(1))S^{-(m-d-1)}\). The independent leaf selection therefore gives uncapped hit probability \((1+o(1))S^{d+1}/h_M\). The calculation accounts for the dependence between the two sibling tests.

## The work on batches containing the true tuple

We control the number of tuples reported by the joins even after conditioning on all true leaf entries and on favorable centers. The following discrepancy estimate holds for any unit multiple of each leaf image. For a uniform entry on the circle, its distribution function differs from that of uniform Lebesgue measure by at most
\[
     \epsilon_i =
     O\!\left(\frac{\sqrt{P_i}(1+\log P_i)
                       \prod_{\ell\mid P_i}(1+\ell^{-1/2})^2}{h_i}
                   +\frac1{P_i}+\frac1{h_i-1}\right).
\]
Indeed completion on a coordinate interval gives the two-list discrepancy bound; multiplying the image by a unit permutes the nonzero local frequencies and preserves all gcds in that proof. Rounding the endpoint costs \(O(1/P_i)\) in the uniform reference measure, and deleting the one true entry costs at most \(1/(h_i-1)\). The bound ultimately uses Weil's prime Kloosterman estimate. Since \(\omega(P_i)=o(\log P_i)\), the maximum \(\epsilon\) is at most \(\max_i P_i^{-1/2+o(1)}\). Our parameters give \(\min_i\log P_i\gg n^{1/4}(\log n)^3\), whereas \(d\log S=O(n^{1/4}(\log n)^{7/4})\). In particular \(m^2\epsilon S^d=o(1)\). [Completion with nonprimitive frequencies](sampling-trace-sieve-halves-beyond-the-interval.md#counting-interval-survivors-for-a-fixed-input) · [Weil's bound](https://www.renyi.hu/~gharcos/weil.pdf)

On \([0,1]\), inverse-distribution coupling moves a uniform continuous variable to one nonplanted leaf entry by at most \(\epsilon\) (use the generalized inverse and the distribution-function bounds on both sides of each jump). For the expected count of tuples, sum over the choice of either the true entry or one of the \(S-1\) other entries at each participating leaf. Each such tuple uses at most one entry from a leaf. Thus its free coordinates can be coupled *independently across leaves*, regardless of dependence among entries within a list. All its subtree sums move by at most \(m\epsilon\). Any actual surviving tuple then satisfies in the continuous model every arc enlarged by \(m\epsilon\) at both ends. This argument works for every fixed set of centers. It bounds the expected counts using at each leaf the positive measure \(\delta_{z_i^*}+(S-1)\,du\), with \(du\) uniform on the circle. The atom is the true contribution.

At each node convolve the two child measures and restrict to the enlarged arc. The resulting measure has at most one atom of mass at most one. At level \(j\) its continuous density is bounded by \(b_j S^{j+1}\), where \(b_j\le 1+o(1)\) uniformly up to the root. Here are the constants behind the induction. Put \(b_0=1\), and let \(\delta=2m\epsilon S^d+4S^d/M\). The enlarged support at level \(j\) has length at most \((1+\delta)S^{-j}\), with length one at the leaves; at the root enlarge the interval \(I/M\) including its endpoints. The convolution of the two continuous densities is bounded by one density supremum times the other continuous mass. The two mixed atom-density terms cost at most twice the previous density supremum. After division by \(S^{j+1}\) this gives
\[
      b_j\le (1+\delta)b_{j-1}^2+(2/S)b_{j-1}.
\]
Hence we may use \(\max(1,b_j)\le(1+\delta+2/S)^{2^j-1}=1+o(1)\), since \(m\delta+m/S=o(1)\). Each node has expected count at most \(1+(1+o(1))S\) in this dominating model, uniformly in the fixed centers.

The full conceptual tree therefore has total expected count \(O(mS)\) conditional on the true entries and any successful realization of the centers. Abort if a sufficiently large absolute constant times \(mS\) entries would be exceeded. Markov's inequality conditional on this successful event retains at least half its probability. Sorting can be stopped as soon as the cap is met, and range counts can be checked before reporting an interval. Under the cap all sorting, CRT, auxiliary arithmetic and verification cost \(mS\,\mathrm{poly}(n)\) bit operations and storage. Uniform integers used for centers or rank draws can use overflow rejection with a fixed \(O(\log(2mS))\) attempts per call. There are \(O(mS)\) calls; abandonment costs at most a constant fraction of success by coupling each call to its uncapped uniform output. Rejection failure is independent of the accepted value at each fixed range size, and these range sizes are determined by the list sizes and permutation steps. The joint batch thus has both a fixed bit-work cap and success \(\Theta(S^{d+1}/h_M)\).

## Size of the improvement

Let \(M_0\) be the largest initial odd primorial at most \(L\). The earlier independent single-candidate procedure checks the correct sum with probability \(\Theta(1/(L\Delta_{M_0}))\) per polynomial-cost draw. The tree costs \(S\,\mathrm{poly}(n)\) per batch, with success \(\Theta(S/(L\Delta_M))\), since \(M/(L S^d)=1+o(1)\). Compared with the corresponding number of independent short-modulus draws, the gain per unit of work is \(\Delta_{M_0}/\Delta_M\) up to polynomial factors in \(n\).

All primes appended between the two primorials are \((1+o(1))\log L\) by the prime number theorem at their endpoints, since \(\log M=(1+o(1))\log L\). Also \(\log(M/M_0)=d\log S+O(\log n)\). Each appended prime contributes \(\log2+O(1/\ell)\) to the logarithm of the density ratio. Consequently
\[
   \log\frac{\Delta_{M_0}}{\Delta_M}
       =(\log2+o(1))\frac{d\log S}{\log\log L}
       =(3/4+o(1))\log S .
\]
Polynomial factors are \(S^{o(1)}\). This explains the stated improvement for this comparison of search procedures. Within this equal-leaf design, the elementary requirement \(S^m\le h_M\le M<L(S+1)^d\) also gives \(d\le(3/4+o(1))\log_2 n\) when \(m=2^d\), \(\log S=\Theta(Q)\), and \(\log L\asymp n\).

The verified hit can be used immediately for factoring or turned into a pure factor-sum Fourier reading as in the single-candidate sampler. The starting short-modulus density already saves a subpower factor. The tree gives a further multiplicative saving; its hit probability per quarter-sized batch on this branch is still \(N^{-1/2+o(1)}\). Independent restarts until success still require \(N^{1/2+o(1)}\) expected bit work. [Earlier sieved sampling benchmark](sieved-sampling-benchmark-for-a-factor-sum-reading.md)
