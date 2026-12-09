# Sampling labeled roots in balanced square windows

Let \(N=pq\) with distinct odd primes \(p<q<2p\), and take \(B\asymp\sqrt N\) with fixed comparison constants. Only \(N,B,x\) are given. At a positive constant fraction of starts \(x\bmod N\), the following construction samples exactly uniformly from a specified set of at least \(\Omega(N^{1/4}/\log N)\) distinct roots \(z\) satisfying
\[
                      z^2\bmod N\in[x,x+B)\bmod N.
\]
Each draw costs an expected polynomial in \(\log N\) at these starts. It returns the root, its square and its rational representation. Independent draws at the same start are allowed. The construction counts each individual denominator at every start, including across zero.

The previous reduction uses the count across the *entire* root ring, with useful deviations of order \(\sqrt B\). The present sampling law restricts the numerator and denominator of the root. Its size, admission probability and Fourier coefficients can be proved from those restrictions. Earlier square-denominator work counted selected continued-fraction families at prescribed rational grid points. [Full-count reduction](all-input-count-comparison-on-small-grids.md) · [Earlier partial counts](partial-counts-on-fractional-square-grids.md)

## Counting one denominator

Use \(H=\lfloor\sqrt N\rfloor\), \(M=\lfloor\sqrt{N/B}\rfloor\). For an odd prime \(M/2<d\le M\) coprime to \(N\), set \(D=d^2\). Write
\[
               z=w/d\bmod N,\qquad 1\le w<H,\qquad d\nmid w.
\]
Use the ordinary representatives \(x\le t\le x+B-1\) for the target interval. Every hit has a unique integer \(j\) with \(w^2=Dt-jN\). Hence
\[
 \left\lceil\frac{Dx-(H-1)^2}{N}\right\rceil
 \le j\le
 \left\lfloor\frac{D(x+B-1)}{N}\right\rfloor.
\]
The real interval between the bounds before rounding has length strictly below two. For each of at most two integers \(j\), intersect \([1,H-1]\) with the square-root bounds from \(Dx-jN\le w^2\le D(x+B-1)-jN\). Inside it the remaining condition is \(w^2=-jN\bmod d^2\). A unit right-hand side has zero or two roots. Compute a root modulo \(d\) by Tonelli–Shanks and lift it once by Hensel's formula. A nonunit right-hand side contributes nothing because \(d\nmid w\). Each resulting progression is counted and indexed by integer division. No iteration up to \(w\), \(d\) or \(B\) is needed.

Write \(C_d(x)\) for this count. For all eligible denominators and starts,
\[
                      0\le C_d(x)\le K=4\lceil4H/M^2\rceil=O(1).
\]
This bound also shows how to sample a rank without preferring denominators with fewer hits. For each accepted rank the full represented root \(z\) is obtained by modular division.

For the signed unit multiplier \(a\), replace the square equality by \(a w^2=Dt-jN\). The number of possible integers is at most
\[
                1+\left\lfloor
                \frac{D(B-1)+|a|(H-1)^2}{N}\right\rfloor.
\]
When \(d\nmid a\), multiply the congruence by \(a^{-1}\bmod D\) and reverse the real bounds if \(a<0\). This explicitly charges \(|a|\), which matters for arbitrary Jacobi-negative dilations in the full-count reduction. For a power-of-two denominator \(d=2^k\), an odd multiplier permits the same procedure without restricting to unit numerators. At a nonzero target with valuation \(2v\), divide out \(2^{2v}\), lift the odd roots modulo \(2^{2k-2v}\), and rescale their representatives. At target zero there is just one progression \(w=0\bmod 2^k\). The resulting lists have at most four progressions per integer \(j\).

## Many labels at the same start

Let \(\mathcal P\) be the eligible prime denominators and \(J=\#\mathcal P\). The number of primes between \(M/2\) and \(M\) is \(\gg M/\log M\). In the stated balanced regime \(p,q>M\) for sufficiently large \(N\). If \(w/d=w'/d'\bmod N\), then \(N\mid wd'-w'd\), yet both cross-products are in \([0,HM)\) and \(HM<N\). The two reduced fractions agree over the integers, so \(d=d'\) and \(w=w'\). Consequently \(U(x)=\sum_{d\in\mathcal P}C_d(x)\) counts distinct roots. Each square value has at most four roots over this \(N\), by CRT.

Every possible numerator–denominator pair lies in precisely \(B\) of the \(N\) windows, including wraparound. Define \(\mu=\mathbb E_x[U(x)/J]\) for uniform \(x\). Then
\[
 \mu=\frac{B}{NJ}\sum_{d\in\mathcal P}
             \left(H-1-\lfloor(H-1)/d\rfloor\right)\asymp1,\quad
 \Pr_x\{U(x)\ge J\mu/2\}\ \ge\ \frac{\mu}{2K-\mu}.
\]
The probability bound follows by splitting the expectation at \(\mu/2\) and using \(U(x)/J\le K\). This argument needs no independence of the different prime counts. The entire fraction family over all starts has \(\asymp HJ\asymp N^{3/4}/\log N\) roots.

Choose a uniform integer \(d\) in \((M/2,M]\) and a uniform rank in \(\{0,\ldots,K-1\}\), independently. Reject an ineligible \(d\) or an out-of-range rank. Every retained record at the specified \(x\) has exactly the same probability per attempt. Thus repetition gives the uniform law on that union whenever it is nonempty. On the starts just proved abundant, the expected attempt count is \(O(\log N)\). A fixed cap gives an explicit failure outcome on any other start and leaves the law uniform conditional on returning a record. The proof uses deterministic polynomial-time primality testing and Las Vegas modular square root arithmetic. The implementation accepts a caller-supplied exact primality test. A larger common rank cap, as in the code, preserves uniformity. [Agrawal, Kayal and Saxena](https://annals.math.princeton.edu/2004/160-2/p12) · [Prime-denominator code](prime_square_slice.py) · [Dyadic code](dyadic_square_slice.py)

For example, \(x=0\) has **no** retained records. Here \(w^2,D t<N\) imply \(w^2=Dt\) over the integers, forcing \(d\mid w\). The mean-admission result cannot justify a hit promise for every requested start.

## What the separate readings measure

Normalize Fourier coefficients by \(1/N\). At a proper-divisor frequency of reduced denominator \(C=p\) or \(q\), the coefficient of \(C_d(x)\) is a window sum of magnitude at most \(B/N\) times an incomplete quadratic Gauss sum over the allowed \(w\). Completing the numerator interval modulo \(C\) gives \(O((1+H/C)\sqrt C\log C)\): the normalized Fourier coefficients of an interval have sum of absolute values \(O(\log C)\), and every complete linearly twisted quadratic sum has magnitude \(\sqrt C\). Removing the multiples of \(d\) costs at most \(H/d=O(\sqrt C)\). Thus the coefficient of the average prime count is \(O(N^{-1/4}\log N)\), although its mean is of order one. [Complete Gauss sum formula](https://people.maths.bris.ac.uk/~majm/bib/gauss.pdf)

The nonlinear test is stronger. For any fixed bounded count response \(|g_d|\le1\) allowed to depend on the prime label, and every nonzero centered \(h\),
\[
             \mathbb E_d\,|\widehat{g_d(C_d)}(h)|
                           \ll N^{-1/4}(1+\log N)^2 .
\]
The proof uses the two neighboring cells touched by a window. Their congruences differ by a unit. After parametrizing the pair of square roots, the derivative has at most four stationary residue classes modulo \(d\). Exceptional primes dividing \(h\) account for \(O(\log N/M)\) of the prime choices. For one dyadic denominator the separately proved bound at every proper-divisor frequency is \(O(N^{-1/20}(1+\log N)^4)\). These estimates apply to scalar responses to a single count. The distribution of root labels given acceptance, and joint nonlinear readings across denominators, require separate arguments. [Prime-denominator proof](prime-square-chart-response.md) · [Dyadic proof](dyadic-square-slice-nonlinear.md)

There is a direct bound on one use of the actual labels. Before a fresh proposal, fix any residue \(v\), possibly from earlier observations, and any next start \(x\). If its returned root obeys \(z=v\bmod p\), the square must lie in the prescribed window and equal \(v^2\bmod p\). There are at most \(\lceil B/p\rceil\) possible square values there, since \(p\mid N\). Each has at most four roots. Therefore at most \(4\lceil B/p\rceil\) of the proposal slots produce this congruence. The corresponding bound for \(q\) also holds. With \(I=\#((M/2,M]\cap\mathbb Z)\), a fresh integer-and-rank proposal has probability at most
\[
              \frac{4(\lceil B/p\rceil+\lceil B/q\rceil)}{IK}
\]
of either match. The bound is uniform in the history and includes starts with very few records. Among \(T\) proposals, the chance of any such pairwise match among their returned roots is \(O(T^2/M)\) for these balanced widths. This prices failed proposals as well. For \(T=L_N[1/4,O(1)]\) this is \(N^{-1/4+o(1)}\). It concerns pairwise comparisons of the modular root labels; testing more general statistics is a different question.

The remaining signal-processing question is whether the actual tuple \((x,d,w,z)\), across distinct labeled readings, can estimate the full-count sign at quarter cost. The mean count per prime, the chance of a hit, and the exact conditional sampler do not establish this. The exhaustive implementation checks cover positive and negative multipliers, wrapping intervals, valid and invalid ranks, local square roots and equiprobable proposal slots. [Regression tests](test_prime_square_slice.py)
