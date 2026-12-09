# Fourier readings conditional on a prescribed bin

Let \(N=pq\) for distinct odd primes, let \(P\le p\) be a public lower bound for the named prime, and take \(2\le U<p\). Fix a public unit \(a\bmod N\) and a requested bin \(0<h<U\). In the reference experiment, \(j\) is uniform modulo \(p\), and the first Fejér reading at lag \(a\) gives bin \(h\) with likelihood
\[
 f(\theta)=|D_U(\theta-h/U)|^2,\qquad
 D_U(x)=U^{-1}\sum_{\ell=0}^{U-1} e^{2\pi i\ell x},\qquad
 \theta=aj/p\bmod1 .
\]
We seek later readings of this same harmonic conditional on the specified \(h\). On the \(m\)-grid for either \(m=p\) or \(N\), the numerator \(u=[aj]_m\) is uniform before the reading. Orthogonality gives \(\sum_{u=0}^{m-1} f(u/m)=m/U\). Moreover \(f(0)=0\) since \(h\ne0\). Thus the conditional posterior is exactly \((U/m)f(u/m)\) with either the uniform or the uniform nonzero harmonic prior. The public algorithm draws from the \(N\)-grid posterior directly. The conditions below identify transcript laws for which its output is exact on the \(p\)-grid. [Original fixed-bin law](fixed-bin-factor-bit-readings.md)

## Sampling the public posterior

Put \(B=N/U\ge1\), and let \(d\) be the circular distance, in integer-grid units, from \(u\) to the rational center \(Nh/U\). Use envelope weight one when \(d\le B\). On each shell \(2^kB<d\le2^{k+1}B\), \(k\ge0\), use weight \(2^{-2k-2}\). Indeed \(|D_U|\le1\), and for \(d>0\) the sine quotient and \(\sin(\pi d/N)\ge2d/N\) give \(|D_U|\le B/(2d)\). The central interval contains at most \(3B\) sites. Each shell contains at most \(4\cdot2^kB\) sites, including endpoints after rounding. The total envelope weight is at most \(5B\), while the total desired weight is \(B\).

Count the sites of each shell by integer endpoint arithmetic, draw a shell proportionally to its count times its envelope weight, and draw a uniform site in its one or two circular intervals. Accept with probability \(f(u/N)\) divided by the envelope weight. Each trial has acceptance probability at least \(1/5\). There are \(O(1+\log U)\) shells. Exact Bernoulli comparisons can use uniformly random bits and successively refined certified intervals. Since a nonzero distance of \(u/N-h/U\) from an integer is at least \(1/(NU)\) and integer arithmetic detects the removable singularity, computing \(b\) bits of the acceptance probability requires polynomial work in \(b+\log N\), including division by the shell weight. At precision \(b\) the probability of an undecided comparison is \(O(2^{-b})\). The posterior draw therefore costs expected polynomial bit work in \(\log N\), uniformly in the requested bin. This adapts the earlier dyadic envelopes for an integer-centered Fejér density and for sampling a bin at a given phase. [Integer-centered Fejér rejection](labeled-fejer-readings-for-semiprimes.md) · [Bins at a given phase](paired-frequency-readings-and-cyclic-masks.md)

## Transfer of adaptive follow-up signs

On a fixed public tape, a policy chooses an integer physical lag \(b_i\) and rational phase offset \(\phi_i\) in turns after each preceding sign. Its next sign has mean \(\cos(2\pi(b_i j/m+\phi_i))\). Choose an integer \(c_i\equiv b_i a^{-1}\pmod N\). On either grid the same mean is \(\cos(2\pi(c_i\theta+\phi_i))\). Given its public posterior draw \(u\), the algorithm uses \(\theta=u/N\) throughout and draws the signs by exact Bernoulli comparisons. A path \(y\) of length \(v\le t\) has likelihood
\[
 L_y(\theta)=2^{-v}\prod_{i=1}^v [1+y_i\cos(2\pi(c_i\theta+\phi_i))] .
\]
Its conditional probability on the \(m\)-grid is \(U\) times the uniform grid average of \(f L_y\). Frequencies in this product have the form \(z+S_e\), where \(|z|\le U-1\) and \(S_e=\sum_i e_i c_i\) for \(e_i\in\{-1,0,1\}\). The grid average selects the multiples of \(m\). Thus the path probabilities coincide whenever \(p\mid z+S_e\) implies \(N\mid z+S_e\) on this support. The converse is automatic.

Write \([s]_{\pm M}\) for a least-absolute residue modulo \(M\), breaking ties either way. The public sufficient condition
\[
 \max_e |[S_e]_{\pm N}|+U-1<P                                      \tag{1}
\]
certifies the implication because a multiple of \(p\) within the resulting interval \((-P,P)\) must be zero. This costs \(O(3^t(t+1))\) operations on the realized path and avoids enumerating the \(2U-1\) possible \(z\). If the policy meets (1) on all paths, its full adaptive transcript has the reference law. Alternatively return the transcript on certified paths and one common failure flag elsewhere. Equality of the unconditional path masses given \(h\) then gives equality for this flagged experiment as well. The flag indicates a failed certificate. The signed-sum method is the existing small-transcript test, here enlarged by the Fourier support of the prescribed observation. [Adaptive signed-path argument](adaptive-shared-phase-binary-transcripts.md)

## The two quarter bins

Suppose \(4\mid U\), \(\alpha=h/U\in\{1/4,3/4\}\), and every follow-up on the path has a phase satisfying \(\phi_i\equiv-c_i\alpha\bmod 1/2\) for the chosen integer lift \(c_i\). The reflection \(\theta\mapsto2\alpha-\theta\equiv1/2-\theta\bmod1\) leaves \(f\) and each path factor unchanged. For odd \(m\) it takes the \(m\)-grid bijectively to the other half of the \(2m\)-grid because \(u/m\) has even numerator modulo \(2m\) and \(1/2-u/m=(m-2u)/(2m)\) has odd numerator. The average of \(fL_y\) on the \(m\)-grid thus equals its average on the \(2m\)-grid. Apply this at both \(m=p,N\). The required implication now concerns multiples of \(2p\) and \(2N\), so the same path proof works with the larger radius
\[
                  \max_e |[S_e]_{\pm 2N}|+U-1<2P.                 \tag{2}
\]
The chosen \(c_i\) must satisfy both the centering condition and (2). Reducing them differently on the enlarged grid can change either test. For example, take \(U=4\lfloor P/5\rfloor\), \(h=U/4\), and one centered reading at relative lag \(c=U\). For sufficiently large \(P\), \(2U-1\) exceeds \(P\) and is less than \(2P\), so (2) certifies this prescribed-bin reading beyond (1). With \(t=O((\log N)^{1/4}(\log\log N)^{3/4})\) the path checks and posterior sampling have quarter-exponent expected cost, assuming the policy and its phase descriptions fit that budget.

The existing terminal comparison first uses lag \(a=2\) and then physical lag \(b=1\) with phase \(-h/(2U)\). Its relative lag is \(2^{-1}\bmod N\), of least absolute size \((N-1)/2\), outside the short path condition at balanced resolving widths. At either quarter bin its phase is an odd eighth-turn, whereas \(-c_i\alpha\) is an integer quarter-turn for every integer \(c_i\), even allowing a half-turn adjustment. The reflection therefore gives no transfer of that terminal sign. [Resolving lag and specified-bin comparison](fixed-bin-factor-bit-readings.md)
