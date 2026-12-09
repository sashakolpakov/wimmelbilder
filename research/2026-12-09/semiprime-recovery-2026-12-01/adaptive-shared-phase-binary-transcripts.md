# Sampling adaptive binary readings of one hidden phase

Let \(N=pq\) for distinct odd primes. The comparison experiment chooses one uniform \(j\bmod p\) and keeps it for all readings. Before reading \(i\), a public policy chooses an integer lag \(d_i\) and a phase \(\phi_i\) from the preceding signs and its public random tape. Its next sign has conditional law
\[
 \Pr(B_i=b\mid j,B_{<i})=\frac{1+b\cos(2\pi d_i j/p+\phi_i)}2,\qquad b=\pm1.
\]
The policy may stop after at most \(t\) readings. Assume the policy is computable within the stated budget and its phases in turns are rationals of polynomial bit length. The public algorithm takes only \(N\) and the policy. It needs neither the named prime nor a draw from its hidden phase. For comparison, the earlier two-bin reading uses two geometric kernels with a common harmonic. [Paired frequency readings](paired-frequency-readings-and-cyclic-masks.md)

## A public draw with a factor exit

Fix the public tape. Simulate the policy using one uniform \(J\bmod N\), replacing \(j/p\) by \(J/N\) in every reading. An unbiased binary fraction compared with successively refined certified cosine intervals supplies each coin in expected polynomial bit work. At precision \(s\), an interval and random prefix of widths \(O(2^{-s})\) leave comparison undecided with probability \(O(2^{-s})\).

On the realized leaf \(b\) of length \(v\), take its actual list of lags and check all \(s=\sum_i e_i d_i\), \(e_i\in\{-1,0,1\}\). Return a proper divisor if one occurs among \(\gcd(s,N)\). Otherwise return \(b\). In particular, \(s=0\bmod N\) passes the check.

To prove the law, fix a single leaf. Its likelihood at a given phase \(\theta\) is the trigonometric polynomial
\[
 L_b(\theta)=\prod_{i=1}^v
 \frac{1+b_i\cos(2\pi d_i\theta+\phi_i)}2 .
\]
All lags and phases are fixed on this path. The signed sums cover its Fourier support, including any frequencies whose terms cancel. Averaging over \(j\bmod m\) keeps precisely the Fourier coefficients indexed by multiples of \(m\). On a passing leaf, \(p\mid s\) if and only if \(N\mid s\) for every tested sum. Thus its unconditional leaf probabilities agree at \(m=p,N\). Summing over passing leaves proves equality of the subprobability laws and of the total factor-exit probabilities for the two experiments with the same screen. The proper divisor returned on a flagged path can differ in distribution between experiments. The equality concerns a single undifferentiated exit flag and the retained transcripts. Averaging the fixed-tape proof permits random policies. Applying the screen only to the realized leaf costs \(3^t\) gcds and never expands the policy tree.

A faster screen splits the lags in two. Form the list of all signed sums on the first side and the list of all **negative** signed sums on the other, both modulo \(N\). Their combined size is at most \(2\cdot3^{\lceil v/2\rceil}\). Remove duplicate residues from their union \(Z\), and form \(F(X)=\prod_{z\in Z}(X-z)\) modulo \(N\). Evaluate \(F'\) at every \(z\). A proper gcd of an evaluation with \(N\) gives a divisor. If the gcd is \(N\), scan the differences \(z-w\) for \(w\ne z\). Their product equals \(F'(z)\), and distinct residues ensure that some difference has a proper gcd. If every evaluation is a unit, every cross-list difference is either zero modulo \(N\) or a unit. All the signed sums therefore pass. This screen can also return a divisor from a same-list difference. The leaf proof applies to its own passing set without modification. A monic product tree and multipoint evaluation take \(\widetilde O(3^{\lceil v/2\rceil})\) ring operations. Only one difference scan is needed. The bit cost includes the policy work and polynomial factors in its input lengths and \(\log N\). [Monic modular collision routine](joint-inversion-frequency-sampler.py)

## How many phases one transcript can distinguish

On a fixed leaf write \(e(x)=\exp(2\pi ix)\). The identity
\[
 L_b(j/p)=\left|2^{-v}\prod_i(1+b_i e^{i\phi_i}e(d_i j/p))\right|^2
         =\left|\sum_{x\in\Lambda_b}c_x e(xj/p)\right|^2
\]
uses ordinary subset sums of the path's lags, reduced modulo \(p\), for \(\Lambda_b\). Let \(K_b=|\Lambda_b|\). Parseval gives \(\sum_{j\bmod p}L_b(j/p)=p\sum_x|c_x|^2\). Cauchy–Schwarz gives \(L_b(j/p)\le K_b\sum_x|c_x|^2\) for each \(j\). Every positive-probability leaf therefore satisfies
\[
 \max_j\Pr(j\mid b)\le K_b/p .
\]
This also bounds the probability of estimating \(j/p\) to circular error strictly below \(1/(2p)\) on that leaf. Choosing among leaves with \(K_b\le K\) preserves the bound \(K/p\) under postselection. With \(j\) uniform among the **nonzero** residues, deleting \(L_b(0)\) from the normalizer instead gives \(\min(1,K_b/(p-K_b))\) for \(K_b<p\). Changing the original uniform experiment to the nonzero prior changes its joint law by at most \(1/p\) in total variation.

For balanced inputs an \(\exp[-O(Q)]\) chance of phase reconstruction on a chosen class of leaves requires its largest \(K_b\) to be at least \(p\exp[-O(Q)]\), where \(Q=(\log N)^{1/4}(\log\log N)^{3/4}\). The direct signed-list sampler costs \(\exp(O(Q))\) at \(t=O(Q)\), when \(K_b\le 2^t\). The posterior estimate applies to this particular reconstruction task. It does not bound the screen's factor exits.

## An exact dyadic milestone

Take fixed lags \(1,2,\ldots,2^{t-1}\) in powers of two, all phases zero, and \(M=2^t\). On the all-plus leaf the subset sums cover \(0,\ldots,M-1\) exactly once. Thus
\[
 P_p(+^t)=\frac{\#\{0\le u,v<M:p\mid u-v\}}{M^2}
          =\frac{p h^2+(2h+1)r}{M^2},
 \qquad M=hp+r,\quad 0\le r<p .
\]
For \(M\le p\) this equals \(1/M\). At the unique power of two with \(p<M<2p\) it equals \((3M-2p)/M^2\). An evaluator with additive error strictly below \(M^{-2}\) at each dyadic scale would recover a factor in polynomially many calls. Try powers of two up to \(2N\), round \((3M-M^2P)/2\) to the nearest integer, and check its gcd with \(N\). Knowledge of \(p\) conversely evaluates these all-plus probabilities by integer division. This precision requirement concerns probability evaluation. A single draw of the rare all-plus leaf provides no such accuracy.

## Finite checks

I enumerated all 68 leaves across five adaptive cases \((N,p,t)=(15,3,2),(21,7,4),(35,5,4),(35,7,4),(77,11,4)\). For each leaf I averaged its likelihood directly over each frequency grid by reducing integer Laurent polynomials modulo \(\Phi_{4N}\), using quadrature phases that were integer multiples of \(\pi/2\). Each tree summed to one on each grid. The two unscreened likelihoods differed on 34 leaves. Each screen retained 16 leaves across these cases, with exact agreement on each retained leaf. Direct expansion of the subset amplitudes verified the posterior's Cauchy–Schwarz gap as \(\sum_{x<y}|c_x e(xj/p)-c_y e(yj/p)|^2\) at all 492 leaf/grid pairs, and checked the nonzero-prior normalizer on all 40 leaves with \(K_b<p\). As a separate check, the lags \((1,2,0,0)\) at \(N=35\) passed the signed-sum screen while the split-union derivative found 5. Duplicate residues alone passed the derivative screen. Direct cyclotomic averages also agreed with the dyadic formula for all 25 combinations \(p\in\{3,5,7,11,13\}\), \(1\le t\le5\).
