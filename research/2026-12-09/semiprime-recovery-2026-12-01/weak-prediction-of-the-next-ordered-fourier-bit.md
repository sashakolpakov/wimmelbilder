# Weak prediction of one ordered Fourier bit would suffice

Let \(N=pq\) with distinct odd primes, and let \(p\) be the named period. The normalized ideal Fourier law gives the ordinary angle \(j/p\) with \(j\) uniform in \(1,\ldots,p-1\). This is the ordered angle on the original \(N\)-grid. If starting with odd \(j\) only, a fair internal replacement of the harmonic \(qj\) by \(N-qj\), followed by forgetting the coin, gives the full law. No sampler of that harmonic is assumed. [Arithmetic reference signal](fixed-bin-factor-bit-readings.md#an-exact-arithmetic-signal)

Choose the unique power of two \(W\) with \(p<W<2p\). The program can try all dyadic widths. The coarse bin and the bit selecting its next half are
\[
       Y=\lfloor Wj/p\rfloor,\qquad b=\lfloor 2Wj/p\rfloor-2Y .
\]
A proposed predictor takes the public \(N,W\), the naming descriptor when used, and a **requested** \(Y\). Give its randomized answer as a score in \([-1,1]\) with mean \(g(Y)\), where \(+1\) predicts the lower half and \(-1\) the upper half. Suppose that on the good width, with a fixed descriptor,
\[
       \mathbb E_{j=1}^{p-1}\big[g(\lfloor Wj/p\rfloor)(-1)^b\big]\ge 2\gamma,
       \qquad 0<\gamma\le1/2 .                                             \tag{1}
\]
For a sign-valued answer this is success probability at least \(1/2+\gamma\) on a uniform occupied bin. There is no accuracy premise on any empty bin. Calls must support correlated query locations with independent fresh answer randomness. Random training examples alone do not provide this interface.

Given such a predictor, a classical randomized decoder finds a verified proper factor using \(\operatorname{poly}(\log N,1/\gamma)\) calls and additional bit work. A uniform known upper bound \(C\) on *mean work on the occupied bins* suffices for expected total cost \((1+C)\operatorname{poly}(\log N,1/\gamma)\), using time caps on every queried address and width. In particular \(\gamma^{-1},C\le\exp(O(Q_N))\) would preserve the quarter exponent, \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\). This is a semiprime reduction. It supplies no predictor or cost guarantee on other composite input types.

## Occupancy, the hidden frequency, and its small multiples

For \(0<Y<W\) write \(r=[-pY]_W\). Since \(W>p\), the coarse bin is occupied exactly if \(1\le r<p\). Its unique numerator is \(j=(pY+r)/W\) and its next bit is \(\lfloor2r/p\rfloor\). In fact for any positive integer \(J\) the refined bin is \(JY+\lfloor Jr/p\rfloor\). The zero bin is empty. Each of the \(p-1\) occupied labels is equally likely.

Let \(m=(p-1)/2\). On \(\mathbb Z/W\) use the function \(\phi\) equal to \(+1\) on \(1,\ldots,m\), to \(-1\) on \(m+1,\ldots,2m\), and to zero elsewhere. Then (1) implies
\[
  \mathbb E_{Y\bmod W}g(Y)\phi([-pY]_W)
         \ge 2\gamma (p-1)/W\ \ge\ \gamma .
\]
The accuracy hypothesis is exactly on the desired harmonic law. Multiplication by the unit \(-p\) permutes all residues, and zero extension removes the empty-bin contribution regardless of the score there.

Normalize Fourier coefficients by \(1/W\). The two equal intervals give \(\widehat\phi(0)=0\) and \(|\widehat\phi(k)|\le 1/\|k\|_W\) for nonzero \(k\), by the two geometric sums. Here \(\|k\|_W\) is distance to the nearest multiple of \(W\). Set \(K=\lceil 8/\gamma^2\rceil\). The total squared Fourier mass for \(\|k\|_W>K\) is at most \(2/K\). Cauchy–Schwarz and \(\|g\|_2\le1\) bound the corresponding correlation by \(\gamma/2\). On the remaining modes, the sum of the coefficient magnitudes is at most \(2(1+\log K)\). Thus at least one signed integer \(k\), \(0<|k|\le\min(K,W/2)\), satisfies
\[
        |\widehat g(-pk\bmod W)|\ \ge\ \gamma/[4(1+\log K)] .
\]
The Nyquist index is counted once. The program never needs to know \(k\), the values of \(\phi\), or which bins are empty.

## Locating and verifying the factor

Use the existing cyclic interval-energy search on the requested-address oracle. For completeness the energy of a frequency interval \(I\) is the expectation of \(g(x+s)\overline{g(x)}\overline{\sum_{h\in I}e^{2\pi ihs/W}}\) at independent uniform \(x,s\). Weight sampling \(s\) by the dyadic envelope for the geometric sum gives an unbiased estimator of magnitude \(O(1+\log W)\). Both query addresses are individually uniform, including at adaptive stages when fresh \(x\) is used; independence of the two answer tapes is required even when \(s=0\). Energy bisection finds all coefficients above a supplied magnitude \(\eta\) with probability at least \(3/4\) in \(\operatorname{poly}(\log W,1/\eta)\) calls. Parseval caps the number of retained intervals at \(O(1/\eta^2)\). Binary numerical precision polynomial in \(\log W+\log(1/\eta)\) suffices. This is the earlier significant-Fourier-coefficient routine with a variable threshold. [Interval-energy proof and query costs](labeled-fejer-readings-for-semiprimes.md#locating-the-frequency-from-labeled-pairs)

If only the occupied-bin mean cost \(C\) is controlled, terminate each call after \(\lceil 8(1+C)/\gamma\rceil\) steps and give a neutral score on timeout. The occupied-distribution loss in (1) is at most \(\gamma/8\) by Markov's inequality. Using \(\gamma/2\) in place of \(\gamma\) in the preceding thresholds leaves slack. All other widths are bounded by the same caps. This argument presumes a known resource bound for the attempted oracle, or a schedule that tries bounds including a valid one.

For each listed frequency \(\nu\) and \(1\le |k|\le\min(K,W/2)\), solve \(k x=-\nu\bmod W\). A divisible right side gives at most \(\gcd(k,W)\le K\) residues. Test their ordinary representatives by gcd with \(N\). On the good run one representative equals \(p\), since \(p<W\). Fresh repetitions and verified outputs give the expected bound, with \(O(\log N)\) tested widths. If an independently repeated naming procedure selects a good descriptor with probability bounded below, include that inverse probability in the cost. No factor-ratio test is needed to run the schedule.

## Coverage of a fixed linear family of readings

There is also a bound for an entire subspace of scores, including an input-dependent choice of coefficients. Fix the dyadic width \(W\) and a complex \(d\)-dimensional subspace \(V\) of functions of the coarse address. Keep the subspace fixed as the input varies. At most
\[
             O\big(d(1+\log W)^2/\gamma^2\big)                             \tag{2}
\]
odd primes in \(W/2<p<W\) admit *any* bounded \(g\in V\) satisfying (1). This is a count of possible periods for this specific readout. The basis functions themselves may have arbitrary Fourier spectra.

For the proof write \(\Phi_p(Y)=\phi_p([-pY]_W)\), making the two interval lengths in \(\phi_p\) depend explicitly on \(p\). For any one vector \(v\), Parseval and the triangle inequality in the Euclidean norm indexed by candidate \(p\)'s give
\[
 \left(\sum_p|\langle v,\Phi_p\rangle|^2\right)^{1/2}
 \le \sum_{k\ne0}\frac{1}{\|k\|_W}
             \left(\sum_p|\widehat v(-kp)|^2\right)^{1/2}
 \le \|v\|_2\sum_{k\ne0}\frac{\sqrt{\gcd(k,W)}}{\|k\|_W}.
\]
The map \(p\mapsto-kp\bmod W\) has multiplicity at most \(\gcd(k,W)\) on distinct integer representatives. Here function norms and inner products use uniform probability on the \(W\)-grid. To bound the last sum, write positive representatives up to \(W/2\) as \(k=2^a h\) with \(h\) odd and count both signs. Their contribution is bounded by \(2\sum_{a\ge0}2^{-a/2}(1+\log W)=O(1+\log W)\). For an orthonormal basis of \(V\), sum the squared inequality to obtain \(\sum_p\|\operatorname{proj}_V\Phi_p\|_2^2=O(d(1+\log W)^2)\). Any \(g\) satisfying (1) has norm at most one and inner product of magnitude at least \(\gamma\), so each such period consumes at least \(\gamma^2\) in that sum. This proves (2).

For balanced semiprimes and \(d,\gamma^{-1}=\exp(O(Q_N))\), this covers only \(W^{o(1)}\) periods per width. There are order \(W/\log W\) primes in the band, and each sufficiently large one can be the smaller prime of a balanced semiprime. Choosing coefficients after seeing \(N\) does not enlarge this coverage bound for a fixed \(V\). A nonlinear transformation of readings may leave \(V\), and a space whose basis changes with \(N\) is outside (2).

## Two public predictors tested against the requirement

If \(g\) depends only on \(Y\bmod H\) for a dyadic divisor \(H\mid W\), the occupied-bin correlation has absolute value at most \(H/(p-1)\). In the \(r\)-coordinate the score is still \(H\)-periodic. Each signed interval has length \(m\), so their complete \(H\)-periods cancel. The residual intervals on the \(H\)-cycle are adjacent arcs of length \(m\bmod H\); their symmetric difference has at most \(H\) points. In particular, any function of just a quarter-scale number of low residues gives negligible advantage on balanced inputs.

For balanced \(p,q\), an affine Jacobi-symbol score \(g(Y)=(\frac{aY+b_0}{N})\), \(\gcd(a,N)=1\), has occupied-bin correlation at most \(N^{-1/24+o(1)}\). This bound also holds in absolute value after multiplying by a fixed linear phase. Indeed the Jacobi character is primitive modulo the squarefree product of the two primes. After pulling out the constant character of \(a\), each Fourier coefficient is a length-\(W\) character sum on a translated integer interval with a real linear twist. Kerr's Theorem 2 with two prime factors, linear degree \(d=1\), \(D=1\) in that theorem and moment parameter \(r=4\), gives the unnormalized bound \(W^{3/4}N^{1/12+o(1)}\). Its length condition \(W\le N^{7/12}\) holds since \(W\asymp\sqrt N\), and the degree-one mean value condition holds already at order one. Divide by \(W\) and apply \(\sum_k|\widehat\phi(k)|=O(\log W)\); conversion from the uniform circle to occupied bins costs \(W/(p-1)=O(1)\). This evaluates one concrete predictor family. Nonlinear scores and other arithmetic observations have separate correlations. [Kerr, Theorem 2](https://arxiv.org/pdf/1410.3587#page=7)

This target differs from the earlier noisy signs produced by finite Fourier windows. Here the next bit is deterministic conditional on occupancy, but the algorithm would need only a weak correlation averaged over occupied labels. An error in the absolute probability of an unconditioned fine bin, or the ability to simulate random affine-mask bits, does not establish (1).
