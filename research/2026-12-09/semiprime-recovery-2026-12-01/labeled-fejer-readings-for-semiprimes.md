# Which labeled, smoothed readings would recover a semiprime factor?

Let \(N=pq\) for distinct odd primes \(p<q\). A useful experiment has two steps. First draw an integer uniformly modulo the odd input, square it modulo that input, and consider the Fourier power of this distribution smoothed with a known kernel. Then ask for the smoothed intensity at labeled positions. On balanced inputs \(q<2p\), a single public smoothing bandwidth suffices. On arbitrary semiprimes one can try logarithmically many bandwidths. At the right bandwidth the required accuracy is a fixed mean error **after scaling the density by \(N\)**. Given this access, the rest of the algorithm takes polynomial work in \(\log N\) per batch. Constructing the arithmetic intensity readings within quarter-exponent work is open.

## When a factor becomes visible

Use \(e_N(u)=e^{2\pi i u/N}\). The normalized power of the square source, including zero frequency, is
\[
 \mu(k)=\gcd(k,N)/T,\qquad T=(2p-1)(2q-1).
\]
The identity follows by summing the squared complete quadratic Gauss sum. Define the Fejér kernel with mean one and the smoothed probability by
\[
 F_A(k)=A^{-1}\left|\sum_{r=0}^{A-1}e_N(rk)\right|^2,\qquad
 \nu_A(k)=N^{-1}\sum_j\mu(j)F_A(k-j).
\]
For \(A<N/2\) its multiplier on centered frequencies is \(w_A(t)=(1-|t|/A)_+\). The characteristic function of \(\mu\) is
\[
 M(t)=a+b_p{\bf1}_{p\mid t}+b_q{\bf1}_{q\mid t}
                       + (N/T){\bf1}_{N\mid t},\quad
 (a,b_p,b_q)=T^{-1}(\varphi(N),p(q-1),q(p-1)).
\]
Indeed \(\gcd(k,N)=(1+(p-1){\bf1}_{p\mid k})(1+(q-1){\bf1}_{q\mid k})\); summing each progression gives the displayed coefficients, with \(M(0)=1\). Thus the normalized Fourier coefficients of \(N\nu_A\) are \(w_A(t)M(t)\). [Complete Gauss calculation and coarse address decoder](coarse-unsigned-square-power-and-common-divisors.md)

If \(A\le p\), the entire smoothed law is \(aF_A/N+(1-a)/N\). A public simulator replaces \(a\) by \(1/4\), incurring at most \((2p+2q-3)/(4T)=O(1/p)\) in total variation. It can sample \(F_A/N\) in expected polynomial work in \(\log N\): for circular distance \(l\) from zero the kernel is at most \(\min(A,N^2/(4A l^2))\) for \(l>0\), and equals \(A\) at zero. Use constant dyadic upper bounds on each distance shell, assigning the shell its size times that bound. The summed envelope divided by \(N\) is \(O(1)\) by geometric summation on either side of \(l=N/A\). The proposal, shell weights, and random-bit acceptance comparisons can all be computed to any required precision in polynomial expected work. This easy regime applies when the smaller prime grows.

At \(A>p\) there is an extra coefficient at \(t=p\) of magnitude \(b_p(1-p/A)\) relative to the exact-\(a\) simulator. If \(p<A\le\min(q,2p)\), the excess has just the two frequencies \(\pm p\). At \(A\ge2p\), with \(A<N/2\), even the simulator with the public weight \(1/4\) differs in total variation by at least \(7/144\): apply the real cosine of frequency \(p\) and use
\[
 \tfrac12 (1-p/A)\left((q-1)/(2q-1)-1/4\right)
 \ \ge\ (2q-3)/(16(2q-1)).
\]
This gives a quantitative change of regime. It does not give the worker the frequency \(p\).

## A bounded reading at the useful bandwidth

Take \(2p\le A\le4p\), \(A<N/2\), and subtract the known central peak by setting \(h(k)=N\nu_A(k)-F_A(k)/4\). There is a uniform bound \(|h(k)|\le 17\). The coefficient error \(|a-1/4|\le1/p\) multiplies \(F_A\le A\). The constant term \(1-a\) has magnitude at most one. The two families of nonzero multiples of \(p,q\) with \(|t|<A\) contribute at most twelve terms, each of magnitude at most one. Moreover
\[
 \widehat h(p)=(1-p/A)\left(\frac{q-1}{2q-1}-\frac14\right)
 \ \ge\ 3/40,\qquad
 \widehat h(t)=N^{-1}\sum_k h(k)e_N(-kt).
\]
All quantities subtracted or used as thresholds by the worker are public. For \(q<2p\), choose \(A=2\lceil\sqrt N\rceil\); this is in the stated range for sufficiently large \(p\). In general try the powers of two, one of which lies in \([2p,4p)\); finitely many small factors can be tried directly. Perfect squares are detected by integer square root.

One sufficient interface returns a real reading at a requested label \(x\). Subtract \(F_A(x)/4\) if it reports \(N\nu_A(x)\), and clip to \([-32,32]\). Let \(f(x)\) be the mean clipped output with a fresh independent call. On the favorable bandwidth require
\[
                  \mathbb E_{x\ {\rm unif}}|f(x)-h(x)|\le 1/100 .
\]
Only a fixed mean function and independent random tapes are required. Large individual reading errors and a small exceptional set of labels are allowed. The worker may choose correlated pairs of query labels. If work on uniform labels has a known upper bound \(W\) in expectation, cap each call at \(10^5 W\) and use zero as the post-subtraction clipped reading on a timeout. The mean error rises by at most \(64/10^5\). Reserve another \(1/2000\) for public numerical errors. Then \(|\widehat f(p)|>1/16\) for the effective oracle, because each Fourier coefficient changes by at most the mean absolute error. An error guarantee on the unscaled probability \(\nu_A(x)\) must include the factor \(1/N\) to imply this interface.

## Locating the frequency from labeled pairs

For an interval \(I\subset\{0,\ldots,N-1\}\) put \(D_I(s)=\sum_{t\in I} e_N(ts)\). Orthogonality gives
\[
 \sum_{t\in I}|\widehat f(t)|^2
 = \mathbb E_{x,s\ {\rm unif}} f(x+s)\overline{f(x)}\,\overline{D_I(s)} .
\]
Complex conjugation has no effect on the real readings. At the same label call the randomized oracle twice with fresh coins. For \(s\ne0\), put \(\ell=\min(s,N-s)\). The geometric sum satisfies \(|D_I(s)|\le N/(2\ell)\). Use the integer envelope \(b(0)=N\) and \(b(s)=2^{\lceil\log_2 N\rceil-j}\) on \(2^j\le\ell<2^{j+1}\). The mean \(Z=N^{-1}\sum_s b(s)\) is \(O(\log N)\). The exact distribution proportional to \(b(s)\) is cheap to sample from its dyadic shells.

Draw that lag \(s\) and a uniform \(x\); combine the two fresh readings with the weight \(Z\overline{D_I(s)}/b(s)\). The real part is an unbiased estimator of the interval energy bounded by \(32^2 Z\) in magnitude. Both query labels are uniformly distributed even for an adaptively chosen interval, so a uniform-label expected work bound suffices on each call. Evaluate geometric sums by repeated doubling in \(O(\log N)\) operations using \(O(\log N+\log(1/\epsilon))\) bits of precision for any fixed desired final error \(\epsilon\). Reserve a fixed fraction of the energy tolerance for this rounding.

With \(\eta=1/16\), bisection of the frequency range recovers every coefficient of magnitude at least \(\eta\). Estimate the energy of each child interval to error at most \(\eta^2/4\), retaining it when the estimate exceeds \(\eta^2/2\). Whenever estimates meet tolerance, the child containing \(p\) survives; each retained child accounts for at least \(\eta^2/4\) of the total energy, which is at most \(32^2\) by Parseval. Cap the list at \(\lceil4\cdot32^2/\eta^2\rceil\) intervals per level and abandon overflowing runs. Hoeffding's inequality with a union bound over the capped number of tests gives success at least \(3/4\) using polynomially many readings in \(\log N\). Verify gcds of the recovered indices. Truncate all runs on the other bandwidths at the same public resource limits and restart with fresh coins if necessary. The resulting expected cost is \((1+W)\operatorname{poly}(\log N)\) for this semiprime problem. This is an application of learning significant Fourier coefficients with queries; the arithmetic part is the explicit bounded signal and its heavy coefficient. [Akavia, §3.2.1](https://people.csail.mit.edu/akavia/AkaviaPhDThesis.pdf#page=52) · [Earlier modulated Fourier reduction for a different predicate](../round93_modulated_fourier.md)

The inputs to one energy estimate are labeled readings at \(x\) and \(x+s\). Passive independent draws from the smoothed distribution do not implement these two evaluations by the argument above. Conversely, merely drawing spatial square residues does not produce either type of Fourier reading. For example, draw two independent residues \(u,v\) and use \(uv\bmod N\) to sample the difference of two squares. For \(N=pq,\ q<2p\) each residue has probability at most \(T/N^2<4/N\), by the local product counts at zero and a unit. The event that its centered value has \(|uv\bmod N|<A\), as required by the elementary finite-band expansion, then has probability at most \(8A/N\). At the useful bandwidth this direct proposal sees even one retained term only once in order \(\sqrt N\) attempts. This prices that proposal. Producing a sufficiently accurate labeled reading cheaply remains the open acquisition step.

## An unnormalized labeled reading for the whole recursion

One can pose a related experiment without knowing the total Fourier power or how many primes divide the input. For any odd composite \(N\), draw independent uniform \(U,V\bmod N\), and let \(t\) be the centered representative of \(UV\bmod N\). The same \(t\) distribution comes from the difference of two independent squares. Consider the real reading
\[
 X_A(k)=N\,\mathbb E\left[{\bf1}_{0<|t|<A}(1-|t|/A)\cos(2\pi kt/N)\right].
\]
The public gain \(N\) is part of this specification. Removing the observed \(t=0\) gives \(X_A=(T(N)/N)(N\nu_A-1)\), where \(\nu_A\) is defined from the unsigned square power for this \(N\). Access to the raw reading is a separate assumption. One sufficient precision guarantee is \(\mathbb E_{k,\mathrm{coins}}|Y(k)-X_A(k)|\le 1/100\) at a favorable bandwidth for uniform labels \(k\). An unbiased individual value with arbitrarily large variance does not meet that guarantee.

Set \(E=\varphi(N)/N\) for the analysis. At any nonzero centered \(t\) the coefficient before tapering is
\[
 \rho(t)=N\Pr(UV=t)=\sum_{m\mid (N,t)}m\varphi(N/m)/N .
\]
Indeed there are \(\varphi(N/m)\) choices with \(\gcd(U,N)=m\), followed by \(m\) choices of \(V\) exactly when \(m\mid t\). For \(|t|<p\), where \(p\) is the least prime divisor, the common coefficient is \(E\). Thus \(X_A=E(F_A-1)\) for \(A\le p\). Uniform coprimality trials estimate \(E\) to fixed accuracy in bounded expected work, and \(\mathbb E_k|F_A(k)-1|\le2\). This obtains a mean-accurate reading strictly in the range without a factor harmonic.

Remove the primes up to seven directly. At \(2p\le A\le4p\), \(A<N/2\) and \(p^2>4p\). A proper divisor \(m>1\) of \(N\) occurring at \(0<|t|<A\) must be a prime. For each such prime there are at most six nonzero signed multiples in the aperture. The term \(m\varphi(N/m)/N=\varphi(N/m)/(N/m)\) lies between \(E\) and one, also when \(m^2\mid N\). The residual
\[
        H(k)=X_A(k)-E(F_A(k)-1)
\]
therefore has \(\|H\|_\infty\le6n\) for \(n=\lceil\log_2 N\rceil\), and \(\widehat H(p)\ge E/2\).

An unknown \(E\) can be handled at constant accuracy without fitting a tall central peak. First take 64 independent uniform gcd probes. If \(E<15/16\), each probe gives a proper divisor with probability \(1-E-1/N\ge1/32\), so this part of a round succeeds with probability greater than \(3/4\). On inputs with \(E\ge15/16\), use the public subtraction \(F_A-1\). Clip \(Y(k)-(F_A(k)-1)\) to \([-8n,8n]\). The mean absolute difference of this clipped value from \(H(k)\), averaged over labels and tapes, is at most
\[
       1/100 + (1-E)\mathbb E|F_A-1|\le 1/100+1/8 .
\]
The projection is contractive since \(H\) lies inside the clipping interval. Thus the real part of the Fourier coefficient at \(p\) of the mean reading is at least \(15/32-1/8-1/100>1/4\). The paired estimator above applies with clipping bound \(8n\) and threshold \(1/4\), still polynomial overhead. An expected uniform-label cost bound \(W\) can be charged by capping at \(10^5 n W\) per reading and returning zero after subtraction on timeouts. This changes the average by at most \(16/10^5\); public numerical errors of \(1/1000\) also fit the margin. Try the public dyadic apertures, cap each trial, verify all divisors, and repeat independent rounds as necessary. Strip even factors, use polynomial-time primality testing, and recurse on both verified factors. This covers repetitions of primes and requires at most \(O(\log N)\) splits. A uniform quarter-exponent implementation of the specified readings on the favorable apertures would suffice for full integer factorization.

Integrating out one random input gives a concrete price check. For fixed \(U\) and \(g=\gcd(U,N)\), every multiple of \(g\) occurs equally often as \(UV\), and the exact conditional reading is
\[
       g\sum_{0<|jg|<A}(1-|jg|/A)e_N(kjg).
\]
A linearly weighted geometric sum evaluates this in polynomial precision cost. Every unit row gives exactly \(F_A(k)-1\); \(g=N\) gives zero. All other rows already give a factor. For a balanced squarefree semiprime, \(M\) fresh rows see any proper row with probability at most \(M(p+q-2)/N\), even if all possible \(V\) are processed for each row. This explains the gap between an exact raw expectation and the clipped mean required by the frequency search. Other methods of producing the labeled readings remain open.
