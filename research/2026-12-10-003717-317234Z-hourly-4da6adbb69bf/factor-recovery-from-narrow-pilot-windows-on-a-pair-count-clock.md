# Factor recovery from narrow pilot windows on a pair-count clock

Let \(n=pq\), where \(p<q\le Rp\) are distinct odd primes with fixed known \(R\). Put \(R_0=\lceil R\rceil,\ G=\lceil n^{1/4}\rceil,\ s=\lceil\sqrt n\rceil\), and take an even \(M\asymp G^3\) with fixed known scale bounds. Use the physical pair-count clock: \(B\) is uniform among \(1,p-1,q-1,(p-1)(q-1)\); conditional on the integer pilot horizon \(T\), \(D=1+\operatorname{Bin}(T,B^{-2})\). The clock counts paired successes independently of the subsequent waiting trajectory on this same grid. For \(K=5^{16}(16nM(4(2M^2+1)+1))^8\), let \(X_0,X_1\) be its half-period bits at quotas \(K,K+D\), including the actual deadlines \(Ks,(K+D)s\). Only the agreement of these two bits will be used. [Full clock and physical bits](a-pair-count-clock-for-critical-shared-menon-gaps.md)

**Theorem.** Suppose the source draws fresh agreement bits with \(T\) uniform on a caller-selected integer interval in \([M^2,2M^2)\). It suffices that, for any requested integer \(t\) in the range used below, the source can use a known interval containing \(t\) of length at most
\[
                      W_0=10^{-8} M\sqrt{n/R_0}.
\]
The intervals can be the cells of one fixed public partition with efficiently located endpoints. Singletons also suffice. There is a verified factoring algorithm using \(O_R(\log(2n))\) addresses and \(O_R(\log(2n)\log\log(3n))\) expected source draws, with polynomial expected additional bit work in \(\log(2n)\). The sampling bound has a large absolute constant from damping at these pilot horizons. A source of conditional observations is an input to the theorem.

## The displacement left by the uniform anchor

First test \(s,s+1\) for a proper divisor and handle a bounded initial range directly. Set \(B=p-1\) for the smaller stochastic role. With a uniform residue at the anchor and no deadline, write \(f=2\mathbf1_{[0,M/2)}-1\) for the grid half-sign and \(w_h=|\widehat f(h)|^2\). These weights sum to one. Only odd centered \(h\) contribute, with \(w_1=4/(M^2\sin^2(\pi/M))\). For \(\vartheta_h=2\pi h/M\) let
\[
 \phi_h=\frac{\exp(i\vartheta_h)}{B-(B-1)\exp(i\vartheta_h)},\qquad
 \zeta_h=1+\frac{\phi_h-1}{B^2}.
\]
The elapsed time uses \(D\) fresh positive geometric waits of mean \(B\). Averaging first over these waits, then the binomial quota, gives \(\mathbb E(\phi_h^D\mid T)=\phi_h\zeta_h^T\). The uniform anchor pairs opposite Fourier frequencies, so the ideal sign-product mean at fixed \(T\) is
\[
                    C(T)=\sum_{h\ {\rm odd}}w_h\,\Re(\phi_h\zeta_h^T).
\]
This is a signed displacement measurement even though neither time is revealed.

Write \(v=T/M^2\), \(\omega=2\pi/(BM)\), and \(A(t)=2w_1 e^{-4\pi^2 t/M^2}\). The following estimate is uniform for \(1\le v\le2\):
\[
       \left|\frac{C(T)}{A(T)}-\cos(\omega T)\right|
              \le O_R(G^{-1})+4e^{-32\pi^2 v}.                          \tag{1}
\]
Indeed for fixed \(h=1,3\) the first three geometric moments, with the third \(O(B^3)\), give
\[
 \phi_h=1+i B\vartheta_h-\tfrac12 B(2B-1)\vartheta_h^2+O(B^3|\vartheta_h|^3),
 \quad
 \log\zeta_h=i\vartheta_h/B-
       (1-1/(2B)-1/(2B^2))\vartheta_h^2+O(B|\vartheta_h|^3).
\]
The logarithm is the branch near one. Multiplication by \(T\le2M^2\) makes the cubic error \(O_R(B/M)=O_R(G^{-1})\). The correction to the real quadratic exponent is \(O(1/B)\), and \(\phi_1=1+O_R(G^{-1})\). For the other harmonics the exact identity
\[
 |\zeta_h|^2=1-
 \frac{2(2-1/B-1/B^2)(1-\cos\vartheta_h)}
      {1+2B(B-1)(1-\cos\vartheta_h)}
\]
is decreasing in \(|h|\) on the centered grid. Thus their entire absolute contribution is bounded by \(|\zeta_3|^T\), using \(|\phi_h|\le1\). The expansion at \(h=3\) bounds this by \(e^{-36\pi^2 v}(1+O_R(G^{-1}))\); dividing by \(A(T)\) proves (1). The elementary moment and Taylor bounds give effective constants throughout.

For a pilot cell \(I\) containing \(t\), \(|A(T)/A(t)-1|=O(W_0/M^2)\) and \(|\omega(T-t)|\le 4\pi\cdot10^{-8}\) for large \(n\), since \(B\ge\sqrt{n/R_0}/2\). Thus (1) also controls the cell average divided by \(A(t)\).

To recover it from the full mixture, record \(+1\) on agreement and \(-1\) otherwise. The size-one contribution conditional on its role is the exact average of \(f(1+T\bmod M)\) over \(I\), since \(M\mid K\), both deadlines hold, and \(D=1+T\). Count whole periods and the remainder directly. On either large grid the product is \(+1\) except with probability \(O(n/K)\), uniformly in \(T\). On the smaller grid the cropped-anchor coupling changes the mean by \(O((n+(2M^2+1)s)/K+M/\sqrt K)\), also uniformly in the pilot. Multiply the physical sign mean by four and subtract the known size-one average and two. This leaves the smaller ideal mean up to these errors. [Cropped anchor and the two larger roles](periodic-lag-labels-for-two-menon-hitting-times.md#a-uniform-anchor-and-its-physical-correction)

Keep all requested addresses in \(M^2\le t\le1.01M^2\), so \(A(t)\ge A_{\min}=2w_1e^{-4.04\pi^2}\). Estimate each physical mean to \(10^{-7}A_{\min}\) by independent sign draws and use enough numerical precision to make the error in the normalized arithmetic below \(10^{-6}\). For sufficiently large \(n\), on the event that the estimates succeed, the resulting \(g(t)\) obeys
\[
                         |g(t)-\cos(\omega t)|\le10^{-5} .                \tag{2}
\]
Hoeffding's inequality and a union bound price simultaneous success probability \(9/10\) at \(N\) requested sites in \(O((10^{-7} A_{\min})^{-2}\log(2N))\) draws per site. At \(t=M^2\) the leading physical amplitude \(A(t)/4\) approaches \((2/\pi^2)e^{-4\pi^2}\), about \(1.45\cdot10^{-18}\). Polynomial dependence on the input length thus coexists with a substantial sampling cost for this estimator.

## Recovering the frequency from a logarithmic list of sites

Set \(b_-=\max(2,\lfloor\sqrt{n/R_0}/2\rfloor)\). Try the powers of two \(u\) in \([b_- M/8,sM/4]\); there are \(O_R(1)\) and at least one lies in \([BM/8,BM/4]\). For that offset \(\sin(\omega u)\ge1/\sqrt2\). At each required center \(t\), use \(g(t)\) for the cosine. The difference \(g(t-u)-g(t+u)\) estimates \(2\sin(\omega t)\sin(\omega u)\) to \(2\cdot10^{-5}\), orienting the sine except when \(|\sin(\omega t)|\le 2\cdot10^{-5}\). Apply \(\arccos\) to the clipped cosine, then use the indicated sign; either sign suffices in the exceptional range. The circular angular error is below \(0.01\), allowing numerical rounding. In fact two angles in \([0,\pi]\) whose cosines differ by \(\epsilon\) differ by at most \(\pi\sqrt{\epsilon/2}\); a wrong orientation here adds at most \(2\arcsin(2\cdot10^{-5})\).

Take \(t_0=M^2+\lfloor M^2/256\rfloor\) and \(m=\lfloor\log_2(M^2/256)\rfloor\). Use the centers \(t_0\) and \(t_0+2^j,\ 0\le j\le m\), including their offset sites \(t\pm u\). All lie in the stated range for large \(n\), because \(sM=o(M^2)\). Subtract the anchor phase estimate at \(t_0\) to obtain \(2^j\omega\bmod 2\pi\) with circular error below \(0.02\). Start at the principal representative for \(j=0\), and take each subsequent representative nearest twice the preceding one. At the good offset these lifts stay on the correct branch since \(3(0.02)<\pi\). This procedure does not search through the possible period counts at \(t_0\).

At \(j=m\), divide the final representative by \(2\pi 2^m\) and clip to \([1/(sM),1/(b_-M)]\). At the good offset the resulting estimate of \(z=1/(BM)\) has error at most \(1/2^m\), with rounding. Inverting \(B=1/(Mz)\) costs at most \(s^2M\) times this error. Thus \(p=B+1\) is in a written interval of radius \(2+s^2M/2^m=O_R(G)\). Intersect with the public range, invert to \(q=n/p\), and cover its interval by \(O_R(1)\) complete larger-divisor searches of radius \(\lfloor n^{1/4}/32\rfloor\). These list all divisors at least \(\sqrt n\) in the given intervals in polynomial bit work. Use outward-rounded endpoints and verify every result by division. On a wrong offset or inaccurate batch the ranges and list counts stay capped by the same rules. Repeat independently if no factor was verified. This gives bounded mean attempts, and \(O(\log(2n))\) bits of working precision suffice for the inverse intervals and phase lifting. [Phase lifting and complete larger-divisor windows](unwrapping-a-central-menon-phase-to-locate-the-larger-prime.md#a-capped-larger-divisor-search-at-each-stage)

The pilot must be selectable for this cost. Drawing the unconditional public \(T\) repeatedly to enter a chosen cell of \(W\) integers would itself take \(M^2/W\) trials on average, even if \(T\) is disclosed. At \(W\asymp BM\) this is \(\asymp_R G\). The unmarked pair-clock construction supplies prescribed cells at the wider scale \(W\ge sM G^\delta\) for fixed \(\delta>0\); the theorem uses a finer scale. [Unconditional sampler on wide pilot bins](one-hidden-rank-mark-on-the-critical-pair-count-clock.md#revealing-a-bin-of-the-pilot-horizon)

## Three consequences for the observation and query costs

**Changing only the observation period.** Keep the same pilot range \([M^2,2M^2)\), grid, quota and deadlines, and measure the two half-period bits at \(M'=4M\). This gives a larger first harmonic. Use \(M'\) in \(\phi,\zeta,w_1,\omega,A\) and in the orientation offsets, while keeping the original centers, aperture and pilot widths. Here \(M'\mid K\). The expansion leading to (1) now has \(v'=T/(M')^2\in[1/16,1/8)\). It gives the same \(O_R(G^{-1})\) error with normalized tail at most \(4e^{-32\pi^2/16}<1.1\cdot10^{-8}\) for large inputs, by the same monotone bound at \(h=3\). The leading physical amplitude at \(t=M^2\) approaches \((2/\pi^2)e^{-\pi^2/4}\), about **0.0172**. Inversion of the final frequency now costs at most \(s^2 M'\) times its error, so the prime interval still has radius \(O_R(G)\).

For example, in this experiment absolute normalized cosine error \(1/100\) suffices. The unsigned angular error is at most \(\pi\sqrt{0.01/2}<0.223\); the side difference has the correct orientation unless \(|\sin(\omega t)|\le0.02\), where reversing it adds at most \(2\arcsin(0.02)\). With numerical rounding the angular error is below \(0.27\), the difference error below \(0.54\), and \(3(0.54)<\pi\) preserves the dyadic lifting. Estimating each original physical sign mean to \(A'_{\min}/800\), where \(A'_{\min}=2w'_1e^{-4.04\pi^2/16}\), leaves room for cell averaging, higher harmonics and rounding in the \(1/100\) budget. The per-site sample bound is \(O((800/A'_{\min})^2\log(2N))\). This period change is made in the physical experiment itself.

**Two selectable widths.** In either period convention suppose a source can provide fresh signed observations on prescribed intervals of lengths \(W\) and \(W+w\), where \(1\le w\le W_0,\ W\ge1\). Write \(\mu_I\) for the physical sign mean on the uniform integer interval \(I\). For a requested address \(t\), set \(I=[t,t+w)\), \(J=[t+w,t+w+W)\). Both wide intervals fit whenever \(t\ge M^2\) and \(t+w+W\le2M^2\). For instance \(W+w\le M^2/2\) provides this margin at every address in the scan. Exact subtraction gives
\[
                     \mu_I=\frac{W+w}{w}\mu_{I\cup J}-\frac{W}{w}\mu_J .
\]
With \(\kappa=1+W/w\), estimating each wide mean to absolute error \(\varepsilon/(2\kappa)\) estimates the narrow mean to \(\varepsilon\). The receiver thus uses \(O_R(\kappa^2\log(2n)\log\log(3n))\) expected wide-source draws by the same concentration bound and restarts, with the appropriate amplitude constant of the chosen period. This difference of means is used for verified search. It requires both nested intervals at the prescribed positions; an independently returned random bin has a different interface. The nested-interval calculation was also obtained independently in the pair-clock discussion.

**Compilation from independent size coins.** Fix the balance promise and one of the narrow-window menus above. Suppose a uniform algorithm exactly simulates each requested conditional bit using ordinary computation and fresh independent coins of the single bias \(x=p^2/(2n)\) on the original \(n\). Suppose its expected bit cost, counting each coin flip as one step, is bounded uniformly over the requested addresses by \(\exp(O(Q))\), where \(Q=(\log n)^{1/4}(\log\log n)^{3/4}\). Running the receiver with these simulations gives verified search in expected \(S=\exp(O(Q))\) steps with this one coin. The public transcript simulation for a fixed bias preserves verified success at expected cost \((S+1)^{3/2}\operatorname{poly}(\log n,\log(2+S))\). This is again \(\exp(O(Q))\), yielding a factoring algorithm on balanced \(pq\) under the compilation hypothesis. The simulation uses ordinary random bits and checks candidate divisors. Its guarantee concerns the search output; the hypothesis about simulating conditional observations is an additional requirement. [Transcript domination and capped restarts](verified-search-with-fresh-critical-menon-queries.md#a-public-coin-rule-and-its-likelihood-guarantee)
