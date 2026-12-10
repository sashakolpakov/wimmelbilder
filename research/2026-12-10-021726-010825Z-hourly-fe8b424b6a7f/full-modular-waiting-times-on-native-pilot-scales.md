# Full modular waiting times on native pilot scales

Fix an odd \(n\ge3\), an integer \(J\ge1\), an even \(M\asymp n^{3/2}\) with fixed known bounds, \(P=4M\), and \(N=M^2\). Write \(B=\varphi(n)\). A session retains \(U\) uniform among the integers in \([JN,2JN)\), and \(X=U/J\). At each positive scale \(r\) put
\[
 R=rP,\quad T=\lfloor r^2X\rfloor,\quad D=1+\operatorname{Bin}(T,B^{-2}),\quad
 H_r=2r^2N+1,\quad K=5^{16}(16nR(4H_r+1))^8.
\]
Use a fresh count and an independent fresh rate-\(1/B\) Bernoulli path, whose \(j\)-th success time is \(W_j\). Return the four **uncensored** integers \([W_{K+iD}]_R\), \(0\le i\le3\), where \([\,\cdot\,]_R\) is the least nonnegative residue. The sampler can also return all four indicators \(W_{K+iD}\le(K+iD)(n+1)\) on the very same record. The shared pilot, counts, and paths have the native law. [Native trial and original quotas](native-unit-trials-and-finite-pilot-factor-recovery.md#uniform-comparison-for-the-native-trial)

Suppose the caller uses at most a fixed number \(d\) of positive integer generators, which may be chosen from previous outputs. At slot \(t\) the scale is a positive signed combination with written coefficient row \(a_t^\top\). Put \(G_t=I_d+\sum_{j\le t}a_ja_j^\top\), padding unused coordinates with zero. For a visible stopping time \(k\) the expected bit cost is
\[
       \operatorname{poly}_d(S)\,\mathbb E[1+k+(\det G_k)^{1/4}]
\]
when the right side is finite. Here \(S\) bounds all written parameter, generator and coefficient bit lengths on every path. In particular \(h\) scales \(u+jv\), \(0\le j<h\), cost \(h\operatorname{poly}(S)\), since rows \((1,j)\) give determinant \(O(1+h^4)\). The cost covers sampling under the retained pilot prior. Conditional on a specified pilot we prove a pointwise estimate for the entire residue distribution. [Adaptive Gram determinant sampler](gram-determinant-costs-for-adaptive-native-pilot-scales.md)

## A pointwise estimate on the three-dimensional residue grid

Conditional on \(U,r\), use as coordinates the anchor residue and the residues of the three successive increments. Cumulative addition modulo \(R\) bijects these coordinates with the four reported residues. The anchor is independent of the increment vector. The increments are independent sums of \(D\) positive geometric waiting times once \(D\) is fixed. Denote their joint mass on the residue grid by \(p_R(s)\).

Write \(\mu=rU/(JPB)\), \({\bf1}=(1,1,1)^\top\), and \(\tau_X^2=X/P^2\in[1/16,1/8)\). Draw a real Gaussian with mean \(\mu{\bf1}\) and covariance \(\tau_X^2(I+{\bf1}{\bf1}^\top)\), multiply each coordinate by \(R\), round to the nearest integer and reduce modulo \(R\). Denote its grid mass by \(g_X(s)\). We claim
\[
       \sup_s R^3|p_R(s)-g_X(s)|\le C(B/R+1/B).                         \tag{1}
\]
A bounded derivative estimate for the wrapped Gaussian will also allow replacing \(\tau_X^2\) by any nearby variance within this interval.

For a signed character vector \(k\) in the fundamental cube put \(t_i=2\pi k_i/R,\ l=\|k\|_\infty\). Define
\[
 G(t)=\frac{e^{it}}{B-(B-1)e^{it}},\qquad H=\prod_{i=1}^3G(t_i),
 \qquad \zeta=1+B^{-2}(H-1).
\]
The exact characteristic is \(H\zeta^T\), since the same count \(D\) is used three times. For \(B\|t\|_\infty\le c\) and a small fixed \(c>0\),
\[
 \log\zeta=i\frac{\sum_i t_i}{B}
   -\tfrac12 t^\top\Sigma_B t+O(B\|t\|_\infty^3),\qquad
 \Sigma_B=(1-1/B)I+(1-B^{-2}){\bf1}{\bf1}^\top .                     \tag{2}
\]
Indeed \(\zeta\) is the characteristic of a Bernoulli \(B^{-2}\) multiplier times a vector of three independent geometric variables. Its mean is \({\bf1}/B\), its covariance is \(\Sigma_B\), and its third absolute moment is \(O(B)\) in fixed dimension. Expanding the characteristic and then its logarithm gives (2).

Cancellation between the three phases cannot defeat the following absolute bound. A coordinate attaining \(l\) gives
\[
 |H|\le[1+4B(B-1)\sin^2(\pi l/R)]^{-1/2},\qquad
 |\zeta|\le 1-B^{-2}(1-|H|).
\]
Since \(T\asymp R^2\), for an absolute \(c_1>0\) this implies
\[
         |\zeta|^T\le \exp[-c_1\min(l^2,(R/B)^2)].                       \tag{3}
\]
For the low modes in (2), compare \(T\log\zeta\) with \(2\pi i\mu\sum_i k_i-2\pi^2\tau_X^2 k^\top\Sigma_B k\). The floor in \(T\) and the cubic remainder give a difference \(O((B/R)(l+l^3))\). Both real parts are at most \(-c_2 l^2\) there, and \(|H-1|\le CBl/R\). Integration of the exponential along the segment between the exponents bounds the characteristic error by \(O((B/R)(l+l^3)e^{-c_2l^2})\). Replacing \(\Sigma_B\) by \(I+{\bf1}{\bf1}^\top\) adds \(O(B^{-1}l^2e^{-c_3l^2})\). These errors sum in dimension three. All higher native modes in the fundamental cube contribute at most \(R^3e^{-c_4(R/B)^2}\), which is \(O(B/R)\): the public scale bounds and \(B\le n\) give \(R\le C(R/B)^3\). The corresponding infinite Gaussian tail is also exponentially small for \(R/B\) large. Bounded \(R/B\) gives only bounded numerical \(R\).

Finite Fourier inversion represents \(R^3p_R(s)\) by the sum of the native coefficients times \(e^{-2\pi i k\cdot s/R}\). The Gaussian sum gives the wrapped density evaluated at \(s/R\). The latter has uniformly bounded gradient, by the same Gaussian Fourier decay. Its average over the cube of side \(1/R\) about \(s/R\) therefore differs from its value there by \(O(1/R)\). This average equals \(R^3g_X(s)\), proving (1). The variance derivative of the density is uniformly bounded as well, by summing \(O(l^2 e^{-c_3l^2})\). The upper and positive lower bounds on the wrapped density are absolute throughout the compact variance range, the lower bound following from one nearest integer lift. [Scalar characteristic comparison](estimating-the-slope-of-a-native-pilot-progression.md#one-waveform-for-all-native-scales)

The normalized anchor mass is uniformly \(1+O(1/R)\). Its nonconstant Fourier coefficients are \(G(2\pi k/R)^K\), each of modulus at most \(\exp[-c_5K\min((B/R)^2,1)]\). Their sum satisfies the estimate by the written choice of \(K\). In the full-block construction take a public \(v_*\) uniform on \([1,2)\), let \(q=JPB\), select the block containing \(JNv_*\) in the pilot interval cut at multiples of \(q\), and use a uniform integer of that block. Then \(|v_*-X/N|\le PB/N\). As the reference \(\nu\), use a uniform discrete anchor and the rounded Gaussian above with \(\tau^2=v_*/16\) and the same \(\mu\). If \(\pi\) is the true raw mass in the four coordinates, then at every site \(z\),
\[
 c_6 R^{-4}\le \nu(z)\le C_6R^{-4},\qquad
 |\pi(z)/\nu(z)-1|\le C_7(B/R+B^{-1}+PB/N).                           \tag{4}
\]
The last bound tends to zero uniformly in the scale since \(B\ge n/(1+\lceil\log_2(2n)\rceil)\).

## Evaluating masses after recovering the pilot

With the factors and the integer \(U\), the normalized raw mass \(R^4\pi(z)\) and normalized reference mass \(R^4\nu(z)\) can be evaluated to absolute error \(2^{-b}\) in \(\operatorname{poly}(S+b)\) bit work, with the public \(v_*\) read to the needed precision. For the native increment Fourier sum set \(w=b+C\log(2R)+C\). When \(c_1(R/B)^2\ge C w\), (3) permits truncation at \(l\le C'\sqrt w\), since at most \(R^3\) modes are omitted. Otherwise \(R\le C(R/B)^3=O(w^{3/2})\) and the full finite cube is affordable. The anchor may keep only its constant mode if \(c_5K\min((B/R)^2,1)\ge Cw\). Otherwise \(R\) is polynomial in \(w\), since \(K\gg R^8\) and \(B\ge2\), so its exact Fourier sum is affordable too. Use conservative rational cutoffs with fixed constants. Binary powering evaluates the bounded complex bases with \(b+O(\log(2TKR))\) precision bits including the sum-size guard. Indeed an error in a base raised to exponent \(j\) is amplified at most \(O(j)\) at this precision, by telescoping or by bounded squaring with rounding.

The normalized Gaussian cell mass uses its infinite wrapped Fourier series multiplied by \(\prod_i\operatorname{sinc}(\pi k_i/R)\), where \(\operatorname{sinc}(x)=\sin(x)/x\) and \(\operatorname{sinc}(0)=1\). Gaussian tails permit a cube of radius \(O(\sqrt{b+\log(2R)+1})\) at all precisions. Its phases use the exact finite pilot. These calculations do not enumerate \(R^4\) output atoms.

## Raw correction and joint deadline masks

On the first ordinary physical switch of the Gram sampler recover \(U\) from its held phase posterior. Set \(L=\lceil\log_2(2n)\rceil\) and use its independent switch probability \(\gamma=2^{-\lfloor L/16\rfloor}\) per reached unswitched slot. On that first opening the required raw marginal is
\[
                  \eta=\nu+(\pi-\nu)/\gamma .
\]
For all sufficiently large \(n\), (4) gives \(3\nu/4\le\eta\le5\nu/4\). Propose from the fixed-\(U,v_*\) rounded reference and accept with probability \(\eta(z)/(2\nu(z))\). This yields \(\eta\) with mean acceptance one half. Equation (4) and the scaled mass evaluations show that \(b+O(L)\) absolute bits of normalized mass suffice for a \(b\)-bit comparison. Fresh comparison thresholds pay any additional precision. A closed physical flag returns the reference residues and four affirmative deadline flags.

For the flags on an open slot, let \(F_e(z)\) denote the *unconditioned physical joint mass* of raw site \(z\) and deadline mask \(e\in\{0,1\}^4\), at the recovered pilot, and let \(e_0=(1,1,1,1)\). At a proposed and accepted raw residual site \(z\), the required conditional probability of each \(e\ne e_0\) is \(F_e(z)/(\gamma\eta(z))\). To bound their sum, condition only on \(D\). For each \(j=K+iD\),
\[
 \Pr(W_j>j(n+1)\mid D)=\Pr(\operatorname{Bin}(j(n+1),1/B)<j)
                  \le e^{-j/(2n^2)} .
\]
This is the lower binomial Chernoff bound with mean \(j(n+1)/B\), using \(B\le n-1\). Thus the sum of the 15 conditional probabilities at *any* \(z\) is at most \(C R^4 e^{-K/(2n^2)}/\gamma\). Use an independent secondary gate of probability \(\delta=2^{-\lceil\log_2(2K)\rceil^2}\). The bound is at most \(\delta/2\) once \(K\) exceeds a fixed constant: \(K\gg(nR)^8\). On closure return \(e_0\). On opening draw among the 15 probabilities \(F_e(z)/(\gamma\eta(z)\delta)\), assigning the remaining mass to \(e_0\). This gives the correct joint residual. In particular its mixture with the reference returns the true joint law of the masks and the uncensored residues.

Here the secondary gate pays for a simple absolute-precision calculation. For each \(d=1,\ldots,T+1\) sum its exact binomial probability times the four independent negative-binomial masses for one \(K\)-success anchor and three \(d\)-success waits, retaining only the requested residue site and mask of the four cumulative times. Truncate each individual time at \(V=Cn(K+3H_r+b')\) to compute each \(F_e(z)\) to absolute error \(2^{-b'}\). Indeed the chance of exceeding \(V\) for any one wait is a lower binomial tail with mean \(V/B\), and a sufficiently large fixed \(C\) covers all four. All truncated masses are rational. One may sum exactly with common denominator \(B^{2T+4V}\), using \(\Pr(W_d=s)=\binom{s-1}{d-1}(B-1)^{s-d}/B^s\) for \(s\ge d\). Enumeration takes a fixed polynomial in the numerical \(K,n,b'\) and the written lengths, since \(T+1\le H_r\ll K\). For the categorical comparison use
\[
           b'=b+O\bigl(L+\log(2R)+\log(1/\delta)\bigr).
\]
The lower bound on \(R^4\eta(z)\) charges the division, and one uniform threshold suffices for the 15 cuts, even for impossible masks. The secondary gate pays this numerical polynomial after averaging over the geometric comparison-precision tail.

After the original switch, use the direct physical law at the same \(U\). For all sufficiently large \(n\) the preceding raw and mask procedure with \(\gamma=1,\eta=\pi\) gives this law at each scale with polynomial expected bit work. The forced switch uses it also on its opening slot. Inputs from a fixed finite initial range of \(n\) can be factored directly. The same direct procedure works there with fixed envelopes \(c'\nu\le\pi\le C'\nu\). To see this, retain \(\Sigma_B\) in (2): its eigenvalues lie in a fixed positive compact interval for \(B\ge2\). As \(R/B\) grows, the normalized native masses are uniformly close to this positive wrapped density, irrespective of \(v_*\). Bounded \(R/B\) leaves bounded \(n,r,T,K\), and each raw grid site has positive probability, for example from \(D=1\) and appropriate positive waiting times. There are only finitely many such mass tables. Use the direct envelope to propose from \(\nu\), then use the same conditional mask procedure, allowing exact enumeration at bounded \(K\). This direct method applies on clipped pilot blocks as well.

## Adaptive exactness and fine rounding

Use the phase transitions, residual Gaussian arrays, certificates and switches of the Gram determinant construction. On an ordinary closed physical flag, round the three Gaussian displacements separately and add them successively to a fresh exact uniform integer modulo \(R\). Before the switch the phase contribution to a displacement is the stated integer combination of the held jittered coordinates. On every fixed requested path the cancellation of jitter covariances in that construction restores exactly the ordinary continuous Gaussian displacements at \(U,v_*\) before rounding. Taking these measurable outputs leaves its fixed-path posterior argument intact: once the held phase is given, the earlier coarsenings and already observed reference outputs add no information about the pilot. At the first independent flag use the residual at the recovered \(U\); later slots condition on this same integer. Summing over the first-flag position expands the exact product of physical kernels along each path. A factor discovered on a closed flag still continues the declared Gaussian transition. [Posterior, physical switch and stopped work](gram-determinant-costs-for-adaptive-native-pilot-scales.md#precision-and-stopping)

For fine rounding there are \(R\) boundaries per increment on the unit circle. At the start of its Gaussian triple the fresh conditional residual covariance in whitened coordinates is at least \(I/2\), the Schur complement bound on the realized design. After multiplication by the native covariance square root each marginal retains variance at least \(\tau^2/2\), even conditional on all earlier residual values and the current held phase. Its wrapped density is uniformly bounded for every conditional mean. Thus the chance that a comparison lies within \(2^{-b}\) of a boundary is \(O(R2^{-b})\). The same estimate holds for fresh ordinary reference proposals. An extra \(\lceil\log_2(2R)\rceil=O_d(S)\) guard bits covers this factor. Stored phase and residual tapes can be refined with the capped replay and rare-gate guards of the original construction. Counting reached trials and slots gives its original precision invoice, with the extra rounding guard absorbed in \(\operatorname{poly}_d(S)\). The endpoint strip and ordinary physical switches still pay for verified factorization, and the secondary gate has uniformly polynomial expected cost per invocation. This proves the stated bound for the larger observation alphabet. The construction arose in joint discussion of the native modular observations and the common-count characteristic.
