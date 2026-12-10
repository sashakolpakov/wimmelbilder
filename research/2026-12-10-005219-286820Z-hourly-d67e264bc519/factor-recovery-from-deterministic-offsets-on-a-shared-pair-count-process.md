# Factor recovery from deterministic offsets on a shared pair-count process

Let \(n=pq\), with distinct odd primes \(p<q\le Rp\), where \(R\) is a fixed known constant. Put \(R_0=\lceil R\rceil\), \(G=\lceil n^{1/4}\rceil\), \(s=\lceil\sqrt n\rceil\), and take an even integer \(M\asymp G^3\) with fixed known scale bounds. Use
\[
 K=5^{16}\bigl(16nM(4(2M^2+1)+1)\bigr)^8.
\]
A uniform divisor chooses the grid size \(B\) uniformly from \(1,p-1,q-1,(p-1)(q-1)\). Conditional on \(B\), let \(C_t\) be a Bernoulli counting process of rate \(B^{-2}\), and independently let \(W_j\) be the time through \(j\) successes of rate \(1/B\). For a supplied nonnegative integer \(\Delta\), define the physical pair
\[
 X_0=\mathbf1_{\{W_{K+1}\le(K+1)s,\ [W_{K+1}]_M<M/2\}},\qquad
 X_1=\mathbf1_{\{W_{K+1+C_\Delta}\le(K+1+C_\Delta)s,\ [W_{K+1+C_\Delta}]_M<M/2\}}.       \tag{1}
\]
The two observations share the waiting path; their count pilot is zero. Only their agreement is used below. Each source call draws a fresh grid, counting process, and waiting path.

**Conditional receiver.** Suppose a source returns independent samples of (1) at caller-selected integers \(0\le\Delta\le cM^2\), where \(c=1/64\). A verified factor can then be found using \(O_R(\log(2n))\) addresses and \(O_R(\log(2n)\log\log(3n))\) expected source calls, with polynomial expected additional bit work. All query descriptors have \(O(\log(2n))\) bits. The source is an additional premise. In particular, the acquired elapsed-success source replaces \(\Delta\) by a grid-dependent random time whose displacement mean is public; it does not supply (1). [Acquired shared-process construction and its deterministic-offset distinction](shared-process-pair-count-increments-at-elapsed-success-offsets.md)

This receiver was derived in the joint discussion with the root reviewer. It is a balanced-semiprime interface, not an all-input factoring theorem. Its use of fresh deterministic increments differs from selecting a narrow cell of a randomized pilot. [Narrow-pilot receiver](factor-recovery-from-narrow-pilot-windows-on-a-pair-count-clock.md)

## The displacement and the physical mixture

Test \(s,s+1\) for proper divisibility first, and handle a fixed bounded initial range directly. Thereafter the smaller grid has \(B=p-1\le s-2\), and both larger grids have \(B\ge s+1\). The constant initial range below may depend on the fixed balance and scale bounds, but not on hidden factors.

Conditional on the grid, the displacement between the quotas in (1) is a sum of \(J\sim\operatorname{Bin}(\Delta,B^{-2})\) positive geometric waits of mean \(B\). It is independent of the waiting prefix at \(K+1\). Its mean and variance are
\[
             \mathbb E S=\Delta/B,\qquad
             \operatorname{Var}S=\Delta(2-B^{-1}-B^{-2}).                    \tag{2}
\]
For an integer harmonic \(h\), put \(v_h=2\pi h/M\) and
\[
 \phi_h=\frac{e^{iv_h}}{B-(B-1)e^{iv_h}},\qquad
 \zeta_h=1+\frac{\phi_h-1}{B^2}.
 \tag{3}
\]
Then \(\mathbb E e^{iv_hS}=\zeta_h^\Delta\). This keeps the actual binomial count and shared waiting path; no independent second timestamp is substituted.

For the smaller grid, use the cropped uniform-residue flag at \(W_K\), append its next geometric wait, and jitter the resulting residue by a uniform fraction of one grid step. On the flag this preserves both half-bits after any integer displacement. The resulting reference anchor is uniform on the circle and independent of \(S\). The anchor flag fails with probability at most \(n/K+4M/\sqrt K\). Conditional on either random quota \(j\ge K\), Chebyshev bounds a deadline failure by \(n/K\); the count is independent of the waiting path. Thus the physical pair differs from its uniform-anchor, uncensored version with probability at most \(3n/K+4M/\sqrt K\), uniformly in \(\Delta\). [Cropped anchor and random-quota deadlines](periodic-lag-labels-for-two-menon-hitting-times.md#a-uniform-anchor-and-its-physical-correction)

Let \(f=2\mathbf1_{[0,1/2)}-1\). Its circle autocorrelation is the triangular function
\[
 C_0(\theta)=\int_0^1 f(u)f(u+\theta)\,du
       =1-4\operatorname{dist}(\theta,\mathbb Z).
\]
Its absolutely convergent Fourier series gives the exact smaller-grid ideal sign mean
\[
 C^{\rm phys}(\Delta)
   =\frac8{\pi^2}\sum_{\substack{h\ge1\\h\ {\mathrm{odd}}}}
                      \frac{\Re\zeta_h^\Delta}{h^2}.                         \tag{4}
\]
The continuous-anchor identity is exact because the half-period endpoints lie on the integer residue grid, so the same grid-cell jitter preserves both bits.

At \(B=1\), the two timestamps are the known integers \(K+1,K+1+\Delta\); write \(b_\Delta\in\{-1,1\}\) for their sign product. On either larger grid, conditional on any quota, a hit has probability at most \((s+1)^2/K\). If \(\mu_\Delta=\mathbb E[(2X_0-1)(2X_1-1)]\) for the full source, then
\[
 4\mu_\Delta-b_\Delta-2
      =C^{\rm phys}(\Delta)+O(n/K+M/\sqrt K).                              \tag{5}
\]
Thus the desired mean is estimated from the full fresh mixture. No role, factor, quota, or timestamp is disclosed or conditioned upon.

## A heat correlation with an effective inverse

For \(0\le t\le c\), define the known function
\[
 C_t(\theta)=\frac8{\pi^2}\sum_{\substack{h\ge1\\h\ {\mathrm{odd}}}}
       h^{-2}e^{-4\pi^2h^2t}\cos(2\pi h\theta).                            \tag{6}
\]
For every fixed accuracy \(\varepsilon>0\), uniformly in \(0\le\Delta\le cM^2\),
\[
 C^{\rm phys}(\Delta)
    =C_{\Delta/M^2}\!\left(\frac{\Delta}{BM}\right)
       +O(\varepsilon)+O_{R,\varepsilon}(G^{-1}).                          \tag{7}
\]
Here the first error can be made as small a fixed multiple of \(\varepsilon\) as desired. To see this, truncate both (4) and (6) at a fixed cutoff \(H=O(1/\varepsilon)\). Each omitted tail is at most \(8/(\pi^2H)\), with an immaterial enlargement of \(H\). For each retained \(h\), the first three moments of a single paired-success waiting contribution give
\[
 \log\zeta_h=\frac{iv_h}{B}
   -\left(1-\frac1{2B}-\frac1{2B^2}\right)v_h^2
   +O(B|v_h|^3).                                                        \tag{8}
\]
The logarithm is near one; for large enough inputs \(|Bv_h|\) is uniformly small. The third raw moment is \(6B-6+B^{-1}\), making the remainder effective. Multiplication by \(\Delta\le cM^2\) gives errors \(O_H(B/M+B^{-1})=O_{R,H}(G^{-1})\) relative to the exponent in (6). This proves (7). In particular no harmonic cutoff growing numerically with \(n\) is needed at the fixed accuracies below, even when \(t=0\).

The function (6) is even, one-periodic, and strictly decreasing on \([0,1/2]\). There is an explicit uniform inverse modulus. On \(0<x<1/2\), the function \(-\partial_xC_t(x)/4\) is the Dirichlet heat evolution of the constant initial value one. Comparison with \(e^{-4\pi^2t}\sin(2\pi x)\) therefore gives
\[
 -\partial_xC_t(x)\ge4e^{-4\pi^2c}\sin(2\pi x),\qquad 0<t\le c.            \tag{9}
\]
The comparison follows from nonnegative initial data and zero boundary values for their difference; equivalently use the positive Dirichlet heat kernel. The initial endpoint incompatibility is handled by interior approximation or by taking positive times. At \(t=0\), the derivative is \(-4\) in the open interval and the same inequality holds. Integrating (9), and minimizing the integral of \(\sin(2\pi x)\) over intervals of a given length, gives for \(0\le x<y\le1/2\)
\[
 C_t(x)-C_t(y)\ge m_c(y-x)^2,
       \qquad m_c=\frac{16}{\pi}e^{-4\pi^2c}>0.                           \tag{10}
\]
Indeed the smallest integral for length \(d\) is \((1-\cos(2\pi d))/(2\pi)\), and \(1-\cos(2\pi d)\ge8d^2\).

Consequently a reading of \(C_t(\theta)\) to a sufficiently small fixed error determines \(\operatorname{dist}(\theta,\mathbb Z)\) to any prescribed fixed error \(\eta>0\). This is an effective operation: evaluate (6) to error \(O(m_c\eta^2)\) using a fixed cutoff, and bisect its monotone restriction to \([0,1/2]\), keeping intervals consistent with the reading error. Formula (10) controls the final width. Bound the number of bisections by the resulting fixed precision budget; on inconsistent readings return an arbitrary value in \([0,1/2]\). This caps the computation even off the successful estimation event. All constants can be rationally enlarged or reduced using certified evaluations of \(\pi\) and the exponential.

## Orienting and unwrapping the phase with half-bits alone

Set
\[
 b_- =\max\left(2,\left\lfloor\frac12\sqrt{n/R_0}\right\rfloor\right),\qquad
 \Delta_0=\left\lfloor\frac{Mb_-}{16}\right\rfloor,\qquad
 \alpha=\frac1{512R_0}.
\]
For sufficiently large inputs, \(b_-\le B\le s\) and the true initial phase satisfies
\[
               \alpha\le\theta_0=\frac{\Delta_0}{BM}\le\frac1{16}.         \tag{11}
\]
For example, \(b_-/s\ge1/(6\sqrt{R_0})\) for large inputs, and the floor in \(\Delta_0\) changes its normalized value by at most \(1/(BM)\). These estimates prove the deliberately weaker lower bound in (11). In particular \(\sin(2\pi\theta_0)\ge4\alpha\).

Take \(\eta=\alpha/10^6\). Use (5)--(10), with a fixed harmonic cutoff and a sufficiently large fixed input cutoff, to estimate each requested folded phase to error at most \(\eta\). Concretely, choose a mean-error budget smaller than \(m_c\eta^2/64\), allocate it among the Fourier tails, (7), the anchor/deadline error, empirical estimation and arithmetic, and increase the fixed cutoffs accordingly. All these choices depend only on the stated fixed parameters. The strict bound (10) then gives the promised folded-phase accuracy.

Let \(J\) be the largest nonnegative integer for which
\[
                    \Delta_J=2^J\Delta_0\le cM^2/2.
\]
The bounded initial range is enlarged so that this exists and \(\Delta_0\le cM^2/2\). Then \(\Delta_J>cM^2/4\). Request the folded phase at \(\Delta_0\), and at both \(\Delta_j\) and \(\Delta_j+\Delta_0\) for \(0\le j\le J\), suppressing duplicate addresses. Every address is at most \(cM^2\), and there are \(O_R(\log(2n))\) of them. The initial phase is itself unfolded by (11); clip its estimate \(\widehat\theta_0\) to \([\alpha,1/16]\).

The folded readings give estimates \(c_j,d_j\) of
\[
 \cos(2\pi\theta_j),\quad \cos(2\pi(\theta_j+\theta_0)),\qquad
                       \theta_j=2^j\theta_0,
\]
each to error at most \(2\pi\eta\), allowing a small further numerical budget. Compute
\[
       s_j=\frac{c_j\cos(2\pi\widehat\theta_0)-d_j}
                    {\sin(2\pi\widehat\theta_0)}.                         \tag{12}
\]
The exact numerator is \(\sin(2\pi\theta_j)\sin(2\pi\theta_0)\). Because the denominator in (12) is at least \(4\alpha\), the error in \(s_j\) is at most \(2\pi\eta/\alpha\), before another fixed rounding allowance. The cosine error is smaller. With the displayed \(\eta\), both errors are below \(1/1000\). The argument of the nonzero vector \((c_j,s_j)\), divided by \(2\pi\), therefore gives \(\theta_j\bmod1\) to circular error below \(\epsilon=1/100\), including certified numerical evaluation. This procedure does not query shifted physical intervals or signed harmonic marks. The second deterministic address supplies the orientation.

Start with the initial real estimate \(\widehat\theta_0\). At stage \(j\ge1\), choose the integer lift of the circular estimate nearest twice the preceding real estimate. Inductively, the correct lift differs from that prediction by at most \(3\epsilon<1/2\), while every other lift is farther away. Thus the lifted estimate \(a_j\) satisfies \(|a_j-\theta_j|\le\epsilon\) at every stage on the simultaneous estimation event.

Divide \(a_J\) by \(\Delta_J\), clip to \([1/(sM),1/(b_-M)]\), and call the result \(\widehat z\). The true value \(z=1/(BM)\) lies in that interval, so
\[
 |\widehat z-z|\le\frac\epsilon{\Delta_J},\qquad
 \left|\frac1{M\widehat z}-B\right|
       \le\frac{\epsilon s^2M}{\Delta_J}
       <\frac{4\epsilon s^2}{cM}=O_R(G).                                 \tag{13}
\]
Allow one extra unit for final rational rounding. This gives a written interval containing \(p=B+1\) of radius \(O_R(G)\). Intersect it with \([b_-+1,s]\), invert its positive endpoints under \(q=n/p\), and round outwards. Since \(n/(b_-+1)^2=O_R(1)\), the resulting interval for the larger divisor has width \(O_R(G)\). Cover it by a constant number, depending only on the fixed parameters, of complete divisor windows of radius at most \(n^{1/4}/32\). Their polynomial-time lattice terminal lists every divisor \(q\ge\sqrt n\) in those windows. Verify each candidate by integer division. [Complete larger-divisor windows](semiprime-factorization-from-constant-accuracy-long-window-densities.md#completing-the-approximate-divisor)

If the empirical estimates are inaccurate, use exactly the same caps and clipping; a bad batch never launches an uncapped interval search. Hoeffding bounds with a union bound over the \(O_R(\log n)\) addresses give simultaneous success probability at least \(9/10\), using \(O_R(\log\log(3n))\) draws per address. The mean accuracy is a fixed, possibly small constant depending on \(R\), not a negative power of \(n\). Each source draw contributes a sign in \(\{-1,1\}\) to (5). Repeat an independent complete batch if no factor is verified. The number of attempts has bounded mean. Phase lifting, reciprocal endpoints, and the lattice calls use \(O_R(\log n)\) guard bits beyond the fixed accuracies. This proves the conditional receiver and its full invoice.

## What the current inverse-window source would still have to acquire

The deterministic offset retains the unknown drift \(\Delta/(BM)\). On a public balanced interval of possible \(B\)'s of length \(\asymp_R\sqrt n\), its first-mode phase spans
\[
                  \asymp_R\frac{\Delta}{M\sqrt n}
\]
turns. At \(\Delta\asymp M^2\), that is \(\asymp_R G\) turns, while a fixed-width inverse phase arc has a \(B\)-interval of width \(\asymp_R B^2M/\Delta=\asymp_R G\). Each such interval is compatible with the complete divisor-window terminal, but the present method lists numerically many phase intervals. The first-harmonic damping stays of constant order here, so a uniform threshold does not make this whole search a rare event. At offsets of size \(M\sqrt n\), there are only constantly many turns but the inverse intervals have width of order \(\sqrt n\), again requiring a numerical inventory of small-root windows by that method. This charges the current inverse-window representation, not a lower bound for every possible algorithm. [Exact local score acquisition](first-harmonic-score-coins-for-menon-lag-progressions.md)

In contrast, the acquired random elapsed-success increment has displacement mean exactly \(a\) and variance \(2a(B-B^{-1})\). Its inexpensive reference uses the public shift \(a/M\). Replacing that random offset by a deterministic \(\Delta\), or substituting an unknown \(\Delta/B\) into its public reference, is not an acquired operation. The source in (1) would supply the useful deterministic drift directly. This note proves what that source would enable and leaves its acquisition, and the all-input \(L_n[1/4,O(1)]\) objective, open.
