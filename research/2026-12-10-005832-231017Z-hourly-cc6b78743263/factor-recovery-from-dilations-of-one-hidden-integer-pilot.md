# Factor recovery from dilations of one hidden integer pilot

Let \(n=pq\) with distinct odd primes \(p<q\le Rp\) for fixed known \(R\). Put \(s=\lceil\sqrt n\rceil,\ G=\lceil n^{1/4}\rceil\). Fix an even \(M\asymp G^3\) with known scale bounds, and set \(P=4M\). A session chooses one grid size \(B\) uniformly from \(1,p-1,q-1,(p-1)(q-1)\) and one independent uniform **integer** \(T\in[M^2,2M^2)\). Both remain hidden and fixed throughout the session.

At a requested positive integer scale \(m\), draw a fresh quota gap
\[
                    D_m=1+\operatorname{Bin}(m^2T,B^{-2}).
\]
Measure a fresh Bernoulli waiting path of rate \(1/B\) at quotas \(K_m,K_m+D_m\). At quota \(j\), the bit is one if the time through success \(j\) is at most \(js\) and its least residue modulo \(P_m=mP\) is below \(P_m/2\). One explicit choice is \(H_m=2m^2M^2+1,\ K_m=5^{16}(16nP_m(4H_m+1))^8\). Return just the agreement bit. Every call, even at a previously used scale, uses fresh trials conditional on the same \(B,T\). [Paired-success counts and half-period bits](a-pair-count-clock-for-critical-shared-menon-gaps.md)

**Theorem.** A single session gives a verified proper factor with probability \(\Omega_R(1/\log(2n))\). Independent session restarts give a Las Vegas receiver with polynomial expected bit work and \(O_R((\log(2n))^2\log\log(3n))\) expected agreement draws. Each session uses \(O(\log(2n))\) public scales, all of numerical size \(O((Ps)^2)\). The receiver requests the full pilot interval above. It needs no reading of the pilot, its grid, or its residue in any chosen cell.

## The same frequency and amplitude across all scales

Check \(s,s+1\) for proper divisibility and handle a fixed initial range directly. On the smaller stochastic role \(B=p-1\) we now have \(B\le s-2\). Write \(Y=T/(PB)\bmod1,\ \theta=2\pi Y\), and \(a=\exp(-4\pi^2T/P^2)\). Thus \(a_{\min}=e^{-\pi^2/2}\le a\le e^{-\pi^2/4}\). At period \(P_m\) let \(w_h=|\widehat f(h)|^2\) for the grid half-sign \(f=2\mathbf1_{[0,P_m/2)}-1\). The weights sum to one and vanish except at odd harmonics; in particular \(w_1=4/(P_m^2\sin^2(\pi/P_m))\).

Let \(C_m\) be the conditional mean of the sign which is \(+1\) on agreement, \(-1\) otherwise. Uniformly in the hidden integer \(T\) and every scale used here,
\[
       \left|\frac{C_m}{2w_1}-a\cos(m\theta)\right|
                  \le a\left(O_R(G^{-1})+4e^{-2\pi^2}\right).                 \tag{1}
\]
To verify this, first use an independent uniform anchor residue without deadlines. With \(\vartheta=2\pi h/P_m\), set \(\phi_h=e^{i\vartheta}/(B-(B-1)e^{i\vartheta})\) and \(\zeta_h=1+(\phi_h-1)/B^2\). The uniform-anchor sign-product mean is \(\sum_h w_h\Re(\phi_h\zeta_h^{m^2T})\), obtained by conditioning on the gap and then averaging its binomial count. For fixed \(h=1,3\),
\[
 \log\zeta_h=i\vartheta/B-(1-1/(2B)-1/(2B^2))\vartheta^2
                     +O(B|\vartheta|^3),\qquad \phi_1=1+O(B/P_m).
\]
In the exponent \(m^2T\), the main phase is \(2\pi h mT/(PB)\), the real quadratic term is \(-4\pi^2h^2T/P^2+O(1/B)\), and the cubic error is \(O_R(B/(mP))\). The modulus \(|\zeta_h|\) decreases with centered \(|h|\), so the entire contribution of \(|h|\ge3\) is bounded by \(|\zeta_3|^{m^2T}\). Relative to \(2w_1a\) this is at most \(4\exp(-32\pi^2T/P^2)\le4e^{-2\pi^2}\) for large \(n\). The cropped-anchor and deadline error in the physical sign mean is \(O((n+H_ms)/K_m+P_m/\sqrt{K_m})=O_R(n^{-2})\), uniformly at these scales because \(D_m\le H_m\). This proves (1) with effective constants. [Geometric expansion, harmonic tail and physical comparison](factor-recovery-from-narrow-pilot-windows-on-a-pair-count-clock.md#the-displacement-left-by-the-uniform-anchor)

Repeated records at a scale estimate its physical sign mean conditional on the actual session values. Divide the result by its own \(2w_1\) to obtain \(y_m\). Since \(2w_1\ge8/\pi^2\) and \(a/a_{\min}\le e^{\pi^2/4}\), (1) and Hoeffding's inequality give
\[
                  |y_m-a\cos(m\theta)|\le10^{-4} a_{\min}                    \tag{2}
\]
at every requested scale jointly with probability at least \(9/10\), on the smaller role for sufficiently large \(n\). For instance measure each sign mean to \(10^{-6}a_{\min}\) and allow the same absolute precision for normalized arithmetic. For \(N\) scales this takes \(O((10^{-6}a_{\min})^{-2}\log(2N))\) draws per scale. Other grid roles require no subtraction by the receiver.

## Amplitude calibration and a reduced denominator

If \(y_1^*=a\cos\theta,\ y_2^*=a\cos(2\theta)\), then
\[
               a=\frac{\sqrt{(y_2^*)^2+8(y_1^*)^2}-y_2^*}{2}.
\]
Indeed \(a^2+a y_2^*=2(y_1^*)^2\). Replacing the two values by estimates with absolute error \(e\) changes this expression by at most \(2e\), by the triangle inequality for the Euclidean norm. Use \(y_1,y_2\) in the formula and abandon the session if the estimated amplitude is below \(a_{\min}/2\). Under (2), dividing each \(y_m\) by this estimate and clipping to \([-1,1]\) gives \(g_m\) with \(|g_m-\cos(m\theta)|<10^{-3}\), including numerical rounding.

Let \(D_{\max}=Ps\) and \(k=\lceil\log_2(16D_{\max}^2)\rceil\). Request \(m=1,2\) and \(m=2^j,2^j-1,2^j+1\) for \(1\le j\le k\), sharing the estimates at duplicate scales. Consider a pilot with \(|\sin\theta|\ge1/2\). Fix the global orientation \(\sigma=\operatorname{sign}(\sin\theta)\); the algorithm does not need its value. At scale one the principal \(\arccos g_1\) estimates \(\sigma\theta\bmod2\pi\). At each positive dyadic stage \(m=2^j,\ j\ge1\), orient \(\arccos g_m\) using the sign of \(g_{m-1}-g_{m+1}\). The true difference is \(2\sin(m\theta)\sin\theta\). Thus the sign estimates that of \(\sin(m\sigma\theta)\) correctly unless \(|\sin(m\theta)|\le 2\cdot10^{-3}\). The unsigned angular error is at most \(\pi\sqrt{10^{-3}/2}\); reversing the angle in that exceptional range adds at most \(2\arcsin(2\cdot10^{-3})\). With guarded arithmetic every circular error is below \(0.08\).

Lift each new angle by multiples of \(2\pi\) to the representative nearest twice the preceding lift. On (2) the correct branch is unique since \(3(0.08)<\pi\). The initial true representative divided by \(2\pi\) is \(Y'=\min(Y,1-Y)\), with \(Y\) taken in \([0,1)\). Consequently division of the final lift by \(2\pi\,2^k\) gives a rational approximation to \(Y'\) of error less than \(1/2^k<1/(2D_{\max}^2)\), including rounding. The accumulated lifts have size \(O(2^k)\); computing \(\pi\) and performing arithmetic with \(O(\log(2n))\) precision bits suffices.

When \(\gcd(T,PB)=1\), the reduced denominator of \(Y'\) equals \(PB\le D_{\max}\). By the continued-fraction approximation criterion it occurs among the convergent denominators of the computed rational. Test each denominator \(d\le D_{\max}\) divisible by \(P\): accept \(1+d/P\) only if it divides \(n\) properly. These tests recover \(p\) on the specified event. On other pilots, roles or inaccurate batches, use the same finite list, precision and draw caps. All scale parameters, including \(m^2T,H_m,K_m\), have \(O(\log(2n))\) bits. [Phase lifting at bounded precision](unwrapping-a-central-menon-phase-to-locate-the-larger-prime.md#comparing-phases-at-dyadically-spaced-quotas)

## Probability of a usable pilot

Write \(D_0=PB\). Any complete block of \(D_0\) consecutive pilot integers gives each residue once. In the arc \(1/8\le Y\le3/8\) there are \(\varphi(D_0)/4+O(2^{\omega(D_0)})\) unit residues, by inclusion-exclusion over prime divisors and integer rounding. Here \(2^{\omega(D_0)}\le2\sqrt{D_0}\), comparing \(2\) to \(\sqrt\ell\) at primes \(\ell\ge5\) and accounting for 2 and 3. Ordering the prime divisors gives \(\varphi(D_0)/D_0\ge1/(\omega(D_0)+1)\ge1/(1+\log_2 D_0)\). Hence the arc contains at least \(\varphi(D_0)/8\) units for large inputs. The pilot interval contains at least \(M^2/(2D_0)\) complete blocks because \(D_0\le Ps=O_R(G^5)\) and \(M^2\asymp G^6\). Conditional on the smaller grid the probability of a coprime pilot with \(|\sin\theta|\ge1/2\) is therefore \(\Omega_R(1/\log(2n))\).

The smaller grid has probability \(1/4\). The concentration guarantee applies conditional on every good pilot on it, which proves the one-session success bound. Independent sessions and verification give the stated expected cost. The retained integer matters at the largest scales: its ratio to \(PB\) has an exact denominator, whereas rounding a scaled continuous pilot separately at each new scale gives a different law. The receiver assumes fresh conditional records on the retained integer and grid at the requested dilations.

## A written finite mesh and constant success per session

Supply an arbitrary positive integer \(J\) in binary. Retain one uniform mesh point \(X=U/J\) with integer \(U\in[JM^2,2JM^2)\). Change the paired-binomial trial count at scale \(m\) to \(\lfloor m^2X\rfloor\), keeping all periods, anchors, deadlines and fresh-trial rules above. Put \(L=\lceil\log_2(2n)\rceil,\ L_J=\lceil\log_2(2nJ)\rceil\). **A single session now suffices with probability bounded below by a positive constant.** With independent restarts the expected draw count is \(O_R(L_J\log(2L_J))\) and the bit work is polynomial in \(L_J\). This includes the original integer pilot at \(J=1\).

On the smaller grid use \(Y=U/(JPB)\bmod1\) and \(a=\exp(-4\pi^2X/P^2)\). Conditional on \(X\), the expression for the ideal sign mean uses \(\phi_h\zeta_h^{\lfloor m^2X\rfloor}\). For \(h=1,3\), rounding the exponent changes its logarithmic term by at most \(|\log\zeta_h|=O_R(1/(mPB))\). Before rounding, the main phase is \(2\pi h mX/(PB)\) and the damping is the same function of \(X\) at all scales. The higher-harmonic bound still uses \(|\zeta_3|^{\lfloor m^2X\rfloor}\), and \(D_m\le H_m\) still holds. Thus (1), (2), the amplitude calibration and the common orientation apply uniformly in \(J\).

Set \(k=\lceil\log_2(16JP s^2)\rceil\). Use the same dyadic and neighboring scales through \(2^k\) to approximate \(Y'=\min(Y,1-Y)\) to error less than \(2^{-k}\). Now multiply the rational approximation by the known integer \(JP\). The result approximates \(JP Y'\) to better than \(1/(2s^2)\); working to \(O(L_J)\) bits suffices. Since \(JP Y'\) is \(\pm U/B\) plus an integer, its reduced denominator is
\[
                         d=B/\gcd(U,B)\le s .
\]
Legendre's continued-fraction criterion therefore puts \(d\) among the convergent denominators of the scaled approximation. An integer part of size \(O(JP)\) only adds \(O(L_J)\) bits. For comparison, demanding \(\gcd(U,JPB)=1\) would give a usable oriented pilot with probability \(\Omega(1/L_J)\) by the preceding totative argument at modulus \(JPB\). The interval of pilot integers contains \(\asymp_R M^2/(PB)\) complete turns even as \(J\) grows. The multiplication by \(JP\) removes any need for coprimality with that known multiplier.

In fact only a small unknown multiplier of \(d\) is usually needed. On one complete turn modulo \(JPB\), \(U\bmod B\) is uniform. Thus for \(g=\gcd(U,B)\), using natural logarithms,
\[
   \mathbb E\log g
    =\sum_{\ell^j\mid B,\ \ell\ {\rm prime},\ j\ge1}\frac{\log\ell}{\ell^j}
    \le\sum_{\ell\mid B}\frac{\log\ell}{\ell-1}
    \le 4\log L+\frac{\log B}{L-1},
\]
where every sum indexed by \(\ell\) runs over primes. For primes \(\ell\le L\), use \(1/(\ell-1)\le2/\ell\) and \(\log(L!)\ge\sum_{\ell\le L}\lfloor L/\ell\rfloor\log\ell\ge(L/2)\sum_{\ell\le L}(\log\ell)/\ell\). The remaining prime divisors contribute at most \(\log B/(L-1)\). Markov's inequality gives \(\Pr(g>L^{64})<1/8\) for large \(n\). At least \(1/2-O(1/(JPB))\) of the residues on the same turn belong to the arcs \([1/8,3/8]\) or \([5/8,7/8]\) in the \(Y\)-coordinate. Intersecting with \(g\le L^{64}\) leaves a constant fraction of all residues with \(|\sin(2\pi Y)|\ge1/2\). Complete turns cover at least half the pilot interval uniformly in \(J\).

For every convergent denominator \(d'\le s\), try all integers \(1\le g'\le L^{64}\) and verify \(1+g'd'\) by proper division of \(n\). On the stated event the choices \(d'=d,\ g'=g\) recover \(p\). There are \(O(L_J)\) convergents at the indicated working precision. This finite search and all input scales have polynomial bit cost, also on unsuccessful sessions. The smaller grid weight, good-pilot probability and simultaneous phase-estimation success are each bounded below by a constant, proving the improved invoice. It depends on the supplied finite mesh through the reachable scale \(O(JP s^2)\); a genuinely continuous pilot has no such written denominator bound.
