# Approximate hidden-grid banks by posterior-energy packets

The continuous-master Gaussian law supplies both a sampler and a finely evaluable density. This permits an alias search whose expected work is governed by Fourier energy **divided by that density**, rather than energy integrated against uniform angles. The construction never queries the normalizer of this divided energy. It samples a continuous-reference observation internally, computes a positive packet of frequency weights there, and tests the packet before generating any output bank.

The continuous-reference normalization was proposed by ROOT. The packet construction and negative-part distance bound arose in discussion with the implicit-center and norm-one branches. This is a successor to [squared-label alias preflight](approximate-hidden-grid-banks-by-fourier-alias-preflight.md), not an exactification of an inverse-square-accuracy search.

## Inputs and the charged expectation

Let \(n\ge3\) be odd, \(K=2^\ell\) be supplied, and \(q=K\varphi(n)\). Supply a rational lower bound \(0<q_{\min}\le q\); the native bound \(K\lceil n/(\lceil\log_2(2n)\rceil+1)\rceil\) is available. There are \(m\ge1\) positive written addresses
\[
 r_j=2^{i_j}+\delta_j,\qquad 0\le i_j<k,\quad
 \delta_j\in\{-1,0,1\},\qquad 1/16\le\tau_j^2\le1/8.                 \tag{1}
\]
Repeated addresses are allowed. Their numerical count \(m\), the level count \(k\), ordinary input bits, and effective variance-oracle costs are charged. Write
\[
 a_j(h)=e^{-2\pi^2\tau_j^2h^2},\qquad
 g_j(x)=\sum_{h\in\mathbb Z}a_j(h)e^{2\pi ihx},\qquad
 F_\theta(a)=\prod_j g_j(r_ja-\theta_j).
\]
The two normalized densities on the observation torus are
\[
 f_C(\theta)=\int_0^1F_\theta(a)\,da,\qquad
 f_q(\theta)=q^{-1}\sum_{u\bmod q}F_\theta(u/q).                     \tag{2}
\]
The continuous law \(f_C\) is acquired by one Haar phase and independent original Gaussian noises. With factors known, replace the Haar phase by one uniform \(u\bmod q\) to sample \(f_q\). Each wrapped Gaussian lies between \(1/16\) and \(3\), so
\[
                         16^{-m}\le f_C(\theta)\le3^m.              \tag{3}
\]
The [continuous carry contractor](continuous-dyadic-neighbor-posteriors-by-cell-mixtures.md), with the repeated-factor extension in the [positive-mass source](exact-hidden-grid-phase-banks-from-positive-fourier-mass.md), evaluates \(f_C\) to any requested absolute accuracy in polynomial bit work.

Given rational \(0<\eta\le1/4\), choose \(H\ge1\) so that
\[
 \epsilon_H=4m3^{m-1}e^{-H^2}\le\eta/16.                            \tag{4}
\]
Thus \(H=O(\sqrt{m+\log(m+1)+\log(1/\eta)})\). Truncate every original Fourier label at \(|h_j|\le H\), and write
\[
 P_H(\theta,a)=\sum_{|D|\le A}c_D(\theta)e^{2\pi iDa},
 \qquad A=H\sum_jr_j.                                              \tag{5}
\]
Use the public cover
\[
 \mathcal U=\{D:0<|D|\le A,\ K\mid D,\ |D|\ge q_{\min}\}.             \tag{6}
\]
It consists of two intervals and a power-of-two congruence. A supplied further interval restriction is permitted if it is certified to retain every actual nonzero alias in this support; its written inventory is charged.

For \(D\in\mathcal U\), let \(w_D=(D/q_{\min})^2\), and put
\[
 Q(\theta)=\sum_{D\in\mathcal U}w_D|c_D(\theta)|^2,\qquad
 R(\theta)=\frac{Q(\theta)}{f_C(\theta)^2},\qquad
 \mathcal J=\int\frac{Q(\theta)}{f_C(\theta)}\,d\theta
            =\mathbb E_{\theta\sim f_C}R(\theta).                   \tag{7}
\]
The scalar \(\mathcal J\) is a finite, nonnegative **cost parameter**. The algorithm does not evaluate it, take a coin with its reciprocal, or sample a distribution by assuming it known. A useful bound for it must be supplied by a separate analysis of the chosen bank.

**Theorem.** The full phase law \(f_q\) has a sampler within total variation \(\eta\), of expected bit cost
\[
          \frac{1+\mathcal J}{\eta^2}
             \operatorname{poly}(S,m,k,H,b_{\rm out}),              \tag{8}
\]
where \(S\) contains the written inputs and cover, and \(b_{\rm out}\) is the requested output precision. No numerical alias count, output support length, or unknown normalizer is charged implicitly. The numerical expectation \(\mathcal J\) is charged explicitly. The result does not establish a quarter-exponent bound for an informative receiver.

## Finite positive categorical contractions

We need \(Q\) and its canonical frequency-prefix masses at a held observation \(\theta\). Here is the complete algebraic interface. At binary level \(i\), convolve its record arrays, retaining \(u_i=\sum h_j\) and \(v_i=\sum\delta_jh_j\). Their ranges are \(O(mH)\); iterated convolution avoids enumerating \(H^{m_i}\) tuples. A coefficient at written \(D\) uses the carry transition
\[
                   (c,w)\longmapsto((c+u_i)/2,w-v_i)
\]
on integral first coordinate, starting at \((V-D,V)\), \(|V|\le mH\), and ending at \((0,0)\). For the output bits \(b_i\) of \(D'=D+A\), instead start at \((A+V,V)\) and use
\[
                   (c,w)\longmapsto((c+u_i-b_i)/2,w-v_i).            \tag{9}
\]
Append zero-input levels through all bits of \(2A\). The known center of the first carry is \(A/2^i\), and its deviations have polynomial width. Every label tuple has the unique \(V=\sum_i v_i\).

Take two copies, conjugating the second and forcing their output bits to agree. This contracts \(|c_D|^2\), with all complex phases retained until the product is formed. A two-state subtraction borrow imposes a prefix endpoint, and the lowest \(\ell\) output bits are forced to those of \(A\) to impose \(K\mid D\). The fixed polynomial mark \(D^2\) is priced by retaining moments of the streamed output integer through degree two. Under \(x\mapsto x+2^ib_i\), update these moments by the binomial formula; after the last bit substitute \(D=x-A\) and divide by \(q_{\min}^2\). This uses a constant number of extra moment coordinates, not a list of possible \(D\)'s.

Consequently \(Q\) and
\[
                  Q(t;\theta)=\sum_{\substack{D\in\mathcal U\\D\le t}}
                                                    w_D|c_D|^2     \tag{10}
\]
are finely evaluable in polynomial work. Absolute intermediate magnitudes are bounded by \(9^m\operatorname{poly}(A+1,q_{\min}^{-1}+1)\) times a polynomial state count. The moment subtraction and complex cancellations require logarithmic guards in that bound, not relative precision at a small coefficient. Repeated records only enlarge polynomial convolution ranges. Together with (3), this also evaluates \(R\) to a fixed absolute error in polynomial work.

## One positive packet

Draw an internal \(\theta\sim f_C\), independently of all eventual output observations. Keep its original Haar and Gaussian tapes; any later precision request refines these same reals. Compute a rational \(\widehat R\) with \(|\widehat R-R|\le1/4\), and set
\[
                         N=\lceil\widehat R+5/4\rceil .
\]
This is a ceiling of a written rational, and
\[
                         R+1\le N\le R+5/2.                        \tag{11}
\]
The integer \(N\) is a numerical loop count, whose expectation is charged.

Make \(N\) independent categorical draws, conditional on this \(\theta,N\). Their probabilities are
\[
 \Pr(D\mid\theta,N)=\frac{w_D|c_D(\theta)|^2}{Nf_C(\theta)^2}
       \quad(D\in\mathcal U),\qquad
 \Pr(\mathrm{none}\mid\theta,N)=1-\frac{R(\theta)}N.                 \tag{12}
\]
This law is nonnegative and normalized. It is sampled **without dividing by \(Q\) or \(R\)**. Hold one uniform \(U\in[0,1]\), compare \(UNf_C^2\) with \(Q\), and return none if it is at least \(Q\). Otherwise binary-search the prefix masses (10) with that same threshold.

There is no small-category normalization guard. The full denominator \(Nf_C^2\) is at least \(16^{-2m}\), and there are at most \(2A+2\) cumulative boundaries. At normalized interval error \(2^{-b}\), ambiguity of the held uniform tape is bounded by \(O((A+1)2^{-b})\). Start with \(O(m+\log(2A+2))\) guard bits, adding the logarithmic arithmetic-height guards above, then refine. Extra precision has geometric tails. This works even if \(Q=0\) or is arbitrarily small at the particular \(\theta\). No zero test for a real-valued coefficient is used. Since \(R\le16^{2m}9^m(A/q_{\min})^2\), \(\log(2N)\) is polynomially bounded in the inputs. The held observation tapes can be refined directly, without restarting their draw.

For every returned \(D\), run the [native totient-exclusion or complete-factorization certificate](random-fourier-coins-for-finite-pilot-dilation-banks.md#a-native-totient-exclusion-or-factorization-test) on \(|D|/K\). It either certifies \(q\nmid D\), or completely factors \(n\), in polynomial expected work in the written sizes. Stop all packets on complete factors. A factor discovery at a false alias is allowed and only helps. No output phase has yet been generated.

Let
\[
 x(\theta)=
 \sum_{\substack{D\in\mathcal U\\q\mid D}}
                  \frac{w_D|c_D(\theta)|^2}{f_C(\theta)^2}\le R(\theta).
\]
If all \(N\) labels in a packet were generated, the conditional probability of at least one true alias would be
\[
                   1-(1-x/N)^N\ge1-e^{-x}.                         \tag{13}
\]
Such a label forces complete factorization. Early discovery on another label cannot lower success. Define \(p\) to be the true-hit probability in this complete-packet experiment. Then
\[
     p\ge(1-e^{-1})\,\mathbb E_{f_C}\min(1,x).                       \tag{14}
\]
Each categorical draw and arithmetic test costs polynomial expected work uniformly in the held \(\theta\), with the finite precision guards just given. Refining the original Gaussian tapes does not introduce an uncharged correlation with \(N\): conditional on their Haar point and output phases, the Gaussian lifts have Gaussian tails with a uniformly bounded normalization, by the one-dimensional wrapped-density lower bound. Their precision-cost moments are therefore uniformly polynomial also under this conditioning. By (11), the expected packet cost is at most
\[
                         (3+\mathcal J)\operatorname{poly}(S,m,k,H).
                                                                        \tag{15}
\]
This is where the normalized energy enters. Its integral is never queried.

## Distance control and preflight before output

The bound uses the negative part of the density difference, not a signed collision filter. On actual aliases \(D=tq\ne0\),
\[
                \sum_{t\ne0}w_{tq}^{-1}
                   =2\zeta(2)(q_{\min}/q)^2<4.
\]
Cauchy--Schwarz therefore gives
\[
 \left|\sum_{\substack{D\ne0\\q\mid D}}c_D(\theta)\right|
                                    /f_C(\theta)\le2\sqrt{x(\theta)}.
                                                                        \tag{16}
\]
The sum in (16) is the finite correction in (5). Its difference from the full correction \(f_q-f_C\) is at most \(\epsilon_H\) pointwise. Since both full densities have mass one,
\[
 \begin{split}
 \operatorname{TV}(f_q,f_C)
   &=\mathbb E_{f_C}\left(1-\frac{f_q}{f_C}\right)_+\\
   &\le2\,\mathbb E_{f_C}\sqrt{\min(1,x)}+\epsilon_H\\
   &\le2\sqrt{\mathbb E_{f_C}\min(1,x)}+\epsilon_H
    \le3\sqrt p+\epsilon_H.                                       \tag{17}
 \end{split}
\]
For the second line use \(\min(1,2\sqrt{x})\le2\sqrt{\min(1,x)}\) and integrate the tail term \(\epsilon_H/f_C\) against \(f_C\). Thus a rare region of large posterior energy is not silently identified with a typical packet.

Run at most
\[
                          T=\lceil64/\eta^2\rceil                  \tag{18}
\]
fresh independent packets, stopping on complete factors. If factors are found, generate a **fresh** true bank \(f_q\). If none are found, generate a fresh continuous bank \(f_C\). Internal packet observations are never reused as output. The no-factor probability \(\beta\) is at most \((1-p)^T\le e^{-Tp}\), also with cached partial arithmetic work. The output is \((1-\beta)f_q+\beta f_C\), and its error is at most
\[
 e^{-Tp}(3\sqrt p+\epsilon_H)
                \le\frac3{\sqrt{2eT}}+\eta/16<\eta.                 \tag{19}
\]
Equations (15) and (18) prove (8). The algorithm is unchanged if a better certified lower bound or a smaller certified cover is available.

The integral in (7) has a posterior interpretation: \(c_D/f_C\), for full coefficients, is the Fourier coefficient of the continuous posterior of the master phase. Two independent posterior replicas represent its squared modulus. But summing their Fourier characters over a frequency interval gives a signed kernel. We do not assume that kernel is a positive coin or a normalized selector. The positive categorical packet (12) is the actual acquired operation.

## Physical scope, receiver use, and the remaining budget

For native physical records, choose \(K=JP\) to be a power of two. Perform all packets at the fixed base variance \(\tau_j^2=1/16\), before the public pilot-block variable, physical flags, or outputs. Every actual phase variance \(v/16\), \(v\in[1,2)\), is obtained by adding independent Gaussian variance \((v-1)/16\). Total variation contracts under this postprocessing; no monotonicity claim about \(\mathcal J\) is required. On preflight factorization generate the original fresh physical bank directly. Otherwise use the [upfront physical flags](random-fourier-coins-for-finite-pilot-dilation-banks.md#assigning-physical-corrections-before-returning-records), keeping endpoint and open-flag branches exact and replacing only the all-closed grid phase by its continuous reference. The resulting physical bank has the same error bound. Preallocating a finite menu with numerical visit caps gives an adaptive transcript by postprocessing; every slot is charged in \(m\).

There is also a direct verified-receiver consequence. Suppose a receiver has success probability at least \(s>0\) under the true bank, and its work is bounded by \(C_{\rm rec}\) on **every** transcript, including reference transcripts, or impose that common deterministic cutoff. Choose the tail at most \(s/4\). If its public-reference success is at least \(s/2\), \(O(1/s)\) reference trials suffice for constant verified success. Otherwise its success event implies \(\operatorname{TV}\ge s/2\), and (17) implies \(p\ge s^2/144\). Then \(O(1/s^2)\) packets give constant probability of complete factors. Run both parts, verifying every proposed factor, and restart independently. The resulting expected invoice is
\[
       \left[C_{\rm rec}/s+(1+\mathcal J)/s^2+1\right]
                                  \operatorname{poly}(S,m,k,H).    \tag{20}
\]
The receiver premise includes its deterministic cutoff and success after that cutoff; a mere mean running time is not silently substituted. This is a reduction from a supplied receiver, not proof that one exists.

The gain is a normalized-energy invoice without an unknown integral oracle or a phase-free output. There is no automatic small bound on \(\mathcal J\). In particular a posterior concentrated in arcs much narrower than the inverse candidate frequencies can have Fourier moduli close to one over a long possible-alias interval. Normalization can remove large raw amplitudes while still leaving a numerical inventory of plausible frequencies. An all-input bank with both verified factor visibility and quarter-sized guards in (20) remains to be constructed.
