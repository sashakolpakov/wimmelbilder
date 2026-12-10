# Approximate hidden-grid banks by Fourier alias preflight

Integration over all angles of a Gaussian observation bank makes distinct Fourier label vectors orthogonal. Its squared distance from the public continuous-master bank is therefore a positive sum over actual nonzero aliases. Sample labels from a public cover and test their aliases arithmetically before generating any observations. Either the tests produce complete factors, or their failure probability damps the error of returning the continuous bank. This gives an approximate source with an explicit positive-mass invoice; it does not exactify an inverse-square-accuracy search.

The construction uses the [positive carry contractions](exact-hidden-grid-phase-banks-from-positive-fourier-mass.md), the [native alias-or-factor certificate](random-fourier-coins-for-finite-pilot-dilation-banks.md), and discussion with ROOT and the implicit-center branch. No conditional-angle or phase-erased observation is substituted for the target output.

## The actual phase law

Let \(n\ge3\) be odd, \(K=2^\ell\) a supplied power of two, and
\[
 q=K\varphi(n),\qquad
 q_{\min}=K\left\lceil n/(\lceil\log _2(2n)\rceil+1)\right\rceil .
                                                                    \tag{1}
\]
A larger certified public lower bound on \(q\) is allowed. Supply \(m\ge1\) observations at positive addresses
\[
 r_j=2^{i_j}+\delta_j,\quad 0\le i_j<k,\quad
 \delta_j\in\{-1,0,1\},\qquad 1/16\le\tau_j^2\le1/8.                \tag{2}
\]
Repeated addresses are permitted; \(m,k\) are charged numerically. Variances have polynomial-cost precision oracles. Write \(e(t)=\exp(2\pi it)\) and \(a_j(h)=\exp(-2\pi^2\tau_j^2h^2)\). The desired density and its public comparison are
\[
 \begin{split}
 f_q(\theta)&=\frac1q\sum_{u\bmod q}
       \prod_{j=1}^m\sum_{h\in\mathbb Z}a_j(h)e(h(r_ju/q-\theta_j)),\\
 f_C(\theta)&=\int_0^1
       \prod_{j=1}^m\sum_{h\in\mathbb Z}a_j(h)e(h(r_ja-\theta_j))\,da .
                                                                    \tag{3}
 \end{split}
\]
Both are normalized densities on the \(m\)-torus. To sample \(f_C\), draw one continuous Haar point \(A\) and independent original normal noises, returning \(r_jA+\tau_jZ_j\bmod1\). With \(q\) known, the same construction using one uniform \(u\bmod q\) samples \(f_q\).

Put \(D(h)=\sum_jr_jh_j\). Absolute Fourier convergence and orthogonality on the full output torus give
\[
 \begin{split}
 f_q(\theta)-f_C(\theta)
   &=\sum_{\substack{h\in\mathbb Z^m\\D(h)\ne0,\ q\mid D(h)}}
                      \prod_j a_j(h_j)e(-h\cdot\theta),\\
 \|f_q-f_C\|_2^2
   &=\sum_{\substack{h\in\mathbb Z^m\\D(h)\ne0,\ q\mid D(h)}}
                                      \prod_j a_j(h_j)^2.           \tag{4}
 \end{split}
\]
There is no factor equal to the number of aliases in this identity. Different label vectors, including ones giving different values of \(D\), become orthogonal after integration over all \(\theta_j\).

## A positive covered mass and its sampler

Use the universal majorant
\[
       b(h)=\exp(-\pi^2h^2/4),\qquad a_j(h)^2\le b(h).
                                                                    \tag{5}
\]
For \(H\ge1\),
\[
 \sum_{\max_j|h_j|>H}\prod_jb(h_j)
                      \le4m\,3^{m-1}e^{-2H^2}.                     \tag{6}
\]
Given rational \(0<\eta\le1/4\), choose
\(H=O(\sqrt{m+\log(1/\eta)+\log(m+1)})\) so that (6) is at most \(\eta^2/256\). All constants can be conservatively fixed. Let \(A=H\sum_jr_j\).

Use a public set \(\mathcal U\subseteq\{D\in[-A,A]\setminus\{0\}:K\mid D\}\), with the representation described below, containing every nonzero multiple of \(q\) in that support. The default, with no numerical alias inventory, is
\[
                  \mathcal U=\{D:K\mid D,\ q_{\min}\le|D|\le A\}.
                                                                    \tag{7}
\]
A further supplied union of integer intervals is allowed, charging its length, if the containment promise is certified. The contraction below also permits a fixed number of interval conditions on residues modulo powers of two. None of these restrictions is inferred without its containment justification.

Define
\[
 B_D=\sum_{\substack{|h_j|\le H\\D(h)=D}}\prod_jb(h_j),\qquad
 Z=\sum_{D\in\mathcal U}B_D,\qquad
 x=\sum_{\substack{D\in\mathcal U\\q\mid D}}B_D.                      \tag{8}
\]
Only \(Z\) and the distribution \(B_D/Z\) are acquired; \(x\) is a proof variable. Equations (4)--(6) give
\[
                    \operatorname{TV}(f_q,f_C)
                         \le\tfrac12\sqrt{x+\eta^2/256}.             \tag{9}
\]
The same universal mass is used for the arithmetic sampling and for this error bound.

Here is the positive contraction and all normalization guards. At level \(i\), convolve the finite positive arrays of its records, keeping \(u_i=\sum h_j\) and \(v_i=\sum\delta_jh_j\). Their ranges are \(O(mH)\), and
\(D=\sum_i2^iu_i+\sum_i v_i\). Iterated two-dimensional convolution prices repeated records without an \(H^{m_i}\) expansion. The [output-bit carry program](exact-hidden-grid-phase-banks-from-positive-fourier-mass.md#positive-prefix-contractions-and-repeated-factors) starts at \((c,w)=(A+V,V)\), \(|V|\le mH\), and for an output bit \(d_i\) of \(D'=D+A\) uses
\[
                (c,w)\longmapsto((c+u_i-d_i)/2,w-v_i).              \tag{10}
\]
Require even numerator and terminal \((0,0)\); run all original levels and append zero-input levels through the support bits. Every contributing label tuple has the unique initial \(V=\sum_i v_i\). Carry widths are polynomial in \(mH\), centered at the written \(A/2^i\). A subtraction-borrow bit imposes a prefix inequality, and the low \(\ell\) bits of \(D'\) are forced to those of \(A\) to impose \(K\mid D\). Hence (7), written interval intersections, and all canonical cumulative masses have polynomial-size contractions.

A fixed number of additional conditions on \(D\bmod2^s\) is also allowed: subtract the written shift \(A\) from the output bits, read the indicated low bits, and retain the lower/upper comparison borrow states through their endpoints. This has a constant number of bit states per condition, with the number of conditions fixed. Moduli are charged by bit length. This statement does not supply a variable number of arbitrary coupled residue tests.

Boolean reachability in the same program decides \(Z=0\) exactly. Otherwise one label tuple contributes at least
\[
                              Z\ge e^{-\pi^2mH^2/4}.                \tag{11}
\]
Intermediate positive mass is at most \(3^m\) times a polynomial state count. Thus \(Z\) and its prefixes have certified absolute approximations in polynomial bit work, and (11) provides polynomial initial guards for relative accuracy.

Sample \(D\) by one uniform number and binary search in the ordered support. There are at most \(2A+2\) cumulative boundaries. At normalized accuracy \(2^{-p}\), the unresolved uniform-threshold set has measure \(O((A+1)2^{-p})\). Start at \(p=\lceil\log _2(2A+2)\rceil+O(1)\), refining with the same uniform tape. This is an exact sampler with polynomial expected bit work and geometric extra-precision tails. The invoice uses \(\log A\), not \(A\), and no relative guard for a later rare conditioned cell.

## An approximate bank from independent preflight

If \(Z=0\), return a fresh \(f_C\) draw, whose error is already bounded by (9). Otherwise compute a rational upper enclosure \(Z\le\overline Z\le Z+2\), by absolute approximation, and set the written integer
\[
                   T=\left\lceil16(\overline Z+1)/\eta^2\right\rceil.
                                                                    \tag{12}
\]
There is no exact ceiling of an unknown real. Perform at most \(T\) fresh positive-mass draws \(D\), stopping on complete factors. Apply the [native totient-exclusion or factorization test](random-fourier-coins-for-finite-pilot-dilation-banks.md#a-native-totient-exclusion-or-factorization-test) to \(|D|/K\). In polynomial expected work in the written lengths, this either certifies \(\varphi(n)\nmid |D|/K\), or completely factors \(n\). A true alias cannot receive an exclusion certificate. The unit witness, two-adic ladder, and prime-power completion in that source apply to every odd input.

On any complete factorization, sample a fresh true bank \(f_q\). If every test excludes, sample a fresh public bank \(f_C\). All preflight choices occur before any output angle is generated. In particular a factor found on a false candidate still gives the same fresh true law; it causes no conditioning on an earlier observation.

Let \(\beta\) be the probability of no complete factorization. Each fresh mass draw is a true alias with probability \(x/Z\), and then forces complete factorization. Other candidates can only improve success. Consequently
\[
                          \beta\le(1-x/Z)^T\le e^{-Tx/Z}.            \tag{13}
\]
The output is the normalized mixture \((1-\beta)f_q+\beta f_C\). Its error is exactly \(\beta\operatorname{TV}(f_q,f_C)\), at most
\[
 \tfrac12 e^{-Tx/Z}\sqrt{x+\eta^2/256}
       \le \tfrac12\sqrt{Z/(2eT)}+\eta/32 <\eta .                    \tag{14}
\]
Here \(\sqrt{x}e^{-Tx/Z}\) is bounded by its maximum at \(x=Z/(2T)\). The bound controls every unknown \(x\).

**Theorem.** The actual phase bank has an \(\eta\)-total-variation sampler of expected bit cost
\[
       \frac{1+Z}{\eta^2}\,
              \operatorname{poly}(S,m,k,H,b_{\rm out}),             \tag{15}
\]
where \(b_{\rm out}\) is the requested output precision and \(S\) includes the written cover and oracle costs. For (7) no numerical factor \(\sum_jr_j/q_{\min}\) is charged. The numerical \(Z\) is charged. Early factor discovery reduces work. A no-factor preflight is not an absence certificate for every alias; (14), not exact equality of laws, is the conclusion.

## Native physical banks and finite adaptive use

In the [native experiment](native-unit-trials-and-finite-pilot-factor-recovery.md), choose public \(M\), hence \(P=4M\), and mesh \(J\) to be powers of two, so \(K=JP\). The squared-label law (5) is independent of the full-block variable \(v\), because every conditional variance is \(v/16\), \(v\in[1,2)\). The preflight may therefore precede that variable, all physical flags, and all outputs.

On preflight factorization sample the original physical static bank directly, with a fresh actual uniform pilot. Otherwise run the [upfront physical-flag construction](random-fourier-coins-for-finite-pilot-dilation-banks.md#assigning-physical-corrections-before-returning-records). Treat its public endpoint event directly. An open physical flag still causes factorization and the prescribed Gaussian/residual product. On the all-closed branch substitute \(f_C\) for the grid phase, then append the same fresh noises and anchors. The branch change is bounded by (9) for every \(v\). Multiplying by the preflight no-factor probability and using (13)--(14), together with contraction under the common postprocessing, bounds the full physical error by \(\eta\). Endpoint, flag, and residual costs remain polynomial in \(m,S\).

A supplied finite menu with a numerical per-address visit cap can be preallocated as one static bank; charge all slots in \(m\). Selecting next unused slots adaptively is postprocessing and preserves the full-transcript error \(\eta\). For separate fresh-pilot calls, uniformly valid errors \(\eta_t\) compose to at most \(\sum_t\eta_t\), even for banks selected from preceding replies. This is not continuation of an unreturned pilot across new calls.

## A direct factor-producing interpretation

Suppose a verified algorithm using one actual phase bank, or its finite preallocated physical transcript, produces a proper factor with probability at least a supplied \(p>0\). Let \(C_{\rm rec}\) bound its work on every transcript, including public-reference transcripts, or impose this common deterministic cutoff. Choose the squared tail at most \(p^2/4\). Define its public reference by \(f_C\); in the physical case keep the same endpoint and upfront-flag construction and replace only the all-closed grid phase. This reference has the paid polynomial setup.

If reference success is at least \(p/2\), \(O(1/p)\) independent reference trials give a constant probability of a verified factor. Otherwise the success event proves total-variation separation at least \(p/2\). Equations (4) and (9), or the physical contraction, imply
\[
                                 x\ge3p^2/4.                       \tag{16}
\]
A preflight of \(O((1+Z)/p^2)\) trials therefore produces complete factors with constant probability. Run both parts each round: \(O(1/p)\) public-reference receiver trials and that preflight batch. One of the two cases gives a constant success probability. Verified random restarts consequently cost
\[
       \left(C_{\rm rec}/p+(1+Z)/p^2+1\right)
                                  \operatorname{poly}(S,m,k,H)     \tag{17}
\]
in expectation. This is a reduction from the stated receiver, not a claim that it exists. When its work, inverse success, and covered mass meet the quarter budget, (17) already gives factoring within that budget; an approximate bank need not be generated first.

The remaining constructive target is a public bank and certified cover with affordable \(Z\) and verified factor visibility, or directly a squared-label distribution capturing true aliases with probability \(\exp(-O(Q))\), where \(Q=(\log n)^{1/4}(\log\log n)^{3/4}\). Small covered energy alone may make the bank close to the public continuous source. Neither useful visibility nor a small \(Z\) follows from a raw coefficient total or an assumed density of its public cover.
