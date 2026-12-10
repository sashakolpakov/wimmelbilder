# Arbitrary written dilation banks certified by local order tests

Let \(n=pq\) for distinct odd primes \(p<q\le Rp\), with fixed known \(R\). Put \(L=\lceil\log_2(2n)\rceil\), \(G=\lceil n^{1/4}\rceil\), \(s=\lceil\sqrt n\rceil\), choose an even \(M\asymp G^3\) under fixed known scale bounds, and write \(P=4M,\ N=M^2\). Supply a finite list of positive binary integers \(r_1,\ldots,r_k\), with repetitions allowed. The list is fixed before the draw.

One hidden grid \(B\) is chosen uniformly from \(1,p-1,q-1,(p-1)(q-1)\), and one independent integer \(T\) is uniform on \([N,2N)\). At record \(i\), conditional on these retained variables, draw independently
\[
 D_i=1+\operatorname{Bin}(r_i^2T,B^{-2}),\quad H_i=2r_i^2N+1,\quad
 K_i=5^{16}(16nr_iP(4H_i+1))^8.
\]
Use a fresh rate-\(1/B\) waiting path, with success times \(W_j\), and return its four bits at quotas \(j=K_i+uD_i\), \(0\le u\le3\):
\[
                 \mathbf1_{\{W_j\le js,\ [W_j]_{r_iP}<r_iP/2\}}.            \tag{1}
\]
All records share the same integer \(T\) and grid, while their binomial counts and waiting paths are conditionally independent. No latent variable or factor must be disclosed. [Physical dilation law](individual-integer-dilations-of-one-retained-pair-clock.md)

**Theorem.** For each fixed \(k\), (1) has an exact sampler of expected bit cost polynomial in
\[
                 S=L+k+\sum_{i=1}^k\log_2(2+r_i).
\]
There is no numerical upper bound on the scales. A uniform growing-list version costs \(S^{O(k+1)}\) under the explicit condition
\[
                         (k+1)2^{16k}\le G^{1/5},                         \tag{2}
\]
after a fixed bounded initial range. Thus lists with \(k\log S=O(Q)\), \(Q=(\log n)^{1/4}(\log\log n)^{3/4}\), have \(\exp(O(Q))\) cost when the other written input lengths are polynomial in \(L\). For fixed \(k\), inputs excluded by (2) form a bounded range and can be handled directly.

The construction first supplies a finite written bank. The final section extends it to arbitrary adaptive bases through a supplied depth bound \(k\), with the same \(S^{O(k+1)}\) invoice. It does not give a depth-independent per-record bound. The online common-base and certified two-coordinate constructions have different interfaces. [Individual-base sessions](individual-integer-dilations-of-one-retained-pair-clock.md), [aligned online groups](aligned-integer-pilot-dilations-on-a-two-dimensional-torus.md)

## A nonzero written exponent can be certified or split

For every nonzero written integer \(d\), a randomized algorithm of polynomial expected bit cost either returns a proper factor of \(n\), or certifies
\[
                         p-1\nmid d\quad\hbox{and}\quad q-1\nmid d.       \tag{3}
\]
Replace \(d\) by its absolute value. Draw a uniform residue and test its gcd with \(n\), returning a proper gcd and retrying the zero residue. On a unit \(a\), compute \(g=\gcd(a^d-1,n)\). A proper \(g\) factors \(n\). If \(g=1\), it is a certificate of (3): divisibility of either group order into \(d\) would make every unit's \(d\)-th power equal to one at that prime. If \(g=n\), write \(d=2^v t\) with \(t\) odd and test \(\gcd(a^{2^jt}-1,n)\) for \(0\le j\le v\), forming the powers by successive squaring. Return any proper gcd found and otherwise retry.

To bound the retries, put \(u_\ell=\gcd(d,\ell-1)/(\ell-1)\) for \(\ell=p,q\). Conditional on a unit, the two prime components are independent and \(u_\ell\) is the probability that its \(d\)-th power is one. If both \(u_\ell<1\), they are at most \(1/2\), so \(g=1\) has probability at least \(1/4\). If exactly one equals one, a proper gcd has probability at least \(1/2\). If both equal one, \(d\) is a multiple of both local group orders. The two 2-primary orders of the random components disagree with probability at least \(1/2\): each local order-exponent distribution has maximal atom at most \(1/2\). A disagreement produces a proper gcd on the displayed chain. Uniform unit sampling itself has constant mean cost since \(\varphi(n)/n\ge4/9\). Thus each trial has a uniform positive chance of termination. Binary modular powers and all chain entries have polynomial bit cost in \(L+\log(2+|d|)\). No factorization of \(d\) is used.

Take
\[
                    H=\left\lceil8\sqrt{L+k+1}\right\rceil.
\]
For every \(h=(h_1,\ldots,h_k)\in[-H,H]^k\cap\mathbb Z^k\), form the exact integer
\[
                              d(h)=\sum_i h_i r_i.                         \tag{4}
\]
Skip zero values and run the preceding algorithm on the others. A factor permits direct physical sampling of the entire bank. Otherwise all these certificates are exact. In particular, for the smaller grid and \(Q_0=PB\),
\[
       Q_0\mid d(h),\quad \|h\|_\infty\le H
                         \quad\Longleftrightarrow\quad d(h)=0.          \tag{5}
\]
The test is deliberately stronger than absence of a \(Q_0\)-alias. Its inventory is \((2H+1)^k\), and the binary height of each tested exponent is \(O(S+\log(Hk+1))\). Any random branch returning certificates proves (5); this is not a statistical declaration that no alias was seen.

## Smoothing the shared integer phase

Test \(s,s+1\) first as in the physical source. On a miss the smaller grid satisfies \(B=p-1\le s-2\) and \(B\asymp_R G^2\). Draw a public \(v\) uniformly on \([1,2)\). For the mathematical coupling partition \([N,2N)\) at multiples of \(Q_0=PB\), and choose the block containing \(Nv\). Conditional on \(v\), let \(T\) be uniform on the integers in that block. Block probabilities are their lengths divided by \(N\), so the unconditional \(T\) is exactly uniform. Moreover \(|T/N-v|\le Q_0/N=O_R(G^{-1})\).

If \(v\) is within \(Ps/N\) of an endpoint of \([1,2)\), factor and perform the physical draw at this same block law, including a clipped block if needed. This event has probability \(O_R(G^{-1})\). Otherwise the block is complete for every possible smaller grid; its left endpoint is a multiple of \(Q_0\). Put
\[
                            \tau=(M/P)\sqrt v\in[1/4,\sqrt2/4].
\]
Consider two probability densities on the unit \(k\)-torus. The discrete density \(f_D\) is the law of
\[
           \Theta_i=r_i T/Q_0+\tau Z_{i0}\pmod1,
\]
with this uniform block integer and independent standard normals. The continuous density \(f_C\) replaces \(T/Q_0\pmod1\) by one Haar variable \(A\), shared among all coordinates. Its law is sampled by \(\Theta'_i=r_iA+\tau Z'_{i0}\pmod1\). Their Fourier coefficients, with the same convention on both sides, are
\[
 \widehat f_D(h)=e^{-2\pi^2\tau^2\|h\|_2^2}\mathbf1_{Q_0\mid d(h)},\qquad
 \widehat f_C(h)=e^{-2\pi^2\tau^2\|h\|_2^2}\mathbf1_{d(h)=0}.                \tag{6}
\]
The formula uses the actual integer phase, including its complete root-of-unity projector. Equation (5) cancels all low Fourier coefficients of their difference.

Each one-dimensional wrapped normal in this range has density at least \(1/16\), by its nearest integer lift. Thus both joint densities are everywhere at least \(16^{-k}\). Their Fourier series converge absolutely, and an elementary Gaussian-tail bound gives
\[
 \|f_D-f_C\|_\infty
       \le k3^k e^{-H^2/2}.                                              \tag{7}
\]
For example \(2\pi^2\tau^2\ge\pi^2/8>1\), \(\sum_{j\in\mathbb Z}e^{-j^2}<3\), and a union bound over the coordinate exceeding \(H\) proves (7), with the chosen conservative constants. The displayed \(H\) makes this smaller than any of the inverse-power error budgets used below.

With factors known, both densities can be evaluated to absolute error \(2^{-b}\) by a Fourier cube of radius \(O(\sqrt{b+k+1})\), with a fixed enlargement for the dimension-dependent tail. The cost is \((S+k+b+1)^{O(k+1)}\). The modulus tests in (6) are ordinary integer arithmetic; their exact zeros need no root search. Summation and phase evaluation use \(O(S+b+k\log(b+k+2))\) working bits. Denominator guards for density ratios cost \(O(k)\) additional bits because of the lower bounds. Large \(r_i\) enter phase generation only through their binary lengths.

## A known-factor coupling that retains the physical integer

The following exact overlap coupling uses only these fine density evaluations and samples. Draw the discrete side by its uniform integer \(T\) and the independent real normals \(Z_{i0}\), retaining both. At its torus point \(x\), accept equality with probability
\[
                           \min(1,f_C(x)/f_D(x)).
\]
On acceptance set the continuous side equal to \(x\). Otherwise repeatedly draw a point \(y\) from the continuous construction and accept it with probability \((1-f_D(y)/f_C(y))_+\). This is the usual overlap coupling. Its failure probability is \(\tfrac12\int|f_D-f_C|\), equal to the residual proposal's acceptance probability. Thus the unconditional expected number of residual proposals is one, unless the failure probability is zero, when that branch is never entered. Equation (7) bounds the mismatch by \(k3^k e^{-H^2/2}\).

The density ratios and positive parts are computed by certified intervals and fresh uniform thresholds. Their denominator lower bounds supply \(O(k)\) guard bits. At precision \(b\), an unresolved threshold has probability at most a constant times \(2^{-b}\) after those guards, so the extra precision has a geometric tail. This also covers an acceptance probability exactly zero or one; no equality oracle is required. Cost and acceptance can be correlated within a trial: fresh independent proposals still give expected total cost equal to mean trial cost divided by acceptance probability, and the outer mismatch event pays that denominator. Locate the block containing \(Nv\) once when factors become available and cache its endpoints. It has at most \(N+1\) possible cuts on the uniform \(v\)-tape; \(O(L)\) initial guard bits give a geometric unconditional refinement tail. This one-time decoding cost can be charged in full, even when its use depends on the proposed output word. Public phases \(r_iA\) use \(O(\log(2+r_i))\) extra guards; fresh independent anchors control the subsequent half-bit boundary comparisons.

The retained discrete integer and normals can now be coupled to the actual records. For each \(i\), the standardized normal for the binomial pilot count is \(Z_{i0}\). The exact local normal/count overlap coupling may be run in this orientation: start with the normal, use the overlap density, and on failure sample the residual count. It is the symmetric version of the existing count-first coupling, with the same average work and error. Conditional on the resulting \(D_i\), couple the three subsequent waits to three further independent standard normals \(Z_{i1},Z_{i2},Z_{i3}\). All these constructions are independent between records given \(T\). [Local binomial and negative-binomial couplings](critical-shared-menon-lags-and-a-gaussian-comparison.md#a-local-gaussian-coupling-for-two-count-laws)

Write \(b_i=B/(r_iP)\) and \(\tau_T=\sqrt T/P\). The same calculations as in the individual-dilation source give failure probability \(O_R((r_iG)^{-2/5})\) for the local count comparisons. On matches,
\[
 b_iD_i=r_iT/(PB)+\tau_T\sqrt{1-B^{-2}}Z_{i0}+O(b_i),\qquad
 |b_i\sqrt{D_i}-\tau_T|=O_R(b_i|Z_{i0}|+b_i^2).
\]
Each normalized gap wait is within half a residue step of its matched normal. Since \(|\tau_T-\tau|=O_R(G^{-1})\), replacing its coefficients by \(\tau\) costs \(O_R(G^{-1})\) in mean circle distance. These estimates are uniform over positive binary \(r_i\). Their unconditional normal moments are unchanged by the later torus coupling; indicators of exceptional events may be dropped in bounding nonnegative error terms.

For the public reference record use an independent uniform circle anchor and three successive displacements
\[
                           \Theta'_i+\tau Z_{iu},\qquad 1\le u\le3.      \tag{8}
\]
When the two phase vectors match, these agree with the discrete Gaussian displacements just used. Cropped uniform anchors and the actual deadlines contribute \(O_R(G^{-1})\) or smaller error per record, with the original \(K_i\). Testing a half-circle against its independent uniform anchor costs at most twice the displacement error. Consequently, conditional on any retained interior \(v\), this is a known-factor coupling of the complete physical bank and the public reference bank with
\[
 \Pr(\text{banks differ})\le e
     =C_R k(G^{-2/5}+G^{-1})+k3^k e^{-H^2/2},                            \tag{9}
\]
using a computable upper bound with a suitable effective constant. The actual \(T\), actual binomial quotas, and all physical deadlines are retained on the physical side. In particular the proof does not require a posterior draw of \(T\) from an already disclosed reference word.

Conditional on all reference phases, the independent wrapped normal at each new site has density at least \(1/16\), while the first half-bit is fair. Every four-bit word therefore has probability at least
\[
                        \rho=\tfrac12(1/32)^3=2^{-16}.
\]
Every whole-bank word has conditional reference probability at least \(\rho^k\), also after averaging the phases and their common Haar variable. Let \(\gamma=2^{-\lfloor(\log_2G)/10\rfloor}\). Under (2), (9) is at most \(\gamma\rho^k/4\) for all sufficiently large inputs: indeed \(k\rho^{-k}\le G^{1/5}\), leaving an additional fixed negative power of \(G\). The required initial cutoff is independent of \(k\) subject to (2).

## Correcting the whole bank and charging its work

Fix \(v\), and write \(\nu_y\) for the public probability of a bank word \(y\). The public sampler draws the one Haar phase and the normals in (8); it needs neither the factors nor values of \(\nu_y\). Draw such a word \(y\), and open an independent \(\gamma\)-gate. On closure return \(y\). On opening factor \(n\), if the order tests did not already do so.

Let \(d_y=\Pr(Y=y,X\ne y)\) in the known-factor coupling above, and \(e_* =\Pr(X\ne Y)\). Generate a coin of bias \(d_y/\nu_y\) by drawing coupled trials until their reference word is \(y\), then testing mismatch. It has bias at most \(\gamma/4\), by (9) and the word floor. A fixed-gap linear Bernoulli factory amplifies it by \(1/\gamma\). If that coin succeeds, replace the proposed word by the physical word from a fresh coupled trial conditional on mismatch; otherwise retain the proposed word. The removed mass at word \(y\) is exactly \(d_y\), and the redistributed mass is \(\Pr(X=x,X\ne Y)\). The returned bank therefore has precisely the physical law, including all correlations across records. [Exact word correction and fixed-gap factory](shared-process-pair-count-increments-at-elapsed-success-offsets.md#exact-finite-law-correction-when-reference-atoms-can-vanish)

The amplification costs \(O(1/\gamma)\) input coins. The conditional-reference coin costs \(1/\nu_y\) coupled trials on average, and its branch is reached with probability \(\gamma\nu_y\). Summing over the \(16^k\) possible words bounds this unconditional coupled-trial charge by \(O(16^k)\). The final mismatch-conditional retry is reached with total probability \(e_*\), paying its \(1/e_*\) mean trial count; it is not invoked if \(e_*=0\). This calculation does not assume that trial cost is independent of its output. The trials are fresh when initiated. The established factory's auxiliary bit work has polynomial overhead in the written precision and \(\log(1/\gamma)\).

On size one, draw the original uniform \(T\) directly and compute all records. On either larger grid, retain one uniform \(T\) and use the all-zero bank as reference. Conditional on \(T\), any nonzero bit has probability at most
\[
                         e_1=\sum_i4(s+1)^2/K_i.
\]
A \(\min(1,2e_1)\)-gate, followed by the usual fixed-gap any-hit correction and conditional nonzero-bank draw, restores the exact physical law. Its unconditional reach pays the latter rejection. All records in such a coupled trial use the same retained \(T\). [Larger-grid correction](individual-integer-dilations-of-one-retained-pair-clock.md#conditional-simulation-at-the-requested-multiple)

Choose the original role uniformly. The order-test setup costs \(S^{O(k+1)}\); a discovered factor completes the two-prime input and permits direct sampling. Otherwise complete factorization is invoked only on gates of total probability \(O_R(G^{-1})+\gamma+2e_1\). An unconditional verified factoring algorithm has expected cost \(n^{o(1)}\), so these fixed inverse powers pay that expense. The known-factor Fourier coupling, physical completion, and finite-word correction cost \(S^{O(k+1)}\) in unconditional expectation. For growing \(k\), the geometric precision tails still obey this bound: moments of \((S+j)^{C(k+1)}\) against \(2^{-j}\) are \(S^{O(k+1)}\) because \(S\ge k+1\). Binary scales enlarge bit heights but no numerical horizon or period inventory. [Verified factoring bound and arithmetic guards](sampling-product-congruences-by-prime-size.md)

The output is one exact finite bank sharing a physical integer pilot. The known-factor overlap coupling does not express that pilot as a fixed function of the ordinary public Haar tape. Nevertheless bounded-depth posterior completion is acquired by the following exact observable rejection argument.

## Arbitrary adaptive bases through a supplied depth bound

The external root supplied this corollary after the finite-bank proof. Let a caller choose each next positive integer scale from the preceding returned four-bit words and its private randomness. Assume a deterministic bound of at most \(k\) records, and a deterministic pathwise bound \(S\) on the written size of every resulting scale list, including the original input. Keep the same fixed period and physical session law. For growing \(k\), impose (2). Then this adaptive session has an exact sampler of expected bit work \(S^{O(k+1)}\), in addition to the caller's work. In particular fixed depth and polynomially written bases give polynomial expected work, even when the bases are previously unseen.

At the next request, let \(h=(y_1,\ldots,y_{i-1})\) be the observed history and let \(r_1,\ldots,r_i\) be the scales actually selected along it. Independently invoke the finite-bank sampler on this entire written list until its first \(i-1\) words equal \(h\). Return its last word. The full static bank uses one shared latent integer and grid. Conditioning it on the matching history therefore supplies exactly the physical conditional next-word law. Induction proves equality of the complete adaptive transcript law with one physical session. Resampling a latent state from this posterior does not change the law of a session whose latent state was retained; neither the state nor a factor is returned by this operation.

For the expected-work bound, condition on the caller's complete private tape, making its scale choices and stopping decisions deterministic functions of the history. For any reached history \(h\) of length \(i-1\), write \(p_h\) for its probability in the physical adaptive experiment. The probability of the same prefix in the static bank at the scales selected along \(h\) is also exactly \(p_h\). The scale choices on this particular event agree at every earlier step. Histories with \(p_h=0\) are never reached.

Let \(C_h\) be the unconditional expected work of one static-bank attempt on that list. The attempts are fresh and independent. Even though their work can depend on their output, the mean work through the first matching attempt is \(C_h/p_h\): the event of initiating an attempt depends only on previous attempts. Multiplying by the actual reach probability \(p_h\) leaves \(C_h\). There are at most \(16^{i-1}\) histories at this depth, and the static theorem gives a uniform bound \(C_h\le S^{C(i+1)}\) for an absolute constant \(C\) after the fixed physical constants are chosen. Consequently total expected work is at most
\[
             \sum_{i=1}^k16^{i-1}S^{C(i+1)}=S^{O(k+1)}.                 \tag{10}
\]
Stopping early only removes histories from this sum. Integrating over the private tape preserves the same bound. No lower bound on a positive history probability is needed, and no hidden uniformity assumption is made about output-dependent trial cost.

This argument prices the numerical depth explicitly. It does not turn the rejection probability of one prescribed rare history into a constant, and it does not imply a bound depending only on the mean of an unbounded stopping depth. In particular, using the receiver's entire \(O(\log n)\)-scale menu with (10) does not preserve the desired quarter-exponent cost. Contracting the many local-order alias tests, or finding a further coherent posterior construction, remains a separate task. Neither the finite-bank theorem nor its bounded-depth adaptive extension establishes the all-input \(L_n[1/4,O(1)]\) factorization target.
