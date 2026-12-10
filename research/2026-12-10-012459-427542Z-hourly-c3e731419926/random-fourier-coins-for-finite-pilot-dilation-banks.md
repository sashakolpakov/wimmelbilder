# Random Fourier coins for finite pilot dilation banks

A smoothed finite-grid phase can be sampled by testing one randomly chosen integer alias at a time. The test either certifies the alias absent or discovers enough factors to decide it exactly. A positive density floor then converts the signed Fourier sample into an ordinary acceptance coin. This replaces a Fourier cube of size polynomial-to-the-bank-depth by expected work exponential only in the numerical depth. Independent physical correction flags, assigned before any output, remove the previous growing-depth restriction.

The Fourier construction and its physical use were developed jointly with ROOT and the norm-one and independent-review branches. The totient exclusion below is the norm-one branch's all-input extension; the adaptive observable-prefix argument was supplied by the external root in the [earlier finite-bank source](arbitrary-written-dilation-banks-certified-by-local-order-tests.md).

## The all-input physical experiment and theorem

Let \(n\ge3\) be odd, \(L=\lceil\log_2(2n)\rceil\), and choose an even \(M\asymp n^{3/2}\) under fixed known bounds. Put \(P=4M,\ N=M^2\), and supply a positive binary integer \(J\). Set \(B=\varphi(n)\). A native trial samples a uniform unit modulo \(n\) and succeeds if that unit is one, so its success probability is \(1/B\). Retain a uniform integer \(U\in[JN,2JN)\) for the session.

At a positive binary scale \(r\), independently between records conditional on \(U\), form
\[
 T_r=\lfloor r^2U/J\rfloor,\quad D_r=1+\operatorname{Bin}(T_r,B^{-2}),
 \quad H_r=2r^2N+1,\quad
 K_r=5^{16}\bigl(16nrP(4H_r+1)\bigr)^8.
\]
Use a fresh native waiting path with success times \(W_j\), and return the four bits
\[
 \mathbf1\{W_j\le j(n+1),\ [W_j]_{rP}<rP/2\},
                   \qquad j=K_r+iD_r,\quad 0\le i\le3.                 \tag{1}
\]
Only these bits are returned. The actual finite-mesh pilot is common to all records; their counts and waiting paths are otherwise conditionally independent. This is the [native finite-pilot experiment](native-unit-trials-and-finite-pilot-factor-recovery.md).

**Theorem.** For a written list of \(k\) scales, (1) has an exact classical sampler of expected bit cost
\[
                     \exp(O(k))\,S^{O(1)},\qquad
 S=L+\log_2(2J)+k+\sum_{i=1}^k\log_2(2+r_i).                           \tag{2}
\]
The polynomial exponent is absolute after fixing the scale bounds for \(M\). There is no energy condition, numerical upper bound on the scales or mesh, or additional growing-\(k\) restriction. The empty list is trivial.

The same bound holds for adaptive scales through a deterministic depth bound \(k\), with a deterministic pathwise bound \(S\) on the written size of every resulting list. The caller's work is additional. No factor, pilot, Gaussian phase, or correction flag is part of the output.

The balanced semiprime four-role experiment also satisfies (2), with its own parameters and local-order test specified below. In particular, when written lengths are polynomial in \(L\), a deterministic depth \(k=O(Q)\), \(Q=(\log n)^{1/4}(\log\log n)^{3/4}\), is paid within \(\exp(O(Q))\). This is a source theorem. It does not supply the full logarithmic-depth factor receiver within that cost, and does not establish the all-input \(L_n[1/4,O(1)]\) factorization target.

## Exact totient aliases without a factor list

For every written nonzero integer \(d\), an expected-polynomial algorithm either completely factors \(n\), or certifies
\[
                              \varphi(n)\nmid d.                       \tag{3}
\]
Use \(|d|\). Maintain unresolved divisors \(c\) of \(n\), resolving primes and perfect powers by exact primality and integer-root algorithms and recursively resolving a perfect-power base. At a remaining \(c\), sample a uniform unit \(a\bmod c\). If \(a^d\ne1\bmod c\), this is a certificate: \(\lambda(c)\nmid d\), whereas \(\lambda(c)\mid\varphi(c)\mid\varphi(n)\). Otherwise write \(d=2^vt\), \(t\) odd, and inspect the gcds of \(a^{2^jt}-1\) with \(c\), \(0\le j\le v\), obtaining powers by successive squaring. Split on a proper gcd, and retry if none occurs.

If \(\lambda(c)\nmid d\), the \(d\)-power map has a proper kernel in the finite abelian unit group, so an explicit witnessing inequality occurs with probability at least \(1/2\). If \(\lambda(c)\mid d\), all local odd order parts are killed. An unresolved \(c\) has at least two distinct odd prime bases. Two independent local 2-primary order exponents disagree with probability at least \(1/2\), because the maximal atom of the order-exponent distribution in a nontrivial cyclic 2-group is at most \(1/2\). Such a disagreement gives a proper gcd on the ladder. Thus each node has a uniformly positive chance of a certificate or split, and there are \(O(L)\) splits and perfect-power reductions. Uniform unit sampling costs polynomial work since \(c/\varphi(c)\le L+1\). The full expected bit cost is polynomial in \(L+\log(2+|d|)\). No factorization of \(d\) is used, and absence is never inferred from failed trials.

For the native grid put \(q_0=JP\varphi(n)\). Given any integer \(d\), its alias bit \(\mathbf1_{\{q_0\mid d\}}\) is now available at polynomial expected cost. At \(d=0\) it is one. Otherwise an exclusion (3) makes it zero; a returned complete factorization determines \(q_0\) and permits the exact divisibility test. Cache any discovered factors. A mid-computation factor discovery changes only how subsequent bits are computed: it must not abort or replace the current random acceptance experiment.

## One random Fourier mode gives an exact density sample

The following lemma separates the analytic operation from the arithmetic certificate. Suppose \(q_0\) is a fixed, possibly hidden positive integer, and every written integer \(d\) has an exact alias-bit algorithm of polynomial expected cost in its written size, as above. For written integers \(r_1,\ldots,r_k\) and \(1/4\le\tau\le\sqrt2/4\), consider
\[
 \Theta_i=r_i V/q_0+\tau Z_i\pmod1,\qquad
 V\ \text{uniform modulo }q_0,\quad Z_i\ \text{independent standard normal}.
\]
Assume \(\tau\) is supplied by a computable tape whose requested precisions have polynomial cost; below it is \(\sqrt v/4\) for a uniform \(v\in[1,2)\). The joint torus density is the absolutely convergent series
\[
 f_D(\theta)=\sum_{h\in\mathbb Z^k}
       e^{-2\pi^2\tau^2\|h\|^2}
       \mathbf1_{\{q_0\mid d(h)\}}\cos(2\pi h\cdot\theta),
       \qquad d(h)=\sum_i h_i r_i.                                    \tag{4}
\]
The cosine form uses the symmetry \(h\leftrightarrow-h\). Its integral is one, including when the scales share factors with \(q_0\). Each one-dimensional wrapped normal has density at least \(1/16\) in this range of \(\tau\), from its nearest lift. Also
\[
              16^{-k}\le f_D(\theta)\le3^k,                            \tag{5}
\]
since \(\sum_{j\in\mathbb Z}e^{-2\pi^2\tau^2j^2}
 \le\sum_j e^{-j^2}<3\).

For each coordinate independently draw \(h_i\) with public mass
\[
                              q(j)=2^{-|j|}/3,\quad j\in\mathbb Z.
\]
This is sampled by choosing zero with probability \(1/3\), and otherwise a fair sign and a positive geometric variable with success probability \(1/2\). Retain \(h_i\) with probability
\[
                         2^{|h_i|}e^{-2\pi^2\tau^2h_i^2}.              \tag{6}
\]
It is at most one since \(2\pi^2\tau^2\ge\pi^2/8>\log2\). At \(h_i=0\) the decision is identically acceptance. If any coordinate rejects, set \(Y=0\). Otherwise obtain the exact alias bit at \(d(h)\) and set
\[
              Y=\mathbf1_{\{q_0\mid d(h)\}}\cos(2\pi h\cdot\theta).
\]
Then \(|Y|\le1\), and retained vectors have mass
 \(3^{-k}e^{-2\pi^2\tau^2\|h\|^2}\). Consequently
\[
                   \mathbb EY=f_D(\theta)/3^k=:m(\theta),
                  \qquad 48^{-k}\le m(\theta)\le1.                    \tag{7}
\]
No theta-series normalizer or normalized discrete-Gaussian sampler is assumed.

A fresh uniform threshold applied to \((1-Y)/2\) gives a coin of mean \(p_\theta=(1-m(\theta))/2\). Apply the linear Bernoulli factory with multiplier two and gap \(\epsilon=48^{-k}\); complement its output. This gives an exact coin of mean \(m(\theta)\). [Huber, *Nearly optimal Bernoulli factories for linear functions*, Theorem 1 and §2](https://arxiv.org/pdf/1308.1562) bounds its mean input-coin calls by \(19/\epsilon\), including endpoint probabilities. The auxiliary bit invoice for this shrinking gap is recorded next.

Propose \(\theta\) uniformly on the \(k\)-torus and accept by this \(m(\theta)\)-coin. Its mean acceptance is exactly \(3^{-k}\), and the accepted density is \(f_D\). Thus (4) is sampled exactly in \(\exp(O(k))\) expected polynomial bit work in the written inputs. The accepted continuous coordinates are represented by their underlying uniform tapes and can be refined when later comparisons require them.

## Shrinking-gap factory and precision invoice

Here the factory gap is exponentially small in \(k\), so a bound on input flips alone would not suffice. A direct implementation of Huber's martingale walk has polynomial expected auxiliary bit work in \(1/\epsilon\) and the written sizes. One may take \(\epsilon_0=\min(\epsilon,1/2)\), stage gaps \(\epsilon_j=\epsilon_0/2^j\), barriers \(K_j=4.6/\epsilon_j\), and parameters
\[
                   C_j=2\prod_{h<j}(1+\epsilon_h/2)<4.
\]
These are rational numbers of height \(O((j+1)(\operatorname{bitlen}\epsilon_0+j+1))\) in the present rational-gap application. At a stage, test the barrier before taking another walk step. Below the barrier the exponent walk has increment \(-1+(1-Z)G\), where \(Z\) is the input \(p_\theta\)-coin and \(G\) is geometric of mean \(C_j/(C_j-1)\le2\). Its positive drift is
\[
                   (1-C_jp_\theta)/(C_j-1)\ge\epsilon_j/3.
\]
The upper overshoot has bounded mean. A reached stage therefore has \(O(\epsilon_j^{-2})\) expected steps; one can obtain the bound by stopping the positive-drift walk at zero or the barrier and using the mean overshoot. If the barrier is already exceeded at entry, no walk is needed.

On an upper exit of exponent \(i\ge K_j\), the continuation probability is \((1+\epsilon_j/2)^{-i}\). Since \(\log(1+x)\ge x-x^2/2\) and \(\epsilon_j\le1/2\), it is at most \(e^{-2.0125}<0.137\). Implement this rational power as an early-failing AND of \(i\) coins of bias \((1+\epsilon_j/2)^{-1}\). Its mean elementary-coin count is at most \(1+2/\epsilon_j\), independent of the numerical exponent \(i\); retain only a binary counter. This gate is performed once per reached stage, not once per walk step. Geometric overshoots have exponential tails, and all counter and rational-coin bit costs have polynomial moments in the stage index and the initial written lengths. Summing
\[
             \sum_{j\ge0}0.137^j\,4^j\,\operatorname{poly}(j)
                         \,\epsilon_0^{-O(1)}
\]
proves the required polynomial-in-\(1/\epsilon_0\) auxiliary bound. The barrier-at-entry convention uses the same two martingale transitions as Huber's §2.3 and preserves the factory law.

The Fourier proposal has geometric integer tails. Exact alias tests therefore have polynomial mean work in \(S\), even after weighting by any fixed polynomial in the random exponent length. Exponential and cosine decisions use certified intervals and independent uniform thresholds. At precision \(b\), threshold ambiguity is \(O(2^{-b})\); evaluation needs polynomial work in \(S+b+\sum_i|h_i|^2\). Fresh thresholds pay these precision tails also with \(\theta,\tau\) held fixed, so no Diophantine separation assumption for a nearly zero cosine or exponent is needed. A retained factor cache leaves each alias result deterministic and can only reduce the uniform cost bound.

Within a density-rejection attempt, arithmetic cost can correlate with its acceptance. Independent fresh attempts still have mean total cost equal to mean attempt cost divided by acceptance probability; the latter is \(3^{-k}\). Refining the accepted phase tape later has at most an additional exponential-in-\(k\) charge under the same rejection bound. Hence every analytic, integer, and auxiliary random-bit cost in the phase lemma is \(\exp(O(k))S^{O(1)}\).

## Assigning physical corrections before returning records

We now implement (1). Draw \(v\) uniformly on \([1,2)\). Conceptually cut \([JN,2JN)\) at multiples of \(q_0=JPB\), select the block containing \(JNv\), and take \(U\) uniformly from its integer sites. Length-weighted selection makes \(U\) uniform on the original interval, and
\[
                         |U/(JN)-v|\le PB/N=O(n^{-1/2}).               \tag{8}
\]
If \(v\) is within \(Pn/N\) of an endpoint, factor and perform the original physical draw with this same block law, allowing a clipped block. This public event has probability \(O(n^{-1/2})\). Outside it every possible block is full; its left endpoint is a multiple of \(q_0\). Put \(\tau=\sqrt v/4\).

At fixed \(v,U,r\), define a Gaussian reference word from an independent uniform circle anchor and three successive displacements
\[
                    rU/q_0+\tau(Z_0+Z_i),\qquad 1\le i\le3.           \tag{9}
\]
The [native conditional comparison](native-unit-trials-and-finite-pilot-factor-recovery.md#uniform-comparison-for-the-native-trial), followed by (8), gives a computable known-factor coupling of this word \(\nu\) and the exact physical word \(\mu\), with mismatch at most \(C n^{-1/5}\), uniformly in every written \(r,J\) and every allowed \(U,v\). It includes the pilot floor, the exact count law, the cropped anchor, and all deadlines. The primitive comparisons are the [local binomial and negative-binomial couplings](critical-shared-menon-lags-and-a-gaussian-comparison.md#a-local-gaussian-coupling-for-two-count-laws). Every one of the sixteen reference words has probability at least
\[
                     \rho=\tfrac12(1/32)^3=2^{-16},                  \tag{10}
\]
even after fixing its shared displacement before the three independent wrapped noises.

Choose \(\gamma=2^{-\lfloor L/32\rfloor}\). For all sufficiently large \(n\), independently of \(k,J,r\), the mismatch is at most \(\rho\gamma/16\). A fixed bounded initial range can be factored directly. The following local residual sampler has conditional mean work \(O(\gamma^{-1})\operatorname{poly}(S)\):
\[
                              R=\nu+(\mu-\nu)/\gamma.                 \tag{11}
\]
For completeness, in a coupled trial let \(a_y=\Pr(X=y,Y\ne y)\) and \(d_y=\Pr(Y=y,X\ne y)\), where \(X\sim\mu,Y\sim\nu\). Propose \(y\sim\nu\) and accept with probability
\[
                 \tfrac12\{1+a_y/(\gamma\nu_y)-d_y/(\gamma\nu_y)\}.
\]
The two ratios are at most \(1/16\). They are sampled by scaling the appropriate unconditional mismatch-event coin by \(1/\gamma\), racing it against a reference \(y\)-coin, and using the fixed-gap odds factory; the reference probability is at least \(\rho\). The acceptance averages \(1/2\) and gives (11). Only actual coupled samples and reference samples are used. Their fixed-gap factory and output-dependent retry invoice are those of the [conditional residual construction](persistent-pilot-records-on-one-pair-count-grid.md#correcting-and-retaining-the-physical-pilot).

Preassign \(k\) independent flags of probability \(\gamma\), before generating any returned word. If any flag opens, factor before the outputs, decode the block, and sample its actual uniform \(U\). At every unflagged record draw the reference (9); at every flagged record draw (11), all independently given \(U,v\). The mean number of flagged residual calls is \(k\gamma\). The probability of needing this full factorization is at most \(\min(1,k\gamma)\).

If no flag opens, the required law is the bank consisting entirely of (9), integrated over that same uniform block integer. Its shared-displacement vector
\[
                  (r_iU/q_0+\tau Z_{i0}\bmod1)_{i=1}^k
\]
has exactly density (4), now sampled by the random-Fourier algorithm. Append fresh independent \(Z_{i1},Z_{i2},Z_{i3}\) and independent anchors. This supplies the exact integrated all-reference law, with no reconstruction of a posterior \(U\) from a returned word or a Gaussian phase.

For fixed \(v,U\), averaging the product of independent flagged kernels gives
\[
             \prod_i\bigl((1-\gamma)\nu_i+\gamma R_i\bigr)
                                  =\prod_i\mu_i.                    \tag{12}
\]
Integrating its block law proves exactness of the complete physical bank. The no-flag implementation integrates the identical product of \(\nu_i\). In particular, if a random Fourier alias test happens to reveal factors on that branch, continue to sample the same Gaussian bank; replacing it by a physical bank at that point would violate (12).

The [verified complete-factorization bound](sampling-product-congruences-by-prime-size.md) supplies expected \(F(n)=n^{o(1)}\). Thus the endpoint and preflag factoring charge
\[
              O\bigl(n^{-1/2}+\min(1,k\gamma)\bigr)F(n)
                        \le\operatorname{poly}(S).
\]
The mean residual-call work is \(k\gamma\cdot O(\gamma^{-1})\operatorname{poly}(S)\), also polynomial. There is no division by a \(16^{-k}\) whole-word atom. No restriction coupling \(k\) and \(n\) is needed: even when \(k\gamma\ge1\), the bound by \(k\gamma F(n)\) remains valid.

Decoding the block, when required, is charged once in full. The uniform \(v\)-tape has at most \(JN+1\) potential cuts, so \(O(L+\log(2J))\) initial bits give a geometric unconditional extra-precision tail. Written scales and quotas have polynomial bit height in \(S\); no numerical horizon is simulated. For the unflagged phase branch every final half-bit comparison has a fresh uniform anchor, giving uniform geometric precision tails after its increments are fixed. The fixed-dimensional physical and residual comparisons have the corresponding bounds from their cited constructions. The phase cost and these charges prove (2).

## Balanced four-role banks

For \(n=pq\), distinct odd \(p<q\le Rp\) with fixed known \(R\), use \(G=\lceil n^{1/4}\rceil\), \(s=\lceil\sqrt n\rceil\), even \(M\asymp G^3\), \(P=4M,\ N=M^2\). Choose the grid role uniformly from \(1,p-1,q-1,\varphi(n)\), retain \(U\) uniformly on \([JN,2JN)\), and use the same \(T_r,D_r,H_r,K_r\) with deadlines \(js\). This is the [finite-mesh four-role experiment](gaussian-smoothing-for-adaptive-dilations-of-one-finite-pilot.md). Its arbitrary finite bank also has cost (2), with constants depending on \(R\).

Choose the abstract role before the sampler; it need not expose the unknown grid. For the smaller role, use the exact local-order test of the [earlier bank source](arbitrary-written-dilation-banks-certified-by-local-order-tests.md#a-nonzero-written-exponent-can-be-certified-or-split): for each nonzero \(d\), either factor \(n\), or certify both \(p-1\nmid d\) and \(q-1\nmid d\). The gcd-one certificate from a random unit's \(d\)-th power, and the 2-adic ladder on gcd \(n\), terminate in polynomial expected work. This is stronger than (3) and is necessary here: a totient-only exclusion does not rule out a smaller-role alias. Once factors are known, decide the alias \(JP(p-1)\mid d\) for the already chosen role.

After the usual tests of \(s,s+1\), the smaller role has \(B\asymp_R G^2,\ B\le s-2\). The endpoint strip has width \(Ps/N=O_R(G^{-1})\), and the conditional physical mismatch is \(O_R(G^{-2/5})\). Take the dyadic flag \(\gamma=2^{-\lfloor\lfloor\log_2G\rfloor/8\rfloor}\). The phase lemma and preflag proof (9)--(12) apply verbatim, now with this local-order alias algorithm. The size-one role is simulated directly. The two larger roles use the retained-pilot zero-word correction: any nonzero bit at a record has probability at most \(4(s+1)^2/K_r\), and its positive correction and conditional nonzero completion have the paid invoice in the [finite-mesh source](capped-dilations-on-one-finite-menon-pilot.md#the-factorization-invoice). This costs polynomial work plus an inverse-power-in-\(n\) multiple of \(kF(n)\). All counts and paths remain fresh given the one common role and pilot. This proves the four-role version without a new whole-bank positivity restriction.

## Adaptive requests through a supplied depth

Let the caller choose the next scale from its prior returned four-bit words and private randomness, with deterministic depth bound \(k\) and pathwise written-size bound \(S\). At depth \(i\), run a fresh static sampler on the actual list \(r_1,\ldots,r_i\) until its first \(i-1\) words equal the observed history, and return its last word. This gives exactly the physical conditional next-word law at the retained finite pilot. It applies to both physical experiments above.

Condition on the caller's private tape. A reached history \(h\) has probability \(p_h\) equal to that prefix's probability in the static bank at the scales selected along \(h\). If one fresh static attempt costs \(C_h\) in expectation, then the expected cost through its first match is \(C_h/p_h\). This identity holds even if attempt cost and output are correlated: reaching an attempt depends only on previous fresh attempts. Multiplication by the actual history-reach probability cancels \(p_h\). At depth \(i\) there are at most \(16^{i-1}\) histories, while \(C_h\le\exp(O(i))S^{O(1)}\) uniformly. Hence
\[
                 \sum_{i=1}^k16^{i-1}\exp(O(i))S^{O(1)}
                                  =\exp(O(k))S^{O(1)}.               \tag{13}
\]
Zero-probability histories are never reached; early stopping only removes terms. Averaging the caller's tape preserves the bound. No lower bound on the mass of one specified history is asserted, and no bound in terms only of the mean of an unlimited stopping depth follows.

The improvement is a sampled-alias contraction with a paid positive normalization, together with local preassigned physical correction. It does not enumerate low Fourier aliases and does not return the hidden pilot. The finite-pilot receivers still demand more coherent observations than the quarter-cost depth guarantee presently supplies. A further source or receiver improvement is required for the stated all-input factoring goal.
