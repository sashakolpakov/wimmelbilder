# Continuous dyadic-neighbor posteriors by cell mixtures

The continuous Haar posterior remains exactly samplable when each dyadic address has its two immediate neighbors. A polynomial number of public cells reduces the likelihood to ordinary dyadic filters, with a constant multiplicative envelope. This extends the [continuous dyadic Gaussian posterior contractor](continuous-dyadic-gaussian-posteriors-by-binary-filtering.md); it does not replace a hidden finite grid by a continuous master.

Let \(k\ge1\), and let \(\mathcal I\) be any subset of
\(\{0,\ldots,k-1\}\times\{-1,0,1\}\). For every \((i,\delta)\in\mathcal I\), supply a wrapped Gaussian likelihood \(f_{i,\delta}\) with an arbitrary supplied angle and variance in \([1/16,1/8]\), as in the cited source. The parameter precision oracles, if used instead of rational inputs, have a supplied polynomial bit-cost bound. Define
\[
 L(a)=\prod_{(i,\delta)\in\mathcal I}
                     f_{i,\delta}((2^i+\delta)a),\qquad
 \pi(a)=L(a)\Big/\int_0^1L(u)\,du.                                    \tag{1}
\]
The factors are evaluations modulo one. An address zero, if included at \(i=0,\delta=-1\), is simply constant. There are at most \(3k\) factors.

**Theorem.** There is an exact sampler of the continuous density (1), producing consistent lazy binary digits in polynomial expected bit work in \(k\), the requested precision, and the effective input size. The construction evaluates its proposal's cell masses to arbitrary relative precision in polynomial bit work, and uses a uniformly bounded final rejection overhead. It makes no claim of a polynomial-in-precision evaluator for the final target normalizer merely from this rejection.

## A uniformly accurate public cell proposal

Choose \(b=\lceil\log_2(k+1)\rceil\), \(W=2^b\); then \(k+1\le W<2(k+1)\) and \(b\le k\). Divide \([0,1)\) into cells
\[
 I_j=[j/W,(j+1)/W),\qquad c_j=(j+1/2)/W,\quad 0\le j<W.
\]
For \(a=(j+t)/W\in I_j\), \(0\le t<1\), put
\[
 \begin{split}
 w_j&=\prod_{\substack{(i,\delta)\in\mathcal I\\i<b}}
                       f_{i,\delta}((2^i+\delta)c_j),\\
 G_j(t)&=\prod_{\substack{(i,\delta)\in\mathcal I\\i\ge b}}
                       f_{i,\delta}(2^{i-b}t+\delta c_j),\\
 \widetilde L(a)&=w_jG_j(t),\qquad Z_j=\int_0^1G_j(t)\,dt .
 \end{split}                                                         \tag{2}
\]
Empty products equal one. The identity \(2^ia=2^{i-b}(j+t)\) eliminates the integer part at every high level. Thus \(G_j\) is a genuine dyadic likelihood, with at most three Gaussian factors at each level.

There is an effective absolute constant \(D\) such that
\[
                       |(\log f_{i,\delta})'(x)|\le D                \tag{3}
\]
for every allowed kernel and every real \(x\). Indeed the kernels are at least \(1/16\), while their differentiated Gaussian Fourier series converge uniformly with an absolute bound. No derivative depends on an observation angle or on \(k\).

At a low level, the change in the argument from freezing \(a\) to \(c_j\) is at most \(|2^i+\delta|/(2W)\). At a high level only the neighbor term changes, by at most \(|\delta|/(2W)\). Consequently
\[
 \begin{split}
 |\log L(a)-\log\widetilde L(a)|
 &\le\frac{D}{2W}
 \left(\sum_{\substack{(i,\delta)\in\mathcal I\\i<b}}|2^i+\delta|
       +\sum_{\substack{(i,\delta)\in\mathcal I\\i\ge b}}|\delta|\right)\\
 &\le\frac{D}{2W}\{3(W-1)+2b+2k\}\le4D .                             \tag{4}
 \end{split}
\]
The bound uses only \(b\le k<W\), and is uniform at cell endpoints by either adjacent definition. Thus the discontinuities of the proposal between cells cause no loss of domination. Fix a public rational constant \(C_0\ge e^{4D}\). Then
\[
                  C_0^{-1}L\le\widetilde L\le C_0L.                  \tag{5}
\]
The constant can be conservative; it is independent of all input sizes.

## The actual proposal sampler

The dyadic contractor applies to \(G_j\) with at most three factors per level. To spell out the small extension, replace each Gaussian by its positive Fourier envelope of relative error \(O(1/k)\). Their product at one level has degree at most \(3H\), with \(H=O(\sqrt{\log(k+2)})\), and is bounded above and below by fixed positive constants. The normalized doubling filter then has degree at most \(6H\). Its forward normalization, binary backward choices and constant exact correction are precisely those of the cited theorem. Zero-factor levels use the constant kernel one. This gives an exact \(G_j/Z_j\) sampler and a fine absolute or relative evaluator for \(Z_j\), with polynomial bit work. For fine evaluations the truncation grows to \(O(\sqrt{\text{precision}+k+1})\), still polynomial.

Choose a cell with probabilities
\[
                          \Pr(J=j)=\frac{w_jZ_j}{\sum_{\ell=0}^{W-1}w_\ell Z_\ell}.
                                                                         \tag{6}
\]
Then sample \(t\) exactly from \(G_j/Z_j\), and return the proposal \(a=(j+t)/W\). Since \(da=dt/W\), this is exactly the density proportional to \(\widetilde L\), not a uniform choice of a normalized conditional cell. The factor \(Z_j\) in (6) is essential.

All cell masses are acquired. If \(m=|\mathcal I|\le3k\), the uniform Gaussian bounds give
\[
                          16^{-m}\le w_jZ_j\le3^m.                    \tag{7}
\]
There are \(W=O(k)\) cells. Their fine relative evaluations therefore require only \(O(k)\) normalization guards in an exact categorical draw. Cumulative weights and a fresh uniform threshold give a geometric precision tail after these guards and \(O(\log(k+2))\) further bits. This uses neither an unknown label nor a rare conditional cell oracle.

Finally accept the proposal with probability
\[
                            \frac{L(a)}{C_0\widetilde L(a)}.          \tag{8}
\]
This lies in \([C_0^{-2},1]\) by (5), so the expected number of proposals is at most the fixed constant \(C_0^2\). The accepted density is exactly (1). No value of the target normalizer in (1) is used in this step.

## Precision and scope

Every denominator in a single Gaussian or envelope ratio has a fixed positive lower bound. Products of at most \(3k\) factors require only \(O(k)\) extra bits, or may be evaluated through their logarithms. The integer frequencies have bit length \(O(k)\); multiplication of a lazy angle by \(2^i+\delta\) costs \(O(k)\) additional input precision, not \(2^i\) operations. The dyadic filter's normalized coefficients, inverse CDF, backward binary choices, and exact acceptance tests have the polynomial guards already proved in the cited source. The final categorical and rejection comparisons use independent uniform thresholds. Reading any requested \(b_{\rm out}\) digits of the returned \(a\) uses the chosen cell index and the corresponding digits of \(t\), with the same geometric boundary-refinement bounds. These facts give the stated polynomial expected bit invoice.

The true normalizer and the proposal normalizer obey the constant-factor bounds implied by (5). The acceptance probability in (8) is their ratio divided by \(C_0\). An exact acceptance coin alone does not turn that ratio into a fine scalar reading at polynomial cost in the number of accuracy bits; no such inference is made here. Fine cell masses are supplied by the dyadic contractor, while (8) corrects the final law without evaluating its normalizer.

This is a posterior on a continuous Haar master with public dyadic-neighbor likelihoods. The physical finite-pilot problem instead has the master on an unknown grid of denominator \(JPB\). Neither the cell decomposition nor the final acceptance computes that denominator, its grid masses, or a coherent rounding to its sites. They provide a positive continuous reference and conditional sampler for investigating that remaining operation. The all-input \(L_n[1/4,O(1)]\) factoring objective is not established by this source.

## A direct fine scalar and a supplied-grid extension

The preceding posterior theorem does not infer a fine normalizer from its acceptance coin. A separate finite carry contraction acquires that scalar for the same likelihood (1).

**Additional theorem.** The continuous normalizer \(Z=\int_0^1L(a)\,da\) has a polynomial-bit-cost evaluator to any requested absolute or relative accuracy. More generally, supply a positive integer \(Q_0\), and put
\[
 Z_{Q_0}=\frac1{Q_0}\sum_{u=0}^{Q_0-1}L(u/Q_0),\qquad
 \mathcal R=1+2^k/Q_0 .
\]
The scalar \(Z_{Q_0}\) has a fine absolute or relative evaluator in work polynomial in \(k\), the input sizes, the requested accuracy bits, and the numerical value of \(\mathcal R\). The corresponding discrete posterior is exactly samplable at a polynomial cost in those same quantities. At a factoring input \(n\), put \(Q=(\log n)^{1/4}(\log\log n)^{3/4}\). A supplied-grid overshoot \(\mathcal R\le\exp(O(Q))\) stays within that exponential budget, apart from the stated polynomial factors. The integer \(Q_0\) is supplied, not recovered by these algorithms.

### A bounded carry recurrence for any written coefficient

At first replace each Gaussian factor by its positive degree-\(H\) envelope, now with an accuracy chosen for the requested scalar precision. Write the resulting finite product as
\[
 L_H(a)=\prod_{(i,\delta)\in\mathcal I}
          \sum_{|h|\le H}a_{i,\delta}(h)e^{2\pi ih(2^i+\delta)a}.
                                                                    \tag{9}
\]
All coefficients are computable complex numbers, with their conjugate symmetry retained. A missing factor contributes only \(h=0\) of weight one. For each level precompute
\[
 A_i(u,v)=
 \sum_{\substack{\sum_\delta h_\delta=u\\\sum_\delta\delta h_\delta=v}}
                       \prod_\delta a_{i,\delta}(h_\delta),
 \qquad |u|\le3H,\quad |v|\le2H.                                    \tag{10}
\]
At most three labels occur at one level, so this takes \(O(H^3)\) operations per level. A full coefficient has exponent
\[
                        D=\sum_i2^iu_i+\sum_i v_i.                  \tag{11}
\]

For a written integer \(D\), its coefficient in \(L_H\) is acquired by the following dynamic program. Initialize one state of weight one at
\[
            (c,w)=(V-D,V)\quad\text{for each integer }|V|\le2kH.
 \]
At level \(i\), for every pair \((u,v)\) in (10), make the transition
\[
                    (c,w)\longmapsto((c+u)/2,w-v)                  \tag{12}
\]
with multiplier \(A_i(u,v)\), only when \(c+u\) is even. After all \(k\) levels take the weight at \((c,w)=(0,0)\).

Indeed, an accepted path has \(V=\sum_i v_i\) from its second coordinate, and
\[
                         2^kc_k=V-D+\sum_i2^iu_i
\]
from its first. Its terminal condition is exactly (11). Conversely every Fourier label vector of exponent \(D\) has precisely one valid initial \(V\). All parity tests in (12) hold on that path because its remaining higher binary terms make each preceding partial numerator divisible by the required power of two. Thus the program counts each contribution once, with its actual signed complex weight; it does not replace coefficients by absolute values.

Only polynomially many states are needed. The second coordinate has magnitude \(O(kH)\). At depth \(i\), the first lies within \(O(kH)\) of the known rational center \(-D/2^i\), by (12) and \(|u|\le3H\). Represent these integer states relative to \(\lfloor-D/2^i\rfloor\); their number is \(O((kH+1)^2)\), irrespective of the numerical size of \(D\). Each coordinate has bit length polynomial in \(k+\log(2+H)+\log(2+|D|)\). There are \(O(H^2)\) transition pairs at a state. This is a polynomial-size computation, not an enumeration of all Fourier labels.

The sum of absolute outgoing weights in (10) is bounded by a fixed constant, because each Gaussian envelope has bounded absolute Fourier sum and at most three factors occur. Round the finite complex arithmetic with certified error. The total absolute error can grow by at most a constant to the power \(k\), times the polynomial state count. Hence \(b+O(k+\log(k+H+2))\) coefficient bits suffice for \(b\)-bit accuracy of one coefficient. Cancellation creates no inverse-small-value division.

### Continuous and supplied-grid traces

For the continuous trace, the required finite value is the coefficient at \(D=0\). For a supplied grid, the complete roots-of-unity sum gives instead
\[
                 \frac1{Q_0}\sum_{u\bmod Q_0}L_H(u/Q_0)
                         =\sum_{m\in\mathbb Z}\widehat L_H(mQ_0).
                                                                    \tag{13}
\]
The total degree of (9) is at most \(C H2^k\), for an absolute \(C\); this also covers the \(O(kH)\) neighbor offsets. Thus (13) has only \(O(1+H2^k/Q_0)\) potentially nonzero terms. List those known integers \(mQ_0\) and use (10)--(12) on each. Their bit lengths are polynomial in \(k,\log(2H)\) and \(\log(2Q_0)\). This explicitly charges the numerical overshoot \(\mathcal R\).

Choose every envelope error \(\eta_b\) so that
\[
                      2|\mathcal I|\eta_b4^{|\mathcal I|-1}
                                                     \le2^{-b-2}.
\]
When \(\mathcal I\) is empty the likelihood is one and all claims are direct. Otherwise \(H=O(\sqrt{b+k+1})\) suffices. The telescoping product estimate bounds \(L_H-L\) pointwise by \(2^{-b-2}\); the same bound holds after either a continuous or discrete average. Allocate the remaining error among the known number of terms in (13). This adds only the logarithm of that number to working precision and preserves the polynomial-in-\(\mathcal R\) invoice. Since both true averages are at least \(16^{-|\mathcal I|}\), an additional \(4|\mathcal I|+O(1)\) absolute bits yield relative accuracy. This proves the fine scalar claims directly.

For the discrete posterior, the external root supplied a stronger rounding guard than the bounded-overshoot corollary of the dyadic source. Write \(D_{\rm der}\) for the derivative bound in (3). In the same \(Q_0\)-cell, the log change of a single factor is at most both \(D_{\rm der}|2^i+\delta|/Q_0\) and \(\log48\), using \(1/16\le f<3\). Summing over the at most three factors per level gives
\[
 \sup_{\substack{a\in[t/Q_0,(t+1)/Q_0)\\0\le t<Q_0}}
          |\log L(a)-\log L(t/Q_0)|
                   \le C_1+C_2\log(1+2^k/Q_0).                     \tag{14}
\]
For example, split the levels at \(2^i\le Q_0\): their derivative bounds form a geometric sum \(O(1)\); each remaining level contributes at most \(3\log48\), and their number is \(O(1+\log(1+2^k/Q_0))\).

Use the exact continuous posterior sampler, set \(t=\lfloor Q_0a\rfloor\), and accept with probability
\[
                 \frac{L(t/Q_0)}{C_3\mathcal R^{C_4}L(a)},           \tag{15}
\]
with fixed effective constants chosen to dominate (14). A public rational upper envelope may round the constants upward. The acceptance lies between \(\mathcal R^{-O(1)}/O(1)\) and one. Integrating over each cell yields mass proportional to \(L(t/Q_0)\), as required. State refinement and likelihood ratios use polynomial bit work in the written sizes; their tiny products need only \(O(k)\) guards. In particular \(\pi\le48^{|\mathcal I|}\), so deciding the \(Q_0\)-cell of a lazy posterior draw has a geometric refinement tail after \(\log_2(2Q_0)+O(k)\) initial bits, by a union bound over its possible boundaries. The expected number of proposals is polynomial in \(\mathcal R\). This proves the supplied-grid sampling claim without a list of its \(Q_0\) sites.

Equations (13) and (15) both require the actual \(Q_0\). For the unknown pilot denominator \(JPB\), the list of multiples \(mJPB\), the rounding operation and its posterior weights are still missing. Individual exact alias bits do not supply those quantities jointly. The carry contraction therefore improves the acquired continuous reference and the known-grid completion, while keeping the unknown-grid factor-bearing operation outside the theorem.
