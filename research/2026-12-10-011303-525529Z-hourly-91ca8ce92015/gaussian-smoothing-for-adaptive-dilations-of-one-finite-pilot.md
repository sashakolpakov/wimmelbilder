# Gaussian smoothing for adaptive dilations of one finite pilot

A single hidden integer on a fine mesh can support adaptively chosen clock dilations almost as large as the number of mesh phases in one full period. The relevant budget is the sum of the squared dilations. The proof uses a small part of the waiting-time Gaussian variance to smooth the hidden phase once for the whole session. The remaining Gaussian noise has an explicit sequential sampler.

Let \(n=pq\) for unknown distinct odd primes \(p<q\le Rp\), with fixed known \(R\). Put \(s=\lceil\sqrt n\rceil\), \(G=\lceil n^{1/4}\rceil\), \(L=\lceil\log_2(2n)\rceil\). Choose an even \(M\asymp G^3\) under fixed known bounds, \(P=4M,\ N=M^2\), and a positive binary mesh denominator \(J\). Choose independent session variables: a uniform integer \(U\in[JN,2JN)\) and one of four equally likely grids \(B=1,p-1,q-1,(p-1)(q-1)\). On a request \(m\ge1\), put
\[
 T_m=\lfloor m^2 U/J\rfloor,\qquad D=1+\operatorname{Bin}(T_m,B^{-2}),
 \qquad H_m=2m^2N+1,\qquad K_m=5^{16}\bigl(16nmP(4H_m+1)\bigr)^8 .
\]
On a fresh Bernoulli path of rate \(1/B\), let \(T_j^{\rm hit}\) denote its \(j\)-th success time. Return the four indicators of \(T_j^{\rm hit}\le js\) and \([T_j^{\rm hit}]_{mP}<mP/2\), at \(j=K_m+iD,\ 0\le i\le3\). Each request has fresh gap and path randomness given the same \(B,U\). This is the experiment in [capped dilations on one finite pilot](capped-dilations-on-one-finite-menon-pilot.md).

**Theorem.** Supply positive integers \(k,E\) and a known integer \(1\le b_-\le p-1\). On every branch allow at most \(k\) requested records and require \(\sum_i m_i^2\le E\). The adaptive four-bit transcript has an exact classical sampler. Write \(F(n)\) for an upper bound on the expected bit cost of verified complete factorization. Define the public quantities
\[
  q_-=JPb_-,\quad \sigma=1/(16\lceil\sqrt E\rceil),\quad
  d=\min\{L,\lfloor\sigma^2q_-^2\rfloor\},\quad e=2^{-d},
  \qquad \gamma=2^{-\lfloor\lfloor\log_2G\rfloor/8\rfloor}.
\]
Expected bit work, in addition to the caller's, is at most
\[
 \operatorname{poly}(k,L,\log(2J),\log(2E))
 +O_R\!\left(\min\{1,G^{-1}+k\gamma+e\}\,F(n)\right).
 \tag{1}
\]
In particular this is polynomial in the displayed parameters whenever \(E\le q_-^2/(C\log(2n))\) for a fixed positive \(C\), using verified \(F(n)=n^{o(1)}\). With at most \(k\) records at scales \(m\le H\), take \(E=kH^2\). For dyadic scales through \(H\) used at most \(a\) times each, \(E\le 4aH^2/3\) suffices after rounding up. The public bound \(\max(1,\lfloor\sqrt{n/R}\rfloor-1)\) is available for \(b_-\), using a fixed rational upper bound for \(R\) if necessary. [Verified factorization cost](sampling-product-congruences-by-prime-size.md)

## The discrete phase on a full block

Test \(s,s+1\) for a factor and use direct simulation on a hit or on a fixed initial range. If \(d=0\), direct factorization already satisfies (1). Choose the role by two fair bits. We consider first the smaller stochastic grid \(B=p-1\), with \(B\asymp_R G^2,\ B\le s-2\). Draw \(v'\) uniformly on \([1,2)\), cut \([JN,2JN)\) at multiples of \(q_0=JPB\), and select the block containing \(JNv'\). Conditional on the block, take \(U\) uniform on its integers. This defines the correct pilot because the block selection is proportional to length. If \(v'\) is within \(Ps/N\) of either endpoint, factor and simulate directly at this same block and a uniform \(U\) in it. This event costs \(O_R(G^{-1})\) factorings in expectation. Otherwise the block is full. Conditional on any such \(v'\) the phase \(x=[U]_{q_0}/q_0\) is uniform on the \(q_0\) sites and
\[
 \left\|T_m/(mPB)-mx\right\|_{\mathbb T}\le1/(mPB),
 \qquad |T_m/(m^2N)-v'|\le PB/N+1/(m^2N).
 \tag{2}
\]
These bounds hold at every positive scale, regardless of the size of \(m\) relative to \(q_0\).

At fixed \(v',U,m\) the Gaussian reference takes an independent uniform circle anchor and three successive displacements \(mx+\tau(Z_0+Z_i)\), \(1\le i\le3\), with independent standard normals \(Z_0,\ldots,Z_3\) and \(\tau=(M/P)\sqrt{v'}\). Its block covariance is \(\Sigma_0=\tau^2(I_3+\mathbf1\mathbf1^\top)\). Every half-word has mass at least a constant \(\rho>0\), uniformly in the fixed values, by the lower bound for a wrapped normal density at \(1/4\le\tau\le\sqrt2/4\). These reference records are independent across requests given \(v',U\).

With factors, the physical and reference words at these values have a computable coupling whose mismatch is \(O_R(G^{-2/5})\), independent of \(m,J\). Indeed the binomial variance is \(\asymp_R m^2G^2\). Off an exponentially small lower tail the three gap waits have shape \(D\gg_R m^2G^2\). The local jittered normal comparisons have total failure \(O_R((mG)^{-2/5})\). On matches the normalized drift is \(T_m/(mPB)\) up to its shared normal increment and \(O(B/(mP))\) rounding. The Gaussian scale before finite-\(B\) corrections is \(\sqrt{T_m}/(mP)\). Using (2), the finite-\(B\) coefficient errors, and the bounded Gaussian moments gives expected position error \(O_R(G^{-1})\) on matches. The independent uniform anchor converts this bound to a half-bit error, and the cropped anchor and deadlines add \(O((n+H_ms)/K_m+mP/\sqrt{K_m})\). These are the [finite-mesh conditional estimates](capped-dilations-on-one-finite-menon-pilot.md#rounding-one-phase-across-all-requested-scales) with the exact grid phase \(mx\) in (2). [Computable count and wait couplings](critical-shared-menon-lags-and-a-gaussian-comparison.md#a-local-gaussian-coupling-for-two-count-laws)

## Correcting physical records before smoothing the phase

Preassign \(k\) independent flags of probability \(\gamma\). If any opens, factor before the first record, find the block, and choose its single uniform \(U\). At every requested unflagged slot draw the Gaussian reference at \(x\). At every requested flagged slot use the conditional residual \(\nu+(\mu-\nu)/\gamma\) for the physical law \(\mu\) and Gaussian reference \(\nu\) there. For large \(n\) the coupling error is below \(\rho\gamma/16\). For each word, the two oriented mismatch probabilities divided by \(\gamma\nu_y\) therefore have fixed slack. Their scaled coins give the residual by proposing \(y\sim\nu\) and accepting with one half plus half the difference of those coins' means. The accepted law is the residual and costs \(O_R(1/\gamma)\) expected coupled trials. [Oriented coins and exact residual sampling](persistent-pilot-records-on-one-pair-count-grid.md#correcting-and-retaining-the-physical-pilot)

If no flag opens, the required session law consists entirely of Gaussian records at the one uniform grid phase. We construct this law below. To see why these branches suffice, fix the caller's independent randomness and a possible visible path. Its specified scales and stopping decisions are then fixed. Conditional on \(v',U\), the conceptual no-flag model uses the same independent reference kernels as the other branches. Averaging their product over all independent flags replaces each individual kernel by \((1-\gamma)\nu+\gamma[\nu+(\mu-\nu)/\gamma]=\mu\). Unused slots sum to probability one. Thus it suffices to implement the no-flag path probabilities after integrating its uniform phase. The factor branch occurs with probability at most \(k\gamma\). There are at most \(k\gamma\) flagged slots in expectation even if the caller chooses when to stop; their mean residual work is paid.

## Smoothing one phase and returning its variance

For a fixed written list of \(l\le k\) scales, concatenate the original Gaussian increment blocks and set
\[
 \Sigma=\operatorname{diag}(\Sigma_0,\ldots,\Sigma_0),\qquad
 w=(m_1\mathbf1,\ldots,m_l\mathbf1).
\]
Draw a normal \(Z\) of variance \(\sigma^2\) independently of \(x\). Take a centered Gaussian vector \(E'\) with covariance \(\Sigma-\sigma^2ww^\top\), independently of \(Z,x\). The required phase displacements, modulo one, have the same joint law as
\[
       w A_* + E',\qquad A_*=(x+Z)\bmod 1 .
 \tag{3}
\]
Indeed the omitted integer multiple of \(w\) does not change these circle locations, and adding back \(wZ\) gives covariance \(\Sigma\), including independence of the original Gaussian blocks at fixed \(x\). Positive definiteness is uniform. The eigenvalues of \(\Sigma_0\) are \(\tau^2,\tau^2,4\tau^2\), and
\[
  \sigma^2 w^\top\Sigma^{-1}w
   =\frac{3\sigma^2}{4\tau^2}\sum_i m_i^2\le 12/256 .
\]
Consequently the residual covariance has smallest eigenvalue at least \((1-12/256)/16>1/32\).

The law of \(A_*\) at any interior \(v'\) has circle density
\[
 f(a)=1+2\sum_{h\ge1}\exp(-2\pi^2\sigma^2q_0^2h^2)\cos(2\pi hq_0a).
 \tag{4}
\]
Averaging the wrapped Gaussian over the equally spaced \(q_0\) sites kills every frequency except multiples of \(q_0\). When \(d\ge1\), the absolute tail after the constant term is at most \(3\exp(-2\pi^2\sigma^2q_-^2)\le e/2\) by a geometric sum. Use one independent \(e\)-gate. On closure draw \(A_*\) Haar. On opening factor, learn \(q_0\), and draw from the density \(1+(f-1)/e\), using uniform candidates with acceptance \((1+(f-1)/e)/2\). Acceptance averages one half. The mixture has density \(f\). This is the only remaining smaller-role factor gate. It takes polynomial expected bit work on opening beyond factorization: since \(e\ge 2^{-L}\), a decision to \(b\) bits can truncate (4) at \(O(\sqrt{L+b+1})\) terms with a constant enlargement, summing the nonconstant modes directly. The frequencies cost \(O(\log(2q_0)+\log(2+L+b))\) additional guard bits in the candidate. Large exponential arguments can be discarded once their rigorous upper bounds are below the truncation tolerance. Fresh acceptance thresholds then give a geometric precision tail. The retained \(A_*\) can be refined from its chosen uniform candidate throughout the session.

## Online Gaussian regression and bit work

For an adaptive list, generate (3) sequentially. In whitened coordinates the residual covariance is \(I-aa^\top\), where the three entries of \(a\) in the block for \(m\) all equal \(\sigma m/(2\tau)\). When a request arrives append its three entries. Write \(v_i=1-\sum_{j\le i} a_j^2\), \(v_0=1\), so every \(v_i\ge1-12/256\). Generate successive whitened residuals with fresh independent standard normals \(Y_i\) by
\[
 \xi_i=-a_i \sum_{j<i}\frac{a_jY_j}{\sqrt{v_{j-1}v_j}}
             +\sqrt{v_i/v_{i-1}}\,Y_i .
 \tag{5}
\]
For a fixed prefix the conditional mean is \(-a_i(\sum_{j<i}a_j\xi_j)/v_{i-1}\) and the variance is \(v_i/v_{i-1}\) by the rank-one covariance formula. Substituting (5) gives \((\sum_{j\le i} a_j\xi_j)/v_i=\sum_{j\le i}a_jY_j/\sqrt{v_{j-1}v_j}\), which proves the recursion. Multiply each completed triple by \(\Sigma_0^{1/2}=\tau(I_3+\mathbf1\mathbf1^\top/3)\). Add its requested \(mA_*\) and use a fresh independent Haar anchor for the four comparisons. Only the prefix of scales enters (5). On the fixed path of any deterministic caller, the probability of that path is the corresponding fixed-list probability, since every prefix is produced using the same conditional kernels. Equation (3) now proves equality with the integrated grid-phase Gaussian experiment on all paths. No path enumeration is performed. The caller's independent randomness can be restored by averaging.

For bit complexity one may store the standard normal and anchor tapes, and recompute each sum from (5) whenever the precision increases. There are at most \(3k\) terms, with all denominators bounded away from zero. Computing \(v_i\) via the sum of written squared scales and \(\tau^2\) avoids repeated approximation of nearly cancelling conditional variances. To absolute output precision \(2^{-b}\), polynomial work in \(k,L,\log(2J),\log(2E),b\) and \(\log(2+\max_i|Y_i|)\) suffices by interval arithmetic; multiplication of \(A_*\) by \(m\) uses at most \(\log_2(2E)\) further guard bits. The \(3k\) independent prospective normal tapes have Gaussian tails even if later requests depend on earlier results. At each requested slot, conditional on its increments and the past, each of the four final positions is uniform modulo one by its fresh anchor. The probability any of its four comparisons requests more than \(b\) effective boundary bits is \(O(2^{-b})\). A union bound over \(k\) slots and the Gaussian tails pays the polynomial precision cost without a bound on the numerical values of adaptively revealed past noises. When a block must be decoded on a factor branch, finding \(JNv'\) among its \(O(1+N/(PB))\) block cuts also has a geometric precision tail after \(O(\log(2nJ))\) initial bits. This potential computation is charged once unconditionally.

At grid size one draw \(U\) directly and compute each deterministic record. At the two larger grids use the retained uniform \(U\), the zero-word correction, and caching from the [finite-mesh source](capped-dilations-on-one-finite-menon-pilot.md#the-factorization-invoice). Their any-hit probability per slot is \(\le4(s+1)^2/K_m\); the corresponding factor gates cost \(O(k\gamma)F(n)\) in total. All horizons and exact known-factor draws have polynomial bit cost in the written sizes. Combining the three smaller-grid gates with the larger-grid invoice proves (1). The output consists of the physical words on the requested path. Intermediate phases, flags, and grid labels are private.
