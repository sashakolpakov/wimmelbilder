# Repeated-address pilot banks and histogram-prefix rejection

A finite pilot may support many repeated records at a small number of distinct addresses. The expensive phase calculation can be charged by the distinct-address count. A sufficient-statistic rejection compiler then allows the addresses themselves to be chosen adaptively, including previously unseen addresses, without a penalty exponential in the total number of records.

The per-address Gaussian construction and the histogram compiler were supplied in the external-root coordination discussion. The proof below combines them with the exact alias certificates and independent physical flags of [random Fourier coins for finite pilot dilation banks](random-fourier-coins-for-finite-pilot-dilation-banks.md). The present source has a different invoice: polynomial-to-the-distinct-address-count work, with the numerical record cap charged in the polynomial base.

## Physical contract and cost

Use either of the following experiments, with all scale bounds fixed and known.

* **Native all-input law.** Any odd \(n\ge3\), \(L=\lceil\log_2(2n)\rceil\), even \(M\asymp n^{3/2}\), \(P=4M,\ N=M^2\), and \(B=\varphi(n)\). The deadline at quota \(j\) is \(j(n+1)\).
* **Balanced four-role law.** \(n=pq\) for distinct odd primes \(p<q\le Rp\), fixed known \(R\), \(G=\lceil n^{1/4}\rceil,\ s=\lceil\sqrt n\rceil\), even \(M\asymp G^3\), \(P=4M,\ N=M^2\). Choose \(B\) uniformly among \(1,p-1,q-1,\varphi(n)\); the deadline is \(js\).

Supply a positive binary mesh denominator \(J\). Retain one integer \(U\) uniformly on \([JN,2JN)\). At a positive binary scale \(r\), use
\[
 T_r=\lfloor r^2U/J\rfloor,\quad D_r=1+\operatorname{Bin}(T_r,B^{-2}),
 \quad H_r=2r^2N+1,\quad
 K_r=5^{16}\bigl(16nrP(4H_r+1)\bigr)^8.
\]
On a fresh rate-\(1/B\) waiting path with success times \(W_j\), return the four bits recording both the applicable deadline and \([W_j]_{rP}<rP/2\), at \(j=K_r+iD_r,\ 0\le i\le3\). Every repeated request uses fresh count and path randomness conditional on the one common \(B,U\). Only the four-bit words are returned. These are the [native](native-unit-trials-and-finite-pilot-factor-recovery.md) and [balanced finite-mesh](gaussian-smoothing-for-adaptive-dilations-of-one-finite-pilot.md) laws.

**Theorem.** Supply a deterministic numerical cap \(T\ge1\) on the total number of records and a cap \(d\ge1\) on the number of distinct positive integer scales. Let \(S\ge2\) bound \(L+\log_2(2J)+d\) plus the sum of the binary lengths of the distinct scales. A written static bank has an exact sampler of expected bit cost
\[
                             (T+S)^{O(d+1)}.                           \tag{1}
\]
The same bound holds when each next scale and the stopping decision depend on preceding returned words and the caller's private randomness, provided the record, distinct-scale, and written-size bounds hold on every path. The caller's work is additional. Previously unseen adaptive scales are permitted; numerical magnitudes and energy sums of the scales are unrestricted.

The dependence on \(T\) is numerical. Thus polynomial-in-\(L\) record budgets and \(d\log(T+S)=O(Q)\), \(Q=(\log n)^{1/4}(\log\log n)^{3/4}\), are within \(\exp(O(Q))\). The theorem does not supply an unlimited-duration or depth-independent session, or inexpensive conditioning on one prescribed rare history. The all-input quarter-exponent factoring target remains open.

## One smoothed phase per distinct address

It suffices first to implement a fixed list of \(t\le T\) requests at distinct scales \(r_1,\ldots,r_l\), \(l\le d\), whose multiplicities are \(t_1,\ldots,t_l\). Handle the balanced size-one and larger-grid roles by their established direct and zero-word corrections. For the native role, or the smaller balanced role, first run the alias-certificate preflight defined below, after choosing the abstract role but BEFORE drawing \(v\) or any physical correction flags. Its parameters depend only on \(n,T,d\) and the written scales. A factorization during this preflight permits a fresh direct physical bank at the chosen role, followed by termination. The remaining construction is used only when the preflight finishes without factoring.

Write \(q_0=JPB\). Draw \(v\) uniformly on \([1,2)\), select the block of multiples of \(q_0\) containing \(JNv\), and take \(U\) uniformly from its integer sites. Its marginal law is the required uniform pilot. On the public endpoint strips use the same known-factor block completion as the cited sources. Their probability is \(O(n^{-1/2})\) natively and \(O_R(G^{-1})\) in the balanced case. Outside them the block is complete and \(U/q_0\bmod1\) is uniform on its \(q_0\) sites.

Put \(\tau=\sqrt v/4\). At fixed \(v,U\), the Gaussian reference for each record has an independent Haar anchor and a triple of increments with mean \((r_iU/q_0)\mathbf1\) and covariance
\[
                       \Sigma_0=\tau^2(I_3+\mathbf1\mathbf1^\top).
\]
Different reference records are conditionally independent. Their known-factor physical coupling has error \(O(n^{-1/5})\) natively or \(O_R(G^{-2/5})\) on the smaller balanced grid, uniformly in every binary scale and mesh. It includes the exact pilot floor, counts, waiting times, anchor crop and deadlines. Every reference four-bit word has probability at least \(\rho=2^{-16}\).

Choose
\[
                         \sigma=\frac1{16\lceil\sqrt T\rceil}.
\]
For each distinct scale introduce a single phase
\[
             \Theta_i=r_iU/q_0+\sigma Z_i\pmod1,\quad 1\le i\le l,     \tag{2}
\]
where the \(Z_i\) are independent standard normals. For the group of \(t_i\) records, concatenate their \(3t_i\) Gaussian increments, put
\[
 \Sigma_i=\operatorname{diag}(\Sigma_0,\ldots,\Sigma_0),\qquad
 w_i=(1,\ldots,1)^\top\in\mathbb R^{3t_i},
 \qquad E_i\sim N(0,\Sigma_i-\sigma^2w_iw_i^\top),
\]
independently of the phases and of the other groups. The required circle increments have exactly the law
\[
                               \Theta_iw_i+E_i\pmod1.                \tag{3}
\]
Indeed adding back \(\sigma Z_iw_i\) restores \(\Sigma_i\), including the zero covariances between different records at fixed \(U\). The covariance subtraction is uniformly positive:
\[
 \sigma^2w_i^\top\Sigma_i^{-1}w_i
       =\frac{3\sigma^2t_i}{4\tau^2}\le12/256.
\]
In whitened coordinates \(a_i=\sigma\Sigma_i^{-1/2}w_i\), so a square root is
\[
             I-\frac{a_i a_i^\top}{1+\sqrt{1-\|a_i\|^2}}.
\]
This gives a polynomial-in-\(T+S\) Gaussian sampler with denominators bounded away from zero. Thus no covariance matrix dimension enters the exponential part of (1). The construction is the per-address version of the [positive rank-one variance subtraction](gaussian-smoothing-for-adaptive-dilations-of-one-finite-pilot.md#smoothing-one-phase-and-returning-its-variance).

## A finite alias certificate and a rare phase correction

The phase vector (2) has torus density
\[
 f_D(\theta)=\sum_{h\in\mathbb Z^l}
 e^{-2\pi^2\sigma^2\|h\|^2}
 \mathbf1_{\{q_0\mid\sum_i h_i r_i\}}e^{2\pi i h\cdot\theta}.          \tag{4}
\]
The continuous reference \(f_C\) replaces the divisibility indicator by the exact integer equality \(\sum_i h_i r_i=0\). It is sampled by one Haar \(A\) and independent normals, as \(\Theta_i'=r_iA+\sigma Z_i\bmod1\). No hidden grid is used for this reference.

Let \(A_0=1/(8\sigma^2)=32\lceil\sqrt T\rceil^2\le128T\), and \(R_0=\lceil\log_2(2/\sigma)\rceil\). A nearest normal lift gives
\[
                   f_D(\theta),f_C(\theta)\ge e^{-A_0l}.              \tag{5}
\]
Both Fourier coefficient sums are at most \((4/\sigma)^l\). For \(H\ge1/\sigma\), an elementary one-dimensional Gaussian tail and a union bound give
\[
 \sum_{\|h\|_\infty>H}e^{-2\pi^2\sigma^2\|h\|^2}
                   \le l(4/\sigma)^l e^{-\pi^2\sigma^2H^2}.          \tag{6}
\]
Take the public dyadic \(\eta=2^{-\lfloor L/64\rfloor}\) and, conservatively,
\[
 H=\left\lceil \frac8\sigma
          \sqrt{A_0d+L+dR_0+\lceil\log_2(d+1)\rceil+10}\right\rceil .
                                                                         \tag{7}
\]
Its numerical value is polynomial in \(T+S\). The right side of (6) is then at most \(\eta e^{-A_0l}/8\).

For every \(h\in[-H,H]^l\cap\mathbb Z^l\) whose exact exponent \(D(h)=\sum_i h_i r_i\) is nonzero, run the appropriate exact certificate. Natively it either completely factors \(n\) or proves \(\varphi(n)\nmid D(h)\). In the balanced smaller role it either factors \(n\) or proves both \(p-1\nmid D(h)\) and \(q-1\nmid D(h)\). The [two distinct polynomial-cost algorithms](random-fourier-coins-for-finite-pilot-dilation-banks.md#exact-totient-aliases-without-a-factor-list) must not be interchanged. This is the preflight scheduled before \(v\) and the flags, so its factor-hit exit has no previously conditioned phase or flag law to preserve. Otherwise every low-mode alias in (4) is absent except the exact zero exponents, and (6) implies
\[
                        |f_D-f_C|\le\eta e^{-A_0l}/8
                                           \le\eta f_C/8.            \tag{8}
\]
The setup is independent of the new physical pilot and paths. Its at most \((2H+1)^l\) exact tests cost \((T+S)^{O(d+1)}\), including their random retries; there is no statistical declaration that an unobserved alias is absent.

To sample (4), use an independent \(\eta\)-flag. On closure sample \(f_C\). On opening factor, then sample the density
\[
                          f_C+(f_D-f_C)/\eta                         \tag{9}
\]
by proposing from \(f_C\) and accepting with probability
\[
                 \frac12\left[1+\frac{f_D/f_C-1}{\eta}\right].
\]
By (8) this lies in \([7/16,9/16]\), and its mean is \(1/2\). The mixture has density \(f_D\). This is an ordinary positive density rejection once the factors are known.

Fine evaluations of (4) and \(f_C\) use Fourier cubes of radius polynomial in \(T+S+b\) for absolute precision \(2^{-b}\), by (6). Their cost is \((T+S+b)^{O(d+1)}\). Ratio guards require \(O(A_0d+L+d\log(2T))\) extra bits from (5), not a numerical inverse of the density floor. Fresh uniform thresholds give geometric refinement tails. Since \(T+S\ge d+1\), the moments of this growing-degree polynomial remain \((T+S)^{O(d+1)}\). The factor gate contributes \(\eta F(n)\), polynomially bounded with verified \(F(n)=n^{o(1)}\). This proves the static phase invoice without enumerating \(q_0\) or a posterior pilot fiber.

## Completing the physical static bank

Use the independent physical flags from the [random-Fourier bank construction](random-fourier-coins-for-finite-pilot-dilation-banks.md#assigning-physical-corrections-before-returning-records). Natively take \(\gamma=2^{-\lfloor L/32\rfloor}\); in the balanced smaller role take \(\gamma=2^{-\lfloor\lfloor\log_2G\rfloor/8\rfloor}\). A fixed bounded initial range is handled directly. Preassign a \(\gamma\)-flag to each of the \(t\) slots before returning any word.

If any physical flag opens, factor before outputs and choose the block's actual uniform \(U\). At each closed slot use its Gaussian reference, and at each open slot use the exact local residual \(\nu+(\mu-\nu)/\gamma\). Conditional on \(v,U\), these local draws are independent; the residual costs \(O(\gamma^{-1})\) coupled trials. The flags average the product of local kernels back to the product of physical kernels. Their factoring probability is at most \(t\gamma\), and their mean residual-call count is \(t\gamma\), paying all inverses.

If every physical flag closes, generate the entire Gaussian bank by (2)--(3), using the exact phase law (4) supplied above. No pilot is needed on this branch. The separate phase-correction flag in (9) may discover factors, but then continue that same Gaussian branch. It does not authorize replacing these records by physical records. This keeps the preassigned physical mixture exact.

The remaining expected factorization cost is at most
\[
       O\bigl(\hbox{endpoint width}+\min(1,t\gamma)+\eta\bigr)F(n),
\]
which is polynomial in \(T+S\); every coefficient apart from \(t\) is a fixed inverse power of \(n\). The larger balanced roles retain their same-pilot zero-word correction. Exact known-factor counts, waits and deadlines have polynomial written-bit cost. Covariance eigenvalues are uniformly positive and the fresh Haar anchor at each record pays its final boundary-comparison precision, even though phase coordinates are shared. Block decoding on a factor branch has \(O(L+\log(2J))\) initial guards followed by a geometric tail. The phase setup, density correction and these local charges establish the static version of (1).

## Histograms retain the right posterior for adaptive addresses

Here is a general compiler for a conditionally independent record source; it is not specific to Gaussians. Given one retained latent variable \(Z\), let a request at address \(r\) return a fresh symbol in a fixed alphabet of size \(a\), with kernel \(\mu_{r,Z}\). Suppose each fixed list of at most \(T\) requests at at most \(d\) addresses has an exact sampler of cost \((T+S)^{O(d+1)}\), uniformly in its written size.

At the next adaptive request, freeze the actual prior address list and the newly chosen address. Draw a fresh static bank on that list until, for every address, the histogram of its preceding symbols matches the observed histogram. Return the last symbol from that accepted draw. This gives the exact next-symbol law conditional on the entire observed ordered history: its likelihood at \(Z\) is
\[
                           \prod_{r}\prod_{y}\mu_{r,Z}(y)^{c_{r,y}}.
                                                                         \tag{10}
\]
The order within each address does not appear. The static histogram event multiplies (10) by a combinatorial constant independent of \(Z\). It therefore supplies the identical posterior, also when the proposed address is new. The caller's choice of that address has already been fixed by the ordered history and its private tape.

To bound the cost, condition on the caller's complete private tape. At depth \(i\), a reached ordered history \(h\) has probability \(p_h\), equal to its static prefix probability at the address list selected along it. Label distinct addresses by order of first use. Let \(c_{j,y}\) be its count array, \(N_j=\sum_y c_{j,y}\), and
\[
                         M_h=\prod_{j=1}^{d}
                                  \frac{N_j!}{\prod_y c_{j,y}!}.      \tag{11}
\]
Pad unused labels by zero counts. The histogram match probability on this frozen static list is exactly \(p_hM_h\): there are \(M_h\) permutations among the fixed per-address positions, and every one has the same conditional likelihood and hence the same unconditional probability. These permuted static prefixes need not be paths the adaptive caller would itself have followed.

If one static attempt costs \(C_h\) in expectation, fresh retries through the first match cost \(C_h/(p_hM_h)\), even when attempt cost and output are correlated. Multiplication by the probability of reaching \(h\) leaves \(C_h/M_h\).

For a fixed labelled count array \(c\), there are at most \(M(c)\) possible reached ordered histories with that array, despite arbitrary changes in the numerical addresses and their use times. To see this, map a history to its \(d\) local symbol sequences in first-use address order. There are \(M(c)\) tuples of such sequences. Conversely, replaying the deterministic caller with one tuple reconstructs at most one history: the caller determines the next numerical address; if it is new give it the next unused label; consume the next symbol of that label's sequence. Invalid tuples produce no history. Thus the map is injective, and
\[
              \sum_{\substack{h\ {\rm at\ depth}\ i\\\text{with array }c}}
                                          \frac1{M_h}\le1.
\]
There are at most \((T+1)^{ad}\) count arrays at each depth. Taking the uniform bound for \(C_h\) and summing over at most \(T\) depths proves
\[
 \mathbb E\,\text{total sampling work}
       \le T(T+1)^{ad}(T+S)^{O(d+1)}=(T+S)^{O(d+1)}.                 \tag{12}
\]
Histories of zero probability are never reached. Early stopping removes terms. Averaging over the private tape preserves the bound. The compiler keeps no latent variable from a rejected draw; exact posterior resampling suffices to reproduce the observable law of a session with one retained latent variable.

Apply this with alphabet size \(a=16\) and latent \(Z=(B,U)\), or \(Z=U\) natively. The physical record definition is conditionally independent and stationary under repetitions of one address, so (10) applies exactly. This proves the adaptive theorem.

The compiler charges the numerical cap \(T\) and the number of distinct addresses. It does not identify a rare transcript with a constant-probability event, and gives no bound depending only on the mean of an unbounded horizon. It also does not acquire an exponentially large unlisted address menu for free. Relative to the separate \(\exp(O(k))S^{O(1)}\) bank, this result is useful when many of the \(k\) records reuse a smaller set of addresses. Neither invoice yet closes the all-input \(L_n[1/4,O(1)]\) factorization objective.
