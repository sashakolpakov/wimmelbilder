# Comparing interleaved finite Menon pilot transcripts

Let \(n=pq\) for distinct odd primes \(p<q\le Rp\) with fixed known \(R\). Put \(s=\lceil\sqrt n\rceil,\ G=\lceil n^{1/4}\rceil\), choose an even \(M\asymp G^3\) under fixed known scale bounds, and set \(P=4M,\ N=M^2\). Consider independent sessions of the finite-pilot four-word experiment. Session \(j\) has its own positive binary mesh denominator \(J_j\), a uniform integer \(U_j\in[J_jN,2J_jN)\), and an independent uniform choice among the four grids \(B=1,p-1,q-1,(p-1)(q-1)\). At scale \(m\) its paired count is \(1+\operatorname{Bin}(\lfloor m^2 U_j/J_j\rfloor,B^{-2})\). Its four waiting-time bits use fresh trials at this gap and the physical deadline and period from the source below. The caller can select \(J_j\) when starting a session, return to any earlier session, and stop based on the transcript seen so far. Only the four bits of each record are returned. [Physical experiment and Gaussian comparison](gaussian-smoothing-for-adaptive-dilations-of-one-finite-pilot.md#the-discrete-phase-on-a-full-block)

Here is one public replacement with independently retained variables in each session. Choose its role by two fair bits. Simulate the size-one role exactly at a uniform \(U_j\). At either larger stochastic role return the zero word. At the smaller stochastic role draw \(v'_j\) uniformly on \([1,2)\) and a circle phase \(A_j\) uniformly and independently. At every requested scale use a fresh uniform circle anchor and three successive displacements
\[
                 m A_j+\tau_j(Z_0+Z_i),\qquad
          \tau_j=(M/P)\sqrt{v'_j},\quad i=1,2,3,
\]
with fresh independent standard normals. Take the four half-circle bits. This replacement requires no scale or record budget. The expected cost through a finite cutoff is polynomial in the cutoff and an upper bound on the total written input and query lengths. Multiplication of a retained phase by \(m\) needs \(\operatorname{bitlen}(m)\) guard bits, and each fresh Haar anchor pays for the precision of its four comparisons. If the preliminary public divisor tests at \(s,s+1\) succeed, or on a fixed initial range, both experiments can instead use exact physical simulation with the factors. [Gaussian comparison and bit precision](individual-integer-dilations-of-one-retained-pair-clock.md#conditional-simulation-at-the-requested-multiple)

## Likelihood bounds using the scales actually requested

Choose a public integer \(1\le b_-\le p-1\), for example \(\max(1,\lfloor\sqrt{n/R}\rfloor-1)\) with a rational upper bound for \(R\). For a realized finite transcript let \(K\) be the number of records and, in each visited session, set
\[
      E_j=\sum_{\text{its requests}}m^2,\qquad
      x_j=\frac{E_j}{(J_jPb_-)^2},\qquad V=\sum_j x_j .
\]
Sessions with no requested record contribute zero. The following bounds compare the probabilities of the same transcript conditional on the caller's tape and the indicated setup variables. A bad event at setup or on the larger grids will be accounted for separately. Write \(\mathsf P,\mathsf Q\) for physical and public probabilities, respectively. On good branches with positive reference mass their conditional transcript likelihoods obey
\[
 \left|\log\frac{\mathsf P}{\mathsf Q}\right|
      \le C_R K G^{-2/5}+C \exp(-c/V)
                  \quad (0<V\le c_0).                                  \tag{1}
\]
When \(K=0\) the two likelihoods agree. At any energy the upper comparison is
\[
 \frac{\mathsf P}{\mathsf Q}
 \le \exp(C_R K G^{-2/5})\prod_j(1+C\sqrt{x_j}),
 \qquad
 \frac{\mathsf P}{\mathsf Q}\le\exp(C_R K G^{-2/5}+CV).                 \tag{2}
\]
The constants \(C,c,c_0\) can be chosen absolute. In both bounds the single scale of a new query, all earlier answers and the decision to stop may depend on earlier sessions.

To show this, fix a stopped word transcript and the caller tape. Its ordered lists of sessions, mesh denominators and scales are then fixed. For a smaller-grid session use the auxiliary uniform \(v'\) in both experiments. Under the physical law use \(J_jNv'\) to select a block in the pilot interval cut at multiples of \(q_0=J_jPB\), with \(B=p-1\). Draw \(U_j\) uniformly within that block. The induced marginal on \(U_j\) is the required uniform integer. Restrict for now to visited smaller-grid setups at distance greater than \(Ps/N\) from both endpoints of \([1,2)\), so all their selected blocks are complete. At fixed \(v'\) the phase \(u=[U_j]_{q_0}/q_0\) is uniform over its \(q_0\) sites. Given \(U_j,v'\), the physical probability of each word differs from the Gaussian word probability at phase \(u\) by \(O_R(G^{-2/5})\) uniformly in the scale and all retained values. Each Gaussian word has probability at least an absolute \(\rho>0\), by the independent wrapped noises at \(1/4\le\tau_j\le\sqrt2/4\). Thus replacing these physical factors throughout the path by their Gaussian probabilities changes its likelihood by a factor between \(\exp(-C_R K G^{-2/5})\) and \(\exp(C_R K G^{-2/5})\), also after averaging over each grid phase. The source proves this single-record conditional comparison at every positive scale. [Pointwise physical error and word floor](gaussian-smoothing-for-adaptive-dilations-of-one-finite-pilot.md#the-discrete-phase-on-a-full-block)

For one visited smaller-grid session with \(l\) records, take \(w=(m_1\mathbf1,\ldots,m_l\mathbf1)\) with three entries per scale. The \(3l\)-dimensional Gaussian noise has independent blocks of covariance \(\tau_j^2(I_3+\mathbf1\mathbf1^\top)\) in its matrix \(\Sigma\). For this fixed path take \(\sigma=1/(4\sqrt{E_j})\). Then \(\sigma^2w^\top\Sigma^{-1}w=3/(64\tau_j^2)\le3/4\). Write the Gaussian noise as \(wZ+D\) for independent centered normals of variance \(\sigma^2\) and covariance \(\Sigma-\sigma^2ww^\top\), respectively. Under the grid phase \(u\), the shifted phase \(a=(u+Z)\bmod 1\) has density
\[
   f_j(a)=1+2\sum_{h\ge1} \exp(-2\pi^2\sigma^2q_0^2 h^2)\cos(2\pi hq_0a).
\]
Under the public Haar phase the same shift leaves \(a\) Haar. In either case \(D\) is independent of \(a\). Since \(w\) is integral, all requested bit probabilities conditional on \(a,D\) and the independent anchors are computed by the same rule in the two models. Consequently the fixed-list Gaussian word likelihood ratio belongs to \([\inf f_j,\sup f_j]\). This comparison uses \(\sigma\) only in the proof, after the scales on this transcript are specified. The public algorithm uses fresh original Gaussian noises on every request. [Variance decomposition and phase density](gaussian-smoothing-for-adaptive-dilations-of-one-finite-pilot.md#smoothing-one-phase-and-returning-its-variance)

Since \(q_0\ge J_jPb_-\), the coefficient exponent is at least \(c h^2/x_j\) for \(c=\pi^2/8\). For \(x_j\le c_0\) with \(c_0\) a sufficiently small positive constant, a geometric sum gives \(|\log f_j(a)|\le C e^{-c/x_j}\). For \(0<V\le c_0\le c\) the function \(e^{-c/x}/x\) increases up to \(x=c\), so \(\sum_j e^{-c/x_j}\le e^{-c/V}\). For all \(x_j>0\), comparison of the decreasing Gaussian summands with their integral gives \(\sup f_j\le1+C\sqrt{x_j}\). Also \(\log\sup f_j\le Cx_j\), using the exponential estimate when \(x_j\) is small and the integral bound otherwise.

Condition on roles and the auxiliary \(v'\) values for the visited smaller-grid sessions. For this one transcript, independently averaging each session's fixed-list likelihood is legitimate even when their records are interleaved. Each next query on this path is already determined from its preceding answers and the caller tape. The factors for size one agree exactly after integrating its pilot. At the larger roles restrict to paths returning zero words there. Their physical factors lie between \(1-e_0\) and one at every pilot and scale, where \(e_0=4(s+1)^2/K_1\) and \(K_1=5^{16}(16nP(4(2N+1)+1))^8\) is the first anchor. This follows from the physical deadline bound. These factors fit the \(K G^{-2/5}\) term after increasing its constant. Multiplication over the sessions proves (1) and (2) on these good branches. [Larger-grid deadline estimate](capped-dilations-on-one-finite-menon-pilot.md#the-factorization-invoice)

## Stopping events and verified search

For any set of stopped transcripts with \(K\le K_*\), the setup and larger-role restrictions lose at most
\[
                        \varepsilon_* = O_R(K_*/G+K_*e_0)
\]
in probability under either model. Within the first \(K_*\) records there are at most \(K_*\) first visits to a session. Its endpoint strip has conditional probability \(O_R(G^{-1})\) given all past observations when first visited, by freshness of the session setup. A larger-role nonzero word has probability at most \(e_0\) given the setup and past, and occurs only in the physical model. This argument does not impose a cap on other possible runs of the caller. Unvisited sessions need no setup draw.

In particular, for a stopped event \(\mathcal A\) whose transcripts satisfy \(K\le K_*\) and \(V\le v\le c_0\), let \(D_*=C_R K_*G^{-2/5}+C e^{-c/v}\). Integrate (1) on good branches against the common distribution of the auxiliary setup and caller tapes, then add the exceptional probabilities. This gives
\[
 e^{-D_*}(\mathsf Q(\mathcal A)-\varepsilon_*)\le\mathsf P(\mathcal A)
          \le e^{D_*}\mathsf Q(\mathcal A)+\varepsilon_* .
\]
The exponential term depends on the total relative energy. There is no extra factor for the number of interleaved sessions in that term.

At higher energy, suppose a cutoff search verifies its outputs by ordinary computation, and its successful physical paths of interest have probability at least \(\beta>\varepsilon_*\) and \(K\le K_*\). If \(W\) bounds either right side of (2) on those paths, the public replacement succeeds with probability at least \((\beta-\varepsilon_*)/W\). This follows by integrating the upper likelihood bound only on these successful paths, discarding bad physical mass. Independent public restarts therefore need at most \(W/(\beta-\varepsilon_*)\) cutoff runs in expectation; verification prevents an incorrect output on other paths.

For example write \(Q_n=(\log n)^{1/4}(\log\log n)^{3/4}\) for sufficiently large \(n\). Assume the cutoff work and total written query lengths are at most \(\exp(O(Q_n))\), and the selected physical success probability is bounded below by a positive constant. The bound includes \(K_*\le\exp(O(Q_n))\), so \(\varepsilon_*=o(1)\). If the successful paths have \(V=O(Q_n)\), (2) yields a verified public search with expected work \(\exp(O(Q_n))\). The same conclusion holds if only a fixed number of sessions have been visited and each \(\sqrt{E_j}/(J_jPb_-)\le\exp(O(Q_n))\), by the product bound even when \(V\) itself is large. Both statements concern the recorded queries and the event that the search actually verifies a solution.

**Native unit trials on general inputs.** For any odd \(n\ge3\) the trial that tests whether a uniform unit equals one has a single grid \(B=\varphi(n)\). Use the native experiment with even \(M\asymp n^{3/2}\), \(P=4M,\ N=M^2\), the deadline \(j(n+1)\) at quota \(j\), and the public bound \(b_-=\lceil n/(\lceil\log_2(2n)\rceil+1)\rceil\). Its conditional physical-to-Gaussian error is \(O(n^{-1/5})\) per word and \(PB/N=O(n^{-1/2})\). Each public session now uses just the retained \(v',A\) Gaussian rule. With \(x_j,V\) defined by these native parameters, the same proof gives (1) and (2) with \(K G^{-2/5}\) replaced by \(K n^{-1/5}\), and \(\varepsilon_*=O(K_*n^{-1/2})\). The endpoint strip of width \(nP/N\) is the only discarded setup event. Deadline errors are already included in the single-grid physical comparison. Both verified-search conclusions therefore hold on arbitrary odd inputs for this experiment. An even factoring input can first have its power of two removed. [Native unit trials and fixed-pilot Gaussian comparison](native-unit-trials-and-finite-pilot-factor-recovery.md#uniform-comparison-for-the-native-trial)
