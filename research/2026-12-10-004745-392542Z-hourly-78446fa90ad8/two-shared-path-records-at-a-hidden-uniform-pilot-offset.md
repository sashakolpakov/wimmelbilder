# Two shared-path records at a hidden uniform pilot offset

Let \(n=pq\), where \(p<q\le Rp\) are distinct odd primes and \(R\) is fixed and known. Put \(G=\lceil n^{1/4}\rceil\), \(s=\lceil\sqrt n\rceil\), and take an even integer \(M\asymp G^3\), with fixed known scale bounds. Fix \(0<\delta<1/2\). The written integers \(d\ge0\) and \(W\ge1\) satisfy
\[
             W\ge MsG^\delta,\qquad U=d+W\le M^2G^{-\delta}.             \tag{1}
\]
These promises are compatible for sufficiently large inputs. All constants and polynomial bounds below may depend on the fixed balance, scale and \(\delta\) parameters.

Choose one grid size \(B\) uniformly among \(1,p-1,q-1,(p-1)(q-1)\). Independently choose integers
\[
                  T\sim\operatorname{Unif}[M^2,2M^2),\qquad
             \Delta\sim\operatorname{Unif}[d,d+W).
\]
On a single Bernoulli process of rate \(B^{-2}\), let \(N(t)\) count successes through time \(t\), and set
\[
                    D_0=1+N(T),\qquad D_1=1+N(T+\Delta).
\]
Independently of that entire process, let \(V_j\) be the time of success \(j\) on one Bernoulli waiting path of rate \(B^{-1}\). Set
\[
 K=5^{16}\bigl(16nM(12M^2+5)\bigr)^8,\qquad
 X_{a,i}=\mathbf1_{\{V_{K+iD_a}\le(K+iD_a)s,\ [V_{K+iD_a}]_M<M/2\}},
 \quad a\in\{0,1\},\quad 0\le i\le3.                                  \tag{2}
\]
Thus the paired-success process and the waiting path are each shared between the two records. In particular \(X_{0,0}=X_{1,0}\) exactly. The shift \(\Delta\) is drawn once. It is neither disclosed nor replaced by an independently drawn elapsed waiting time.

**Theorem.** The eight-bit word in (2) has an exact sampler using polynomial expected bit work in \(\log(2n)\) and the written parameter lengths, without the factor list. One may store this word and reveal either of its two records first. This is a two-record bank, not an arbitrary continuation of the hidden processes. It does not supply a caller-prescribed shift, a narrow conditional bin of \(\Delta\), or the numerical pilot, shift, counts or grid.

The proof combines the paid local Gaussian coupling with a second hidden uniform phase. The fresh-record theorem retains one pilot but redraws pilot counts and waiting paths on each query; the present law instead retains the actual count and path overlap of the two records. [Fresh persistent records](persistent-pilot-records-on-one-pair-count-grid.md) · [Local Gaussian coupling](critical-shared-menon-lags-and-a-gaussian-comparison.md#a-local-gaussian-coupling-for-two-count-laws)

## An explicit public comparison law

Use \(f(x)=\mathbf1_{[0,1/2)}([x]_1)\). Draw independent \(v'\sim\operatorname{Unif}[1,2)\), \(A,C,u\sim\operatorname{Unif}[0,1)\), and independent standard normals \(Z_0,Z_1,Z_2,Z_3\). Define
\[
 L_i=u+iA+i\sqrt{v'}Z_0+\sqrt{v'}\sum_{j=1}^{i}Z_j,
 \qquad Y_{0,i}=f(L_i),\quad Y_{1,i}=f(L_i+iC).                           \tag{3}
\]
The empty sum is zero. This public law can be sampled in polynomial expected bit work. Its support consists of exactly the 128 words satisfying \(Y_{0,0}=Y_{1,0}\), and every such word has mass at least
\[
                                  \rho=2^{-36}.                         \tag{4}
\]

Here is a direct lower bound. Restrict \(C\) to \([1/7-1/1000,1/7+1/1000]\), an interval of length \(1/500\). For each \(i=1,2,3\), every prescribed pair \((f(x),f(x+iC))\) is realized on a circle interval of length at least \(1/32\). Conditional on \(v',A,Z_0,u\), the three first-record positions have joint density at least \((1/8)^3\) on the three-dimensional torus: each fresh increment has a wrapped-normal density bounded below by \((4\pi)^{-1/2}e^{-1/8}>1/8\). The prescribed common initial bit has probability \(1/2\). Consequently every word in the claimed support has probability at least \((1/1000)(1/256)^3>\rho\). Words outside this support also have zero physical probability.

## A coupling that retains both processes

Test \(s,s+1\) for proper divisibility first, using known-factor simulation on a hit; a fixed initial range is also handled directly. For the smaller role put \(B=p-1\) and \(b=B/M\). Then \(B\asymp_R G^2\), \(b\asymp_R G^{-1}\), and \(B\le s-2\).

For a known-factor coupled trial, draw the public \(v',A\) above. Partition \([1,2)\) by the multiples of \(b\). If \([l,r)\) is the clipped cell containing \(v'\), put \(v=l+(r-l)A\) and \(T=\lfloor M^2v\rfloor\). The variable \(v\) is uniform on \([1,2)\), so this gives the exact integer pilot law. The probability of a clipped cell is at most \(2b\). On a complete cell,
\[
       \|T/(BM)-A\|_{\mathbb R/\mathbb Z}\le1/(BM),\qquad |v-T/M^2|\le M^{-2},
       \qquad |v-v'|\le b.                                               \tag{5}
\]
Independently draw \(w'\) uniformly from \([d/M^2,(d+W)/M^2)\). Apply the same cell construction using the independent public phase \(C\), obtaining \(w\), and set \(\Delta=\lfloor M^2w\rfloor\). This gives the prescribed independent integer shift. Its clipped-cell probability is at most \(2BM/W\), and otherwise
\[
                          \|\Delta/(BM)-C\|\le1/(BM).                    \tag{6}
\]
These constructions define an actual coupling. They do not require locating either cell in the factor-free public sampler (3).

Draw \(D_0-1\sim\operatorname{Bin}(T,B^{-2})\) and, independently conditional on \(T,\Delta\),
\[
                    S\sim\operatorname{Bin}(\Delta,B^{-2}),\qquad D_1=D_0+S.
\]
This is precisely the shared paired-success process at the two pilot times. Apply the physical-first local Gaussian coupling to \(D_0-1\), yielding \(Z_0\). Its variance is \((T/B^2)(1-B^{-2})\asymp_R G^2\), so the failure probability is \(O_R(G^{-2/5})\). The lower tail \(D_0<c_RG^2\) has exponentially small probability.

Sample the waiting path at all distinct quotas in (2) by sorting them and drawing independent negative-binomial totals on the consecutive quota intervals. This uses at most seven distinct quotas, plus their constant-size increment list. Extract the three disjoint totals
\[
             Q_i=V_{K+iD_0}-V_{K+(i-1)D_0},\qquad i=1,2,3.
\]
Conditional on \(D_0,S,T,\Delta\), they are independent sums of \(D_0\) positive geometric waits. Apply the physical-first Gaussian coupling to these three totals, using fresh coupling randomness. It gives \(Z_1,Z_2,Z_3\) that are independent standard normals conditional on the preceding count data and count-coupling randomness. The extra waiting intervals are already retained in the actual sampled partition; this operation does not resample them. The total probability of a waiting Gaussian failure is \(O_R(G^{-2/5})\).

Writing \(v_0=T/M^2\), the matched binomial and waiting normals imply
\[
 bD_0=v_0/b+\sqrt{v_0}Z_0+O_R(G^{-1}(1+|Z_0|)),
 \qquad b\sqrt{D_0(1-1/B)}=\sqrt{v_0}+O_R(G^{-1}(1+|Z_0|)).               \tag{7}
\]
For example the exact coefficient in the first formula is \(\sqrt{v_0}\sqrt{1-B^{-2}}\); integer rounding and the added one cost at most \(3b/2\). The second follows by comparing its square with \(v_0\), which lies in \([1,2)\), and using \(|\sqrt x-\sqrt{v_0}|\le|x-v_0|\). Equations (5) and (7), the Gaussian first moments, and \(|v_0-v'|\le b+M^{-2}\) give an expected circle-displacement error \(O_R(G^{-1})\) between the three first-record sites and (3), outside the coupling failures and clipped cells.

Crucially, the second record needs no independence assertion about overlapping waiting intervals. Conditional on the counts, its extra interval at index \(i\) has marginal law equal to a sum of \(iS\) positive geometric waits. Therefore, with the zero-sum convention when \(S=0\),
\[
 \mathbb E\left[\left|V_{K+i(D_0+S)}-V_{K+iD_0}-iSB\right|\mid T,\Delta\right]\le\sqrt{i\Delta},
 \qquad \mathbb E[|iSB-i\Delta/B|\mid T,\Delta]\le i\sqrt\Delta .          \tag{8}
\]
These bounds first condition on \(T,\Delta\) and then use \(\mathbb E S=\Delta/B^2\) and \(\operatorname{Var}S\le\Delta/B^2\). After division by \(M\), (6) and (8) compare the actual extra displacement to \(iC\) with expected error \(O(\sqrt U/M+1/(BM))\). The intervals may overlap each other or the three first-record intervals. Their correct joint law is present in the sorted partition, and a union bound on marginal errors suffices.

Couple the anchor residue to a uniform site, refreshing it off the cropped-anchor flag, and jitter it by a uniform fraction of one site. This gives the independent \(u\) in (3). The anchor failure costs at most \(n/K+4M/\sqrt K\). Conditional on every pair of counts, each of the seven deadline failures on the smaller role has probability at most \(n/K\), since its quota is at least \(K\) and \(s-B\ge2\). A common uniform anchor makes two half-bits disagree with probability at most twice their circle displacement. Thus the physical and public **whole words** have a known-factor coupling with mismatch at most
\[
 \varepsilon\le C_R\left(G^{-2/5}+G^{-1}+\frac{Ms}{W}
                            +\frac{\sqrt U}{M}+\frac nK+\frac M{\sqrt K}\right)
                    =O_R(G^{-\delta/2}).                               \tag{9}
\]
The cropped-anchor construction and all local count couplings are those in the linked sources. Their elementary estimates give effective constants. No independence between the extra waiting errors and the first-record Gaussian errors is used. [Cropped anchor](periodic-lag-labels-for-two-menon-hitting-times.md#a-uniform-anchor-and-its-physical-correction)

## Paying for the exact joint word

For each word \(z\) in the 128-element support, write \(P_z\) for its physical smaller-role probability, \(\nu_z\) for its public probability, and
\[
 a_z=\Pr(X=z,Y\ne z),\qquad d_z=\Pr(Y=z,X\ne z)
\]
in the coupled trial above. Then \(P_z-\nu_z=a_z-d_z\), and both mismatch masses are at most (9). Choose fixed rational \(0<\eta<\delta/2\), and set
\[
                 \gamma=2^{-\lfloor\eta\lfloor\log_2G\rfloor\rfloor}.
\]
After enlarging the directly factored initial range, \(\varepsilon\le\rho\gamma/16\). Draw a \(\gamma\)-coin. On closure output a public word. On opening factor \(n\) and use the following exact residual law.

Propose \(z\) from the public law and accept it with probability
\[
                  \frac12\left(1+\frac{a_z-d_z}{\gamma\nu_z}\right).       \tag{10}
\]
The ratios are implemented by the already acquired fixed-gap linear and odds factories: scale a mismatch coin by \(1/\gamma\), race it against an independent public \(z\)-coin, and convert its winning odds. Each desired ratio is at most \(1/16\). Choose fairly between the \(a_z\)-ratio coin and the complement of the \(d_z\)-ratio coin to obtain (10). Each ratio costs \(O(1/(\gamma\nu_z))\) fresh coupled and public trials in expectation. Summing against the proposed word and using the fixed support size, the open branch costs \(O(1/\gamma)\) such trials. Its mean acceptance is \(1/2\), and its output mass is \(\nu_z+(P_z-\nu_z)/\gamma\). The gate therefore restores exactly \(P\), with constant expected total trial count up to a fixed support factor. Neither \(\nu_z\) nor \(P_z\) is supplied numerically. [Sample-based exact correction](critical-shared-menon-lags-and-a-gaussian-comparison.md#restoring-the-exact-experiment-at-the-supplied-scale)

The positivity bound (4) is an unconditional word bound: it integrates the hidden phase \(C\). Equation (10) targets the whole two-record law. It is not asserted conditionally on a fixed retained \(C\), and the proof does not license an arbitrary later query on the same hidden processes. Predrawing the final two-record word and storing it does, however, permit either record to be revealed first without altering its joint law.

Draw the role uniformly. On size one the paired process and waiting path are deterministic given the publicly drawable \(T,\Delta\), so compute (2) directly. On either larger role, conditional on every quota, the probability of any nonzero bit is at most \(e_1=8(s+1)^2/K\). Use the all-zero word on closure of a gate \(\min(1,2e_1)\). On opening factor and scale the physical nonzero-word coin by the inverse gate probability. On success return a physical word conditional on being nonzero, obtained by fresh physical rejection. Its reach probability pays for this rejection. Otherwise return zeros. If the gate is one, simply use the known-factor physical law. This preserves the full shared-path word on the larger roles as well.

All coupled physical trials use only binary-sized binomial and negative-binomial draws, a constant-size sorting operation, and the local Gaussian coupling kernels. The sampled negative-binomial totals have polynomially bounded moments of their excess bit length; the existing doubling-horizon and hypergeometric-location algorithm does not enumerate the successes. Applying a physical-first Gaussian kernel after the sorted path has been sampled is legitimate: each required first-record total has the stated marginal law, and its coupling randomness is fresh. The residual normal rejection in that kernel has unconditional mean at most one proposal. Individual count log masses, normals, square roots and their required precision have the bit bounds established in the local-coupling source.

The real cell operations also cost polynomial expected precision. Their rational endpoints have \(O(\log n)\) bits once \(B\) is known. Each continuous uniform has density at most a fixed power of \(n\), and there are at most a fixed power of \(n\) cell boundaries and integer-floor boundaries. Reading \(O(\log n)\) guard bits followed by a geometrically tailed number of extra bits therefore resolves the cell and floor almost surely. Public and coupled half-circle comparisons are protected by the fresh independent uniform anchor; finitely many boundary strips have probability proportional to their widths. Exact equality events of positive probability, such as the duplicated initial bit, are represented by reusing the same value rather than by comparing two approximate copies.

Verified complete factorization has expected cost \(F(n)=\exp((1+o(1))\sqrt{\log n\log\log n})=n^{o(1)}\). The total expected bit work is bounded by
\[
                 \operatorname{poly}(\log(2n))
                     \left[1+F(n)\left(\gamma+\frac{(s+1)^2}{K}\right)\right],
\]
which is polynomial under (1). The constants may be large; bounded small inputs were explicitly assigned direct factorization. This is an acquired correlated observation source in the stated hidden-shift regime, not a factoring algorithm at the quarter exponent. [Unconditional factorization bound and rare gates](exact-four-bit-sampling-at-one-shared-menon-lag.md#sampling-the-signed-correction)
