# Shared pair-count records on a pilot progression

Let \(n=pq\) with distinct unknown odd primes \(p<q\le Rp\), where \(R\) is fixed and known. Put \(G=\lceil n^{1/4}\rceil\), \(s=\lceil\sqrt n\rceil\), and \(L=\lceil\log_2(2n)\rceil\). Fix an even \(M\asymp G^3\) with known scale bounds. Set \(N=M^2\), \(H=2N+1\), \(K=5^{16}(16nM(4H+1))^8\). For the half-period tests use the period \(P=M\), or optionally \(P=4M\) with the same \(N,H,K\). Choose one grid size \(B\) uniformly among \(1,p-1,q-1,(p-1)(q-1)\). Independently draw a hidden integer \(T\) uniformly from the written progression
\[
       t_0+dj,\quad 0\le j<c,\qquad N\le t_0\le t_0+d(c-1)<2N,
       \quad 1\le d\le N,\quad c\ge1.
\]
Draw \(D=1+\operatorname{Bin}(T,B^{-2})\) once. On a fresh path of Bernoulli trials of rate \(1/B\), let \(T_i\) be the time through success \(i\). Return the \(k\ge2\) bits at quotas \(j_i=K+iD\), \(0\le i<k\), each indicating \(T_{j_i}\le j_i s\) and \([T_{j_i}]_P<P/2\). The same paired-success count determines every gap. [Pair-count clock](a-pair-count-clock-for-critical-shared-menon-gaps.md)

**Theorem.** An exact sampler for this full word has expected bit work at most
\[
 (C_R L)^{O_R(k)}\operatorname{poly}(k,L)
       \left(1+\frac{d}{Ms}\right)\left(1+\frac{N}{dc}\right).             \tag{1}
\]
The constants may also depend on the period bounds. Direct simulation after factorization gives a separate \(O_R(G)\operatorname{poly}(k,L)\) bound. On an entire residue class in \([N,2N)\), \(c\ge N/(2d)\); for every fixed \(k\), including two and four, the work is \((1+d/(Ms))\operatorname{poly}_{R,k}(L)\). Thus any such stride \(d=O_R(Ms)\) permits prescribed remainder classes in polynomial expected work. For \(Q=(\log n)^{1/4}(\log\log n)^{3/4}\), (1) is \(\exp(O_R(Q))\) whenever \(k\log(2L)+\log(1+d/(Ms))+\log(1+N/(dc))=O(Q)\). The output averages over the pilot and the clock count. No useful choice of stride or reported factor is required.

The proof uses inverse phase windows as in the sampler for a progression of **quota gaps**. Here the progression is in the number of paired trials, and the oscillation in the pilot has leading frequency proportional to \(1/B\). The argument below also treats terms whose leading frequency vanishes in a multi-bit observation. [Quota-gap resonance search](searching-resonance-windows-for-exact-periodic-lag-labels.md) · [Joint indicator Fourier expansion](joint-half-period-observations-at-independent-periodic-lags.md#one-bounded-sign-with-the-required-mean)

## One Fourier comparison on the smaller grid

Check \(s,s+1\) for proper divisibility and use the factors on a hit. On the smaller grid \(B=p-1\) otherwise, \(b_-\le B\le s-2\) where \(b_-=\max(2,\lfloor\sqrt{n/\lceil R\rceil}\rfloor-1)\asymp_R s\). A bounded initial range of inputs uses direct factorization. The balanced larger factor lies in an interval of length \(O_R(s)\) and is at least \(\sqrt n\). Covering by complete larger-divisor windows of radius \(\lfloor n^{1/4}/32\rfloor\) gives verified factorization in \(O_R(G)\operatorname{poly}(L)\) work. We will also use this terminal on shorter lists of intervals. [Complete divisor-window proof](prime-power-partitions-with-local-divisor-windows.md#the-complete-divisor-window-terminal-applies-to-arbitrary-inputs)

Start the ideal path at an independent uniform site modulo \(P\). For a proposed word \(x\) let \(f_j\) indicate the requested half at position \(j\). Write \(f_j(u)=\sum_h\widehat f_j(h)e^{2\pi i hu/P}\), using one centered representative for each residue. Given site frequencies \(h_0,\ldots,h_{k-1}\) with \(\sum_j h_j=0\bmod P\), put \(a_i=[\sum_{j\ge i}h_j]_{\rm centered}\) for \(1\le i<k\). Define
\[
 \phi_a=\frac{e^{2\pi i a/P}}{B-(B-1)e^{2\pi i a/P}},\qquad
 z=\prod_{i=1}^{k-1}\phi_{a_i},\qquad \xi=1+(z-1)/B^2,\qquad
 F=z\,\frac1c\sum_{j=0}^{c-1}\xi^{t_0+dj}.                              \tag{2}
\]
The independent elapsed times conditional on \(D\) give \(z^D\). Averaging the **one** binomial count at fixed \(T\) gives \(z\xi^T\). Thus the ideal word probability \(\nu_x\) is the sum of \(\Re(F\prod_j\widehat f_j(h_j))\) over precisely these tuples.

Set \(e(0)=1\), \(e(h)=2^{-\lfloor\log_2|h|\rfloor}\) otherwise. The zero Fourier coefficient is \(1/2\); the nonzero coefficients vanish at even indices and at odd indices have magnitude \(1/(P|\sin(\pi h/P)|)\le1/(2|h|)\). Hence \(|\widehat f_j(h)|\le e(h)\) and \(Z=\sum_h e(h)\le C L\). Count the sites in each dyadic shell to compute \(Z\) exactly and to sample from \(e/Z\). Draw all \(k\) frequencies independently. If the modular sum fails, emit a fair sign. Otherwise put \(u_x=\prod_j\widehat f_j(h_j)/e(h_j)\), of modulus at most one. Emit a sign by comparing one uniform \(V\in(-1,1)\) to \(\Re(u_x F)\), positive when \(V\) is smaller. This sign has mean \(\nu_x/Z^k\). A zero coefficient is detected exactly and permits a fair sign immediately. In the two-bit agreement case there is also the familiar direct reduction to \(\Re F\) at one odd \(a\), drawn with the squared Fourier weights of the half-sign. The full-word construction already proves (1) at \(k=2\). [Two-bit characteristic](factor-recovery-from-narrow-pilot-windows-on-a-pair-count-clock.md#the-displacement-left-by-the-uniform-anchor)

We describe the comparison for \(k\le L\). All power series estimates below have effective uniform constants, which can be enlarged to rational upper bounds using the public scale bounds. Put \(\theta_i=2\pi a_i/P\). If some \(|a_i|\ge L\), then \(|\xi|^N\le\exp(-c_R L^2)\le n^{-2}\) for all sufficiently large inputs. Indeed
\[
 |\phi_a|=(1+4B(B-1)\sin^2(\pi a/P))^{-1/2},\qquad
 1-|\xi|\ge(1-|z|)/B^2 .
\]
The first modulus decreases in the centered absolute index, and at \(L\) its deficit is \(\gg B^2L^2/P^2\), since \(sL/P=o(1)\). The second inequality and \(N/P^2\ge1/16\) prove the claim. Compare \(V\) to zero except when \(|V|\le n^{-2}\); there factor and evaluate (2) against this same \(V\). This branch has polynomial mean work.

For the remaining indices let \(S=\sum_i a_i\) as an ordinary signed integer, \(A=\sum_i\theta_i\), \(J_2=\sum_i\theta_i^2\), and \(E=\sum_i|\theta_i|\le2\pi kL/P\). Uniformly, \(BE=o(1)\). Taylor expansion of the geometric characteristic gives
\[
 \log\phi_a=iB\theta-B(B-1)\theta^2/2+O(B^3|\theta|^3).
\]
For instance the first three raw moments are \(B,B(2B-1),O(B^3)\), and \(\log(1+y)=y-y^2/2+O(|y|^3)\) on \(|y|\le1/2\). Summing, exponentiating, then taking the logarithm of \(1+(z-1)/B^2\) gives, on the branch near one,
\[
 \log\xi=iA/B-(1-1/B)J_2/2-(1-1/B^2)A^2/2+O(B E^3).                \tag{3}
\]
Taylor remainders on the indicated disk and on \(|BE|\le1/10\) give absolute constants. Increasing the initial cutoff uniformly in \(k\le L\) ensures these bounds.

## The nonoscillating terms and the inverse windows

When \(S=0\), compare (2) with the public real AP mean \(F_0=c^{-1}\sum_{j<c}\exp(-(t_0+dj)J_2/2)\), with the sum starting at zero. In this case \(|z-1|=O(B^2 E^2)\) and \(T|\log\xi+J_2/2|=O(NJ_2/B+NB E^3)\) for every pilot. Both exponents have nonpositive real part, so their exponentials differ in absolute value by at most the difference of the exponents. This proves \(|F-F_0|\le C_R(1+kL)^3/G\). For all-zero cumulative frequencies (2) equals one exactly. In general compute a dyadic approximation to \(\Re(u_x F_0)\) within \(1/G\). Use its comparison to \(V\) unless \(V\) is in the strip of radius \((1+C_R(1+kL)^3)/G\) about that approximation. Factor and use (2) on the strip. The factorization cost times the strip probability is polynomial in \(k,L\).

When \(S\ne0\), take the dyadic band \(\lambda\le |V|<2\lambda\). If \(c\lambda\le4\), use full factorization. Its mean cost contribution is \(O_R(G/c)\operatorname{poly}(L)\), including \(c\le8\). Otherwise \(|F|\ge\lambda\) implies \(|1-\xi^d|\le2/(c\lambda)\) by the geometric sum. For \(0\le r\le1\), \(|1-r e^{2\pi i y}|\ge2\|y\|\), where the norm is distance to the nearest integer. Equation (3) therefore implies that, for some integer \(m\),
\[
       \left|\frac{dS}{PB}-m\right|
             \le \frac1{c\lambda}+C_R\frac{ds(kL)^3}{M^3}.              \tag{4}
\]
Choose a public rational upper bound for the right side with at most a constant enlargement of the two terms. The range of \(dS/(PB)\) over \(b_-\le B\le s\) has magnitude \(O_R(dkL/(Ms))\). The second radius in (4) is \(O_R(d/(Ms))\) since \(s^2(kL)^3/M^2=o(1)\). There are at most \(O_R(1+dkL/(Ms))\) integers to inspect, including zero.

For each integer intersect (4) with the public \(B\)-range, using rational inversion of the monotone function \(dS/(PB)\) there. On its image the inverse derivative has absolute value at most \(P s^2/(d|S|)\), even if the inflated phase interval crosses zero before intersection. The resulting interval has length at most
\[
       C_R\left(\frac{G N}{d |S| c\lambda}+(kL)^3\right).
\]
Map this interval by \(q=n/(B+1)\), intersect with the public range for the larger factor and round outwards. The derivative costs only a balance constant. Cover with complete divisor windows and test every candidate. The number of windows per integer is \(O_R(1+N/(dc\lambda)+(kL)^3/G)\). If there is no verified split, (4) excludes every possible \(|F|\ge\lambda\) for the true grid, so compare \(V\) to zero. On a verified split always compare the original \(V\) to the full \(\Re(u_x F)\). An incidental split has the same use as any other.

Each dyadic band has probability \(\lambda\), and there are \(O(1+\log(2c))\) bands with \(c\lambda>4\). Summing the work just obtained gives at most a bit polynomial in \(k,L\) times \((1+d/(Ms))(1+N/(dc))\) per ideal sign. This also covers \(G/c\) because \(N/(Ms c)=M/(s c)\asymp G/c\). No enumeration of the \(c\) admissible pilots is used. For numerical evaluation, paired binary powering computes \(v^j\) and \(1+\cdots+v^{j-1}\) in \(O(\log(2j))\) operations for \(|v|\le1\), including \(v=1\); apply this both to (2) and to \(F_0\). Intermediate sums have magnitude at most \(O(N)\). Equivalently, each sum is a polynomial of degree \(O(N)\) with derivative bounded by \(O(N^2)\) on the unit disk. Guarding the powers and sums by \(O(L)\) extra bits suffices by their doubling and addition recurrences. Trigonometric and exponential evaluations and the Fourier factors, whose envelope denominators are at least \(1/P\), use polynomial bit work in \(k,L\) and the requested precision. At fixed harmonics the final exact threshold is independent of the original uniform \(V\). A strip of width \(2^{-b}\) about it has probability \(O(2^{-b})\), so the work of the final comparison is paid even if only selected bands or strips reach it. All preceding searches use outward bounds.

## From a signed probability to the physical word

Uniformly in \(T\), with probability at least \(1/2\) the shared \(D\) is in \([N/(2B^2),4N/B^2]\) for large \(n\), by binomial concentration and \(N/B^2\asymp_R G^2\). Given such a \(D\), the elapsed times between successive observations are independent. An elapsed time has standard deviation \(w=\sqrt{DB(B-1)}\), with \(w/P\) in a fixed compact subinterval of \((0,\infty)\). After uniform jitter on \([-1/2,1/2)\) its total variation distance from the normal with the same mean and variance is \(O(D^{-1/5})\). On reducing that normal divided by \(P\) modulo one, the nearest translate of its density gives a fixed positive lower bound everywhere. Move the boundaries of the requested half by half a lattice site to read the original integer from the jittered experiment. Therefore the chance of either next half, from every fixed incoming site, is at least an effective constant \(\rho_R>0\) for all large \(n\). Taking a rational \(\rho_R<1/2\) if necessary, the initial uniform site and the good-\(D\) probability give \(\nu_x\ge\rho_R^{k-1}/4\). [Jittered waiting-time comparison](critical-shared-menon-lags-and-a-gaussian-comparison.md#a-local-gaussian-coupling-for-two-count-laws)

Independently of \(T,D\) use the cropped anchor at \(T_K\). On its good flag use the anchor residue as the ideal initial site; on failure use an independent uniform site. Share all later elapsed times. The two words agree except on the event \(E_*\) of flag failure or total elapsed increment exceeding \(K\), of probability at most \(b_0=(n+kHs)/K+4P/\sqrt K\). This uses Markov's inequality and \(D\le H\). The flag ensures \(T_K\le K(s-1)\), sufficient for all subsequent deadlines on the complement. A rational upper bound within a constant factor of \(b_0\) may be used throughout. On \(k\le\eta_R L\) for a sufficiently small fixed positive rational \(\eta_R\le1\), \(b_0\le\rho_R^{k-1}/8\) and \(G b_0=O_R(1)\) for all large \(n\). Indeed one can choose \(\eta_R\) so \(\rho_R^{k-1}\ge n^{-1/2}/2\), while \(b_0\ll n^{-2}\). We use direct factorization for \(k>\eta_R L\). The cost \(O_R(G)\operatorname{poly}(k,L)\) of that branch fits (1).

For the smaller role let \(P_x\) be the physical probability of \(x\). To supply a sign of mean \(P_x-\nu_x\), open a gate of probability \(\gamma=4b_0\) (direct simulation handles the initial range if needed). On closure give a fair sign. On opening factor and make a coin of bias \(\Pr(E_*)/\gamma\) from coupled trials by the fixed-gap linear Bernoulli factory. Its expected \(O(1/\gamma)\) trials on opening are paid by the gate. On a head draw a fresh coupled trial conditional on \(E_*\) by rejection and take the difference of the two indicators for \(x\), physical minus ideal, replacing zero by a fair sign. On a tail use a fair sign. This last rejection is entered with probability exactly \(\Pr(E_*)\). With the factors known, a trial draws the AP index, the binomial quota, the cropped anchor, and the waiting sums on the same path using binary-sized binomial and hypergeometric draws. Unbounded waiting times have polynomial expected bit cost by doubling the trial horizon. These operations and the gate give polynomial expected work for this difference sign. [Coupled correction and its implementation](joint-half-period-observations-at-independent-periodic-lags.md#exact-physical-word-sampling)

Mix the ideal sign and the difference sign with weights \(Z^k/(Z^k+1)\) and \(1/(Z^k+1)\). The resulting sign has mean \(t=P_x/(Z^k+1)\ge t_* =\rho_R^{k-1}/[8(Z^k+1)]\). The positive-coin construction in the cited correction converts it into a coin of probability \(t\) using \(O(t_*^{-2})\) signs in expectation. It averages batches of \(\lceil16/t_*^2\rceil\) signs and subtracts the negative-part mean from the positive-part mean by a fixed-gap odds race. Propose \(x\) uniformly from all \(2^k\) words and accept with this coin. The acceptance probability is \(1/[2^k(Z^k+1)]\). This gives the exact categorical law with the factor \((C_R L)^{O_R(k)}\) in (1).

At size one draw the AP pilot, take \(D=1+T\), and evaluate all bits directly. At either larger size the probability of any nonzero bit is at most \(k(s+1)^2/K\): conditional on \(D\), the variance bound for each fixed quota \(j\ge K\) is \(B(B-1)/(j(B-s)^2)\le(s+1)^2/K\). Use the all-zero word on closure of a gate at twice this union bound. On opening factor, scale the any-hit coin by the reciprocal gate probability, and on success draw a physical word conditional on any hit. Its unconditional reach probability pays the rejection, as on the smaller grid. This completes all four roles under one normalization. The separately established persistent-pilot construction supports later adaptive records on the same grid and pilot in its smaller stride range. [Persistent records and hidden-pilot scope](persistent-pilot-records-on-one-pair-count-grid.md)
