# Shared quota gaps in four Menon observations

Let \(n=pq\) with distinct odd primes \(p<q\le Rp\), where \(R\) is fixed and known. Put \(s=\lceil\sqrt n\rceil,\ G=\lceil n^{1/4}\rceil\). Let \(M\asymp G^3\) be even and \(H\asymp G^2\), with fixed scale bounds. A uniform divisor chooses a grid size \(B\) uniformly from \(1,p-1,q-1,(p-1)(q-1)\). On that grid \(T_j\) is the time of the \(j\)-th success in **one** sequence of independent Bernoulli trials of mean \(1/B\). The physical observation is
\[
 X_j=\mathbf1_{\{T_j\le js,\ [T_j]_M<M/2\}},\qquad [\,\cdot\,]_M\in[0,M).
\]
Take \(K=5^{16}(16nM(4H+1))^8\). Each fresh quota gap is uniform on an entire specified residue class in \([1,H]\), with positive stride \(g\le C G\) for fixed \(C\). Write this list as \(a+g j,\ 0\le j<c\).

**Theorem.** Each of the following physical words has an exact sampler with expected bit work polynomial in \(\log(2n)\), given the indicated lists and \(n\).

* Start at \(K\) and use gaps \(D,D\) for three observations.
* Start at \(K\) and use gaps \(D,E,D+E\) for four observations, with \(D,E\) independent on their respective lists.

Only the resulting bits are returned. The dependence in each list of gaps is part of the law. The changes to the independent-gap proof concern the Fourier factors and the lower bounds on word probabilities. [Independent-gap sampler and physical model](joint-half-period-observations-at-independent-periodic-lags.md)

## Three observations with one quota gap

Test \(s,s+1\) for divisibility first. Consider the smaller stochastic grid \(B=p-1\) and temporarily use an independent uniform residue at the first site, omitting the time cutoffs. Write \(e_M(x)=\exp(2\pi i x/M)\), \(\phi_r=e_M(r)/(B-(B-1)e_M(r))\) for the characteristic of one positive geometric wait, and
\[
 A_{a,g,c}(z)=c^{-1}\sum_{j=0}^{c-1}z^{a+gj}.
\]
The displacements between observations use disjoint sets of fresh waits, conditionally independent given the quotas. For the public half-sign \(f=2\mathbf1_{[0,M/2)}-1\), write \(w_h=|\widehat f(h)|^2\) with normalized Fourier coefficients on \(\mathbb Z/M\). The \(w_h\) sum to one and vanish except on odd centered \(h\), where \(w_h\le |h|^{-2}\). For requested signs \(\epsilon_i\in\{-1,1\}\), translation by \(M/2\) annihilates the odd moments. The ideal word mass is therefore
\[
 8\nu_\epsilon=1+(\epsilon_1\epsilon_2+\epsilon_2\epsilon_3)C_1+
                \epsilon_1\epsilon_3 C_2,\qquad
 C_e=\sum_h w_h\,\Re A_{ea,eg,c}(\phi_h).
\]
The outer correlation uses \(2D\) waits at the value originally drawn for \(D\). Both correlations admit the pair source's bounded signs at its original cost, since \(e=1,2\) changes the stride by at most two. Preflight the odd \(1\le h\le64\) for both lists at threshold \(1/32\). A verified factor completes the physical experiment directly. On misses, \(|C_e|\le1/32+2/64=1/16\), so every ideal mass is at least \(13/128\). Choosing uniformly among the four signed summands gives a bounded sign of mean \(2\nu_\epsilon\). [Harmonic sampling and complete searches](searching-resonance-windows-for-exact-periodic-lag-labels.md)

## The two independent parameters in four observations

For a proposed four-bit word let \(f_j\) indicate its \(j\)-th half. At frequencies \(h_1+\cdots+h_4=0\bmod M\), put \(r_i=\sum_{j>i}h_j\bmod M\) in centered representatives. Its ideal mass is the sum of \(\prod_j\widehat f_j(h_j)\) times
\[
       A_D(\phi_{r_1}\phi_{r_3})\, A_E(\phi_{r_2}\phi_{r_3}),                 \tag{1}
\]
where \(A_D,A_E\) use the corresponding lists. This follows by conditioning on both quotas before averaging the three independent sums of waits.

For \(|r|,|t|\le M/(64s)\) let \(\psi_r(B)=\arg\phi_r\) continue from \(2\pi r/M\) at \(B=1\). With \(\theta=2\pi r/M\), \(v=2B(B-1)\), the derivative with respect to \(B\) and its angular derivative are
\[
 \frac{\sin\theta}{1+v(1-\cos\theta)},\qquad
 \frac{\cos\theta-v(1-\cos\theta)}{(1+v(1-\cos\theta))^2}.
\]
The latter lies between \(1/2\) and \(1\) throughout this angular range and \(1\le B\le s\). By oddness and the mean-value theorem, for \(\ell=r+t\ne0\) the sum phase has fixed derivative sign and derivative magnitude between \(\pi|\ell|/M\) and \(2\pi|\ell|/M\). Its value at \(1\) is \(2\pi\ell/M\). Thus the same inverse search applies to \(z=\phi_r\phi_t\) on the public balanced \(B\)-range. A magnitude \(|A_{a,g,c}(z)|\ge\lambda\) requires
\[
           \left\|g(\psi_r+\psi_t)/(2\pi)\right\|\le1/(c\lambda),
\]
by the geometric sum and \(|1-\rho e^{2\pi i y}|\ge2\|y\|\) for \(0\le\rho\le1\). With \(A=g|\ell|s/M\ge1/8\), the inverse neighborhoods have count \(O(1+A)\) and total width \(O_R(s/(c\lambda))\) before rounding. Shift to \(p=B+1\), invert to \(q=n/p\), and cover by complete divisor windows of radius \(\lfloor n^{1/4}/32\rfloor\). This costs \(O_R(1+|\ell|+1/\lambda)\) windows since \(g=O(G)\), \(c\gg G\). For \(A<1/8\) the phase distance is \(\gg_R A\), so direct factoring is needed only when \(\lambda\le O_R(1/(cA))=O_R(1/(G|\ell|))\). Monotone inverse endpoints can be rounded outward at angular precision \(O(g|\ell|/M)\) for the scaled phase. If a factor is found the sums in (1) can be evaluated by binary powering. At a nonconstant kernel argument, \(1-|z|^g\ge1-|z|\gg M^{-2}\), from the geometric modulus formula and \(B\ge2\). Use the value one at \(z=1\). [Divisor-window algorithm and numerical guards](searching-resonance-windows-for-exact-periodic-lag-labels.md#from-a-threshold-to-complete-divisor-searches)

For a low-frequency tuple of nonzero coefficient with all \(|r_i|\le M/(64s)\), at least one pair in (1) has nonzero integer sum unless the tuple is constant. Indeed, simultaneous cancellation gives \(r_1=r_2=-r_3\), so \(h_2=0\) and \(h_3=-2r_3\bmod M\). The latter is a nonzero even harmonic when \(r_3\ne0\), at which every half-indicator coefficient vanishes. The cutoff excludes a wrap to zero.

Here is an explicit word-probability check. Use the dyadic majorant \(m_h=2^{-\lfloor\log_2\max(1,|h|)\rfloor}\) of \(|\widehat f_j(h)|\), and its computable sum \(Z=O(\log(2M))\). The absolute coefficient mass among constrained tuples with some \(|h_j|>T\) is at most \(4Z^3/T\). Solve for that \(h_j\), use \(|h_j|\,|\widehat f_j(h_j)|\le1\), and sum freely over the other three. Take \(T=\lceil256 Z^3\rceil,\ \delta=1/(256 Z^3)\). If \(3T>M/(64s)\), direct factorization costs polynomial work in \(\log(2n)\). Otherwise preflight a noncancelling pair on each of the \(O(T^3)\) nonconstant tuples with \(\max|h_j|\le T\) and nonzero coefficient. At threshold \(\delta\) each search costs a bit polynomial times \(O_R(1+T+1/\delta)\), including the small-\(A\) case. On misses the constant term \(1/16\) differs from each word mass by at most \(4Z^3/T+\delta Z^3\le5/256\). Every mass thus exceeds \(1/32\).

To get a sign of mean \(\nu_\epsilon/Z^3\), use the independent-gap sampler's dyadic tuple proposal and magnitude gate. Each open tuple has unconditional probability \(\prod_j|\widehat f_j(h_j)|/Z^3\). On opening, compare the real part of its normalized phase times (1) to a uniform threshold \(V\in(-1,1)\). For a nonconstant low tuple choose one noncancelling partner pair. On \(\lambda\le |V|<2\lambda\) a miss at \(\lambda\) decides the comparison using the sign of \(V\), since the second kernel has modulus at most one. An inverse-window hit supplies factors for exact lazy comparison. Bands below \(1/G\) pay direct factorization by their probability, and the other bands contribute \(O(\log G)\) to the averaged \(1/\lambda\) cost. Search decisions use only the dyadic band. If any \(|r_i|>M/(64s)\), factor directly at cost \(O(G)\) times a bit polynomial. This and the \(|\ell|\) term are paid **after** the magnitude gate: \(\max_i|r_i|\le\sum_j|h_j|\), and its open-tuple expectation is at most four by the same solved-coordinate sum used in the tail bound. On closed gates use a fair sign. [Tuple gate and positive-coin conversion](joint-half-period-observations-at-independent-periodic-lags.md#one-bounded-sign-with-the-required-mean)

## Returning the physical word

On the smaller role the cropped anchor and the independent uniform replacement on crop failure couple each ideal word to its physical word. Outside crop failure or total elapsed increment exceeding \(K\) they agree. Even with shared quotas the total mean elapsed increment is at most \(4Hs\), so the public exception bound is \(b_0=(n+4Hs)/K+4M/\sqrt K\). With factors known, draw the original one or two quotas only once, then sample conditionally independent negative-binomial waits at the specified gaps. The exact physical correction in the joint sampler applies with this coupled trial: open a \(4b_0\) gate, scale its exception coin, and generate the signed difference on an actual exception. Its mean equals the physical minus ideal word mass, and its reach pays the conditioned trial cost. The bounds above leave a constant physical mass floor for large \(n\). The existing sign-to-positive-coin conversion and uniform word proposal therefore cost polynomial expected work, as \(Z^3\) is polylogarithmic. Bounded inputs can be factored directly. On either larger role use the zero word with the existing rare any-hit correction conditional on the actual gap list; on role one draw that list and evaluate its deterministic timestamps. [Physical correction and all four roles](joint-half-period-observations-at-independent-periodic-lags.md#exact-physical-word-sampling)

## Four equally spaced observations can distinguish the two gap laws

On the smaller role set \(H=\lfloor\epsilon G^2\rfloor\) for sufficiently small fixed \(\epsilon>0\), and use three copies of the same \(D\) uniform on \([1,H]\). In the four-sign expansion the tuple \((-1,1,1,-1)\) has cumulative indices \((1,0,-1)\). Its coefficient \(|\widehat f(1)|^4\) multiplies \(\mathbb E|\phi_1|^{2D}\), bounded below by a positive constant since \(D=O(G^2)\) and \(B^2/M^2=O(G^{-2})\). The phases cancel pointwise.

The distinction persists after summing all the harmonics. Replace the three elapsed increments by their means \(DB\) conditional on \(D\). At the \(j\)-th displacement the expected absolute error is at most \(B\sqrt{jH}\), \(j\le3\), by the variance of the sum. Translation of a uniform grid site by \(u\) changes the half-bit with probability at most \(2|u|/M\). By the union bound the four-sign expectation changes by \(O_R(\sqrt\epsilon)\). In the resulting deterministic progression the moment at step \(\alpha=DB/M\) is exactly
\[
 C(\alpha)=\int_0^1\prod_{j=0}^3 f(x+j\alpha)\,dx,
\]
using the half-sign on the unit circle. Grid averaging equals this integral since all endpoints are grid points. The function has period \(1/2\) and is symmetric around \(1/4\). On \([0,1/4]\) it is linear between \(0,1/6,1/4\), with respective values \(1,-1/3,1\). Indeed the translated half boundaries change their order only when a difference of at most three steps is a multiple of \(1/2\). At \(1/6\) the sign product is negative on four of six sixths, and at \(1/4\) the opposite pairs have product \(+1\) together. Integration gives mean \(1/3\) on the circle. For \(\beta=B/M\asymp_R1/G\), averaging \(C(D\beta)\) over \(1\le D\le H\) differs from that mean by \(O(\beta+1/(H\beta))\): compare the Lipschitz function on successive intervals of length \(\beta\), then discard the last incomplete period. Thus the shared-gap fourth moment is at least \(1/4\) for sufficiently small fixed \(\epsilon\) and large \(n\).

With three **independent** gaps from the same interval each, the last displacement has nonconstant characteristic bounded by \(O_R(G/H)\) uniformly in frequency. Indeed \(|A_{1,1,H}(\phi_r)|\le 2/(H|1-\phi_r|)\) and
\[
 |1-\phi_r|^{-2}=1-1/B+\bigl(4B^2\sin^2(\pi r/M)\bigr)^{-1}.
\]
On mean-zero functions the last convolution therefore has normalized \(L^2\) operator norm \(O_R(G/H)\). The preceding residue is uniform, and the preceding three signs have product of modulus one. Cauchy–Schwarz bounds the independent fourth moment by \(O_R(G/H)=o(1)\). The two smaller-role ideal four-bit laws have total variation distance bounded below by a positive constant, and their physical corrections change each moment by at most \(2b_0\). This is a comparison conditional on the smaller role. Using it to identify an unknown factor would require an additional selection or recovery argument.

The distinction is also visible in the physical four-role mixture. Since \(K\equiv0\bmod M\) and \(3H<M/2\) for large \(n\), role one returns four ones under either gap law. After the \(s,s+1\) tests miss, each larger role returns four zeros with probability \(1-O(n/K)\), uniformly over both menus. The smaller role has weight \(1/4\). Thus the physical shared-minus-independent fourth-moment difference is \(1/12+O_R(\sqrt\epsilon)+o_\epsilon(1)\). The probability of even parity (sign product \(+1\)) differs by \(1/24+O_R(\sqrt\epsilon)+o_\epsilon(1)\) in the same direction. This statistic compares the two gap laws. Exact sampling of the entire four-bit word with three copies of one hidden \(D\) remains a separate problem.
