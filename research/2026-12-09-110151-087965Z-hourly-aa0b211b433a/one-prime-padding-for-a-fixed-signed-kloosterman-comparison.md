# Factoring with one prime pad in the fixed signed Kloosterman comparison

For \((m,6)=1\) let \(H(m)=m^{-1}\mathrm{Kl}_{m^2}(1,1)\), also the real number \(m^{-1}\sum_{x\bmod m^2}e_{m^2}(3x-x^3)\), where \(e_d(t)=\exp(2\pi i t/d)\). At a composite integer \(n\) awaiting a split, all oracle queries in the following reduction have modulus parameter
\[
                         m=nP
\]
for a single newly generated prime \(P>n^2\). There is no fixed calibrating prime in \(m/n\).

**Theorem.** Suppose an oracle answers \([H(m)\ge1]\) correctly with probability at least \(2/3\) at every \(m\) with \(|H(m)-1|>1/64\), using independent coins on calls. Replies throughout the closed margin may be arbitrary bits. Then full integer factorization uses polynomial expected call count and overhead in the original bit length, with \(\log m=O(\log(2n))\) at each split. A uniform expected quarter-scale bound for the calls therefore gives the same bound for factorization. Once the factors have been recovered, arbitrary-precision trace values follow by multiplying the local cosines. The one-prime construction obtains a correlation on a randomly selected low digit. The earlier two-calibrator construction tunes a prescribed signed multiplier at every supplied square witness. [Pointwise signed construction and cubic identity](fixed-kloosterman-entry-and-one-signed-cubic-comparison.md)

## What one prime measures

Put \(L=\lceil\log_2(2n)\rceil\). Test primality and handle perfect powers by exact roots. Trial division through \(C L^5+C_*\), with absolute constants chosen below, either supplies a verified factor or leaves an odd \(n\) coprime to 6, with \(r=\omega(n)\ge2\) and all prime factors above the cutoff. Use \(F_n(a)=\sum_{z^2=1\bmod n^2}e_{n^2}(az)\). The stationary formula gives \(H(m)=F_m(2)\).

At the start of each round draw a uniform unit \(W_0\bmod n\). Take \(a_0=2W_0^{-2}\bmod n\) in \([0,n)\). At index \(0\le j<n\), put \(a=a_0+nj\). There is exactly one \(W_j\bmod n^2\) reducing to \(W_0\) with \(aW_j^2=2\bmod n^2\), found by one linear congruence. For a prime \(P\equiv W_j\bmod n^2\), CRT in the stationary formula gives, with \(\theta=2\pi a/n^2\),
\[
  H(nP)=F_n(a)\,2\cos\!\left(\theta-\frac{4\pi}{(nP)^2}\right).
  \tag{1}
\]
Indeed the target local coefficient is \(2P^{-2}=a\bmod n^2\). The terminal angle divided by \(2\pi\) is \(2/(nP)^2-a/n^2\bmod1\), by CRT at the simultaneous root \(+1\). In (1) replacing the second factor by \(2\cos\theta\) incurs error at most \(8\pi n/(nP)^2\) in \(H(nP)\), since the number of roots is at most \(n\). Our pretest ensures this error is below \(1/128\).

For a fixed sufficiently large effective integer \(A\), sample prime candidates uniformly in \((n^2,(n^2)^A]\) in the progression \(W_j\bmod n^2\), using a primality test. If there is no exceptional character modulo \(n^2\), every class has prime probability \(\gg1/L\). With an exceptional character the same bound holds in each class on which it is \(-1\). This is the favorable-class consequence of the effective weighted prime count, with the main-term multiplier at least one. Every real character modulo \(n^2\) factors through reduction modulo \(n\), since the kernel has odd order. Consequently, with probability at least \(1/2\) over the single \(W_0\) chosen for the round, **all** indices \(j\) are favorable. The algorithm does not need to recognize favorable rounds. [Thorner–Zaman, Corollary 1.4 and Remark 1.5](https://arxiv.org/pdf/2108.10878#page=3)

Fix a sufficiently small absolute \(\nu>0\). On each index call try at most \(C_\nu L\) candidates, returning NO on exhaustion. At the first prime found take a constant-size independent majority at that \(m=nP\). In a favorable round the exhaustion probability and majority-error probability outside the oracle margin can each be made at most \(\nu/2\). Write \(A(j)\in[0,1]\) for the conditional probability of a YES at the supplied \(j\), averaging the fresh candidate and oracle randomness with \(W_0\) fixed. In particular if every possible \(P\) at \(j\) gives \(H(nP)<1-1/64\), the false-positive probability is at most \(\nu\). If every \(P\) gives \(H(nP)>1+1/64\), the false-negative probability is at most \(\nu\). Calls at repeated indices use fresh independent randomness. The caps also apply on unfavorable rounds.

## Many distinct prime factors

For analysis only write \(n=\prod_{i=1}^r d_i\), \(d_i=p_i^{e_i}\). For uniform \(j\bmod n\), CRT gives independent angles \(\theta_i=2\pi a (n/d_i)^{-2}/d_i^2\bmod2\pi\), with the inverse in each expression taken modulo \(d_i^2\). Each ranges over a translated equally spaced \(d_i\)-point grid. Moreover
\[
  F_n(a)=\prod_i2\cos\theta_i,\qquad \theta=\sum_i\theta_i\bmod2\pi.
\]
Let \(S_d=\log|F_n(a)|\), which is finite since the local denominator squares are odd. The fixed-low-digit estimates give \(\mathbb E S_d^2\le C_1r\) and \(|\mathbb E S_d|\le C_1\sqrt r\log(2P_0)/\sqrt{P_0}\) if the smallest prime exceeds \(P_0\). These bounds are uniform in \(a_0\). [Local grid moment estimates and Fourier receiver](factoring-from-kloosterman-comparisons-at-one-prescribed-low-digit.md)

First take independent continuous angles \(\bar\theta_i\) uniform on the circle. Fold each modulo \(\pi\) into \(\phi_i\in[-\pi/2,\pi/2)\), and put \(t_i=|\phi_i|\),
\[
       S=\sum_i\log(2\cos t_i),\qquad U=\cos\!\left(\sum_i\phi_i\right).
\]
The continuous analogue of \((2\cos\theta)F_n(a)\) is \(2Ue^S\), since each discarded half-turn contributes the same sign to both factors. The one-angle log has mean zero by the sine doubling identity integrated over a period, positive variance and bounded fourth moment by its exponential lower tail. Independence and moment interpolation thus give \(\mathbb E S^2=vr\) with absolute \(v>0\), \(\mathbb E S^4\ll r^2\), and \(\mathbb E S_+=\mathbb E|S|/2\ge c_0\sqrt r\).

Conditional on \((t_i)\), the signs of \(\phi_i\) are independent fair signs. Hence
\[
 \mathbb E[U\mid(t_i)]=\prod_i\cos t_i\ge0,\qquad
 \mathbb E[U^2\mid(t_i)]=(1+\prod_i\cos(2t_i))/2.
\]
On \(G=\{\prod_i|\cos(2t_i)|\le1/2\}\) these imply \(\mathbb E[U_+\mid(t_i)]\ge1/8\), using \(|U|\ge U^2\), and \(\Pr(U\ge1/16\mid(t_i))\ge1/16\). Since \(t_i\) is uniform on \([0,\pi/2]\), Markov's inequality gives \(\Pr(G^c)\le2(2/\pi)^r\). For \(\mathcal P=G\cap\{S\ge\log64,\ U\ge1/16\}\) it follows that
\[
 \mathbb E[S\,1_{\mathcal P}]
 \ge\big(c_0\sqrt r-\log64-\sqrt{2vr}(2/\pi)^{r/2}\big)/16.
 \tag{2}
\]
The conditional step uses that \(S\) and \(G\) are determined by \((t_i)\). Fix an effective absolute \(r_0\) sufficiently large that (2) is at least \(c_1\sqrt r\) for \(r\ge r_0\), with \(c_1>0\) absolute. All constants here may be bounded using the one-dimensional log moments.

Couple each continuous angle to its nearest translated grid point \(\theta_i\), breaking measure-zero ties arbitrarily. This gives precisely the independent uniform discrete grids, hence a uniform physical \(j\). Discard \(D=\{\min_i|\cos\bar\theta_i|<\zeta/L^2\}\) for a small absolute \(\zeta>0\). Its probability is \(O(\zeta r/L^2)\), so \(\mathbb E[|S|1_D]\le\sqrt{vr\Pr(D)}\le c_1\sqrt r/8\) on fixing \(\zeta\) sufficiently small. The angular perturbation per block is at most \(\pi/p_{\min}\). Outside \(D\) all local signs are preserved and
\[
 |S_d-S|\le \frac{2\pi r L^2}{\zeta p_{\min}},\qquad
 \left|\cos\!\left(\sum_i\phi_i^{\,d}\right)-U\right|\le\frac{\pi r}{p_{\min}},
\]
where \(\phi_i^{\,d}\) are the folded discrete angles. These inequalities follow from the mean value theorem on each arc avoiding a cosine zero. Taking \(C\) sufficiently large in the \(CL^5\) pretest makes the log error at most \(\min(1/100,c_1/8)\) and the cosine error less than \(1/100\). Thus on \(\mathcal P\setminus D\), (1) is above 2 for every candidate prime, and
\(\mathbb E[S_d1_{\mathcal P\setminus D}]\ge (3c_1/4)\sqrt r\). This expectation is taken under the coupling. The conditional response probability depends only on the resulting index.

For the negative part, \(S_d<-\log4\) implies \(H(nP)\le1/2\) for every \(P\) directly from (1), so \(A(j)\le\nu\) on these indices. The entire range \(-\log4\le S_d<0\) can cost at most \(\log4\). Other positive contributions can be dropped. For favorable rounds we obtain
\[
 \mathbb E[A(j)S_d]\ge (1-\nu)(3c_1/4)\sqrt r-\log4-\nu\sqrt{C_1r}.
 \tag{3}
\]
Choose \(\nu\) sufficiently small, increase \(r_0\) if necessary, and enlarge the pretest constant so that the discrete mean is small enough. Then
\[
                    \mathbb E[(2A(j)-1)S_d]\ge c_2\sqrt r
\]
for an effective \(c_2>0\). This is the weighted correlation promise of the prescribed-low-digit receiver. In particular one bounded search round can detect a Fourier frequency with proper gcd with \(n\). The derivation required reliable comparisons only strictly outside the fixed margin.

## Bounded number of distinct prime factors

Now let \(2\le r<r_0\). Use the public gate
\[
 J=\{j:\ |a/n^2-1/6|\le\alpha\},\qquad \alpha=10^{-4},
\]
with \(a=a_0+nj\) in its canonical interval. This is a consecutive interval with at least \(\alpha n\) indices after the pretest. On \(J\), \(c(j)=2\cos\theta\) satisfies \(|c(j)-1|\le4\pi\alpha\) and \(|c(j)^2-1|<1/128\). Subtract the two globally known roots from \(F_n(a)\), writing
\[
 V(j)=F_n(a)-c(j)=\sum_{z\in\mathcal Z} b_z e_n(zj),\qquad
 \mathcal Z=\{z\bmod n:z^2=1,\ z\ne1,-1\}.
\]
Here \(b_z=e_{n^2}(a_0 z')\) for the unique root lift \(z'\bmod n^2\), so \(|b_z|=1\). The polynomial \(V\) is real. By (1), \(H(nP)-1=c(j)V(j)+c(j)^2-1+E\) with \(|E|<1/128\). Whenever \(|V(j)|>1/16\) on \(J\), the signed reply \(+1\) for YES and \(-1\) for NO therefore agrees with the sign of \(V(j)\) with probability at least \(1-\nu\), uniformly in favorable rounds.

Let \(M=|\mathcal Z|=2^r-2\). Distinct \(z,w\in\mathcal Z\) with \(w\ne-z\) agree at some local prime power \(p_i^{e_i}\), since the two choices there are precisely \(+1,-1\). Thus their difference has least signed absolute value at least \(p_{\min}\). For \(w=-z\) the difference \(2z\) has square \(4\bmod n\), and is neither \(2\) nor \(-2\bmod n\). Its least signed absolute value is at least \(\sqrt{n+4}\). A finite geometric sum on \(J\) now gives
\[
 \mathbb E_{j\in J}|V(j)|^2\ge M-\frac{M(M-1)n}{2|J|\,\min(p_{\min},\sqrt{n+4})}\ge M/2.
\]
Choose \(C_*>2^{r_0+1}/\alpha\) in the pretest and use \(n\ge p_{\min}^2\). Since \(|V|\le M\), the gate mean of \(|V|\) is at least \(1/2\). Put \(G(j)=1_J(j)(2A(j)-1)\). The gate mean of \((2A-1)V\) is at least \((1-2\nu)/2-2/16\), hence \(\mathbb E_j[G(j)V(j)]\ge\alpha/4\) for the chosen small \(\nu\). Some mixed frequency \(z\in\mathcal Z\) must satisfy \(|\widehat G(z)|\ge\alpha/(4M)\), by expanding the real polynomial \(V\) in the correlation. Its gcd after subtracting one gives a proper factor, including for nontrivial prime-power divisors of \(n\).

## One capped round and verified recursion

The algorithm does not use \(r\) or the exceptional character. Run both frequency searches in each round with their respective bounds. In the many-factor case the cited fixed-low-digit theorem for fixed \(c_2\) supplies a useful amplitude at least \(c_3/\sqrt L\) for \(2A-1\). In the bounded case use the smaller uniform threshold \(\alpha/(4\cdot2^{r_0})\) for \(G\). Both searches use polynomially many observations. In the gated search a sample of \(G\) is the signed reply multiplied by \(1_J\). The capped interval-energy procedure uses independent fresh replies at both sample indices, including coincident indices, and a polynomial bank sufficient for all nodes in its dyadic search tree. The Dirichlet-kernel estimator uses dyadic lag probabilities with an \(O(L)\) absolute envelope; Hoeffding bounds and a union bound over the tree give constant probability of retaining every above-threshold singleton. The node count at each depth is capped at \(O(1/\text{threshold}^2)\) by Parseval on the good estimation event. Exceeding a cap aborts that search. [Bounded search and independent records](one-bit-square-modulus-kloosterman-comparisons-and-factorization.md)

For returned frequencies \(h\), test \(\gcd(h,n)\) and \(\gcd(h\pm1,n)\) and use only verified proper factors. Each favorable round has constant success probability by the applicable one of the two arguments. For an explicit cap when drawing \(W_0\), try \(O(L)\) uniform residues, stopping at the first unit and restarting the round if none occur. The fraction of units is at least \(1/(1+\omega(n))\), so this loses at most another constant factor and preserves uniformity of the accepted unit. All prime trials, observations and tree sizes are capped also on unfavorable rounds. Uniform integer generation and the scalar queries themselves may be charged in expected time. Fresh independent rounds therefore succeed in polynomial expected work outside the scalar calls, with \(P\le(n^2)^A\) on every query. Recursive verified splitting proves the theorem. The argument supplies no estimate for the single trace from varying primes in one fixed progression alone.
