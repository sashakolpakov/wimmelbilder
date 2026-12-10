# Critical shared Menon lags and a Gaussian comparison

Let \(n=pq\) for distinct unknown odd primes \(p<q\le Rp\), with \(R\) fixed and known. Write \(G=\lceil n^{1/4}\rceil,\ s=\lceil\sqrt n\rceil\). Take an even period \(M\asymp G^3\), an integer \(H\asymp G^2\), and \(K=5^{16}(16nM(4H+1))^8\), with fixed known scale bounds. A uniform divisor selects one grid of size \(1,p-1,q-1,(p-1)(q-1)\). On a grid of size \(B\), let \(T_j\) be the time of the \(j\)-th success on a Bernoulli trajectory of rate \(1/B\). With one hidden independent \(D\) uniform in \(\{1,\ldots,H\}\), observe the four bits
\[
 X_{K+jD}=\mathbf1_{\{T_{K+jD}\le (K+jD)s,\ [T_{K+jD}]_M<M/2\}},
                          \qquad 0\le j\le3 .
\]
Here \([\,\cdot\,]_M\) is the least nonnegative residue. At the smaller stochastic size \(B=p-1\), set
\[
                   \sigma=\sqrt{HB(B-1)}/M.
\]
Suppose a nonnegative binary rational \(\sigma_0\) and a positive rational error allowance \(\Delta\) with \(|\sigma-\sigma_0|\le\Delta\) are supplied. For every fixed \(a>0\), the four physical bits have an exact sampler in polynomial expected bit work in the written input lengths if \(\Delta\le n^{-a}\). The parameter pertains to the original \(H\) and \(M\). The construction uses a known-factor coupling with mismatch probability \(O_R(n^{-1/10}+\Delta)\), with constants also depending on the fixed scale bounds. [Physical sampler below the critical scale](exact-four-bit-sampling-at-one-shared-menon-lag.md)

## A local Gaussian coupling for two count laws

Let \(X\) have one of the following integer distributions with mean \(\mu\), standard deviation \(w\), and comparison parameter \(m\):

* For the number of slots through \(d\ge1\) successes at rate \(1/B\), \(B\ge2\) an integer, take \(\mu=dB,\ w^2=dB(B-1),\ m=d\).
* For \(\operatorname{Bin}(T,\pi)\), \(0<\pi<1\) a written rational, take \(\mu=T\pi,\ w^2=T\pi(1-\pi),\ m=w^2\). Assume \(m\ge1\). In particular this permits \(\pi=B^{-2}\).

With independent uniform jitter on \([-1/2,1/2)\), let \(Y\) be the jittered count. Its total variation distance from \(N(\mu,w^2)\) is at most \(C_0 m^{-1/5}\), for example with \(C_0=10^6\). Moreover one can sample \(X\) jointly with a standard normal \(Z\) so that \(Y=\mu+wZ\) except with this probability. The construction uses the written parameters of the relevant count law. Sampling the discrete data, making the coupling decisions, and reading either real output to a specified number of bits take expected work polynomial in the written bit lengths and requested precision.

To prove the estimate, let \(x\) be the integer nearest \(y\), \(f(y)=\Pr(X=x)\), and \(g\) the normal density. On the central range \(|y-\mu|\le w m^{1/10}\), put \(z=(x-\mu)/w\). It suffices to treat \(m>10^{30}\), since the stated bound is at least one otherwise. There \(|z|\le2m^{1/10}\). For the waiting time, write its mass as \((d/x)\Pr(\operatorname{Bin}(x,1/B)=d)\). Stirling's formula gives the prefactor \(\sqrt{d/[2\pi x(x-d)]}\), times \(\exp(-I(x)+O(1/d))\), where
\[
 I(x)=d\log\frac{dB}{x}+(x-d)\log\frac{(x-d)B}{x(B-1)} .
\]
At \(\mu\), \(I=I'=0,\ I''=1/w^2\). In general \(I''(x)=d/[x(x-d)]\). On the central segment from \(\mu\) to \(x\), both \(x\ge\mu/2\) and \(x-d\ge\mu/4\) hold, and \(|I'''(x)|\le64d/\mu^3\).

For the binomial, the prefactor is \(\sqrt{T/[2\pi x(T-x)]}\), the exponential remainder in the log mass is \(O(1/m)\), and \(I(x)=x\log(x/\mu)+(T-x)\log((T-x)/(T-\mu))\). Its value and first derivative again vanish at \(\mu\), with \(I''(x)=1/x+1/(T-x)\). Both \(\mu,T-\mu\) are at least \(m\); on this same standardized central range \(x\ge\mu/2,\ T-x\ge(T-\mu)/2\). This gives \(|I'''(x)|\le8/m^2\), uniformly for the rare binomial clock as well.

In either case the quadratic approximation to \(I(x)\) differs from \(z^2/2\) by at most \(11|z|^3/\sqrt m\). The log prefactor differs from its value \(-\log(\sqrt{2\pi}w)\) at \(\mu\) by at most \(4|z|/\sqrt m\), by differentiating the displayed prefactors on the central segment. The three log-factorial remainders together cost at most \(2/m\) by the bound \(1/(12j)\) at a positive integer \(j\). Replacing \(x\) by \(y\) in the normal quadratic costs at most \((1+|z|)/\sqrt m\). These inequalities give \(|\log(f(y)/g(y))|\le200 m^{-1/5}\) centrally. The normal tail and the jittered-count tail outside the range have total probability at most \(3m^{-1/5}\) by their variances \(w^2\) and \(w^2+1/12\). Integration gives the claimed bound. [Stirling remainder on the positive real axis](https://dlmf.nist.gov/5.11.ii)

For the joint draw, sample \(X,Y\) first. With probability \(\min(1,g(Y)/f(Y))\), take \(J=Y\). Otherwise propose a fresh \(J\) from density \(g\) until accepting it with probability \((1-f(J)/g(J))_+\). Set \(Z=(J-\mu)/w\). On the first branch the mass has density \(\min(f,g)\). The fresh branch supplies \((g-f)_+\), so \(J\) is exactly normal, and the rare retry is entered with precisely its one-trial acceptance probability. Its unconditional mean number of proposals is at most one. Set \(f=0\) outside the count support, including proposals rounding below \(d\) in the waiting-time case.

Only individual log masses are needed. Sample a binary-sized binomial directly. An unbounded waiting time can be drawn by processing successive independent blocks of doubling length with binomial counts until the target success falls in one block, then locating it by hypergeometric bisection. After a horizon \(v\) its survival probability is at most \(dB/v\), which bounds every fixed moment of the excess bit length beyond \(\log_2(2dB)\). For the density tests use log-factorials, logarithms and a clipped exponential of the log ratio with a fresh uniform threshold. A continuous normal proposal can use the Box–Muller formula with lazy uniform tapes. Its radius has Gaussian tails and the number of leading zero bits in its radial uniform tape has a geometric tail. For rounding a normal proposal, its density folded modulo one is bounded by \(1+2/(\sqrt{2\pi}w)\), by bounding the two monotone tails with integrals. Near a half-integer this gives \(O(2^{-\ell})\) mass in a strip of width \(2^{-\ell}\), since \(w\ge1\). These bounds pay for the precision of all comparisons, including the extra \(\log(2+\mu+w)\) bits to locate a scaled normal. Each fresh residual proposal is charged when reached; its cost may depend on its own outcome. For further bits of \(J\), the retained first-branch tapes have subprobability dominated by their original law, and the retained residual normal tapes likewise by one unconditioned normal proposal. [High-precision log masses and count generation](binary-count-conditions-on-shared-elliptic-roots.md#sampling-a-binary-sized-binomial-count) · [Hypergeometric location](factored-menon-grids-conditioned-on-a-binary-zero-quota.md#bounding-the-proposal-sum-by-grid-counts)

## Independent uniform angle and noise parameter

Define a public experiment using independent uniform \(u,\alpha,V\in[0,1)\) and independent standard normals \(Z_1,Z_2,Z_3\). With \(f=\mathbf1_{[0,1/2)}\) on the circle, its word is
\[
       Y_j=f\left(u+j\alpha+
                   \sigma_0\sqrt V\sum_{i=1}^{j}Z_i\right),\qquad 0\le j\le3 .
\]
The common random \(V\) controls the variance of all three increments. The following coupling at \(B=p-1\) realizes exactly this joint public distribution.

First test \(s,s+1\) for proper divisibility and use known-factor simulation immediately on a hit. Otherwise \(B\le s-2\), and each larger grid size is at least \(s+1\). Use the cropped-anchor flag at \(T_K\), which makes its residue uniform on the flag and guarantees \(T_K\le K(s-1)\). Replace its residue by a fresh uniform residue off the flag, and jitter the resulting site by an independent uniform fraction of a site to obtain \(u\). Thus \(u\) is uniform independently of the gap and the future waits. The flag failure or a total elapsed increment greater than \(K\) has probability at most \(b_0=(n+3Hs)/K+4M/\sqrt K\). Outside this event all physical bits hit their horizons, and the jitter leaves their half-bits unchanged. [Anchor coupling](exact-four-bit-sampling-at-one-shared-menon-lag.md#a-coupled-mismatch-trial-with-known-factors)

Write \(\beta=B/M,\ A=H\beta,\ N=\lfloor A\rfloor\). It suffices to treat \(A\ge2\), since at the stated scales \(A\asymp_R G\) and a public lower bound for \(A\) is given below. For an independent uniform \(E\in[0,1)\), let \(t=(D-1+E)\beta\), uniform on \([0,A)\). On \(t<N\) set
\[
       \alpha=\{t\},\qquad V=(\lfloor t\rfloor+E')/N
\]
with independent uniform \(E'\). Conditional on this event the turn number and fractional part are independent and uniform on their respective sets, so \((\alpha,V)\) has product uniform law. On the remaining part refresh both by fresh independent uniforms. The refresh probability is at most \(1/A\). Off the refresh, the circular distance from \(\alpha\) to \(D\beta\) is at most \(\beta\), and
\[
         |V-D/H|\le 1/N+1/A+1/H\le3/A+1/H .
\]
The bound compares \(V\) with \(t/N,t/A,D/H\) in order. Since \(\mathbb E V^{-1/2}=2\), the mean of \(|\sqrt V-\sqrt{D/H}|\) times the nonrefresh indicator is at most \(2(3/A+1/H)\).

For each of the three disjoint groups of \(D\) waits, apply the local coupling independently conditional on \(D=d\). Its normal output is standard for every \(d\). Therefore the three normals are independent of each other, of \((D,\alpha,V)\), and of \(u\), even though each is coupled to its own elapsed time. The chance of any failed local match is at most \(3C_0\mathbb E D^{-1/5}\le4C_0H^{-1/5}\). On a match each integer elapsed time differs by at most \(1/2\) from \(DB+\sqrt{DB(B-1)}\,Z_i\).

Given displacements independent of \(u\), their half-bits differ with probability at most twice their circular distance. Union over the three positive \(j\), discarding the exceptional indicators when bounding a nonnegative displacement error. The mismatch probability of the physical and public words is at most
\[
 b_0+4C_0H^{-1/5}+1/A+12\beta+6/M+
                9\big[\Delta+2\sigma(3/A+1/H)\big].                    \tag{1}
\]
Indeed \(2\sum j=12\) accounts for slope and site jitter, and \(\mathbb E|\sum_{i\le j} Z_i|\le\sqrt j\) with \(2\sum\sqrt j<9\). When \(H\asymp G^2,\ M\asymp G^3\), (1) is \(O_R(n^{-1/10}+\Delta)\).

## Restoring the exact experiment at the supplied scale

A public rational upper bound \(b\) for (1) is obtained by replacing \(H^{-1/5}\) by \(1/\lfloor H^{1/5}\rfloor\), \(\beta\) by \(s/M\), \(\sigma\) by \(s\lceil\sqrt H\rceil/M\), and \(A\) by \(A_-=HB_-/M\), where \(B_-=\max(2,\lfloor\sqrt{n/\lceil R\rceil}\rfloor-1)\). Factor directly when \(A_-<2\). The fixed scale bounds put the true \(\sigma\) in a known compact subinterval of \((0,\infty)\) for all sufficiently large inputs. They permit a known enlarged range \(0<c\le\sigma_0\le C\) when \(\Delta\le n^{-a}\), handling a fixed initial range by direct factoring. On \(V\ge1/2\) the wrapped density of each independent Gaussian displacement, conditional on \(V,\alpha\), is everywhere at least \((\sqrt{2\pi}C)^{-1}\exp(-1/(4c^2))\), by the nearest integer translate. Choose a fixed positive rational \(\lambda\le1\) below this number. Hence every public word has probability \(\nu_x\ge\rho=\lambda^3/32\). A public draw uses the displayed normals and circle tests. The coupled draw uses the same tests after the three local couplings. Since \(u\) is uniform and independent of all the displacements, each half-boundary strip costs probability proportional to its width. The uniform and normal tails give polynomial expected precision work for both experiments, including square roots at \(V\) close to zero.

Let \(P_x\) be the physical word mass on the smaller role. A known-factor coupled trial gives coins of means \(a_x=\Pr(\mathrm{physical}=x,\mathrm{public}\ne x)\) and \(d_x=\Pr(\mathrm{public}=x,\mathrm{physical}\ne x)\), with \(a_x,d_x\le b\) and \(P_x-\nu_x=a_x-d_x\). Open a gate of probability \(\gamma=\min(1,16b/\rho)\) and factor on opening. Draw the public word on closure, and draw the physical one directly when \(\gamma=1\). Otherwise on opening propose \(x\) from the public law and accept with probability
\[
             \frac12\left(1+\frac{a_x-d_x}{\gamma\nu_x}\right).
\]
To obtain the first ratio, scale an \(a_x\)-coin by \(1/\gamma\) with the fixed-gap linear factory, then race the result against an independent public \(x\)-coin on equiprobable sides until one succeeds. The first side wins with odds \(a_x/(\gamma\nu_x)\le1/16\). The fixed-gap odds factory converts those odds to a coin; repeat with fresh \(d_x\)-coins for the other ratio. A fair choice of the first coin or the complement of the second implements acceptance. Each ratio costs \(O(1/(\gamma\nu_x))\) coupled and public trials in expectation. The proposal mean acceptance is \(1/2\), and the resulting open-branch law is \(\nu_x+(P_x-\nu_x)/\gamma\). The gate therefore pays for the coupled trials and restores the exact physical law. [Scaled coins and odds conversion](searching-resonance-windows-for-exact-periodic-lag-labels.md#restoring-both-hit-conditions)

Draw the grid role uniformly. On the deterministic role use the original single \(D\). On each larger role the probability of any hit is at most \(4(s+1)^2/K\); use the all-zero word and its gated exact any-hit correction. Thus a bit polynomial times \(1+F(n)\min(1,16b/\rho+8(s+1)^2/K)\) bounds the total expected work, where verified complete factorization has \(F(n)=\exp((1+o(1))\sqrt{\log n\log\log n})\). This proves the supplied-parameter assertion, since \(F(n)=n^{o(1)}\). [Larger-role correction](joint-half-period-bits-at-two-central-menon-hitting-times.md#paying-for-the-correction) · [Lenstra and Pomerance, §10](https://www.cs.umd.edu/~gasarch/TOPICS/factoring/rigorous.pdf#page=28)
