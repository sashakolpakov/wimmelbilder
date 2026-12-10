# Sampling a critical mixed-clock residue from a blurred totient phase

Let \(n\ge3\) be odd, \(B=\varphi(n)\), \(L=\lceil\log_2(2n)\rceil\), and fix one \(j\in[1,L]\), with \(m=2^j\). Use the original public quota \(K\) and period \(A=dq_j\) of the two-clock experiment. Here \(d\) is the least power of two at least \(L^2\), and \(W\) is the uncensored time of the \(K\)-th success in independent rate-\(1/B\) trials. We use the following effective properties for sufficiently large \(n\),
\[
  32n\sqrt K\le A\le128n\sqrt K,\quad K\gg n^4,\quad
  \log K=O(L),\qquad K/A=t+1/m+\xi,\quad t\in\mathbb Z,\quad
  |\xi|\le C d^2/n^2 .
\]
The parameters \(K,A,t,\xi\) are public and computed with integer arithmetic. A fixed finite initial range can be handled by direct factorization and finite rational convolution. [Construction of the original periods](factor-recovery-from-two-mixed-residues-of-one-waiting-time.md#a-pair-of-clock-periods-for-each-dyadic-frequency)

Suppose each fresh oracle call at this one \(m\) returns
\[
       Y=B+G_1-G_2\bmod m,\qquad \Pr(G_i=k)=(1-\rho)\rho^k,\quad
       k\ge0,\qquad \rho=1-1/m ,
\]
with the two counts independent. There is an exact sampler for \([W]_A\) with expected bit work and expected number of oracle calls polynomial in \(L\). It supplies both clock residues of that timestamp and their agreement under any prescribed rotations. The result applies to the original \(n\)-based periods on every odd input, including when \(B/n\) is small. Each output uses fresh randomness. The theorem assumes the specified noisy modular label at the requested level. Its unconditional arithmetic supplier has a separate cost. [Wrapped geometric label and unconditional supplier](unconditional-costs-for-critical-mixed-clock-residues.md#two-phase-comparisons)

## Sampling a positive Gaussian reference from noisy labels

Write \(e(u)=\exp(2\pi i u)\), \(\beta=B/m+\xi B\), and \(s_x^2=Kx(x-1)/A^2\), \(\alpha_x=2\pi^2s_x^2\). Let \(s=s_B\). The wrapped Gaussian density of standard deviation \(s\) is
\[
 f_s(u)=\sum_{h\in\mathbb Z}\exp(-2\pi^2s^2h^2)e(hu)
       =\frac1{\sqrt{2\pi}s}\sum_{z\in\mathbb Z}\exp(-(u-z)^2/(2s^2)).
\]
The second identity follows by taking Fourier coefficients of the periodized normal. Our reference law on \(0\le y<A\) has mass \(\nu(y)=f_s(\beta-y/A)/(A Z)\), where \(Z=A^{-1}\sum_y f_s(\beta-y/A)\). The variance, center and normalizer may all be unknown.

The interval \(n/(L+1)\le x\le n\) contains \(B\), since ordering the distinct prime factors bounds \(n/B\le L+1\). For large \(n\) it has \(x\ge2\), and throughout it \(c/(L+1)^2\le\alpha_x\le C\) and \(|\alpha_x'|\le C/n\). The Fourier series bounds \(\sup_u f_{s_x}(u)\le C_0(L+1)\). Choose a public integer \(H\) of order \(L+1\) with \(H\ge e\, C_0(L+1)\). For fixed \(y\) the potential to be simulated is
\[
                       D_y=\log H-\log f_s(\beta-y/A)\ge1 .
\]
Jacobi's triple product gives, for \(\alpha=2\pi^2s_x^2\),
\[
 \log f_{s_x}(u)=c(\alpha)+2\Re\sum_{h\ge1} b_h(\alpha)e(hu),\qquad
 c(\alpha)=\sum_{k\ge1}\log(1-e^{-2k\alpha}),\qquad
 b_h(\alpha)=\frac{(-1)^{h+1}e^{-h\alpha}}{h(1-e^{-2h\alpha})}.
\]
Indeed the phase-dependent factors are \(|1+e^{-(2k-1)\alpha}e(u)|^2\). Expand their logs and sum the geometric series over \(k\). All sums converge absolutely for each positive \(\alpha\). [NIST Digital Library of Mathematical Functions, Jacobi's triple product, Eq. 20.5.9](https://dlmf.nist.gov/20.5.E9)

Let \(k_h=\mathbb E e(h(G_1-G_2)/m)\). Summing the two geometric series gives \(k_h^{-1}=1+4\rho\sin^2(\pi h/m)/(1-\rho)^2\le1+4\pi^2h^2\). Draw a positive integer \(h\) with probabilities \(w_h=1/[h(h+1)]\), and independently draw one oracle label \(Y\). At a trial value \(x\), form the real score
\[
 S_x=\log H-c(\alpha_x)-
    \frac{2 b_h(\alpha_x)}{w_h k_h}\,
    \Re e\!\left(h(Y/m+\xi x-y/A)\right).
\]
At the true \(x=B\), the expectation of \(S_B\) is \(D_y\). A public integer \(W_0\), polynomial in \(L\), can be chosen so \(|S_x|\le W_0/4\) uniformly, and \(|\partial_x S_x|\le P_0(L)/n\) for an effective polynomial \(P_0\). To see this, \(1-e^{-2h\alpha_x}\ge c'/(L+1)^2\), and the absolute log derivative of \(|b_h|\) with respect to \(\alpha\) is at most \(C h(L+1)^2\). Differentiating \(c\) gives \(\sum_k 2k e^{-2k\alpha}/(1-e^{-2k\alpha})\). Its absolute value and that of \(c\) itself are polynomial in \(L\), using \(-\log(1-z)\le z/(1-z)\). Each remaining bound requires only a fixed power of \(1+h\) times \(\exp(-c h/(L+1)^2)\), whose maximum is polynomial in \(L\). The phase derivative costs \(2\pi h|\xi|\), with \(n|\xi|\le C d^2/n\). All constants follow from the public period bounds. Take \(W_0\ge4\).

One can sample the \(p_y=(1+D_y/W_0)/2\) coin without knowing \(B\). Conditional on \(h,Y,y\), compare a fresh uniform threshold to \((1+S_B/W_0)/2\). At cutoffs \(X=1,2,4,\ldots\), capped at the first power of two at least \(n\), strip all prime bases up to \(X\) by trial division. The partial totient \(x_X=n\prod_{p\mid n,\ p\le X}(1-1/p)\) satisfies \(0\le x_X-B\le nL/X\). Compute the threshold at \(x_X\) to \(1/X\) and use the derivative bound for the remaining uncertainty. Both arguments stay in the stated \(x\)-interval. Retain the same uniform threshold until decided. Conditional on \(h,Y,y\) before testing it, the probability of needing the next cutoff is at most \(\min(1,\operatorname{poly}(L)/X)\). This pays the \(O(X\operatorname{poly}(L))\) arithmetic work of each doubled cutoff. There are \(O(L)\) stages. At complete factorization any additional precision has an unconditional geometric tail under the same threshold. [Partial-totient comparisons](sampling-a-mixed-clock-residue-from-low-totient-bits.md#deterministic-partial-totients-and-a-single-random-comparison)

For bit precision \(b\), the \(c(\alpha)\) sum can be cut at \(C(L+1)^2(b+\log(2L)+1)\) terms. The omitted tail is bounded using \(-\log(1-z)\le z/(1-z)\) and the geometric sum. The arguments \(1-e^{-2k\alpha}\) in the logs and the denominator of \(b_h\) are bounded below by \(c'/(L+1)^2\). Exponentials of very negative arguments can be enclosed by zero and the requested upper error. Range reduction in the rational phase and precision increased by \(O(\log(2h)+L+\log(2+b))\) for the polynomial prefactors give bit cost polynomial in \(L+b+\log(2h)\), using ordinary power series and range reduction. To draw \(h\), a convenient implementation draws a dyadic band \([2^a,2^{a+1})\) with probability \(2^{-a-1}\) and a uniform integer in the band, then accepts with probability \(2^{2a}/[h(h+1)]\), restarting otherwise. This has constant mean trials and accepted law \(w_h\). The bit length of \(h\) has an exponential tail. The uniform derivative guard applies even for the largest retained band. These estimates give polynomial expected bit cost per input coin, for each fixed \(y\).

## From the log score to the reference law

To get a \(D_y/W_0\)-coin, generate \(b_*=2(1-p_y)\) and complement its bit. Here \(0\le b_*\le1-1/W_0\). The following odds walk records the bit price when the gap is inverse polynomial. At stages \(j'\ge0\) put \(D_0'=1\), \(D'_{j'+1}/D'_{j'}=1+2^{-j'-3}/W_0\), and barrier \(T_{j'}=128W_0\,2^{j'}\). Start at exponent \(i=1\) in stage zero. Step down with probability \(D'_{j'}b_* /(1+D'_{j'}b_*)\), otherwise up. A coin race realizes this by choosing the \(2D'_{j'}\) branch against weight 1. On the former, step down on a success of an independent \((1-p_y)\)-coin and retry on failure. On the latter, step up. At zero return one. At the barrier continue with the same exponent in the next stage with probability \((D'_{j'}/D'_{j'+1})^{T_{j'}}\), otherwise return zero. [Bounded odds walk with slack](stationary-menon-intervals-from-a-reciprocal-divisor-count-coin.md#selecting-a-changed-cell-with-the-original-coin)

The walk preserves the mean of \((D'_{j'}b_*)^i\), taking the terminal values one and zero on its two exits. Since \(D'_{j'}\le\exp(1/(4W_0))\), the upward drift is at least \(c/W_0\). Stopping first after a bounded number of steps gives an expected \(O(W_0T_{j'})\) steps per reached stage by the drift bound. Continuation at a barrier has probability at most \(e^{-14}\). The bounded martingale therefore returns a bit of mean \(b_*\). Each race has constant expected rounds. The \(D'_{j'}\) rationals have polynomial bit length in \(j'+\log(2W_0)\), and one may implement the barrier coin with at most \(T_{j'}\) rational comparisons. The geometrically decreasing chances of reaching the stages pay the full expected bit work and the expected number of input coins, polynomial in \(L\).

Propose \(y\) uniformly modulo \(A\). Draw \(\operatorname{Pois}(W_0)\) and accept if every one of that many independent \(D_y/W_0\)-coins is zero. The acceptance at \(y\) is exactly \(\exp(-D_y)=f_s(\beta-y/A)/H\). The Poisson count may be formed from \(W_0\) independent Poisson variables of mean one, each by threshold comparison to the exponential-series CDF. Both its count and excess precision have summable polynomial moments. For example the \(k\)-th cumulative cut needs extra \(u\) threshold bits with unconditional probability at most \(2^{1-u}\) and is reached only in a factorially decreasing tail. Cauchy–Schwarz combines these bounds. The cost is polynomial in \(L\). The mean acceptance per site proposal is \(Z/H\). In fact
\[
     Z=\sum_{a\in\mathbb Z}\exp(-\alpha_B A^2 a^2)e(a A\beta)
       =1+O(\exp(-cKB(B-1)))
\]
by discrete orthogonality. Here \(A\beta=KB-AtB\) is integral, so \(Z\ge1\). Thus rejection yields \(\nu\) in expected polynomial work and polynomially many fresh oracle calls, uniformly in \(n,j\).

## Correction to the physical waiting time

Let \(\pi(y)=\Pr([W]_A=y)\). We bound \(\pi/\nu\) uniformly to pay the correction. With \(G_B(\theta)=[1+B(e^{-i\theta}-1)]^{-1}\), the native coefficients are \(G_B(2\pi h/A)^K\). For \(|B\theta|\le c_1\) a Taylor expansion gives
\[
       \log G_B(\theta)=i B\theta-\tfrac12 B(B-1)\theta^2+
                         O(B^3|\theta|^3).
\]
Indeed expand \(e^{-i\theta}\) and the logarithm about one with \(|B(e^{-i\theta}-1)|\le c_1\). Both the native exponent after multiplying by \(K\) and the Gaussian exponent have real part at most \(-c_2s^2h^2\) in that range, by \(|G_B(\theta)|^{-2}=1+4B(B-1)\sin^2(\theta/2)\). Integrating the exponential along the segment between the exponents bounds the coefficient difference by \(C s^3 |h|^3 e^{-c_2s^2h^2}/\sqrt K\), using \(B\ge2\). Their linear phases agree since \(KB/A\equiv\beta\bmod1\). Summing the low modes costs \(O(1/(s\sqrt K))\). The other native modes of the signed fundamental range contribute \(O(Ae^{-c_3K})\) since \(|\theta|\ge c_1/B\) there. The omitted infinite Gaussian tail is \(O((1+s^{-1})e^{-c_4K})\). Comparing the two Fourier inversions gives
\[
              \sup_y |A\pi(y)-f_s(\beta-y/A)|
                    \le C L/\sqrt K+O((A+L)e^{-c_5K}).
\]

For the lower bound at the true \(B\), one has \(n/B\le C(1+\log L)^3\) by an elementary Euler-product estimate. Put \(Y_0=L^2\), \(z=1+1/\log Y_0\). For primes \(p\le Y_0\), \(p^{-1}\le e\,p^{-z}\) and \(\sum_{p\le Y_0}p^{-z}\le\log\zeta(z)\). Bounding the higher prime powers in \(-\log(1-1/p)\) by a summable \(O(p^{-2})\) yields a small-prime product at most \(C\zeta(z)^e\le C(1+\log Y_0)^e\) by integral comparison. The \(p>Y_0\) dividing \(n\) contribute at most \(\exp(O(L/Y_0))\). A nearest Gaussian lift therefore bounds \(f_s(u)\ge \exp[-C(1+\log L)^6]\) everywhere. Together with \(K\gg n^4\), the Fourier error and normalization imply \(\sup_y|\pi(y)/\nu(y)-1|\le n^{-2+o(1)}\). All bounds are effective.

Open an independent gate with probability \(\gamma=2^{-\lfloor L/2\rfloor}\). On closure draw the reference \(\nu\) as above. On opening obtain complete factors by trial division in \(O(\sqrt n\,\operatorname{poly}(L))\) bit work and compute \(B\). For large \(n\), the desired residual \(\eta=\nu+(\pi-\nu)/\gamma\) has \(\eta/\nu\) between \(3/4\) and \(5/4\). Propose from \(\nu\) with the known \(B\) and accept \(y\) with probability \([1+(\pi(y)/\nu(y)-1)/\gamma]/2\). Mean acceptance is \(1/2\). The mixture yields exactly \(\pi\).

For the factored branch, evaluate \(A\pi(y)\) by finite Fourier inversion with the Gaussian and saturated tail estimates. At \(b\) absolute bits a cutoff \(C(L+1)\sqrt{b+\log(2A)+1}\) suffices when \(b+\log(2A)+1\le cK/4\). Otherwise \(A=O(K)=O(b+L)\) and all modes are affordable. Bounded binary powering uses \(O(\log K)\) guard bits in addition to the denominator and summation guards. Compute \(f_s\) and \(Z\) using their Gaussian series, normalized as above. Even the coarse lower bound from \(s\ge c/(L+1)\) loses only \(O(L^2)\) precision bits in a division, and \(\gamma^{-1}\) adds \(O(L)\). With factors the reference proposal may use the same uniform-site rejection directly with \(f_s/H\). Uniform comparison thresholds make the mean work on each proposal polynomial in \(L\). Finally \(\gamma\sqrt n=O(1)\), which pays the trial division. This establishes the stated bound for the original full mixed-clock residue from independent blurred calls at that one level.
