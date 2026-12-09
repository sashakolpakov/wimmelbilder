# Exact spatial sampling at a high angular frequency

Let \(N\ge3,\ H\ge1\) be integers and \(k\in\mathbb Z\). Supply the full factorization of \(m=|N-k|>0\). The spatial Fourier label \(h\) conditional on this exact \(k\), together with its factorization, can be sampled in expected bit work polynomial in
\[
           n=2+\lceil\log_2(2NHm(1+|k|))\rceil
           \quad\text{and}\quad \tau(m).
\]
The polynomial has absolute exponents. The algorithm enumerates the positive divisors of \(m\). Its dependence on the angular frequency is through its bit length. The previous divisor-grouping algorithm has a bound polynomial in \(n\) and the numerical quantity \(1+\lceil |k|/H\rceil\), independent of the divisor count. [Previous all-frequency bound](spatial-frequency-updates-beyond-the-central-angular-band.md)

## The row law

Write \(W(x)=(x^{-1/2}+x^{1/2})\exp[-\pi(x+1/x)]\) and \(\operatorname{sinc}(y)=\sin(\pi y)/(\pi y)\) with value one at zero. The row has unnormalized weight \(H^{-2}W(h/H)^2c_h(m)^2\operatorname{sinc}^2(k/h)\), where \(c_h\) is the Ramanujan sum. For \(|k|\le H/2\) the central sampler already gives the theorem, including \(k=0\) when the required factorization is that of \(N\). Henceforth put \(K=|k|>H/2\). [Public Fourier law](joint-angular-and-spatial-fourier-power-sampling.md) · [Central sampler and positive expansion](spatial-fourier-sampling-from-a-factored-angular-offset.md)

Use the expansion \(c_h(m)^2=\sum_{aj=h,\,a\mid m}a^2\mu(j)^2\rho_a(j)\), where \(\mu\) is the Möbius function and
\[
                    \rho_a(j)=\prod_{\ell\mid a,\,\ell\nmid j}
                                      (1-2/\ell)
\]
over primes. At a prime power \(\ell^e\parallel h\), the two possible exponents in \(a\) are \(e-1\) and \(e\). They contribute \(\ell^{2e-2}\mathbf1_{\ell^{e-1}\mid m}\) and \(\ell^{2e-1}(\ell-2)\mathbf1_{\ell^e\mid m}\), respectively, giving the squared prime-power Ramanujan sum. Multiplication proves the expansion.

Multiply every target weight by the same positive factor \((K/H)^2\). For \(a\mid m\), \(j\ge1\), \(v=a/H\) and \(x=vj\), the resulting branch weight is
\[
 b(a,j)=\frac{v^2}{\pi^2}\,\mu(j)^2\rho_a(j)\,x^2W(x)^2
                       \sin^2(\pi K/(aj)).
 \tag{1}
\]
Write \(Z_a=\sum_{j\ge1}b(a,j)\) and \(Z_*=\sum_{a\mid m}Z_a\). An accepted pair gives \(h=aj\); its positive representations sum to the required spatial weight.

## A count of primes away from the sine zeros

Suppose \(J=H/a\ge n^2\), set \(Y=K/(2a)>J/4\), and take \(\delta=1/(100n)\). Consider primes \(J<\ell\le2J\) for which \(\|Y/\ell\|<\delta\), where the norm denotes distance to the nearest integer. Each divides some integer \(b'\) with \(|b'-Y|<2\delta J\): multiply the nearest integer by \(\ell\). These integers \(b'\) are positive because \(Y>J/4\); they are at most \(2K\) since \(J<2K/a\). There are at most \(4\delta J+1\) of them. Each has at most \(\log(2K)/\log J\le n/\log J\) distinct prime factors exceeding \(J\), where \(\log\) is natural. Altogether the number of these primes is at most
\[
                     (J/25+n)/\log J.
\]
For all sufficiently large \(n\), the prime number theorem gives at least \(J/(2\log J)\) primes in the interval, uniformly in \(J\ge n^2\). Thus \(\gg J/\log J\) odd primes remain. This is a count for each fixed \(K,a,H\); the algorithm will not have to find those primes. [Prime number theorem](https://dlmf.nist.gov/27.11)

Take \(j=2\ell\) for each remaining prime. Then \(j\) is even and squarefree, \(2<x\le4\), and the squared sine in (1) is at least \(4\delta^2\). Also \(\rho_a(j)\gg n^{-2}\): its factors involve only odd primes, whose \(i\)-th smallest is at least \(i+2\), and \(\prod_{i=1}^t i/(i+2)=2/((t+1)(t+2))\) with \(t\le\log_2(2m)\). On \([2,4]\), \(x^2W(x)^2\) has a positive minimum. Using \(vJ=1\) and \(\log J\le n\) gives
\[
                            Z_a\gg v/n^5 .
 \tag{2}
\]

For every \(a\) in this range assign rational proposal mass \(16v\). Put \(B=\lceil1/v\rceil\), choose \(t\ge0\) with probability \(2^{-t-1}\), and sample a uniform factored \(j\) in \(tB<j\le(t+1)B\). Call its point probability \(\nu(j)\). The bound \(x^2W(x)^2\le4e^{-x}\) follows directly from the displayed profile, by treating \(x\le1\) and \(x\ge1\) separately. As \(Bv\le2\) and \(x>t\), we have \(b(a,j)/\nu(j)\le16v\). Equation (2) pays for this whole proposal.

## Explicit finite weights and the infinite remainder

For the remaining divisors \(J=H/a<n^2\), put \(U=100n^4,\ J_*=\lfloor U/v\rfloor\). There are at most \(100n^6\) integers \(1\le j\le J_*\) per divisor. Factor each by trial division, compute \(\mu(j)^2\rho_a(j)\) exactly, and put \(\theta=\|K/(aj)\|\) by integer division. Skip exact zeros. Compute a positive dyadic \(W_+\) between \(W(x)^2\) and \(2W(x)^2\). Here \(n^{-2}<x\le U\); the elementary formula for \(W^2\) gives a lower bound of the form \(2^{-O(U+n^2)}\), so a certified factor-two upper approximation costs polynomial bit work. Set the rational point envelope to
\[
                 e(a,j)= v^2 \mu(j)^2\rho_a(j)\,x^2 W_+\theta^2.
\]
Since \(2\theta\le|\sin(\pi\theta)|\le\pi\theta\), it lies between \(b(a,j)\) and \((\pi^2/2)b(a,j)\). Exact rational distances handle labels arbitrarily close to a sine zero.

For \(j>J_*\) assign a further proposal mass of \(2^{-n^3}\) per remaining divisor. Again set \(B=\lceil1/v\rceil\). Take geometric \(t\) as above and draw a uniform factored \(j\) in \(J_*+tB<j\le J_*+(t+1)B\). Now \(x>U+t\). Writing \(\nu_*(j)=2^{-t-1}/B\), we have
\[
 \frac{b(a,j)}{\nu_*(j)}
      \le 8Bv^2\,2^t e^{-x}
      \le 128\,e^{-3U/4}\le 2^{-n^3}.
\]
Indeed \(Bv^2\le v+v^2\le x+x^2\), \(8(x+x^2)e^{-x/4}\le128\), and \(2^te^{-3t/4}\le1\). These bounds cover \(J_*=0\).

A lower bound for the total target pays for all infinite remainders. Put \(K_0=\max(H,n^2)\). For large \(n\), some prime \(K_0<r\le2K_0\) does not divide \(K\), since the sum of the logarithms of the primes in the interval is \(\gg K_0\), whereas \(K_0\ge n^2\) and \(\log K\le n\). At \(h=r\) the absolute Ramanujan sum is at least one, and \(|\sin(\pi K/r)|\ge2/r\). The rescaled row weight is consequently at least \(4W(r/H)^2/(\pi^2H^4)\). Since \(1\le r/H\le2n^2\), this gives \(Z_*\ge2^{-O(n^2)}\). The total assigned tail mass is at most \(m\,2^{-n^3}=O(Z_*)\). For the finitely many smaller \(n\), a prime \(r>K\) gives positive total mass, all proposal totals are finite and all envelope inequalities remain valid. Enlarging the absolute retry constant covers those inputs.

## Exact sampling and cost

Normalize the rational proposal totals over the enumerated divisors. Choose a large-\(J\) block, an individual finite point, or an infinite remainder by these totals. When proposing \((a,j)\), accept with probability (1) divided by its full unnormalized point envelope in that branch. Restart independently on rejection. The total envelope is \(O(n^5 Z_*)\) by (2), the finite-point comparisons and the tail estimate. The output has the desired law, with expected \(O(n^5)\) trials. Merge the known prime factors of \(a,j\) to return the factorization of \(h\).

The finite table has \(O((1+n^6)\tau(m))\) entries of polynomial bit length in \(n\). Even unreduced common denominators for their sums have polynomial bit length in \(n,\tau(m)\). For a block draw, sample a uniform factored integer up to its upper endpoint and reject the prefix below the block. In the shifted case the expected number of calls is \(1+t+J_*/B\le1+t+U\), and in the unshifted case it is \(1+t\). The endpoint bit length is polynomial in \(n,\log(2+t)\). Exact acceptance compares certified absolute enclosures of the ratio with independent uniform binary digits. The rational envelope and its inverse require polynomially many guard bits in \(n,t\), including the factor \(2^{n^3+t+1}\) for a tail proposal. The phase reduces modulo its period by integer arithmetic; a very small exponential can be enclosed directly at the required tolerance. Conditional on a proposal, the probability of needing more than \(b\) accuracy bits is \(O(2^{-b})\). Geometric block indices and the comparison therefore give polynomial expected work per trial. Independent restarts charge the mean per-trial work divided by the success probability. [Uniform factored-integer sampling](https://mit6875.github.io/FA23HANDOUTS/adam-kalai-generating-factored-numbers.pdf)

## Prescribing opposite angular labels at one modulus

For each sufficiently large \(N\), sample \(b\) uniformly with its factorization from \(1,\ldots,N-1\), and keep it when \(2N+b\) is prime. Put \(D=N+b\). The prime number theorem on \((2N,3N)\) gives acceptance \(\gg1/\log N\). The accepted \(D\) is uniform over this certified set, \(\gcd(D,N)=1\), and both \(|N-D|=b\) and \(N+D\) have known factorizations. At \(H=\lceil\sqrt N\rceil\), the theorem gives independent spatial draws at either prescribed label \(k=D\) or \(k=-D\), with expected bit work per draw polynomial in \(\log N\) averaged over certified moduli. Indeed for each fixed integer \(c\ge1\), the original mean of \(\tau(b)^c\) is \(O_c((1+\log N)^{2^c-1})\) by the elementary divisor moment bound, and certification increases this by at most the inverse acceptance probability. Any prescribed list of signs can use the same \(D\) with fresh randomness. [Divisor moment bound](nearby-factored-products-for-the-primitive-angular-spectrum.md)

The original two-reading experiment at \(X=N\) gives a different modulus law, weighted by the squared nonzero-multiple mass \(u_D^2\). Its total unnormalized mass is \(\gg H^4/N^3\) by the one-reading alias estimate and Jensen's inequality. Within that experiment the joint event consisting of this certificate and the particular ordered quotients \((+1,-1)\) has probability \(O(\log N/H)\). To check this, let \(Z_k=\sum_h w_{h,k}\) in the original normalization. Grouping by divisors of \(b=|N-D|\) yields \(Z_D\ll H^2\tau(|N-D|)/D^2\): each divisor \(a\) contributes at most \((H^2/D^2)v^2\sum_{j\ge1}(vj)^2W(vj)^2=O(H^2/D^2)\). For certified \(D\) the integer \(N+D\) is prime and at least \(2N\). On rows coprime to it \(|c_h(N+D)|\le1\), so \(Z_{-D}\ll H/D^2\) there by \(\sum_h h^2W(h/H)^2\ll H^3\). The remaining rows have \(h\ge2N\); using \(|c_h|\le h\) and exponential decay gives the same bound. Sum \(Z_D Z_{-D}\) over certified \(D\) using \(\sum_{b<N}\tau(b)\ll N\log(2N)\), then divide by the original two-reading mass. The bound concerns this particular signed certificate. Acquisition of the factor-revealing zero-label posterior remains open. [Generated-modulus law and normalization](independent-fourier-readings-at-one-generated-modulus.md)
