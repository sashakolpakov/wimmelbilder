# Lifting a sampled square to a joint low and physical lag

Let \(n>1\) be odd, \(L=\lceil\log_2(2n)\rceil\), and \(m\ge1\) be a binary integer. Assume that every prime divisor of \(n\) exceeds \(2m\). At a common unit low \(u\bmod n\), let \(J_1,J_2\) be the normal high digits of two replicas at equality power \(m\). For \(F(z)=\sum_{s^2=1\bmod n^2}e_{n^2}(sz)\) and \(e_b(x)=\exp(2\pi i x/b)\), the global triple weight is \(|F(u+nJ_1)F(u+nJ_2)|^{2m}\). Equivalently in this parameter range, choose a uniform unit low first, then draw the two highs independently at that low. Put
\[
        W=2(J_1-J_2)\pmod n,\qquad A=W^2\pmod n .
\]
The physical record considered here consists of \(Y=u^2\bmod n\) and \(\Delta=uW\bmod n\), the common low and the lag of the squared lifts. [Physical line identity](factoring-from-a-lag-on-two-split-conic-fourier-lines.md)

**Theorem.** Given \(n,m\) and any \(A\) in its support, there is an exact sampler of \((Y,\Delta)\) conditional on this very \(A\). It returns the requested pair on every branch. Averaged over the original distribution of \(A\), its expected bit work is polynomial in \(L,\log(2m)\). The converse map from a record to its square is deterministic, \(A=\Delta^2Y^{-1}\bmod n\). Hence a sample of \(A\) and the conditional sampler produce the correct joint law of all three quantities. This prices conversion from an already sampled \(A\); a particular square can have a larger conditional running time.

## The local law and the singular primes

At \(D=p^e\parallel n\), put \(P=n/D\) and \(h_a=\binom{2m}{m+a}/\binom{2m}{m}\) for \(|a|\le m\). The independent local \(W\)'s have density relative to uniform
\[
      f_D(w)=\sum_{a=-m}^m h_a^2 e_D(aP^{-1}w)
            =1+2\sum_{a=1}^m h_a^2\cos(2\pi aP^{-1}w/D).                  \tag{1}
\]
Moreover \(u\) is independent of \(W\) and uniform on the units. To see this, let \(r=[2P^{-2}u]^{\rm signed}_D\). In each replica take \(k\bmod D\) such that \(2P^{-2}(u+nJ)=r+Dk\bmod D^2\). The row weights are \(\cos^{2m}(\pi(k+r/D)/D)\), whose normalized Fourier labels \(a=-m,\ldots,m\) are distinct modulo \(D\) and have coefficients \(h_a e_{D^2}(ar)\). The zero coefficient gives a constant raw row sum. The difference \(k_1-k_2=P^{-1}W\bmod D\) cancels the phases in the autocorrelation, yielding (1). In particular \(f_D\) is real and nonnegative. CRT factors these statements over all whole prime powers. [Unaliased autocorrelation and its valuation probabilities](warm-sampling-of-physical-lags-at-a-common-square-low.md#exact-local-promotion-when-p2m)

Compute \(g=\gcd(A,n)\) and factor just \(g\). For a bound explicitly in its largest prime base \(p_{\max}(g)\), successively double the search limit and remove all prime divisors up to that limit with the factorial-block algorithm of Pollard and Strassen. The search terminates once the cofactor is 1 or a certified prime. The first bound exceeding \(p_{\max}(g)\) suffices, giving cost \((1+\sqrt{p_{\max}(g)})\operatorname{poly}(L)\), taking \(p_{\max}(1)=1\). Remove from \(n\) the **entire** powers of the identified bases and call the remaining modulus \(N\). Then \(A\) is a unit modulo \(N\). Each recovered \(D=p^e\) is coprime to \(N\) and to the others. [Cost of a bounded prime search](sampling-product-congruences-by-prime-size.md)

On \(N>1\), draw one uniform unit \(b\) by gcd rejection and output \((b^2A^{-1},b)\bmod N\). Indeed for any compatible root \(W\bmod N\), the variable \(b=uW\) is a uniform unit, and \(u^2=b^2A^{-1}\). Thus this conditional law is independent of which such root occurred, even when the prime divisors of \(N\) are unknown. Gcd rejection has polynomial mean cost since \(N/\varphi(N)\le1+\omega(N)\). Skip this part for \(N=1\).

## Sampling an exposed square fiber

At a recovered \(D=p^e\) we have \(p\mid A\). For \(e=1\), its sole root is \(W=0\); draw a fresh uniform local unit \(u_D\) and return \((u_D^2,0)\) here. For \(e\ge2\), use the following uniform proposal on the full square fiber.

* If \(A=0\bmod D\), use the single progression \(w=p^{\lceil e/2\rceil}t\) with \(t\) uniform modulo \(p^{\lfloor e/2\rfloor}\). This includes roots of every possible higher valuation and the zero root itself.
* Otherwise \(v_p(A)=2j\) with \(1\le j<e/2\). Find one unit root \(v_0\) of \(A/p^{2j}\) modulo \(p^{e-2j}\), using a root modulo \(p\) and lifting with the unit derivative \(2v_0\). Even a scan through \(p\) candidates to find the first root costs \(p\operatorname{poly}(L)\) once on this component. The two disjoint progressions are \(w=\pm p^jv_0+p^{e-j}t\bmod D\), with \(t\bmod p^j\). Draw the sign fairly and \(t\) uniformly. Dividing the square congruence by \(p^{2j}\) proves these two progressions are exhaustive.

Every progression just used for \(e\ge2\) has additive step of order \(p^k\ge p\). In (1), averaging any nonzero frequency along it gives zero, since \(p\nmid aP^{-1}\) for \(0<|a|\le m\). The mean of \(f_D\) on **each** progression is therefore exactly one, regardless of its starting point. Let \(B=1+\lceil2\sqrt m\rceil\). Since \(h_a\le e^{-a^2/(2m)}\) for \(a\ge1\), Gaussian integral comparison gives
\[
                   0\le f_D(w)\le \sum_a h_a^2\le1+\sqrt{\pi m}\le B.
\]
Accept \(w\) with probability \(f_D(w)/B\), drawing a fresh proposal on rejection. The mean acceptance is \(1/B\) at every exposed square for \(e\ge2\). The accepted law is precisely (1) conditioned on \(W^2=A\bmod D\). Draw an independent uniform unit \(u_D\) and return \((u_D^2,u_Dw)\bmod D\). Combine both output coordinates across \(N\) and all recovered powers by CRT. Conditioning on \(A\) imposes exactly the separate local square conditions, so this assembly has the joint conditional distribution claimed.

## Precision and expected cost

For absolute comparison precision \(2^{-b}\), retain terms of (1) through
\[
 T=\min\{m,\lceil\sqrt{m(b+4\lceil\log_2(2m)\rceil+10)}\rceil\}.
\]
If any terms are omitted their total absolute contribution is at most \(2m e^{-T^2/m}\). Compute \(h_0=1\) and \(h_a=h_{a-1}(m-a+1)/(m+a)\) successively to fixed precision. The multipliers are at most one, so per-step roundoff \(2^{-s}\) gives cumulative coefficient error at most \(O(T2^{-s})\), or \(O(T^2 2^{-s})\) in the sum. Evaluate cosines at the reduced rational phases modulo \(D\), symmetrize as in (1), and use \(s=b+C(L+\log_2(2m)+1)\) guard bits. With a sufficiently large absolute \(C\), the tail and arithmetic errors enclose the acceptance probability within \(2^{-b}\). All arithmetic for one term costs polynomially many bit operations in \(s\). Lazy comparison with a fresh uniform gives an exact decision in \(O(\sqrt m\,\operatorname{poly}(L,\log(2m)))\) expected bit operations per proposal, uniformly in \(w\), by the geometric ambiguity bound. Renewal with mean acceptance \(1/B\) charges \(O(m\,\operatorname{poly}(L,\log(2m)))\) per local conditional draw. Uniformity here concerns expected work over fresh proposal and comparison randomness at a fixed supplied \(A\).

It remains to price which prime powers were exposed. Since \(p\mid A\) iff \(p\mid W\), (1) gives
\[
 \Pr(p\mid A)=
 \begin{cases}
    C_m/p,&e=1,\qquad C_m=\sum_a h_a^2\le1+\sqrt{\pi m},\\
    1/p,&e\ge2 .
 \end{cases}
\]
For \(e\ge2\), summation on the multiples of \(p\) kills all nonconstant characters; for \(e=1\) the multiples consist only of zero. Therefore
\[
 \mathbb E\sqrt{p_{\max}(g)}
    \le 1+\sum_{p\mid n}\sqrt p\,\Pr(p\mid A)
    =O(1+\omega(n)),
\]
using \(p>2m\) in the first case. Although an exponent-one hit may be relatively frequent, it requires only the singleton operation. At exponent at least two the total expected extra charge is at most
\(\sum_{p^e\parallel n,\ e\ge2}(p+m)\Pr(p\mid A)\operatorname{poly}(L,\log(2m))\), which is polynomial by \(p>2m\) and \(\omega(n)\le L\). This covers \(A=0\bmod n\) as well as partial singularities. All probabilities used in this final accounting are for the original square law. The local algorithms themselves work for every square in its support.

The conditional comparison and the accounting for singular prime powers were developed in joint discussion.
