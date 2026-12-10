# Sampling the centered native waiting time

Let \(n\ge3\) be odd, \(B=\varphi(n)\), and \(L=\lceil\log_2(2n)\rceil\). In independent trials draw a uniform unit modulo \(n\), with success when the unit equals one. Let \(W_K\) be the time of the \(K\)-th success. For the public native quota \(K\), the **entire signed integer** \(W_K-KB\) has an exact sampler in expected polynomial bit work from \(n,K\) alone. The proof uses \(K\ge n^{40}\) for sufficiently large \(n\) and \(\log K=O(L)\), both satisfied by the native quota. A finite initial range can use complete factorization. [Quota and native trial definition](factor-recovery-from-two-mixed-residues-of-one-waiting-time.md#a-pair-of-clock-periods-for-each-dyadic-frequency)

One draw therefore supplies simultaneous residues of the same physical \(W_K\) at **all divisors of \(K\)**. The moduli may be written after the draw or chosen from earlier answers. More generally, for every rational \(\alpha\) with \(K\alpha\in\mathbb Z\), it supplies \(\{\alpha W_K\}=\{\alpha(W_K-KB)\}\) on that draw. Each subsequent answer uses ordinary arithmetic on the returned integer and its written operands. This applies regardless of the size of the combined period within \(K\).

## Drawing the reference without the totient

For \(n/(L+1)\le x\le n\), write \(\sigma_x=\sqrt{Kx(x-1)}\), and let \(g_x\) be the density of a real centered normal of standard deviation \(\sigma_x\). The interval contains \(B\), since ordering the distinct prime divisors gives \(n/B\le L+1\). Small \(n\) aside, \(x\ge2\). Set \(T=\lceil L n\sqrt K\rceil\), \(D=2T+1\), and
\[
 q_x(t)=\int_{t-1/2}^{t+1/2}g_x(v)\,dv,\qquad
 J_x=\int_{-T-1/2}^{T+1/2}g_x(v)\,dv.
\]
The reference has mass \(\nu(t)=q_B(t)/J_B\) for integers \(|t|\le T\) and zero elsewhere. Since \(T/\sigma_x\ge L\), one has \(1-J_x\le 2e^{-L^2/2}\). The truncation and every proposal site have \(O(L+\log K)\)-bit descriptions.

Propose an integer \(t\) uniformly from \([-T,T]\), and accept with probability \(Dq_B(t)/H\) for a public integer \(H=O((L+1)^2)\) bounding \(Dq_x(t)\) for all trial \(x,t\). Indeed \(D/\sigma_x=O(Ln/x)\) and \(\sup g_x\le1/\sigma_x\). The mean acceptance probability is \(J_B/H\). For the comparison with a uniform tape we also have the pointwise derivative estimate
\[
 \left|\partial_x g_x(v)\right|
   =g_x(v)\left|\frac{\sigma_x'}{\sigma_x}\right|
                       \left|\frac{v^2}{\sigma_x^2}-1\right|
   \le\frac{C}{x\sigma_x},\qquad
 \left|D\,\partial_x q_x(t)\right|\le C(L+1)^3/n .
\]
Here \(\sigma_x'/\sigma_x=(2x-1)/(2x(x-1))\).

For dyadic \(X\) up to \(n\), trial division gives the integer \(x_X=n\prod_{p\mid n,\,p\le X}(1-1/p)\) within \(nL/X\) of \(B\). Compare a single held uniform threshold to \(Dq_{x_X}(t)/H\) using \(1/X\) numerical precision and the extra \(\operatorname{poly}(L)/X\) guard from the derivative. Refine only on ambiguity. For each fixed proposal \(t\), reaching the next cutoff requires the threshold to be within \(\operatorname{poly}(L)/X\) of its fixed true value. This pays \(O(X\operatorname{poly}(L))\) trial-division work per reached stage. Cap the final doubling at \(n\), then refine the same comparison to completion. Excess precision has a geometric unconditional tail. Renewal at success probability \(J_B/H\) gives polynomial expected work per reference draw. [Held-threshold partial-totient evaluation](sampling-a-mixed-clock-residue-from-low-totient-bits.md#deterministic-partial-totients-and-a-single-random-comparison)

All needed normal integrals have polynomial bit cost at \(u\) bits of absolute precision. The standardized endpoints for \(q_x(t)\) and \(J_x\) have magnitude \(O((L+1)^2)\). For instance integrate the Taylor series of \(\exp(-z^2/2)\) from zero to each endpoint. With \(O((L+1)^4+u+1)\) terms and a sufficiently large constant, the exponential remainder bound from the first omitted absolute Taylor term gives the required precision. The largest intermediate magnitude costs \(O((L+1)^4+\log(2+u))\) guard bits, in addition to the requested precision and the \(O(\log D)\) bits used before scaling a mass by \(D\). Rational arithmetic and square-root enclosures suffice for the standardized endpoints.

## Pointwise domination and the full tails

Let \(\pi(t)=\Pr(W_K=KB+t)\) and put \(\sigma=\sigma_B\). On the entire support of \(\nu\), write \(z=t/\sigma\), so \(|z|\le C(L+1)^2\). There \(w=KB+t\) and \(w-K\) are each comparable to \(KB\), since \(B\ge2\) and \(L^2/\sqrt K=o(1)\). The geometric waiting-time mass obeys
\[
       \left|\log\frac{\pi(t)}{g_B(t)}\right|
                    \le C(1+|z|^3)/\sqrt K .                           \tag{1}
\]
For detail, the exact mass is \((K/w)\Pr(\operatorname{Bin}(w,1/B)=K)\). Stirling's formula gives its prefactor \(\sqrt{K/(2\pi w(w-K))}\), multiplied by \(\exp(-I(w)+O(1/K))\), where
\[
 I(w)=K\log(KB/w)+(w-K)\log\!\frac{(w-K)B}{w(B-1)}.
\]
At \(w=KB\) the rate and its first derivative vanish and the prefactor is \(1/(\sqrt{2\pi}\sigma)\). On the segment between \(KB\) and \(w\) one has \(I''(w)=K/[w(w-K)]\), \(|I'''(w)|\le C K/(KB)^3\), and the logarithmic derivative of the prefactor is \(O(1/(KB))\). Taylor expansion gives (1), including both truncation endpoints. [Waiting-time Stirling estimates](critical-shared-menon-lags-and-a-gaussian-comparison.md#a-local-gaussian-coupling-for-two-count-laws)

For \(|v-t|\le1/2\), the logarithms of \(g_B(v)\) and \(g_B(t)\) differ by \(O((1+|z|)/\sigma)\). Integrating over the unit cell and using (1) gives \(\pi(t)\ge q_B(t)\exp[-C(1+L)^6/\sqrt K]\). Set \(\gamma=2^{-\lfloor L/2\rfloor}\). Since \(J_B\ge1-2e^{-L^2/2}\), for all sufficiently large \(n\) we have
\[
                       \pi(t)\ge(1-\gamma)\nu(t)
                         \qquad (t\in\mathbb Z).                         \tag{2}
\]
Outside the reference support this follows from \(\nu(t)=0\). Thus the following gate restores even the unbounded positive tail of the physical integer.

With probability \(1-\gamma\) return a fresh reference draw. Otherwise completely factor \(n\) by trial division to get \(B\). Repeatedly draw a native \(W_K\) with this known parameter and put \(t=W_K-KB\). If \(|t|>T\) return \(t\) immediately. Otherwise retain \(t\) with probability
\[
                         1-\frac{(1-\gamma)\nu(t)}{\pi(t)} .
\]
Repeat on rejection. Equation (2) makes this a valid probability, and a native proposal is retained with mean \(\gamma\). Therefore the gate returns mass \(\pi(t)-(1-\gamma)\nu(t)\) after multiplication by its opening probability. Together the branches produce exactly \(\pi\).

Known-parameter native proposals use successive doubling time blocks with exact binomial counts, then hypergeometric bisection to locate the target success. Their expected bit cost is polynomial in \(L+\log K\), including the unbounded waiting-time bit length. On the bounded comparison branch, (1) gives \(\pi(t)\ge\exp[-C(1+L)^4]/(C n\sqrt K)\). Absolute mass enclosures lose only polynomially many extra bits in the division. Compute \(\pi(t)=\binom{w-1}{K-1}B^{-K}(1-1/B)^{w-K}\) by three log-factorials and logarithms with guard bits for cancellation, and compute \(\nu(t)\) using the normal integrals and \(J_B>1/2\). The log-factorials to \(s\) absolute bits cost polynomial work in \(s+\log(2w)\) by the explicit Stirling remainder algorithm. A fresh threshold gives a geometric precision tail for each retention test, uniformly over central proposals. The gate pays both the \(O(\sqrt n\operatorname{poly}(L))\) factor search and the conditional mean of \(1/\gamma\) native proposals. This proves the full expected-work claim. [Binary-sized count arithmetic](binary-count-conditions-on-shared-elliptic-roots.md#sampling-a-binary-sized-binomial-count) · [Known-parameter waiting-time sampling](critical-shared-menon-lags-and-a-gaussian-comparison.md#a-local-gaussian-coupling-for-two-count-laws)
