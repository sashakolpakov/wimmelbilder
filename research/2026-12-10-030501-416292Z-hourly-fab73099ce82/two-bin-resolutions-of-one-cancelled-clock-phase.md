# Two bin resolutions of one cancelled clock phase

Let \(n\ge3\) be odd, \(B=\varphi(n)\), and \(L=\lceil\log_2(2n)\rceil\). Let \(W\) be the time of the \(K\)-th success in independent trials of probability \(1/B\). One may use the original native quota or take \(K=n^{40}\). We use only \(n^{40}\le K\le n^{C_1}\) for an absolute \(C_1\) on large inputs. The phase measured on each draw is
\[
     Y=\{\alpha W\},\qquad \alpha=1/q-2/q',\qquad \{v\}=v-\lfloor v\rfloor .
\]
Both periods use the same timestamp. Below, each written pair has an associated integer \(C\) for which **the entire label \(\lfloor CY\rfloor\) has an exact sampler in expected polynomial bit work**. At each of precisely the same pairs, replace \(C\) by \(2C\) and retain just the parity of the label. Across the menu these bits suffice for complete verified factorization with \(O(L)\) fresh observations in expectation and polynomial additional work. The higher-resolution receiver assumes access to those parity bits. [Native waiting quota](factor-recovery-from-two-mixed-residues-of-one-waiting-time.md#a-pair-of-clock-periods-for-each-dyadic-frequency)

## Choosing the periods on each side of a dyadic phase

Write \(C_0=1024\), \(t=\lfloor\sqrt K/(C_0 n)\rfloor\), and take \(q\) nearest \(K/t\), resolving ties downward. For each \(m=2^j\), \(1\le j\le L-1\), define \(v>0\) by
\[
      \Gamma(v)=1/m,\qquad \Gamma(x)=\frac{2Kx^2}{q(q+x)} .
\]
Use the two positive integers \(\Delta_+=\lceil v\rceil+1\) and \(\Delta_-=\lfloor v\rfloor-1\). For either choice put \(q'=q+\Delta\), \(C=q+2\Delta\), \(a=-\alpha>0\), and \(r=\Gamma(\Delta)/K\). All periods, bin counts and quotas have \(O(L)\)-bit descriptions. Monotone rational comparisons \(2Km x^2\lesseqgtr q(q+x)\) determine both integer neighbours, including exact equality. A bounded initial range where the asymptotic guards below do not yet hold uses direct factorization and native sampling.

Uniformly over the menu, \(q=(1+o(1))C_0 n\sqrt K\) and \(v=(1+o(1))q/\sqrt{2Km}\). The latter follows by solving \(2Km(v/q)^2=1+v/q\). In particular the least \(v\) tends to infinity, since \(m\le2n\). On \([v-2,v+2]\),
\[
    \Gamma'(x)=\frac{2Kx(2q+x)}{q(q+x)^2}
              =\frac{2\sqrt2+o(1)}{C_0n\sqrt m}.
\]
Each chosen integer is between one and two units from \(v\). Therefore \(\Gamma(\Delta_+)-1/m>0\), \(\Gamma(\Delta_-)-1/m<0\), and on large inputs
\[
  \frac{1}{C_0 n\sqrt m}\le |\Gamma(\Delta)-1/m|
                       \le\frac{8}{C_0 n\sqrt m},\qquad 0<r\le\frac{2}{Km}.       \tag{1}
\]
Direct multiplication gives the two useful identities
\[
  1+C\alpha=\frac{2\Delta^2}{q(q+\Delta)}=r,\qquad
  a^{-1}=C+\frac{2\Delta^2}{q-\Delta}.
\]
The last fraction lies in \((0,1)\) for large \(n\) because it is \(O(n/(m\sqrt K))\). Thus \(C=\lfloor a^{-1}\rfloor\). The real time interval for one bin in each turn of the phase has length \(\ell=1/(a C)=1/(1-r)\in[1,2)\). Also \(a\asymp1/(n\sqrt K)\), and the center has slow variation in a trial totient:
\[
        \gamma=K\alpha+t=t-K/q+\frac{2K\Delta}{q(q+\Delta)}=O(1/n).
\]
Here \(|t-K/q|=O(t/q)=O(n^{-2})\). At the true integer \(B\), \(K\alpha B\equiv\gamma B\pmod1\).

## An exact draw at the aligned resolution

Let \(\pi_i=\Pr(\lfloor CY\rfloor=i)\). For \(x\in[n/(L+1),n]\), set \(\sigma_x=\sqrt{Kx(x-1)}\) and let \(\nu_i(x)\) be the probability of the same half-open bin for \(\{\gamma x+a\sigma_x Z\}\), with \(Z\) standard normal. Write \(\nu_i=\nu_i(B)\). The interval for \(x\) contains \(B\) by ordering the distinct prime divisors of \(n\). We show the pointwise lower bound
\[
              \pi_i\ge(1-\eta)\nu_i\quad\text{for every }i,\qquad
              \eta=2^{-\lfloor L/2\rfloor}.                               \tag{2}
\]

Write \(g\) for the real Gaussian density of mean \(KB\) and standard deviation \(\sigma=\sigma_B\). The uniform integer-site estimate \(|\Pr(W=w)-g(w)|\le C_2/(BK)\) follows by Fourier inversion for a sum of geometric waits. The proof and the matching Gaussian and native tail bounds use only \(B,K\). [Local estimate for the native waiting time](sharp-intervals-of-a-cancelled-mixed-clock-phase.md#a-continuous-comparison-for-sharp-intervals)

For each turn whose bin preimage meets \([KB-L\sigma,KB+L\sigma]\), use the *entire* preimage interval on that turn. There are \(O(1+aL\sigma)=O(L)\) such intervals. Each has length \(\ell\ge1\), and is half-open, so it contains an integer \(w\), also if one endpoint is integral. Choose one in each interval for the bound. They are distinct and each is an actual site for bin \(i\). Since \(\sup |g'|=O(1/\sigma^2)\) and \(\ell<2\), its selected site has native mass at least the Gaussian integral on that interval divided by \(\ell\), less \(O(1/\sigma^2+1/(BK))\). The intervals together contain all central Gaussian mass for this bin. The omitted Gaussian tail costs \(O(e^{-cL^2})\). With \(C\asymp n\sqrt K\) and \(B\ge n/(L+1)\), summing and scaling by \(C\) gives
\[
              C\pi_i\ge(1-r)C\nu_i-\operatorname{poly}(L)/\sqrt K .
\]
This argument uses a lower bound because a bin can contain two integer sites in a turn. No enumeration of turns or selected sites is needed by the unfactored sampler.

At the actual \(B\) the wrapped Gaussian density is uniformly at least \(\exp[-C_3(1+\log L)^6]=n^{-o(1)}\). Indeed \(n/B\le C_4(1+\log L)^3\) by the elementary Euler-product bound, and \(a\sigma\asymp B/n\), so the nearest Gaussian translate gives this estimate everywhere. Integrating it over the bin gives the same lower bound on \(C\nu_i\). Together with (1) and \(K\ge n^{40}\), the scaled estimate proves (2) for large \(n\). [Euler-product estimate and Gaussian density floor](sampling-a-critical-clock-from-one-blurred-totient-phase.md#correction-to-the-physical-waiting-time)

Here is how to draw the reference and the positive residual. The wrapped Gaussian density for trial \(x\) is bounded by \(O(L+1)\), and its derivative in \(x\) is bounded by \(\operatorname{poly}(L)/n\). Indeed its mode \(h\) has absolute weight \(\exp(-2\pi^2a^2\sigma_x^2h^2)\), with \(a\sigma_x\gg1/(L+1)\). Differentiation costs at most \(O(|h\gamma|+a^2Kn h^2)\), where both \(|\gamma|\) and \(a^2Kn\) are \(O(1/n)\). Integration over the bin gives these bounds for the scaled mass \(C\nu_i(x)\). Take a public integer \(H=O(L+1)\) exceeding its supremum. Propose a uniform bin index \(i\) and accept with probability \(C\nu_i(B)/H\). The mean acceptance is \(1/H\).

To make that comparison, hold one uniform threshold and strip dividing primes through dyadic \(X\) up to \(n\). The partial totient \(x_X=n\prod_{p\mid n, p\le X}(1-1/p)\) satisfies \(0\le x_X-B\le nL/X\). Evaluate the Gaussian integral at \(x_X\) to scaled precision \(1/X\), using its integrated Fourier series and another \(O(\log C)\) bits for scaling. The comparison uncertainty is \(\operatorname{poly}(L)/X\). For each proposed bin, before looking at the threshold, this bounds the probability of needing the next doubled cutoff up to an absolute constant. It pays \(O(X\operatorname{poly}(L))\) trial division per reached cutoff. With complete factors finish the same comparison, whose further precision has a geometric unconditional tail. Thus an exact \(\nu\)-proposal uses expected \(\operatorname{poly}(L)\) bit work. [Gaussian interval evaluation and held-threshold procedure](sharp-intervals-of-a-cancelled-mixed-clock-phase.md#one-threshold-and-a-binary-number-of-bins)

Open a gate of probability \(\eta\). On closure draw from \(\nu\). On opening factor \(n\) by trial division, sample a native waiting time with known \(B\), and compute its actual bin \(i\). Retain this proposal with probability
\[
                    1-(1-\eta)\nu_i/\pi_i .
\]
Repeat native proposals on this branch until one is retained. Equation (2) makes the acceptance probability valid, and its mean is exactly \(\eta\). The residual output and the closure branch therefore combine to give precisely \(\pi\). The factor search is paid by \(\eta\sqrt n=O(1)\). The conditional mean of \(1/\eta\) proposals is paid by the gate probability itself.

With factors, native waits have an exact sampler of polynomial expected bit work. The fine evaluator for \(\pi_i\) restricts the time axis to \(P\) consecutive integers around \(KB\), where \(P\asymp B(\sqrt{Kv}+v)\) is a power of two and \(v\) is the requested absolute bit precision plus \(O(L)\). Its interval preimages project to \(O(1+aP)\) integer intervals modulo \(P\) by exact rational endpoint rounding. Fourier inversion uses \(O(v)\) modes up to a Gaussian tail when \(v\ll K\), or the full grid, polynomial in \(v\), when \(v\ge cK\). This evaluator needs \(a\asymp1/(n\sqrt K)\), as here. The lower bounds on \(\pi_i,\nu_i\) lose at most \(O(\log C+(1+\log L)^6)\) guard bits in the ratio. Each native proposal thus costs polynomial expected work before testing its independent uniform acceptance threshold. The same expectation pays a trial even when its cost depends on its outcome. [Physical interval probabilities at arbitrary precision](sharp-intervals-of-a-cancelled-mixed-clock-phase.md#exact-fine-comparisons-after-factoring) · [Exact native draws with known parameters](critical-shared-menon-lags-and-a-gaussian-comparison.md)

## One extra output bit across the same menu

For each period pair request only the parity of \(\lfloor2CY\rfloor\). For every integer timestamp, including at all endpoints, this equals
\[
                 \lfloor 2C\{\alpha W\}\rfloor\bmod 2
                   =\lfloor 2\{rW\}\rfloor .
\]
Indeed \(C\alpha=r-1\), and removing an integer from either side before multiplying by two leaves parity unchanged. Thus this bit tests the half-circle containing \(rW\). Its real mean location is \(\mathbb E(rW)=\Gamma(\Delta)B\), and its standard deviation is \(r\sigma\le2B/(m\sqrt K)\).

Suppose the true lower prefix \(b_0=B\bmod(m/2)\) is known, initially zero at \(m=2\). If \(b_0/m\le1/4\) use the reading at \(\Delta_+\), otherwise that at \(\Delta_-\). The two possibilities for the next bit add either zero or \(1/2\) to this lower phase. By (1) the chosen displacement \(e_m=(\Gamma(\Delta)-1/m)B\) points into the same half, even when \(b_0=0\). It has magnitude between \(B/(C_0n\sqrt m)\) and \(8B/(C_0n\sqrt m)<1/16\). More explicitly, the displaced lower phase lies between \(|e_m|\) and \(1/2-|e_m|\), and the other candidate is its translate by \(1/2\). Therefore a fluctuation smaller than \(|e_m|\) preserves the correct next bit, with the half-open boundary convention above.

Chebyshev's inequality bounds the error for the correctly directed probe by \(O(C_0^2n^2/(mK))\). Draw both probes independently once at each level before decoding. Summing the error probabilities for the choices on the true prefix path over powers of two gives \(O(C_0^2 n^2/K)\) for the whole batch. All \(L-1\) decoded bits recover \(B<n\le2^{L-1}\). Reject out-of-range candidates. For a candidate totient, use capped modular squaring ladders with fresh random units, primality and perfect-power tests, and verify the prime product. A true totient gives complete factorization with constant probability in polynomial work. Restart with a fresh batch on failed verification. Thus the expected number of parity observations is \(O(L)\). No observations from different written pairs need to share a waiting time. [Verified completion from a candidate totient](native-unit-trials-and-finite-pilot-factor-recovery.md#recovering-a-period-and-factoring-the-same-input)
