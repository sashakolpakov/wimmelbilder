# A full physical lag and a coarse bin of its common low

Let \(n=pq\) with distinct odd primes \(p\le q\le Rp\), where \(R\ge1\) is fixed and the factors are hidden. Put \(L=\lceil\log_2(2n)\rceil\). At binary equality power \(m\ge1\), write \(Y=u^2\bmod n\) for the common unit square low and \(\Delta=2u(J_1-J_2)\bmod n\) for the physical lag. The law on \(u,J_1,J_2\) has one global normalization with weights \(\left|F(u+nJ_1)F(u+nJ_2)\right|^{2m}\), where \(F(z)=\sum_{s^2=1\bmod n^2}e_{n^2}(sz)\) and \(e_d(x)=\exp(2\pi i x/d)\). These are the two observables on the pair of primitive split-conic Fourier lines. [Physical construction](factoring-from-a-lag-on-two-split-conic-fourier-lines.md)

**Theorem.** There is an exact sampler returning the full \(\Delta\) together with the bin of the canonical \(Y\in[0,n)\) from that same record. The ordered integer bin boundaries may be supplied after seeing \(\Delta\). For at most \(B\ge1\) boundaries the expected bit work, apart from the cost of supplying them, is \(\operatorname{poly}_R(m,B,L)\). The same holds for bins of one specified unit affine permutation \([aY+b]_n\), with \(a,b\bmod n\) allowed to depend on \(\Delta\). The work bound is polynomial in the numerical \(m,B\).

Take \(X=\max(16,2m)\). If \(n\le RX^2\), factor by trial division and use the known-factor global triple sampler to return both observables directly. This costs polynomial work in the stated parameters. Otherwise \(p\ge\sqrt{n/R}>X\). Use the exact unaliased sampler for the full \(\Delta\). The remainder of the algorithm draws the bin **conditionally on this sampled residue**. [Lag and known-factor global samplers](warm-sampling-of-physical-lags-at-a-common-square-low.md)

## The conditional square low

Let \(W=2(J_1-J_2)\bmod n\) and \(d\) range over \(p,q\); set \(P=n/d\). In the unaliased range, \(u\) is a uniform unit independent of \(W\), and the two local components of \(W\) are independent. The local mass at \(x\bmod d\) is \(f_d(x)/d\), where
\[
 f_d(x)=\sum_{j=-m}^m h_j^2 e_d(jP^{-1}x),\qquad
 h_j=\frac{\binom{2m}{m+j}}{\binom{2m}{m}},\qquad
 C_m=f_d(0)=\sum_j h_j^2\le1+\sqrt{\pi m}.
\]
Indeed the conditional Fourier phases cancel between replicas and the local row sums are independent of the unit low. The two normalizations, global and separately conditional on an initially uniform unit, agree in this range. Also \(d-C_m\ge d/2\) since \(d>16\) and \(m<d/2\). [Local autocorrelation and independence](lifting-a-sampled-square-to-a-joint-low-and-physical-lag.md)

Write \(\delta=[\Delta]_d\). At \(\delta=0\), \(W_d=0\), and the local \(Y\) is the square of a uniform unit. At \(\delta\ne0\), sampling \(u_d W_d=\delta\) has the same likelihood \(1/(d-1)\) for every nonzero \(W_d=x\). Therefore the conditional law draws \(x\ne0\) with probability \(f_d(x)/(d-C_m)\) and sets \(Y_d=\delta^2/x^2\bmod d\). These descriptions factor across \(p,q\). In particular if \(\Delta=0\) in \(\mathbb Z/n\), generate \(Y\) by squaring a uniform unit without factoring. If \(\gcd(\Delta,n)\) is proper it supplies both primes. At a nonzero local lag, uniform nonzero \(x\) followed by acceptance with probability \(f_d(x)/(1+\lceil2\sqrt m\rceil)\) gives the required local draw in \(O(\sqrt m+1)\) expected trials. The short trigonometric sums can be evaluated to precision \(2^{-s}\) in \(\operatorname{poly}(m,L,s)\) work, giving exact lazy acceptance. CRT of the sampled local lows then provides the bin.

## An interval discrepancy uniform in the unit lag

Now assume \(\Delta\) is a unit and fix its value. At a nonzero local frequency \(a'\bmod d\), the conditional characteristic coefficient of \(Y_d\) has modulus
\[
 \left|\frac{1}{d-C_m}\sum_{j=-m}^m h_j^2
       \sum_{x\in\mathbb F_d^\times}e_d(jP^{-1}x+a'\delta^2/x^2)\right|
                              \le \frac{6 C_m}{\sqrt d}.                     \tag{1}
\]
For \(c\ne0\), the phase \(jx'+c/x'^2\) has one finite pole of order two, prime to the odd characteristic, and polynomial part of degree one or zero. Apply the pure additive case of Cochrane and Pinner, Theorem 1.1: in their notation \(g=1,\ M\le1,\ L_{\rm paper}=3\), so at most three characteristic values of modulus at most \(\sqrt d\) contribute. The theorem applies also to \(j=0\). This gives the inner bound \(3\sqrt d\), and the denominator is at least \(d/2\). [Cochrane and Pinner, Theorem 1.1 and equations (1.7), (1.12)](https://www.math.ksu.edu/~cochrane/research/stepmix.pdf)

For any ordinary interval \(I\subseteq[0,n)\) the conditional law \(\mu\) consequently satisfies
\[
              \left|\mu(I)-|I|/n\right|
                    \le \frac{64 C_m^2 (1+L)}{\sqrt n}.                    \tag{2}
\]
To see this, the normalized indicator Fourier coefficient at signed \(k\ne0\) is bounded by \(1/(2|k|)\) by geometric summation. For \(k\) a unit modulo \(n\), CRT and (1) bound the characteristic coefficient by \(36 C_m^2/\sqrt n\). CRT multiplies the two local frequencies by known units once the factors are specified, so divisibility of \(k\) is unchanged. If \(p\mid k\) and \(q\nmid k\), the remaining bound is \(6 C_m/\sqrt q\); however \(|k|=p j\), and summing both signs in this class costs at most \(6 C_m(1+\log n)/(p\sqrt q)\). The multiples of \(q\) cost at most \(6 C_m(1+\log n)/(q\sqrt p)\). Adding the unit frequencies proves (2) by Fourier inversion. The same argument holds for \([aY+b]_n\) when \(a\) is a unit: it replaces \(k\) by \(ak\) in the characteristic coefficient and contributes a phase. The indicator estimate still uses the original signed \(k\).

## Exact inversion on the ambiguous tapes

Represent the bins by their cutpoints \(0\le c_i\le n\), using the distribution functions of the half-open prefixes \([0,c_i)\). Choose one fresh uniform binary real \(U\), independent of the sampled lag and the boundary list, for inverse-CDF sampling. Use the rational margin
\[
       E=\min\left(1,\frac{64(1+\lceil2\sqrt m\rceil)^2(1+L)}
                                 {\lfloor\sqrt n\rfloor}\right).
\]
If \(|U-c_i/n|>E\) at every cut, comparison with \(c_i/n\) gives the correct side of the true conditional CDF at every cut by (2). Return that bin. Otherwise the probability of entering the remaining computation, conditional on the lag and cutpoints, is at most \(\min(1,2BE)\). The gate uses only rational thresholds and lazy comparisons with \(U\).

On entry obtain \(p,q\) by trial division in \(O(\sqrt n\,\operatorname{poly}(L))\) bit operations. A direct \(pq\)-entry conditional table would cost too much here. Instead for each \(d=p,q\) construct a list of \(d-1\) pairs indexed by \(x\in\mathbb F_d^\times\). Each pair has weight \(v_d(x)=f_d(x)/(d-C_m)\). Its integer address in \([0,n)\) is the canonical CRT summand for \(y_d(x)=\delta^2/x^2\bmod d\), namely
\[
                z_d(x)=P\,[P^{-1}y_d(x)]_d,\qquad P=n/d.
\]
For the optional affine bin use \(y_d(x)=a\delta^2/x^2+b\bmod d\). Sort the \(q\)-addresses and take prefix sums of their weights, retaining ties. For each \(p\)-address \(z_p(x)\), the \(q\)-addresses obeying \([z_p(x)+z_q]_n<c_i\) lie in at most two ordinary half-open intervals. Two range sums and multiplication by \(v_p(x)\), followed by summing over \(x\), therefore give the true conditional CDF at \(c_i\). The range endpoints and all sorting keys are integers.

At precision target \(2^{-s}\), compute the individual weights to \(2^{-s-4L-O(1)}\). For example use exact rational binomial coefficients of \(O(m)\) bits and guarded cosine evaluations. The denominators \(d-C_m\ge d/2\) give absolute control. Using fixed-point arithmetic and increasing the absolute guard constant covers summing, subtracting prefix sums, and multiplying the weights: even counting all \(pq\) pairs would accumulate at most \(O(n^2)\) times the individual absolute error. The interval algorithm needs only \(O(B(p+q)\operatorname{poly}(m,L,s,\log(2B)))\) bit operations. Read further bits of the original \(U\) to determine its bin with these certified CDF comparisons.

For completeness, the high-precision work is also paid after the gate. Start at \(s_0=3L+3\lceil\log_2(2B)\rceil+10\) bits. The initial work, including factorization, sorting and the first table evaluation, is at most \(\sqrt n\,\operatorname{poly}_R(B,m,L)\) on entry because \(p+q\le(1+\sqrt R)\sqrt n\). Its entry probability satisfies \(2BE\sqrt n=O(B(m+1)(1+L))\). Thereafter use \(s=s_0+j\) for \(j=1,2,\ldots\) as needed. At the preceding precision, unresolved tapes are contained in the union of \(O(2^{-(s-1)})\)-neighborhoods of the \(B\) **true** CDF cuts. Conditional on the lag and boundaries but before the gate, this has probability \(O(B2^{-s})\). Summing the stage costs against these bounds gives polynomial expected work. The argument retains the same \(U\) throughout and permits duplicate thresholds and zero-mass bins. Thus the bin is sampled from its exact conditional law given the full lag.

The conditional discrepancy calculation and the CRT table implementation were developed in joint discussion.
