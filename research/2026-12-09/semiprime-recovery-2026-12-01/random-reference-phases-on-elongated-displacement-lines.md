# Random reference phases on elongated displacement lines

At a long scale \(H\) and a short scale \(J=N/H\), a uniform reference phase can be evaluated by reporting the integer points in a narrow strip. The strip count gives the expected-work bound (2), whose scale-dependent term is proportional to \(J^2/H\). Each individual evaluation has a deterministic absolute-error guarantee. When the strip is usually empty, a constant factor contribution to the phase average comes from the exceptional phases.

Let \(N\ge3\) be odd. Set \(H_0=\lceil\sqrt N\rceil\) and take \(H=2^iH_0\) on the dyadic ladder through its first value at least \(N\). Thus \(1/2<J=N/H\le\sqrt N\). Let \(k\) be the least power of two at least \(\max(2,J)\), so \(J\le k\le4J\). Fix an integer \(D\ge1\), two rational labels \(z_h,z_j\), and \(b\ge1\). Write \(e(u)=\exp(2\pi i u)\). The reading at reference phase \(\eta\) is
\[
 S(\eta)=\sum_{\substack{h,j\in\mathbb Z\\hj\equiv N\bmod k}}
 e^{-\pi\{((h+t)^2+D^2t^2)/H^2+j^2/J^2\}}\,
 e(hz_h+jz_j+\eta t),\qquad t=(N-hj)/k.
 \tag{1}
\]
The full displaced line and its reference phase at the balanced scale are derived in the earlier notes. [Full line](summing-a-full-line-of-displaced-factor-readings.md) · [Arbitrary reference phase at the balanced scale](arbitrary-reference-phase-for-the-displacement-line.md)

Take \(L=\lceil C\sqrt{b+\lceil\log_2(2ND)\rceil+1}\rceil\) for a sufficiently large absolute integer \(C\), and any \(M=2^m\ge HL\). Draw \(u\) uniformly modulo \(M\), and set \(\eta=u/M\). Define \(B\) as the sum of \(b,m,\lceil\log_2(2ND)\rceil\) and the binary input lengths of both labels. The expected bit work for absolute error \(2^{-b}\) in (1) is
\[
 \operatorname{poly}(B)\left(1+(D+1)L^3 J^2/H+JL/M\right).
 \tag{2}
\]
Taking the least admissible \(M\) requires \(O(\log N+\log L)\) random bits. The mean of the exact grid readings differs from the \(t=0\) coefficient by at most \(2^{-b-2}\).

## Enumerating the contributing modes

Every allowed \(j\) is odd. For fixed odd \(j\) choose \(0\le h_0<k\) with \(h_0j\equiv N\bmod k\), and put \(t_0=(N-h_0j)/k\). Then \(h=h_0+kn,\ t=t_0-jn\) with \(n\in\mathbb Z\). Define
\[
 A_j=(k-j)^2+D^2j^2,\quad \sigma_j=A_j/H^2,\quad
 \mu_j=\frac{D^2jt_0-(k-j)(h_0+t_0)}{A_j},\quad v_j=kz_h-j\eta .
\]
Completing the square gives \(((h+t)^2+D^2t^2)/H^2=\sigma_j(n-\mu_j)^2+D^2N^2/(H^2A_j)\). The determinant in the constant term is \(D(kt_0+jh_0)=DN\). By one-dimensional Gaussian Poisson summation the row is exactly
\[
 e(h_0z_h+jz_j+\eta t_0)\,
 e^{-\pi(j^2/J^2+D^2N^2/(H^2A_j))}\sigma_j^{-1/2}
 \sum_{\nu\in\mathbb Z} e^{-\pi(\nu-v_j)^2/\sigma_j}
                       e\big((v_j-\nu)\mu_j\big).
 \tag{3}
\]
A completed square in \(j\) gives \(A_j\ge k^2D^2/(1+D^2)\ge k^2/2\).

Keep only the pairs
\[
 |j|\le JL,\quad j\ \text{odd},\qquad
 |\nu+j\eta-kz_h|\le\delta,\qquad
 \delta=\frac{L\{k+(D+1)JL\}}{H}.
 \tag{4}
\]
In the original \(n\)-sum a row has mass at most \(C_1(1+H/k)e^{-\pi j^2/J^2}\). This bounds the discarded outer rows by \(C_2(1+J)(1+H/k)e^{-cL^2}\). In the retained \(j\) range, \(\delta\ge L\sqrt{\sigma_j}\). In (3), remove half the Gaussian exponent to bound the mass past this cutoff by \(C_3e^{-cL^2}(1+\sigma_j^{-1/2})e^{-\pi j^2/J^2}\). These bounds follow by comparing a shifted unary Gaussian sum with its maximum plus its integral. Their sum is below \(2^{-b-2}\) for the stated choice of \(C\).

For any subinterval of odd \(j\), the exact number of pairs in (4) is the sum over that interval of
\[
 \lfloor kz_h-j\eta+\delta\rfloor
 +\lfloor -kz_h+j\eta+\delta\rfloor+1.
\]
Substitute \(j=2i+1\). Each affine rational floor sum costs polynomial bit time by the Euclidean algorithm. In detail, for \(\sum_{i=0}^{n-1}\lfloor(ai+d)/q\rfloor\), divide \(a,d\) by the positive \(q\), removing the polynomial quotient sums. With \(0<a<q,\ 0\le d<q\), let \(v=\lfloor(a(n-1)+d)/q\rfloor\). Counting the same points by their positive height gives \(vn-\sum_{y=1}^v\lceil(qy-d)/a\rceil\). The next modulus is \(a\), and its new slope reduces to \(q\bmod a\); a zero slope or an empty range ends the recursion. Bisect the \(j\)-range, visiting the children only of nonempty nodes. At each occupied leaf output the full integer interval of \(\nu\). If \(K\) pairs occur, at most \(O(1+K\log(2+JL))\) counts and \(K\) evaluations of (3)'s summands are needed.

All floor endpoints, centers, squared widths and phase arguments here are rational of polynomial bit length in \(B\). The integer \(L\) can be chosen by an integer square root. The deterministic cap \(K\le(2JL+1)(2\delta+2)\) has logarithm \(O(B)\), and each summand has modulus at most \(\sqrt2 H/k\). Reducing phases modulo one exactly and allowing \(b+O(B)\) bits for the elementary exponentials, square roots and additions gives total numerical error below \(2^{-b-2}\). One may discard a real exponential whose negative exponent already exceeds the guard precision times a suitable absolute constant. This gives the claimed deterministic accuracy even for phases with many hits.

For every odd \(j\), multiplication by \(j\) permutes the residues modulo \(M\). Summing over the translated \(M^{-1}\)-grid, the expected number of integers \(\nu\) in its interval is at most \(2\delta+1/M\), including when \(2\delta>1\). Thus
\[
 \mathbb E K\le (2JL+1)(2\delta+1/M)
      \ll (D+1)L^3J^2/H+JL/M .
 \tag{5}
\]
This proves (2) including the cost of discovering empty strips.

## Averaging and rare phases

Discrete orthogonality keeps precisely \(M\mid t\) in the mean of (1). For any surviving \(t\ne0\), removing half of \(D^2t^2/H^2\) from the exponent pays a factor at most \(\exp[-\pi D^2M^2/(2H^2)]\). The remaining squares satisfy \((h+t)^2+D^2t^2/2\ge h^2/3\). Summing this separable majorant even over all integer \(h,j\) costs at most \(C_4(1+H)(1+J)\le C_5N\). Hence at all labels the alias error is below \(2^{-b-2}\). This estimate concerns the grid mean; (2) prices a draw.

For example, let \(N=pq\) with odd primes \(p<q\). On the first scale \(H\ge q\) one has \(q\le H<2q,\ p/2<J\le p\). At \(z_h=z_j=0\) the two genuine pairs \((q,p),(-q,-p)\) alone give at least \(c_0=2e^{-5\pi}\) to the grid mean. All other terms surviving the grid average are nonnegative. Let \(\mathcal A=\{K>0\}\), of probability \(\pi_*\le\min(1,\mathbb EK)\). Outside \(\mathcal A\) the exact reading has modulus at most \(2^{-b-2}\), by the truncation estimate. For \(2^{-b-2}<c_0/2\), the variance of the real part satisfies
\[
 \operatorname{Var}(\Re S)\ \ge\
 \frac{1-\pi_*}{\pi_*}\big(c_0-2^{-b-2}\big)^2 .
\]
Indeed \(\pi_*>0\) by the positive mean; for \(0<\pi_*<1\) apply the conditional-mean variance bound to the two events, and for \(\pi_*=1\) the assertion is immediate. When \(D\) and \(b\) are fixed and \(p=N^{a+o(1)}\) for \(a<1/3\), the upper bound (5) is \(N^{3a-1+o(1)}\) on this scale. Independent uniform draws need order \(1/\pi_*\) trials for a constant chance to see even one nonempty strip. This trial count concerns independent uniform reference phases.
