# One dyadic residue of a broad divisor resolvent

Let \(q=2^e\), \(0\le r<q\), \(N\ge2\), \(1\le h\le N\) rational, \(b\ge1\), and \(\kappa_h(t)=h/(t^2+h^2)\). The positive infinite sum
\[
 J_{q,r}(N,h)=\sum_{\substack{n\ge1\\ n\equiv r\ (q)}}
 \frac{6h^3\sigma_1(n)}
 {((n-N)^2+h^2)((n-N)^2+4h^2)}
\]
can be computed to absolute error \(2^{-b}\) in
\[
 (1+q^2N/h^2)\operatorname{poly}(b,\log(2N),\log(2q),\operatorname{bits}(h))
\]
deterministic bit operations. This permits a single specified residue even when writing the full \(q\)-entry Fourier table would exceed the budget. In units of the residue spacing, the width is \(h/q\), and the dual length still contains \(N/(h/q)^2\).

The first-order regularized trace behaves differently. For an odd input \(r\ge3\) we give explicit \(q,N,h\), of bit lengths \(O(\log r)\) and with \(h=N\), at which a single absolute-error \(1/4\) reading of that trace suffices to compute \(\sigma_1(r)\) in polynomial additional bit work. The affine calibration carries the divisor sum. Both results concern sums over all positive product integers. The bounded physical square has a separate exterior correction. [All-frequency transform and finite-square correction](simultaneous-additive-twists-of-broad-product-resolvents.md)

## Projecting before the Bessel sum

Write \(e_d(s)=\exp(2\pi i s/d)\), and use the regularized primitive
\[
 \Phi_r(w)=\sum_{n\equiv r(q),\ n\ge1}\sigma_1(n)
       [(n+w)^{-1}-n^{-1}+w n^{-2}].
\]
Project the additive-frequency primitives with weights \(q^{-1}e_q(-ar)\), grouping frequencies by exact denominator \(d\mid q\). In the principal slit plane the result is
\[
 \Phi_r(w)=A_r+B_rw+E_r(w)+D_r(w),
\]
where \(A_r,B_r\) are real, and
\[
\begin{split}
 E_r(w)&=q^{-1}\sum_{d\mid q} c_d(r)
  [\zeta(2)d^{-2}(w\log w-w)+\tfrac12\log w+1/(24w)],\\
 D_r(w)&=-\frac{4\pi\sqrt w}{q}\sum_{d\mid q}\frac1d
 \sum_{n\ge1}\frac{\sigma_1(n)}{\sqrt n} S_d(-r,-n)K_1(4\pi\sqrt{nw}/d),\\
 S_d(u,v)&=\sum_{a\bmod d}^{*} e_d(ua+v\bar a).
\end{split}
\]
Here \(S_1=c_1=1\). For \(d>1\), \(c_d(r)=d\,{\bf1}_{d\mid r}-(d/2){\bf1}_{d/2\mid r}\). Reality of the two constants follows on the positive real axis by pairing each unit with its negative. With \(w_t=-N+it\),
\[
 S_{q,r}(N,t)=-\Im\Phi_r(w_t)
 =\sum_{n\equiv r(q),\ n\ge1}\sigma_1(n)[\kappa_t(n-N)-t/n^2].
\]
The combination \(2S_{q,r}(N,h)-S_{q,r}(N,2h)\) equals \(J_{q,r}\) term by term. In this combination \(B_r\) cancels exactly, so only \(E_r,D_r\) must be evaluated.

Each specified \(S_d(u,v)\) takes polynomial bit work in the requested absolute precision and \(\log(2q)\). First divide out \(\gcd(u,v,d)\). When the reduced modulus exceeds one, the unit lifts multiply the answer by that gcd. If the reduced modulus is one the original sum is \(\varphi(d)\). Evaluate modulus two directly. At reduced modulus \(2^j,\ j\ge2\), put \(k=\lceil j/2\rceil\), write \(a=w+2^k l\), and expand the inverse to first order modulo \(2^j\). Summing \(l\) leaves \(2^{j-k}e_{2^j}(uw+v\bar w)\) at each odd \(w\bmod 2^k\) satisfying \(uw^2=v\bmod 2^{j-k}\). Mixed parity gives no solutions. If both coefficients are odd, lifting unit square roots one bit at a time retains at most four roots at each precision, with at most two final lifts per root. The output is a sum of at most eight explicit phases with binary integer multiplicities. This includes \(r=0\) and nonunit residues. [Complete dyadic stationary-phase calculation](semiprime-recovery-2026-12-01/matching-two-computable-modular-hyperbola-readings.md)

For \(t=h,2h\), the identity \(\Re\sqrt{-N+it}=t/\sqrt{2(\sqrt{N^2+t^2}+N)}\) gives a lower bound \(t/(3\sqrt N)\). Set \(p=b+C\log(2Nq(b+2))\). The Bessel truncation, scaled evaluation and small-argument series in the all-frequency proof apply with cutoff \(M_d=\lceil C'(1+d^2N/h^2)p^2\rceil\). The elementary bound \(|S_d|\le d\) suffices for the tail. Sieve divisor sums through \(M_q\) once and loop through the \(M_d\) retained terms at each of the \(1+\log_2 q\) conductors. Since \(\sum_{d\mid q}d^2\le4q^2/3\), these loops have the stated total cost. Accumulation and phase evaluations need \(O(\log(2qNM_q)+\log(b+2))\) guard bits beyond the requested precision, with a sufficiently large absolute constant. [Truncation and elementary evaluations](simultaneous-additive-twists-of-broad-product-resolvents.md#one-dual-sieve-and-the-cost-of-the-constants)

## Arithmetic in the affine coefficient

Take \(q>r\ge3\) with \(r\) odd. The coefficient of \(w\log w-w\) in \(E_r\) is
\[
 R=\zeta(2)(1-2^{-2})/q=q^{-1}\sum_{y\ {\rm odd}} y^{-2},
\]
because only \(c_1=1\) and \(c_2(r)=-1\) contribute. Along positive \(v\to\infty\) the projected Bessel part decays for fixed \(q\). Thus
\[
 B_r=R+\lim_{v\to\infty}[\Phi_r(v)/v-R\log v].
\]
For each odd \(y\) let \(u_y\in[1,q]\) be the unique unit representative with \(u_y y\equiv r\bmod q\). Expanding \(\sigma_1(n)=\sum_{xy=n}x\) before taking the limit gives
\[
 \Phi_r(v)/v=\sum_{y\ {\rm odd}}y^{-2} H_{u_y}(v/y),\qquad
 H_u(t)=\sum_{\ell\ge0}\left[\frac1{u+q\ell}-\frac1{u+q\ell+t}\right].
\]
The summands are nonnegative for \(v>0\). Separate \(\ell=0\) and compare the remaining decreasing series with its integral from \(1\) to infinity. This gives
\[
 H_u(t)=\frac{t}{u(u+t)}+\frac1q\log(1+t/(u+q))+\epsilon,\qquad
 0\le\epsilon\le1/q .
\]
The first term tends to \(1/u\) and is at most one. After subtracting \(\log v\), the logarithm at \(t=v/y\) tends to \(-\log(y(u_y+q))\). For \(v\ge1\) its modulus is bounded by \(1+\log(2qy)\), which is summable with weight \(y^{-2}\). The sum of errors in the integral comparison is bounded uniformly by \(2/q\). Therefore \(B_r=\sum_{y\ {\rm odd}}1/(u_y y^2)+O((1+\log(2q))/q)\).

The terms with \(y>q\) total at most \(1/q\). Among \(y\le q\), those with \(u_y y=r\) sum to \(\sum_{y\mid r}1/(ry)=\sigma_1(r)/r^2\). All other products are at least \(q+r\), so their total is at most \(\sum_{y\le q}1/(qy)\). The preceding estimates give, for example,
\[
 \left|B_r-\frac{\sigma_1(r)}{r^2}\right|\le\frac{20(1+\log(2q))}{q}.
\]
The constant uses \(\sum y^{-2}<2\) and \(\sum_{y\ge1}(\log y)/y^2<4\). The same physical inverse-graph moment appears with a higher denominator power in the [canonical reciprocal sum](semiprime-recovery-2026-12-01/rational-product-weights-and-exact-source-height.md).

Finally set \(q=2^{4\operatorname{bitlen}(r)+16}\), \(N'=q^2+r\), \(h=N'\). The explicit error above times \(r^2\) is below \(1/16\). At \(w=-N'+ih\), the cutoffs for the known \(E_r(w)+D_r(w)\) now cost polynomial bit work in \(\log r\), since \(q^2 N'/h^2<1\). A reading of \(S_{q,r}(N',h)\) to absolute error \(1/4\), together with evaluation of the known remainder to the same accuracy, determines
\[
 B_r=\frac{-S_{q,r}(N',h)-\Im(E_r(w)+D_r(w))}{h}
\]
to error at most \(1/(2h)\). Rounding \(r^2B_r\) returns the exact divisor sum. Powers of two can be stripped from an arbitrary input and their divisor sum supplied explicitly by multiplicativity. This reduction specifies the work that restoring the first-order calibration would perform even at a width for which the positive two-height reading is already inexpensive.
