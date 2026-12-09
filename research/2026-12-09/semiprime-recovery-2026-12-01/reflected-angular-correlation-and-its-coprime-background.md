# Reflected angular correlation and its coprime background

In the spatial correlation of the primitive angular reading at \(u\) and \(-u\), Haar averaging over \(u\) gives an explicit real coefficient on every spatial frequency. The contributions of rows coprime to \(N\) and of all multiples of \(N\) can each be estimated without factoring \(N\). The remaining frequencies each give a proper divisor by a gcd. Their coefficients need not be small.

## The exact row

Write \(e(x)=\exp(2\pi i x)\), take an integer \(N>1\) and a public rational height \(1\le H\le 2N\), and put
\[
 A(x)=x(x^{-1/2}+x^{1/2})\exp[-\pi(x+1/x)],\qquad A_h=A(h/H).
\]
With \(n=\lfloor hu\rfloor\), the reading \(P(u,z)\) sums \(A_he(hz+nN/h)\mathbf1_{(n,h)=1}\) over \(h\ge1\). Define
\[
 S(u,w)=\int_0^1 P(u,z+w)\overline{P(-u,z)}\,dz,\qquad
 F(w)=\int_0^1 S(u,w)\,du .
\]
The sums converge absolutely. Spatial integration pairs identical \(h\). At almost every \(u\) the reflected index is \(-n-1\), and for uniform \(u\) the numerator \(n\) is uniform modulo \(h\). Thus \(F(w)=\sum_{h\ge1}A_h^2 B_h(N)e(hw)\), where
\[
 B_h(N)=\frac1h\sum_{\substack{n\bmod h\\(n(n+1),h)=1}}
                  e\big(N(2n+1)/h\big).
\]
Even \(h\) give zero since \(n(n+1)\) is even. For odd \(h\), \(t=2n+1\bmod h\) runs bijectively through the residues, and the condition becomes \((t^2-1,h)=1\). The involution \(t\mapsto-t\) makes the sum real. [The primitive angular reading](primitive-angular-readings-and-the-factor-coefficient.md)

For odd \(h\) and \(\ell^a\Vert h\), put \(T_\ell=N(h/\ell^a)^{-1}\bmod \ell^a\), with the inverse taken modulo \(\ell^a\). The Chinese remainder theorem factors \(B_h(N)\) into normalized local sums of the form below. The empty product at \(h=1\) equals one.
\[
  \mathbf1_{\ell^a\mid N}-
  \frac{2}{\ell}\,\mathbf1_{\ell^{a-1}\mid N}
           \cos(2\pi T_\ell/\ell^a).                                      \tag{1}
\]
Indeed the full local additive character has mean \(\mathbf1_{\ell^a\mid N}\). The two forbidden classes \(t=\pm1\bmod\ell\) are distinct. The sum over either class vanishes unless \(\ell^{a-1}\mid T_\ell\), in which case its normalized contribution is \(e(\pm T_\ell/\ell^a)/\ell\). This accounts for both phases, including the CRT inverse.

## Computing the coprime rows and the multiples of \(N\)

Let \(F_{\rm cop}\) denote exactly the part of \(F\) indexed by \((h,N)=1\). For those \(h\), only odd squarefree rows survive, and (1) gives \(|B_h(N)|\le 2^{\omega(h)}/h\). Given the factorization of \(h\), the signed coefficient follows by multiplication of the local cosines. In particular
\[
 \int_0^1 |F_{\rm cop}(w)|^2\,dw\ll \frac{(1+\log(2H))^3}{H}.              \tag{2}
\]
To see this, \(A(x)^4/x^2\ll e^{-cx}\) for an absolute \(c>0\), so Parseval bounds (2) by \(O(H^{-2}\sum_h4^{\omega(h)}e^{-ch/H})\). The elementary inequality \(4^{\omega(h)}\le\tau_4(h)\), where \(\tau_4\) counts ordered factorizations into four positive integers, gives \(\sum_{h\le X}4^{\omega(h)}\le X(1+\log X)^3\). Summing on intervals of length \(H\) yields (2).

For a requested rational \(w\), additive error \(0<\epsilon<1\), and failure probability \(\delta\), the complete value \(F_{\rm cop}(w)\) is estimable in expected work polynomial in \(\log(2N),\epsilon^{-1},\log(2/\delta)\) and the input bit lengths. Truncate at \(K=\lceil C H\log(2N/\epsilon)\rceil\). Since \(A(x)^2\ll e^{-cx}\) and \(|B_h|\le1\), the absolute tail is \(O(H e^{-cK/H})\). Take \(C\) sufficiently large. Sample \(h\) uniformly from \(1,\ldots,K\) with its factorization. Return zero unless \((h,N)=1\) and \(h\) is odd and squarefree. Otherwise return
\[
     K A_h^2 B_h(N)e(hw).
\]
Its expectation gives the truncated background and its magnitude is \(O((K/H)2^{\omega(h)})\) because \(A(x)^2/x\) is bounded. The preceding \(\tau_4\) bound therefore gives second moment \(O((K/H)^2(1+\log K)^3)\). Block averaging and coordinatewise medians yield the stated work and failure probability. All phases have rational arguments modulo one. For (1) each local factor has magnitude at most one, so \(O(\log(K/\epsilon)+\log(2+\omega(h)))\) fractional precision bits, with an absolute constant factor, suffice to bound the numerical error of the scaled sample by \(O(\epsilon)\). This background is defined by the actual gcd condition on \(h\). [Kalai's uniform factored integer algorithm](https://mit6875.github.io/FA23HANDOUTS/adam-kalai-generating-factored-numbers.pdf)

The other removable part is \(F_{\rm mult}\), indexed by \(h=mN\). Because \(N/H\ge1/2\), the weights \(A_{mN}^2\ll e^{-c'm}\) have uniformly summable tails. Keep \(m\le C'\log(2/\epsilon)\). For each odd \(mN\) in this range, \(B_{mN}(N)\) is the mean of the bounded variable
\[
      \mathbf1_{(t^2-1,mN)=1}e(t/m),\qquad t\text{ uniform modulo }mN .
\]
This expression uses an ordinary gcd even when the factorization of \(N\) is unknown. Even rows vanish. For one draw of each required \(t\), sum the retained samples with their weights \(A_{mN}^2 e(mNw)\). This single estimate has absolute value bounded by a constant. Repetition gives the same polynomial work bound as for \(F_{\rm cop}\), at every requested \(w\).

## Proper-divisor frequencies

The continuous Fourier series of \(F-F_{\rm cop}-F_{\rm mult}\) is supported on \(h\) with \(1<(h,N)<N\). For an arbitrary unsplit composite, first test for prime divisors through \(2n_0\), where \(n_0=\lceil\log_2N\rceil\). If the least prime \(p>2n_0\), take \(D=N/p\), the largest proper divisor. There is a public dyadic height \(D\le H<2D\) among those between \(\sqrt N\) and \(2N\). On this scale (1) gives
\[
   A_D^2B_D(N)= A(D/H)^2\prod_{\ell\mid D,\ \ell\ \mathrm{prime}}(1-2/\ell)
       \ \ge\ \tfrac12 e^{-5\pi}.
\]
Indeed \(D/H\in[1/2,1]\) gives \(A(D/H)^2\ge e^{-5\pi}\). Since \(p\ge5\), \(\omega(N)\le n_0/2\), and the product is at least \(1-2\omega(N)/p\ge1/2\). The argument includes prime powers. Restriction to a frequency grid can alias higher indices. For the least power of two \(M>16N^2\), the total absolute tail from \(h\ge M\) is \(O(H e^{-cM/H})\), uniformly over these heights. Thus the coefficient at \(D\) incurs exponentially small aliasing. Computing the two backgrounds supplies only their contributions to the residual subtraction. Obtaining the full reflected mean \(F\) at this height in classical \(L_N[1/4,O(1)]\) time remains open.

## Variance after the spatial integral

Take distinct primes \(p<q<2p\), \(N=pq\), and \(H=\lceil\sqrt N\rceil\). Even with the spatial integral \(S(u,w)\) evaluated exactly, sampling one uniform \(u\) gives label-integrated variance
\[
 \int_0^1\mathbb E_u|S(u,w)-F(w)|^2\,dw
   =\sum_{h\ge1} A_h^4\left(\rho(h)-|B_h(N)|^2\right)
   =\Theta(H),\qquad
 \rho(h)=\prod_{\ell\mid h,\ \ell\ \mathrm{prime}}(1-2/\ell).              \tag{3}
\]
Parseval in \(w\) gives the identity row by row. The fraction of \(n\bmod h\) for which \(n\) and \(n+1\) are both units is \(\rho(h)\), including \(\rho(h)=0\) for even \(h\). The upper bound follows by summing \(A_h^4\). For the lower bound restrict to \(H\le h\le2H\), where \(A_h^4\) is bounded below. Only \(O(1)\) rows there meet \(p\) or \(q\). On the coprime rows the entire squared-mean contribution is bounded by (2). The mean of \(\rho(h)\) in this interval tends to \(\prod_\ell(1-2/\ell^2)>0\). Indeed \(\rho(h)=\sum_{d\mid h}\mu(d)2^{\omega(d)}/d\), and \(\sum_d2^{\omega(d)}/d^2<\infty\) allows dominated summation of the divisibility densities (or subtraction of prefix means). This proves (3). For \(m\) independent uniform angles the integrated variance is divided by \(m\). The estimate concerns this particular averaging procedure.
