# Factoring from one interval bit of a hidden elliptic root

A fixed elliptic seed and one interval suffice for an all-input factoring reduction. A call supplies a multiplier \(k\bmod n\) and receives one bit. Its law internally chooses a dyadic population size and a root \(S^2=1\bmod n\). Polynomially many calls suffice even with inverse-polynomial average error in the bit probabilities at uniform multipliers. A second version receives a coincidence bit from two hidden points at a written lag.

## A fixed seed and the two laws

Put \(L=\lceil\log_2(2n)\rceil\). Strip primes through \(4096L\), test primality and take exact roots of perfect powers, repeating this preprocessing on residuals. If \(\sqrt n\le 2^{20}L^2\), complete trial division costs polynomial work. In the rest \(n\) is odd and has at least two prime bases. Set
\[
 t=25/24,\qquad(t-1,t,t+1)=(1,25,49)/24,\qquad d=t^3-t=35^2/24^3.
\]
The seed address is \(x_0=t-1\). On \(E_d:y^2=x^3-d^2x\) the point \(P=(dt,d^2)\) is a double at every remaining prime. Indeed \(d=6(35/288)^2\); on the isomorphic curve \(y^2=x^3-36x\) the seed becomes \((25/4,35/8)=2(12,-36)\). The denominators and scale are units.

At a base \(v\) let \(g_v=\#E_d(\mathbb F_v)\), \(c_v=|(P+2E_d(\mathbb F_v))\cap E_d[2]|\), \(D_v=(g_v/4-c_v)/2\). We have \(1\le c_v\le4\) since the local coset of doubles contains the identity, and \(v/16\le D_v\le v\) by the address count. For population size \(J\) use the full-product disjunction law with one baseline root. At \(v^a\parallel n\) its idempotent \(E\) is 1 with probability
\[
 \lambda_v(J)=\frac{4c_v[1-(1-1/D_v)^J]}{1+4c_v[1-(1-1/D_v)^J]},
\]
and 0 otherwise, independently across bases at fixed \(J\). This marginal at any eligible seed needs no full-address sampler. Its elementary expected bit work is \(O((1+\min(\sqrt J,n^{1/4}))\,\mathrm{poly}(L,\log(J+1)))\). [Shared-root disjunction and binary population](shared-polynomial-root-tests-on-several-elliptic-addresses.md#a-binary-number-of-draws-and-the-disjunction)

At \(J=\lceil\sqrt n\rceil\) the full idempotent gives a proper gcd with constant probability. A smallest prime \(p\le\sqrt n\) has \(J\ge D_p\), so \(1-(1-1/D_p)^J>1/2\) and \(\lambda_p\ge2/3\). Any different base remains ordinary with probability at least \(1/17\). Independence gives a verified split with probability at least \(2/51\).

For the bit experiment choose \(J\) uniformly from the powers of two between 1 and \(\lfloor\sqrt n\rfloor\) inclusive. Draw \(E\) for that size and put \(S=2E-1\bmod n\). Each size uses its normalized law before the menu choices are averaged. Write \(\|u\|_n\) for the least absolute residue magnitude. At a multiplier \(k\) return
\[
                \mathbf1_{\{\|kS\|_n\le\lfloor n/4\rfloor\}}.           \tag{1}
\]
Alternatively take \(I=\{0,\ldots,H-1\}, H=(n-1)/2\). Draw independent uniform \(A\bmod n\) and return
\[
                 \mathbf1_{\{AS\in I,\ (A+k)S\in I\}}.                 \tag{2}
\]
The endpoints of (2) share one sign and the address \(A\) stays hidden. All randomness is refreshed between calls.

## A heavy nontrivial sign

There is a dyadic \(J_*\) in \([p/(2048L),p/(1024L)]\) in the menu. Each \(\lambda_v(J_*)\le16J_*/D_v\le256J_*/v\), so their sum is at most \(1/4\). Also
\[
  1-(1-1/D_p)^{J_*}\ge J_*/(D_p+J_*),\qquad
  \lambda_p(J_*)\ge(4/5)J_*/(D_p+J_*)\ge1/(5120L).
\]
Selecting \(p\) alone has probability at least \(3/(20480L)>2^{-13}/L\) at that size by independence and a union bound. The menu has at most \(L\) entries. Across the experiment a fixed root \(s_*\) occurs with probability at least \(w=2^{-13}/L^2\). It is \(+1\) modulo the whole power at \(p\) and \(-1\) modulo all other prime powers. Its gcds with \(n\) after adding and subtracting one are proper. The receiver is given neither the prime nor the favorable size.

## Finding the frequency from bit scores

Write \(\widehat a(h)=n^{-1}\sum_k a(k)\exp(-2\pi i hk/n)\). Let \(V\) indicate the centered interval in (1). Its exact mean \(f(k)=\mathbb EV(kS)\) satisfies \(\widehat f(h)=\mathbb E\widehat V(hS)\), since \(S^{-1}=S\). Geometric summation for the interval of length \(2\lfloor n/4\rfloor+1\) gives \(\widehat V(\pm1)\ge1/4\) and \(|\widehat V(a)|\le1/(2\|a\|_n)\) for \(a\ne0\). If \(r^2=1\bmod n\) and \(r\ne\pm1\bmod n\), its least absolute representative satisfies \(\|r\|_n^2\ge n+1\): its square minus one is a positive multiple of \(n\). At \(h=s_*\) the contributions other than \(S=\pm s_*\) therefore have total absolute size at most \(1/(2\sqrt n)\). Hence \(\widehat f(s_*)\ge w/4-1/(2\sqrt n)\).

In (2) the hidden \(AS\) is uniform at each \(S\). The mean conditional on \(S\) is \(|I\cap(I-kS)|/n=(H-\|kS\|_n)/n\). The overlap function has Fourier coefficients \(|\widehat{\mathbf1_I}(h)|^2\), all nonnegative. The unconditional coefficient at \(s_*\) is therefore at least \(w|\widehat{\mathbf1_I}(1)|^2\ge w/16\). This uses only a specified lag and a bit for two simultaneous memberships.

Let the supplier's actual mean \(g(k)\) satisfy \(n^{-1}\sum_k|g(k)-f(k)|\le2^{-21}/L^2\) for the exact mean of either experiment, with independent calls. This changes every coefficient by at most the same amount. With the preprocessing above \(|\widehat g(s_*)|\ge2^{-19}/L^2\) in both cases. Estimate \(\sum_{h\in J'}|\widehat g(h)|^2\) for frequency intervals \(J'\) by the Dirichlet-kernel importance sampler, using independent calls at \(B,B+T\) with \(B\) uniform for each chosen offset \(T\). Each addressed input is uniform even conditional on the interval and offset. The geometric-series kernel has a dyadic envelope of normalized mass \(O(L)\). Bounded scores, repeated estimates and Parseval permit binary subdivision with polynomially many retained intervals and probability at least \(9/10\) to list every frequency above the stated threshold. [Energy identity, precision and search bounds](mixed-fourier-frequencies-from-uniform-address-scores.md#an-interval-estimate-with-two-uniform-queries)

Test the candidates by squaring and by gcd with \(n\) after adding or subtracting one. Restart on failure. Recursion with verification has polynomial overhead for complete factorization, given the same accuracy and fresh-call guarantee on each residual. A time bound averaged over uniform multipliers suffices. In particular an \(L_n[1/4,O(1)]\) mean-cost supplier for either bit would give that factoring scale. The current elementary sampler costs up to numerical \(n^{1/4}\) times polynomial factors. Conversely, given the factors of the input, the local steps of the disjunction sampler produce the bits exactly in polynomial expected work, including the computation of \(D_v,c_v\) and the binary power. No factorization of auxiliary elliptic orders is needed.

## An approximation at large populations

There is a regime where (1) at a **single** size \(J\) already has a cheap approximation in the same uniform-multiplier error metric. Let \(t_J\) be the number of bases \(v\le J\). At each such site \(2/3\le\lambda_v\le16/17\). Thus the largest atom of the sign distribution at this size is at most \((16/17)^{t_J}\).

Put \(M=\lfloor\min(p,\sqrt n/2)\rfloor\), where \(p\) is the smallest prime base. For a mixed root \(r^2=1\bmod n,\ r\ne\pm1\), no nonzero \(a\) can have both \(\|a\|_n<M\) and \(\|ra\|_n<M\). Otherwise the squares of their integer representatives would coincide modulo \(n\) and differ by less than \(n\), so the representatives agree up to sign. Then \(n/\gcd(n,r\mp1)>1\) divides \(a\), impossible for its nonzero magnitude below \(p\).

For uniform \(K\bmod n\), the covariance of \(V(K)\) and \(V(rK)\) is bounded in absolute value by \(O(\log(2M)/M)\). Its Fourier expansion is a sum over \(a\ne0\) of products at \(a\) and \(ra\). When one magnitude is below \(M\) the other is at least \(M\), and summing the low coefficient's harmonic bound costs \(O(\log(2M)/M)\). When both are at least \(M\), Cauchy–Schwarz and \(\sum_{\|a\|_n\ge M}|\widehat V(a)|^2=O(1/M)\) give the bound. For equal or opposite signs use the variance bound \(1/4\). Two independent draws of the sign at this size agree up to sign with probability at most twice its largest atom. It follows that
\[
  \mathbb E_K\big|\Pr(V(KS)=1\mid K,J)-|V|/n\big|
  \ \le\ \left[\tfrac12(16/17)^{t_J}+O\big(\log(2M)/M\big)\right]^{1/2},
\]
where \(|V|\) denotes the number of residues in the interval. Therefore a public coin of mean \(|V|/n\) gives an inverse-polynomial approximation on sufficiently rough inputs with many saturated sites. For instance \(p\ge L^8\) and \(t_J\ge200\log L\) give error \(o(L^{-2})\), with natural logarithm. At \(J=\lceil\sqrt n\rceil\) at most one prime exceeds \(J\). This approximation explains the use of several sizes: the heavy root used by the reduction is guaranteed at a size with few expected extra sites, where the high-population estimate need not apply.
