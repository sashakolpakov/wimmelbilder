# Sampling the globally tilted common low at binary power

Let \(n>1\) be odd and \(m\ge1\) a binary integer. Write \(L=\lceil\log_2(2n)\rceil\) and \(e_b(t)=\exp(2\pi i t/b)\). Put \(F_n(v)=\sum_{\sigma^2=1\bmod n^2}e_{n^2}(\sigma v)\). Give \(u,J_1,J_2\bmod n\) the joint weight
\[
                  |F_n(u+nJ_1)F_n(u+nJ_2)|^{2m},
\]
using the canonical representative of \(u\). Normalize once over all triples with \(u\) in the chosen domain, either all residues or the units.

**Theorem.** In either domain there is an exact sampler returning the full canonical low \(u\), with expected bit work
\[
 (1+\min(m^{1/4},n^{1/4}))\,\operatorname{poly}(L,\log(2m)).
\]
It also returns the common square low \([u^2]_n\) by squaring this draw. In the all-residue case the square is the push-forward of the specified root-low experiment. The input supplies the domain and the exponent. The output is a marginal draw, with no prescribed low or replica digits as input.

An earlier sampler returns the exact unit low together with approximate polynomial-test answers at cost polynomial in numerical \(m\). The sharper work here uses the near-constant row sum from the binary-power sampler of a physical lag. We detail the two choices of domain and the correction in the original low coordinate. [Revealed unit low](laurent-tests-of-common-low-replicas-with-the-low-revealed.md) · [Physical-lag sampler and its row estimates](warm-sampling-of-physical-lags-at-a-common-square-low.md#controlling-overlaps-at-an-arbitrary-prime-base)

## The local row law

For \(D=p^e\parallel n\) let \(P=n/D\). Write \(r=[2P^{-2}u]_D^{\rm signed}\), and \(r+Dx_j=2P^{-2}(u+nJ_j)\bmod D^2\). Under CRT these triples range independently over all allowed local rows \(r\) and both complete digit grids. Up to a constant, their local weight is \(w_r(x_1)w_r(x_2)\), where
\[
 w_r(x)=\cos^{2m}\!\left(\frac{\pi(r+Dx)}{D^2}\right),\qquad B_D(r)=\sum_{x\bmod D}w_r(x).
\]
Indeed the local roots of unity in the defining sum for \(F_n\) are the two roots of one, giving a cosine, and the unit affine maps of both digit grids are bijections at every low. If \(E_D\) denotes averaging uniformly over the allowed local rows, the required density relative to that uniform law is \(B_D(r)^2/E_DB_D^2\). The densities multiply across whole prime powers. [Unit and unrestricted CRT coordinates](all-low-replicas-and-their-folded-binomial-characteristics.md#exact-aliases-and-the-unit-subtraction)

Set \(T=\lceil 16\sqrt{mL}\rceil\). Find all prime bases through \(\min(T,\lfloor\sqrt n\rfloor)\) and remove their whole powers. The factorial-block search at bound \(Y\) takes \(O((1+\sqrt Y)\operatorname{poly}(L))\) bit work, including restarts after removing factors. If the square-root limit is reached, the remaining cofactor is prime or one, and the whole factorization is available. This gives the theorem's search bound. [Complete small-prime search](sampling-product-congruences-by-prime-size.md#revealing-prime-divisors-only-on-selected-ranges)

On each known power draw a triple by the supplied-component routine and retain \(u_D=[2^{-1}P^2 r]_D\). To recall the uniform acceptance bound, the preliminary row has weights \(w_r(0)^2\). For units take reference \(r=1\), and for all residues take \(r=0\). The latter relative weights are bounded by \(\exp(-2\pi^2m r^2/D^4)\) by integrating \(\tan z\ge z\). The truncated dyadic envelope of width \(\max(1,\lceil D^2/\sqrt m\rceil)\) has mass within a constant of the actual relative mass, using the central site and the sites \(|r|\le D^2/(16\sqrt m)\) inside the grid. Having proposed a row, propose both digits with the same row-independent envelope for \(w_r(x)/w_r(0)\). Its total mass and each relative row sum are both comparable to \(\max(1,D/\sqrt m)\). Keep the row only if both digit rejections accept in that attempt, restarting with a fresh row otherwise. This gives exactly the squared-row-sum tilt. Log-ratio evaluation before exponentiation and lazy comparisons cost polynomial expected work in \(L,\log(2m)\), including when the reference value is tiny. The unit-row envelope and the digit bounds are proved in the [supplied-component construction](warm-sampling-of-physical-lags-at-a-common-square-low.md#exact-draws-at-supplied-components).

## Correcting a uniform low on the remaining cofactor

Let \(N\) be the remaining cofactor of unnamed powers. If \(N=1\), the known draws suffice. Otherwise every \(D\parallel n\) in \(N\) satisfies \(D>T\). With \(h_a=\binom{2m}{m+a}/\binom{2m}{m}\) on \(|a|\le m\) and zero elsewhere, finite Fourier expansion gives
\[
 H_D(r)=\frac{B_D(r)}{D\,4^{-m}\binom{2m}{m}}
       =1+2\sum_{j\ge1}h_{jD}\cos(2\pi jr/D).
\]
The product of the consecutive binomial ratios gives \(h_a\le\exp(-a^2/(2m))\). Since \(D^2/(2m)>128L\), uniformly in \(r\),
\[
 |H_D(r)-1|\le 2\sum_{j\ge1}e^{-128Lj^2}\le 4e^{-128L}=:\epsilon .
\]
Squaring and dividing by the mean over either allowed domain bounds the absolute logarithm of the normalized local density by \(2\log((1+\epsilon)/(1-\epsilon))\le 8\epsilon\). There are at most \(L\) components. Thus the true density \(f\) of \(u_N\bmod N\) relative to the uniform law \(\nu\) on the chosen domain satisfies
\[
                     |f(u_N)-1|\le e^{8L\epsilon}-1<n^{-5}=:\delta .
\]
Multiplication by \(2P^{-2}\) permutes the allowed rows. The proposal \(\nu\) can therefore be drawn in the \(u_N\) coordinate without knowing any \(P\). Uniform unit rejection takes at most \(L+1\) attempts in expectation, by \(N/\varphi(N)=\prod_{p\mid N}p/(p-1)\le1+\omega(N)\).

With probability \(1-\delta\) return a \(\nu\)-draw for this component. On the branch of probability \(\delta\), factor \(N\) by trial division. Draw \(u_N\sim\nu\) repeatedly with fresh coins, accepting with probability
\[
                       \frac{1+(f(u_N)-1)/\delta}{2}.
\]
This lies in \([0,1]\) and has mean \(1/2\). The accepted law has density \(1+(f-1)/\delta\), so the branch mixture has density exactly \(f\). On this branch every \(r\) uses the cofactor \(P=n/D\) of the original input. Combine \(u_N\) and the independent known residues by CRT.

The comparison evaluates \(B_D(r)^2/E_DB_D^2\) from the finite native row sums, using at most \(O(D^2)\) cosine powers per component. On these powers \(w_r(0)\ge 1/2\) for every row, since \(|\pi r/D^2|\le\pi/(2D)\), \(-\log\cos z\le z^2\) there, and \(m/D^2<1/(256L)\). Thus \(E_DB_D^2\ge1/4\), while \(B_D\le D\). Each power to a required absolute error can be evaluated by binary powering with \(O(\log(2m))\) extra guard bits, using certified cosine enclosures clipped to \([-1,1]\). Finite summation, squaring and division lose \(O(L)\) bits locally. Each exact local density is at most two, so the product over at most \(L\) components and division by \(\delta\) cost another \(O(L)\) guard bits. Consequently a comparison to \(b\) bits costs \(O(L n^2\operatorname{poly}(L,\log(2m),b))\) on this branch. A fresh uniform tape for each comparison gives a geometric precision tail, uniformly in the proposed low. The constant mean number of proposals and the opening probability \(n^{-5}\) pay for this enumeration and the rare factorization. No binomial array through \(m\) is constructed.

The marginal construction and its binary-power bound were obtained in the root discussion.
