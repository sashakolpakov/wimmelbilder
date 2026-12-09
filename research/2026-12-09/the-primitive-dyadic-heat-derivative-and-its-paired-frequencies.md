# One primitive dyadic heat derivative and its paired frequencies

Let \(N\ge5\) be odd, \(L=\operatorname{bitlen}N\), and \(4\le q=2^m\le N\). Write \(\sigma(n)=\sum_{x\mid n}x\), \(g(v)=v-1-\log v\). For an integer \(K\ge1\) put \(t=K/N,\ u=4\pi^2/(q^2t),\ C_K=e^K K!/K^K,\ W_K(z)=e^{-z}L_K^{(1)}(z)\). With \(e_d(a)=\exp(2\pi i a/d)\), let
\[
 S_d(r,n)=\sum_{v\bmod d}^* e_d(rv+n\bar v),\qquad
 c_d(j)=\sum_{v\bmod d}^*e_d(vj).
\]
The single normalized primitive-conductor reading is
\[
 D=-\frac{4\pi^2 C_K}{q^3t^2}
       \sum_{n\ge1}\sigma(n)S_q(N,n)W_K(un).
 \tag{1}
\]
At \(K=\lceil C(N/q)^2(b+L+1)\rceil\), \(2D\) determines \(\sigma(N)\) to additive error \(2^{-b-3}\), with an absolute effective \(C\). The sum over smaller conductors disappears from this receiver. For fixed \(b\), any literal prefix of (1) within \(N/4\) of \(D\) must extend to index
\[
 M\ \ge\ c\max\{N^{3/5}L^{2/5},\,q^{3/4}L^{1/4}\}.
 \tag{2}
\]
An angular algorithm combines coefficients and evaluates (1) at the isolation order in \(\sqrt N\,\operatorname{poly}(b,L)\) bit work. We give its occupancy count and an exact calculation of what remains after combining all stationary labels at one pair of Fourier frequencies.

## The exact conductor

Set \(P_a=\sum_{n\equiv a\pmod q}\sigma(n)e^{-Kg(n/N)}\). The elementary identity \(c_q(j)=q\,{\bf1}_{q\mid j}-(q/2){\bf1}_{q/2\mid j}\) gives
\[
 D=\frac{1}{q}\sum_{n\ge1}c_q(n-N)\sigma(n)e^{-Kg(n/N)}
   =\tfrac12(P_N-P_{N+q/2}).                                      \tag{3}
\]
For the first equality multiply the additive-cusp formula for each unit \(a\bmod q\) by \(e_q(-aN)/q\), applying \(e^K N^{-K}(-\partial_t)^K\) to its heat variable and then evaluating at \(t=K/N\). The elementary terms are independent of the numerator \(a\) and \(c_q(N)=0\). The dual character sum is \(S_q(-N,-n)=S_q(N,n)\), by negating the unit. Differentiation of the remaining \(t^{-2}e^{-4\pi^2 n/(q^2t)}\) gives \(K!t^{-K-2}W_K(un)\). All series converge normally in a neighborhood of \(t>0\). This proof uses only the finite unit sum. [Reduced-cusp transformation](simultaneous-additive-twists-of-broad-product-resolvents.md#the-cusp-and-the-regularized-primitive) · [Laguerre derivative and numerical normalization](binary-heat-derivatives-and-their-laguerre-dual.md#the-exact-dual-and-its-elementary-contribution)

In \(2D\), the coefficient of \(\sigma(N)\) is one. Every other term with \(n\le2N\) has \(|n-N|\ge q/2\), and \(g(v)\ge(v-1)^2/8\) for \(0<v\le2\). The total of their absolute values is at most \(8N^3 e^{-Kq^2/(32N^2)}\). For \(n>2N\), \(g(n/N)\ge n/(8N)\); taking out half the exponential bounds the tail by \(C'(1+N/K)^3 e^{-K/8}\). This proves the isolation claim, including when \(q\) is comparable to \(N\).

## What an index prefix can contribute

For odd \(N\), two-adic stationary phase gives \(|S_q(N,n)|\le8\sqrt q\). Split each unit modulo \(q\) into its low \(\lceil m/2\rceil\) bits and the remaining bits. Summing the latter enforces \(Nv^2=n\bmod 2^{\lfloor m/2\rfloor}\). Even \(n\) contributes zero. An odd square has at most four roots modulo this latter power and each has at most two lifts to the low-bit index. Each retained term has modulus \(2^{\lfloor m/2\rfloor}\). [Dyadic stationary calculation](one-dyadic-residue-of-broad-divisor-resolvents.md#projecting-before-the-bessel-sum)

Use the scalar bounds
\[
 |W_K(un)|\le C_1(K+1)\min\{1,q^{3/2}(nN)^{-3/4}\},
 \qquad |W_K(un)|\le C_1(K+1)e^{-un/2}.
\]
The second is a generating-function estimate. For the first, \(W_K(z)=(K+1)\mathbb E\,\mathcal J(2\sqrt{zG})\), \(G\sim\Gamma(K+2,1)\), \(\mathcal J(v)=2J_1(v)/v\). The bounds \(|\mathcal J(v)|\le C\min(1,v^{-3/2})\) and \(\mathbb E G^{-3/4}\le(K+1)^{-3/4}\) apply. [Single-weight bounds](binary-heat-derivatives-and-their-laguerre-dual.md#evaluating-a-single-weight-with-binary-order)

Since \(C_K\asymp\sqrt K\), \(\sum_{n\le M}\sigma(n)\ll M^2\), and \(\sum_{n\le M}n^{-3/4}\sigma(n)\ll M^{5/4}\), the absolute sum through \(M\) including (1)'s prefactor is at most
\[
 C_2\min\left\{\frac{N^2 M^2}{q^{5/2}\sqrt K},
                \frac{N^{5/4}M^{5/4}}{q\sqrt K}\right\}.
\]
But \(D\ge(\sigma(N)-1/8)/2\ge N/2\). A prefix accurate to \(N/4\) has magnitude at least \(N/4\), yielding (2). The calculation charges a literal truncation with no tail correction.

## A finite angular sum

Take \(p=b+C_3\log_2(2NqK(b+2))+C_3\), \(M_q=\lceil C_4(1+q^2t)p\rceil\). Tile the operands by whole dyadic rectangles \([X,2X)\times[Y,2Y)\) with \(XY\le M_q\), marking \(x\) and writing \(n=xy\). All omitted sites have \(xy>M_q\). The exponential coefficient bound, \(\sigma(n)\le n^2\), and \(\sum n^2 e^{-un/4}\ll(1+1/u)^3\) bound their total absolute contribution to (1) by \(2^{-b-5}\). The retained sites have \(xy<4M_q\). This truncation of the signed series precedes any Gamma quadrature.

Put \(R=2^{\lfloor m/2\rfloor}\), \(Q=q/R\). For odd \(x,y\), changing the stationary variable by the unit \(x\) gives
\[
 S_q(N,xy)=R\sum_{\substack{w\bmod Q\ {\rm odd}\\y\equiv Nxw^2\ (R)}}
                    e_q(Nxw+y\bar w).
\]
Here each \(\bar w\) is the inverse modulo \(q\) of the chosen odd representative. The phase on the indicated lattice is independent of that representative. Each of the \(Q/2\) labels therefore gives one affine lattice and a linear phase. [Stationary slices with both operands retained](semiprime-recovery-2026-12-01/joint-dyadic-gamma-sums-by-stationary-slices.md)

Choose a common working precision \(p'=C_5(p+\log_2(2M_q))\). For \(K=O(p')\), the finite Laguerre polynomial has numerical degree \(O(p')\). The exponential \(e^{-un}\) on the retained range \(0\le un\le 4uM_q\) at isolation has \(u=O(1)\), \(uM_q=O(p)\), so ordinary polynomial approximation there costs polynomial work. The heights and the logarithm of the Laguerre coefficient norm on this interval are \(O((p'+1)^2)\). Increasing internal precision polynomially before multiplying suffices.

For larger \(K\) use the centered Gamma panels from the single-weight proof. Its real quadrature nodes \(G\asymp K\) and weights can be chosen in common across all retained \(n\), since \(un=O(p)\). The quadrature integrates the unnormalized density times \(\mathcal J\) on a fixed-width complex neighborhood of each panel in the centered coordinate. The uniform interpolation error is \(2^{-p'}\), and the number of real nodes, the absolute sum of the interpolatory weights, and the reciprocal of the retained normalization are polynomial in \(p'\). For the weights this follows by integrating the Chebyshev cardinal polynomials on each real panel, whose individual suprema are \(O(p'+1)\) by the cosine coefficient formula. Thus the order of summation can be exchanged on this finite calculation. The \(K+1\) factor, number of sites, mark, stationary multiplicities, and external factor need only \(O(\log(2NqKM_q))\) extra absolute bits.

On a box write \(z=x/X,\ v=y/Y,\ S=4\pi\sqrt{GXY/t}/q\). The remaining radial factor is \(\mathcal J(S\sqrt{zv})\). When \(S\le4\) it admits bounded polynomial approximation on fixed enlarged disks. For \(S>4\), the fixed-order connection formula writes \(J_1\) as a linear combination of \(K_1\) at arguments \(\pm iS\sqrt{zv}\). The bounded scaled Bessel factors and their real-node integral evaluations from the angular construction apply also on these imaginary rays: the integral after the square substitution has its nearest branch points at distance at least \(\sqrt{|S\sqrt{zv}|}\) from the real line at positive spatial nodes. Division by \(S\sqrt{zv}\) is harmless on the enlarged neighborhoods. Clipping \(z/v\) into \(O(1+\sqrt S)\) intervals and subtracting its linear tangent bounds the phase remainder on those neighborhoods. The original stationary linear phase adds to that tangent. The polynomially marked phase terminal on the clipped lattice polygon then costs polynomial bit work per piece. Real frequencies may be rounded with \(p'+O(\log(2SXY))\) guard bits, increasing the constant for the amplitude and polynomial number of nodes. [Angular bounds and interpolation](bessel-sums-on-dyadic-operand-rectangles.md) · [DLMF connection formula](https://dlmf.nist.gov/10.27.E9) · [Marked lattice phase terminal](semiprime-recovery-2026-12-01/quadratic-phases-at-the-integer-energy-scale.md)

The numerical inventory is bounded by \(\sqrt q[1+(NM_q/q^2)^{1/4}]\) times a polynomial in the bit sizes and \(b\). At the stated isolation order this gives \(\sqrt N\,\operatorname{poly}(b,L)\), including all dyadic boxes. A balanced rectangle also shows what *emptiness tests* can save in this construction. Choose \(X=Y=2^{\lceil\log_2\sqrt N\rceil}\) so \(N\le X^2<4N\) except for equality at a power. It is retained and \(Y\ge R\). Fix one odd \(x_0\in[X,2X)\). Each odd \(w\) admits at least \(\lfloor Y/R\rfloor\) different \(y\)'s at step \(R\). For \(J\asymp1+\sqrt{N/q}\) angular bins of widths \(O(1/J)\), one bin on this vertical line contains \(O(1+Y/(RJ))=O(1)\) such sites, since the map \(y\mapsto(x_0/X)/(y/Y)\) has inverse derivative of magnitude \(O(Y)\) on the box. Summing over labels gives \(\Omega(\sqrt N)\) populated label/bin pairs. The census applies to this prescribed mesh. It imposes no cost on algorithms which combine those cells arithmetically.

## Combining the stationary labels at one Fourier frequency

Fix a divisor \(d\) of \(q\), let \(u_d=4\pi^2/(d^2t)\), and fix \(h,k>0\). The normalized two-dimensional discrete Fourier coefficient of \(S_d(N,xy)\) at \((h,k)\) is \(c_d(N-hk)/d\). Indeed, summing first in \(x\bmod d\) inside the unit sum sets \(y=v h\bmod d\) for the negative Fourier convention, and the remaining exponent is \(v(N-hk)\). The same value is obtained with both Fourier signs reversed. Mixed signs give \(c_d(N+hk)/d\).

For \(A=2\pi h/d,\ B=2\pi k/d\), take the quadrant integral of \(x W_K(u_dxy)e^{i(Ax+By)}e^{-\epsilon(x+y)}\). At fixed \(\epsilon>0\) both integrals are absolutely convergent. Integrating in \(y\), including its damping, gives
\[
 \frac1{u_d}\left[1-
      \left(\frac{\epsilon-iB}{u_d x+\epsilon-iB}\right)^{K+1}\right].
 \tag{4}
\]
This follows by summing the Laplace transforms of \(L_j^{(0)}\), \(0\le j\le K\), whose sum is \(L_K^{(1)}\) by the generating function. Add the integral with both signs reversed and let \(\epsilon\downarrow0\). The constant contributes \(2\epsilon/[u_d(\epsilon^2+A^2)]\to0\). For fixed \(d,t,K,h,k\) the remaining integrands are uniformly dominated by \(C(1+x)^{-K-1}\), which is integrable because \(K\ge1\). Reflection of the conjugate half-line therefore gives the full Fourier integral of \(-u_d^{-1}(1+iu_dx/B)^{-(K+1)}\) at positive frequency \(A\). Fourier inversion of the unit-rate Gamma density of shape \(K+1\) gives the equal-sign pair
\[
 -\frac{2\pi B}{u_d^2}\frac{(AB/u_d)^K e^{-AB/u_d}}{K!}.
 \tag{5}
\]
The mixed-sign pair gives zero, since it samples the same Gamma density on the negative half-line. In particular these pairings still apply when the mixed and equal signs have different finite Fourier multipliers.

Multiply (5) by \(c_d(N-hk)/d\) and by the normalized modular prefactor \(-4\pi^2 C_K/(q d^2 t^2)\). Since \(AB/u_d=thk\), the resulting four-sign coefficient is exactly
\[
 \frac{k}{q}\,c_d(N-hk)\,e^{-Kg(hk/N)}.
\]
Summing \(d\mid q\) at this fixed positive pair uses \(\sum_{d\mid q}c_d(N-hk)=q{\bf1}_{hk\equiv N(q)}\). The retained weight is precisely the primal heat weight with physical mark \(k\). At \(hk=N\) the conductor coefficients have a common sign, since \(c_d(0)=\varphi(d)>0\). Each positive-index coefficient series converges absolutely. For \(d=q\), (3) independently identifies its full sum with (1), and all frequency-axis finite Fourier multipliers vanish because \(c_q(N)=0\). No exchange of an infinite frequency sum with the Abel limit is required for these conclusions. A hard operand rectangle changes the continuous coefficient, so the fixed-frequency identity supplies no automatic summation over such clipped regions. [Related Abel calculation for the resolvent kernel](semiprime-recovery-2026-12-01/four-sign-bessel-coefficients.md)
