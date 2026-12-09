# Binary-order beta-prime bump kernels and the remaining product phase

For integers \(N\ge1,m\ge3\), put
\[
 W_{m,N}(n)=\left(\frac{4Nn}{(n+N)^2}\right)^m,\qquad
 A_m=\frac{4^m m!\Gamma(m-2)(m+1)}{\Gamma(2m)}.
 \tag{1}
\]
The order is binary-written. This note acquires one normalized dual kernel to fine **absolute** accuracy in polynomial bit work, including orders on the scale \(N^2\log N\). It also identifies the actual joint phase left after a stable envelope extraction. An existing angular decomposition also gives a numerical joint baseline, but not an all-input factoring bound. The bounded-kernel representation and the common-integral normalization were developed in the current companion/root discussion.

Let \(H_\nu(\xi)=\mathbb E_{G\sim\Gamma(\nu,1)}e^{-\xi/G}\), as in the [binary-order Gamma terminal](binary-order-gamma-radial-terminals.md). Define
\[
 \mathcal K_m(\xi)=\frac{1}{m+1}[z^m](1-z)^{-2}
               H_{m-2}\!\left(\frac{\xi}{1-z}\right),\qquad \xi\ge0.
 \tag{2}
\]
All coefficient identities below are mathematical identities, not instructions to expand a binary-length order. For an accuracy integer \(b\ge1\) and positive rational \(\xi\), \(\mathcal K_m(\xi)\) is acquired to absolute error \(2^{-b}\) in \(\operatorname{poly}(b,\log m,\operatorname{bits}\xi)\) work. It may be signed or zero. The positive scalar \(A_m\) is acquired in compact relative form at the same cost; this does not give relative accuracy for a nonzero \(\mathcal K_m\).

## Exact bump transform

The exact untwisted identity is
\[
 \boxed{\quad
 \sum_{n\ge1}\sigma_1(n)W_{m,N}(n)
 =A_m\left\{\frac{\pi^2N^2}{6}
 -\frac{N(m-2)}{2(m+1)}
 -4\pi^2N^2\sum_{n\ge1}\sigma_1(n)\mathcal K_m(4\pi^2Nn)\right\}.
 \quad}                                                               \tag{3}
\]
In particular no exponentially large power of \(N\) or \(m\) is subtracted numerically in this normalization.

Here is a direct derivation. The Laguerre Laplace identity gives
\[
 W_{m,N}(n)=\frac{(4N)^m m!}{\Gamma(2m)}
 \int_0^\infty t^{m-1}e^{-(N+n)t}L_m^{(m-1)}(Nt)\,dt.
 \tag{4}
\]
For \(A(u)=\sum_{n\ge1}\sigma_1(n)e^{-nu}\), the ordinary weight-two modular transformation reads
\[
 A(u/N)=\frac1{24}+\frac{\pi^2N^2}{6u^2}-\frac N{2u}
              -\frac{4\pi^2N^2}{u^2}A(4\pi^2N/u).
 \tag{5}
\]
This is the denominator-one specialization of the [written additive-twist transformation](../simultaneous-additive-twists-of-broad-product-resolvents.md), which attributes the anomalous weight-two term to [Zagier's transformation formula](https://people.mpim-bonn.mpg.de/zagier/files/doi/10.4171/176-1/33/HirzebruchLectureECM2016.pdf#page=20). Multiply (5) by \(4^m m!u^{m-1}e^{-u}L_m^{(m-1)}(u)/\Gamma(2m)\) and integrate. The three elementary Laguerre integrals, with powers \(u^{m-1},u^{m-2},u^{m-3}\), are respectively \(0,\Gamma(m-1),(m+1)\Gamma(m-2)\). The remaining normalized integral is
\[
 \mathcal K_m(\xi)=\frac{1}{(m+1)\Gamma(m-2)}
  \int_0^\infty u^{m-3}e^{-u-\xi/u}L_m^{(m-1)}(u)\,du.
 \tag{6}
\]
The [Laguerre generating function](https://dlmf.nist.gov/18.12.E13), followed by \(u=(1-z)t\), proves (2). For each fixed \(m\ge3\), all interchanges in this derivation are absolutely integrable: the physical sum converges as \(n^{-m}\sigma_1(n)\), the Laguerre factor is a finite polynomial, and the transformed integrals have exponential control at both endpoints. The estimate below also proves absolute convergence of the dual series in (3).

## Bounded representations and a uniform tail

The same kernel has two further exact forms:
\[
 \mathcal K_m(\xi)=\mathbb E_{G\sim\Gamma(m-2,1)}
          \frac{e^{-\xi/G}L_m^{(1)}(\xi/G)}{m+1}
 =\mathbb E_{G,T}\psi(\xi T/G),\qquad
 \psi(y)=\frac{J_1(2\sqrt y)}{\sqrt y},                                   \tag{7}
\]
where \(T\sim\Gamma(m+2,1)\) is independent of \(G\), and \(\psi(0)=1\). The first identity follows by taking the coefficient in (2). For the second, the power series of \(\psi\), integrated against \(T\), gives
\({}_1F_1(m+2;2;-x)=e^{-x}{}_1F_1(-m;2;x)
=e^{-x}L_m^{(1)}(x)/(m+1)\); this is [Kummer's transformation](https://dlmf.nist.gov/13.2.E39). The absolute series is dominated by an exponential in \(\sqrt T\), hence is Gamma-integrable for fixed \(x\).

The normalized disk-character integral
\[
 \psi(y)=\frac1\pi\int_{a^2+b^2\le1}e^{2i\sqrt y\,a}\,da\,db
 \tag{8}
\]
shows \(|\psi(y)|\le1\) for real \(y\ge0\), and
\(|\psi(y)|\le e^{2|\Im\sqrt y|}\) for complex \(y\). Moreover [DLMF 18.14.8](https://dlmf.nist.gov/18.14.E8), with \(\alpha=1\), gives the stronger envelope
\[
 |\mathcal K_m(\xi)|\le H_{m-2}(\xi/2)
 \le2\exp\!\left[-\tfrac14\min\left(\frac{\xi}{2(m-2)},\sqrt{\xi/2}\right)\right].
 \tag{9}
\]
The last inequality is the elementary Gamma split already proved in the [normalized-jet source](normalized-dyadic-divisor-jets.md). Thus for \(p=b+30\), arguments
\(\xi\ge2^{12}p(m+p)\) may be returned as zero with error less than \(2^{-b-10}\). This is an absolute envelope; it does not assert a sign or a lower bound for the kernel.

## A polynomial-bit scalar algorithm

The ratio \(U=T/G\) has density \(u^{m+1}(1+u)^{-2m}/B(m+2,m-2)\). Set \(t=\sqrt m\log U\) and
\[
 w_m(t)=e^{2t/\sqrt m}\cosh(t/(2\sqrt m))^{-2m},\qquad
 I_0=\int_{\mathbb R}w_m(t)\,dt,\qquad
 I_\psi=\int_{\mathbb R}w_m(t)\psi(\xi e^{t/\sqrt m})\,dt.
 \tag{10}
\]
Exact normalization gives
\[
 \mathcal K_m(\xi)=I_\psi/I_0,\qquad A_m=I_0/\sqrt m.
 \tag{11}
\]
Indeed \(4^{-m}/B(m+2,m-2)=1/A_m\). Computing the two integrals together avoids a subtraction of huge logarithmic Gamma values.

First suppose \(m\ge2^{20}(p+1)^2\), and let \(T_0=16\lceil\sqrt p\rceil\). On \(|t|\le\sqrt m\), the inequalities \(x^2/3\le\log\cosh x\le x^2/2\) for \(|x|\le1/2\) give
\[
 w_m(t)\le e^{12/m}e^{-t^2/12}.
 \tag{12}
\]
For \(t\ge\sqrt m\), \((\log w_m)'=2/\sqrt m-\sqrt m\tanh(t/(2\sqrt m))\le-\sqrt m/4\); the negative tail has the corresponding inward derivative bound. Integrating these bounds proves
\(\int_{|t|>T_0}w_m(t)dt<2^{-p}\). The same tails bound \(I_\psi\), by (8). The interval \([-1/2,1/2]\), (12), and the outer exponential tails also give the loose absolute bounds
\[
                            1/4<I_0<64.                                \tag{13}
\]

On \(|\Re t|\le T_0+1,|\Im t|\le1/8\), the principal analytic logarithm of \(\cosh(t/(2\sqrt m))\) is defined, and its magnitude is at most the squared magnitude of its argument. Hence \(|w_m(t)|\le\exp(Cp)\). Throughout the retained argument range from (9),
\[
 2|\Im\sqrt{\xi e^{t/\sqrt m}}|
       \le C\sqrt{\xi/m}\le C'\sqrt p.
 \tag{14}
\]
Thus both integrands in (10) are analytic and bounded by \(\exp(C''p)\) on that fixed-width strip, independently of numerical \(m\).

Partition \([-T_0,T_0]\) into rational panels of length at most \(1/64\). On each, a complex disk of radius \(1/32\) around its center lies in the strip; a degree \(O(p+\log(p+2))\) Taylor polynomial gives an absolute error exponentially small in \(p\). Equally spaced rational interpolation on each panel, integrated exactly, acquires both integrals to error \(2^{-p+O(1)}\). The number of panels, degrees and point calls is polynomial in \(p\). The contour ratio for interpolation is at most 2/3. Its Lebesgue norm is at most 6 to the degree, paid by polynomial guard bits. All nodes and integrated Lagrange weights have polynomial bit length. Equation (13) makes division stable. The density is evaluated through \(2t/\sqrt m-2m\log\cosh(t/(2\sqrt m))\); absolute precision in the logarithm is increased by \(O(\log m)\), not by numerical \(m\).

Every special-function point call here is \(J_1(x)\) at a positive real argument, to absolute accuracy. This fixed-order call costs polynomially in the requested bits and \(\log(2+x)\): use its convergent power series for \(x=O(p)\), and the Hankel expansion with \(O(p)\) terms for larger \(x\). [DLMF 10.17(iii)](https://dlmf.nist.gov/10.17.iii) bounds both real-argument remainders by their first omitted terms at order one; the explicit coefficients in 10.17.1 give geometric decay once \(x\) exceeds a sufficiently large multiple of the requested precision. Elementary sine/cosine evaluation includes argument-reduction bits \(O(\log(2+x))\). Near zero use the series for \(\psi\) itself, avoiding division by a small \(\sqrt y\). No large-order Bessel oracle is assumed.

If \(m<2^{20}(p+1)^2\), the order is numerical-polynomial in \(p\). Expanding (6) yields
\[
 \mathcal K_m(\xi)=\frac1{m+1}\sum_{j=0}^m
  \frac{(-1)^j}{j!}\binom{2m-1}{m-j}(m-2)_j H_{m-2+j}(\xi).
 \tag{15}
\]
The total coefficient norm has logarithm \(O(m\log(m+2))\). Charge that many guard bits and use the existing Gamma terminal for each of the \(m+1\) terms. Compute the rational \(A_m\) directly in this branch. This costs polynomially in \(p\), including all cancellation. The two branches prove the asserted binary-order scalar operation. Arguments such as \(\xi=4\pi^2Nn\) are also priced: (8) gives \(|\partial\psi(y)/\partial\log y|\le\sqrt y\), and \(\mathbb E\sqrt{T/G}\le4\). For \(m\ge4\) the latter follows from Jensen and \(\mathbb E(T/G)=(m+2)/(m-3)\le6\); for \(m=3\) its exact value is \(945\pi/768<4\). Thus \(|\partial\mathcal K_m/\partial\log\xi|\le4\sqrt\xi\). Relative input precision increased by \(O(\log(2+\xi))\) suffices for any requested absolute output precision, with no numerical-order charge.

## The actual dual inventory and retained carrier

For absolute error \(2^{-b}\) in (3), use
\(p=b+C(\log_2(N+2)+\log_2(m+2)+\log_2(b+2)+1)\). By (9), \(\sigma_1(n)\le n^2\), and integration of the two exponential tails, the cutoff
\[
 M=\left\lceil C' p(m+p)/N\right\rceil                                  \tag{16}
\]
suffices. All tail prefactors have polynomial logarithmic size. Also
\(A_m=(4^m/\binom{2m}{m})2(m+1)/[(m-1)(m-2)]\le28\), by
\(\binom{2m}{m}\ge4^m/(2m+1)\). A divisor sieve and the scalar terminal therefore give the honest baseline \((1+M)\operatorname{poly}(b,\log m,\log N)\). At \(m\asymp N^2\log N\), its inventory remains numerical in \(N\).

For a whole-box attempt, expand \(\sigma_1(n)=\sum_{ab=n}a\). The [stationary-slice source](joint-dyadic-gamma-sums-by-stationary-slices.md) gives a convenient disjoint cover: retain dyadic operand boxes whose lower product is at most \(M\). Their union contains all \(ab\le M\), lies in \(ab<4M\), and has \(O(\log^2(M+2))\) boxes. Partial divisor retention preserves the tail bound because omitted absolute divisor weight at a fixed product is at most \(\sigma_1(n)\).

The new kernel does not inherit the bounded right-half-plane continuation used for \(H_\nu(cab)\). There is instead a stable two-carrier decomposition. In the large-order branch truncate (10), then split
\[
 \psi(y)=\frac{H_1^{(1)}(2\sqrt y)+H_1^{(2)}(2\sqrt y)}{2\sqrt y}.
\]
For \(\xi\ge Cp^2\), factor \(e^{\pm2i\sqrt\xi}\) from the respective integrals. Their remaining envelopes \(E_\pm(\xi)\) are analytic on fixed small relative disks about positive \(\xi\) and bounded by \(\exp(Cp)\) throughout the retained range. Indeed their residual exponential is
\[
 \exp\!\left[\pm2i\sqrt\xi\left(e^{t/(2\sqrt m)}-1\right)\right],          \tag{17}
\]
with modulus at most \(\exp(C\sqrt{\xi/m}\,T_0)\le\exp(C'p)\). Fixed-sector bounds for the scaled Hankel factors follow from [DLMF 10.17(iv)](https://dlmf.nist.gov/10.17.iv). All integration is over real \(|t|\le T_0\). Envelope values at positive real nodes are acquired by the same quadrature and fixed-order \(J_1,Y_1\) evaluations, with absolute errors. For \(\xi<Cp^2\), (8) gives an \(\exp(O(p))\) bound for the truncated integral on relative disks directly, so no carrier is needed. These envelope statements concern the truncated real integral; they do not analytically continue the full beta-prime expectation through its heavy tail.

After a fixed subdivision of each operand box, real-node tensor interpolation thus acquires numerical-degree \(\operatorname{poly}(p)\) polynomial slow envelopes, with polynomial coefficient heights and guard bits. The remaining large-argument terminal is
\[
 \sum_{(a,b)\in\text{written box}}aP(a,b)e^{\pm4\pi i\sqrt{Nab}}.          \tag{18}
\]
Its phase is a square root of a product, not a rational quadratic polynomial. The substitution \(a=u^2,b=v^2\) changes the domain into square roots of integers, outside the hard-polygon lattice terminal. Scalar kernel acquisition and slow-envelope interpolation alone therefore do not acquire (18). Formal stationary phase in \(b\) against integer frequency \(k\) gives \(b=Na/k^2\) and phase \(2\pi Na/k\); that route must price the frequency inventory, boundary terms and reciprocal dependence. No completed summation algorithm or lower bound follows from this observation.

The existing [angular Bessel-box construction](../bessel-sums-on-dyadic-operand-rectangles.md) nevertheless supplies a paid baseline for (18). Here is its exact transfer. On a box \([A,2A)\times[B,2B)\), write \(r=a/A,t=b/B\) and \(\tau=4\pi\sqrt{NAB}\). Divide \(r/t\in[1/2,2]\) into \(O(\sqrt{1+\tau})\) rational slope intervals of width \(h\le c/\sqrt{1+\tau}\). On the interval centered at \(\theta\), put
\[
 v=r-\theta t,\quad R=\sqrt{rt},\quad
 L_\theta=\sqrt\theta\,t+v/(2\sqrt\theta),\qquad
 R-L_\theta=-\frac{v^2}{4\theta(R+L_\theta)}.                             \tag{18a}
\]
The two bounding rays and original box give a written rational polygon. On the same enlarged \((v,t)\) disks used in that source, or fixed smaller subpanels, \(|\tau(R-L_\theta)|=O(1)\). Consequently the residual exponential times the acquired slow envelope has an \(\exp(O(p))\) analytic bound. Real-node interpolation gives a polynomial mark with degree and coefficient lengths polynomial in \(p\) and the input. The extracted phase \(\pm\tau L_\theta\) is affine in the physical operands; its coefficients after division by \(2\pi\) are real algebraic and can be rounded to rational ones with the displayed absolute error budget. The existing marked polygon phase terminal then applies. Common boundaries have unique ownership. This is exactly the source's angular proof, with our bounded envelope replacing its scaled Bessel amplitude.

Summing the dyadic boxes costs
\[
 \bigl(1+(NM)^{1/4}\bigr)\operatorname{poly}(b,\log N,\log m),            \tag{18b}
\]
where logarithmic box and precision factors are absorbed; boxes with small argument use the ordinary polynomial approximation instead. This transfer concerns the large-order branch containing the isolating bump regime. The small-order branch is already numerical-polynomial in the accuracy, and its finite \(H\)-expansion can alternatively use the published modulus-one joint Gamma source. At \(m\asymp N^2\log N\) and polynomial logarithmic precision, (18b) is \(N^{1/2}\operatorname{poly}(\log N)\). The contraction is acquired, but its angular inventory is outside the required target. Further sharing between angular pieces is not supplied by that proof.

## A restriction on an uncorrected short dual prefix

The following narrow diagnostic is due to the companion's Bessel-envelope observation, with the root's elementary negative-moment bound. The fixed-order Bessel bound \(|\psi(x)|\le Cx^{-3/4}\) for \(x>0\) follows from its convergent series on \([0,1]\) and the real-argument Hankel bound above. Independence and Jensen give
\[
 \mathbb E(T/G)^{-3/4}
 \le(\mathbb E G)^{3/4}(\mathbb E T^{-1})^{3/4}
 =\left(\frac{m-2}{m+1}\right)^{3/4}<1.
\]
Consequently \(|\mathcal K_m(4\pi^2Nn)|\le C(Nn)^{-3/4}\). Also
\[
 \sum_{n\le M}\sigma_1(n)n^{-3/4}
 =\sum_{ab\le M}a^{1/4}b^{-3/4}
 \le C M^{5/4}\sum_{b\ge1}b^{-2}\le C'M^{5/4}.                         \tag{19}
\]
The elementary central-binomial bounds, or (11)--(13), give \(A_m\le C/\sqrt m\). Thus the magnitude of the normalized dual prefix in (3) is at most
\[
                  C N^{5/4}M^{5/4}/\sqrt m.                            \tag{20}
\]
For \(m\ge C_0N^2\log(2N)\) with sufficiently large absolute \(C_0\), the absolute elementary part of (3) is less than \(N/2\). The actual positive trace is at least \(\sigma_1(N)\ge N\), because its \(n=N\) weight equals one. Therefore an approximation consisting of that elementary part plus the **bare initial dual prefix**, with error at most \(1/4\), must have
\[
             M\ge c\,m^{2/5}N^{-1/5};                                  \tag{21}
\]
at the stated bump scale this is \(\Omega(N^{3/5}\log(2N)^{2/5})\). This is a necessary inventory only for that explicitly uncorrected prefix implementation. It says nothing about a contracted tail, transformed full sum, shared product-phase operation, or other factoring algorithms.

The acquired results are the normalized identity, fine absolute scalar kernel with binary order, and the inherited numerical angular baseline. A target-cost sharing of the product-phase pieces, or another contraction of the full dual sum, remains necessary to reach the all-input \(L[1/4,O(1)]\) target.
