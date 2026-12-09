# Compact lifts with spline weights

Spreading each square residue over a short range of congruent integer lifts gives a trigonometric polynomial with exponent span at most \(rN\) and the original exact \(N\)-grid values. Three public Gauss evaluations suffice for a uniform point approximation with error exponentially small in \(r\). Averaging translations of the lift weights yields an exact positive mixture of the discrete center law and a public displacement. [Unreduced Gauss centers](unreduced-square-peaks-and-resolving-band-power.md) · [Earlier weighted windows in the square root coordinate](weighted-square-windows-and-hidden-factor-harmonics.md)

Write \(e(u)=\exp(2\pi i u)\). Let \(F=F_N\) be the signed quadratic table sum, and let
\[
 c_x=2^{-k}N^{-1}\sum_b\sigma_b
       \#\{0\le y<N:u_b y^2=x\bmod N\},\qquad
 z_a=F(a/N),\qquad x,a\bmod N .
\]
Thus \(z_a=\sum_{x\bmod N}c_x e(ax/N)\). This representation itself does not require evaluating the \(c_x\). For \(r\ge2\), let \(w_r\) be the \(r\)-fold real convolution of \(\mathbf1_{[-1/2,1/2]}\), the symmetric uniform density, and put
\[
 G_h(\xi)=\sum_{x\in\mathbb Z}c_{x\bmod N}\,w_r(x/N-h)\,e(x\xi),
 \qquad 0\le h\le1.
\]
The weight is nonnegative, with support of length \(r\). Integer translates of \(w_r\) sum to one at every argument, since they do so almost everywhere for one uniform interval and convolution preserves the identity. For \(r\ge2\) the periodization is continuous. This proves \(G_h(a/N)=z_a\) and the exponent-span bound. The \(x\) in this formula are lifts of the output residue, rather than short integer representatives of its square roots.

There is also a signed record generator for this lift. Draw the original word and square root, reduce their output to \(x_0\bmod N\), and choose the lifted integer \(x_0+jN\) with probability \(w_r(x_0/N+j-h)\). There are at most \(r+1\) candidates of positive mass. For rational \(h\) all these probabilities are exact rationals computable from
\[
 w_r(u)=\frac{1}{(r-1)!}\sum_{j=0}^r(-1)^j{r\choose j}
                                             (u+r/2-j)_+^{r-1}.
\]
Their sum is one. Keeping the original tag sign gives the characteristic function \(G_h\), at polynomial expected bit cost in \(r,\log N,k\), and the written length of \(h\).

## A three-center point evaluator

Let \(\operatorname{sinc}(t)=\sin(\pi t)/(\pi t)\), with its continuous value at zero. In coordinates \(\xi=(K+t)/N\bmod1\) with integral \(K\) and \(|t|\le1/2\), one has
\[
 G_h((K+t)/N)=
 \sum_{n\in\mathbb Z} z_{K+n\bmod N}\,e(h(t-n))\,\operatorname{sinc}^r(t-n).       \tag{1}
\]
For a proof, insert \(c_x=N^{-1}\sum_{a\bmod N}z_a e(-ax/N)\). The positive-sign Fourier transform of \(w_r(u-h)\) is \(e(hv)\operatorname{sinc}^r(v)\). Periodize this transform at spacing \(N\). Its Fourier coefficient at \(x\) is \(w_r(x/N-h)/N\), by Fourier inversion with the positive-sign convention for the transform and the corresponding negative sign for its inverse. The periodization converges absolutely and uniformly for \(r\ge2\), so substituting it in the finite inverse DFT and then regrouping yields (1).

Keep \(n=-1,0,1\). The discarded amplitude is at most
\[
                O\bigl((2/(3\pi))^r\max_a|z_a|\bigr) .                         \tag{2}
\]
Indeed \(|t-n|\ge|n|-1/2\) and the sum of the resulting inverse powers from \(|n|=2\) onward is bounded by its first term times an absolute constant for every \(r\ge2\).

Each center coefficient has a polynomial bit evaluation at any requested binary precision. For \(m=N/\gcd(a,N)>1\), with reduced numerator \(a'\), let \(v_i\) denote the public tag bits and \(u_i\) the public generators. Odd Gauss sums give
\[
 z_a=\frac{G_m(a')}{m}\prod_{i=1}^k
           \frac{1+(-1)^{v_i}(u_i/m)}2 .
\]
The product comes from factoring the word average by its independent bits. Its computation uses \(k\) Jacobi symbols, without enumerating the arms. The classical Gauss evaluation gives the remaining known real or imaginary square root, including its Jacobi sign. The zero frequency vanishes for a nonzero tag. On a good table selecting squarefree \(s\mid N\), a nonzero \(z_a\) has \(m=s\ell^2\) for some integer \(\ell\), so \(\max_a|z_a|\le1/\sqrt{s}\). This includes repeated factors of \(N\). Choosing \(r=O(1+\log(1/\epsilon))\) and enough precision to evaluate each retained term to error \(O(\epsilon/\sqrt N)\) gives an absolute error \(O(\epsilon/\sqrt s)\) on a good table, uniformly in the prescribed rational \(\xi,h\). The work is polynomial in their written bit lengths, \(k,\log N,\log(1/\epsilon)\). The sinc argument is bounded and its singularity at zero is removable. This evaluates the lifted function without constructing the reduced-square histogram. The accuracy in (2) is improved by increasing \(r\), which changes the lifted function. For fixed \(r\), the discarded terms can be nonzero; three center queries do not provide arbitrary relative precision in an inactive tail of that fixed function. [Gauss ratios at odd composite denominators](unrestricted-square-fourier-power-all-inputs-2026-12-05.md#the-square-source-and-its-power)

## Exact averaging and displacement sampling

Average the unnormalized power over uniform \(h\in[0,1]\). Orthogonality in \(h\) kills every cross term of (1) except \(n=n'\), since their phase difference is an integer. Absolute convergence justifies the integration, giving
\[
 M_r((K+t)/N):=\int_0^1|G_h((K+t)/N)|^2\,dh
       =\sum_{n\in\mathbb Z}|z_{K+n\bmod N}|^2
                                  \operatorname{sinc}^{2r}(t-n).             \tag{3}
\]
Let \(C_r=\int_{\mathbb R}\operatorname{sinc}^{2r}(w)\,dw\). Plancherel gives \(C_r=\int w_r^2=w_{2r}(0)\), since \(w_r\) is even. In particular \(C_r\ge1/r\) by Cauchy–Schwarz and the unit integral on support length \(r\). This constant is rational and computable in bit work polynomial in \(r\), by
\[
 w_{2r}(0)=\frac{1}{(2r-1)!}
       \sum_{j=0}^{r}(-1)^j {2r\choose j}(r-j)^{2r-1}.
\]
Integrating uniform intervals by inclusion–exclusion on their upper endpoint bounds gives the formula. Integrating (3) gives the exact whole-circle normalization
\[
                       \int_0^1 M_r(\xi)\,d\xi=\frac{C_r}{N}\sum_a|z_a|^2 .
\]
For squarefree \(N\) on a good table this is \(C_r\varphi(s)/(Ns)\). For repeated factors the sum over layers \(m=s\ell^2\mid N\) is \(\sum_m\varphi(m)/m\), as for the original center law.

If the center law with probabilities proportional to \(|z_a|^2\) is supplied, draw a center \(a\), independently draw a real \(W\) with density \(\operatorname{sinc}^{2r}(w)/C_r\), and output \((a+W)/N\bmod1\). This is exactly the normalized law of (3). The mean is over unnormalized powers before division by the total mass of the averaged power. Individual translated powers can have different norms; averaging their separately normalized laws would give a different construction.

The displacement has a public rejection sampler. Use envelope height one on \(|w|\le1\) and height \(2^{-2r j}\) on \(2^j<|w|\le2^{j+1}\) for \(j\ge0\). Its total mass is bounded by an absolute constant, and the outer shell masses form a rational geometric sequence. After selecting a shell according to its mass and drawing uniformly within it, accept by the ratio of \(\operatorname{sinc}^{2r}\) to the envelope. The expected number of proposals is \(O(r)\). A lazy comparison after \(l\) bits of accuracy on shell \(j\) uses polynomial work in \(r(j+1)+l\). The denominator is \(2^{-2r j}\), the kernel has derivative \(O(r)\), and the proposed real has range of scale \(2^j\). The independent comparison variate is undecided with probability \(O(2^{-l})\). The geometric tails in \(j\) and \(l\) make the expected bit work polynomial in \(r\). To return a \(b\)-bit bin of \((a+W)/N\bmod1\), refine the accepted real. On a chosen outer shell the proposal's uniform coordinate has \(O(1+2^b 2^j)\) bin-boundary preimages. Their proximity probability is summed over the geometric proposal mixture before conditioning, which multiplies it by at most \(O(r)\). This gives polynomial expected work in \(r,b,\log N\).

The probability of \(|W|\ge1/2\) is at most \(O(r(2/\pi)^{2r})\). Use \(|\operatorname{sinc}w|\le2/\pi\) for \(1/2\le |w|\le1\) and the inverse power bound outside that range. Thus rounding an averaged-power draw to the nearest \(N\)-grid center recovers the input center except with this small probability. Conversely the three terms of (3) with \(n=-1,0,1\) give a nonnegative approximation whose normalized mass error is at most the displacement probability of \(|W|>3/2\). This follows by integrating the dropped terms and using the exact overall normalization. The approximation error is \(O(r(2/(3\pi))^{2r})\).

These identities give the transport in both directions between the averaged continuous reading and the discrete center law, with the stated rounding error in the reverse direction. On squarefree inputs with a selected conductor \(1<s<N\), any active center already exposes the proper gcd \(N/s\). Querying the three nearby centers computes the amplitude, but still needs an address near the active grid to see a nonzero term in that approximation.

## Comparison with single quadratic lifts

Take an integer-valued quadratic lift \(P(y)=a y^2+b y+c\) over \(M\ge3\) consecutive arguments. Its value span is at least \(|a|\lfloor(M-1)/2\rfloor^2\), by comparing the values at two equally spaced endpoints and their midpoint. If it is congruent modulo odd \(N\) to an arm's unit-scaled square after an invertible affine change of argument, its second difference makes \(2a\) a unit modulo \(N\). In particular \(|a|\ge1/2\). A partition into \(T\) contiguous quadratic pieces therefore has span \(\Omega((N/T)^2)\) in one piece when \(N/T\ge3\). This counts the span of a single lift. Exact cancellations in an aggregated signed sum are a separate question.

A common scalar can still shrink the leading coefficients. List the \(d=2^k\) words as \(u_1=1,u_2,\ldots,u_d\) and use the lattice
\[
 \{(a,x_2,\ldots,x_d)\in\mathbb Z^d:x_i\equiv au_i\pmod N\}.
\]
Its determinant is \(N^{d-1}\). LLL supplies a nonzero vector with each coordinate of magnitude at most \(2^{(d-1)/4}N^{1-1/d}\). If this is below \(N\), its first coordinate is nonzero modulo \(N\). A nonunit first coordinate gives a proper gcd. Otherwise use these coordinates as the signed leading coefficients and center the \(N\)-term argument interval at zero. The grid values are \(F(ak/N)\), which equal \(F(k/N)\) times the common sign \((a/s)\) on a good table, including its supported \(m=s\ell^2\) layers. The expected bit cost of neither setup nor point evaluation requires finding square roots modulo \(N\). LLL charges the numerical dimension \(d\), and Hiary's quadratic sums give polynomial bit work per arm for point evaluation. For a semiprime \(d=4\), the resulting exponent span is \(O(N^{11/4})\), while the spline lift above has span \(O(rN)\). Both preserve the active center set.
