# Exact geometric-mean bridges and their factor receivers

Let \(N\ge3\) be odd, \(M=2^m>N\), and let \(\Gamma_N\) be the complete canonical inverse graph on odd \(1\le x,y<M\), with \(xy\equiv N\pmod M\). Every word has \(xy\ge N\). Define
\[
 a=x^{-3}y^{-1},\quad b=x^{-1}y^{-3},\quad U=\sqrt{ab}=(xy)^{-2},
 \quad H_t=\frac{ab}{a+tb}=\frac1{xy(y^2+t x^2)},\quad t>0.       \tag{1}
\]
Write \(S=\sum a=\sum b\), \(Z_U=\sum U\), and \(Z_H(t)=\sum H_t\). Swapping coordinates proves equality of the endpoint sums. The [exact reciprocal sampler](exact-sampling-of-a-reciprocal-inverse-graph.md) acquires both normalized endpoint laws in expected polynomial bit work and proves \(1/N\le S<2/N\). No fine global central-component value or sampler is supplied for free below.

## The exact endpoint-mixture bridge

Choose either endpoint law with probability one half, sample its word, and accept with the rational probability
\[
             \frac{2\sqrt{ab}}{a+b}=\frac{2xy}{x^2+y^2}\le1.    \tag{2}
\]
The accepted unnormalized density is \(U/S\). This is an exact normalized \(U\)-sampler with acceptance \(Z_U/S\) and expected \(S/Z_U\) endpoint draws. The coins have polynomial bit length in \(m\).

For balanced distinct semiprimes \(N=pq\) and \(M\ge64N^3\), the four exact words contribute \(4/N^2\) to \(Z_U\). Every false word has product greater than \(M\), so
\[
 \sum_{xy\ne N}U<1/(2M),\qquad Z_U=\Theta(N^{-2}),
                              \quad S=\Theta(N^{-1}).        \tag{3}
\]
Thus (2) accepts with probability \(\Theta(1/N)\). This is the displayed bridge's invoice, not a lower bound for other constructions.

## Paid harmonic rejection and the value distinction

For \(0<t\le1\), propose from \(b/S\) and accept with
\[
                   \frac{a}{a+tb}=\frac{y^2}{y^2+t x^2}.       \tag{4}
\]
The accepted law is normalized \(H_t\), with acceptance \(Z_H(t)/S\). The endpoint \((N,1)\) has proposal probability greater than \(1/2\), and its acceptance is \(1/(1+tN^2)\). For \(t\ge1\), propose from \(a/S\) and accept with
\[
                   \frac{tb}{a+tb}=\frac{t x^2}{y^2+t x^2}.    \tag{5}
\]
Total acceptance is \(tZ_H(t)/S\), and \((1,N)\) gives the corresponding lower bound. Expected endpoint draws are at most
\[
                          2[1+N^2\min(t,t^{-1})].             \tag{6}
\]
These exact rational coins charge \(m\) and the full height of \(t\). Normalized harmonic laws are thus acquired in constant expected trials for \(t\le N^{-2}\) or \(t\ge N^2\).

These are samplers, not fine value suppliers. In fact
\[
 tH_t=\frac{a}{1+(y/x)^2/t},\qquad
                   0\le S-tZ_H(t)\le\frac{M^2}{t}S.          \tag{7}
\]
A fine global value at sufficiently large rational \(t\) would give a fine value of \(S\). Cheap normalized tail sampling does not provide that normalizer.

## The central harmonic law is a factor receiver

Assume \(N\ge15\) is an odd nonsquare composite and \(M\ge64N^3\). Put \(w_0=1/[N(N^2+1)]\), the \(H_1\)-weight of either known endpoint. A proper pair has \(x,y\ge3\), and
\[
                   x^2+y^2\le9+N^2/9\le(N^2+1)/5.
\]
Its two distinct orientations have total mass at least \(10w_0\); all other exact words except the endpoints are also proper. Since \(x^2+y^2\ge2xy\), total false mass satisfies
\[
                    \sum_{xy\ne N}H_1<1/(4M)<w_0/128.         \tag{8}
\]
The endpoints have mass \(2w_0\). A normalized \(H_1\)-draw is therefore a proper exact pair with probability at least
\[
                            \frac{10}{12+1/128}>\frac45.      \tag{9}
\]
Multiplication and division verify the result. After primality and perfect-power preprocessing, a polynomial-cost global \(H_1\)-sampler would give complete classical factoring by repeated verified splitting. That global acquisition is not proved here.

A supplied domain is different. [Fine harmonic sums on supplied lattice cosets](fine-harmonic-bridge-sums-on-supplied-lattice-cosets.md) acquires its fine value, exact zero and normalized conditional law, including rational ratio-cone clips. It charges each written coset and does not select a useful feature or aggregate all labels.

## Fine outer quadrature, conditional on global values

The positive identity
\[
 \sqrt{ab}=\frac1\pi\int_0^\infty\frac{ab}{a+tb}\,\frac{dt}{\sqrt t}
\]
gives \(Z_U=\pi^{-1}\int_{\mathbb R}F(s)\,ds\), where
\[
 F(s)=e^{s/2}Z_H(e^s)
 =\frac12\sum_{\Gamma_N}U(x,y)
       \operatorname{sech}\!\left(\frac{s-2\log(y/x)}2\right). \tag{10}
\]
Every center lies in \([-2\log M,2\log M]\). For \(|\theta|<\pi\),
\[
 |\operatorname{sech}((u+i\theta)/2)|
       \le\sec(\theta/2)\operatorname{sech}(u/2).
\]
The strip \(L^1\) norm is at most \(\sec(\theta/2)\pi Z_U\). Fourier contour shifting and the trapezoidal identity bound the relative infinite-grid error by
\(2\sec(\theta/2)/(e^{2\pi|\theta|/h}-1)\).

For an integer \(b_{\rm out}\ge1\), take
\[
 h=(b_{\rm out}+10)^{-1},\quad A=2m+4(b_{\rm out}+10),
                       \quad K=\lceil A/h\rceil.
\]
The finite positive trapezoid \((h/\pi)\sum_{|k|\le K}F(kh)\) has relative error less than \(2^{-b_{\rm out}-4}\). The strip estimate with \(\theta=1\) bounds the infinite-grid error. Using \(2\log M\le2m\) and \(\operatorname{sech}(u/2)\le2e^{-|u|/2}\), the omitted grid tail is at most \(8e^{-2(b_{\rm out}+10)}Z_U\) before the factor \(1/\pi\).

There are \(O((m+b_{\rm out})(b_{\rm out}+1))\) nodes. Replace \(e^{kh}\) by positive rational nodes and acquire positive coefficients to relative precision \(2^{-b_{\rm out}-O(\log(K+1))}\). This has polynomial bit cost: node logarithms have magnitude \(O(m+b_{\rm out})\), and uniformly in the word,
\[
                         -1\le d\log H_t/d\log t\le0.
\]
Fine global values of \(Z_H(t)\) at those rational nodes would therefore price the complete integral with polynomial overhead. This is a conditional interface, not a global-value theorem. The pointwise bounds also give a positive finite mixture approximation if both global component values and their normalized word laws are supplied. No numerical narrow-kernel inventory remains in this outer integral.

## Normalized U sampling and supplied factorization

Given the complete factorization of \(N\), normalized \(U\)-sampling is acquired in expected polynomial work. The converse construction was supplied in the companion discussion of the [complete inverse-graph receiver](../divisor-sums-on-the-complete-dyadic-inverse-permutation.md); the discussion, rather than a claim that the construction appears in that file, is the attribution here. We include its normalization proof.

Compute \(\tau(N)\), and sample a uniform divisor by choosing prime exponents independently and uniformly, without listing the divisor set. The true component has mass \(A=\tau(N)/N^2\), each divisor word having weight \(1/N^2\). Add a proposal component of mass \(B=1/(2M)\). In the true branch, selected with probability \(A/(A+B)\), sample a uniform divisor word and accept it. Otherwise choose a uniform odd canonical \(x\), compute \(y=Nx^{-1}\bmod M\), reject if \(xy=N\), and otherwise accept with \(M^2/(xy)^2\). Its false envelope is \(1/M^2\) per unit, of total mass exactly \(B\). All mixture and acceptance coins have polynomial bit length.

The accepted unnormalized density is exactly \(U/(A+B)\); acceptance is at least \(A/(A+B)\), a constant for \(M\ge64N^3\). This samples the entire law exactly, including its false part.

Conversely, a global normalized \(U\)-sampler gives a proper exact pair with constant probability on every odd composite. True mass is \(\tau(N)/N^2\), proper mass is \((\tau(N)-2)/N^2\), and false mass is less than \(1/(2M)\). Since \(\tau(N)\ge3\), the proper probability exceeds \(1/4\). Primality testing and recursive verified splitting give complete factoring. This is an expected-polynomial equivalence of supplied interfaces, with \(m=O(\log N)\) as in \(M=2^{3L+6}\); it does not construct factoring from the two cheap endpoint samplers.

## One coarse global powered value is another receiver

There is also a scalar-only conditional receiver. Let \(M\ge64N^3\) and put
\[
 F(x,y)=xy(x^2+y^2),\quad F_* =\min_{\Gamma_N}F,
 \quad E=16N^3(m+1),\quad Z_E=\sum_{\Gamma_N}H_1(x,y)^E.
                                                               \tag{11}
\]
Every false word has \(F\ge2(xy)^2>2M^2\). An exact endpoint has \(F=N(N^2+1)\le2N^3\). Thus the minimum is attained on an exact pair. If \(N\) is composite, any proper pair has smaller \(x^2+y^2\) than the endpoints, so the minimizing pair is proper. In particular \(F_*\) is a positive integer and \(F_*\le2N^3\).

Suppose one global factor-two estimate \(\widehat Z_E\) is supplied in scientific notation. Since there are at most \(M\) words,
\[
 F_*^{-E}\le Z_E\le M F_*^{-E},\qquad
 \left|-\frac{\log\widehat Z_E}{E}-\log F_*\right|
                                      \le\frac{\log(2M)}E.    \tag{12}
\]
Compute \(\ell\) approximating \(\log\widehat Z_E\) to absolute error \(1/16\). Because \(\log2<3/4\), the right side in (12), including this numerical error, is strictly less than \((m+1)/E=1/(16N^3)\). Hence
\[
                   |\exp(-\ell/E)-F_*|<1/4.
\]
Here one may use \(e^u-1\le2u\) for \(0\le u\le1\). Computing the exponential to a further absolute error \(1/16\) leaves error less than \(1/2\), so nearest-integer rounding recovers \(F_*\) exactly. The scientific scale has polynomial binary length; computing its logarithm to the stated absolute accuracy charges polynomially many guard bits, not a numerical-\(E\) expansion.

Now \(s^2=F_*/N+2N=(x+y)^2\). Test its exact integer square root, solve \(X^2-sX+N=0\), and verify the proper roots. The exponent \(E\) has \(O(\log N+\log(m+1))\) bits. Thus one coarse global powered value, with no marks or prefixes, would supply a verified factor. The global sum in (11) remains an unacquired input; an individual coset source does not price it.

The acquired operations in this note are the explicit rejection bridges with their stated costs and the cheap normalized tail components. Fine outer quadrature is paid conditional on fine global values. The harmonic polygon theorem supplies individual central conditionals. Fast acquisition of a central global conditional or complete weighted aggregate remains open in this account.
