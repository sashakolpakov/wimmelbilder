# Summing primitive angular jumps at a factored denominator

The jumps of the primitive angular reading at all reduced fractions of a given denominator can be summed together. At a supplied factored \(s\asymp H=\lceil\sqrt N\rceil\), the unweighted sum costs polynomial bit work. Weighting each jump by \(1/2-a/s\) costs \(3^{\omega(s)}\) times polynomial bit work. For a uniformly sampled factored denominator in a shell of length and scale comparable to \(H\), the latter cost is polynomial in expectation. The size of a shell estimate also depends on the origin chosen for the angular quadrature.

## One-sided limits

Write \(e(x)=\exp(2\pi ix)\), let \(z\) be rational, and put
\[
 W(x)=(x^{-1/2}+x^{1/2})e^{-\pi(x+1/x)},\qquad
 A_h=(h/H)W(h/H)e(hz).
\]
The periodic reading \(P(u,z)\) sums \(A_h e(nN/h)\mathbf1_{(n,h)=1}\) over \(h\ge1\), with \(n=\lfloor hu\rfloor\). Its right limit equals its value. At a reduced \(a/s\in[0,1)\), the rows with \(s\nmid h\) have the same value in both limits. For \(h=ms\) the right numerator is \(ma\), giving \((ma,ms)=m\). The left numerator is \(ma-1\), giving \((ma-1,ms)=(ma-1,s)\). Hence the right-minus-left jump is
\[
 \Delta_{a/s}=e(Na/s)\left[A_s-
  \sum_{m\ge1}A_{ms}e(-N/(ms))\mathbf1_{(ma-1,s)=1}\right].                 \tag{1}
\]
This also holds at \(0/1\) using the periodic left limit. Uniform convergence follows from \(\sum_h|A_h|<\infty\), and the sum of absolute jumps is finite since it is at most \(2\sum_h h|A_h|\). [Primitive angular reading](primitive-angular-readings-and-the-factor-coefficient.md)

For a real weight \(w\), define
\[
 D_m(w)=\sum_{\substack{0\le a<s\\(a,s)=(ma-1,s)=1}}w(a/s)e(Na/s).
\]
The weighted numerator sum of (1) is \(A_sD_0(w)-\sum_{m\ge1}A_{ms}e(-N/(ms))D_m(w)\). Taking \(m=0\) removes the second coprimality test.

## The complete numerator sums

For \(w=1\), the Chinese remainder theorem gives a product over the prime powers \(\ell^v\Vert s\). Put \(t=N(s/\ell^v)^{-1}\bmod\ell^v\), taking the inverse modulo \(\ell^v\). The local factor starts at \(\ell^v\mathbf1_{\ell^v\mid t}\). If \(\ell^{v-1}\mid t\), subtract
\[
  \ell^{v-1}\left[1+
  \mathbf1_{\ell\nmid m}\,e\big((t/\ell^{v-1})m^{-1}/\ell\big)\right],
\]
where the second term is included only when the inverse exists modulo \(\ell\). Indeed, the prohibited classes modulo \(\ell\) are \(0\) and, when \(\ell\nmid m\), \(m^{-1}\). Summing the local additive character over all lifts of each class gives the displayed subtraction. This prices \(D_m(1)\) in polynomial bit work from the factorization of \(s\).

Use the right-continuous convention \(\sigma(x)=1/2-\{x\}\). For \(w=\sigma\), expand the two coprimality conditions by Möbius inversion. A surviving term has squarefree \(d_0,d_1\mid s\) with \((d_0,d_1)=(d_1,m)=1\), sign \(\mu(d_0)\mu(d_1)\), and progressions \(a=0\bmod d_0,\ ma=1\bmod d_1\). Each prime dividing \(s\) can enter the first divisor, the second divisor, or neither. There are at most \(3^{\omega(s)}\) terms. Put \(Q=d_0d_1,\ L=s/Q\), and take the CRT solution \(0\le a_0<Q\). The exact contribution of the progression, before the Möbius sign, is
\[
 e(Na_0/s)
 \begin{cases}
   1/2-a_0/Q, & L\mid N,\\
   1/(1-e(N/L)), & L\nmid N .
 \end{cases}                                                               \tag{2}
\]
To check (2), write \(a=a_0+Qj,\ 0\le j<L\). If \(\xi=e(N/L)\ne1\), then \(\sum_{j<L}\xi^j=0\) and \(\sum_{j<L}j\xi^j=-L/(1-\xi)\). Otherwise sum the linear weight directly. In the second branch \(1/(1-e(N/L))=1/2+(i/2)\cot(\pi N/L)\). For \(s>1\), the reflection \(a\mapsto s-a\) makes \(D_0(\sigma)\) purely imaginary. The left gate in \(D_m(\sigma)\) can break this reflection, and the factor \(e(-N/(ms))\) in (1) also rotates the result.

The same cost applies to the trapezoidal discrepancy weight \(w(x)=\sigma(Kx+\theta)\) for a given integer \(K\) and rational \(\theta\), with their bit lengths included. In each progression set \(g=(K,L)\), \(L'=L/g\). Shifting \(j\) by \(L'\) shows its sum vanishes unless \(g\mid N\). Otherwise put \(v+\delta=L'\{K a_0/s+\theta\}\), with integer \(v\) and \(0\le\delta<1\). For \(L'>1\) let \(n'=(N/g)(K/g)^{-1}\bmod L'\). Use \(n'=0\) for \(L'=1\). The progression sum is
\[
  g\,e(Na_0/s-n'v/L')
  \begin{cases}
    1/2-\delta,& n'=0,\\
    1/(1-e(n'/L')),& n'\ne0 .
  \end{cases}
\]
Indeed the permutation \(c=(v+(K/g)j)\bmod L'\) in the remaining complete sum gives weight \(1/2-(c+\delta)/L'\), so the same geometric derivative applies.

## Work and shell sampling

For \(w=\sigma\) or its shifted version, the absolute precision \(2^{-b}\) cost for the full weighted jump sum at a supplied factored \(s\) is at most
\[
  3^{\omega(s)}(1+H/s)\operatorname{poly}\big(b,\log(2Ns),
       \operatorname{bits}(z),\operatorname{bits}(K,\theta)\big).
\]
For \(w=1\) omit \(3^{\omega(s)}\). Indeed, \(|D_m(w)|\le s\) and \(xW(x)\ll e^{-c x}\) for \(x>0\). After \(m>M\) the tail is \(O((s+H)e^{-cMs/H})\). It suffices to keep \(O(1+(H/s)(b+\log(2Ns)))\) terms. A nonzero geometric denominator in (2) or its shift has magnitude at least \(c/s\). Products in the local formula have absolute factors at most \(\ell^v\), and \(3^{\omega(s)}\le s^2\). Polynomially many guard bits suffice for the stated absolute error.

For a uniform denominator in any specified integer shell inside \([c_0H,C_0H]\) of length at least \(c_1H\), with fixed positive constants, generate a uniformly factored integer up to the shell maximum and reject those outside the shell. The acceptance probability is bounded below. Also \(3^{\omega(s)}\le\tau_3(s)\), the number of ordered triples of positive integers of product \(s\), and
\(\sum_{s\le X}\tau_3(s)\le X(1+\log X)^2\) by summing \(X/(ij)\) over \(i,j\le X\). Thus the complete signed numerator sum costs expected polynomial bit work per shell draw, including acquisition of the factorization. Estimating the shell total multiplies the draw by the shell size. \(O(\log N)\) further precision bits suffice for this multiplication. [Kalai, *Generating Random Factored Numbers, Easily*](https://mit6875.github.io/FA23HANDOUTS/adam-kalai-generating-factored-numbers.pdf)

For the quadrature based at \(\tau\), periodicity and absolute summability of jumps give
\[
 \int_0^1 P(u,z)\,du=P(\tau^-,z)+
    \sum_{s\ge1}\sum_{a\bmod s}^{*}\sigma(a/s-\tau)\Delta_{a/s},
\]
using \(0\le a<s\). Integrating from the left limit counts a jump at distance \(x\in[0,1)\) with weight \(1-x\). Subtracting \(1/2\) from every weight preserves the sum because the jumps sum to zero.

In a shell of size \(S\asymp H\) containing \(p\) and excluding \(1\), take \(N=pq\) with odd primes \(p<q<2p\). The contribution of row \(h=p\) is \(A_p\) on \(1/p\le u<1\) and zero on \([0,1/p)\), since every nonzero \(p\)-numerator has phase one. Its only jump in the shell is at \(a/s=1/p\). With \(\tau=0\) the corresponding coefficient in the shell total is \(c_*=(p/H)W(p/H)(1/2-1/p)\). The uniform-denominator estimator, multiplied by \(S\), has label-integrated one-draw variance at least \((S-1)|c_*|^2=\Omega(H)\), by Parseval at this one coordinate. For \(\tau=1/2\) the same jump has weight \(-1/p\), so this coordinate yields only \(O(H/p^2)\) variance. Other coordinates and other estimators require their own analysis. Efficient numerator summation gives access to one denominator's contribution. The work needed to recover the full angular mean from such shell contributions remains open.
