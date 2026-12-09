# A single factor row at angular frequency \(2N\)

Let \(N=pq\), where \(p<q<2p\) are distinct odd primes and \(3\nmid N\). Put \(T=\sqrt N\), \(H=\lceil T\rceil\), \(e(v)=\exp(2\pi i v)\), and \(A(x)=\sqrt{x}(1+x)e^{-\pi(x+1/x)}\). In the public window
\[
 I=\{h\in\mathbb Z_{>0}:9N<2h^2,\ h^2<9N\},
\]
the only positive-power row with \(1<\gcd(h,N)<N\) at angular frequency \(2N\) is \(3p\). An explicit spatial weight gives that row mass one. The entire remaining mass, including its spatial Fourier transform at a prescribed label, admits an additive \(\epsilon/H\) estimate in expected work polynomial in the input lengths and \(1/\epsilon\). Consequently the weighted mass of the whole window at spatial label zero is accessible. Evaluating its twisted mass with constant absolute accuracy at \(O(\log N)\) selected spatial labels would recover \(p\).

## The row and the window

The unnormalized power at spatial row \(h\) and angular frequency \(2N\) is
\[
 w_{h,2N}=\frac{A(h/H)^2}{4\pi^2N^2}\,c_h(N)^2\sin^2(2\pi N/h),
\]
where \(c_h\) is the Ramanujan sum. The row \(h=3p\) was already a witness for the full \(2N\) law. [Joint angular and spatial Fourier power](joint-angular-and-spatial-fourier-power-sampling.md) · [The public \(2N\) label](a-factor-revealing-nonzero-angular-label.md)

In terms of \(T\), the window is \(3T/\sqrt2<h<3T\). The strict bounds \(T/\sqrt2<p<T<q<\sqrt2\,T\) put \(3p\) inside and \(3q\) outside, even for consecutive primes. If \(h=jp\in I\), then \(3/\sqrt2<j<3\sqrt2\), so \(j=3\) or \(4\). At \(4p\) we have \(c_{4p}(N)=c_4(N)c_p(N)=0\) since \(N\) is odd. At \(3p\) we have \(c_{3p}(N)=-(p-1)\) and \(\sin^2(2\pi q/3)=3/4\). If \(h=jq\in I\), then \(3/2<j<3\), so \(j=2\); the sine at \(2q\) vanishes. Also \(3T<N\) since \(N\ge35\). This proves the claim about every row in the window.

For \(h\in I\) define the positive multiplier
\[
 g_h=\frac{16\pi^2N^2}{3A(h/H)^2(h/3-1)^2},\qquad
 G(z)=\sum_{h\in I}g_hw_{h,2N}e(hz).
\]
The two expressions above give the exact signed identity
\[
 G(z)=e(3pz)+B(z),\qquad
 B(z)=\frac43\sum_{\substack{h\in I\\(h,N)=1}}
       \frac{\mu(h)^2\sin^2(2\pi N/h)}{(h/3-1)^2}e(hz).
\]
Here \(c_h(N)=\mu(h)\) on the indicated coprime rows. In particular \(G(0)=1+B(0)\). In the normalized weighted spatial law conditional on this window and angular label, the probability of row \(3p\) is exactly \(1/(1+B(0))\), and its characteristic function is \(G(z)/G(0)\).

## Estimating the background

Find the integer endpoints of \(I\) by integer square comparisons and write \(K=|I|\). We have \(K\asymp H\), \(K<2H\), and \(h/3-1>H/3\) on \(I\); the latter follows from \(T/\sqrt2-1>(T+1)/3\) for \(N\ge35\). Thus \(0\le B(0)\le24/H\) and \(|B(z)|\le B(0)\).

Generate a uniform factored integer up to \(\max I\), and repeat until it lies in \(I\). This costs boundedly many calls in expectation. For the resulting \(h\), test \(\gcd(h,N)=1\). On failure return zero; otherwise read \(\mu(h)^2\) from the sampled factorization and return \(K\) times its summand in \(B(z)\), including the factor \(4/3\). This samples the full public interval before applying the gcd test, so no density or sampler for the unknown coprime subset is required. [Kalai's uniform factored-integer algorithm](https://mit6875.github.io/FA23HANDOUTS/adam-kalai-generating-factored-numbers.pdf)

The mean of this complex variable is \(B(z)\), and its magnitude is at most \(24/H\). For \(0<\epsilon,\delta<1/2\), take \(O(\epsilon^{-2}\log(2/\delta))\) independent draws and apply Hoeffding's inequality to the real and imaginary coordinates. Reduce the rational phases modulo one exactly and evaluate each scaled sample to absolute error \(\epsilon/(4H)\). The elementary sine and exponential computations then use a number of bits polynomial in \(\log(2N)\), the written length of rational \(z\), and \(\log(2/\epsilon)\). With the absolute constant in the sample count chosen sufficiently large, this estimates \(B(z)\) to absolute error \(\epsilon/H\) with probability at least \(1-\delta\), including the cost of rejected integer proposals. Adding one at \(z=0\) estimates \(G(0)\) with the same guarantee.

For comparison, if \(g\) is applied to the window across **all** angular frequencies, its unnormalized total power is
\[
 \mathcal T_I=\sum_{h\in I}g_h A(h/H)^2\frac{\varphi(h)}{h}
             =\Theta(H^3).
\]
Indeed \(g_h\asymp H^2\), \(A(h/H)\asymp1\), and \(\sum_{h\in I}\varphi(h)/h\asymp H\) by subtracting prefix estimates \(x/\zeta(2)+O(\log(2x))\), obtained by Möbius inversion. The normalized probability of the single angular label in this larger experiment is \(G(0)/\mathcal T_I=\Theta(H^{-3})\). The background estimator attains its accuracy directly in the weighted window.

## Reading a spatial twist

Suppose a procedure supplies \(G(z)\) to complex absolute error \(1/4\) at each requested dyadic \(z\). Estimate \(B(z)\) separately to error at most \(1/8\); subtracting it estimates \(e(3pz)\) with error at most \(3/8\). Start with the known residue \(r=0\) of \(3p\) modulo \(1\). For \(j=1,2,\ldots,\lceil\log_2(3H+1)\rceil\), use \(z=2^{-j}\) and multiply this phase estimate by \(e(-r/2^j)\), where \(r\) is its recovered integer residue modulo \(2^{j-1}\). The exact result is \(+1\) or \(-1\). The sign of the estimated real part decides whether to retain \(r\) or add \(2^{j-1}\). Fixed additional numerical error \(1/8\) still leaves a strict decision margin. At the final step \(2^j>3p\), so division of the resulting integer by three recovers \(p\). Assigning failure budgets across the calls by a union bound gives any prescribed overall confidence.

The same reduction accepts estimates of the normalized characteristic function \(G(z)/G(0)\) to error \(1/32\). Indeed \(1\le G(0)\le 1+24/H\le5\), and \(|G(z)/G(0)|\le1\). Multiplying by an independently computed estimate of \(G(0)\) with error \(1/32\) incurs total error at most \(5/32+(1+1/32)/32<1/4\). These reductions specify the accuracy needed from a twisted-mass procedure. Only \(G(0)\) and the background \(B(z)\) have been evaluated here.
