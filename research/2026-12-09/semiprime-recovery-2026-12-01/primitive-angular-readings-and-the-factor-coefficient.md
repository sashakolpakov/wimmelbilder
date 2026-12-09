# Primitive angular readings and the factor coefficient

For a balanced semiprime \(N=pq,\ p<q<2p\), a primitive-numerator Fourier sum gives a bounded ideal signal. Its coefficients at \(p\) and \(q\) are bounded below by absolute positive constants. Each coefficient at an index coprime to \(N\) is \(O(N^{-1/2})\). We can evaluate the underlying angular reading at every rational angle of small denominator and integrate it against a localized exponential density. Recovering the uniform angular integral in classical \(L_N[1/4,O(1)]\) time remains open.

## The signal

Use \(H=\lceil\sqrt N\rceil,\ J=N/H,\ e(v)=\exp(2\pi i v)\), and \(W(x)=(x^{-1/2}+x^{1/2})\exp[-\pi(x+x^{-1})]\) for \(x>0\). For \(0\le u<1\), let \(n_h=\lfloor hu\rfloor\) and set
\[
 P_H(u,z)=\sum_{h\ge1}\frac{h}{H}W(h/H)e(hz+n_hN/h)
                \mathbf1_{\gcd(n_h,h)=1}.
\]
This function is periodic in \(u\), since incrementing \(n_h\) by \(h\) preserves the gate and phase. For the uniform angular mean,
\[
 C_H(z)=\int_0^1 P_H(u,z)\,du
       =\frac1H\sum_{h\ge1} W(h/H)c_h(N)e(hz),\qquad
 c_h(N)=\sum_{d\mid(h,N)} d\mu(h/d).
 \tag{1}
\]
Indeed \(n_h\) is uniform on \(0,\dots,h-1\) in each row. The sum over the primitive numerators is Ramanujan's sum; its divisor formula also follows by inserting \(\sum_{r\mid(n_h,h)}\mu(r)\). The weight is absolutely summable before and after angular integration. [Ramanujan's sum and divisor formula](https://dlmf.nist.gov/27.10.E5)

At \(h=p\) the coefficient is \((p-1)W(p/H)/H\), and likewise at \(q\). Both are bounded below by an absolute positive constant for the stated ratios. At \((h,N)=1\), it is \(\mu(h)W(h/H)/H\). Other multiples of \(p\) or \(q\) can also carry significant coefficients. The uniform bound \(\|C_H\|_\infty\le C\tau(N)\) follows by expanding (1) and using \(\sup_{v>0}v\sum_{j\ge1}W(jv)<\infty\). For \(v\le1\) this follows by an integral comparison with the bounded variation of \(W\); for \(v>1\) use exponential decay. Here \(\tau(N)=4\). Amplification arises from summing the numerators *before* normalizing: every primitive phase in the \(p\)-row is one, while for a prime \(h\nmid N\) these phases sum to \(-1\). Earlier labeled divisor readings already used Ramanujan sums in complete numerator sets. [Earlier numerator-set calculation](major-arc-cancellation-for-a-labeled-divisor-series.md)

## Evaluation at a rational angular node

Take a reduced \(a/s\in[0,1)\), allowing \(0/1\). Put \(r=ah\bmod s\) with \(0\le r<s\). Then \(n_h=(ah-r)/s\), hence
\[
 e(n_hN/h)= e(aN/s)e(-(r/s)N/h).
\]
For \(r>0\), \(\gcd(h,n_h)\mid r\), and the gate depends only on \(h\bmod sr\): adding \(sr\) to \(h\) increases \(n_h\) by \(ar\). For \(r=0\), \(h=js,\ n_h=ja\); only \(h=s\) passes. No factorization of a candidate row is needed. Enumerate the residue classes in each of these small periods and express each admitted class by a finite Fourier sum of linear \(h\)-labels.

The remaining whole-row sums cost polynomial work in \(s,b,\log N\) and the label bit length, at absolute error \(2^{-b}\). The quotient transform with rational power \(-r/s\) is given in the companion proof. Its derivation uses only the real value of the power, so requires no integrality here. Multiplication of its weight by \(h/H\) replaces \(x^{-1/2}+x^{1/2}\) by \(x^{1/2}+x^{3/2}\); differentiating the same elementary transform once more in its linear damping parameter gives both terms. The extra prefactors have polynomial bit length and the same exponential tail. [Elementary quotient transform and precision bound](integer-quotient-phases-and-optimal-signed-filter.md)

## Integration over a localized range of angles

Let \(V\ge1\) be rational and take \(u=(a/s+Y)\bmod1\), where \(Y\) has exponential density \((H/V)\exp(-Hy/V)\) on \(y\ge0\). The expectation of \(P_H(u,z)\) under this law is deterministically evaluable to \(2^{-b}\) in work polynomial in the **numerical** \(s,V\), in \(b,\log N\) and in the bit lengths of the labels and parameters. Thus this is an integral of a common random angle, not a separate phase choice in each row.

Write \(x=h/H\). From the starting numerator \(n_0=(ah-r)/s\), the increment \(l=\lfloor r/s+hY\rfloor\) has probability
\[
    \exp[-\max(0,l-r/s)/(Vx)]-\exp[-(l+1-r/s)/(Vx)]
       \qquad(l\ge0).
 \tag{2}
\]
Wrapping the angle leaves all row contributions unchanged. The phase becomes \(e(aN/s)e((l-r/s)N/h)\), and the primitive gate divides \(|sl-r|\) in the sense that \(\gcd(h,n_0+l)\mid |sl-r|\). If \(g=|sl-r|>0\), decide the gate on classes modulo \(sg\), by testing \(\gcd(h,n_0+l,g)\) on the classes with the required \(r\). If \(g=0\), then \(l=r=0\) and only \(h=s\) survives.

Put \(L=b+\lceil\log_2(2Ns(1+V))\rceil+10\). Dropping \(l\ge T=\lceil C V L^2\rceil\) contributes total error \(O((1+H)e^{-c\sqrt{(T-1)/V}})\). In fact the row probability beyond the cutoff is at most \(\exp[-(T-1)/(Vx)]\). Half the damping \(\pi x\) in the weight, together with this exponent, gives the stated square-root decay by the arithmetic-geometric mean inequality. The remaining weighted row sum is \(O(1+H)\) by integral comparison. Choose \(C\) large enough for error \(2^{-b-2}\).

Each retained term in (2) adds a nonnegative \(O(L^2)\) real quantity to the inverse-coordinate damping parameter \(\beta\) in the quotient transform. Its imaginary part is now \(-2\pi(l-r/s)J\). To check the mode price, for real part \(B\ge\pi\) one has
\[
 \Re(\sqrt{\alpha_\ell}\sqrt\beta)\gg
       \sqrt{(1+H|\ell-z|)/(1+B+|\Im\beta|)},\quad
 \alpha_\ell=\pi(1+2iH(\ell-z)).
\]
This follows from the angular bound for the two principal square roots, using the distance of \(\arg\beta\) from \(\pm\pi/2\). It gives polynomially many retained modes because \(J/H\le1,\ l=O(VL^2)\). Each arithmetic progression adds only rational linear shifts of \(z\). The number of shifts, the finite classification steps and all guard bits are polynomial in the claimed parameters. The finite sum of these expectations proves the integration result.

Positive mixtures of \(M\) such angular laws, with widths \(V_i\le V_*\), place mass at least \(1-e^{-L'}\) in the union of the one-sided arcs of length \(L'V_*/H\) at their centers, for \(L'>0\). That union has Haar measure at most \(M L'V_*/H\). For \(M,V_*=L_N[1/4,O(1)]\), even taking \(L'=\log N\) leaves a vanishing fraction of the circle on balanced inputs. This comparison of measures does not itself bound their integrals against the particular \(P_H\).

## A paid background and the price of uniform-angle sampling

The \(d=1\) term of (1) is \(H^{-1}\sum_h\mu(h)W(h/H)e(hz)\). It can be estimated to additive error \(\epsilon\) with failure probability at most \(\delta\) in expected \(\operatorname{poly}(\epsilon^{-1},\log(1/\delta),\log N,\operatorname{bits}(z))\) work, uniformly in the specified \(z\). Truncate at \(T'=\lceil C H\log(2/\epsilon)\rceil\) for tail \(O(\epsilon)\), with a suitable constant for \(0<\epsilon<1\). Sample \(h\) uniformly from \(1,\ldots,T'\) with its factorization. The summand multiplied by \(T'/H\) has magnitude \(O(\log(2/\epsilon))\); averaging its real and imaginary parts gives the claim by Hoeffding's inequality with the constants chosen for the total error. This uses the classical expected-polynomial-bit generator for uniform factored integers. It estimates this one term only. [Kalai, Generating Random Factored Numbers, Easily](https://mit6875.github.io/FA23HANDOUTS/adam-kalai-generating-factored-numbers.pdf)

There is also a way to remove the extra multiple frequencies on the ideal signal while retaining small outer label grids. Write \(B_H(z)\) for that \(d=1\) background, and \(A_H=C_H-B_H\). For the balanced semiprime,
\[
 \sum_{s=1}^\infty \frac1s A_{H/s}(s z)
     =\frac1H\sum_{d=p,q,N}d\,W(d/H)e(dz).
\]
Substitute (1), group \(js\) in the term arising from \(h=dj\), and use \(\sum_{j\mid l}\mu(j)=\mathbf1_{l=1}\). The rearrangement is absolute since \(d/H\) is bounded below on these three terms and \(W(x)\) decays exponentially at infinity. The absolute tail over \(s>S\) is \(O(e^{-cS})\), uniformly in \(z\) and the balanced semiprime, by summing \(W(jsd/H)\) first over \(j\ge1\). The single \(d=N\) term is public. Thus for fixed accuracy only a constant number of rescaled uniform means would be needed; background estimation at those scales is already priced. The localized-node computations also extend to each of these scales, with \(J/H\) increased by \(s^2\). This identity does not compute the unknown uniform means.

For independent truly uniform angles, the label-integrated one-draw variance is exactly
\[
 \int_0^1\mathbb E_u|P_H(u,z)-C_H(z)|^2\,dz
 =\sum_{h\ge1}\big[(h/H)W(h/H)\big]^2
   \left\{\frac{\varphi(h)}h-\frac{|c_h(N)|^2}{h^2}\right\}
 =\Theta(H)
\]
for balanced semiprimes. Parseval gives the equality. For the lower bound restrict to \(H\le h\le2H\), where the squared weight is bounded below by an absolute constant. Only \(O(1)\) of these integers are multiples of \(p\) or \(q\). On the others \(|c_h(N)|\le1\), whereas \(\sum_{H\le h\le2H}\varphi(h)/h=H/\zeta(2)+O(\log H)\), by the elementary expansion \(\varphi(h)/h=\sum_{d\mid h}\mu(d)/d\). The upper bound follows by summing the squared weight. Averaging \(M\) independent draws divides this squared error by \(M\). This quantifies the sampling method even with exact angular evaluations. The localized integrals above give a different, priced class of measurements. An affordable recovery of the amplified coefficients from them remains open.
