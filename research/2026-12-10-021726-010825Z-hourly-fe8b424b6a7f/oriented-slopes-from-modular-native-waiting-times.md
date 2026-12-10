# Oriented slopes from modular native waiting times

Let \(n\ge3\) be odd, \(B=\varphi(n)\), \(J\ge1\), \(M\asymp n^{3/2}\) even with fixed scale bounds, \(P=4M\), \(N=M^2\), and \(q=JPB\). Fix **any** retained pilot integer \(JN\le U<2JN\). Request one native record at each scale \(r_j=u+jv\), \(0\le j<h\), with written integers \(u,v\) such that all scales are positive. Future waiting paths and paired-success counts are independent conditional on \(U\). At a scale \(r\) the first two modular times are \([W_{K_r}]_R\) and \([W_{K_r+D}]_R\), with \(R=rP\), \(D=1+\operatorname{Bin}(\lfloor r^2U/J\rfloor,B^{-2})\), and each \(W\) the corresponding success time of the same rate-\(1/B\) path. The times are read before applying any deadline. [Native clock and quotas](native-unit-trials-and-finite-pilot-factor-recovery.md#uniform-comparison-for-the-native-trial) · [Joint modular time source](full-modular-waiting-times-on-native-pilot-scales.md)

For a prescribed length \(h\ge1\) there is a decoder with an absolute error constant \(C\) under the fixed scale bounds such that
\[
   \Pr\!\left\{\left\|\widehat\beta-vU/q\right\|_{\mathbb R/\mathbb Z}
                       \le C h^{-3/2}\,\middle|\,U\right\}\ge0.9 .
\]
The estimate has an orientation on the circle. The guarantee includes zero, half turns, and every small-denominator slope. Its statistic is the first complex Fourier coefficient of the measured displacement; it requires neither \(B\) nor an estimate of the intercept. The decoding uses \(O(h\log(2h))\) arithmetic operations, apart from reading and converting the written modular data, with \(O(\log(2h))\) fractional bits. Under the native uniform prior, the expected cost including acquisition is \(h\,\operatorname{poly}(\log(2nJu(1+|v|)h))\): the coefficient rows \((1,\pm j)\) have fourth-root Gram determinant \(O(1+h)\). The statistical assertion holds conditional on the pilot even though this acquisition invoice averages over it. At \(v=0\) output zero directly. [Progression cost](gram-determinant-costs-for-adaptive-native-pilot-scales.md) · [Earlier half-period agreement decoder](estimating-the-slope-of-a-native-pilot-progression.md)

## A complex tone with a common amplitude

Write \(e(x)=\exp(2\pi i x)\), \(X=U/J\), and \(S=W_{K_r+D}-W_{K_r}\). The difference of the two reported residues determines \(Y_r=e(S/R)\) exactly as a root of unity. Set \(T=\lfloor r^2X\rfloor\), \(\omega=2\pi/R\). A positive geometric waiting time has characteristic
\[
     G=\frac{e^{i\omega}}{B-(B-1)e^{i\omega}},\qquad
     \mathbb E(Y_r\mid U)=G\,[1+(G-1)/B^2]^T .
\]
The independent first anchor disappears from this identity. For some absolute \(c>0\), when \(|B\omega|\le c\) the first three absolute moment bounds for the geometric wait give
\[
  \log(1+(G-1)/B^2)=i\omega/B-
        (1-1/(2B)-1/(2B^2))\omega^2+O(B|\omega|^3).
\]
Indeed the first two raw moments are \(B,2B^2-B\), the third is \(O(B^3)\), and expanding the logarithm adds \(\omega^2/(2B^2)\) to the real quadratic term of the characteristic. Also \(|G-1|\le B|\omega|\). Since \(T\asymp R^2\), multiplying the remainder by \(T\) costs \(O(B/R)\); replacing \(T\) by \(r^2X\) in the two displayed terms costs \(O(1/(BR)+R^{-2})\). The real parts of the exact and target exponents are nonpositive. On the segment between them exponentiation increases their distance by at most a factor one. For larger \(|B\omega|\) the trivial absolute error two is \(O(B/R)\). It follows that
\[
 \mathbb E(Y_{r_j}\mid U)=A\,e(\alpha+j\beta)+O(B/(r_jP)),\qquad
 \alpha=uU/q,\quad\beta=vU/q,\quad
 A=\exp\!\left[-\frac{4\pi^2 X}{P^2}
                  \left(1-\frac1{2B}-\frac1{2B^2}\right)\right].
\]
In particular \(e^{-\pi^2/2}\le A\le1\). Keeping the finite-\(B\) quadratic term puts its entire effect into a common positive amplitude, independently of \(h\). Every block of \(a\) scales has total inverse scale at most \(1+\log a\), since they are distinct positive integers. Thus the bias of *any* normalized block transform at any frequency is at most \(C_1(B/P)(1+\log a)/a\), including a block ending at scale one in a decreasing progression. The ratio \(B/P\) is uniformly bounded. [Geometric and paired-success characteristic expansion](estimating-the-slope-of-a-native-pilot-progression.md#one-waveform-for-all-native-scales)

## Two independent stages

Take \(m=\lfloor h/4\rfloor\) and first suppose it is sufficiently large. Use only indices \(0,\ldots,4m-1\). On the first \(a=2m\) complex scores compute \(a^{-1}\sum_{j<a}Y_{r_j}e(-jb)\) on a power-of-two grid with size in \([64h,128h)\), by zero-padding and a discrete Fourier transform. Select a grid point \(b\) of greatest computed magnitude. The normalized pure-tone transform is \(A e(\alpha)D_a(\beta-b)\), where \(D_a(x)=a^{-1}\sum_{j=0}^{a-1} e(jx)\). At the nearest grid point its magnitude is at least \(0.99A\), for instance by rotating the phases to their midpoint. At \(\|\beta-b\|\ge0.8/a\) the bound \(|D_a(x)|\le1/(2a\|x\|)\) gives at most \(0.625A\). The uniform mean error above is \(o(1)\). By Hoeffding's inequality for real and imaginary parts, a union bound makes the maximum random fluctuation less than \(0.05e^{-\pi^2/2}\) with probability \(1-O(h e^{-c_2h})\), uniformly in the pilot. This locates \(\beta\) within \(0.8/a\) of \(b\) for all sufficiently large \(h\).

Hold \(b\) fixed and let \(Z_i\) be the averages of \(Y_{r_j} e(-jb)\) on the two disjoint index intervals \([2m,3m)\) and \([3m,4m)\), respectively. Conditional on the pilot and the first \(2m\) scores, all the new scores are independent. On the successful coarse event write \(\delta\) for the signed circle representative of \(\beta-b\), so \(|m\delta|<0.4\). At the starting indices \(j_1=2m,j_2=3m\), the pure-tone averages are
\[
            z_i=A e(\alpha+j_i\delta)D_m(\delta),\qquad
             z_2/z_1=e(m\delta),\qquad |z_i|>0.75A .
\]
The modulus bound follows from \(\sin(0.4\pi)/(0.4\pi)>0.75\). The mean errors are \(O((1+\log m)/m)=O(m^{-1/2})\). At this one selected frequency, concentration gives \(|Z_i-z_i|\le C_3/\sqrt m\) simultaneously with conditional probability at least \(0.98\), for an absolute \(C_3\) under the scale bounds. This step involves no union over frequencies. Take the principal argument in turns of \(Z_2\overline{Z_1}\), divide by \(m\), and add \(b\) on the circle. The argument error is \(O(m^{-1/2})\), and the true argument has a \(0.1\)-turn margin from the cut. This proves the claimed \(O(h^{-3/2})\) bound and success probability.

Implement the transforms and argument with absolute errors \(O(h^{-2})\), returning a fixed answer if a refinement magnitude falls below \(0.3e^{-\pi^2/2}\). A bounded-precision convention at the argument cut is sufficient. Both exceptional rules are inactive on the good event for large \(h\). The normalized Fourier transform has logarithmic depth and polynomially bounded intermediate magnitudes, so \(O(\log(2h))\) precision and guard bits suffice. Compute the input circle phase by reducing the integer displacement modulo its written \(R\) before taking the ratio. For the finite initial range of \(h\), increase \(C\) to cover the entire circle. Both transforms retain the complex phase with its original sign.

## A single dithered displacement bit

The same decoder works with a bounded randomized score per record. For even \(R\) put \(f_R(t)=1\) on the first half of the integer residues and \(-1\) on the second. Draw a fresh public dither \(H\) uniformly modulo \(R\), independently at every scale and independently of the physical paths. Its first discrete Fourier coefficient is
\[
             c_R=\frac1R\sum_{x<R,\ x\ge0}f_R(x)e(-x/R)
                      =\frac4{R(1-e(-1/R))},\qquad |c_R|\ge2/\pi .
\]
Reading the one sign \(f_R(S+H)\) and keeping \(H\) gives the score \(f_R(S+H)e(-H/R)/c_R\). Its conditional mean given \(S\) is exactly \(e(S/R)\), by translation of the finite sum. Its modulus is at most \(\pi/2\). For stable computation one can use \(c_R=2e^{i\pi/R}/(iR\sin(\pi/R))\), evaluating the ratio \(\sin x/x\) at \(x=\pi/R\).

Alternatively record the two endpoint signs \(f_R(W_{K_r})\) and \(f_R(W_{K_r+D}+H)\). Multiply their product by \(e(-H/R)/|c_R|^2\). After averaging the dither the conditional score at the first residue \(x\) and displacement \(S\) becomes \(f_R(x)e(x/R)e(S/R)/\overline{c_R}\). The first residue is independent of \(S\) given the pilot. Its total variation distance from uniform is \(O(1/R)\) by the native anchor estimate, and the uniform mean of \(f_R(x)e(x/R)\) is \(\overline{c_R}\). The mean score is therefore the raw displacement characteristic up to \(O(1/R)\). If the endpoint reports are also censored at their native deadlines, assigning any bounded score convention on a deadline miss adds only \(O(1/R)\) by the same estimate. These errors are absorbed by \(O(B/R)\), and the scores are uniformly bounded, as required in both concentration arguments. The dithered reports are postprocessings of the acquired modular times with fresh public randomness. The probability statement includes that randomness. [Anchor coupling and deadline bounds](estimating-the-slope-of-a-native-pilot-progression.md#one-waveform-for-all-native-scales)
