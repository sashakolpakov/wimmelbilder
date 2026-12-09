# Counting prime bases from Poisson-marked zero differences

Fix \(n\ge2\) and \(L=\lceil\log_2(2n)\rceil\). A uniform constrained triple \((x,y_1,y_2)\bmod n\) satisfies \(((x-1)y_i)^L=0\bmod n\) for each \(i\). Form \(w_i=x+y_i\bmod n\), let \(d=w_2-w_1\bmod n\), and weight the full pair by the single centered Poisson kernel
\[
 P_r(d/n)=\frac{1-r^2}{(1-r)^2+4r\sin^2(\pi d/n)},\qquad 0\le r<1.
\]
The observation is the single bit \(\mathbf1_{d=0}\) of a fresh normalized draw. The menu size, replication count and kernel power all equal one. For arbitrary \(n\), its number \(\omega(n)\) of distinct prime divisors can be recovered with probability at least \(0.99\) using polynomial bit work and \(O(\log(2L))\) such bits. All queries use the original modulus. A second version uses polynomially many bits from one hidden, uniform mixture of rational widths. The baseline construction gives the reverse sampling direction with \(\omega(n)\) supplied. [Full-grid Poisson sampler with a supplied count](centered-poisson-marks-of-shared-coordinate-projections.md#including-zero-with-a-supplied-prime-count)

## Zero odds on the original modulus

Write \(v_p=1-1/p\), \(v_S=\prod_{p\mid S}v_p\) for squarefree \(S\mid n\), and \(Q_M(r)=\sum_{a=1}^{M-1}P_r(a/M)\), with \(Q_1=0\). At a supplied difference the relative weight after summing the first word is \(\prod_{p\mid(n,d)}(1+v_p)\). Indeed the common-coordinate pair has one extra local preimage when its entries agree modulo \(p\) outside the menu \(\{1\}\). Lifting the entries contributes the same higher-digit multiplicity. Put \(q_S=Q_{n/S}/Q_n\), the punctured base probability that \(S\mid d\). Then the odds of observing one are
\[
 \mathcal O(r)=\frac{P_r(0)}{Q_n(r)}
       \frac{Z_1}{Z_*},\qquad Z_1=\prod_{p\mid n}(1+v_p),\qquad
 Z_*=\sum_{S\mid\operatorname{rad}(n)}v_S q_S .
\]
On either signed half of the punctured grid the kernel decreases with distance from zero. Each multiple of \(S\) ends a full block of \(S\) sites of at least its mass, so \(S q_S\le1\), including the even midpoint on just one half. Also \(q_1=1\). [Positive divisor expansion and grid sum](centered-poisson-marks-of-shared-coordinate-projections.md#the-divisor-and-difference-in-one-rejection-step)

Find all prime bases \(p\le Y=100L^4\) dividing \(n\) by trial division, and remove their full powers to obtain the rough cofactor \(m\). If \(m=1\), the count is already known. Otherwise put \(h=\omega(m)\) and \(U=\lfloor(\log_2 m)/3\rfloor\), so \(1\le h\le U\) since every remaining prime exceeds eight. Define \(Z_{1s}\) by restricting the product \(Z_1\) to found primes, and \(Z_s(r)\) by restricting the sum \(Z_*\) to their squarefree products. Its \(q_S\) are still computed on the **original grid**. Write \(Z_{0s}, Z_{0r}\) for the products of \(1+v_p/p\) on the found and rough primes respectively. Then
\[
 1\le Z_s\le Z_*,\qquad
 Z_*-Z_s\le Z_{0s}(Z_{0r}-1),\qquad
 \frac{Z_1}{Z_{1s}2^h}=\prod_{p\mid m}\left(1-\frac1{2p}\right).
\]
The second bound sums \(v_S/S\) over terms with a rough base. We have \(Z_{0s}\le1+L\) by \(p_i\ge i+1\) for the ordered bases, and \(Z_{0r}\le e^{L/Y}\). Since \(\log(1-1/(2p))\ge-1/p\), these inequalities give, uniformly in \(r\),
\[
 A(r)=\frac{P_r(0)Z_{1s}}{Q_n(r)Z_s(r)},\qquad
 e^{-0.006}\le\frac{\mathcal O(r)}{2^h A(r)}\le1 .
\]
Indeed the loss in the logarithm is at most \(L/Y+(1+L)(e^{L/Y}-1)<0.006\) for \(L\ge2\). If the observation can instead be requested on the residual modulus, stripping only \(p\le100L\) suffices for a constant-gap reader there, since \(Z_1/2^h\ge e^{-0.01}\) and \(1\le Z_*\le Z_{0r}\le e^{0.01}\). The remaining argument uses only the original modulus.

## Calibrating the rational widths

Let \(c=3/4\). We can construct rational \(r_t\) for every \(0\le t\le U\) such that, simultaneously with probability at least \(0.999\),
\[
       e^{-0.02}c\,2^{h-t}\le\mathcal O(r_t)\le e^{0.02}c\,2^{h-t}.       \tag{1}
\]
Calibration uses public arithmetic and coins, with no observations. The reciprocal of \(A(r)\) is a positive sum over \(d\ne0\) of \(P_r(d/n)/P_r(0)\) times \(\prod_{p\ \mathrm{found},\,p\mid d}(1+v_p)/Z_{1s}\). Each ratio is \((1+4r\sin^2(\pi d/n)/(1-r)^2)^{-1}\) and decreases with \(r\). Its absolute logarithmic derivative is at most \(4/(1-r^2)\), attained at \(\sin^2=1\). This proves monotonicity of \(A\) and bounds its log derivative by \(4/(1-r)\).

Use the grid \(r_i=1-(999/1000)^i\), starting at \(i=0\) and ending at the first \(i\) with \(1-r_i\le n^{-2}\). It has \(O(L)\) entries of \(O(L)\) bits and consecutive \(\log A\) values differ by less than \(0.0041\). At the left endpoint \(A(0)\le n/[m(n-1)]\le2/m\), since \(Z_{1s}\le n/m\) and \(Z_s\ge1\). This is strictly below \(e^{-0.001}c\,2^{-U}\) for \(m>Y\). At the right endpoint the found-prime weight divided by \(Z_{1s}\) is at most one. If \(1\le d\le n/2\), the bound \(\sin(\pi d/n)\ge2d/n\) gives \(P_r(d/n)/P_r(0)\le 1/(12 n^2d^2)\) at \(r\ge1-n^{-2}\). Summing both halves gives \(A(r)\ge3n^2\).

Estimate every \(A(r_i)\) to log error at most \(0.001\), jointly with probability \(0.999\), as follows. Draw a squarefree product \(S\) of found primes under probabilities \(v_S/(S Z_{0s})\), by independent inclusion with probability \(v_p/(p+v_p)\). The bounded variable \(S Q_{n/S}/Q_n\) has mean \(Z_s/Z_{0s}\ge1/(1+L)\). Bounded-variable concentration with \(O((1+L)^2\log(2L))\) draws gives absolute error \(10^{-4}/(1+L)\) at every grid point, increasing the absolute constant for a union bound. Compute each bounded variable to another \(10^{-4}/(1+L)\) and clip the sample mean to \([1/(1+L),1]\) before inversion. This keeps every computation finite and preserves the error bound. Indeed
\[
 Q_M=M(1+r^M)/(1-r^M)-(1+r)/(1-r),\qquad
 Q_M\ge (M-1)(1-r)/(1+r)
\]
for \(M\ge2\), by summing the kernel's Fourier series on the grid and using its pointwise minimum. Use \(Q_1=0\) exactly. Every grid width has \(1-r\ge(999/1000)n^{-2}\). Binary powering, these denominator guards, and \(S\le n\) give polynomial bit cost for the variables and for the remaining factor \(P_r(0)Z_{1s}/Q_n\), with ample precision for the claimed log error. The products over found primes have polynomial bit height. For a hard bit budget let \(N_0\) bound the total number of reference inclusion coins in calibration. Round each rational coin probability to within \(10^{-5}/(1+N_0)\) on a dyadic grid. Coupling all these coins costs at most \(10^{-5}\) in failure probability, which fits the stated calibration confidence by increasing the concentration constant.

For each \(t\), select the first grid point with estimated \(A\ge c2^{-t}\). If calibration fails to cross, return an arbitrary count as a failed trial. On the good event the endpoint margins give both a predecessor and a crossing. There \(e^{-0.001}c2^{-t}\le A\le e^{0.0051}c2^{-t}\), giving (1).

## Reading the count

Write \(s(x)=x/(1+x)\). On the good calibration event, if \(h\le t\) the probability of a one is at most \(s(e^{0.02}c)<0.44\). If \(h>t\) it is at least \(s(2e^{-0.02}c)>0.59\). A constant-gap probability comparator at each queried width therefore decides \(h>t\). Ordinary independent sampled bits suffice as well.

Use binary search on \(0,\ldots,U\), with a fixed odd-sized majority of fresh bits at each cut. A fixed absolute majority size gives overall failure below \(0.005\) even when the number of cuts grows. To see this, consider the path with the correct comparisons, whose cuts \(t\) are all distinct. For the at most thirteen cuts with \(|h-t|\le6\), the uniform gap from \(1/2\) bounds the majority error by \(\exp(-\gamma N)\) for some absolute \(\gamma>0\) at majority size \(N\). For \(d=|h-t|>6\), (1) bounds the raw wrong-bit probability by \(2\cdot 2^{-d}\), whether the wrong bit is zero or one. The majority error is at most \((2\sqrt{2\cdot2^{-d}})^N\) by summing the binomial tail. There are at most two cuts at each distance. The sum of these bounds over \(d>6\) decreases geometrically and can be made less than \(0.002\), while the sum for the near cuts can be made less than \(0.003\). The first incorrect comparison must be on the correct path. This proves the claimed \(O(\log(2L))\) bit calls at constant overall confidence. Add the number of found bases to the recovered \(h\).

One may also choose \(t\) uniformly from \(0,\ldots,U\) before each normalized draw and discard its label. Use the same calibrated widths across draws. Given only independent zero bits from this mixture, compare their empirical mean with the public list
\[
 F_i=\frac1{U+1}\sum_{t=0}^{U}s(c2^{i-t}),\qquad 0\le i\le U .
\]
Successive entries satisfy \((U+1)(F_{i+1}-F_i)=s(c2^{i+1})-s(c2^{i-U})\ge s(2c)-s(c/2)>0.32\) for \(i<U\). On (1) the true mixture mean differs from \(F_h\) by at most \(0.082/(U+1)\). Indeed the derivative of \(s(x)\) in \(\log x\) is \(x/(1+x)^2\le\min(x,1/x)\), and \(\sum_{t=0}^U \min(c2^{h-t},(c2^{h-t})^{-1})\le4\) by two geometric sums. Changing each log odds by at most \(0.02\) therefore contributes a total at most \(4(0.02)e^{0.02}<0.082\). Estimate the mean to \(0.04/(U+1)\) using \(O((U+1)^2)\) bits with failure probability at most \(0.005\). Rounding to the nearest list entry identifies \(h\). The finite sums can be evaluated exactly with polynomial bit lengths. This hidden-width result uses a uniform mixture of the individually normalized experiments.

The readout gives the number of distinct prime bases. Recovery of their values would require a further argument. The original-modulus calibration and hidden-width question arose in discussion with ROOT.
