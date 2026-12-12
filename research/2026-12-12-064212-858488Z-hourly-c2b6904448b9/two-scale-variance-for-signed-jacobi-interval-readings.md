# Two-scale variance for signed Jacobi interval readings

Let \(N\) be an odd composite and \(p\) its least prime divisor. For an integer interval \(I=(A,U]\) with \(0\le A<U<2p\), write \(W=U-A\) and \(I/4=(A/4,U/4]\), with the rational endpoints left as written. For the public numerator \(H=1+Nk\), put
\[
 S_H(I)=\sum_{\substack{r\in I,\ r\ {\rm odd}\\r\ {\rm not\ a\ square}}}
             \left(\frac H r\right),\qquad
 T_H(I)=S_H(I)-2S_H(I/4).
 \tag{1}
\]
The Jacobi symbol takes its ordinary values \(0,\pm1\). Both readings in (1) use the **same** \(H\).

In the complete-period model the expectation of \(T_H(I)\) is exactly the number of distinct prime divisors of \(N\) in \(I\), and its variance is \(O(W)\). For \(W\ge C U^{1/3}\), with a sufficiently large absolute \(C\), the variance is \(\Theta(W)\). On a macroscopic interval \(W\ge\alpha U\) the original \(S_H(I)\) has the same expectation and variance \(\Theta_\alpha(W\log U)\) as \(U\) grows. Uniform sampling of \(0\le k<K\) transfers the mean within \(O(WU/K)\) and the variance within \(O(W^2U^2/K)\). In particular a \(K\) polynomial in \(N\) suffices throughout.

The squarefree-core variance calculation was developed jointly in the research discussion. The paired interval at one quarter of the endpoints was proposed there to cancel the linear term in a count of square multipliers. Splitting the cores according to the window length gives the uniform short-interval result below. An earlier calculation gives the complete-period Euler mean and a diagonal variance lower bound for a different range and a product of independent rows. [Progression aggregates and sampling cost](https://github.com/sashakolpakov/wimmelbilder/blob/29644aeb5a35716f75c2ee02941664cf4bd61400/research/2026-12-09/semiprime-recovery-2026-12-01/progression-jacobi-kernels-and-moments.md)

## Mean and the uncorrected variance

For the complete-period calculation, take \(k\) uniform modulo the product of the odd primes at most \(U\) outside \(N\). At such a prime \(\ell\), \(H\bmod\ell\) is uniform, independently across primes. The local symbol is zero with probability \(1/\ell\). Conditional on being nonzero, its sign is fair. Every prime dividing \(N\) has symbol \(+1\). An odd nonsquare denominator \(r<2p\) sharing a prime with \(N\) must itself be a prime divisor of \(N\). All other terms have mean zero since their squarefree cores have a prime with an independent fair sign. The upper endpoint \(U/4<p\) gives mean zero for the second reading in (1).

For an odd squarefree \(d>1\) coprime to \(N\), write \(\mathcal H_d=\{h\ge1:h\ {\rm odd},\ A<dh^2\le U\}\). Each \(dh^2\) on this list is coprime to \(N\). Distinct \(d\)'s are orthogonal by their signs. Equal cores give the exact formula
\[
 \operatorname{Var}_{\rm full} S_H(I)
    = \sum_d\ \sum_{h,k'\in\mathcal H_d}
           \frac{\varphi(dhk')}{dhk'} .                          \tag{2}
\]
The outside sum in (2) and below has the stated squarefreeness, parity and coprimality restrictions. Thus (2) is \(O(U\log(2U))\). When \(W\ge\alpha U\) and \(d\le c_\alpha U<p\), the sum of \(\varphi(h)/h\) over \(\mathcal H_d\) is \(\gg_\alpha\sqrt{U/d}\) for sufficiently small \(c_\alpha>0\). Indeed \(\varphi(h)/h=\sum_{e\mid h}\mu(e)/e\) has a positive mean on odd integers, with summatory error \(O(1+\log z)\) up to \(z\). The \(h\)-interval here has length at least \((1-\sqrt{1-\alpha})\sqrt{U/d}\).

The summand in (2) is at least \((\varphi(d)/d)(\varphi(h)/h)(\varphi(k')/k')\). Also \(\sum_{1<d\le z,\ d\ {\rm odd\ squarefree}}\varphi(d)/d^2\asymp\log z\). To see this, the multiplicative function \(f(d)=\mathbf1_{d\ {\rm odd}}\mu^2(d)\varphi(d)/d\) has positive mean. Its convolution with \(\mu\) has absolutely summable coefficients with weight \(1/d\), since at each odd prime the nonconstant local terms are \(-1/\ell\) at \(\ell\) and \(-(1-1/\ell)\) at \(\ell^2\). The mean is the positive Euler product \(\tfrac12\prod_{\ell>2}(1-1/\ell)(1+(1-1/\ell)/\ell)\) over primes. Partial summation gives the logarithm. These bounds prove the macroscopic lower bound in (2).

## Cancellation on each squarefree core

Condition on the set \(Z\) of outside odd primes at which \(H\) vanishes. For real \(t\ge0\), let \(C_Z(t)\) count odd \(h\le t\) divisible by no member of \(Z\), and define \(F_Z(t)=C_Z(t)-2C_Z(t/2)\). The random coefficient of the sign at core \(d\) is zero if a prime of \(d\) belongs to \(Z\). Otherwise it is
\[
       b_d= F_Z(\sqrt{U/d})-F_Z(\sqrt{A/d}).                     \tag{3}
\]
Conditional on \(Z\), products of the remaining independent signs at distinct squarefree cores are orthogonal. The conditional mean is the deterministic prime count already found. The variance in (1) is therefore the sum over \(d\) of the expected squared coefficients in (3), with zero coefficients on the excluded cores.

For \(t\ge1\) expand both counts defining \(F_Z(t)\) by inclusion–exclusion on exactly the same finite set \(Z\cap[1,t]\). For each squarefree product \(e\) of that set the odd multiple counts are \(t/(2e)+O(1)\) and \(t/(4e)+O(1)\), including when the latter count is zero. The main terms cancel. Writing \(z_t=|Z\cap[1,t]|\) gives \(|F_Z(t)|\le3\cdot2^{z_t}\). Independence and the prime product estimate now give
\[
   \mathbb E[4^{z_t}]
       =\prod_{\substack{2<\ell\le t\\ \ell\ {\rm prime},\ \ell\nmid N}}
                       (1+3/\ell)
       \ll (1+\log t)^3 .
\]
For \(0\le t<1\) the count is zero. The estimate follows from \(1+3/\ell\le(1-1/\ell)^{-3}\) and Mertens' product theorem. [Mertens' third theorem](https://wiki.math.ntnu.no/_media/ma3150/2019v/chebyshev_mertens.pdf#page=2)

It follows that \(\mathbb E b_d^2\ll (1+\log(U/d))^3\) for \(d\le U\), also when a coefficient is set to zero. Summing this over all \(d\le U\) costs \(O(U)\), by comparison with the integral. This proves the claim when \(W\ge U/2\).

For \(W<U/2\), let \(D=W^2/U\). If \(d>D\), the number of \(h\)'s from \(I\) or \(I/4\) at this core is \(O(1+W/\sqrt{Ud})=O(1)\), by taking square roots of the endpoints. The square of each coefficient is then bounded by a constant times that number. The total number of incidences across both intervals is \(O(W)\), since each integer denominator has a unique squarefree core. For \(d\le D\), when \(D\ge1\), integration gives
\[
   \sum_{d\le D}(1+\log(U/d))^3
      \ll D(1+\log(U/D))^3\ll W .
\]
The last inequality uses boundedness of \(v(1+2\log(1/v))^3\) for \(0<v=W/U\le1\). When \(D<1\) every core belongs to the preceding bounded-count case. This proves \(O(W)\) at every width.

## A matching range for the lower bound

Use the top part \(I\cap(U/2,U]\), containing at least \(W/2\) integers up to rounding. For any odd squarefree composite \(d\) there, its only possible multiplier in \(I\) is \(h=1\) and it contributes nothing in \(I/4\). Since \(d<2p\) it is coprime to \(N\). Its individual contribution to the variance is \(\varphi(d)/d\).

For completeness, take \(d=3m\) with \(m>1\) squarefree and coprime to 6. The resulting interval for \(m\) has length \(V\gg W\), and \(m\asymp U\) within absolute constants for large \(U\). It contains \(V/3+O(1)\) integers coprime to 6. Among these the number with a square divisor \(\ell^2\) for a prime \(5\le\ell\le U^{1/3}\) is at most \((V/3)\sum_{n\ge5}n^{-2}+O(U^{1/3})\). For larger \(\ell\) write \(m=\ell^2 v\), \(v\le U^{1/3}\). The square-root interval gives \(O(1+V/\sqrt{Uv})\) choices per \(v\), a total of \(O(U^{1/3}+V U^{-1/3})\). Finally, on the integers coprime to 6 the loss \(1-\varphi(m)/m\le\sum_{\ell\mid m,\ \ell\ {\rm prime}}1/\ell\) sums to at most \((V/3)\sum_{n\ge5}n^{-2}+O(\log U)\) by counting multiples in the two residue classes modulo 6. Since \(2\sum_{n\ge5}n^{-2}<1\) and \(\varphi(3m)/(3m)=(2/3)\varphi(m)/m\), this supplies \(\gg W\) total weight once \(W\ge C U^{1/3}\). Finitely small ranges can be excluded by increasing \(C\).

## Finite rows and the factor threshold

For implementation choose \(k\) uniformly from the integers in \([0,K)\). An individual Jacobi term of period at most \(U\) in \(k\) has finite mean within \(2U/K\) of its complete mean. A product of two such terms has period at most \(U^2\). The sum of absolute coefficients in (1) is \(O(W)\), also for \(W=1\). Thus
\[
 |\mathbb E_K T-\mathbb E_{\rm full}T|\ll WU/K,\qquad
 |\operatorname{Var}_K T-\operatorname{Var}_{\rm full}T|
       \ll W^2 U^2/K .                                          \tag{4}
\]
The same inequalities hold for \(S\). Taking \(K\ge C_0 WU^2\) for a sufficiently large constant preserves the upper variance order and makes the mean error at most \(1/8\). Increasing \(C_0\) also preserves the matching lower bound in its stated range. The choice \(K\ge N^3\) suffices for all sufficiently large inputs since \(U<2p\le2\sqrt N\).

Take a dyadic width \(Y\) on the band \(Y<p\le2Y\). Test windows \([s,s+Y-1]\) with \(2\le s\le Y+1\), optionally clipping the permitted *right endpoints* to \(\lfloor\sqrt N\rfloor\). They have \(s\le p\), \(W=Y\), and \(U=s+Y-1\le2Y<2p\). No prime divisor can occur before \(p\), and every later window contains \(p\). Consequently the **exact complete-period expectation** of the two-scale reading is zero for \(s+Y-1<p\) and a positive integer thereafter, including when the window contains several prime divisors. Thresholding the finite expectation at \(1/2\) gives the same bit under (4). This construction covers repeated native prime powers. On the correct band, a bisection of the right endpoints of the windows locates \(p\) from these bits; in the case \(p=Y+1\) all comparisons are positive. If the band is unknown, one may try the finitely many dyadic choices and verify any returned divisor by division. The variance and threshold promises are made only on the correct band.

Independent uniform \(k\)'s yield explicit estimates. A sufficiently large constant times \(W\) paired readings gives a sample mean within \(1/4\) of the finite expectation with probability at least \(3/4\), by Chebyshev. Taking the median of \(O(\log(2/\delta))\) independent group means gives the correct threshold bit with probability \(1-\delta\). Using fresh draws and an inverse-polynomial-in-\(\log N\) error budget covers the \(O(\log N)\) bisection steps by a union bound. In the matching range the literal independent sample mean has mean squared error \(\Theta(W)/n\) about its finite mean for \(n\) paired readings. This measures that estimator's arithmetic variance.

Producing \(k,H\) costs polynomial bit work in \(\log N+\log K\). If exact interval readings are supplied, each sample needs two of them. Explicitly evaluating both sums visits \(O(W)\) denominators and computes ordinary Jacobi symbols in polynomial bit work per denominator. Thus explicit sampling for one constant-confidence bit costs \(O(W^2\operatorname{poly}(\log N+\log K))\) bit operations. The variance reduction alone supplies no fast evaluator of the aggregate and no lower bound on other ways of reading the threshold.

## Finite check

A predeclared numerical check used three windows for each of three semiprimes. In all nine windows both exact means equalled the count of native primes. The paired reading had **larger variance in eight windows** and equal variance in the ninth. On the widest window for each input, the raw and paired variances rounded to 22.17 and 38.50, 236.26 and 425.29, and 948.85 and 1,668.72, respectively. A separate exhaustive check over all 2,145 parameter values for \(N=17\cdot19\) and the inclusive window \([9,17]\) agreed with each exact first, second and mixed moment. The order estimates above describe asymptotic growth and allow the paired variance to be larger at these finite sizes. The protocol, exact fractions and direct sample results accompany this manuscript.
