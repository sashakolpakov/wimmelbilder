# Divisor sums from constant absolute accuracy at integer centers

Let \(N\ge2\), \(L=\operatorname{bitlen}N\), and suppose an evaluator for positive integers \(T\) returns
\[
     H(T)=\sum_{1\le x,y\le T}\frac{x}{1+(xy-T)^2}
\]
with absolute error at most \(2^{-12}\). There is a deterministic polynomial-bit reduction from the exact divisor sum \(\sigma_1(N)\) to \(O(L)\) such readings. Apart from a small-input branch the arguments are within \(O(L)\) integers of \(2N\) or \(4N\). Every query has the same mark, unit pole height, zero offset and square with side equal to its integer input. The errors may have arbitrary signs and dependencies. The reduction uses \(O(L)\) internal precision bits for the numerical coefficients. The time to supply the readings is an additional cost. Recovery of the exact divisor sum gives randomized complete factorization by the Bach–Miller–Shallit algorithm. [Divisor-sum receiver](semiprime-recovery-2026-12-01/one-global-weighted-binary-power-sum-and-factorization.md#recovery-and-its-invoice) · [Earlier real-offset receiver](factor-recovery-from-fixed-height-product-resolvents.md)

## A filter with only odd off-center coefficients

Set \(m=4L+10\). For \(0\le u\le1\) put
\[
 w(u)=\sum_{j=m}^{3m}\binom{4m}{j}u^j(1-u)^{4m-j},
 \qquad c=\int_0^1w(u)\,du=\frac{2m+1}{4m+1}.
\]
The integral of each binomial term is \(1/(4m+1)\), by integration by parts. The binomial theorem and symmetry give \(0\le w\le1\) and \(w(1-u)=w(u)\). Define the real even trigonometric polynomial
\[
       P(\theta)=\frac2c\int_0^{(1-\cos\theta)/2} w(u)\,du
              =\sum_{|j|\le4m+1}p_j e^{ij\theta}.
\]
Its value is in \([0,2]\), \(|P'|\le2\), and its zero at the origin has order at least \(2m+2\). The symmetry identity \(P(\theta)+P(\theta+\pi)=2\) gives \(p_0=1\) and \(p_j=0\) for every nonzero even \(j\).

For every odd \(u>0\), \(\sigma_1(2u)=3\sigma_1(u)\). For every \(N\), including even \(N\),
\[
                  3\sigma_1(2N)-\sigma_1(4N)=2\sigma_1(N).
\]
Both identities follow by separating the odd part and using \(\sigma_1(2^e)=2^{e+1}-1\). Thus whenever all displayed indices are positive,
\[
   3\sum_j p_j\,\sigma_1(2N-j)
      -\sum_j p_j\,\sigma_1(4N-2j)=2\sigma_1(N).                 \tag{1}
\]
Each noncentral index with nonzero coefficient has \(2N-j\) odd, so its two contributions cancel exactly.

## Recovering each filtered sum from nearby Cauchy readings

Use the Fourier convention \(\widehat v(\theta)=\sum_j v_j e^{ij\theta}\). For \(\kappa_j=1/(1+j^2)\),
\[
    \widehat\kappa(\theta)=\frac{\pi\cosh(\pi-|\theta|)}{\sinh\pi},
                          \qquad -\pi\le\theta\le\pi.
\]
One can check every coefficient by integrating \(\cosh(\pi-\theta)\cos(j\theta)\) on \([0,\pi]\). For \(q=1,2\), let \(F_q(\theta)=P(q\theta)/\widehat\kappa(\theta)\) and denote its Fourier coefficients by \(f_{q,j}\). Convolution by \(f_q\) after convolution by \(\kappa\) has symbol \(P(q\theta)\), exactly the filter on the first or second sum in (1).

These inverse filters have uniformly bounded norms. On the real circle the reciprocal \(g=1/\widehat\kappa\) and its one-sided first derivatives have magnitude below four. Therefore \(\|F_q\|_\infty\le8\) and \(\|F_q'\|_\infty\le24\) wherever the derivative is taken. Parseval and Cauchy–Schwarz give
\[
      \sum_j |f_{q,j}|
       \le \left(\sum_{j\in\mathbb Z}(1+j^2)^{-1}\right)^{1/2}
           (8^2+24^2)^{1/2}<51 .
\]
Here the sum in the first factor is \(\pi\coth\pi<4\).

For a finite stencil, put \(R=8192(m+1)\). On either analytic branch of \(g\), disks of radius \(1/8\) centered in the corresponding real half-interval have \(|g|<4\), since \(|\cosh(a+ib)|\ge|\cos b|\). In these disks \(u=(1-\cos(q\theta))/2\) satisfies \(|u|+|1-u|=\cosh(q\Im\theta)<1.04\). This upper bound persists on the straight segment from \(0\) to \(u\), by convexity. Integrating the binomial formula along that segment bounds \(|P(q\theta)|\le5\cdot2^m\). Cauchy's estimate bounds the \((m+1)\)st derivative of each branch of \(F_q\) by \(20\cdot2^m 8^{m+1}(m+1)!\). At zero the two branches agree through order \(m\) because \(P(q\theta)\) vanishes there to order \(2m+2\). At \(\pm\pi\) the periodic branches agree analytically. Integrating by parts \(m+1\) times and summing the powers of \(|j|^{-1}\) gives
\[
       \sum_{|j|>R}|f_{q,j}|
       \le 256\left(\frac{512(m+1)}{R}\right)^m
       =256\,16^{-m}.                                          \tag{2}
\]
For example the direct derivative bound gives \(640[16(m+1)/R]^m\), which implies (2) for \(m\ge1\).

Sample \(F_q\) at the \(2R+1\) equally spaced angles and take the discrete Fourier transform normalized by \(1/(2R+1)\). For each \(|j|\le R\) the exact result is the sum of \(f_{q,j+\ell(2R+1)}\) over \(\ell\in\mathbb Z\). The absolute sum of these finite coefficients is below 51. Extending them by zero incurs total coefficient error at most twice (2). Rounding the coefficients to absolute accuracy \(2^{-p}\) each adds at most \((2R+1)2^{-p}\) to that error. The nodes, elementary functions and binomial polynomials can be evaluated in polynomial bit work in \(m,p,\log R\). For instance, the integrated polynomial has rational coefficients with \(O(m+\log((4m+1)!))\) height bits under a common denominator and admits \(O(m)\) guard bits for absolute evaluation on the real unit interval by its binomial form. Ordinary finite DFT summation suffices. The filters are real and even, so rounded real coefficients suffice.

## Converting the native squares and rounding

If \(N\le 2^{18}(R+1)\), direct divisor tests for integers up to \(N\) cost polynomial work in \(L\) on this branch. Otherwise, for each \(C\in\{2N,4N\}\), choose \(B=C+R\). Let \(a_n=\sum_{xy=n,\ x,y\le B}x\) on positive operands and zero elsewhere. Its total mass is at most \(B^3\le125N^3\). It equals \(\sigma_1(n)\) for \(1\le n\le B\), covering every index in the corresponding sum in (1). We need \(V(T)=(\kappa*a)_T\) at \(T=C-j\), \(|j|\le R\), all for this same square. Query \(H(T)\) once per center. It is missing the strips from \(T\) to \(B\). Add the exact contribution of their two unit-axis segments,
\[
                   \sum_{n=T+1}^B\frac{n+1}{1+(n-T)^2}.
\]
It has polynomial bit cost since \(D=B-T\le2R\). The remaining strip mass is at most \(4D/T\). For \(x>T,\,y\ge2\), use \(xy-T\ge x(y-1)\) and \(\sum_{y\ge2}(y-1)^{-2}<2\), giving at most \(2/T\) per new \(x\). For \(y>T,\,2\le x\le T\), use \(xy-T\ge y(x-1)\) and \(\sum_{2\le x\le T}x/(x-1)^2\le2T\), giving at most \(2/T\) per new \(y\). Our large-input branch has \(4D/T<2^{-12}\). Hence each assembled value differs from \(V(T)\) by less than \(2^{-11}\).

Use the \(q=1\) stencil at \(2N\) and \(q=2\) at \(4N\). Choose \(p\) so that \((2R+1)2^{-p}(125N^3+1)<1/256\), requiring \(O(L)\) bits. The DFT aliasing error per sum is at most \(512\,16^{-m}\cdot125N^3<1/256\). Each exact finite stencil amplifies the assembled value errors by less than 51. Including coefficient rounding, the total error in (1) is less than
\[
         4\left(51\cdot2^{-11}+1/256+1/256\right)<1/2.
\]
Rounding gives \(2\sigma_1(N)\) exactly. A relative-accuracy source must pay for the corresponding absolute error at the size of its returned value. The result above asks directly for twelve absolute fractional bits and permits \(O(L)\) integer bits in a reading. It does not furnish an evaluator at the proposed subexponential runtime. A complete evaluation at numerical cube-root cost is available from the [weighted hyperbola algorithm](cube-root-evaluation-of-the-fixed-height-product-resolvent.md).
