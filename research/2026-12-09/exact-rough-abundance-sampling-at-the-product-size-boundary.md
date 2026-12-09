# Exact sampling of rough abundant integers near the size of the prime product

Let \(F=\sigma\) or \(F=\psi\), where \(\psi(n)=n\prod_{p\mid n}(1+1/p)\), and put \(I(n)=F(n)/n\). Fix \(\lambda_0>0\) and \(C_0>1\). Given positive integers \(X,R\), write \(y=R^2\), \(\ell=\log y\), and suppose
\[
 y+\lambda_0 y/\ell^2\ \le\ \log X\ \le\ C_0 y .
\]
For all sufficiently large \(y\), the algorithm below samples exactly uniformly from
\[
 {\cal A}=\{n\in[X,2X)\cap\mathbb Z:\ P^-(n)\ge R,\ F(n)>2n\}.
\]
It returns the full factorization of its sample in expected time polynomial in \(\log X\). Its trial success rate also gives a randomized relative approximation to \(\#{\cal A}\). The constants may depend on \(\lambda_0,C_0\). All logarithms are natural, and \(R\) is fixed throughout the interval.

The first parameter weights a small-prime product by its abundancy. The second controls its size. When the first parameter alone leaves enough room for a prime completion, the algorithm uses that simpler case. The local increments and factored completion also occur in the [fixed-cutoff sampler](exact-sampling-of-rough-abundant-integers.md).

## Finite local laws

Put \(L=\operatorname{bitlen}(2X)\), \(Y=L^3\), and sieve \(R\le p\le Y\). Write \(J_p=\lfloor\log_p(2X)\rfloor\), \(a_{pj}=\log I(p^j)\) for \(0\le j\le J_p\), and \(a_p=a_{p1}=\log(1+1/p)\). For real \(s,t\), independently choose exponents \(j_p\) with local weights
\[
 \exp(s a_{pj})p^{-tj},\qquad Z_h(s,t)=\prod_p\sum_{j=0}^{J_p}\exp(s a_{pj})p^{-tj}.
\]
Define \(D=\prod p^{j_p}\), \(A=\sum_p a_{p j_p}\), \(B=\log D\), and \(H=B-y\ell A\). On any fixed range \(1\le t\le T\), let \(n_0=y/\ell^2\). This is the scale of the prime count in a transition interval of length \(y/\ell\).

Take \(|s-ty\ell|\le y\). In the law restricted to \(j=0,1\), the inclusion probability is \(q_p=(1+\exp[-s a_p+t\log p])^{-1}\). Write \(v=(p-y)\ell/y\). On \([y/2,2y]\) the derivative of \(s\log(1+1/p)-t\log p\) with respect to \(p\) is between two negative constant multiples of \(\ell/y\). The exponent \(s a_p-t\log p\) is bounded at \(p=y\). Thus \(|q_p-\mathbf1_{p\le y}|\ll_T e^{-c|v|}\). At \(s=ty\ell+o(y)\) the exponent for bounded \(v\) is \(-tv+o(1)\), uniformly in \(t\). A fixed interval of \(v\) contains \((\text{length}+o(1))n_0\) primes. Every unit \(v\)-bin on \([y/2,2y]\) contains \(O(n_0)\) primes. Both follow from the prime number theorem by differencing \(\operatorname{Li}\) with error \(O_k(y/\ell^k)\), \(k>3\). By partial summation, for every fixed \(k\),
\[
 \sum_{R\le p\le y}a_p=\log2+O_k(\ell^{-k}),\qquad
 \sum_{R\le p\le y}\log p=y+O_k(y/\ell^k).
\]
Here \(\int_{\sqrt y}^y dx/(x\log x)=\log2\) and replacing \(1/p\) by \(a_p\) costs \(O(1/\sqrt y)\). [Johnston and Yang, quantitative prime number theorem](https://arxiv.org/abs/2204.01980)

For the full laws put \(V_{pj}=(y a_{pj},\,j\log p-y\ell a_{pj})\). For \(j\ge1\), \(0\le a_{pj}-a_p\le C/p^2\) and \(0\le a_{p,j+1}-a_{pj}\le p^{-j-1}\). For \(j\ge2\) the ratio of successive weights is at most \(e^{s/p^3}/p^t\le2/p\). Thus all fixed moments of \(j\) are bounded uniformly. Above \(y^{2/3}\) this ratio bound holds already at \(j=1\). For \(k=1,2,3\) it follows that
\[
 \sum_p\mathbb E\|V_{p,j_p}-\mathbf1_{j_p>0}V_{p1}\|^k
       \ll_T y^{2/3}\ell^k+O_T(\ell^{k+1})=o(n_0).                 \tag{1}
\]
Indeed the difference vanishes for \(j=0,1\), and otherwise is \(O((j+1)\ell)\) since \(y/p^2\le1\) and \(Y=O_{C_0}(y^3)\). For \(p>y^{2/3}\) its local moment gains \(O(1/p)\).

Below \(y/4\), the probability of \(j=0\) is at most \(p^t e^{-s a_p}\ll_T y^{-5/2}\). On \([y/4,y/2]\) it is \(O_T(y^{-0.9})\). Above \(2y\), the probability of \(j>0\) is \(O_T(y^{0.6}/p)\), by \(\exp(s a_p)/p^t\ll_T y^{t/2}/p^t\), \(t\ge1\), and the ratios for the higher weights. On \([y/2,2y]\) the probability of \(j>0\) differs from \(q_p\) by \(O_T(1/p)\). On this range \(\|V_{p1}\|\ll1+|v|\), by differentiating its second component from the value at \(y\).

The sum of the centered absolute vector moments is \(O_T(n_0)\) for each order 2 and 3. To check the bounds, first compare the first-exponent vector to \(\mathbf1_{p\le y}V_{p1}\). Below \(y/4\) the sum of order \(k\) is \(O_T(y^{-5/2}\sum_{R\le p\le y/4}(y\ell/p)^k)=o(n_0)\) for \(1\le k\le3\). On \([y/4,y/2]\) and above \(2y\) the respective bounds are \(O_T(y^{0.1}\ell^k)\) and \(O_T(y^{0.6}\ell^{k+1})\). In the central range sum \((1+|v|)^k e^{-c|v|}\) by unit bins. The \(O_T(1/p)\) probability error costs \(O_T(\ell^{k+1})\). Use (1), then replace the deterministic reference by the actual mean using Jensen's inequality. In particular,
\[
 \operatorname{Var}A\asymp_T (y\ell^2)^{-1},\qquad
 \operatorname{Var}B=O_T(y),\qquad
 |\operatorname{Cov}(A,B)|=O_T(1/\ell).                            \tag{2}
\]
The upper bounds follow from \(B=H+\ell(yA)\). For the lower bound use the primes with \(|v|\le1\), where both \(j=0\) and \(j=1\) have probability bounded below and \(a_p\asymp1/y\).

## Matching the abundancy and size

For fixed real \(b_0\), the unique real \(s=s(t)\) with \(\mathbb E A=\log2+b_0/y\) satisfies \(s(t)=ty\ell+o(y)\) uniformly on \([1,T]\). At \(s=ty\ell\), subtracting the deterministic step from the mean, multiplying by \(\ell^2\), and taking the transition limit gives
\[
 \int_{\mathbb R}[(1+e^{tv})^{-1}-\mathbf1_{v\le0}]\,dv=0.
\]
The central bin bounds give summable tails uniformly in \(t\). The first-coordinate tail bounds and the higher-power error (1) contribute \(o(n_0)\) before dividing the coordinate by \(y\). Hence the unscaled mean differs from \(\log2\) by \(o(\ell^{-2})\). The finite law has \(\partial_s\mathbb E A=\operatorname{Var}A>0\). By (2), the stated solution exists within \(o(y)\) of \(ty\ell\). It is continuous in \(t\) by strict monotonicity and continuity of the defining finite sums.

At this solution,
\[
 \mathbb E B=y+\left(\frac{G}{t^2}+o(1)\right)n_0,\qquad
 G=\pi^2/6.                                                         \tag{3}
\]
Subtract the deterministic step from the mean of \(H\). At bounded \(v\) the second component of \(V_{p1}\) tends to \(v\) uniformly, by inserting \(p=y(1+v/\ell)\). The transition contribution divided by \(n_0\) tends to
\[
 \int_{\mathbb R}v[(1+e^{tv})^{-1}-\mathbf1_{v\le0}]\,dv
 =2\int_0^\infty v(1+e^{tv})^{-1}\,dv=G/t^2 .
\]
The last equality follows by integrating the alternating exponential series. The order-one tail bounds above and (1) cost \(o(n_0)\) outside the central range. Within it the unit-bin envelope dominates by a summable sequence, uniformly in \(t\). Adding \(y\ell\mathbb E A\) changes its deterministic-step contribution by \(o(n_0)\), using the prime sum estimate with \(k>4\) and the definition of \(s(t)\). This proves (3).

## Probability of a bounded box in two coordinates

For \(1\le t\le T,\ |s-ty\ell|\le y\) there are fixed \(b_1,c_1>0\) such that
\[
 \Pr\{|y(A-\mathbb EA)|\le b_1,\ |H-\mathbb EH|\le b_1\}
    \ \ge\ c_1/n_0.                                                \tag{4}
\]
Let \(S=(y(A-\mathbb EA),H-\mathbb EH)\), let \(\Sigma\) be its covariance, and let \(\phi\) be its characteristic function using \(e^{i\xi\cdot S}\). On a fixed small disk \(|\xi|\le\delta\) we have
\[
 |\phi(\xi)|\le e^{-c n_0|\xi|^2},\qquad
 c n_0\,{\rm Id}\preceq\Sigma\preceq C n_0\,{\rm Id}.               \tag{5}
\]
If \(w_0,w_1\) denote the probabilities of the two exponents 0 and 1, the squared modulus of a local characteristic function is at most \(1-2w_0w_1(1-\cos(\xi\cdot V_{p1}))\). Use two narrow fixed \(v\)-intervals about \(-1\) and \(1\). Each contains \(\asymp n_0\) primes with \(w_0,w_1\gg_T1\), and \(V_{p1}=(1,v)+o(1)\) there. Their summed outer products have least eigenvalue \(\gg n_0\), since the two limiting directions span the plane. Choose \(\delta\) so the inner products on these intervals have absolute value at most one. The quadratic bound on \(1-\cos\) gives the first inequality. The same two atoms bound the local covariance below by \(w_0w_1V_{p1}V_{p1}^{\mathsf T}\). The centered second-moment estimate gives the upper covariance bound.

Choose \(\alpha>0\) small and put \(W(x)=\prod_{j=1}^2(\sin(\alpha x_j)/(\alpha x_j))^8\), continued at zero. The integrable function \(m(x)=W(x)(1-|x|^2/b_1^2)\) is bounded above by the indicator of \([-b_1,b_1]^2\). Taking \(b_1\) large makes \(\widehat m(0)=\int m>0\). Its transform is continuous and bounded with support in \([-8\alpha,8\alpha]^2\), which we choose inside the disk in (5). Indeed the transform of a sinc is an interval indicator, multiplication gives convolution, and the polynomial factor differentiates in frequency without enlarging support.

For \(z\) in a compact set the centered characteristic factors give, uniformly,
\[
 \phi(z/\sqrt{n_0})=\exp[-z^{\mathsf T}\Sigma z/(2n_0)]+o(1).
\]
The sum of third-order expansion errors is \(O_T(|z|^3/\sqrt{n_0})\). By the third-moment bound the largest individual variance is \(O_T(n_0^{2/3})\). Hence the maximum individual quadratic term tends to zero, and the sum of their squares tends to zero on compact sets. This justifies expanding the logarithm of the product. Fourier inversion, with \(\xi=z/\sqrt{n_0}\), yields
\[
 n_0\mathbb E m(S)=\frac{\widehat m(0)}{(2\pi)^2}
     \int_{\mathbb R^2}e^{-z^{\mathsf T}\Sigma z/(2n_0)}\,dz+o(1).
\]
Both integrands beyond a compact disk have a uniform integrable Gaussian bound by (5), with the transform set to zero outside its support. The leading integral is bounded below by a positive constant by the upper covariance bound. This proves (4).

## Computing the two parameters

Fix a rational \(T>1\) with \(G/T^2<\lambda_0\), and fixed integers \(b_0>b_1+3,\ K>4b_1+30\) for the constants of (4) on \([1,T]\). Put \(\mu_*=\log2+b_0/y,\ z_*=\log X-K\ell\). First search at \(t=1\) for integer \(s\) with \(\mathbb E A\) within \(1/y\) of \(\mu_*\) and \(\mathbb E B\le z_*+2\ell\). If this search fails, search for a pair with the same abundancy tolerance and \(|\mathbb E B-z_*|\le2\ell\). Use a uniform rational grid of mesh at most \(y^{-12}\) on \([1,T]\), including the endpoints and using \(\lceil(T-1)y^{12}\rceil\) subdivisions. In both searches enumerate \(0\le s\le3Ty\,\operatorname{bitlen}(y)\). In the actual tests apply tolerances \(1/(2y)\) and \(\ell\) to approximated differences with certified errors \(1/(20y)\) and \(1/10\), respectively. The returned pair then satisfies the stated tolerances.

Rounding \(s(t)\) to the nearest integer changes the two means by \(O(1/(y\ell^2))\) and \(O_T(1/\ell)\), using (2) and \(\partial_s\mathbb E B=\operatorname{Cov}(A,B)\). If the first search fails, this implies \(\mathbb E B>z_*\) at the real matched parameter for \(t=1\). At \(T\) the matched mean is less than \(z_*\) by (3), the fixed margin \(G/T^2<\lambda_0\), and \(K\ell=o(n_0)\). Continuity gives a crossing. Round \(s\) there to the nearest integer and then \(t\) to the mesh. The identities \(\partial_t\mathbb E A=-\operatorname{Cov}(A,B)\) and \(\partial_t\mathbb E B=-\operatorname{Var}B\), even with the deterministic bounds \(B=O(Y\log X)=O(y^4)\) and \(A=O(\log Y)\), show the mesh errors are \(o(1/y)\) and \(o(1)\). The resulting pair meets the guarded tests. Any accepted pair is in \(s=ty\ell+o(y)\) uniformly, by the same monotonicity and the lower variance bound used for matching \(A\).

For each grid \(t\) compute rationals \(p^{-tj}\le w_{pj}\le(1+y^{-20})p^{-tj}\), with \(w_{p0}=1\). Since \(t\le T,\ j\log p\le\log(2X)\), \(O_T(\log X+\log y)\) bits of absolute precision suffice. One can use directed binary rounding with comparisons by powering to the denominator of \(t\), which is polynomial in \(y\). These local approximations give joint likelihood ratios \(1+O(Y y^{-20})\) after normalization. The deterministic bounds on the marks show that the resulting mean errors fit the guards. Compute logarithms in the sums and thresholds by certified range reduction and the series for \(\log((1+x)/(1-x))\) on \(|x|\le1/2\). The grid, integer trials, primes and exponent tables all have polynomial size. The rational powers \(I(p^j)^s\), local normalizers and products of denominators have polynomial bit length.

## Exact trial, completion and counting

For the selected parameters put \(h_p(j)=I(p^j)^s,\ g_p(0)=1,\ g_p(j)=h_p(j)-h_p(j-1)\) for \(j\ge1\). Draw the exponents independently with nonnegative rational weights \(g_p(j)w_{pj}\), with product normalizer \(Z_g^*\). Form \(D\) and \(w_D=\prod_p w_{p j_p}\). Reject if \(D\ge2X\). Otherwise write
\[
 a=\lceil X/D\rceil,\quad b=\lceil2X/D\rceil-1,\quad M=b-a+1,\quad
 Q=2^{\,\lceil t\operatorname{bitlen}(2X)\rceil+2}.
\]
Continue with rational probability \(M/(Qw_D)\). It lies in \([0,1]\) since \(M D^t\le(X+D)D^{t-1}\le3X(2X)^{t-1}\le Q\). Also \(Q=O_T(X^t)\). Draw \(m\) uniformly in \([a,b]\) with its prime factorization by drawing factored integers in \([1,b]\) until \(m\ge a\). Since \(a-1\le b/2\), this costs at most two draws in expectation. [Kalai, claims 2 and 3](https://link.springer.com/content/pdf/10.1007/s00145-003-0051-5.pdf#page=2)

Form \(n=Dm\) and \(I_{\rm tr}(n)=\prod_{p^j\parallel n,\ R\le p\le Y}I(p^j)\). For each \(n\in[X,2X)\), summing over its eligible divisors \(D\) gives pretest mass \(I_{\rm tr}(n)^s/(QZ_g^*)\), since \(w_D\) cancels and \(\sum_{j=0}^e g_p(j)=h_p(e)\). Test both defining conditions of \({\cal A}\) from the combined factorization. On passing, continue with probability \(2^s/(4I_{\rm tr}(n)^s)\). This is at most one for large \(y\) because each rough \(n\) satisfies \(\log(I/I_{\rm tr})\le2L/Y\) and \(sL/Y=o(1)\). Thus every member has the same accepted mass \(2^s/(4QZ_g^*)\).

On the box in (4), \(\log2<A\le\log2+(b_0+b_1+1)/y\) and \(|B-\mathbb E B|\le b_1(\ell+1)\). Under either search outcome this gives \(D\le X/y^5\) by the choice of \(K\). In the second search it also gives \(D\ge X/y^{K+2b_1+4}\). The prime number theorem supplies \(\gg X/(D\log X)\) primes \(q\in[X/D,2X/D)\) for each such \(D\), since \(X/D\ge y^5\). All exceed \(Y\). The integers \(Dq\) are rough and strictly abundant, and the part supported on \([R,Y]\) identifies \(D\) uniquely. Each \(D\) in the analytical \(h\)-law has probability \(e^{sA}/(D^t Z_h)\). Consequently
\[
 \#{\cal A}\gg\frac{X}{\log X}\,Z_h\,2^{-s}e^{-s(b_0+b_1+1)/y}
       \mathbb E_h[D^{t-1}\mathbf1_{\rm box}].
\]
For \(t=1\) the expectation is at least \(c_1/n_0\), including when the size mean is much smaller than \(\log X-K\ell\). In the second search it is at least \(c_1X^{t-1}/(n_0 y^{O_T(1)})\). Since \(Z_g^*\le(1+y^{-20})^{\pi(Y)}Z_h\le2Z_h\), multiplying by the accepted mass per word and using \(s/y=O_T(\ell)\) proves that a trial succeeds with probability at least \(y^{-O_{T,C_0}(1)}\). Repetition yields the asserted exact law and expected polynomial work.

For relative error \(0<\epsilon<1/2\) and failure probability \(0<\rho<1/2\), stop after \(\lceil C\epsilon^{-2}\log(2/\rho)\rceil\) successes with a sufficiently large absolute \(C\). Dividing the number of successes by the trial count estimates the success rate to the stated accuracy by binomial tail bounds at the two possible stopping-time thresholds. Multiply by \(4QZ_g^*/2^s\) to estimate \(\#{\cal A}\). The expected bit cost is polynomial in \(\log X,\epsilon^{-1},\log(2/\rho)\).

## Divisibility by a prescribed large prime

For a prime \(p>Y\), each proposed \(D\) is coprime to \(p\). For fixed \(D<2X\), at most \(\lfloor 2X/(pD)\rfloor\) completions \(m\in[a,b]\) can be divisible by \(p\). Hence the conditional probability to reach the pretest with \(p\mid n\) is at most
\[
 \frac{2X}{p D Q w_D}\ \le\ \frac{2X(2X)^{t-1}}{pQ}\ \le\ \frac{1}{p}.
\]
Averaging and dividing by the polynomial lower bound on trial success shows that a returned sample is divisible by \(p\) with probability at most \((\log X)^{O_{T,C_0}(1)}/p\). The same reasoning applies to the one-parameter trial, whose continuing gate is \(DM/(3X)\), whenever the subsequent fixed or moving-cutoff filter has a uniform inverse-polynomial trial success bound. The numerator estimate is made before applying that filter.

For example, let \(N=pq\) with two distinct primes of order \(\sqrt N\). Draw samples in shells with \(\log X\le\operatorname{poly}(\log N)\) and uniform fixed margins as above. Then \(p,q>Y\) for large \(N\). Conditional on every history leading to the next shell choice, the same two bounds apply to a fresh sample. With \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\), the probability that any of \(\exp(O(Q_N))\) such outputs has a nontrivial gcd with \(N\) is \(N^{-1/2+o(1)}\) or smaller. This calculation concerns the gcd of \(N\) with the returned integer.
