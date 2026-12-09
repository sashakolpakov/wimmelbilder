# Exact sampling of rough abundant integers in a dyadic interval

Let \(F\) be the divisor sum \(\sigma\) or the Dedekind function \(\psi(n)=n\prod_{p\mid n}(1+1/p)\). Given integers \(X,R\), consider the finite set
\[
 \mathcal A=\{X\le n<2X: P^-(n)\ge R,\ F(n)>2n\}.
\]
Here \(P^-\) denotes the least prime divisor. Write \(L=\operatorname{bitlen}(2X)\). For fixed \(0<c_1<c_2<1\), assume \(c_1\sqrt{\log X}\le R\le c_2\sqrt{\log X}\). For all sufficiently large \(X\), the following algorithm samples **exactly uniformly** from \(\mathcal A\), returns the full prime factorization of its output, and uses expected \(\operatorname{poly}_{c_1,c_2}(L)\) bit operations. Its trial success probability also gives a randomized relative approximation to \(\#\mathcal A\). The supplied integer \(R\) applies throughout the interval. All logarithms below are natural.

## An exact trial

Put \(I(n)=F(n)/n,\ Y=L^3,\ y=R^2,\ \ell=\log y\). Sieve the primes \(R\le p\le Y\). Choose a positive integer \(s=O(y\ell)\) by the calculation below. For \(0\le j\le J_p=\lfloor\log_p(2X)\rfloor\), form
\[
 h_p(j)=I(p^j)^s,\qquad g_p(0)=1,\qquad
 g_p(j)=h_p(j)-h_p(j-1)\quad(j\ge1).
\]
These are nonnegative rationals. This includes the later increments of \(\sigma(p^j)/p^j\). Draw independent exponents of \(D\) with probabilities proportional to \(g_p(j)/p^j\). Denote the product of the local normalizing sums by \(Z_g\).

Reject \(D\ge2X\). Put \(a=\lceil X/D\rceil,\ b=\lceil2X/D\rceil-1,\ H=b-a+1\). Continue with probability \(DH/(3X)\), which lies in \([0,1]\) since \(H\le X/D+1\). Draw \(m\) uniformly from \([a,b]\) together with its factorization. Kalai's algorithm on \([1,b]\), repeated until \(m\ge a\), has the required law. For \(D<2X\) one has \(b\ge1\) and \(a-1\le b/2\), so the conditioning costs at most two draws in expectation. Set \(n=Dm\) and combine the two prime lists. [Kalai, claims 2 and 3](https://link.springer.com/content/pdf/10.1007/s00145-003-0051-5.pdf#page=2)

Write \(I_{\rm tr}(n)=\prod_{p^j\parallel n,\ R\le p\le Y} I(p^j)\). Summing the probability over the supported \(D\mid n\) telescopes independently at each prime. The trial mass at each \(n\) before testing abundance is exactly \(I_{\rm tr}(n)^s/(3XZ_g)\). Verify both defining conditions of \(\mathcal A\) using the factorization. On passing, continue with probability \(2^s/(4I_{\rm tr}(n)^s)\). Indeed, for every eligible \(n\) one has \(\log(I(n)/I_{\rm tr}(n))\le2L/Y\), since each omitted prime exceeds \(Y\) and contributes at most \(2/p\). As \(2Ls/Y=o(1)\), this is a valid rational probability for sufficiently large \(X\). A successful trial gives every member exactly the same mass,
\[
 \frac{2^s}{12 X Z_g}. \tag{1}
\]
The sieve has polynomial length and each \(p^j\) in a local table has \(O(L)\) bits. Products of the polynomially many local denominators have polynomial bit length. Exact rational coins and categorical draws use uniform integer rejection. Kalai's primality tests can use a deterministic polynomial-bit algorithm.

## Locating the abundance threshold

For the analysis and the choice of \(s\), define a second independent product distribution with weights \(h_p(j)/p^j\), product normalizer \(Z_h\ge Z_g\), and random product \(D\). Put
\[
 a_{pj}=\log I(p^j),\quad a_p=a_{p1}=\log(1+1/p),\quad
 A=\sum_p a_{p,v_p(D)},\quad \mu(s)=\mathbb E_s A.
\]
For real \(s\) these finite distributions satisfy \(\mu'(s)=\operatorname{Var}_s A\). The following estimates hold as \(y\longrightarrow\infty\), with \(s_0=y\ell\):
\[
\begin{split}
 \mu(s_0)&=\log2+o(\ell^{-2}),\\
 \operatorname{Var}_s A&\asymp (y\ell^2)^{-1}
                   \qquad (|s-s_0|\le y),\\
 \sum_p\mathbb E_s|a_{p,v_p(D)}-\mathbb E_s a_{p,v_p(D)}|^3
      &\ll \operatorname{Var}_s A/y\qquad (|s-s_0|\le y). \tag{2}
\end{split}
\]

First keep just \(j=0,1\). The inclusion probability is \(q_p=(1+\exp[-s a_p+\log p])^{-1}\). At \(s=s_0\), write \(v=(p-y)\ell/y\). On any bounded \(v\)-interval one has \(s_0a_p-\log p=-v+o(1)\). The prime number theorem with classical error term shows that the count on each fixed interval of \(v\), divided by \(y/\ell^2\), tends to its length. It also gives \(O(y/\ell^2)\) primes per unit \(v\)-interval uniformly on \(y/2\le p\le2y\). On this range \(|q_p-\mathbf1_{p\le y}|\le C\exp(-c|v|)\), uniformly for \(|s-s_0|\le y\), by differentiating \(s\log(1+1/t)-\log t\). Thus the signed transition correction to the mean at \(s_0\), scaled by \(\ell^2\), tends to
\[
 \int_{\mathbb R}\big((1+e^v)^{-1}-\mathbf1_{v\le0}\big)\,dv=0.
\]
On \([R,y/2]\) one has \(1-q_p\ll y^{-0.9}\), giving \(o(\ell^{-2})\) correction. Above \(2y\), \(q_p\ll y^{0.6}/p\), giving \(O(y^{-0.4})\) after weighting by \(a_p\). Finally \(\sum_{R\le p\le y}a_p=\log2+o(\ell^{-2})\) by partial summation, \(R=\sqrt y\), and \(\sum_{p\ge R}p^{-2}=O(1/R)\). [Quantitative prime number theorem](https://arxiv.org/abs/2204.01980)

To include higher powers, \(0\le a_{pj}-a_p\le C/p^2\) for all \(j\ge1\). Below \(y/4\) the zero-exponent probability is at most \(p e^{-s a_p}\ll y^{-5/2}\), so each mean differs from \(a_p\) by \(O(p^{-2}+y^{-5/2}/p)\). The sums of variances and centered third moments on that range are respectively \(O(y^{-3/2})\) and \(O(y^{-5/2})\), by summing \(p^{-4}+y^{-5/2}p^{-2}\) and \(p^{-6}+y^{-5/2}p^{-3}\). For \(p\ge y/4\) the total weight at \(j\ge2\) divided by the weight at \(j=1\) is \(O(e^{Cs/p^2}/p)=O(1/p)\). The actual probability of a positive exponent differs from \(q_p\) by \(O(1/p)\). Replacing its mark by \(a_p\) changes the mean by another \(O(1/p^2)\) per prime. Comparing both first and second moments shows that the difference in the variances from \(q_p(1-q_p)a_p^2\) is \(O(1/p^3)\) per prime.

On \(y/2\le p\le2y\) the unit-interval count and exponential envelope give total Bernoulli variance \(O(1/(y\ell^2))\). The primes with \(|v|\le1\) give the matching lower bound since \(q_p(1-q_p)\) is bounded below uniformly in the stated \(s\)-range. On \([y/4,y/2]\) and above \(2y\) the tail estimates give \(o(1/(y\ell^2))\) variance. For \(p\ge y/4\) the full mark belongs to \([0,C/y]\), so its centered absolute third moment is at most \(C/y\) times its variance. These estimates prove (2).

By (2) the equation \(\mu(s)=\log2\) has a solution at \(s_0+o(y)\). Adjacent integers there change the mean by \(o(1/y)\). Integer bisection between zero and \(2y\operatorname{bitlen}(y)\), with finite sums of logarithms evaluated to certified error \(1/(20y)\) in \(\mu(s)-\log2\), therefore finds an integer \(s\) with \(|\mu(s)-\log2|\le1/y\) in polynomial bit work. Stop at an approximate distance at most \(1/(2y)\) and otherwise use the certified sign. Every such \(s\) lies within \(o(y)\) of \(s_0\) by monotonicity and the lower variance in (2).

## Polynomial probability of a successful trial

Let \(B\) be a sufficiently large fixed constant. Under the \(h\)-distribution at this integer \(s\),
\[
 \Pr_s\{\log2+1/y<A\le\log2+B/y\}\gg\ell/\sqrt y. \tag{3}
\]
Indeed the independent-summand Berry–Esseen inequality bounds the error in each standardized cumulative probability by the third-moment sum in (2) times \(O((\operatorname{Var}A)^{-3/2})\), which is \(O(\ell/\sqrt y)\). Both normal endpoints are \(o(1)\). Their separation is at least a constant times \((B-1)\ell/\sqrt y\). Taking \(B\) large makes the normal interval mass exceed both errors with the stated margin. [Vershynin, Theorem 0.1](https://arxiv.org/pdf/2602.06234v1#page=1)

Also \(\mathbb E_s\log D=y+o(y)\), with variance \(O(y\ell^2)\). The indicator of a positive exponent contributes \(\sum_{R\le p\le y}\log p=y+o(y)\) to the leading term. The transition intervals on \(y/2\le p\le2y\) together contribute \(O(y/\ell)\) to the difference from this step function. Above \(2y\) the difference is \(O(y^{0.6}\log^2Y)=o(y)\), and the lower tail is bounded by the estimates used in (2). The \(O(1/p)\) change in inclusion probabilities above \(y/4\) costs \(O(\log^2Y)\). Ratios of consecutive weights from \(j\ge2\) to \(j+1\) are at most \(e^{s/p^3}/p\le2/p\), since \(a_{p,j+1}-a_{pj}\le p^{-j-1}\). Up to \(y^{2/3}\), the first two exponent moments are thus \(O(1)\) per prime. Above \(y^{2/3}\), the weight at \(j=2\) is also \(O(1/p)\) relative to the weight at \(j=1\). Excess multiplicity changes the mean of \(\log D\) by \(O(y^{2/3}\ell+\log^2Y)=o(y)\). For the variance bound, sum the local second moments. Up to \(2y\) these are \(O(\ell^2)\) per prime, and above \(2y\) the sum is \(O(y^{0.6}\log^3Y)\). Independence gives the result.

Fix \(c_2^2<\beta<1\). Chebyshev's inequality gives \(\Pr_s(D>X^\beta)=O(\ell^2/y)\), since \(y\le c_2^2\log X\). Thus (3) still holds with \(D\le X^\beta\) imposed. Every such \(D\) can be multiplied by any prime \(q\in[X/D,2X/D)\). There are \(\gg X/(D\log X)\) of these by the prime number theorem, and they exceed \(Y\). Every \(Dq\) is rough and strictly abundant. It has exactly one prime factor above \(Y\), so the completions for distinct \(D\)'s are disjoint. Since \(\Pr_s(D)=e^{sA}/(DZ_h)\), summing the completions gives
\[
 \#\mathcal A\ \gg\ \frac{X}{\log X}\,
 Z_h\,2^{-s}e^{-sB/y}\frac{\ell}{\sqrt y}.
\]
By (1), \(sB/y=O(\ell)\), and \(Z_h\ge Z_g\), a trial succeeds with probability at least \(L^{-O(1)}\). Repetition therefore gives the claimed exact sampler. For approximate counting, measure its Bernoulli success rate and multiply by the known \(12XZ_g/2^s\). For \(0<\epsilon,\rho<1/2\), stopping at \(\lceil C\epsilon^{-2}\log(2/\rho)\rceil\) successes and using successes divided by trial count gives relative error \(\epsilon\) with probability at least \(1-\rho\), by applying binomial tail bounds to the two possible stopping-time errors. The expected bit cost is polynomial in \(L,\epsilon^{-1},\log(2/\rho)\).

This supplies random integers conditioned on abundance. A comparison at a prescribed unfactored integer, including an address chosen for factoring, remains a separate computational problem. [Factoring with abundance queries](linear-size-abundance-queries-for-factorization.md)

## Moving roughness on binary shells

For \(X=2^k\) and fixed rational \(c^2=a/b\) strictly between zero and one, the sampler also handles the condition \(P^-(n)\ge c\sqrt{\log n}\). Runtime is polynomial in \(k\), the order of the output bit length. Take \(R=\lceil\sqrt{(a/b)k\log2}\rceil\), run the same trial, and add the moving-cutoff test on the factored candidate. Formula (1) still holds at every eligible integer.

For fixed \(a,b\) and large \(k\), \(|k\log2-bR^2/a|\gg_c k^{-3}\). The irrationality exponent of \(\log2\) is less than four. Apply the exponent-four rational approximation bound to \(bR^2/(ak)\), reducing the fraction first. Bounded reduced denominators have a positive distance from \(\log2\) in a compact range. The same bound at neighboring integers in place of \(R\) prices the initial ceiling by certified approximation. [Marcovecchio, Theorem 1.1](https://www.impan.pl/shop/en/publication/transaction/download/product/82234#page=1)

On the initial part of the shell up through \(e^{bR^2/a}\), every fixed-cutoff eligible integer satisfies the moving test. The length of this part is \(\gg_c Xk^{-3}\), by the endpoint bound and \(e^t-1\ge t\) for \(t\ge0\). In the lower bound (3), complete each \(D\le X^\beta\) into just this initial part. The prime interval begins at \(u=X/D\ge X^{1-\beta}\) and has length \(\gg u/k^3\), so the quantitative prime number theorem gives \(\gg X/(D k^3\log X)\) choices uniformly. The polynomial success bound and the relative counting algorithm survive this extra factor.

For an exact test at an individual integer, the cutoff increases by at most one over a sufficiently large shell. If the candidate's least prime exceeds \(R\), it passes. When its least prime is \(R\), compare the candidate \(n\) with \(e^{u/v}\), where \(u=bR^2,\ v=a\). Set \(d=64(u+v+1)^2,\ r=u/v\) and
\[
 f(x)=\frac{x^d(u-vx)^d}{d!},\qquad
 B(x)=\sum_{i=0}^{2d}(-1)^i f^{(i)}(x).
\]
The derivatives at zero are integers by expansion. The same holds at \(r\), since \(f(r+x)=(-1)^d x^d(u+vx)^d/d!\). Integration of \((e^x B(x))'=e^xf(x)\) gives
\[
 0<e^r B(r)-B(0)
 \le r e^r\left(\frac{e u^2}{4vd}\right)^d<1 .
\]
Here \(x(u-vx)\le u^2/(4v)\) and \(d!\ge(d/e)^d\). Thus \(B(r)\ne0\). The integers \(nB(r)\) and \(B(0)\) determine on which side of \(e^r B(r)\) the former lies, including when the two integers coincide. Reverse the order for \(B(r)<0\). Computing the endpoint derivatives from binomial coefficients needs polynomially many operations on integers of \(O(d\log(d(u+v+1)))\) bits. As \(u=O_c(k)\) and \(v\) is fixed, this completes the expected polynomial-time exact construction.
