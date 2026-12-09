# Rough abundance counts at the product-size boundary

For \(F=\sigma\) or \(F=\psi\), with \(\psi(n)=n\prod_{p\mid n}(1+1/p)\), let \(H_F(X,R)\) count integers \(n\in[X,2X)\) with least prime divisor at least \(R\) and \(F(n)>2n\). The cutoff \(R\) is fixed throughout the shell. Write
\[
 y=R^2,\qquad \ell=\log y,\qquad B_y=\frac{y}{\ell^2},\qquad G=\frac{\pi^2}{6}.
\]
Suppose \(R\to\infty\) and \(\log X=y+(\lambda+o(1))B_y\) with fixed real \(\lambda\). For \(\lambda>0\),
\[
 \log H_F(X,R)=(J(\lambda)+o(1)) B_y,\qquad
 J(\lambda)=\inf_{t\ge1}\left(t\lambda+\frac Gt\right)
 =\begin{cases}
 2\sqrt{G\lambda},&0<\lambda<G,\\
 \lambda+G,&\lambda\ge G .
 \end{cases}                                                       \tag{1}
\]
At \(\lambda=0\) one has \(\log(1+H_F)=o(B_y)\). At \(\lambda<0\) the shell eventually contains no rough abundant integers. All three conclusions hold also for \(F(n)\ge2n\).

For \(0<\lambda<G\), the exact uniform sampler based on a single abundance tilt has per-trial success probability
\[
 \exp\!\left[-\big((\sqrt G-\sqrt\lambda)^2+o(1)\big)B_y\right].       \tag{2}
\]
For \(\lambda>G\), it still has inverse-polynomial success probability in \(\log X\). At equality the leading exponent of success is zero. This estimate alone leaves the polynomial cost at equality undecided. The one-tilt statement concerns the explicit trial and its tuned parameter in the linked sampler. [Exact sampling of rough abundant integers](exact-sampling-of-rough-abundant-integers.md)

## The prime transition and the expected size

Fix any real \(t\ge1\), independently of \(y\). On \(R\le p\le2y\) put \(a_p=\log(1+1/p)\), \(s_0=y\ell\), and give a squarefree product \(D\) probability proportional to \(\exp(s A(D))/D^t\), where \(A(D)=\sum_{p\mid D}a_p\). Write \(Z_t(s)\) for its normalizing product. At \(s=t s_0+o(y)\), the logit of inclusion is \(f_p=s a_p-t\log p\). With \(v=(p-y)\ell/y\), this tends to \(-tv\) uniformly on each compact \(v\)-interval.

We use the quantitative prime number theorem \(\pi(x)=\operatorname{Li}(x)+O_K(x/\log^K x)\) for each fixed \(K\). Partial summation gives \(\sum_{R\le p\le y} a_p=\log2+O_K(\ell^{-K})\) and \(\sum_{R\le p\le y}\log p=y+O_K(y/\ell^K)\). Each fixed \(v\)-interval has prime count divided by \(B_y\) tending to its length. Throughout \([y/2,2y]\) the count per unit \(v\)-interval is \(O(B_y)\), and the logistic probability \(q_p=(1+e^{-f_p})^{-1}\) differs from \(\mathbf1_{p\le y}\) by \(O_t(e^{-c_t|v|})\). The bound follows from the derivative of \(s\log(1+1/p)-t\log p\). These estimates also hold with \(a_p=-\log(1-1/p)\). [Quantitative prime number theorem](https://arxiv.org/abs/2206.12557) [Finite-shell saddle calculation](census-and-critical-padding-for-rough-abundance.md)

Subtracting \(\sum_{p\le y,\ p\ge R}f_p\) from \(\log Z_t(s)\) gives the limiting integral \(\int_{\mathbb R}\log(1+e^{-t|v|})\,dv=G/t\) on scale \(B_y\). Below \(y/2\), \(f_p\ge0.8t\ell\) for large \(y\), so this range contributes \(o(B_y)\). Consequently
\[
 \log Z_t(s)-s\log2=-t y+(G/t+o(1))B_y.                              \tag{3}
\]
There is such an \(s\) with \(\mathbb E_s A=\log2+\ell^{-4}\). At \(s=t s_0\), the transition correction to \(\sum_{R\le p\le y}a_p\), scaled by \(\ell^2\), tends to \(\int ((1+e^{tv})^{-1}-\mathbf1_{v\le0})\,dv=0\). Uniformly for \(|s-t s_0|\le y\), the derivative \(\sum a_p^2q_p(1-q_p)\gg_t1/(y\ell^2)\) follows from \(|v|\le1\). The mean is monotone, proving the tuning. Also \(\operatorname{Var} A\le\sum_{p\ge R}a_p^2=O(1/R)\).

To center the size, consider \(\log D-s_0 A\) and write \(b_p=\log p-s_0a_p\). On compact transition intervals \(b_p\to v\). Throughout \([y/2,2y]\), \(|b_p|\ll1+|v|\) by the derivative bound. For \(R\le p\le y/4\), \(1-q_p\ll y^{-5/2}\), while for \(y/4<p\le y/2\) it is \(O(y^{-0.8})\). The former range has \(|b_p|\ll R\ell\), and the latter has \(|b_p|\ll\ell\). Hence the sum of \(b_p(q_p-\mathbf1_{p\le y})\), divided by \(B_y\), tends to
\[
 \int_{\mathbb R}v\big((1+e^{tv})^{-1}-\mathbf1_{v\le0}\big)\,dv
 =2\int_0^\infty\frac{v}{1+e^{tv}}\,dv=\frac{G}{t^2}.
\]
Adding \(s_0\mathbb E_s A\) back costs \(s_0\ell^{-4}=o(B_y)\) beyond \(s_0\log2\). Thus
\[
 \mathbb E_s\log D=y+(G/t^2+o(1))B_y,\qquad
 \operatorname{Var}_s\log D=O(y\ell^2).                               \tag{4}
\]
The variance follows by summing squared log primes through \(2y\). The same centering argument applies to any tuned mean \(\log2+o(\ell^{-3})\).

## The constrained count

For the upper bound use \(a_p^+=-\log(1-1/p)\), so that \(\log(F(p^j)/p^j)\le a_p^+\) for every \(j\ge1\). Expand the weight over distinct primes with nonnegative terms \((\exp(s a_p^+)-1)\mathbf1_{p\mid n}\), at \(s=t s_0\). For each support product \(d\) the count of its multiples is at most \(\lfloor2X/d\rfloor\le(2X/d)^t\), also when \(d>2X\). Hence
\[
 H_F(X,R)\le (2X)^t 2^{-s}
      \prod_{p\ge R}\left(1+\frac{e^{s a_p^+}-1}{p^t}\right).
\]
Through \(2y\) the log product is bounded by \(\log Z_t(s)+o(B_y)\), since replacing \(a_p\) by \(a_p^+\) costs \(O(s\sum_{p\ge R}p^{-2})=O_t(R\ell)\). For **every fixed** \(t\ge1\), the entire logarithmic contribution above \(2y\) is bounded by
\[
 O\!\left(s e^{s/(2y-1)}
          \sum_{n>2y}n^{-t-1}\right)
 =O_t\big(\ell\,y^{1-t/2+o(1)}\big)=o(B_y).
\]
Here \(a_p^+\le1/(p-1)\) and \(e^u-1\le u e^u\). Retaining the subtraction makes the estimate summable even at \(t=1\). By (3), the coefficient in the upper bound for \(\log H_F/B_y\) is \(t\lambda+G/t+o(1)\). If \(\lambda<0\), a sufficiently large fixed \(t\) makes it negative, forcing \(H_F=0\). At zero, take the limit superior for each fixed \(t\), and then let \(t\) increase.

For a lower bound let \(\lambda>0\) and fix \(t\ge1\) with \(G/t^2<\lambda\). Tune the squarefree law as in (4). With probability \(1-o(1)\),
\[
 \log2<A(D)\le\log2+2\ell^{-4},\qquad
 |\log D-\mathbb E_s\log D|\le y/\ell^3.
\]
Chebyshev's inequality and the two variance bounds prove the assertion. Thus \(\log(X/D)=(\lambda-G/t^2+o(1))B_y\). Each support can be completed by any prime in \([X/D,2X/D)\), giving \(\gg X/(D\log X)\) choices uniformly. They exceed \(2y\) and hence the support is recovered uniquely from each product. All completions are strictly abundant for both functions. Inverting the support probabilities in the completion count contributes the factor \(Z_t(s)e^{-sA(D)}D^{t-1}\). By (3), (4) and the two-sided size restriction, the resulting log count is at least
\[
 \big[\lambda+G/t+(t-1)G/t^2+o(1)\big]B_y.
\]
For \(\lambda>G\) take \(t=1\). For \(0<\lambda\le G\), take fixed \(t>\sqrt{G/\lambda}\), then decrease it to \(\sqrt{G/\lambda}\) after the limit inferior. This matches the infimum in (1).

## Success of the original one-tilt trial

Recall the tables in the exact sampler. Write \(L=\operatorname{bitlen}(2X),\,Y=L^3\), and take \(R\le p\le Y,\ 0\le j\le J_p=\lfloor\log_p(2X)\rfloor\). Put \(h_j=(F(p^j)/p^j)^s,\ g_0=1,\ g_j=h_j-h_{j-1}\). Let \(Z_h,Z_g\) be the products of the respective local sums with weights \(p^{-j}\). The trial's exact success probability is \(H_F\,2^s/(12XZ_g)\) for strict abundance at its tuned integer \(s=s_0+o(y)\). The tuning, Berry–Esseen bound and exact trial identity in the source use only \(y\asymp\log X\) up to the point where the interval completion is counted. Under its independent \(h_j/p^j\) law they give
\[
 |\mathbb E_s A-\log2|\le 1/y,\qquad
 \Pr_s\{\log2+1/y<A\le\log2+C_0/y\}\gg\ell/\sqrt y                  \tag{5}
\]
for a sufficiently large fixed \(C_0\). Here \(A=\sum_p\log(F(p^{v_p(D)})/p^{v_p(D)})\) uses all selected powers. [Trial identity, tuning and Berry–Esseen bounds](exact-sampling-of-rough-abundant-integers.md)

At each prime \(Z_{g,p}=(1-1/p)Z_{h,p}+h_{J_p}/p^{J_p+1}\le Z_{h,p}\). Since \(\sum_{R\le p\le Y}1/p=O(1)\), their logarithms differ by \(O(1)\) in total. The \(h\)-partition dominates the squarefree one through \(2y\). For the matching upper bound one may use \(Z_g\), since its nonnegative local increments telescope to at most \(e^{s a_p^+}-1\) and \(p^{-j}\le p^{-1}\) for \(j\ge1\). The tail estimate above at \(t=1\) still holds with \(s=s_0+o(y)\). Thus
\[
 \log Z_g-s\log2=-y+(G+o(1))B_y.                                    \tag{6}
\]
Substituting (1) into the exact success probability gives (2), and log success \(o(B_y)\) for \(\lambda\ge G\). At \(\lambda=0\), (6) gives the upper bound \(\exp[-(G+o(1))B_y]\) on success.

For polynomial success at \(\lambda>G\) we need the centered size in the full \(h\)-law. It satisfies
\[
 \mathbb E_s\log D=y+(G+o(1))B_y,\qquad
 \operatorname{Var}_s\log D=O(y\ell^2).                               \tag{7}
\]
Write \(a_{pj}=\log(F(p^j)/p^j)\). For \(j\ge1\), \(a_p\le a_{pj}\le a_p+O(p^{-2})\), and \(a_{p,j+1}-a_{pj}\le p^{-j-1}\). Ratios of consecutive weights after \(j=2\) are at most \(e^{s/p^3}/p\le2/p\). For \(R\le p<2R\), both the squarefree and full laws omit \(p\) with probability \(\ll p e^{-s a_p}\), exponentially small in \(R\). Beyond the first power, the expected change to \(j\log p-s_0a_{pj}\) is \(O(\ell)\) per prime in this range, by the geometric tail and \(s_0/p^2=O(\ell)\). Thus the total change is \(O(R\ell)\).

For \(2R\le p\le 2y\), the combined weight at \(j\ge2\) relative to \(j=1\) is \(O(y^{0.26}/p)\). Indeed the first ratio is at most \(e^{s/p^2}/p\), followed by the geometric ratios above. The change in the probability of inclusion is also \(O(y^{0.26}/p)\). Its effect on the first-power mark \(b_p\), whose size is \(O(R\ell)\), totals \(O(y^{0.76}\ell^2)=o(B_y)\). The conditional excess mark from the higher powers costs at most \(O(\ell\,y^{0.26}/p)\) per prime after weighting by their probabilities. For \(p>2y\), the first positive weight is at most \(y^{0.6}/p\), with the subsequent weights decreasing geometrically. The sum of the absolute expected contributions to \(\log D-s_0 A\) is \(O(y^{0.6}\ell^2)=o(B_y)\), using \(Y=L^3\) and \(a_{pj}\ll1/p\). These bounds transfer the squarefree centered integral for \(t=1\) to the full law. Adding back \(s_0\mathbb E_s A\) via (5) proves the mean in (7). For the variance, the second moment of \(j\) at each prime up to \(2y\) is \(O(1)\) by the same ratios. Above \(2y\) it is \(O(y^{0.6}/p)\). Summing after multiplication by \((\log p)^2\) proves the displayed variance.

Fix \(0<\epsilon<\lambda-G\). Equation (7) gives \(\Pr_s(D>X e^{-\epsilon B_y})=O(\ell^6/y)=o(\ell/\sqrt y)\). Imposing the complementary size condition therefore preserves the lower probability in (5). Each retained \(D\) has \(\gg X/(D\log X)\) distinct prime completions above \(Y\), and the prime factors up to \(Y\), with their valuations, identify \(D\). Inverting the full support probabilities \(e^{sA}/(DZ_h)\) gives
\[
 H_F\gg \frac{X Z_h 2^{-s}}{\log X}\,
                e^{-s C_0/y}\frac{\ell}{\sqrt y}.
\]
The exact trial identity and \(Z_h\ge Z_g\) now give the polynomial success bound. A fixed margin \(\lambda-G>0\) is used in this final Chebyshev comparison.
