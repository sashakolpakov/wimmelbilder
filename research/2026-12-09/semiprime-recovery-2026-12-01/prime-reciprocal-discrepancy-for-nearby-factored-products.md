# Prime reciprocal discrepancy for nearby factored products

Fix a positive integer \(N\), put \(H=\lceil\sqrt N\rceil\), and draw a prime \(\ell\) uniformly from
\[
 {\cal P}_N=\{\ell\in[H/2,3H/4]:\ \ell\text{ prime},\ \ell\nmid N\}.
\]
Write \(d=\operatorname{round}(N/\ell)\) and \(k=N-d\ell\). For all sufficiently large \(H\), uniformly in the fixed input \(N\),
\[
 \sup_{I\subset\mathbb R/\mathbb Z\ \mathrm{arc}}
 \left|\Pr\big(\{N/\ell\}\in I\big)-|I|\right|\ll H^{-1/32}.               \tag{1}
\]
Consequently, for \(0\le R\le H/8\),
\[
 \frac{8R}{3H}-O(H^{-1/32})
 \ \le\ \Pr(0<|k|\le R)
 \ \le\ \frac{4R}{H}+O(H^{-1/32}).                                         \tag{2}
\]
In \(T\) independent accepted draws with \(T\to\infty\) and \(T=o(H^{1/32})\), the median of the smallest absolute offset is \(\Theta(H/T)\). The prime number theorem is needed only for the count of primes in the fixed-ratio interval \([H/2,3H/4]\).

## A uniform prime exponential sum

Write \(e(u)=\exp(2\pi i u)\). We prove, with an absolute exponent \(C\), for every interval \(I_0\subset[H/2,3H/4]\) and every integer \(1\le j\le H^{1/32}\),
\[
 \left|\sum_{n\in I_0}\Lambda(n)e(jN/n)\right|
 \ll H^{15/16}(\log H)^C.                                                  \tag{3}
\]
We use the classical second derivative estimate. If \(\lambda\le |f''|\le C_0\lambda\) on an interval of length at most \(Y\), the sum of \(e(f)\) over its integers is \(O_{C_0}(Y\sqrt{\lambda}+\lambda^{-1/2}+1)\). All derivative ratios used below are bounded by absolute constants. [Graham and Kolesnik, Theorem 2.2](https://assets.cambridge.org/97805213/39278/excerpt/9780521339278_excerpt.pdf#page=8)

Use Dirichlet convolution \(*\), let \(\mathbf1(n)=1\), and denote truncations by subscripts. With \(U=V=\lfloor H^{1/6}\rfloor\), Vaughan's identity in the needed form is
\[
 \Lambda=\Lambda_{\le V}+\mu_{\le U}*\log
    -(\mu_{\le U}*\Lambda_{\le V})*\mathbf1
    +\mu_{>U}*(\Lambda_{>V}*\mathbf1).
\]
It follows by splitting \(\mu*\log\) at \(U\), using \(\log=\Lambda*\mathbf1\), and using \(\mu*\mathbf1=\mathbf1_{n=1}\) on the part with \(\Lambda_{\le V}\). The first term has empty support on \(I_0\).

In the next two terms fix the outer variable \(m\le UV\le H^{1/3}\). Its coefficient has magnitude at most \(1+\log H\) because \(\sum_{b\mid m}\Lambda(b)=\log m\). The inner variable \(n\) lies in \(I_0/m\), where \(n\asymp H/m\) and the absolute second derivative in \(n\) of \(jN/(mn)\) is comparable to \(jm^2/H\). Thus on every partial inner interval the sum has magnitude
\[
 \ll \sqrt{jH}+\frac{\sqrt{H/j}}m+1 .
\]
The possible inner weight \(\log n\) costs \(O(\log H)\) by partial summation. Summing over \(m\) gives \(O(H^{5/6+1/64}(\log H)^C)\).

For the last term take dyadic blocks \(m\in[M,2M),\,n\in[L,2L)\). Both variables exceed \(\lfloor H^{1/6}\rfloor\), and a nonempty block satisfies \(ML\asymp H\). Interchange the variables if necessary so \(M\gg\sqrt H\) and \(L\gg H^{1/6}\). The coefficients \(a_m,b_n\) have magnitude \(O(\log H)\), since \(|(\Lambda_{>V}*\mathbf1)(n)|\le\log n\). Include the lower truncations in the coefficients by extension by zero. We must estimate
\[
 S=\sum_m a_m\sum_n b_n\mathbf1_{mn\in I_0}e(jN/(mn)).
\]
Let \(D=\lfloor H^{1/8}\rfloor\le L\). For each \(n\) form a vector \(v_n\) indexed by the dyadic \(m\), with coordinate \(b_n\mathbf1_{mn\in I_0}e(jN/(mn))\), zero outside the dyadic \(n\)-range. Cauchy–Schwarz gives \(|S|^2\le\|a\|_2^2\|\sum_n v_n\|_2^2\). The shift inequality in this finite-dimensional space is
\[
 \left\|\sum_n v_n\right\|_2^2
 \ll \frac{L}{D}\left(\sum_n\|v_n\|_2^2+
       2\sum_{t=1}^{D-1}\left|\sum_n\langle v_{n+t},v_n\rangle\right|\right).
\]
Indeed, express the vector sum as \(D^{-1}\sum_r\sum_{a=1}^D v_{r+a}\), use Cauchy–Schwarz over the \(O(L+D)\) starting positions, and expand the squared inner norms.

For a fixed \(n,t\) in the off-diagonal term, the simultaneous conditions \(mn,m(n+t)\in I_0\) cut the dyadic \(m\)-range to one interval, possibly empty. The phase difference there is \(f(m)=jN((n+t)^{-1}-n^{-1})/m\). Its absolute second derivative satisfies
\[
 |f''(m)|=\frac{2jNt}{n(n+t)m^3}\asymp\frac{jt}{M},
\]
using \(N\asymp H^2\) and \(ML\asymp H\). Hence the inner \(m\)-sum is \(O(\sqrt{jtM}+\sqrt{M/(jt)}+1)\). The coefficients remaining at this point are \(b_{n+t}\overline{b_n}\), independent of \(m\). Summing over \(n,t\), charging the logarithmic coefficient bounds, and using \(\|a\|_2^2\ll M(\log H)^2\) gives
\[
 \frac{|S|^2}{H^2}\ll(\log H)^C
 \left(D^{-1}+\sqrt{jD/M}+M^{-1/2}\right)
 \ll H^{-1/8}(\log H)^C.
\]
Here \(\sqrt{jD/M}\ll H^{-11/64}\). There are \(O((\log H)^2)\) dyadic pairs, which proves (3) uniformly over the product interval \(I_0\).

## Discrepancy and the accepted law

The contribution of proper prime powers to (3) is \(O(\sqrt H(\log H)^2)\), by summing over all exponents \(2\le a\le\log_2 H\) and bases up to \(H^{1/a}\). Partial summation with \(1/\log x\), using (3) on every prefix, now gives an unweighted prime sum \(O(H^{15/16}(\log H)^C)\). Omitting primes dividing \(N\) drops at most two summands for sufficiently large \(H\), since \((H/2)^3>N\). The prime number theorem gives \(|{\cal P}_N|\asymp H/\log H\). The normalized \(j\)-th exponential sum under the stated law thus has absolute value \(O(H^{-1/16}(\log H)^C)\), after increasing \(C\). The Erdős–Turán inequality with \(J=\lfloor H^{1/32}\rfloor\) bounds interval discrepancy by a constant times \(1/(J+1)+\sum_{j=1}^J j^{-1}|\mathbb E e(jN/\ell)|\), giving (1). The bound also applies to closed arcs by enlargement and limits. [Erdős–Turán inequality](https://matwbn.icm.edu.pl/ksiazki/aa/aa74/aa7415.pdf#page=1)

To realize the prescribed law with a known factorization of \(d\), draw \(d\) uniformly with its factorization from \([H,3H]\cap\mathbb Z\). Put \(\ell=\operatorname{round}(N/d)\), and accept exactly when \(\ell\in{\cal P}_N\) and \(d=\operatorname{round}(N/\ell)\). Each \(\ell\in{\cal P}_N\) gives one admissible \(d\) in the proposal range for sufficiently large \(H\). This \(d\) is unique since \(\ell\) is odd, and \(|N/d-\ell|\le\ell/(2d)<1/2\) verifies the reverse rounding. The accepted primes are therefore exactly uniform, and independent restarts give independent draws. Uniform factored sampling on this interval takes expected polynomial bit work by constant-probability rejection from \([1,3H]\). Membership checks use only integer arithmetic and primality testing. The expected number of proposals per accepted draw is \((2H+1)/|{\cal P}_N|=\Theta(\log H)\). [Kalai, *Generating Random Factored Numbers, Easily*](https://mit6875.github.io/FA23HANDOUTS/adam-kalai-generating-factored-numbers.pdf)

Finally let \(\|x\|\) denote distance to the nearest integer. Then \(|k|=\ell\|N/\ell\|\), with \(k\ne0\) because \(\ell\nmid N\). The events \(\|N/\ell\|\le 4R/(3H)\) and \(\|N/\ell\|\le2R/H\) bound \(\{|k|\le R\}\) from below and above. Applying (1) to the corresponding arcs gives (2). In the stated trial range take \(R=cH/T\). For sufficiently small fixed \(c>0\), the union bound from (2) makes the chance of any hit less than \(1/2\). For sufficiently large fixed \(c\), independence and \((1-x)^T\le e^{-Tx}\) make the chance of no hit less than \(1/2\). The additive discrepancy is \(o(1/T)\) in both comparisons. Thus the median bound concerns accepted draws, which take \(\Theta(T\log H)\) proposals in expectation. It estimates proximity of the sampled nonzero offsets to zero and supplies no angular reading at zero.
