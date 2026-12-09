# The difference between the rough abundance count ratio and the minimum ratio

Let \(0<c_1<c_2<1\) be fixed. On the shell \([X,2X)\), use one positive integer cutoff \(R\) with \(c_1\sqrt{\log X}\le R\le c_2\sqrt{\log X}\). For the divisor sum \(\sigma\) and the Dedekind function \(\psi(n)=n\prod_{p\mid n}(1+1/p)\), let \(H_F(X,R)\) count the integers in the shell with least prime factor at least \(R\) and \(F(n)>2n\). Let \(M_F(R)\) be the smallest such rough and strictly abundant integer over all sizes. Put \(y=R^2\), \(\ell=\log y\), \(s_0=y\ell\), and \(G=\pi^2/6\). As \(X\to\infty\),
\[
 \log\frac{H_\sigma(X,R)}{H_\psi(X,R)}
  -\log\frac{M_\psi(R)}{M_\sigma(R)}
 =\bigl((3\sqrt2-2)G+o(1)\bigr)\frac{R}{\ell^2}.                 \tag{1}
\]
The shift of the fitted prime-product parameter gives a negative term on this scale. The smoothing of the square-prime threshold gives a larger positive term.

## Two bounds at the fitted parameters

Write \(a_{pj}=\log(F(p^j)/p^j)\) and \(a_p=a_{p1}=\log(1+1/p)\). Use the finite product \(Z_F(s)=\prod_{R\le p\le Y}\sum_{j=0}^{J_p}\exp(sa_{pj})/p^j\), where \(Y=\operatorname{bitlen}(2X)^3\asymp y^3\) and \(J_p=\lfloor\log_p(2X)\rfloor\). Its logarithmic derivative \(\mu_F(s)\) is the expected sum of the local marks \(a_{pj}\) under the independent normalized local laws. The integer \(s_F\) of the fixed-shell sampler satisfies \(|\mu_F(s_F)-\log2|\le1/y\). Put \(D(s)=\log Z_\sigma(s)-\log Z_\psi(s)\). The upper shell bound at either parameter and the lower bound at the parameter of the corresponding function give
\[
 D(s_\sigma)-O(\ell)\le \log (H_\sigma/H_\psi)
                        \le D(s_\psi)+O(\ell).                   \tag{2}
\]
The subcritical margins in the hypothesis are the ones used for these lower bounds. [Exact fixed-shell sampler](exact-sampling-of-rough-abundant-integers.md) · [Comparison at either tilt](effect-of-prime-squares-on-rough-abundance-counts.md#comparing-at-either-tilt)

Define the sum of positive parts
\[
 B(s)=\sum_{R\le p\le2R}\left(s/p^2-\log p\right)_+ .
\]
The fractional minimum comparison and the integer rounding bound give, for every fixed \(A>0\),
\[
               \log(M_\psi/M_\sigma)=B(s_0)+O_A(R/\ell^A).       \tag{3}
\]
Indeed the two fractional prices may both be replaced by \(s_0\) at this accuracy, the higher exponents beyond two have no positive excess, and replacing the second log increment by \(p^{-2}\) costs \(O(\ell)\). Equivalently, replace the integral in the minimum formula by this prime sum by partial summation. Throughout we use \(\pi(z)=\operatorname{Li}(z)+O_A(z/(\log z)^A)\) for every fixed \(A\). [Difference between the exact minima](rough-prime-cutoffs-and-the-first-abundant-integer.md#the-difference-between-the-exact-minima) · [Johnston and Yang, quantitative prime number theorem](https://arxiv.org/abs/2204.01980)

## The next term of the first-prime mean

Take \(s=y(\ell+a/\ell)\) with \(a\) in a fixed bounded interval. Start with marks at exponents zero and one, with the probability of exponent one equal to \(q_p=(1+\exp[-s a_p+\log p])^{-1}\). Replacing the full mean by \(\sum_{R\le p\le Y}a_p q_p\) costs \(O(R^{-1})\). To see this, for every positive exponent the difference from \(a_p\) is \(O(p^{-2})\), summing to \(O(R^{-1})\). Below \(y^{2/3}\), the increase in the probability of a positive exponent is at most \(1-q_p\ll\exp(-c y^{1/3}\ell)\). Above \(y^{2/3}\), the ratio of the exponent-two weight to the exponent-one weight, and every later consecutive ratio, are \(O(1/p)\). The resulting inclusion change times \(a_p\) costs \(O(\sum_{p>y^{2/3}}p^{-2})\). These bounds hold for both functions.

Subtract the step sum \(\sum_{R\le p\le y}a_p=\log2+O_A(\ell^{-A})\). Below \(y/2\) the omitted Bernoulli probability is \(O(y^{-0.9})\), and above \(2y\) we have \(q_p\ll y^{0.6}/p\). Both outside ranges contribute \(o(\ell^{-3})\) to the difference of means. On \([y/2,2y]\), partial summation replaces the prime sum by the integral with density \(dx/\log x\), with error \(O_A(\ell^{-A})\), since the product \(a_x q_x\) is decreasing and of size \(O(1/y)\), and the weighted step has variation of that same order. One may replace \(a_x\) by \(1/x\) in the integrand and the logit with error \(o(\ell^{-3})\) in the mean, since \(|a_x-1/x|=O(y^{-2})\) here and \(s=O(y\ell)\).

Set \(v=(x/y-1)\ell\), \(q(v)=(1+e^v)^{-1}\), \(K(v)=-q'(v)\), and \(S(v)=\mathbf1_{v\le0}\). For \(|v|\le C\log\ell\), elementary expansions give
\[
 \begin{split}
 s/x-\log x
    &=-v+(a+v^2-v)/\ell+O_C((1+|v|)^3/\ell^2),\\
 \frac{dx}{x\log x}
    &=\ell^{-2}\bigl(1-v/\ell+O_C((1+|v|)^2/\ell^2)\bigr)\,dv .
 \end{split}
\]
The logistic deviation from the step on the rest of the central range is \(O(e^{-c|v|})\) by its logit's derivative. Choose \(C\) large enough that this tail is \(o(1/\ell)\) in the integral scaled by \(\ell^2\). On the truncated range the integrated Taylor remainders after this scaling are \(O_C((1+\log\ell)^5/\ell^2)=o(1/\ell)\). Thus the order \(\ell^{-2}\) coefficient of the mean correction is \(\int_{\mathbb R}(q-S)=0\), and the order \(\ell^{-3}\) coefficient is
\[
 \int_{\mathbb R}\left[(a+v^2-v)K(v)-v(q(v)-S(v))\right]dv
      = a+G .
\]
In fact \(K\) is even with unit mass and \(\int v(q-S)=2\int_0^\infty v/(1+e^v)\,dv=G\), by the alternating series. Integration by parts on the two half-lines then gives \(\int v^2 K=2G\). This proves \(\mu_F(s)=\log2+(a+G+o(1))/\ell^3\). For any fixed \(\epsilon>0\), choose \(a=-G\pm\epsilon\). The two resulting means bracket the full interval \([\log2-1/y,\log2+1/y]\) for large \(y\). Monotonicity of the finite-product mean therefore gives
\[
                    s_F=s_0-(G+o(1))y/\ell                       \tag{4}
\]
for both functions.

## The square-prime correction

Use either fitted \(s\) in (4). On \([R,2R]\) the common first weight \((1+1/p)^s/p\) grows at least exponentially in \(R\) uniformly. For \(\sigma\) the second-to-first ratio is \(\exp(s\log(1+1/[p(p+1)])-\log p)\), and every later ratio is at most \(2/p\). For \(\psi\) each ratio after the first equals \(1/p\). The local log ratio of partition factors is consequently \(\log(1+\exp(s/p^2-\log p))+O(1/p+s/p^3)\). The sum of these errors is \(O(\ell)\), using even the integer sum for \(p^{-3}\). For \(p>2R\) the second-to-first ratio for either function is at most \(y^{0.26}/p\), with later ratios at most \(2/p\). The nonnegative local log difference sums there to \(O(y^{0.26}\log Y)=o(R/\ell^2)\). The largest prime considered is \(Y\). Hence, with \(g_s(x)=s/x^2-\log x\),
\[
 D(s)=B(s)+\sum_{R\le p\le2R}\log(1+e^{-|g_s(p)|})
                  +o(R/\ell^2).                                  \tag{5}
\]

For every \(u\) between \(s\) and \(s_0\), the positive root \(Q_u\) of \(u/Q_u^2=\log Q_u\) satisfies \(Q_u/R\to\sqrt2\) uniformly. Integrating the slope of each positive part, with equality at a single parameter irrelevant to its integral, gives
\[
 B(s)-B(s_0)=\int_{s_0}^{s}\sum_{R\le p<Q_u}p^{-2}\,du
    =\bigl(-2G(1-1/\sqrt2)+o(1)\bigr)R/\ell^2 .                  \tag{6}
\]
Here partial summation gives the inner sum \((2(1-1/\sqrt2)+o(1))/(R\ell)\) uniformly, and (4) gives the signed integration length.

For the remaining sum, write \(Q=Q_s\), \(d=2\log Q+1\), and \(v=(p-Q)d/Q\). The derivative \(g_s'(Q)=-d/Q\), so on any bounded \(v\)-interval we have \(g_s(p)=-v+o(1)\) uniformly. Throughout \([R,2R]\) the magnitude of this derivative is comparable to \(d/Q\), giving the summable envelope \(e^{-c|v|}\) for the summand. Each fixed \(v\)-interval has prime count asymptotic to its length times \(Q/(d\log Q)\), and each unit bin has prime count \(O(Q/(d\log Q))\), by the quantitative prime number theorem. Since \(Q/(d\log Q)\sim2\sqrt2 R/\ell^2\), the second term on the right of (5) equals
\[
 (2\sqrt2+o(1))\frac{R}{\ell^2}
          \int_{\mathbb R}\log(1+e^{-|v|})\,dv
            =(2\sqrt2 G+o(1))\frac{R}{\ell^2}.                   \tag{7}
\]
The integral is \(2\sum_{m\ge1}(-1)^{m+1}/m^2=G\). Inserting (6) and (7) into (5) gives the same correction at both ends of (2). The error \(O(\ell)\) there is \(o(R/\ell^2)\). Subtraction of (3) now proves (1).

## A fixed cutoff at the product-size boundary

Let \(R\) remain fixed throughout each interval \([X,2X)\), with \(R\to\infty\). Write \(y=R^2,\ \ell=\log y,\ n_0=y/\ell^2,\ G=\pi^2/6\), and suppose that \(\log X=y+(\lambda+o(1))n_0\) for a fixed \(\lambda>0\). Put \(t_*=\max(1,\sqrt{G/\lambda})\) and \(c_2=3-2\sqrt2\). Then
\[
 \log(H_\sigma/H_\psi)=(t_*c_2+o(1))R.                         \tag{E1}
\]
A single pair of finite tilt parameters, computable from the Dedekind or squarefree local law, also approximates this log ratio with additive error \(O_\lambda(\ell^2)\). In the range \(0<\lambda<G\) the difference between the size parameters selected by the two samplers satisfies
\[
 t_\sigma-t_\psi
   =-\left(\frac{c_2 t_*^3}{2G}+o(1)\right)\frac{\ell^2}{R}.    \tag{E2}
\]
The estimates below use the finite prime laws, parameter search, covariance bounds and prime-completion estimate of the [two-parameter sampler](exact-rough-abundance-sampling-at-the-product-size-boundary.md).

### Comparing the finite products

Take \(0<\lambda_0<\lambda\) and \(T>1\) fixed with \(G/T^2<\lambda_0\). Use the same constants \(b_0,K\) in the parameter searches for both functions, enlarging them as needed for the squarefree law \(j=0,1\). Put \(L=\operatorname{bitlen}(2X),\ Y=L^3,\ J_p=\lfloor\log_p(2X)\rfloor\), and \(a^F_{pj}=\log I_F(p^j)\). For \(R\le p\le Y,\ 0\le j\le J_p\), give exponent \(j\) weight \(w^F_{pj}=\exp(s a^F_{pj})p^{-tj}\). Write \(Z_F(s,t)=\prod_p\sum_jw^F_{pj}\). In the product probability law let \(A=\log I_F(D),\ B=\log D\) for \(D=\prod p^{j_p}\), and define
\[
 U=yA,\qquad H=B-\ell U,\qquad V=(U,H),\qquad
 \eta=(\nu,\tau)=((s-ty\ell)/y,-t).
\]
The logarithm of the unnormalized probability weight is \(\eta\cdot V\). All derivatives below use the exact analytical weights at the returned parameters.

Write \(u_*=y\log2+b_0,\ z_*=\log X-K\ell,\ h_*=z_*-\ell u_*\). The sampler returns \(|\mathbb E U-u_*|\le1\). If \(t>1\) it also returns \(|\mathbb E B-z_*|\le2\ell\). At \(t=1\) it guarantees \(\mathbb E B\le z_*+2\ell\). Its abundance matching gives \(\nu=o(1)\), uniformly in \(1\le t\le T\). At the exactly matched abundance, \(\mathbb E B=y+(G/t^2+o(1))n_0\) uniformly. The bounded tolerance on \(U\) changes \(s\) by \(O_T(\ell^2)\) and the mean of \(B\) by \(O_T(\ell)\), using the sampler's bounds for \(\operatorname{Var}A\) and \(\operatorname{Cov}(A,B)\). It follows that every returned \(t\) tends to \(t_*\). When \(\lambda>G\) the first search at \(t=1\) succeeds for large \(R\). When \(\lambda<G\) the size constraint forces \(t>1\). These parameter conclusions also hold on restricting the analytical law to \(j\le1\). The Bernoulli transition estimates, covariance estimates and search in the cited sampler then apply directly.

At its own pair \((s_F,t_F)\), the prime-completion lower bound gives
\[
 \log H_F\ \ge\ t_F\log X-s_F\log 2+\log Z_F(s_F,t_F)-O_T(\ell).
\]
For \(t=1\) this lower bound uses only an upper cutoff on \(D\). For \(t>1\) the sampler's bounded box also ensures \(D\ge X/y^{O_T(1)}\), paying the factor \(D^{t-1}\) in its lower count. At either returned pair, either function has the upper bound
\[
 H_F\ \le\ C_T X^t\,2^{-s} Z_F(s,t).
\]
Indeed the omitted prime factors above \(Y\) contribute at most \(2sL/Y=o(1)\) to the multiplied log abundance of a rough input. Expand the remaining \(I_{\rm tr}(n)^s\) in divisors using nonnegative local increments \(g_p(0)=1,\ g_p(j)=e^{s a^F_{pj}}-e^{s a^F_{p,j-1}}\). For \(d\le2X\) bound the number of multiples by \(2X/d\le(2X/d)^t\), then enlarge the sum to the full finite product using \(g_p(j)\le e^{s a^F_{pj}}\). This argument allows cross-evaluation, including \(t=1\). In particular, writing \(\Delta(\eta)=\log Z_\sigma(s,t)-\log Z_\psi(s,t)\),
\[
 \Delta(\eta_\sigma)-O_T(\ell)\ \le\ \log(H_\sigma/H_\psi)
 \ \le\ \Delta(\eta_\psi)+O_T(\ell).                              \tag{E3}
\]

For \(p=Rx,\ 1\le x\le2\), the first weight \(w_1\) grows at least as \(\exp(cR\ell)\). At either returned pair the second-to-first log ratio for \(\sigma\) is
\[
 s\log(1+1/[p(p+1)])-t\log p
       =t(x^{-2}-1/2)\ell-t\log x+o(1).
\]
For \(\psi\) the second-to-first ratio is \(p^{-t}\). Every subsequent ratio for either function is at most \(2/p\), since \(s=O_T(y\ell)\) and the abundance increment at levels \(j\ge3\) is \(O(p^{-3})\). Thus the local log difference equals \(t\ell(x^{-2}-1/2)_++O_T(1)\). Above \(2R\), throughout the larger strip \(|\nu|\le1,\ 1\le t\le T\), the second-to-first ratio is
\[
 \le e^{s/p^2}/p^t\le(y^{0.26}/p)^t\le y^{0.26}/p .
\]
The finite tail through \(Y=O(y^3)\) contributes \(O_T(y^{0.26}\ell)=o(R)\) to \(\Delta\). The prime number theorem on the fixed \(x\)-interval gives \(2tR\int_1^{\sqrt2}(x^{-2}-1/2)\,dx+o(R)=(t c_2+o(1))R\). Applying (E3) gives (E1).

### Using a common pair

In the convex parameter strip the mean map \(m_F=\mathbb E_F V=\nabla_\eta\log Z_F\) has Jacobian \(\operatorname{Cov}_F(V)\) between \(c_T n_0\,{\rm Id}\) and \(C_T n_0\,{\rm Id}\) by (5) of the sampler. The same proof works for the squarefree Bernoulli law. At any common point in the strip the difference between any two of the three mean vectors is \(O_T(R)\) in norm. Here are explicit bounds for this comparison.

Compare each full law to the squarefree law at a prime, with \(q_1=w_1/(1+w_1)\), first mark \(V_1=(ya_{p1},\log p-y\ell a_{p1})\) and full-law probability \(P_2=\Pr(j\ge2)\). Its change of local mean equals
\[
 P_2\big((1-q_1)V_1+\mathbb E[V_j-V_1\mid j\ge2]\big).
\]
The conditional expected absolute increment is \(O_T(1)\) in the first coordinate and \(O_T(\ell)\) in the second, since \(y/p^2\le1,\ \log Y=O(\ell)\) and subsequent weight ratios are at most \(2/p\). Below \(y/4\), \((1-q_1)\ll_T y^{-5/2}\) and \(\|V_1\|=O(R\ell)\). Above \(y/4\), \(\|V_1\|=O(\ell)\) and \(P_2=O_T(1/p)\). For \(2R<p<y/4\) use \(P_2=O(y^{0.26}/p)\). Thus all \(p>2R\) together contribute \(O_T(y^{0.26}\ell^2+1)=o(R/\ell)\) to the mean difference. The \(O(R/\ell)\) primes of \([R,2R]\) contribute \(O_T(R/\ell)\) in the first coordinate and \(O_T(R)\) in the second.

To include the boundary \(t=1\), write \(m_F(\eta_F)=(u_*,h_*)+e_F-(0,d_F)\), where \(\|e_F\|=O_T(\ell),\ d_F\ge0\), and \(d_F=0\) unless \(\tau_F=-1\). This is precisely the two search tolerances above. For a second law \(E\), put \(w=\eta_F-\eta_E\). The one-sided residual has the sign
\[
 (\tau_F-\tau_E)(-d_F+d_E)\le0.
\]
For example, when \(d_F>0\) one has \(\tau_F=-1\ge\tau_E\). Strong monotonicity along the segment and the common-point mean comparison give
\[
 c_T n_0\|w\|^2
 \le w\cdot[m_F(\eta_F)-m_F(\eta_E)]
 \le O_T(R+\ell)\,\|w\|.
\]
This proves \(\|\eta_F-\eta_E\|=O_T(\ell^2/R)\), even when the two searches choose different branches at \(\lambda=G\). The gradient of \(\Delta\) is the common-point difference \(m_\sigma-m_\psi=O_T(R)\). Hence for the computed Dedekind or squarefree pair \(\bar\eta\),
\[
 \log(H_\sigma/H_\psi)=\Delta(\bar\eta)+O_T(\ell^2).              \tag{E4}
\]
The two finite products can be evaluated there to additive unit accuracy in their logarithms using polynomial work in \(\log X\), by the finite tables and precision bounds of the sampler. Formula (E4) estimates the count ratio on the logarithmic scale. Exact sampling uses the separate mean-matching tolerances of its own law.

### Size-parameter displacement in the interior

Suppose \(0<\lambda<G\). Both searches are interior for large \(R\). At any point with \(t=t_*+o(1),\ \nu=o(1)\), the preceding local estimates sharpen to
\[
 m_\sigma(\eta)-m_\psi(\eta)=(o(R),-(c_2+o(1))R).                 \tag{E5}
\]
On \(p=Rx\) the extra second-exponent mark for \(\sigma\) has coordinates \(x^{-2}+o(1),\ \ell(1/2-x^{-2})+O_T(1)\). Off any fixed neighborhood of \(\sqrt2\), its probability tends uniformly to \(\mathbf1_{x<\sqrt2}\). Higher levels have conditional probability \(O(1/p)\) and a geometric tail, and the Dedekind square has probability \(O(1/p)\). A neighborhood of width \(\epsilon\) around \(\sqrt2\) contributes \(O_T(\epsilon R)+o(R)\). First apply the prime number theorem, then let \(\epsilon\downarrow0\). The second-coordinate coefficient is \(2\int_1^{\sqrt2}(1/2-x^{-2})\,dx=-c_2\). The estimates for \(p>2R\) above are uniform on the segment joining the two pairs.

On this same segment, for either full law,
\[
 n_0^{-1}\operatorname{Cov}_F(V)\ \longrightarrow\
 \begin{pmatrix} 1/t_* & 0 \\ 0 & 2G/t_*^3\end{pmatrix}.          \tag{E6}
\]
For bounded \(v=(p-y)\ell/y\) the first mark tends uniformly to \((1,v)\) and its Bernoulli variance tends to \(k(t_*v)\), where \(k(z)=e^z/(1+e^z)^2\). Prime counts on fixed \(v\)-intervals divided by \(n_0\) tend to their lengths. The sampler's centered second-moment tail estimates apply outside fixed \(|v|\), with central tails bounded after normalization by a constant times \(\sum_{j\ge |v|-1}(1+j)^2e^{-cj}\). Its equation (1) also bounds the sum of squared higher-mark errors by \(o(n_0)\). Center these errors prime by prime and use Cauchy–Schwarz with the \(O(n_0)\) sum of first-mark variances to bound the cross covariance by \(o(n_0)\). The resulting limit is the integral of \((1,v)(1,v)^{\mathsf T}k(t_*v)\). Evenness gives the zero entry and \(\int z^2 k(z)\,dz=4\int_0^\infty z/(1+e^z)\,dz=2G\). These estimates are uniform on the segment because its two endpoints have \(t\to t_*,\ \nu\to0\).

Now \(m_\sigma(\eta_\sigma)-m_\psi(\eta_\psi)=O_T(\ell)\) by the interior tolerances. Integrating the \(\sigma\)-Jacobian from \(\eta_\psi\) to \(\eta_\sigma\) and using (E5) at \(\eta_\psi\) gives a right side \((o(R),(c_2+o(1))R)\). Equation (E6) inverts the integrated Jacobian after division by \(n_0\). Since \(\tau=-t\), its second coordinate yields (E2). For \(\lambda>G\) both size parameters equal one eventually. At \(\lambda=G\) the two one-sided size residuals can intervene, and the bound \(O_T(\ell^2/R)\) continues to hold.


### A correction computed at the Dedekind pair

Put \(V_0=(y\log2,\log X-\ell y\log2)\) and \(\Phi_F(\eta)=\log Z_F(\eta)-\eta\cdot V_0\). Let \(\bar\eta=\eta_\psi\). Intersect the box \(\|\eta-\bar\eta\|_\infty\le\ell^3/R\) with the parameter strip \(1\le t\le T,\ |\nu|\le1\). Minimize the following quadratic over displacements \(b\) that keep \(\bar\eta+b\) in the intersection,
\[
 J=\min_b\left[(m_\sigma(\bar\eta)-V_0)\cdot b
       +\tfrac12 b^{\mathsf T}\operatorname{Cov}_\sigma(V;\bar\eta)b\right].
\]
Then
\[
          \log(H_\sigma/H_\psi)=\Delta(\bar\eta)+J+O_\lambda(\ell).     \tag{E7}
\]
The pair-distance bound puts \(\eta_\sigma\) in this box for large \(R\). The cross-evaluated divisor upper bound applies throughout the strip, since it uses only \(s=O_T(y\ell),\ s\ge0,\ t\ge1\) and nonnegative divisor increments. The lower bound at \(\eta_\sigma\) is within \(O_T(\ell)\). Hence \(\min_{\rm box}\Phi_\sigma=\log H_\sigma+O_T(\ell)\). The third directional derivatives of \(\log Z_\sigma\) on unit vectors are bounded by the sum of centered absolute third moments of the local vectors, \(O_T(n_0)\) on the strip. Replacing \(\Phi_\sigma\) by its Taylor quadratic costs \(O_T(n_0(\ell^3/R)^3)=O_T(\ell^7/R)=o(1)\) uniformly in value. The denominator satisfies \(\log H_\psi=\Phi_\psi(\bar\eta)+O_T(\ell)\). Subtraction proves (E7). Evaluating the finite moments and minimizing a two-variable positive quadratic on a rectangle take polynomial bit time for additive unit accuracy. Evaluate the unconstrained stationary point and the four side minima after clamping their approximate coordinates to the rectangle. This includes an approximation to the constrained minimizer, even when it lies on an edge or at a corner. The finite marks, box endpoints and inverse covariance norm have polynomial magnitude bounds, so polynomially many guard bits suffice.

For \(0<\lambda<G\) the unconstrained quadratic minimum is inside the box. Its displacement is \(O_T(\ell^2/R)\) since the gradient is \((o(R),-(c_2+o(1))R)\) by (E5) and the two interior tolerances. Both endpoints for \(t\) have positive margin at \(t_*\), and \(\nu=o(1)\). Inverting (E6) gives
\[
    \Delta(\eta_\psi)-\log(H_\sigma/H_\psi)
      =\left(\frac{c_2^2 t_*^3}{4G}+o(1)\right)\ell^2 .
\]
Thus the uncorrected common parameter overestimates the population ratio by a growing multiplicative factor. The clipped calculation also applies at \(\lambda=G\).
