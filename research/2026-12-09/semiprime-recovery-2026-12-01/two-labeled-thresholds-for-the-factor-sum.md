# Two labeled threshold readings for the factor sum

Let \(N=pq\), with primes \(3<p<q<2p\). Write \(X=\lceil\sqrt N\rceil\), let \(T,C\) be the least powers of 2 and 3 at least \(5X\), and let \(U\) be the least power of two exceeding \(64X^2\). All Fourier transforms on addresses use \(\hat f(k)=U^{-1}\sum_a f(a)e_U(-ka)\), where \(e_M(v)=\exp(2\pi i v/M)\). Two threshold comparisons on separately labeled rows give a bounded signal at \(k=p+q\). We quantify its strength against the surrounding frequencies using the actual nuisance-label law.

## The rows

Use \(b=10\lceil\log_2 U\rceil+10\) and \(J=b+40\lceil\log_2(2UTC)\rceil+40\). Convolve the indicator of \([-2X,2X]\cap\mathbb Z\) with one uniform integer interval of radius \(\lfloor X/8\rfloor\) and \(J\) uniform integer intervals of radius \(\lfloor X/(8J)\rfloor\). The resulting even window \(w\) equals one on \(|x|\le 7X/4\), vanishes outside \(|x|\le9X/4\), and has values in \([0,1]\).

For uniform independent \(\lambda=(c\bmod C,t\bmod T)\) define the real rows
\[
 A(a)=\sum_{2\nmid x} w(x)e_U(ax)e_C(cx)e_T(tN/x),\qquad
 B(a)=\sum_{3\nmid y} w(y)e_U(-ay)e_C(cN/y)e_T(ty).
\]
Modular division uses the inverse at that modulus. The address occurs in both rows. Averaging \(A\bar B\) enforces \(xy=N\bmod TC\); support makes this integer equality. The four surviving signed ordered pairs give \(4\cos(2\pi a(p+q)/U)\). Knowing \(p+q\) suffices to recover \(p,q\) by the quadratic formula.

Each row has a deterministic dyadic approximation \(\tilde A,\tilde B\) of error at most \(2^{-b}\), in polynomial bit time in \(\log N\). Use the smooth completion at the native prime power \(M=T,C\). For a linear twist \(\alpha\), the Fourier coefficients of its window have magnitude \(O((1+|h-\alpha M|_M)^{-2})\): the initial interval divided by \(M\) and the one wide normalized interval each give one inverse power, since \(M\asymp X\). The other normalized intervals have magnitude at most one. Beyond \(O(J)\) modes their product contributes a factor \(2^{-J}\). This gives an absolute bound on the full coefficient one-norm and makes the truncated evaluation accurate at the requested precision. For \(X=O(J)\) direct summation has the same polynomial price. The complete inverse sums are bounded by a constant times \(\sqrt{M\gcd(t,M)}\) for the binary row and \(\sqrt{M\gcd(c,M)}\) for the ternary row, by prime-power completion. Consequently, with \(g_2=\gcd(t,T),\,g_3=\gcd(c,C)\),
\[
 \|\tilde A\|_\infty\ll\sqrt{Xg_2},\qquad \|\tilde B\|_\infty\ll\sqrt{Xg_3}.
\]
The implementation may return any fixed certified dyadic approximation rule with the stated accuracy. The same rule is used for every comparison. [Native completion and unit-root lifting](crossed-modular-inverse-fourier-readings.md)

## Choosing thresholds without sorting

Order the \(U\) addresses by \((\tilde A(a),a)\), and independently form a second ordering by \((\tilde B(a),a)\) for the same \(\lambda\). Write \(I_{r,s}\) for the intersection of the first \(r\) addresses in the first order and the first \(s\) in the second. Set \(m_\lambda(k)=\max_{r,s}|\widehat I_{r,s}(k)|\). A random address \(u\) in the first order and an independent address \(v\) in the second select exactly uniform ranks \(r,s\in\{1,\ldots,U\}\). Membership at a requested address costs two comparisons with their row values, including the address tie breakers.

On input lag \(h\), draw \(\lambda,u,v,a\) and return \(I_{r,s}(a)I_{r,s}(a+h)\). Its mean \(F(h)\) satisfies
\[
 \frac1{64}\mathbb E_\lambda m_\lambda(k)^4
 \ \le\ \hat F(k)=\mathbb E_{\lambda,r,s}|\widehat I_{r,s}(k)|^2
 \ \le\ \mathbb E_\lambda m_\lambda(k)^2.
\]
Indeed changing the ranks changes the coefficient by at most \((|\Delta r|+|\Delta s|)/U\). On each axis at least a fraction \(m/4\) of ranks lie within \(mU/4\) of an optimal positive rank, where \(m=m_\lambda(k)>0\). These choices give a coefficient at least \(m/2\) in absolute value. Thus a large coefficient available from thresholds in these two orderings survives polynomially in the random-threshold observable. The worker need not know which thresholds attain it.

## The size of the shared response

Let \(S_\lambda(k)=\widehat{A\bar B}(k)\). For integers \(1.9X\le k\le2.2X\), it is a sum over \(x+y=k\), since the address grid has no wrap on the support. Label orthogonality gives
\[
 \mathbb E_\lambda |S_\lambda(k)|^2\gg X .
\]
Indeed pairs with the same two phase labels contribute nonnegative products of window weights. The diagonal alone contains \(\gg X\) terms of weight one with \(|x-k/2|\le X/10,\ 2\nmid x,\ 3\nmid(k-x)\).

This energy persists for \(g_2g_3\le G\) with a sufficiently large absolute constant \(G\). To see this, condition on \(d_2\mid t,d_3\mid c\), for prime powers \(d_2\mid T,d_3\mid C\) including 1. Put \(A_0=T/d_2,B_0=C/d_3\). With \(y=k-x,\ y'=k-x'\), the two congruences for equal tags become
\[
 (x'-x)(x'-N/x)=0\bmod A_0,\qquad
 (x'-x)(x'-(k-N/y))=0\bmod B_0.
\]
For two roots \(r,s\) of this factored congruence modulo \(\ell^m\), every solution lies in at most two classes modulo \(\ell^m/h\), where \(h=\ell^{\min(v_\ell(r-s),\lfloor m/2\rfloor)}\). If the root difference has valuation below \(m/2\), one factor must have valuation at least \(m-v_\ell(r-s)\); otherwise one has valuation at least \(\lceil m/2\rceil\). Use \(h=1\) at modulus 1. CRT therefore bounds the number of possible \(x'\) at fixed \(x\) by \(O(1+Xh_2h_3/(A_0B_0))\).

Summing \(h_2h_3\) costs \(O(X\log^2(2X)+\sqrt{A_0B_0})\). Expand each \(h_\ell\) upwards by the sum of \(\ell^i\) over its divisors. For fixed \(i,j\) the conditions are \(x^2=N\bmod 2^i,\ (k-x)^2=N\bmod3^j\), with at most eight CRT classes since \(N\) is a unit. Their count is \(O(1+X/(2^i3^j))\). Summing the resulting terms up to the two half-exponents gives the claim. The conditional second moment is therefore \(O(X+d_2d_3\log^2(2X))\), using \(A_0B_0\asymp X^2/(d_2d_3)\). For the exceptional labels sum this bound over \(d_2d_3>G\) with weights \(1/(d_2d_3)\). The result is
\[
 O\bigl(X(1+\log G)/G+\log^4(2X)\bigr),
\]
since \(\sum_{2^i3^j>G}2^{-i}3^{-j}=O((1+\log G)/G)\). Choosing \(G\) large and then \(X\) large proves the asserted lower bound on the remaining labels. It also holds with rounded rows because the uniform product error is \(O(X2^{-b})\).

On these remaining labels the signed prefix expansion of each rounded row has total absolute mass at most three times its supremum, including its constant term. Multiplying the expansions gives \(|\widehat{\tilde A\tilde B}(k)|\ll_G X\,m_\lambda(k)\). Consequently \(\mathbb E m_\lambda(k)^2\gg 1/X\) and the rank sampler satisfies \(\hat F(k)\gg X^{-2}\) throughout the interval.

A second sampler attains \(\gg1/X\) throughout the same interval. Draw \(\lambda\) uniformly. Use dyadic powers of two \(E_i\asymp\sqrt{Xg_i}\) that bound the corresponding rounded row, with a fixed absolute safety factor from the completion bound. Choose independent uniform thresholds in \([-E_i,E_i]\) for each row, and use the signs of the two comparisons at address \(a\); call their product \(D(a)\). Choose the threshold using a finite integer grid (or lazily reveal uniform bits) so that the conditional mean of the sign is the rounded row divided by \(E_i\). Use the same thresholds at \(a+h\), and return \(D(a)D(a+h)\). The coefficient of its mean is \(\mathbb E|\hat D(k)|^2\). By Jensen conditional on each \(\lambda\), this dominates
\[
 \mathbb E_\lambda\frac{|\widehat{\tilde A\tilde B}(k)|^2}{E_2^2E_3^2}\gg\frac1X,
\]
using only \(g_2g_3\le G\) in the lower bound. All comparisons and sampling take expected polynomial bit time.

For \(q<2p\), \(p+q\in[1.9X,2.2X]\) at large \(N\). There are \(\Theta(X)\) frequencies in this interval. The nonnegative coefficients of the sign autocorrelation sum to one by Parseval. Thus \(1/X\) is the largest possible order for a lower bound shared by every frequency in the interval. A coefficient of order \(\exp[-O((\log N)^{1/4}(\log\log N)^{3/4})]\) specifically at \(p+q\) would support a quarter-time heavy-frequency search. The argument here supplies a background level. Whether the arithmetic of \(p+q\) produces that larger contrast in the two labeled orderings remains open. [Related factor-sum reading](one-dark-parity-reading-and-the-factor-sum.md)

## An isolated cosine and its optimal single-draw gain

There is also a pure cosine observable using just these two rows. Let \(P(a,\lambda)=A(a)\overline{B(a)}\) and let \(\mu\) be the uniform label law. Use deterministic powers of two \(E_i(g_i)\asymp\sqrt{Xg_i}\) bounding the *exact* real rows. The absolute constants can be fixed from the geometric-series and native complete-sum estimates. Define \(H(\lambda)=E_2E_3\) and \(H_0=\mathbb E_\mu H\). Since \(\Pr(\ell^j\mid r)=\ell^{-j}\) at each native prime power, \(\mathbb E\sqrt{g_i}=O(1)\). Independence gives \(H_0\asymp X\). The integer class sizes and envelopes give \(H_0\) explicitly and allow exact sampling from \(\nu(\lambda)=\mu(\lambda)H(\lambda)/H_0\) using a table of valuations at each prime.

At the requested address \(a\), draw one such label. Draw two independent signs with respective conditional means \(A(a)/E_2\) and \(B(a)/E_3\); return their product. Its mean is exactly
\[
      4H_0^{-1}\cos(2\pi a(p+q)/U).
\]
The dyadic row comparisons with the fixed window can be made exact in expected polynomial bit time. First compute to error \(2^{-b}\). If a uniform binary fraction remains within the error interval for the comparison, directly tabulate the rational window and refine the row with extra precision. This exceptional event costs \(O(2^{-b})\) in probability and the tabulation costs \(O(JX^2\operatorname{poly}(\log N))\) bit operations. For the same fixed window, the probability of needing more than \(v\) bits after obtaining \(v\)-bit accuracy is \(O(2^{-v})\). The choice of \(b\) pays the expected cost. [Exact comparisons with Fourier rows](swap-test-for-the-factor-sum.md)

The order \(1/X\) is sharp for a class of single-draw estimators that includes proposals allowed to depend on the requested address and the input. Indeed, sum the bounded-\(g_2g_3\) second-moment estimate above over the \(\Theta(X)\) distinct central frequencies. Parseval gives
\[
  \mathbb E_{a,\mu}\mathbf1_{g_2g_3\le G}|P(a,\lambda)|^2\gg X^2 .
\]
On these same labels \(|P|\ll_G X\), so \(\mathbb E_{a,\mu}|P|\gg X\). Suppose a proposal \(\nu_a\) uses one sampled label and preserves each individual summand by importance weighting. Even allowing extra randomization, a real return \(Y\) with conditional mean \(\mu(\lambda)P(a,\lambda)/\nu_a(\lambda)\) must satisfy
\[
   \mathbb E_{a,\nu_a}Y^2
       \ \ge\ \mathbb E_a\big(\mathbb E_\mu |P(a,\lambda)|\big)^2
       \ \gg\ X^2 .
\]
As usual \(\nu_a\) must cover every nonzero summand. Conditional Jensen and Cauchy–Schwarz give the first inequality. The unscaled mean is bounded by four, and scaling the constructed sign by \(H_0\) attains the matching \(O(X^2)\) second moment. Likewise, if \(|Y|\le1\) and its conditional mean uses a fixed common gain \(g\) times the same importance weight, then \(|g|\mathbb E_\mu|P(a,\lambda)|\le1\) at every address. Thus \(|g|=O(1/X)\), including for address-dependent proposals. For scale, guessing a single candidate uniformly from \(1,\ldots,3X\), testing its discriminant, and emitting a sign of mean \(\cos(2\pi ak/U)\) on success or a fair sign on failure gives cosine amplitude \(1/(3X)\) by an elementary search.

This optimality statement depends on preserving each summand. It leaves open whether several observed labels can be combined to cancel noise before normalization. If only the output bits of the cosine experiment are retained, a separate limit follows directly for adaptive address choices. With fresh label and sign coins at each query, the one-bit relative entropy against a fair coin is at most its squared bias. The relative entropy of an \(m\)-query transcript is at most \(16m/H_0^2\) by the chain rule, so its total variation distance from a fair-coin transcript with the same public computation is \(O(\sqrt m/X)\). The two experiments may still use \(N\) in exactly the same way. This is a bound on extra information carried by those bits.
