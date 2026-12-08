# Shared lag estimates for spline band power

A two-arm signed record gives an exact estimate of the translation-averaged spline band power. A second estimator sums the common unit-lag contribution and uses one importance-sampled lag for the remainder. This removes the shared unit-lag noise and gives an explicit covariance for every pair of band estimates using the same draw. [Compact spline lifts](compact-lifts-by-cardinal-spline-weights.md) · [Physical-lift estimates from four-arm charts](shared-chart-lift-band-estimates.md)

Let \(N=pq\) have distinct odd primes and fix a good quadratic naming table selecting prime \(s\in\{p,q\}\). Write \(z_a=F_N(a/N)\), \(M_r\) for the translation-averaged power of the order-\(r\) compact spline, \(r\ge2\), and \(w_{2r}\) for the \(2r\)-fold convolution of \(\mathbf1_{[-1/2,1/2]}\). Put \(C_r=w_{2r}(0)\) and \(L=rN\). For a real interval weight \(W\) set
\[
 B_W=\int_0^1 W(\xi)M_r(\xi)\,d\xi,\qquad
 a_\ell(W)=w_{2r}(\ell/N)\int_0^1 W(\xi)e(\ell\xi)\,d\xi ,
 \qquad e(v)=\exp(2\pi i v).
\]
The coefficients vanish outside \([-L,L]\). Linear combinations of intervals are handled by linearity, charging their intervals in all evaluations.

## A two-arm record and its covariance

The exact grid power \(|z_a|^2\) is \(A_0(a/N)\overline{F_N(a/N)}\), since \(A_0=F_N\) wherever \(F_N\ne0\). Draw a uniform word \(b\) and independent uniform \(y,z\bmod N\), and return \(R=y^2-u_b z^2\bmod N\) and \(\sigma=\sigma_b\). At an odd prime \(l\), the count of pairs at \(h\) is \(l+\chi_l(u_b)c_l(h)\), where \(c_l(h)=l\mathbf1_{l\mid h}-1\). For square \(u_b\) this follows by factoring into two linear coordinates. For nonsquare \(u_b\), the norm from the quadratic finite field gives \(l+1\) points at a nonzero value and one at zero. The good table makes the local signs independent fair signs, with \(\sigma_b=\chi_s(u_b)\). Thus \(R\) is uniform and
\[
 d(\ell):=\mathbb E[\sigma\mid R=\ell\bmod N]
             =\mathbf1_{s\mid\ell}-1/s .
\]
Fourier inversion identifies this with the unnormalized transform of \(|z_a|^2\). Periodizing the spline displacement gives the Fourier coefficient \(N^{-1}w_{2r}(\ell/N)d(\ell)\) of \(M_r\). Thus
\[
                        N B_W=\sum_{\ell=-L}^L a_\ell(W)d(\ell).             \tag{1}
\]

For a literal shared-record estimate, let \(K_W(h)=\operatorname{Re}\sum_{\ell\equiv h\bmod N}a_\ell(W)\). The output \(\sigma K_W(R)\) is unbiased for \(B_W\), with \(O(r)\) aliases evaluated per band. For two bands the exact covariance from the same record is
\[
  \frac1N\sum_{h\bmod N}K_W(h)K_V(h)-B_W B_V .
\]
For an interval \(|a_\ell|\le1/(\pi|\ell|)\) when \(\ell\ne0\). This bounds the alias sum at circular distance \(d>0\) by \(O(1/d+\log(2r)/N)\), and the zero alias sum by \(O(1+\log(2r)/N)\). The raw variance is \(O(1/N+\log^2(2r)/N^2)\).

## Public coefficient sums at binary precision

Put \(S_W=\sum_{\ell=-L}^{L}a_\ell(W)\) and \(D_W=\sum_{-L\le\ell\le L,\ N\mid\ell}a_\ell(W)\). The latter costs \(O(r)\) explicit terms. The former is \(C_r\) times the mean of \(W\) under the public spline displacement at center zero. Hence \(0\le S_W\le C_r\le1\) for an interval.

For rational interval endpoints both sums can be evaluated to absolute error \(\epsilon\) in bit work polynomial in \(r,\log N,\log(1/\epsilon)\), and the endpoint bit lengths. To evaluate \(S_W\), use the difference of two endpoint phases divided by \(2\pi i\ell\) for the interval integral at positive \(\ell\). Split the indices at spline knots and dyadic block boundaries. On a block \(M\le\ell<2M\), put \(x=(\ell-M)/M\). A degree-\(O(\log(1/\eta))\) Taylor polynomial about \(1/2\) approximates \(1/\ell=M^{-1}(1+x)^{-1}\) to error \(O(\eta/M)\) throughout the block. Since \(w_{2r}\le1\), this incurs \(O(\eta)\) total error in the block. On each clipped piece the spline is exactly a polynomial of degree \(2r-1\).

The resulting polynomial-weighted linear phase sums can be computed by binary concatenation. For endpoint phase \(z\), set \(P_j(n)=\sum_{v=0}^{n-1}(v/M)^j z^v\). Then
\[
 P_j(a+b)=P_j(a)+z^a\sum_{i=0}^j{j\choose i}(a/M)^{j-i}P_i(b).
\]
Shift the clipped block by its first index and use this formula through \(O(\log(2M))\) doublings and concatenations. The truncated-power spline formula has polynomial coefficient bit lengths in the scaled variables. A degree-\(D\) recurrence step has amplification bounded by \(1+2^D\), since \(a/M\le1\). The moment sizes, polynomial coefficients, and phase rounding are therefore controlled by polynomially many guard bits. Divide the accuracy across the \(O(r\log(2L))\) clipped pieces. This evaluates \(S_W\) without visiting every lag. The \(\ell=0\) term is \(C_r\int W\), and negative terms are conjugates of positive terms.

## One shared importance lag

Since \(L=rN\), exactly \(L/s\) of the integers \(1,\ldots,L\) are multiples of \(s\). In (1) distribute the common term \(-S_W/s\) over these indices and separate the \(r\) positive multiples of \(N\). This gives
\[
 NB_W=D_W-S_W/N+\Delta_W,\qquad
 \Delta_W=\sum_{\substack{1\le\ell\le L\\s\mid\ell,\ N\nmid\ell}}b_W(\ell),
 \qquad b_W(\ell)=2\operatorname{Re}a_\ell(W)-S_W/L.            \tag{2}
\]
In particular \(|b_W(\ell)|=O(1/\ell)\). The deterministic baseline \(D_W-S_W/N\) has error \(O(\log(2L)/s)\) on this \(N\)-scaled mass, by summing the bound on the multiples of \(s\).

Put \(j_*=\lfloor\log_2 L\rfloor\). Choose \(j\) uniformly from \(0,\ldots,j_*\) and \(\ell\) uniformly in the full shell \([2^j,2^{j+1}-1]\). Its proposal mass is \(p_\ell=1/((j_*+1)2^j)\). A draw beyond \(L\) receives zero. For other draws compute \(\gcd(\ell,N)\). If this is \(1\) or \(N\), the correction is zero. A proper gcd may be returned immediately as a factor. For the reference estimator continue, use the two factors to identify \(s\) from the tag, and set
\[
 Y_W=D_W-S_W/N+
          \frac{b_W(\ell)}{p_\ell}\mathbf1_{\{1\le\ell\le L,\ s\mid\ell,\ N\nmid\ell\}} .
\]
This is unbiased for \(NB_W\). Each record visits one lag, and its arithmetic is charged for every requested band. Phase evaluation to precision polynomial in the target binary accuracy and \(\log L\) controls the division by \(p_\ell\). For a target absolute error \(\epsilon\) in this output, coefficient errors \(O(\epsilon/(L\log(2L)))\), an \(S_W\) error \(O(\epsilon/\log(2L))\), and a \(D_W\) error \(O(\epsilon)\) suffice. Their bit lengths remain polynomial in the stated inputs.

For two bands on the same draw, the exact covariance is
\[
 \operatorname{Cov}(Y_W,Y_V)=
   \sum_{\substack{1\le\ell\le L\\s\mid\ell,\ N\nmid\ell}}
       \frac{b_W(\ell)b_V(\ell)}{p_\ell}-\Delta_W\Delta_V .
\]
It divides by the number of records in independent sample averages. To bound it, \(1/p_\ell\le (j_*+1)\ell\), so the random correction is \(O(\log(2L))\) in absolute value. A shell below \(s\) has no selected lag. In a shell starting at \(2^j\) with \(2^{j+1}>s\), the fraction of multiples of \(s\) is at most \(1/s+2^{-j}=O(1/s)\). Thus each variance and absolute covariance is \(O(\log^2(2L)/s)\). If the factors are balanced, the chance of any proper gcd on a record is \(O(1/\sqrt N)\) by applying the same count to both primes. This probability bound is for the stated proposal family. It also holds conditionally when \(r\) and the bands are selected from previous records before the next draw. Consequently, for a predictable random number \(T\) of starts, the chance of a proper-gcd hit among these proposed lags is \(O(\mathbb E T/\sqrt N)\) on balanced inputs. This counts only those lag hits and makes no claim about other ways of processing the input or the public baseline.

For a supplied lower bound \(s_0\le s\), the estimate of \(B_W\) to additive error \(\epsilon/N\) uses \(O(\max(1,\log^2(2L)/(s_0\epsilon^2)))\) visits at constant confidence, with coefficients computed to the corresponding binary accuracy. The total power is \(B_1=C_r(1-1/s)/N\) with \(C_r\ge1/r\). Estimating it on the same records gives normalized interval mass to additive error \(\delta\) by taking \(\epsilon\) a sufficiently small multiple of \(\delta C_r\) and guarding the denominator. This is a paid coarse aggregate. With only target-many visits on balanced inputs, almost all runs use just the deterministic baseline. The sparse correction can matter at the scale of one active center, and no method here acquires that center at quarter cost.
