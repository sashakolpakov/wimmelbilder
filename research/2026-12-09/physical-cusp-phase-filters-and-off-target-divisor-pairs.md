# Physical cusp phase filters and off-target divisor pairs

Take \(U\le N\le2U,\ 3\nmid N,\ X=\sqrt U\), and let \(M=H^2\) be the smallest power of nine above \(2U\). Put \(q=2M,\ m=\lceil\log_2q\rceil\). Thus \(H\asymp X\) and \(N<M\). The positive physical indices in a numerator half-row are \(l=N+jH>0\). Normalize its coefficient of \(\sigma_1(N)\) to one. For a unit numerator \(u\bmod H\), width \(W\ge1\), and positive height \(V\), the coefficient at \(l\) is then exactly
\[
 e(ju/H)E_{V,W}(j),\qquad E_{V,W}(z)=e^{-\pi Vz/H}g_W(z),\qquad
 g_W(z)=\frac{\sum_{s\ {\rm odd}}e^{-s^2/(2W^2)} e(zs/(2H))}
                  {\sum_{s\ {\rm odd}}e^{-s^2/(2W^2)}} ,
 \qquad e(v)=e^{2\pi i v}.
\]
This follows by substituting \(l-N=jH\) in the physical expansion. The central normalizing factor depends on the width and the known grid. [Physical half-row formula and small-divisor correction](physical-divisor-subtraction-and-squared-cusp-readings.md)

## A fixed filter must respond at another integer

Allow arbitrary real phases \(\theta_i\), including the physical \(u_i/H\), and consider
\[
 F(j)=\sum_{i=1}^K w_i e(j\theta_i)E_{V_i,W_i}(j),\qquad
 F(0)=1,\qquad A\ge\sum_i|w_i|.
\]
The coefficients can be complex. Assume \(K,\log(2+A),\max_i(V_i+W_i)=X^{o(1)}\). All the chosen data may depend on \(N\), but the same weights, phases, heights and widths must be used at every index \(j\).

Set \(P=\lceil10\log_2((2+A)(2+X)(2+K))\rceil\), \(R=K(P+1)\), and \(k=\lceil\log_2(4R)\rceil\). For any \(2^k\) distinct nonnegative integers \(t_a\le T=X^{o(1)}\), some ordered pair \(a\ne b\) satisfies
\[
                     |F(t_a-t_b)|\ge\frac{1}{3\sqrt R}.                    \tag{1}
\]
All asymptotic claims hold for sufficiently large \(X\) along the given parameter ranges. In particular consecutive test positions give \(0<|j|<8R\) with this response. Both signs are physical in this neighborhood of \(N\).

On \(|z|\le2(T+1)\) each \(E_{V_i,W_i}\) is holomorphic and bounded by an absolute constant. Indeed \(V_i(T+1)/H=o(1)\). Completing the square with the imaginary part of \(z\) gives a factor \(\exp(O(W_i^2(T+1)^2/H^2))\). The shifted odd-lattice Gaussian sum is \(O(W_i)\) and its unshifted sum is \(\gg W_i\), uniformly for \(W_i\ge1\). The degree-\(P\) Taylor polynomial therefore approximates each envelope on \([-T,T]\) to \(O(2^{-P})\). Substitute these polynomials in the matrix with entries \(F(t_a-t_b)\). Each entry changes by \(O(A2^{-P})=o(1/\sqrt R)\) and each diagonal remains one. The approximate matrix \(B\) has rank at most \(R\). For one phase its columns lie in the span of the \(P+1\) vectors with entries \(e(t_a\theta_i)t_a^v,\ 0\le v\le P\), by expansion in powers of the difference. Writing \(n_0=2^k\) gives
\[
 n_0^2=|\operatorname{tr} B|^2\le R\|B\|_F^2
\]
by the singular-value bound on the trace, valid also for non-Hermitian matrices. Subtract the \(n_0\) squared diagonal entries. Since \(n_0\ge4R\), some off-diagonal entry has modulus at least \(\sqrt{3/(4R)}\). Restoring the exact entries proves (1).

## Forcing a surviving divisor pair

For an integer \(D\ge1\), let \(a_D(l)\) be the remaining part of \(\sigma_1(l)\) after removing all unordered factor pairs with smaller member at most \(D\). A surviving pair \(p<l/p\) contributes \(p+l/p\). Choose \(S=\lceil16(D+m+k+2)^3\rceil\), and assume
\[
                            k\log S=o(\log X).                             \tag{2}
\]
Then for some \(0<|j|\le S^{2k}=X^{o(1)}\),
\[
                a_D(N+jH)|F(j)|\ge\frac{U}{6S\sqrt R}=U^{1-o(1)}.        \tag{3}
\]
The sum of absolute off-target contributions satisfies the same lower bound. For the raw divisor series, the simpler consecutive positions already give \(\sigma_1(N+jH)\ge N+jH\ge U/2\); no condition on \(D\) is needed there.

For each bit \(i\le k\) take two distinct primes \(p_i^+,p_i^-\) in \((S/2,S]\), all different and coprime to \(3N\). The prime number theorem gives \(\gg S/\log S\) choices, while \(\log_2(3N)+2k=O(m+k)\) exclusions suffice. The primes exceed \(D\). For every word \(a\in\{0,1\}^k\) prescribe \(t_a\) by CRT using
\[
 t_a\equiv -a_i NH^{-1}\pmod {p_i^+},\qquad
 t_a\equiv +a_i NH^{-1}\pmod {p_i^-}.
\]
Take the least nonnegative representative. These representatives are distinct and below \(S^{2k}\). For any ordered difference \(j=t_a-t_b\ne0\), a differing bit supplies a divisor of \(N+jH\): use \(p_i^+\) if \(a_i-b_i=1\), and \(p_i^-\) otherwise. By (2), \(N+jH\ge U/2\) and its cofactor is at least \(U/(2S)>S\). Both members survive the subtraction. Applying (1) proves (3). The CRT positions witness the inequality without evaluating or listing the neighboring divisor sums.

For example (2) holds when \(\log(2+K),\log(2+D),\log\log(3+A)\) are \(O((\log U)^{1/4}(\log\log U)^{3/4})\), under the stated width and height bounds. Then \(k\log S=O((\log U)^{1/2}(\log\log U)^{3/2})=o(\log X)\).

## Absolute leakage and positivity

For a general signed reading (3) rules out small absolute leakage. Estimating \(a_D(N)\) by the signed sum can still depend on cancellation. If a scalar filter is nonnegative on every physical index, (3) also lower-bounds its excess above \(a_D(N)\). With a real filter nonnegative at the forced index, one can instead subtract a separate upper bound on its total negative off-target mass.

A concrete nonnegative example is a filter applied at the **same index** with coefficient \(|F(j)|^2\). Squaring (1) gives excess at least \(U/(18SR)\) for the residual divisor series under (2). Its central coefficient is one. Multiplying two full scalar readings produces a double sum over independently varying indices; obtaining the same-index filter requires another operation.

There is a sign restriction on literal physical linear combinations. At \(j=vH\), the odd offsets give \(g_W(vH)=(-1)^v\) and \(e(vH u/H)=1\). Grouping terms of equal positive height yields \(F(vH)=(-1)^v\sum_V c_V e^{-\pi Vv}\). At least one height coefficient survives because their sum is one. The smallest such height dominates as \(v\to+\infty\), giving alternating nonzero directions in the complex plane. Thus no such literal linear combination with central coefficient one is real and nonnegative at all positive \(vH\). Both the absolute-leakage assertion and the positive same-index square apply without global positivity of a linear combination. For a generic nonnegative histogram, (1) alone is a coefficient-response theorem. The divisor-pair lower bound in (3) uses the actual arithmetic weights.

## A broad Gaussian can isolate the central coefficient

Poisson summation on the odd offsets gives
\[
 g_W(j)=\frac{\sum_{v\in\mathbb Z}(-1)^v
     \exp[-\pi^2 W^2(j/H-v)^2/2]}
    {\sum_{v\in\mathbb Z}(-1)^v\exp[-\pi^2 W^2v^2/2]} .
\]
Take \(V=8m\), \(0\le b\le10m\), and \(W=C H\sqrt{m+b+1}\) with a sufficiently large absolute \(C\). At \(H\nmid j\) the numerator is \(O(\exp[-cW^2/H^2])\), and the denominator is bounded away from zero. The unfiltered absolute mass \(\sum_{N+jH>0}(N+jH)^2 e^{-\pi Vj/H}\) is \(\exp(O(m))\): write the exponential as \(e^{tN-t(N+jH)}\) with \(t=\pi V/M\), and use \(tN\le8\pi m\). Thus the nonmultiples cost less than \(2^{-b-2}\). At \(j=vH\), \(g_W(j)=(-1)^v\) exactly. Since \(N<M\), only \(v\ge0\) is physical there. The positive multiples contribute in absolute value at most \(O(M^2 e^{-8\pi m})<2^{-b-2}\) for large \(U\). A single normalized broad half-row therefore gives \(\sigma_1(N)\) to absolute error \(2^{-b}\) at any physical unit phase. Replacing \(\sigma_1\) by \(a_D\) gives the corresponding residual conclusion.

This last calculation specifies a scalar sufficient for recovery. The discrete offset algorithm for unit-separated samples uses a cutoff of order \(W\sqrt{m+b+1}\), already of order \(H\) or greater here. No subpower-cost joint evaluation of this broad transform follows. Earlier fixed-height limitations on positive-time heat probes and on complex exponential probes use different inputs and cost parameters. [Positive-time heat filters](positive-heat-filters-on-a-divisor-progression.md) · [Complex exponential heat filters](all-phases-heat-filters-on-a-divisor-progression.md)
