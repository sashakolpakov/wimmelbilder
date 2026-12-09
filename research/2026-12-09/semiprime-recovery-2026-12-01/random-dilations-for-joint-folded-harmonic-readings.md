# A public random dilation for multiple folded-harmonic readings

Let \(N=pq\) be a product of distinct odd primes, in either order. The reference chooses one uniform odd \(j\in[1,p-1]\) and sets \(m=[qj]_D\), where \(D\) is a public power of two. Fix a dyadic \(2\le L\mid D\) and an attainable odd \(r\bmod L\). Conditional on \(m\bmod L=r\), write \(m=r+Lz\), with \(z\in\mathbb Z/M\), \(M=D/L\). The target law \(\mu\) of \(z\) is a uniform run of \(P'\ge\lfloor(p-1)/L\rfloor\) successive terms of a progression with unit step \(q\bmod M\). Indeed the admissible \(j\)'s are precisely the integers congruent to \(q^{-1}r\bmod L\) in the prescribed range. The baseline \(\nu\) is uniform on \(\mathbb Z/M\). If \(M=1\) the two laws coincide, so take \(M\ge2\).

Both procedures below sample a single baseline \(z\) and use ordinary public arithmetic. The approximation is for the **joint law including the public random multiplier**. Earlier results handle a prescribed pair of low and angular blocks, and adaptive queries with a bound depending on the positions revealed. [Fixed-lag rotation estimate](rotation-spacing-for-joint-folded-harmonic-bins.md) · [Adaptive digit and click readings](retaining-a-folded-harmonic-through-adaptive-readings.md)

## A fixed finite classification with affine scrambling

Fix any public map \(f:\mathbb Z/M\to\mathcal Y\) with at most \(S\) outputs. It may depend on \(N\) and \(r\). Independently draw an odd \(t\) uniformly modulo \(M\) and \(c\) uniformly modulo \(M\). Then
\[
 d_{\rm TV}\bigl((t,c,f(tz+c))_{\mu},(t,c,f(tz+c))_{\nu}\bigr)
      \le \sqrt{S/(2P')}.
\]
The map is chosen before the two draws. This includes a deterministic decision tree whose choice of the next question depends only on its preceding replies, with \(S\) possible terminal transcripts. Independently randomized policies follow by conditioning on their coins. The cost is the cost of evaluating that map plus polynomial work in \(\log D\).

Write \(e_M(x)=\exp(2\pi i x/M)\) and \(\phi(h)=\mathbb E_\mu e_M(hz)\). At \(h\ne0\bmod M\) put \(G=M/\gcd(h,M)\). Multiplication by the uniform \(t\) traverses all \(G/2\) primitive frequencies on the \(G\)-grid. If \(a=P'\bmod G\), the progression counts in that grid are \(\lfloor P'/G\rfloor+1\) at \(a\) points and \(\lfloor P'/G\rfloor\) elsewhere. Discrete Parseval therefore gives a total squared magnitude \(a(G-a)/P'^2\) over all **nonzero** frequencies of the projected law. In particular
\[
 \mathbb E_t|\phi(ht)|^2
     \le \frac{2a(G-a)}{GP'^2}\le \frac2{P'} .
\]
For a cell \(F=f^{-1}(y)\), use normalized coefficients \(\widehat{1_F}(h)=M^{-1}\sum_x1_F(x)e_M(-hx)\). The conditional probability difference \(\Delta_F(t,c)\) has expansion \(\sum_{h\ne0}\widehat{1_F}(h)e_M(hc)\phi(ht)\). Averaging over \(c\) cancels cross terms. Thus \(\mathbb E_{t,c}|\Delta_F|^2\le(2/P')\nu(F)\). Sum the absolute differences over the cells, divide by two and use \(\sum_F\sqrt{\nu(F)}\le\sqrt S\). Since the public coins have the same law in both experiments, the resulting average conditional distance is exactly the joint distance at issue.

## Angular bins with no additive scramble

Fix \(k\) public integer lags \(u_1,\ldots,u_k\) and positive bin counts \(A_1,\ldots,A_k\) after seeing \(r\), and before drawing a common odd \(t\) uniformly modulo \(D\). For the *same* \(m\), report \(t\) and
\[
 Y_i=\left\lfloor A_i\,\frac{[u_i t m+b_i(t,r)]_D}{D}\right\rfloor,
                \qquad 1\le i\le k .
\]
The public integer offsets \(b_i\) may depend arbitrarily on the disclosed \(t,r\). In particular they may all be zero. With \(S=\prod_i A_i\), the joint distance between target and baseline is at most
\[
 \min\!\left(1,\frac{S(2+\log M)^{k+1}}{P'}\right).
\]
The lags may be unrelated. Each joint reading costs \(O(k)\) modular multiplications and integer bin roundings, plus the stated policy or offset evaluation. The requirement to fix the templates before drawing \(t\) rules out canceling \(t\) by using \(t^{-1}\) in their choice.

For \(h\ne0\bmod M\), the same conductor \(G\) gives
\[
 \mathbb E_t|\phi(ht)|
 \le \frac{2}{G}\sum_{\substack{1\le y<G\\ y\ {\rm odd}}}
                \frac{G}{2P'\|y\|_G}
 \le \frac{2(1+\log M)}{P'} .
\]
Here \(\|y\|_G\) is distance to a multiple of \(G\). The first bound is the geometric-progression estimate; \(q\) permutes the odd residues, and \(t\bmod M\) is uniform among odds. For a given output cell, regard its \(i\)-th condition as a function of \(x_i=[u_i t z]_M\). The term \(u_i t r+b_i(t,r)\) is a known shift. The admissible \(x_i\)'s are a cyclic interval of integer residues, possibly empty or full. Its normalized Fourier coefficients on \(\mathbb Z/M\) are bounded by the same envelope for all shifts and cells,
\[
 U(0)=1,\qquad U(h)=1/(2\|h\|_M)\quad (h\ne0),\qquad
                       \sum_h U(h)\le2+\log M .
\]
This follows from the finite geometric series and \(|1-e_M(h)|\ge4\|h\|_M/M\), including a bin boundary exactly on a grid point. Expand the product of the \(k\) interval indicators. A tuple \(h_1,\ldots,h_k\) contributes at frequency \(tw\), \(w=\sum_i h_i u_i\bmod M\). Terms with \(w=0\) agree exactly under both laws, also when different nonzero terms cancel to this frequency. For the other terms the triangle inequality uses \(\prod_iU(h_i)\) before averaging in \(t\). This justifies even offsets depending on \(t\). The estimate on \(\mathbb E_t|\phi(tw)|\) bounds each cell discrepancy; summing over \(S\) and dividing by two gives the claim.

## Constraining the multiplier

Let \(\mathcal A_r\) be any publicly testable condition depending only on the multiplier, with density \(f_r>0\) among the uniform odds. Conditioning on it multiplies either distance bound by at most \(1/f_r\). Target and baseline give \(\mathcal A_r\) the same probability, and the conditional distance is the average of the previous conditional distances over that event. In the affine theorem, Cauchy–Schwarz on the restricted second moments improves the bound to \(\sqrt{S/(2f_rP')}\). The map in that theorem is still fixed independently of the particular accepted coins. Ordinary rejection takes \(1/f_r\) candidate tests in expectation. If \(f_r\ge f_0>0\) is certified, \(\lceil f_0^{-1}\log(1/\xi)\rceil\) trials leave failure probability at most \(\xi\). An inverse-polynomial density in \(\log N\) therefore preserves polynomial cost for an efficiently tested event.

One can hold a specified angular lag \(u_1\) exactly fixed. Put \(G_1=D/\gcd(Lu_1,D)\), choose \(t=1\bmod G_1\) among the odds modulo \(D\), and use \(b_1(t,r)=-u_1(t-1)r\). Since \(D\mid Lu_1(t-1)\), the first reported numerator is now exactly \([u_1m]_D\). Every other lag with conditional conductor \(D/\gcd(Lu_i,D)\) dividing \(G_1\) can be fixed by the same offset rule. The remaining templates can use their random dilations with zero offset. The density is \(f_r=\min(1,2/G_1)\), and the congruence class can be drawn directly in \(O(\log D)\) bits and arithmetic even when its density is small. The distance bound still pays for that density. To pin the first lag with zero programmed offset, use the full conductor \(D/\gcd(u_1,D)\) instead.

## Factor-size bands and full-address precision

For a public dyadic size band \(P\le p<2P\) with \(2\le L\le P\), every odd \(r\bmod L\) occurs and \(P'\ge P/L\). If the low residue is also requested, a uniform public odd residue costs at most \(L/(8P_{\rm all})\) additional total variation, with \(P_{\rm all}=(p-1)/2\), by the exact count on the \(L/2\)-point odd orbit. Sampling an admissible multiplier **after fixing that residue** preserves this marginal. Thus the affine construction supports \(LS\le 2\delta^2P\) at conditional error \(\delta\). The undithered angular construction supports \(LS(2+\log M)^{k+1}\le\delta P\). For balanced factors substitute \(P\asymp\sqrt N\). At fixed \(k\), two unrelated template lags may both have polynomially many angular bins, with their common dilation explicitly returned. The arithmetic depends on the bit lengths of these counts.

When \(D\asymp p\), the admissible number of joint bin labels can approach order \(p/L\) up to the displayed precision and logarithmic losses. This counts labels and makes no entropy claim. If one instead specifies the **whole address** with \(D\ge p\), the \(P'\) target points on the \(M\)-grid are distinct; conditional on \(r\), their exact distance from the full uniform grid is \(1-P'/M\). Any disclosed affine permutation preserves that distance for the full-address output. In particular it can approach one at the wider modulus used by the folded-label decoder. These readings establish no decoder for that regime. [Full folded-label requirement](folded-random-factor-harmonics-and-shared-readout.md)
