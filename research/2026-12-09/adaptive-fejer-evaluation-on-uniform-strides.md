# Adaptive evaluation of the positive Fejér sum

Let \(P=3^\nu\), \(\nu\ge1\), \(1\le H\le P\), and \(\alpha=a/P\) for any integer stride \(a\bmod P\). The physical order-\((10,2)\) Fejér reading is
\[
 R_H(\alpha)=4\sum_{\substack{x,y\ge1\\3\nmid xy}}
     x^{-10}y^{-2}K_H(xy\alpha),\qquad
 K_H(t)=H^{-1}\left|\sum_{j=0}^{H-1}e^{2\pi ijt}\right|^2 .
\]
Here \(K_H(0)=H\). This is the unnormalized sum of the physical key Fourier coefficients \(f(ja/P)\) with weights \(1-|j|/H\), \(|j|<H\). There is a deterministic additive-error-one algorithm correct at every stride whose **average bit cost on uniform unit strides** is polynomial in \(\log(2P)\). Its worst-case bound is \(O((1+H^{1/9})\operatorname{poly}(\log(2P)))\). [Physical normalization and prime-padded Fejér readings](prime-padded-fejer-readings-and-factor-recovery.md)

## A positive scalar computed in polynomial bit time

Use the simpler weight
\[
 V(\alpha)=4\sum_{\substack{n\ge1\\3\nmid n}} n^{-2}K_H(n\alpha).
\]
At any stride, \(v(\alpha)=V(\alpha)/\pi^2\) is a nonnegative rational computable exactly in polynomial time in \(\log(2P)\). To see this, put \(B_2(t)=t^2-t+1/6\) and \(D(t)=B_2(\{t\})-\tfrac19B_2(\{3t\})\). The Bernoulli cosine series and the finite Fourier expansion of \(K_H\) give
\[
 v(\alpha)=4D(0)+\frac8H\sum_{h=1}^{H-1}(H-h)D(ha/P).
\]
The factor eight counts both signs of \(h\). For each of \(c=[a]_P,[3a]_P\), the points \(1\le h<H,\ 0\le ch-Pz<P\) select exactly one integer \(z\) per \(h\). Sum the degree-three polynomial \((H-h)B_2((ch-Pz)/P)\) on that lattice polygon by fixed-dimensional polynomial-weighted lattice summation. The strict integer upper bound can be replaced by \(P-1\). All parameters have \(O(\log(2P))\) bits and a common denominator for \(v\) is \(54HP^2\). Its numerator has \(O(\log(2P))\) bits since \(0\le V\le4H\zeta(2)<8H\). This includes \(c=0\) and the empty sum \(H=1\). [Bernoulli cosine series](https://dlmf.nist.gov/24.8.E1) · [Polynomial-weighted lattice sums of affine residues](unmodulated-bands-of-the-continuous-divisor-key-transform.md#the-exact-band-correction)

## Choosing and evaluating the finite sum

Given \(0<\varepsilon\le1\), taken dyadic for the bit bounds, set
\[
 S_Y=\sum_{\substack{1\le x\le Y\\3\nmid x}}x^{-10}V(x\alpha).
\]
All summands are nonnegative. Group the residual by \(n=xy\). Its coefficient on \(4n^{-2}K_H(n\alpha)\), at \(3\nmid n\), is \(\sum_{x\mid n,\,x>Y}x^{-8}\), at most \(1/(7Y^7)\) by integration. Alternatively \(V(x\alpha)<8H\) gives the uniform bound \(8H\sum_{x>Y}x^{-10}\le8H/(9Y^9)\). Hence
\[
 0\le R_H-S_Y\le
 \min\!\left\{\frac{V(\alpha)}{7Y^7},\,\frac{8H}{9Y^9}\right\}.
\]
If the exact \(v(\alpha)\) is zero, return zero. Otherwise use the least integer \(Y\ge1\) for which either \(16v(\alpha)/(7Y^7)\le\varepsilon/2\) or \(8H/(9Y^9)\le\varepsilon/2\). These are rational comparisons because \(16>\pi^2\). Doubling and binary search find \(Y\) in polynomial bit time. At each retained \(x\), compute \(v([xa]_P/P)\) exactly and enclose the nonnegative summand \(\pi^2 v([xa]_P/P)/x^{10}\) between nonnegative dyadics with width at most \(\varepsilon/(2Y)\). Use one common dyadic precision fine enough for this width and outward rounding. The worst summand is \(<8H\), so computing \(\pi^2\) and the rounded products takes \(O(\log(2H)+\log(2Y)+\log(2/\varepsilon))\) precision bits, up to fixed guard constants. Summing the lower endpoints gives a nonnegative underestimate with error at most \(\varepsilon\). This accumulation keeps only a common dyadic denominator.

The number of calls to the polygon sum is
\[
 O\!\left(1+\min\!\left\{(V(\alpha)/\varepsilon)^{1/7},
                                  (H/\varepsilon)^{1/9}\right\}\right).
\]
Each costs \(\operatorname{poly}(\log(2P)+\log(2/\varepsilon))\) bits of work. On the full \(P\)-grid \(K_H\) has mean one, by orthogonality and \(H\le P\). The units have density \(2/3\), so positivity bounds their mean by \(3/2\). Every \(3\nmid n\) permutes the units under multiplication. Thus \(\mathbb E_{\rm unit} V\le6\zeta(2)\), and Jensen bounds the average call count by \(O(1+\varepsilon^{-1/7})\). In particular a uniform random unit stride has bounded expected call count at accuracy one. The accuracy guarantee itself is deterministic for every input.

## Cost on the prime-padding arcs

The distribution used to recover an Euler integer concentrates on more expensive strides for this algorithm. Write \(\alpha=u/b+\beta\), with \((u,b)=1\), \(3\nmid b\), \(b^2\le H\) and \(Hb|\beta|\le1/8\). Then \(V(\alpha)\asymp H/b^2\) with absolute constants. The term \(n=b\) gives the lower bound, since \(K_H(b\beta)\ge4H/\pi^2\) by the sine inequalities, with its limiting value at zero. For the upper bound, multiples of \(b\) contribute at most \(4H\zeta(2)/b^2\). Among the remaining \(n\), those with \(n|\beta|\le1/(2b)\) satisfy \(\|n\alpha\|\ge1/(2b)\), and \(K_H(n\alpha)\le 1/(4H\|n\alpha\|^2)\le b^2/H\). Their total is at most \(4\zeta(2)b^2/H\). When \(\beta\ne0\) the other terms contribute at most \(16Hb|\beta|\) by the reciprocal-square tail. These bounds imply the claim since \(H/b^2\ge1\).

On the prime-padded arcs \(b=mr\), \(r\asymp\sqrt H/m^6\), the scalar is therefore \(\asymp m^{10}\). With the specified \(H\ge(2m)^{16}\), the displayed cutoff rule takes \(Y\asymp m^{10/7}\) there at accuracy one. This quantifies the cost of this particular truncation under the recovery sampler. The average-cost guarantee pertains to uniform strides and places no uniform polynomial time cap on these selected calls. [Padding scale and sampling law](prime-padded-fejer-readings-and-factor-recovery.md#sampling-strides-and-rounding-one-integer) · [Uniform-stride threshold counts](exceptional-strides-for-the-positive-fejer-grid-sum.md)

## Polynomial average bit cost at absolute accuracy \(1/H\)

For a uniform unit stride, there is an absolute \(C_0\) such that for every \(t>0\),
\[
 \Pr(V>t)\le \min\!\left(1,\frac{C_0\log(2H)}{\sqrt{Ht}}\right).
\]
It suffices to prove the estimate for \(1/H\le t\le8H\), since \(V<8H\). Put \(J=\max(1,\lfloor\sqrt{H/t}\rfloor)\), which lies in \([1,H]\) and is within an absolute factor of \(\sqrt{H/t}\) in this range. Write \(X_n=4n^{-2}K_H(n\alpha)\) for \(3\nmid n\). Positivity gives \({\bf1}_{V>t}\le\sum_n\min(1,X_n/t)\) over these indices. For \(n\le J\), set \(\rho_n=1/(n\sqrt{Ht})\). Since \(n\) permutes the \(P\)-grid and \(K_H(u)\le1/(4H\|u\|^2)\) off the integers, the full-grid mean of the clipped term is at most
\[
 \frac1P+2\int_0^\infty\min(1,\rho_n^2/u^2)\,du
 =\frac1P+4\rho_n.
\]
Here the decreasing integral bounds both sides of the equally spaced grid after separating its zero. The corresponding mean on units is at most \(3/2\) times this bound. For \(n>J\) the mean of \(X_n/t\) on units is at most \(6/(tn^2)\). Summing gives \(O(J/P+\log(2J)/\sqrt{Ht}+1/(Jt))\). The finite-grid term \(J/P\) is \(O(1/\sqrt{Ht})\) because \(H\le P\). This proves the tail estimate. [Clipped harmonic estimate at threshold one](exceptional-strides-for-the-positive-fejer-grid-sum.md#upper-bound-from-single-harmonics)

Set \(A=C_0\log(2H)/\sqrt H\). For \(0<s<1/2\), integrate \(s t^{s-1}\Pr(V>t)\) over \(t>0\), splitting at \(t=A^2\). This yields \(\mathbb E V^s\le A^{2s}(1+s/(1/2-s))\). Applying it at \(s=1/7\) to the same certified cutoff gives average call count
\[
 O\!\left(1+\left(\frac{\log^2(2H)}{H\varepsilon}\right)^{1/7}\right).
\]
In particular the count is \(O(1+\log^{2/7}(2H))\) at absolute error \(1/H\). One can request dyadic tolerance \(2^{-\lceil\log_2 H\rceil}\) to achieve that accuracy with the same bound. Each call and its outward rounding then cost \(\operatorname{poly}(\log(2P))\) bit operations. This finer accuracy holds at every stride, with polynomial bit cost averaged over the unit strides.

## Uniform work at the critical exception exponent

Fix an integer \(Y\ge1\) before seeing the stride. Return the lower-endpoint approximation to \(S_Y\) with total numerical error at most \(1/2\). This runs in \(O((1+Y)\operatorname{poly}(\log(2P)+\log(2Y)))\) bit work at every stride. An absolute error greater than one in the physical sum requires \(V/(7Y^7)>1/2\). The fraction of exceptional unit strides is therefore at most
\[
 \Pr\!\left(V>\tfrac72 Y^7\right)
 \le \frac{C_1\log(2H)}{\sqrt H\,Y^{7/2}}
\]
for an absolute \(C_1\), and is zero if \(\tfrac72Y^7\ge8H\).

Take \(L_H=\lceil\log_2(2H)\rceil\) and \(Y=\lceil L_H^{2/7}\rceil\), obtained by integer seventh-root comparisons. The exception fraction is \(O(H^{-1/2})\) with polynomial bit work in \(\log(2P)\) on every call. More generally \(Y=\lceil L_H^{2(s+1)/7}\rceil\) gives \(O(H^{-1/2}L_H^{-s})\) for each fixed nonnegative integer \(s\), still with uniform polynomial bit work. At \(P=H^k\) the critical fraction \(H^{-1/2}\) corresponds to \(O(P^{1-1/(2k)})\) exceptional strides. The prime-padding factor receiver requires a strict exponent improvement \(\gamma>1/(2k)\). [Exception budget in the prime-padding reduction](prime-padded-fejer-readings-and-factor-recovery.md#how-many-good-samples-are-needed)
