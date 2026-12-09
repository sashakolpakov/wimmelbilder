# Prime-power padding for conditioned convolution windows

Let \(m=pq\) with \(p,q\) distinct unknown odd primes, \(R=\ell^e>1\) a supplied coprime odd prime power, and \(n=mR\). Fix a rational \(0<a\le1/4\). For \(v\in\{m,R,n\}\) define the density relative to uniform on \(\mathbb Z/v\) by
\[
 g_v(t)=\prod_{P\parallel v}\bigl(1+2a\cos(4\pi E_Pt/v)\bigr).
\]
Here the product runs once over each **whole prime power** \(P\), and the CRT idempotent \(E_P\bmod v\) is one at \(P\) and zero elsewhere. Its mean is one by orthogonality. For \(a=4^{-s}\) this is the density of a sum of \(s\) independent differences of the stationary digits at a common prescribed low. In all three densities use the same \(a\) chosen for the padded experiment. [Bounded convolution density and its arithmetic origin](bounded-convolution-density-and-factor-recovery.md)

Two disjoint translated intervals in \(\mathbb Z/n\), of total size \(h\ge1\), admit an exact draw of their branch label conditional on their union in expected
\[
                    (1+\sqrt m/h)\operatorname{poly}(\text{input bits})
\]
bit operations. The same bound holds for translated progressions with arbitrary binary strides coprime to \(m\), even when the strides share factors with \(R\). The input size includes \(\log n\) and the precision of the written rational \(a\). At \(h\ge\sqrt m\) the cost is polynomial even if \(R\) is numerically large. The branch is the output of this algorithm. For full draws there is a separate exact equivalence.

## Full draws and their CRT fibers

Write \(t=[Ry+mk]_n\) with \(y\bmod m,\ k\bmod R\), using least nonnegative representatives. Substitution in the product gives \(g_n(t)=g_m(y)g_R(k)\). The two coordinates are independent before conditioning. For a translated consecutive interval \(I\) of length \(H\), let
\[
 I_y=\{k:[Ry+mk]_n\in I\},\qquad
 W_I(y)=R^{-1}\sum_{k\in I_y}(1+2a\cos(4\pi k/R)).
\]
The conditional marginal at \(y\) is proportional to \(g_m(y)W_I(y)\). For \(I=[c,c+H)\) cyclically, take the integers in \([(c-Ry)/m,(c+H-Ry)/m)\) modulo \(R\). This computes \(I_y\), a cyclic interval of either \(\lfloor H/m\rfloor\) or \(\lceil H/m\rceil\) sites. A single geometric sum computes \(W_I(y)\) to any \(b\) fractional bits in \(\operatorname{poly}(b,\log n)\) work. The only potentially small geometric denominator has modulus \(2|\sin(2\pi/R)|\gg 1/R\).

For \(H\ge m\), use the public envelopes \(w_-=(1-2a)\lfloor H/m\rfloor/R,\ w_+=(1+2a)\lceil H/m\rceil/R\). Their ratio \(w_+/w_-\le6\). Given a full \(g_m\)-draw, retain \(y\) with probability \(W_I(y)/w_+\), then sample \(k\) by uniform rejection on \(I_y\) with weight \(g_R(k)/(1+2a)\). Conversely, given a full padded draw conditioned on \(I\), retain its \(y\) with probability \(w_-/W_I(y)\). These operations convert either full sampling interface to the other in constant expected calls, with polynomial bit overhead by lazy uniform-fraction comparisons. Since \(w_-\gg1/R\), division needs only \(O(\log R)\) guard bits. This covers even \(H=m\), where exactly one \(k\) is possible at each \(y\). For \(H<m\) there is one lift over each \(y\in R^{-1}I\bmod m\) and none elsewhere. The same bounded reweighting then relates the padded conditional to the cofactor law conditioned on that affine interval. A separate correction sampler prices an arbitrary interval by charging occasional complete factorization. [Conditioning with a known reference part](rare-factor-corrections-for-conditioned-convolution-words.md)

For either half-window length \(H=(n\pm1)/2\), every \(I_y\) has either \((R-1)/2\) or \((R+1)/2\) sites. At either length the modulus of the geometric sum at frequency two is \(1/(2|\cos(\pi/R)|)\le1\). Hence \(|W_I(y)-1/2|\le(1/2+2a)/R\) uniformly over translates. Observing the half-window branch perturbs the \(g_m\) marginal by \(O(1/R)\) in total variation. At the other extreme, a comparison of two sites with the same \(y\) and distinct \(k_1,k_2\) has exact branch probability \(g_R(k_1)/(g_R(k_1)+g_R(k_2))\).

## An exact branch without a cofactor-word supplier

Write each branch as \(t_{ij}=[c_i+u_i j]_n,\ 0\le j<h_i,\ i=1,2\), with \(h=h_1+h_2\). Require \(h_i\le n/\gcd(u_i,n)\) for an injective progression. For disjoint sets the desired probability is \(M_1/(M_1+M_2)\), where \(M_i=n^{-1}\sum_j g_n(t_{ij})\). The same ratio defines a labeled draw counting overlap once per incident label. The mass of the two labels is at least \(h/(8n)\), since \(g_n\ge(1-2a)^3\).

The Fourier support of \(g_n\) consists of the CRT choices of \(0,2,-2\) on \(p,q,R\), with coefficient \(a^B\) for \(B\) nonzero labels. The coefficients sum to \((1+2a)^3\le27/8\). In particular the nine modes having the same label \(r\) on \(p,q\) are computable from \(m,R\) alone. They have frequency \(f\equiv r\bmod m,\ f\equiv\lambda\bmod R\) and coefficient \(a^{2[\,r\ne0\,]+[\,\lambda\ne0\,]}\). Include all nine in the reference mass of each branch using geometric sums, including the exact constant sum when \(u_i f=0\bmod n\).

For a stride \(u=u_i\) coprime to \(m\), take the least signed representative \(b\) of \(u f\bmod n\). A remaining mode has **distinct** labels \(r,s\in\{0,2,-2\}\) at \(p,q\). For each \(\lambda\) write \(b=b_0+R z\), with \(b_0\equiv u\lambda\bmod R\) a fixed representative. Then
\[
 (b_0+Rz-ur)(b_0+Rz-us)=0\bmod m.                              \tag{1}
\]
Multiplying by \(R^{-2}\bmod m\) makes this a monic quadratic in \(z\). Search the three unordered pairs and three pad labels for every root with \(|b|\le K\). If the corresponding \(b\) has distinct labels at the unknown primes, \(\gcd(b-ur,m)\) splits \(m\), since \(u\), \(r-s\) are units there. Otherwise discard the candidate. Consequently a miss certifies \(\|uf\|_n>K\) for **all** modes omitted from the reference.

Cover each translated interval for \(z\) by tiles of radius \(V=\lfloor\sqrt m/16\rfloor\), handling bounded \(m\) directly. For each translated monic quadratic \(F(X)\) use the coefficient lattice of \(m^{T-i}F(X)^iX^j\), \(0\le i<T,\ j=0,1\), with column \(k\) scaled by \(V^k\). Its dimension is \(D=2T\) and determinant \(m^{T(T+1)}V^{D(D-1)/2}\) by the distinct leading degrees. A first LLL vector gives a nonzero integer polynomial whose values on \(|X|\le V\) have absolute value at most \(\sqrt D\,2^{(D-1)/4}m^{(T+1)/2}V^{(D-1)/2}<m^T\) for \(T=2\lceil\log_2(2m)\rceil\). At a root modulo \(m\) each value is a multiple of \(m^T\), hence zero over the integers. Ordinary polynomial root listing and substitution finish the tile in polynomial bit work. Thus the entire search uses \(O(1+K/(R\sqrt m))\) tiles per stride. This counts the numerical scan in the **quotient coordinate** \(z\).

On a miss the absolute error in each \(M_i\) is at most \(27/(16K)\), since \(\left|\sum_{j<h_i}\exp(2\pi i b j/n)\right|/n\le1/(2\|b\|_n)\) at a nonzero residue. At stage \(b'=1,2,\ldots\), take
\[
 K=\min\{\lfloor n/2\rfloor,\lceil 4096 n\,2^{b'}/h\rceil\}.
\]
On a split use all 27 known coefficients. On a miss use the nine reference coefficients. At the cap a miss certifies zero omitted mass. Evaluate the geometric sums with numerical error at most \(h2^{-b'}/(4096n)\) per branch, taking \(O(\log n+b')\) guard bits. The tail and numerical bounds together are less than \(h2^{-b'}/(128n)\). With \(M_1+M_2\ge h/(8n)\), interval division determines the requested branch probability within \(2^{-b'}\). Compare to one fixed uniform binary fraction, refining both enclosures until separated. The probability of reaching stage \(b'\) is \(O(2^{-b'})\). Before \(K\) reaches the cap, the stage costs \(O(1+2^{b'}\sqrt m/h)\operatorname{poly}(\text{input bits}+b')\). There are \(O(\log n)\) such stages. At the cap cache the complete support or certified reference, so later refinements use only numerical arithmetic. This proves the claimed expected bound. It applies to canonical CRT lifts \(t=R(c+u j)+mk_0\bmod n\) whenever \(\gcd(u,m)=1\).

The stride condition has arithmetic content. A proper \(\gcd(u_i,m)\) directly splits \(m\). If \(m\mid u_i\), a progression can keep the entire unknown coordinate fixed. For example the two disjoint full fibers \(R y_i+mk\bmod n,\ 0\le k<R\), have branch probability \(g_m(y_1)/(g_m(y_1)+g_m(y_2))\), even with \(R\gg m\). Taking \(y_2=0\) gives the known reference value \(g_m(0)=(1+2a)^2\). Since both densities lie between \(1/4\) and \(9/4\), a bounded-accuracy branch estimate here directly gives a comparably accurate point reading of \(g_m(y_1)\), independently of the width of the fibers. [The factor receiver for normalized density readings](mixed-fourier-frequencies-from-uniform-address-scores.md)
