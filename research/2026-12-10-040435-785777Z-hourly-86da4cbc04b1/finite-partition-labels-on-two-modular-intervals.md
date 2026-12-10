# Sampling the occupied cell of two modular interval partitions

Let \(n\ge3\) be odd, \(B=\varphi(n)\), \(L=\lceil\log_2(2n)\rceil\), and let \(a,b\ge2\) be written coprime integers, \(N=ab\). Report the minimum and its sites among \(n\) independent positive geometric waits of mean \(B\). Pick an adjacent minimum and survivor using the layer alone, returning a null record if every site ties. On a usable record, subtract the known minimum offsets from the centered survivor and two-site readings. The two adjusted residues are \(X\bmod a\) and \(X-B\bmod b\), where \(X=G-B\) for a single fresh positive geometric \(G\) of mean \(B\). The layer and the choice of neighboring sites can be retained with the answer. [Physical interval readings and layer source](two-modulus-minimum-intervals-and-totient-recovery.md#what-the-two-readings-measure)

Choose unit slopes \(d\bmod a,e\bmod b\). On each grid prescribe a partition into cyclic intervals of arbitrary integer lengths, including singletons. The output is the pair of cells containing \(dX\bmod a,e(X-B)\bmod b\). For \(K_a,K_b\) nonempty cells on the respective axes put \(K=K_aK_b\). **For independently uniform public unit slopes this joint output has an exact sampler in expected time polynomial in \(K,L,\log(2N)\), for every \(N\).** The partitions and all their offsets may be selected after the slopes and layer have been reported, before receiving any information about the fresh \(G\). For a varying menu size the polynomial guarantee uses a declared cap on \(K\). The proof applies directly to any supplied partition of the product grid into \(K\) disjoint interval rectangles.

## A single signed observation for any cell

Index the rectangles by \(j\), with sides \(I_j,J_j\). Write \(p_j\) for the target probability and \(u_j=|I_j||J_j|/N\) for its probability under independent uniform residues. Use \(e_q(t)=\exp(2\pi i t/q)\) and the normalized coefficients \(H_I(h)=q^{-1}\sum_{x\in I}e_q(-hx)\) on a grid of size \(q\). Geometric summation gives \(|H_I(h)|\le1/(2|h|_q)\) for \(h\ne0\), with \(|h|_q\) the centered magnitude, and \(|H_I(0)|\le1\). These bounds hold for every interval width and placement.

Use the positive dyadic proposal weights \(P_a(h),P_b(\ell)\) of the rectangle source. With \(A=D_aD_b=O((1+\log N)^2)\) the coefficient product has magnitude at most \(A P_a(h)P_b(\ell)\). Put \(r=bhd+a\ell e\bmod N\), \(\beta=n/(L+1)\). At \(r\ne0\) the public dyadic cap \(\widehat\gamma_r=\min(1,N/(\beta\,2^{\lfloor\log_2|r|_N\rfloor}))\) bounds the geometric characteristic magnitude. The rational sum \(\Gamma=\sum_{r\ne0}P_a(h)P_b(\ell)\widehat\gamma_r\) and a sample from its normalized terms are both available in polynomial bit work. Indeed, on each triple of signed dyadic ranges for \(h,\ell,r\), all weights are constant. Counting triples \((h,\ell,k)\) with \(bhd+a\ell e-Nk\) in the third range gives the weight, and prefix counts give a uniform site. Call \(\alpha=A\Gamma\). [Exact counting and one conditional frequency](critical-product-rectangle-bits-at-two-modular-intervals.md#exact-counting-and-one-conditional-frequency)

With \(B\) known and \(\Gamma>0\), draw one such nonzero frequency pair. For any proposed cell the real observation
\[
 S_j=\Gamma\,\frac{\Re\!\left(H_{I_j}(h)H_{J_j}(\ell)e_b(-\ell eB)\,\mathbb E e_N(rX)\right)}
                         {P_a(h)P_b(\ell)\widehat\gamma_r}
\]
has \(|S_j|\le\alpha\) and \(\mathbb E S_j=p_j-u_j\). This follows by Fourier inversion including the zero mode \(u_j\), since the coprime moduli and unit slopes give just one zero pair. Evaluating the geometric and finite-interval sums to \(k\) absolute bits takes polynomial time in \(k,L,\log(2N)\). Scaling by \(1/\alpha\) adds polynomially many guard bits by the rational bit bound for the counting algorithm.

## Drawing the residual on small cells

When \(\alpha=0\), draw the public law \(u\). For \(\alpha\ge1/8\), factor \(n\), draw the single known-parameter wait, and return its cell. For \(0<\alpha<1/8\), reserve public masses and an opening probability
\[
 l_j=(u_j-2\alpha)_+,\qquad
 \Theta=1-\sum_j l_j=\sum_j\min(u_j,2\alpha)\le2K\alpha .
\]
The bound on \(S_j\) gives \(l_j\le p_j\), \(0\le p_j-l_j\le3\alpha\). A rational categorical draw returns cell \(j\) with mass \(l_j\), or opens with mass \(\Theta\). On opening, factor once and retain \(B\). Repeatedly propose a uniformly random cell \(j\) and accept it with probability \((p_j-l_j)/(4\alpha)\) as follows.

* If \(u_j\ge2\alpha\), compare a held uniform tape to \((2\alpha+S_j)/(4\alpha)\) from one conditional frequency. The threshold lies in \([1/4,3/4]\) and gives the required mean.
* If \(u_j<2\alpha\), each fresh known-parameter wait gives an exact indicator of the target rectangle on the two residues of that wait. Its mean is \(p_j\). Apply a linear Bernoulli factory with multiplier \(C=1/(4\alpha)\) and upper bound \(Cp_j\le3/4\). This includes \(p_j=0\).

At this fixed upper gap the factory costs \(O(1+C)\) expected input indicators and \(O((1+C)\operatorname{poly}(\operatorname{bits}(C)))\) auxiliary bit work. In the bounded odds walk, the upward drift has a fixed positive lower bound. Stage \(i\) has barrier \(O(2^i)\) and continuation probability at most \(e^{-14}\). A step uses a coin race against weight one, with inflating weight at most \(2C\) on the tested branch. The rational bit lengths of the inflation factors grow polynomially in the stage index, giving the stated summable cost even at zero input probability. Every known-parameter wait and every comparison of a fresh tape to the evaluated Fourier score has polynomial expected bit cost. [Bounded odds walk and cost of the input race](stationary-menon-intervals-from-a-reciprocal-divisor-count-coin.md#selecting-a-changed-cell-with-the-original-coin)

Each attempt succeeds with probability \(\Theta/(4K\alpha)\). Its accepted law assigns \(j\) mass \((p_j-l_j)/\Theta\), giving precisely \(p_j\) after the public draw. The conditional mean number of attempts is \(4K\alpha/\Theta\); multiplying by \(\Theta\) and the \(O(1+1/\alpha)\) cost per attempt pays \(O(K)\) expected known-parameter trials, including the work on cells of arbitrarily small positive mass. All proposed waits used in this calculation are internal. One emitted label has the distribution of the occupied cell of the original pair conditional on the reported layer.

For prescribed slopes and a verified factorization routine of expected cost \(F(n)\), total expected bit work is bounded by
\[
 \operatorname{poly}(K,L,\log(2N))+\min(1,8K A\Gamma)F(n).
\]
For random slopes, each nonzero pair has \(r/g\) uniform among units modulo \(N/g\), where \(g=(h,a)(\ell,b)\). The reciprocal-distance sum gives \(\mathbb E\Gamma=O((1+\log N)^2/\beta)\), also on axial frequencies. Trial factorization costs \(O(\sqrt n\,\operatorname{poly}(L))\), which gives the asserted polynomial mean. The prescribed-slope bound also transfers the near-critical unscaled family of the rectangle source with a factor \(O(K)\) in the search invoice. [Random-unit average and the unscaled family](critical-product-rectangle-bits-at-two-modular-intervals.md#averaging-over-independently-sampled-unit-slopes)

A bank of overlapping interval queries at these same two slopes can be answered on one record by sorting all written endpoints on each axis and returning the occupied refined cell. Later choices among the compiled queries can use its answers. For unrestricted new endpoints on the same hidden record, binary searches using \(O(\log(2N))\) interval tests would recover both scaled residues. Inverting the two reported slopes then gives the full adjusted pair even when the slopes were sampled uniformly. An exact polynomial-cost interface permitting these successive tests would therefore implement the verified square-root-scale factoring receiver on fresh records. The precompiled bank pays for its written partition. [Factor recovery from the full pair](two-modulus-minimum-intervals-and-totient-recovery.md#a-constant-alphabet-at-the-square-root-scale)
