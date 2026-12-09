# Joint residue-score distributions on the modular product graph

Supply \(M=\prod_{i=1}^k P_i\), \(P_i=p_i^{e_i}\), with distinct primes and \((N,M)=1\). Charge the supplied factorization, \(\log M\) and the numerical prime bases. For each \(i\), let \(J_i\mid P_i\) and give a finite score table \(s_i\) on distinct named residues modulo \(J_i\), with default value zero. Let \(F(x,y)\) be a real or complex compact window with certified Fourier acquisition as in the [balanced-window proof](fine-balanced-windows-on-the-modular-product-graph.md). For the analytic part of that proof use the actual period \(M\) and charge its ratio to each transition width. The arithmetic part for the factored modulus is given below. We use \(e(z)=\exp(2\pi iz)\) and \(\widehat F(\xi,\eta)=\int F(x,y)e(-\xi x-\eta y)\,dx\,dy\).

For a pair \(xy\equiv N\bmod M\) define \(S(x)=\sum_i s_i(x\bmod J_i)\). A table on \(y\bmod J_i\) can first be transferred to \(x\) using \(y=N/x\bmod J_i\) on units. The desired measure is
\[
 \nu=\sum_{\substack{x,y\in\mathbb Z\\xy\equiv N\bmod M}}F(x,y)\,\delta_{S(x)} .
\]
Each summand evaluates all scores on the same physical pair. The law includes dependence between moduli induced by the physical window. Let \(\mathcal U\) be the retained set of Fourier modes and put
\[
     A_F=\frac{\varphi(M)}{M^2}\sum_{(u,v)\in\mathcal U}
                                  |\widehat F(u/M,v/M)|.
\]
Its upper bound can be certified by the Fourier integral enclosures, or by the number of modes times their common magnitude bound. For nonnegative integer scores and \(W=\sum_i\max_a s_i(a)\) (including the default), the whole histogram can be acquired to joint \(\ell^1\) error \(2^{-b}\) with polynomial work in \(W+1\), the table lengths, the numerical prime bases, \(b+\log(2+A_F)\), and the compact Fourier invoice. For a single integer threshold \(T\ge1\), \(W\) can be replaced by \(T\) by pooling all scores at or above \(T\) into one bin.

For arbitrary signed rational scores one can acquire *all cumulative masses* \(\nu([T,\infty))\) to simultaneous absolute error \(2^{-b}+\epsilon A_F\) with polynomial work in the same written and Fourier parameters and numerical \(1/\epsilon\), for \(0<\epsilon\le1\), independently of the numerical score range. The approximation is a finite list of rational breakpoints with cumulative masses; no enumeration of joint residues is required. These bounds apply to signed windows as well. For a positive law, dividing the absolute error by the total mass controls additive error in the normalized cumulative masses. Multiplicative accuracy for a particular threshold needs a lower bound on that threshold’s mass. The theorem uses one common physical window.

## Local coefficients and convolution

For one Fourier mode define \(t_i=(M/P_i)^{-1}\bmod P_i\) and the local signed measure
\[
 L_i=\frac1{\varphi(P_i)}
 \sum_{a\bmod P_i,\ (a,p_i)=1}
   e\!\left(\frac{t_i(ua+Nv/a)}{P_i}\right)\delta_{s_i(a\bmod J_i)} ,
\]
where division in the phase is modular. Its total variation is at most one. It has at most one atom per listed score and one for the default. Compute the unrestricted complete sum at score zero, then for each listed unit class evaluate the restricted complete sum and move its contribution from zero to the named score. When \(J_i=1\) there is a single possible class and its score is constant.

Both local coefficients cost polynomial work in \(p_i,e_i\), the phase bits and the requested absolute precision. For clarity, remove the common \(p_i\)-valuation of the two frequency coefficients, capped at \(e_i\). If the reduced conductor has exponent \(n\) and the prescribed class depth \(j\) is at least \(n\), the phase is constant on the class (the unrestricted case averages over units). Otherwise lift from \(p_i^n\) with the known multiplicity. For \(n=1\) enumerate the at most \(p_i\) sites. For \(n\ge2\) and \(j\le\lceil n/2\rceil\), summing the higher digits forces \(u'a^2=v'\bmod p_i^{\lfloor n/2\rfloor}\) on units, where \(u',v'\) are the reduced coefficients including the multipliers. When both are units there are at most four square roots at each precision and at most \(p_i\) lifts to depth \(\lceil n/2\rceil\) for each. Test the listed class and sum the phases. Mixed valuations here yield zero. For deeper \(j<n\), linearize the inverse on the supplied class, then use linear orthogonality. These calculations include \(p_i=2\). They give the normalized unrestricted or restricted sum without a numerical \(P_i\) loop. [Complete and restricted prime-power sums](binary-operand-strides-and-sampling-of-balanced-divisor-pairs.md)

The Chinese remainder theorem factors the local phase and preserves the rule adding the scores. Poisson summation on the coordinate cosets thus gives the measure identity
\[
 \nu=\frac{\varphi(M)}{M^2}
       \sum_{u,v\in\mathbb Z}\widehat F(u/M,v/M)
                         \,L_1*\cdots*L_k .                                      \tag{1}
\]
Absolute Fourier summability follows from the window hypotheses. The joint tail costs at most \(\varphi(M)/M^2\) times the sum of absolute omitted Fourier integrals. If an analytic weight is first approximated uniformly on the physical box, charge the number of integer sites times this uniform error once, since every word belongs to one score bin.

For integer scores use ordinary polynomial multiplication with exponents equal to the scores. Equivalently convolve the arrays in (1), saturating exponents at \(T\) when only the threshold is requested. Saturation preserves the threshold answer for nonnegative scores. Compute local coefficients with total \(\ell^1\) rounding error at most \(\delta\) per measure (individual enclosures pay the number of table entries, including the subtractions at zero). The product error is at most \((1+\delta)^k-1\). Taking sufficiently small \(\delta=2^{-b}/[C_0(k+1)(1+A_F)]\) leaves room for Fourier and final arithmetic errors for an absolute constant \(C_0\). Using exact dyadic arithmetic after the local approximation gives polynomial bit heights under convolution. This proves the fine histogram bound. Likewise one may compute a supplied bounded Fourier or Laplace character of the *total* score by evaluating each local measure on that character and multiplying. For a Fourier character \(e(\theta S)\) at rational \(\theta\), numerical score magnitudes cost only their written bit lengths.

## Approximating cumulative masses for binary scores

For an ordered finite complex measure \(\rho\), put \(\|\rho\|_{\rm tail}=\sup_{T\in\mathbb R}|\rho([T,\infty))|\). Translating a threshold and integrating against the other factor shows
\(\|\rho*\mu\|_{\rm tail}\le\|\rho\|_{\rm tail}\|\mu\|_{\rm TV}\).
After a convolution, merge coincident keys and sort. Keep any atom heavier than \(\gamma\) as a singleton, using \(|\Re z|+|\Im z|\) for its rational weight envelope. Pack successive lighter atoms greedily into adjacent groups of total envelope at most \(\gamma\); end a group before each heavy atom. Replace each group by its summed complex mass at its largest key. Only the group cut by a threshold can change the cumulative mass there, giving error at most \(\gamma\), including at exact ties. The number of output atoms is \(O(1+\|\rho\|_{\rm TV}/\gamma)\): heavy atoms have that bound and two adjacent maximal light groups together exceed \(\gamma\). The rational envelope sums to at most \(\sqrt2\|\rho\|_{\rm TV}\). The operation never increases the complex total variation.

Start with a unit atom at zero. Approximate each \(L_i\) by dyadic coefficients of joint \(\ell^1\) error at most \(\gamma=\epsilon/[32(k+1)]\). After every local convolution, compress the accumulated result by the rule above. The total variation at any stage is bounded by \((1+\gamma)^k<2\). If the current cumulative error is \(d\), the next one is at most \((1+\gamma)d+2\gamma\), using the exact preceding measure's variation at most one. Thus the final cumulative error is less than \(\epsilon\) for the mode. The retained keys are sums of at most one input score per position, so their written heights are polynomial. Summing the mode sketches with the approximated \(\widehat F\) and merging their breakpoint lists proves the bound in the statement. The physical norms and precision guards are as in (1). This procedure controls cumulative error; individual signed atoms of opposite signs can move together under compression.

A complementary option for a nonnegative score table and \(T>0\) is to form integers \(a_i=\lfloor K\min(1,s_i/T)\rfloor\), charging numerical \(K\). The events \(\sum a_i\ge K\) and \(\sum a_i\ge K-k+1\) give an inner and outer approximation, respectively, to \(S\ge T\). For \(F\ge0\) their computed masses enclose the physical threshold mass. For signed \(F\), if \(|F|^2\) is also an eligible window, its computed mass on the difference of these events times the number of sites in the whole support bounds the **squared** absolute error by Cauchy–Schwarz. This uses the measured mass of the uncertain bins and can certify higher accuracy on a particular input.

## What fine threshold counts would supply

Even with a nonnegative window and small prime bases, arbitrary binary scores can encode exact subset-sum counts. Take \(k\) distinct small odd primes \(p_i\), \(M=\prod p_i,\ J_i=P_i=p_i\), and \(N=1\) or any unit modulo \(M\). Assign the binary subset weight \(w_i\) to half the units modulo \(p_i\), and zero to the other half. These are explicit tables of total length polynomial in the subset-sum input when the first \(k\) odd primes are used.

There is a compact piecewise polynomial window whose physical mass in every unit residue modulo \(M\) is exactly one. Let \(H_p(t)\) be the integral of \(z^p(1-z)^p\) from \(0\) to \(t\), divided by its integral from \(0\) to \(1\). On \([0,M]\) take \(g(x)=H_p(x/M)\), on \([M,2M]\) take \(g(x)=1-H_p((x-M)/M)\), and set \(g=0\) elsewhere. For \(F(x,y)=g(x)g(y)\) all seam conditions through order \(p\) hold. For every residue \(a\), \(\sum_{x=a\bmod M}g(x)=1\), including the shared endpoint at \(M\). Choose \(p\) a sufficiently large constant times \(b+\log(2M)+\log(2+k)+1\); the degree, coefficient bits and physical Fourier parameters are polynomial. The weight is bounded by one. The threshold mass is now exactly
\[
       \frac{\varphi(M)}{2^k}\,\#\big\{I\subseteq\{1,\ldots,k\}:
                                            \sum_{i\in I}w_i\ge T\big\}.
\]
Two counts at integer thresholds \(T,T+1\), each at absolute error less than \(1/4\), recover the exact subset-sum multiplicity at \(T\) by rounding and division by the known integer factor. The fine integer algorithm charges its score range. The cumulative approximation for binary scores instead charges reciprocal accuracy on the Fourier norm scale.

For a supplied threshold, the [scored-list divisor search](divisor-heat-sums-from-scored-residue-lists.md) can separately list the actual divisors of \(N\) passing it, at its proved search cost. For the physical histogram the score law and all its correlations are measured on pairs with \(xy\equiv N\bmod M\). Pairs with \(xy=N+jM,\ j\ne0\), are included. A large measured bin mass alone gives no lower bound on the fraction of that bin carried by the exact factor pairs.
