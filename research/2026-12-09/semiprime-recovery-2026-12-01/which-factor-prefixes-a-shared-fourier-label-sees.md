# Which factor prefixes a shared Fourier label sees

Let \(N=pq\) with distinct primes \(3<p<q<2p\) and \(X=\lceil\sqrt N\rceil\). The modular-hyperbola Fourier readings admit a short list of residue classes for each sampled pair of labels. The list covers the significant contributions from *both* partial readings. On each fixed input its expected construction cost is polynomial in the bit length and requested precision. Its coverage probability can also be calculated. At a modulus large enough to finish by small-root reconstruction, a fresh uniform label rarely lists a true factor. A separate deterministic class selection works for a specified subfamily of balanced inputs.

## Reading a single prescribed residue

Use the smooth integer window \(w\) from the two-array construction. It equals one on \([-7X/4,7X/4]\), is supported on \([-9X/4,9X/4]\), and takes values in \([0,1]\). Write \(V_i\) for the least power of \(i\) at least \(3X\), for \(i=2,3\), and \(U\) for the least power of four exceeding \(64X^2\). At rational spatial frequencies \(\alpha,\beta\), a reading at \(V=\ell^j\) is the sum of \(w(x)w(y)e(\alpha x+\beta y)\) over \(xy\equiv N\bmod V\), where \(e(z)=\exp(2\pi i z)\). The window is chosen for a common precision on both arrays. [Two-array construction and completion formula](matching-two-computable-modular-hyperbola-readings.md)

To retain \(x\equiv r\bmod D\), \(D=\ell^d\mid V\), use the same Fourier coefficients as before and replace the complete sum by
\[
 K(r;t,l)=\sum_{\substack{x\bmod V,\ (x,V)=1\\x\equiv r\bmod D}}
                e_V(tx+Nl/x).
\]
A prescription \(y\equiv r'\bmod \ell^{d'}\) is equivalent to \(x\equiv N/r'\bmod\ell^{d'}\) for unit \(r'\). Inconsistent prescriptions give zero. Otherwise their intersection is the deeper class. Nonunit prescribed residues at positive depth give zero.

For clarity, \(K\) itself costs polynomial bit time at every depth. Remove the common power \(\ell^a=\gcd(t,Nl,V)\). At \(a=j\) count units in the class. Otherwise let \(s=j-a\). For \(d>s\) the reduced phase is constant and there are \(\ell^{j-d}\) lifts of the prescribed unit class. For \(d\le s\) the lift multiplier is \(\ell^a\). At the resulting primitive pair and modulus \(\ell^s\), split \(x=z+\ell^{\lceil s/2\rceil}h\). For \(d\le\lceil s/2\rceil\) the inner sum requires \(t' z^2=l'\bmod\ell^{\lfloor s/2\rfloor}\), where \(t',l'\) are the divided coefficients including \(N\) in \(l'\). At positive stationary depth both coefficients must be units. There are at most four unit roots and at most \(\ell\) lifts apiece to the \(z\)-grid. Keep just those in the prescribed class. The bounded small modulus is evaluated directly. For deeper \(d\) the phase on \(r+\ell^dh\) is linear in \(h\), so one geometric sum suffices. All expressions have polynomial bit length at the precision in use.

## Listing the contributions at all half-depth classes

Choose \(D_i=i^{d_i}\) with \(D_i^2\mid V_i\) and let \(M=D_2D_3\). Depth zero is allowed. Take a Fourier completion with offsets of absolute value at most \(H=O(b+\log N)\) from the two nearest frequency-grid centers, for output precision \(2^{-b}\). Round each center to its nearest integer, use all offsets in the stated range in each coordinate, and include the zero offset. If offsets wrap around a whole modulus, include each mode once in the sum. The geometric cutoff proof in the two-array construction permits this larger rectangular cutoff. Increasing the working precision by \(O(\log N+\log(b+2))\) bits covers products and numerical rounding. The coordinate frequency denominators used below have \(O(\log N)\) bits.

For \(D^2\mid V\), translating \(x\) by \((V/D)h\) preserves its class \(r\bmod D\). For \(D>1\) it preserves units, and inversion linearizes modulo \(V\) because \((V/D)^2\) is a multiple of \(V\). Averaging in \(h\bmod D\) gives the necessary condition
\[
                      t r^2\equiv Nl\pmod D.                       \tag{1}
\]
The condition is vacuous for \(D=1\). For each retained \((t,l)\), list all unit solutions to (1). Divide by \(\gcd(t,D)\) when it divides \(Nl\), solve the remaining unit quadratic by lifting, and include all free lifts. If \(D\mid t,Nl\), include all unit residues. These cases cost polynomial bit work per returned residue plus polynomial setup per equation. Let \(\mathcal L_i\) be the union of the local lists. Use CRT to form \(\mathcal L\) from \(\mathcal L_2\times\mathcal L_3\).

This lists a superset of the support of the truncated readings. It also approximates the whole vector of prefix readings in absolute sum. Indeed \(\sum_r |K(r;t,l)|\le\varphi(V)\) by partition of its unit summands. Thus the old coefficient one-norm tail bound holds in the sum over *all* omitted addresses. Writing \(A_i^{r_i}\) for the restricted reading, the paired entry is
\[
    A_2^{r_2}(\alpha+a/U,\beta)\ \overline{A_3^{r_3}(\alpha,\beta)}.
\]
These restricted readings can be complex. The vector of paired entries is an outer product indexed by the two residues. Its one-norm truncation error is bounded by the sum of the two local errors, each multiplied by a polynomial-in-\(N\) one-norm bound on the opposite array. For example the exact physical one-norm is at most \((4X+1)^2\). Using extra guard bits as above makes the aggregate error at most \(2^{-b}\), including rounding the listed entries.

Here is the distribution of that list with an actual shared frequency. Set \(G=2V_2V_3\). Fix any first spatial phase, with the desired extra \(a/U\) on the binary array, and draw the second phase \(\beta\) uniformly from \(\{(h+1/2)/G:0\le h<G\}\), using it on both arrays. Then for **each fixed unit class** \(r\bmod M\),
\[
    \frac{2}{3M}\ \le\ \Pr(r\in\mathcal L)\
       \le\ \min\!\left(1,\frac{4(2H+1)^4}{3M}\right).            \tag{2}
\]
The lower bound concerns membership in the list of necessary conditions. The Fourier contributions at a listed address can cancel.

To see (2), fix all four offsets and the first phase. At each \(i\), (1) specifies exactly one residue of \(\operatorname{round}(V_i\beta)\bmod D_i\), since \(N\) is a unit. Write \(k_i=V_i/D_i\). Under a continuous uniform \(\beta\), each event is an interval of length \(1/D_i\) in \(\{k_i\beta\}\), with endpoints interpreted on the circle. The mean product of the two indicators differs from \(1/M\) by at most \(1/(3k_2k_3)\). Indeed their nonconstant Fourier coefficients at harmonic \(h\) have absolute value at most \(1/(\pi |h|)\). The \(k_i\) are coprime, so the surviving pairs are \((k_3 h,-k_2 h)\); summing their absolute products gives the bound. The indicator functions have all their breakpoints on the \(1/G\) grid, hence midpoint sampling gives the continuous probability exactly. Since \(k_2k_3\ge M\), one tuple of central offsets gives the lower bound, and the union over the tuples gives the upper. For one modulus the corresponding probability for fixed offsets is exactly \(1/D_i\). Summing these estimates shows that even with duplicates the local enumeration and the CRT pairing cost \(O((2H+1)^4\operatorname{poly}(\log N,b))\) in expectation. The conclusion includes labels whose congruences have many roots.

If the first phase is also uniformly and independently sampled on the midpoint grid, orthogonality matches both signed spatial coordinates exactly. The grid is longer than every possible difference in either coordinate. Thus the expected product at a given CRT address is precisely the earlier factor correlation restricted to \(x\equiv r\bmod M\). At modulation \(a=0\) an occupied class has mean at least one. With aggregate truncation error at most \(1/4\), its truncated product has absolute mean at least \(3/4\) and vanishes outside the emitted list. Cauchy–Schwarz and (2) give a second moment of at least \(27M/(64(2H+1)^4)\). This statement concerns this sparse-product estimator.

In particular one may test every listed class arithmetically for a factor. A prescribed class for the smaller factor supplies the complementary class by \(q\equiv N/p\bmod M\). When \(M\ge N^{1/4}/Y\), the larger factor can be recovered in \(O((1+Y)\operatorname{poly}(\log N))\) per class, as detailed below. For balanced inputs the union of the four signed true addresses in (2) has probability \(O(H^4/M)\) per draw. With \(b=\operatorname{poly}(\log N)\) and \(Y=\exp(O(Q_N))\), \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\), even \(\exp(O(Q_N))\) draws at such depths cover a true address with probability at most \(N^{-1/4+o(1)}\). The same conditional upper applies when the first phase is chosen using earlier labels and the second phase is fresh and uniform. Other second-phase choices and inferences from comparisons between lists require their own analysis.

## Drawing a label for a specified factor class

The small probability in (2) does not have to be paid by rejection when the class to measure is specified. A nonunit class has zero reading and can return zero immediately. For a fixed unit class \(r\bmod M\) and given first spatial phases there is an exact conditional sampler. If \(T_i\) is the rounded first-frequency center at modulus \(V_i\), form the set of distinct residues
\[
 S_i=\{N^{-1}(T_i+j)r^2-k\bmod D_i:\ |j|,|k|\le H\}.
\]
List membership is exactly \(\operatorname{round}(V_i\beta)\bmod D_i\in S_i\) at both primes, since the emitted list was defined using (1). Enumerating these two sets costs polynomial bit time.

For a chosen pair \(b_i\in S_i\), write \(\beta=(h+1/2)/G\). Put \(s_i=G D_i/V_i\) and \(W_i=G/V_i\), an even integer. Rounding specifies that \(h\bmod s_i\) lies in the cyclic interval of \(W_i\) consecutive integers starting at \(W_i b_i-W_i/2\). The moduli \(s_2=2M k_3,\ s_3=2M k_2\) have gcd \(2M\) and lcm \(G\). If \(z\bmod 2M\) is the common residue, the number \(n_i(z)\) of representatives in interval \(i\) is \(\lfloor W_i/(2M)\rfloor\) plus the indicator of one cyclic interval. This follows by taking an unwrapped interval of \(W_i\) consecutive integers, valid because \(W_i\le s_i\). Consequently
\[
                    C(b_2,b_3)=\sum_{z\bmod 2M} n_2(z)n_3(z)
\]
can be computed from a constant number of interval lengths. To draw uniformly among its \(C\) possibilities, choose a constant-weight interval proportionally to its length times that weight, take a uniform \(z\) there, and take independent uniform representatives above \(z\) in the two original intervals. A compatible pair lifts to exactly one \(h\bmod G\). Zero-mass pairs can be omitted.

Different pairs of residues \(b_i\) are disjoint events. Sum their counts, choose a pair proportionally to its count, and apply this sampler. It computes the exact rational list-membership probability \(P_\alpha(r)=\sum C/G\) and draws a uniform label conditional on that membership in expected \(\operatorname{poly}(\log N,b)\) bit work, even at depths where (2) is exponentially small in the input length. Integer random choices use unbiased bits. No factor or favorable-label oracle is supplied.

In particular, draw the first phase uniformly and return \(Y_r=P_\alpha(r)Z_r\) at this conditionally drawn second phase, where \(Z_r\) is the truncated paired reading, set to zero off the list. Its mean is the original truncated correlation of the prescribed class by the law of total expectation. The aggregate precision bound above transfers to this mean.

At zero modulation the variance of this particular complex response is still \(\Omega(X^2/M^2)\) whenever both \(D_i\le\sqrt X/\log^3(2X)\), for all sufficiently large \(N\). To prove this, first count points from one array in \(I^2\) with unit weight and prescribed \(x\bmod D\), where \(I=[0.8X,0.9X]\cap\mathbb Z\). They all satisfy \(xy<N\). Under completion at \(V\) the normalized coefficient one-norm of \(\mathbf1_I\mathbf1_{x=r\bmod D}\) is \(O(\log(2V))\), by expanding the residue indicator as the average of \(D\) phase shifts of \(\mathbf1_I\). The \(y\)-frequency zero contributes exactly \((|I|/V)\) times the number of \(x\in I\) in the class coprime to \(V\). This is \(\gg X/D\) in the stated range, including the positive unit fraction at \(D=1\). For each other \(y\)-frequency \(l\), the complete sum is \(O(\sqrt{V\gcd(l,V)})\), uniformly in the first frequency by the prime-power stationary calculation. The nonzero multiples of \(g\mid V\) carry interval coefficient one-norm \(O(\log(2V)/g)\). Summing the geometric series in \(g^{-1/2}\) bounds the whole error by \(O(\sqrt V\log^2(2V))\). Thus there are \(\gg X/D\) points even with the residue prescribed.

Under independent uniform midpoint phases the squared magnitude of the exact paired reading at zero modulation expands into nonnegative contributions from all pairs of equal differences. Orthogonality is exact since \(G\) exceeds twice the window spans. The diagonal alone contributes the product of the two sums of squared spatial weights, at least \(cX^2/M\) by the preceding count. Uniform truncation to absolute error at most \(1/4\) preserves this lower bound up to a constant in the second moment. For the conditional sampler,
\[
   \mathbb E_{\alpha,\beta\mid r\ {\rm listed\ at}\ \alpha}|Y_r|^2
      =\mathbb E_{\alpha,\beta}\!\left[P_\alpha(r)|Z_r|^2\right]
      \gg X^2/M^2 ,
\]
where the first expectation draws \(\alpha\) uniformly before conditional sampling. The same lower order holds for the real response. Indeed the expectation of the **square** of the exact product at zero modulation is nonnegative, by orthogonality applied to coordinate sums on both arrays. Thus the real part retains at least half the exact second moment. The same truncation and reweighting argument applies to its real part. The mean has magnitude at most \(4+1/4\), so subtraction gives the variance bound. In particular taking both \(D_i\) comparable to \(X^{1/4}\) gives \(M\asymp N^{1/4}\) and real variance \(\Omega(\sqrt N)\). This prices the selection step and quantifies the fluctuations remaining in the direct response. A variance bound for this response alone does not decide the fixed-confidence cost of other estimators or of comparisons between two classes.

## Comparing two proposed addresses

There is also an exact check on how much noise two readings share. Let \(Z_r^{\rm full}\) denote the untruncated paired entry. Average over independent uniform midpoint phases \(\alpha,\beta\) and independent uniform integer modulation \(a\bmod U\). For arbitrary complex coefficients \(c_r\) fixed across these three labels one has
\[
 \mathbb E\Big|\sum_r c_r Z_r^{\rm full}\Big|^2
     =\sum_{r\bmod M}|c_r|^2 E_2(r\bmod D_2)E_3(r\bmod D_3),
\]
where \(E_i(u)\) is the sum of the squared spatial weights \(w(x)^2w(y)^2\) in array \(i\) at class \(u\). Indeed averaging over \(a\) first forces the two binary \(x\)-coordinates in the squared expansion to coincide. Averaging over \(\alpha\) then forces the two ternary \(x\)-coordinates to coincide. The remaining average over \(\beta\) requires the two \(y\)-differences to be equal as integers. For each fixed unit \(x\) its two partners differ by a multiple of its array modulus, so that common difference is a multiple of \(V_2V_3\). The windows force it to be zero. This leaves precisely the stated diagonal terms.

In particular compare two different unit classes with coefficients \(+1,-1\). To condition one shared draw on at least one class being listed, take the union of the two cell descriptions \(S_2\times S_3\) from the conditional sampler, removing duplicate pairs before summing their counts. This union costs polynomial bit work and its probability, conditional on the first spatial phases and \(a\), is at least \(2/(3M)\). The exact diagonal identity, the spatial lower bounds in the preceding section and the uniform truncation estimate then give an average second moment \(\Omega(X^2/M^2)\) for the reweighted difference in the same shallow range. The target has magnitude at most four, so the same order holds for the variance averaged over \(a\). This quantifies the direct two-class comparison with fresh frequencies. A structured combination across labels could behave differently.

## A deterministic choice that reaches some balanced inputs

Take \(Y=\lceil\exp(\Theta(Q_N))\rceil\) with any fixed positive constant in the exponent, or a computable integer rounding on the same scale. Suppose that for some \(D_i\) as above with \(M\ge N^{1/4}/Y\) there are nonzero integers \(a_i,b_i\), units modulo \(i\) and of absolute value at most \(Y\), for which
\[
               p/q\equiv b_i/a_i\pmod {D_i},\qquad i=2,3.         \tag{3}
\]
The two fractions can differ. A deterministic algorithm finds a factor from \(N\) alone on every input satisfying (3). Enumerate both depths and both fractions, solve \(a_i r_i^2=N b_i\bmod D_i\) for unit \(r_i\), and combine by CRT. This is the same arithmetic condition that generated the stationary lists. The proof of success needs only the congruence. There are \(O((\log N)^2Y^4)\) choices before solving, and at most eight joint roots per choice.

For a correct \(r=p\bmod M\), set \(c=N/r\bmod M\). Then \(q=c+Mz\) and \(\sqrt N\le q<\sqrt{2N}\). Divide the possible \(z\)-interval into \(O(1+N^{1/4}/M)\) blocks of length at most \(\max(1,\lfloor N^{1/4}/4\rfloor)\). At block start \(z_0\), apply the linear unknown-divisor small-root theorem to \(u+z_0+cM^{-1}\bmod N\) at \(\beta=1/2\), then check the associated integers \(c+M(z_0+u)\) by division. All failed tests are included in the time \(\exp(O(Q_N))\). The compatibility search extends the earlier equal-up-to-sign grid condition; the terminal reconstruction is the same classical step. [Earlier grid criterion](when-prime-power-grids-give-factor-residues.md) · [Cohn and Heninger, Theorem 1.1](https://arxiv.org/pdf/1008.1284#page=2)

The fraction of pairs of distinct primes in \([T,2T]\) satisfying (3), with the displayed depth and size requirements, is \(T^{-1/2+o(1)}\). For the upper bound, fix \(p\), the moduli and both fractions. They put \(q\) in one class modulo \(M\), giving at most \(1+T/M\) integers. Here \(M\ge \sqrt T/\exp(O(Q_{4T^2}))\), and the number of parameter choices is \(\exp(O(Q_{4T^2}))=T^{o(1)}\). The prime number theorem gives \(\asymp T/\log T\) primes in the interval. For the lower bound take \(D_2,D_3\) to be the first powers of 2 and 3 at least \(T^{1/4}\), respectively. Their squares divide the respective \(V_i\) for all sufficiently large \(T\); \(M\asymp\sqrt T\) meets the threshold. Two primes in the same class modulo \(M\) satisfy (3) with all four coefficients equal to one. If the interval contains \(K\) primes, Cauchy–Schwarz gives at least \((K^2/M-K)/2\) such unordered distinct pairs. These bounds measure the stated witness condition over prime pairs. They do not bound other ways of choosing labels on a fixed input.
