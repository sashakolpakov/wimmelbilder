# Noisy interval comparisons on one centered norm

Keep the centered square \(U^2\bmod n^2\), its auxiliary low \(u=[U]_n\) and its high digit \(y=\lfloor[U^2]_{n^2}/n\rfloor\). For odd \(n>1\) consider the predicate \([vy+c]_n\in I\), with integer stride \(v\), offset \(c\) and cyclic interval \(I\) of the \(n\)-grid. Flip its exact reply independently with known rational probability \(0<\delta\le1/2\). Choose each next predicate using the previous replies. The test program is supplied independently of \(u\). The same latent \(y\) is used for the whole experiment.

An exact joint draw of \(u\) and a depth-\(d\) transcript costs expected time polynomial in \((C\log(2n)/\delta)^d\), the input bit length and the time to follow a proposed path, for an absolute \(C\). This includes noncoprime strides and arbitrarily thin intervals. For fixed depth and noise the cost is polynomial in the input length and the program costs.

## Spectral sampling

For a fixed path of replies \(o\), let \(J_i\) be the interval of affine values giving the observed reply before flipping, using the cyclic complement for the opposite reply. Its likelihood at \(y\) is the product of \(g_i(y)=\delta+(1-2\delta){\bf1}_{J_i}([v_i y+c_i]_n)\). Let \(c_{i,s}\) be the Fourier coefficients of \(x\mapsto\delta+(1-2\delta){\bf1}_{J_i}([x+c_i]_n)\), with expansion using \(e_n(sx)=\exp(2\pi isx/n)\). The coefficient at zero follows from the interval length and has magnitude at most one. For nonzero \(s\), geometric summation gives \(|c_{i,s}|\le1/(2\|s\|_n)\), where \(\|s\|_n\) is the least absolute residue. A nontrivial geometric denominator has magnitude at least \(4/n\).

Set \(a_0=1\), \(a_s=2^{-\lfloor\log_2\|s\|_n\rfloor}\) for \(s\ne0\), and \(A_0=\sum_s a_s\le1+2(1+\log_2 n)\). Compute this rational sum and draw with probabilities \(a_s/A_0\) by using the \(O(\log n)\) dyadic groups and uniform sites within each group. Choose \(s_1,\ldots,s_d\) independently in this way. Put \(k=\sum_i v_i s_i\bmod n\), and write \(m_k(u)=\mathbb E[e_n(ky)\mid u]\). Then
\[
          W=\tfrac12 A_0^d\Re\!\left(m_k(u)\prod_i c_{i,s_i}/a_{s_i}\right)
\]
is bounded in absolute value by \(A=\lceil A_0^d\rceil+1\), with conditional mean \(t=\tfrac12\mathbb E[\prod_i g_i(y)\mid u]\). This follows by finite Fourier expansion, including any collisions of the combined frequencies. Compare \((1+W/A)/2\) to a fresh uniform binary fraction using successively refined intervals to obtain a coin with marginal probability \(p=(1+t/A)/2\) given \(u,o\). The path proposal below and its sampled carrier are independent of the uniform low \(u\). Calculating the exact arithmetic address in \(m_k(u)\) therefore costs polynomial expected bit work per call, averaged over \(u\). The divisions by \(a_s\), phase sums and products can be evaluated at \(b\) bits of absolute probability accuracy with \(O(b+d\log(2n)+\log A)\) working bits. The probability of unresolved comparison decreases as \(O(2^{-b})\). [Conditional Fourier coefficients and their prime-discovery cost](exact-joint-measurements-of-the-centered-norm-high-digit.md)

## An exact probability from the signed terms

Set \(\rho=\delta^d/2\), so \(t\in[\rho,1-\rho]\). Let \(r=2^{-12\lceil\log_2(2n)\rceil}\). Choose an integer \(m\ge 2(A/\rho)^2\log(8(A+1)/(r\rho))\) within a constant factor of this bound. If \(B\) is binomial with parameters \(m,p\), put \(X=A(2B/m-1)\) and \(q(t)=\mathbb E[\max(0,\min(1,X))]\). The binomial mean gives \(\mathbb EX=t\). Hoeffding's inequality gives
\[
 |q(t)-t|\le 2(A+1)\exp(-m\rho^2/(2A^2))\le r\rho/4,
\]
since clipping has an effect only outside \([0,1]\), at distance at least \(\rho\) from the mean.

With probability \(1-r\), use \(m\) independent \(p\)-coins to generate \(B\) and return a coin with probability \(\max(0,\min(1,X))\). With the remaining probability \(r\), compute \(t\) and return a coin of probability
\[
                         q(t)+(t-q(t))/r .
\]
This lies in \([3\rho/4,1-3\rho/4]\), since it differs from \(t\) by \((1-r)(t-q(t))/r\). The mixture has probability exactly \(t\).

On this rare branch a direct numerical circuit suffices. List the roots of one modulo \(M=n^2\) by checking every residue. For each \(0\le j<n\), compute \(|F_n(u+nj)|^2\) by summing at most \(M\) unit phases over this list. Its conditional probability is \(|F_n(u+nj)|^2/(n\#\{z:z^2=1\bmod M\})\). Sum these probabilities against \(\frac12\prod_i g_i([\,\lfloor u^2/n\rfloor+2uj\,]_n)\) to obtain \(t\). This costs \(O(n^3)\) arithmetic operations times a polynomial in the bit precision, program cost and input length. To bound error use \(O(\log n)\) extra bits for the magnitude of each sum and the number of terms, with the ordinary rational bit cost of the likelihoods. To evaluate \(q(t)\), its Bernstein coefficients are the explicit clipped values at \(B=0,\ldots,m\); convex interpolation by de Casteljau's recursion suffices. Its Lipschitz constant as a function of \(t\) is at most one since adjacent coefficients differ by at most \(2A/m\) and \(dp/dt=1/(2A)\). Round convex interpolations with \(O(\log(2m)+\log A)\) additional guard bits. Precision \(b+\log_2(1/r)+O(1)\) for \(t,q(t)\) suffices for an absolute \(O(2^{-b})\) correction-coin interval. Refinement against a fresh uniform binary number pays the polynomial precision cost. The numerical factor \(n^3\) occurs only on a branch of probability \(r\).

Finally propose \(u\) uniform and a length-\(d\) bit string uniformly and independently. Compute its path in the supplied adaptive program and use the coin just constructed to accept this pair. Its probability given \(u\), averaged over the proposed string, is \(2^{-d-1}\) because the path likelihoods sum to one at every \(y\). Restart both proposals after rejection. The accepted pair thus has the stipulated joint law. In the common branch the number \(m\) of spectral trials is fixed in advance; their costs may be correlated through the low digit and their expectations still add. The choice of the numerical branch is independent of that digit. Combining these estimates with the restart multiplier proves the claimed expected bit bound.
