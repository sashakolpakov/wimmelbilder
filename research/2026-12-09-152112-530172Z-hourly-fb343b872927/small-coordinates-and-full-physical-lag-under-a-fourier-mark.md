# Small coordinates and the full physical lag under a Fourier mark

Let \(n>1\) be odd and \(m\ge1\). Give a unit \(u\in[0,n)\) and \(J_1,J_2\bmod n\) joint weight \(\lvert F_n(u+nJ_1)F_n(u+nJ_2)\rvert^{2m}\), with \(F_n(v)=\sum_{\sigma^2=1\bmod n^2} e_{n^2}(\sigma v)\) and \(e_d(v)=\exp(2\pi i v/d)\). Set \(W=2(J_1-J_2)\), \(A=W^2\) and \(\Delta=uW\bmod n\). At \(D=p^e\parallel n\) write \(P_D=n/D\) and \(x_D=P_D^{-1}W\bmod D\).

Supply nonnegative functions \(F_i(a)=\sum_k c_{ik}e_n(ka)\) on residues, with written Gaussian-rational coefficients, conjugate symmetry and at most \(S\ge1\) distinct frequencies per label after collection. Write \(H=\sum_i F_i\) and \(h_0=\sum_i c_{i0}>0\). The marked law assigns a record and label \(i\) its original probability times \(F_i(A)/\mathbb EH(A)\). The label marginal can be obtained by integrating out the small coordinates. [Relative sampling of finite Fourier marks on a squared lag](relative-sampling-of-finite-fourier-marks-on-a-squared-lag.md)

**Theorem.** Put \(L=\lceil\log_2(2n)\rceil\), \(B=1+\lceil2\sqrt m\rceil\), and \(T=\max\{2m,(16SB)^2,(4B)^4\}\). Find the whole powers of all bases \(p\le T\) by trial division, let \(K\) be their product and put \(R=n/K\). For \(a\bmod K\), let \(H_0(a)\) be the average of \(H\) on its full CRT fiber, uniform modulo \(R\). Set \(Z_0=\mathbb E H_0(A\bmod K)\) using the actual small-component law. Given \(Z_0/h_0\ge2^{-G}\), there is an exact sampler of the **joint marked output**
\[
                    \big((x_D)_{D\parallel K},\,\Delta,\,i\big)
\]
in expected bit work polynomial in numerical \(m,S,G\), \(L\), and the written input size. Here \(D\) ranges over whole prime powers. In particular \(H(0)>0\) gives a guard in terms of the input coefficients. The lag contains both the small and rough parts of this one record.

Divide all coefficients by \(h_0\) for the proof. Positivity gives \(|c_{ik}|\le c_{i0}\) and \(\sum_{ik}|c_{ik}|\le S\). Write \(C_m=\sum_{|j|\le m} h_j^2\le B\), where \(h_j=\binom{2m}{m+j}/\binom{2m}{m}\). On \(D>2m\) the local low is uniform on units and independent of \(x_D\), whose density relative to uniform is \(f_D(x)=\sum_{|j|\le m}h_j^2e_D(jx)\). The CRT components are independent before marking. [Row law, local coordinate maps and normalization](warm-sampling-of-physical-lags-at-a-common-square-low.md)

## Drawing the marked small coordinates

Initially draw the small \(x_D\)'s from their original law tilted by \(H_0(A\bmod K)/Z_0\). Only original labels \(k\) divisible by \(R\) remain in \(H_0\). Each local phase of \(e_n(kA)\) is \(e_D(kP_Dx_D^2)\), since \(W=\sum_{D\parallel n}P_Dx_D\bmod n\). For a digit prefix \(x_D=r\bmod p^j\) taken least significant first, the unnormalized restricted expectation of this phase at \(D>2m\) equals
\[
 \sum_{|v|\le m} h_v^2\,\frac{e_D(gr^2+vr)}{p^j}
 \frac1{D/p^j}\sum_{t\bmod D/p^j}e_{D/p^j}\big(gp^j t^2+(2gr+v)t\big),
 \qquad g=kP_D .
\]
Substitute \(x=r+p^jt\) in the normalized complete sum. This includes the empty prefix and the singleton, with the sum on modulus one equal to one. Gcd reduction and square completion evaluate each quadratic sum. [Gauss sum formula](quadratic-phase-coins-and-interval-bins-of-a-squared-replica-lag.md#quadratic-fourier-coefficients-on-the-rough-components)

For \(D\le2m\), tabulate the unnormalized probabilities of a unit row \(r_0\) and a difference \(x\) as \(\sum_{\ell\bmod D} w_{r_0}(\ell)w_{r_0}(\ell-x)\), where \(w_{r_0}(\ell)=\cos^{2m}(\pi(\ell+r_0/D)/D)\) and \(r_0\) represents \(2P_D^{-2}u\bmod D\) in the signed range. Normalize by the total over unit rows and differences. Summation with the local phase now supplies any prefix expectation. On this odd grid each absolute cosine is at least \(1/D^2\), so the weights and normalizations require \(O(m\log(2D))\) extra precision bits. The table uses \(O(D^3)\) weight operations.

Order the tuples lexicographically by prime power and its successive digits. Multiplying local restricted expectations and summing the retained Fourier terms gives the unnormalized mass of each prefix. Its root value is \(Z_0\). Invert the cumulative distribution with one uniform fraction, summing preceding siblings along the current path and dividing only by \(Z_0\). There are at most \(L\) digit levels and \(T\) children per level. Local restricted expectations have modulus at most one and the coefficient norm is bounded by \(S\), so normalized boundaries cost polynomial work in \(m,L,G\), the written input and the requested precision. Over the whole order there are at most \(K+1\) distinct boundaries. At \(v+L+O(1)\) bits, the probability of ambiguity at any boundary is \(O(2^{-v})\). Refinement gives an exact draw, including zero-mass subtrees. For \(K=1\) the tuple is empty.

Given these \(x_D\)'s draw their original conditional small lows. Use a uniform unit at \(D>2m\). At \(D\le2m\), sample \(r_0\) from the tabulated column for \(x_D\) and take \(u_D=2^{-1}P_D^2r_0\bmod D\). The same pointwise weight bound prices this column. Compute \(\Delta_D=u_D P_Dx_D\bmod D\). Since the mark depends on squares, this conditional low draw may precede the remaining acceptance steps.

## Rough physical lag and label

Let \(a_K=A\bmod K\) be the computed small square and \(\bar F_i(a_K)\) the uniform rough mean of label \(i\). The corresponding fiber polynomial still has at most \(S\) frequencies. Positivity bounds its coefficients by \(\bar F_i\). At every nonzero rough frequency one active prime power bounds the actual characteristic of the rough square by \(C_m/\sqrt p\), using its complete quadratic Gauss sum. The other factors have modulus at most one. Replacing uniform by the true rough square changes the mean of \(F_i\) by at most \(SB\bar F_i/\sqrt T\le\bar F_i/4\). Therefore \(3Z_0/4\le\mathbb EH(A)\le5Z_0/4\), including fibers with \(H_0=0\). [Rough characteristic bounds](quadratic-phase-coins-and-interval-bins-of-a-squared-replica-lag.md#quadratic-fourier-coefficients-on-the-rough-components)

Draw the unweighted rough physical lag by the promotion sampler at \(R\), omitting this step for \(R=1\). Multiply by \(K\bmod R\) to restore the original cofactor in \(W\). Indeed each \(u_D\) is an independent uniform unit and \(W\bmod D=K(R/D)x_D\). Combine with the known small residues of \(\Delta\) by CRT. At a rough power the conditional law of \(x_D\) given \(\Delta_D\) depends only on its valuation, since multiplication by an independent uniform unit gives a uniform output on that stratum. Conditional on the rough lag, all these components remain independent. Find \(g=(\Delta,R)\) and factor it by trial division. For its bases find each whole power in \(R\), then draw \(x_D\) conditional on the indicated valuation, using a uniform stratum proposal against \(f_D/C_m\), with zero returned at the singleton. A base \(p\) is hit with probability at most \(C_m/p\), so trial division through the largest actual hit takes expected \(O((1+C_m L)\operatorname{poly}(L))\) work. The stratum rejection also has expected polynomial work. [Promotion, hit probabilities and exact stratum draws](arbitrary-intervals-of-a-squared-replica-lag.md#conditioning-on-divisibility-of-the-lag)

Let \(R'\) be the product of untouched rough powers and \(K'=n/R'\). Now \(a_{K'}=A\bmod K'\) is fixed. On \(R'\) the \(x_D\) remain independent with density \(f_D\) conditioned on units. Compute the means \(b_i\) of the labels on this narrower fiber under a uniform residue modulo \(R'\), by retaining \(R'\mid k\) and evaluating on any lift of \(a_{K'}\). Then
\[
  \sum_i b_i\le\sum_i\sup_{a\equiv a_K\bmod K}F_i(a)\le S H_0(a_K).
\]
Propose label \(i\) with probability \(b_i/(S H_0(a_K))\), letting unused probability give failure. For a proposed label let \(t_i\) be its actual conditional mean given the generated coordinates and rough lag.

To draw a coin of mean \(t_i/(2b_i)\), express the fiber polynomial in the argument \(A\bmod R'\). Its grouped coefficients \(c'_a\) include the fixed CRT lift phases and satisfy \(|c'_a|\le b_i\), \(c'_0=b_i\). For \(\Phi(a)=\mathbb E[e_{R'}(aA)\mid\text{generated data}]\) at a nonzero address of conductor \(Q=R'/(a,R')\), one has
\[
                     |\Phi(a)|\le\min(4B/\sqrt T,Q^{-1/4}).
\]
Indeed an active local conductor \(q>1\) gives the bound \(4B/\sqrt q\) for its unit-restricted quadratic Gauss sum after subtracting the multiples of \(p\). This is at most \(q^{-1/4}\) since \(p>T\ge(4B)^4\). Use one active factor for the first bound and all active factors for the second. Factoring \(Q\) identifies their bases. Repeated division into \(R'\) gives the whole powers \(D\), hence the cofactors \(P_D=n/D\). The quadratic coefficient for the local \(x_D\) is \(aP_D^2(R'/D)^{-1}\bmod D\). Inactive normalized factors equal one. [Evaluating unit-restricted Gauss sums](arbitrary-intervals-of-a-squared-replica-lag.md#two-estimates-on-the-remaining-unit-squares)

If there are \(J>0\) listed nonconstant addresses, choose one uniformly and open a gate of probability \(\theta=\min(1,J/\lfloor Q^{1/4}\rfloor)\). Use a fair coin on closure. On opening, factor \(Q\) and return a coin of mean
\[
              \tfrac12\left(1+\frac{J\operatorname{Re}(c'_a\Phi(a))}
                                                {\theta b_i}\right).
\]
The coefficients here multiply positive exponentials \(e_{R'}(aA)\). The two bounds on \(\Phi\), together with \(J\le S\), keep the coin in \([0,1]\) including when \(\theta=1\). Averaging gives \(t_i/(2b_i)\). For \(J=0\), including \(R'=1\), use a fair coin. Zero coefficients may remain at listed addresses. The quarter-power complete factorization bound times the opening probability costs \(O(S\operatorname{poly}(L))\) per chosen address. [Factorial prime-range search](sampling-product-congruences-by-prime-size.md#revealing-prime-divisors-only-on-selected-ranges)

On acceptance return the small tuple, the full \(\Delta\), and \(i\). After any failure restart from a fresh small tuple. For each label, the accepted proposal measure per attempt equals the original measure times the conditional mean of \(F_i(A)/(2S Z_0)\) on the generated data. Indeed the initial \(H_0/Z_0\) tilt cancels the label proposal denominator. Integrating proves the requested joint law and gives success probability \(\mathbb EH(A)/(2S Z_0)\ge3/(8S)\).

## Precision and anchors

Under the tilted small proposal, \(\Pr(H_0(a_K)<Z_0\,2^{-v})\le2^{-v}\). Conditional on all data at the label proposal, the probability of selecting a label with \(b_i/H_0(a_K)<2^{-v}\) is at most \(J_{\rm lab}2^{-v}/S\), where \(J_{\rm lab}\) is the written number of labels. Thus proposed labels almost surely have \(b_i>0\), and the extra bits needed for the divisions by \(H_0,b_i\) have polynomial moments after charging \(G+\log_2(2J_{\rm lab})\). Refine each reached denominator until its positivity is certified. A fresh uniform fraction compared with all label cumulative boundaries costs at most a further logarithm of the list length in precision. At the final gate \(\theta^{-1}\le1+R'^{1/4}\). The exact rational coefficients and binomial weights, reduced modular phases, Gauss sums and finite products have polynomial bit costs with these guards. Further refinements against independent uniform comparisons have geometric ambiguity tails. The expected number of full attempts is \(O(S)\).

In the original normalization \(H(0)>0\) gives \(Z_0/h_0\ge H(0)/(nh_0)\). In every row two independent digits coincide with probability at least \(1/D\) by Cauchy–Schwarz. The small square is thus zero with probability at least \(1/K\), and the uniform rough fiber assigns \(1/R\) to zero. More generally, suppose \(a_*\bmod K\) is an attainable square and \(H(a_*)/h_0\ge2^{-g_*}\) at a specified full address. One may take \(G=g_*+\lceil(8m+1)L\rceil\). At each small power every row weight is at least \(D^{-4m}\), hence a specified difference has mass at least \(D^{-8m-1}\) under the two normalized digit draws. Multiply these lower bounds for one choice of roots and retain the specified uniform rough residue.

The small-coordinate digit inversion and its combination with the physical-lag valuation proposal were developed in joint discussion.
