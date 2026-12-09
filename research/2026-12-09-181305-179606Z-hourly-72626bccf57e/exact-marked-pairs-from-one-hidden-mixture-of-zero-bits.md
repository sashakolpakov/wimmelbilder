# Exact marked pairs from one hidden mixture of zero bits

Fix \(n\ge2\) and \(L=\lceil\log_2(2n)\rceil\). There is a single Bernoulli observation on this modulus from which one can sample a family of exact joint residue laws. To define the observation, use the two common-coordinate words with menu size \(k=1\) and replication count \(b=1\). Let \(d=w_2-w_1\bmod n\). Choose \(i\) uniformly from \(0,\ldots,2L\), and in the law weighted by \(P_{r_i}(d/n)\), \(r_i=1-2^{-i}\), observe only \({\bf1}_{d=0}\). The draw is normalized at the chosen width before its index is discarded. The width menu depends solely on the input bit length.

Given independent draws of this bit, consider an output request on the **same** \(n\). For unit coefficients \(c_i\bmod n\), take \(w_i=x+c_i y_i\) from a uniform triple subject to \((y_i\prod_{a=1}^k(x-a))^L=0\bmod n\), \(i=1,2\). Condition \(b\) independent records on equality of their ordered pairs, and weight that common pair by \(f(d)=P_r(d/n)^m\). Here \(1\le b\le Ck\) for a fixed integer \(C\ge1\), \(m\ge1\) is binary, and \(0\le r<1\) is rational. We use the circle kernel \(P_r(u)=(1-r^2)/(1-2r\cos(2\pi u)+r^2)\).

**Result.** The full normalized pair can be sampled exactly. Its expected local bit work is \((1+\sqrt k)\operatorname{poly}_C(L,\log(2b),\log(2m),\operatorname{bits}(r))\), and it uses polynomially many hidden-mixture bits in expectation. The location of either coordinate and the width of each source bit remain hidden in this reduction. Conversely the ordinary full-pair sampler gives the source bit by choosing one of the stated widths, requesting a pair at \(k=b=m=1\), and testing equality. Both directions preserve the modulus. The input bit law is supplied in the forward direction.

## Deterministic calibration on the known prime bases

We use the zero-odds calculation from the prime-count reader. On the source experiment, a prime \(p\mid n\) adds the factor \(1+v_p\), \(v_p=1-1/p\), to the difference weight at \(p\mid d\). Trial-divide through \(Y=100L^4\), stripping the entire powers of primes found, and call the remaining cofactor \(m_0\). If \(m_0=1\) the exact count is known. Otherwise let \(h=\omega(m_0)\), \(U=\lfloor(\log_2 m_0)/3\rfloor\). For the known small bases put
\[
 Z_{1s}=\prod(1+v_p),\quad Z_{0s}=\prod(1+v_p/p),\quad
 Z_s(r)=\sum_{S} v_S Q_{n/S}(r)/Q_n(r),
\]
where \(S\) runs over their squarefree products, \(v_S=\prod_{p\mid S}v_p\), and \(Q_M(r)=\sum_{a=1}^{M-1}P_r(a/M)\). In particular \(Q_1=0\). Let \(A(r)=P_r(0)Z_{1s}/[Q_n(r)Z_s(r)]\). The actual zero odds \(\mathcal O(r)\) obey
\[
 e^{-0.006}2^h A(r)\le\mathcal O(r)\le2^h A(r),\qquad
 1\le Z_s(r),\quad Z_{0s}\le1+L .
\]
These bounds use the original modulus in every progression sum. The known-base odds satisfy \(A(0)\le2/m_0\), \(A(r)\ge3n^2\) at \(1-r\le n^{-2}\), and increase with logarithmic derivative at most \(4/(1-r)\). [Zero odds, endpoints and derivative bounds](counting-prime-bases-from-poisson-marked-zero-differences.md#zero-odds-on-the-original-modulus)

For calibration let \(S\) contain each known base independently with probability \(v_p/(p+v_p)\). Then \(Z_s(r)/Z_{0s}=\mathbb E H_r(S)\), where \(H_r(S)=S Q_{n/S}(r)/Q_n(r)\) decreases from one to zero. Indeed, at \(r=0\) it is \((n-S)/(n-1)\). Otherwise, with \(c=-\log(r)/2\), define \(D_c(M)=\coth(Mc)-\coth(c)/M\). The Poisson grid sum gives \(H_r(S)=D_c(n/S)/D_c(n)\). On \(M\ge1\),
\[
 D_c'(M)=\coth(c)/M^2-c/\sinh^2(Mc)>0
\]
by \(\sinh(Mc)\ge M\sinh(c)\) and \(\sinh(c)\cosh(c)>c\). This monotonicity permits deterministic approximation at every width using one list.

Take \(D=\lceil 10^6(1+L)^2\rceil\) equally weighted atoms, initially all one. For each known prime, mix the current measure with its pushforward under multiplication by \(p\), using the exact rational inclusion probability above. Sort the at most \(2D\) new atoms and replace them by the \(D\) inverse-CDF quantiles at \((j-1/2)/D\), \(1\le j\le D\). This changes the cumulative distribution by at most \(1/D\) uniformly. The mixture operation itself cannot increase the supremum of the cumulative distribution error, since it evaluates the old cumulative distribution at \(x\) and \(x/p\). After at most \(L\) steps the error is at most \(L/D\). For any decreasing function valued in \([0,1]\), integrating its superlevel probabilities gives the same bound on expectation error. Every atom in the list divides \(n\). The mixture and quantile calculations use polynomially many bit operations.

Consequently the same atoms approximate \(Z_s/Z_{0s}\) at all the widths with absolute error \(L/D\), while the true value is at least \(1/(1+L)\). Evaluate each \(H_r\) to another \(1/D\) absolute error, clipping to \([0,1]\), and hence compute positive rational approximations \(\widehat A_i\) with \(|\log(\widehat A_i/A(r_i))|\le0.001\). For the arithmetic use \(Q_M=M(1+r^M)/(1-r^M)-(1+r)/(1-r)\) with \(Q_1=0\) exactly. The bound \(Q_n\ge(n-1)(1-r)/(1+r)\), \(1-r_i\ge2^{-2L}\), and \(Z_s\ge1\) give polynomial guards for absolute and relative precision as required. All of this computation is deterministic.

## Reading the hidden mixture

Write \(s(x)=x/(1+x)\) and \(J=2L+1\). For each candidate rough count \(j\in[0,U]\), compute the interval with endpoints
\[
 D_j^-={1\over J}\sum_i s(0.99\cdot 2^j\widehat A_i),\qquad
 D_j^+={1\over J}\sum_i s(1.01\cdot 2^j\widehat A_i).
\]
The true mean belongs to the interval for \(h\), by the zero-odds and numerical bounds. For \(j<U\), the sequence \(2^j A(r_i)\) starts below one since \(2^U\le m_0^{1/3}\) and \(m_0>Y\). It ends above one. Integrating the logarithmic derivative between consecutive widths bounds each increase by a factor of \(16\). At the first crossing, \(x=2^j\widehat A_i\) belongs to \([0.99,17]\). On that interval
\[
 s(1.98x)-s(1.01x)={0.97x\over(1+1.98x)(1+1.01x)}>1/100 .
\]
The minimum is at an endpoint, as follows by differentiating. Every other summand also increases. Therefore \(D_{j+1}^- - D_j^+>1/(100J)\). Compute the endpoints to error at most \(1/(2000J)\). Estimate the one mixture mean to \(1/(1000J)\) with failure probability at most \(0.01\), by Hoeffding's inequality on a fixed \(O(J^2)\) fresh bits. Choose the closest interval and add the number of known bases. Independent repetitions of this bounded-work count estimate give an integer estimate with exponentially small error probability by taking their median. Every repetition uses the same width distribution.

## An exact coin from estimates with two-sided errors

Let \(t=t_H\in[0,1]\) be a probability indexed by an unknown integer \(H\). Suppose a cheap estimate \(G\) after amplification has error probability at most \(e\), and a verified calculation recovers \(H\) at cost \(T\). Assume absolute enclosures for each written \(t_j\) cost polynomial work per requested precision, and a known \(B\ge1\) bounds both likelihood ratios in the form
\[
 t_j\le B t,\qquad 1-t_j\le B(1-t)
\]
for every possible estimate. Choose a public rational \(0<\delta<1\) and amplify to \(e\le\delta/(16B)\). With probability \(1-\delta\) use a fresh estimate and return a \(t_G\)-coin. On the other branch find \(H\) exactly and draw a \(t\)-coin. After a zero change it to one with probability \(x_+\). After a one change it to zero with probability \(x_-\), where
\[
 x_+={(1-\delta)\mathbb E (t-t_G)_+\over\delta(1-t)},\qquad
 x_-={(1-\delta)\mathbb E (t_G-t)_+\over\delta t}.
\]
Only the ratio belonging to an observed branch is needed. Its denominator is positive. Each ratio is at most \(1/16\), because its numerator vanishes on a correct estimate, and the positive differences are bounded respectively by \(1-t_G\) and \(t_G\). The net probability of returning one is exactly \(t\) by subtracting these two expectations.

For either required ratio write \(u=1-t\) or \(t\) for the branch probability, and \(d_G\) for its positive difference. To make a coin of odds \(x\), repeatedly choose between two trials. With probability \(1-\delta\), generate an independent fresh estimate and a coin of mean \(d_G\), returning one on success. With probability \(\delta\), draw a coin of mean \(u\), returning zero on success. The result has mean \(x/(1+x)\). The bounded-odds construction converts it to an \(x\)-coin using a constant expected number of such races, including at \(x=0\). Each race uses at most \(1/(\delta u)\) expected rounds, whereas its outer branch is entered with probability \(\delta u\). Thus each sign costs only a constant expected multiple of the amplified-estimate and local coin costs, plus the verification charge \(\delta T\) overall. Use fresh randomness for each comparison and keep the verified \(H\) throughout its branch. Computing a positive difference to absolute precision and comparing with a fresh uniform tape costs polynomial expected work even when the two values coincide. [Bounded-odds construction and its cost](exact-sampling-of-one-poisson-marked-difference-without-the-factor-list.md#an-exact-coin-from-a-verified-partial-prime-list)

## Using the corrected coin for the marked pair

For \(k<n\) list all prime divisors through \(Y'=4L(k+1)\), with their powers, by the factorial-block search costing \((1+\sqrt k)\operatorname{poly}(L)\). Let \(a\) be the number listed, \(H=\omega(n)\), and \(\lambda=(1+1/k)^b-1\). The count-dependent part of the known-count sampler is the weight of the zero bucket. For a proposed count \(j\) use
\[
 h'_j=\min(L,\max(0,j-a)),\qquad
 U_j=Z_{\rm sm}(1+\lambda)^{h'_j},\qquad
 Z_{\rm sm}=\prod_{k<p\le Y',\,p\mid n}(1+\lambda(1-k/p)).
\]
At the true count \(h'_H\) counts exactly the remaining prime bases. On the nonzero signed halves of the grid use clipped dyadic distance buckets, counting the even midpoint once. For a bucket with left distance \(v\) and length \(\ell_v\), its envelope is \(\ell_v f(v)\). Put \(K=\sum_v\ell_v f(v)/f(0)\), counting both signs when present. The probability of proposing the zero bucket is
\[
                         t_j={U_j\over U_j+K}.
\]
For each alternative, zero and nonzero, the probability ratio relative to the true count is at most \(\max(U_j/U_H,U_H/U_j)\le e^{CL}\). This follows by comparing the odds, and also holds directly when a bucket has zero mass. The odds ratios only involve the exponent difference since \(Z_{\rm sm}\) is common. Use the preceding correction with \(B=2^{2CL}\), \(\delta=1/n\), and verified trial division for \(H\) costing \(O(n\operatorname{poly}(L))\). Its expected verification charge is polynomial. Amplification requires only \(O_C(L)\) independent count estimates per amplified guess.

To evaluate these coins compute the ratios \(f(v)/f(0)\le1\) by clipped binary powering with \(O(\log(2m))\) extra guard bits. The analogous computation of \(1+\lambda\) uses \(b\log(1+1/k)\le C\) and a \(\log(2b)\) guard. We have \(K\le n\), \(U_j\ge1\), and \(\log U_j\le2CL\), so the scaled sums yield every \(t_j\) and its positive differences to the required absolute precision in polynomial bit work.

After the corrected bucket coin, all random steps are independent of the count estimate. For a nonzero proposal select the signed bucket using weights scaled by \(f(1)\), so at least one weight is one. Within it choose a uniform distance and thin by the ratio to the left-end mark. Draw the factored reference divisor with mass proportional to \(\prod_{p\mid S}\lambda(1-k/p)/S\) on squarefree products of active bases \(p>k\). Round the distance up to the next multiple of \(S\) on the same half and thin by the endpoint mark ratio. Fill the first word uniformly outside the menu at each selected base and uniformly on the remaining digits. At zero require the independent reference divisor to be one. Use the known small-prime zero-word weights and a uniform first-word proposal on the residual modulus. Thin it by \((1+\lambda)^{-c(w)}\), where \(c(w)\) counts residual bases dividing \(\prod_{i=1}^k(w-i)\). This count uses only the gcd of that product with the residual modulus and the factor search on that gcd. Its expected search charge is \(O(L\sqrt{k}\operatorname{poly}(L))\), using the independent uniform residual word and hit probability \(k/p\) at each residual prime. [Full branch laws and shifted-product algorithm](centered-poisson-marks-of-shared-coordinate-projections.md#including-zero-with-a-supplied-prime-count)

Restart the whole attempt on any rejection. The corrected coin gives exactly the true count's bucket probabilities. The nonzero envelopes overestimate the punctured mass by at most three, and the zero acceptance after the empty-reference test is at least \(3/4\). The expected number of attempts is consequently at most \(4 Z_0\), with \(Z_0=\prod_{p>k,\,p\mid n}(1+\lambda(1-k/p)/p)\le(1+L)^{3^C}\). This proves the asserted work and hidden-bit bounds. When \(k\ge n\), all local fibers are constant and the marked difference and uniform first word can be drawn directly. The only externally supplied observation used in the forward construction is the hidden-width zero bit on the original modulus.
