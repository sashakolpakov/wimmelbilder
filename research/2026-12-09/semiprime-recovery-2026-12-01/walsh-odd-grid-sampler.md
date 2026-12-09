# Exact Fourier-power sampling for a Walsh word on an odd grid

Let \(N\ge3\) be odd, \(M=2^t\le N\), and let \(\epsilon_0,\ldots,\epsilon_{t-1}\in\{-1,1\}\) be public. Put \(e(x)=\exp(2\pi i x)\) and
\[
 F_M(z)=\prod_{i=0}^{t-1}(1+\epsilon_i z^{2^i}).
\]
There is a classical sampler, given only these inputs, for the exact law
\[
                   \Pr(k)=|F_M(e(k/N))|^2/(NM),\quad 0\le k<N .
\]
It uses expected polynomial bit work in \(\log N\). The normalization follows from Parseval since the \(M\) coefficients are signs and their exponents are distinct modulo \(N\).

## A positive proposal from the dyadic grid

Take \(L=4M\). First draw \(j\) on the \(L\)-grid with weight \(|F_M(e(j/L))|^2/(LM)\). Start with \(j\bmod4\) uniform. For \(h=3,\ldots,t+2\), lift the known residue modulo \(2^{h-1}\) to one of its two extensions \(v\bmod 2^h\) with probability
\[
                  (1+\epsilon_{t+2-h}\cos(2\pi v/2^h))/2 .
\]
The cosines have opposite signs on the two extensions. Multiplying the probabilities gives the stated dyadic law.

Write \(T_b(x)=\sum_{d=0}^{b-1} e(dx)\) and \(\Phi_b=|T_b|^2/b\). Set \(K=2\Phi_{2M}-\Phi_M\), \(Q=2\Phi_{2M}+\Phi_M\). The Fourier multiplier of \(K\) is one on \(|d|<M\), and its support lies in \(|d|<2M\). Sampling on the \(L\)-grid therefore gives the exact interpolation identity
\[
 F_M(e(\theta))=L^{-1}\sum_j K(\theta-j/L)F_M(e(j/L)).
\]
There is no alias between the stated supports. Also \(L^{-1}\sum_jQ(\theta-j/L)=3\). Since \(|K|\le Q\), Cauchy–Schwarz gives
\[
 |F_M(e(\theta))|^2\le 3J(\theta),\qquad
 J(\theta)=L^{-1}\sum_j |F_M(e(j/L))|^2 Q(\theta-j/L).
\]

To draw the odd-grid proposal, put \(B=\lceil N/M\rceil\ge2\). Independently of \(j\), choose a centered integer \(v\in[-(N-1)/2,(N-1)/2]\) with weights
\[
 g(v)=2^{-2\lfloor\log_2(1+\lfloor |v|/B\rfloor)\rfloor}.
\]
Draw the dyadic shell by its exact rational mass, then an integer uniformly inside it. Each shell at level \(i\) has at most \(2B2^i\) entries, so \(G=\sum_v g(v)\le4B\). Use \(k=\lfloor jN/L\rfloor+v\bmod N\), \(x=k/N-j/L\). Accept the pair with probability \(Q(x)/(8M g(v))\). Indeed \(Q(x)\le\min(5M,1/(2M\|x\|^2))\), where the second bound is used for nonintegral \(x\). For \(|v|\ge B\), the circular distance is at least \((|v|-1)/N\ge |v|/(2N)\). These two bounds give \(Q(x)\le8M g(v)\), also in the last partial shell.

On a surviving pair, accept \(k\) with probability \(|F_M(e(k/N))|^2/(3J(k/N))\). Restart the entire proposal on either rejection. For each \(j,k\) there is exactly one \(v\). Summing over \(j\), the first acceptance leaves mass \(J(k/N)/(8M^2G)\) at \(k\). The second gives the desired law with total acceptance \(N/(24MG)\ge1/192\).

## Evaluating the proposal without enumerating its grid

For the prefix of length \(m=2^i\), let \(c_m(d)\) be the autocorrelation of its real coefficient list, extended by zero outside its support. Thus \(F_m(z)F_m(z^{-1})=\sum_dc_m(d)z^d\). Keep only nonnegative differences in \(C_m(z)=\sum_{d\ge0}c_m(d)z^d\), starting with \(C_1=F_1=1\). Then
\[
 \begin{split}
 F_{2m}(z)&=(1+\epsilon_i z^m)F_m(z),\\
 C_{2m}(z)&=2C_m(z)+\epsilon_i z^m F_m(z)F_m(z^{-1}).
 \end{split}
\]
The shifted term in the second line has exponents \(1,\ldots,2m-1\), while the oppositely shifted term has only negative exponents. Differentiate these recurrences along with their values. The multiplier of \(Q\) on \(|d|<M\) is \(3-2|d|/M\). Orthogonality on the dyadic grid now yields
\[
 J(\theta)=3|F_M(z)|^2-\frac4M\Re\!\left(zC'_M(z)\right),\qquad z=e(\theta).
\]
This evaluation takes \(t\) updates. In differentiating, \(z(d/dz)F_m(z^{-1})=-(z^{-1})F'_m(z^{-1})\).

All Bernoulli comparisons can use certified real intervals and independent lazy uniform bits. At nonzero \(k\), \(Mk/N-j/4\) is nonintegral with denominator at most \(4N\), since \(N\) is odd and \(M\) is a power of two. This gives \(\Phi_M(k/N-j/L)\ge1/(4MN^2)\). Consequently \(J(k/N)\ge1/(4N^2)\). At \(k=0\), half the dyadic power is on odd \(j\), for which \(\Phi_M(-j/L)\ge1/(2M)\), giving \(J(0)\ge1/4\). Evaluate any geometric quotient at a removable singularity by its integer length. Otherwise its sine denominator at these rational arguments is at least \(2/(NL)\) in absolute value.

For \(b\) bits of absolute comparison precision it suffices to use \(b+O(\log N)\) guard-adjusted bits. For instance, dividing \(F_m,zF'_m,C_m,zC'_m\) by \(m,m^2,m^2,m^3\), respectively, keeps their exact magnitudes at most one. The resulting updates have bounded coefficients and bounded Lipschitz constants on the radius-two disks. Error amplification over \(t\) updates and the inverse lower bound on \(J\) are both polynomial in \(N\). A comparison remains unresolved after \(b\) uniform bits with probability \(O(2^{-b})\), including for a bias of zero or one. Rational-angle phase evaluation and interval refinement therefore cost expected polynomial bit work.

This supplies an address for any prescribed Walsh signs. If the signs are independent fair bits, their averaged address law is exactly uniform, because the mean of \(|F_M(e(k/N))|^2\) over those signs is \(M\) at every \(k\). To use a prescribed mask for factoring, one still needs a lower bound on its mass at addresses with a proper gcd with \(N\).

A finite check used all 165 choices of Walsh signs and dyadic lengths \(M\le N\) for \(N=3,5,9,15,17,21,33\). The integer autocorrelation recurrence agreed coefficient by coefficient. Direct sums checked 8,972 dyadic probabilities and 3,661 odd-grid evaluations, including the rejection bounds. The largest observed discrepancy in \(J\), divided by \(\max(1,J)\), was \(3.1\times10^{-14}\) or less.
