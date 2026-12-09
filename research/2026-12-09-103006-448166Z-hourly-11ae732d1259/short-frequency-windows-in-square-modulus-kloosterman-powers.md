# Short frequency windows in powers of square-modulus Kloosterman sums

Let \(n=pq\) for distinct odd primes, \(M=n^2\), and \(e_m(x)=\exp(2\pi i x/m)\). Fix a unit low digit \(a_0\in[0,n)\) and put
\[
 F(j)=n^{-1}\mathrm{Kl}_{M}(1,((a_0+nj)/2)^2),\qquad j\bmod n.
\]
The Kloosterman sum has phases \(x+b/x\) on units for second argument \(b\); all divisions inside these phases are modular. Let \(h\ge1\) be an integer, charged at its numerical size. Given any unit stride \(u\), one can list all nonzero Fourier coefficients of \(|F(j_0+ut)|^{2h}\) within any supplied interval of \(\lfloor\sqrt n\rfloor\) consecutive frequencies in polynomial bit time in \(h,\log n\). If \(\min(p,q)>4h\), this gives an exact sampler for the bin containing \(t\) under the power-weighted law, using \(B\le n\) consecutive bins of equal lengths up to rounding. Expected work is \((1+B/\sqrt n)\operatorname{poly}(h,\log n)\). A preliminary divisor search returns the factors if the small-prime condition fails. The construction extends the observation of the collaborator on the matrix trace that each missing frequency of the square satisfies one of three monic quadratics. [Matrix trace and the square spectrum](matrix-traces-and-coarse-sampling-of-the-square-kloosterman-spectrum.md)

## Listing a supplied part of the spectrum

The stationary formula gives \(F(j)=\sum_{z^2=1\ (M)} e_M((a_0+nj)z)\), a real number. It is the product of the local factors \(e_{d^2}(a u_d)+e_{d^2}(-a u_d)\) at \(d=p,q\), where \(u_d=(n/d)^{-2}\bmod d^2\) and \(a=a_0+nj\). Write \(E=\{-2h,-2h+2,\ldots,2h\}\) and \(c_e=\binom{2h}{h+e/2}\). For \(e,f\in E\), let \(z_{ef}\) be \(e\bmod p^2,f\bmod q^2\) under CRT. Set \(k_{ef}=z_{ef}\bmod n\). Direct expansion gives
\[
 |F(j_0+ut)|^{2h}=\sum_{e,f\in E} c_ec_f e_M((a_0+nj_0)z_{ef})e_n(tu k_{ef}).       \tag{1}
\]
On the promised semiprime, search for proper divisors up to \(4h\). With factors, group (1) by the frequency residue at each prime. A local group at prime \(d\) is a sum of binomial multiples of powers of a primitive \(d^2\)-th root. If \(d>4h\) the group is a single nonzero term. Otherwise reduce the exponent residues modulo \(d^2\) and the resulting polynomial modulo \(\Phi_{d^2}\) to test for zero exactly. Its degree before reduction is below \(d^2\le16h^2\). A global coefficient is the product of its two local sums and is nonzero precisely when both sums are nonzero. There are at most \((2h+1)^2\) global groups. After a miss every frequency in (1) is distinct. The mean is \(c_0^2\), and the sum of absolute coefficients of the normalized function \(H(t)=|F(j_0+ut)|^{2h}/c_0^2\) is \(A_h=(4^h/c_0)^2\le4h\). The inequality follows by induction from \(\binom{2h}{h}/4^h\ge1/(2\sqrt h)\). Thus \(0\le H\le A_h\) and \(\mathbb E H=1\). At \(e=f\), the global value \(z_{ee}=e\bmod M\) is public. [Stationary formula](factorization-from-magnitudes-of-square-modulus-kloosterman-sums.md)

For a tile centered at \(b\), apply the univariate full-modulus small-root theorem to every monic quadratic
\[
                 (b+x-ue)(b+x-uf)\pmod n,\qquad e,f\in E .
\]
It lists all roots with \(|x|\le\sqrt n/32\) in polynomial bit time. In the version with radius \(n^{1/2-\varepsilon}/2\) take \(\varepsilon=1/\lceil\log_2(2n)\rceil\). The coefficients are reduced modulo \(n\) while preserving the leading one. A bounded number of tiles covers an interval of length \(\sqrt n\), with period wraps handled by splitting. At a root for distinct \(e,f\), either \(b+x\) is one of the public \(ue,uf\bmod n\), or \(\gcd(b+x-ue,n)\) is a proper factor, since \(u(e-f)\) is a unit. At \(e=f\) only the public frequency occurs since \(n\) is squarefree. All actual frequencies are covered. Thus a window of length \(D\) costs \((1+D/\sqrt n)\operatorname{poly}(h,\log n)\). A mixed address gives both primes, and then (1) gives even the phases of the whole spectrum. After a certified miss, the public terms give the whole requested window. After the small-prime search misses, each coefficient is an exact integer multiple of a root of unity. [Coppersmith, univariate modular polynomials, section 1](https://cr.yp.to/bib/2001/coppersmith.pdf)

## Exact bin draws

Use the conventional bins in the \(t\) coordinate with endpoints \(\lfloor in/B\rfloor\), or any supplied partition with the same length bounds and a priced membership test. Propose a uniform \(t\bmod n\) and find its bin \(I\), of length \(T\in\{\lfloor n/B\rfloor,\lceil n/B\rceil\}\). Retain the bin with probability
\[
                       P_I=(T A_h)^{-1}\sum_{t\in I}H(t).
\]
Each attempt succeeds with probability \(1/A_h\). The accepted bin has the power-weighted law. Discard the public proposal point.

Use one uniform binary number throughout the acceptance comparison. A nonzero frequency with least signed representative \(k\) contributes a geometric sum of modulus at most \(\min(T,n/(2|k|))\) before its coefficient. List every address \(|k|\le D\), or use the full list as soon as the factors are known. Omitting the remaining frequencies changes \(P_I\) by at most \(n/(2TD)\le B/D\), since the coefficient mass cancels the envelope and \(T\ge n/(2B)\). Start at \(D\) of order \(\sqrt n\) and double to \(\lfloor n/2\rfloor\). At each partial stage use the real part of the sum with outward rounding allowance at most \(B/D\). Stop when the comparison is decided. The geometric denominator away from frequency zero has magnitude at least \(4/n\); precision and work for each retained term are polynomial in \(h,\log n\) at these stages. Use the exact value \(T\) for the zero-frequency geometric sum.

For any fixed proposed bin the probability of reaching a doubled stage is at most \(\min(1,CB/D_{\rm previous})\). The cost of that stage is \((1+D/\sqrt n)\operatorname{poly}(h,\log n)\). Multiplying and summing over \(O(\log n)\) stages, then allowing for the \(A_h\) expected attempts, proves the claimed expected work. When the full list is used, continue at absolute precision \(2^{-s}\) as necessary. The unconditional probability that the comparison remains unresolved at that precision is \(O(2^{-s})\) over the original uniform number; this pays the polynomial precision cost even when the full list was reached on a narrow band. A known complete sum needs no further frequency search.

The same single comparison implements a Bernoulli variable for the mean of \(H/A_h\) on any one supplied consecutive interval of length \(T\) in the transformed coordinate. Its expected work is \((1+n/(T\sqrt n))\operatorname{poly}(h,\log n)\). Thus even at a binary stride the interval probability can be sampled exactly. Obtaining a fine deterministic numerical value from that comparison requires its own precision analysis.

## Strides with useful signed correlation

For uniform \(j\bmod n\) put \(S(j)=\log|F(j)|\) and let
\[
 G(j)=\frac1{T A_h c_0^2}\sum_{t=0}^{T-1}|F(j+ut)|^{2h}.
\]
The normalized coin just constructed has this conditional mean. The second moment of \(S\) is bounded by an absolute constant on this two-prime fiber. Indeed each local log-cosine is on a translated \(d\)-point grid contained in an odd \(d^2\)-grid. Its lower tail below \(-v\) has probability \(O(e^{-v}+1/d)\) and stops at \(2\log d+O(1)\). Integration bounds each second moment. Its conditional mean over the grid is \(d^{-1}\log|2\cos(2\pi a_0 u_d/d)|\) by the odd-grid product, so \(|\mathbb ES|=O(\log p/p+\log q/q)\). [Conditional log moments on the upper digit](square-modulus-kloosterman-thresholds-averaged-over-the-high-digit.md)

Since \(S\) is the sum of a function on each component, \(S-\mathbb ES\) has frequency support only on the two nonconstant component axes. Only the terms of (1) with exactly one of \(e,f\) zero can contribute to \(\mathbb E_j G(j)(S(j)-\mathbb ES)\). Taking \(\min(p,q)>4h\) as above, if all those addresses obey \(\|u k_{ef}\|_n>D\), geometric summation and the coefficient envelope yield
\[
      |\mathbb E_j G(j)(S(j)-\mathbb ES)|\le C\min(1,n/(TD)).
\]
Here \(\|\cdot\|_n\) denotes the least absolute residue; each Fourier coefficient of the centered log is bounded by its second-moment norm. Hence a supplied stride with centered correlation at least \(\epsilon>0\) in absolute value gives a deterministic verified split by listing frequencies of least absolute value up to \(C'n/(T\epsilon)\). If this exceeds half the modulus, list the whole period. Search work is \((1+n/(T\epsilon\sqrt n))\operatorname{poly}(h,\log n,\log(2+1/\epsilon))\). The unknown sign of the correlation does not affect the search.

A uniform unit stride puts any fixed pure-component frequency of order \(p\) at a uniform nonzero multiple of \(q\), and conversely. Counting such multiples gives probability at most \(C D/n\) of landing at least absolute residue at most \(D\). There are at most \(8h\) such addresses. On balanced inputs, for \(h,1/\epsilon=n^{o(1)}\) and \(n/T\le n^{1/2+o(1)}\), a random unit stride therefore has the stipulated correlation with probability at most \(n^{-1/2+o(1)}\). The sampler and the local frequency search also apply to strides chosen using the full input. Finding a useful one on every input remains open.
