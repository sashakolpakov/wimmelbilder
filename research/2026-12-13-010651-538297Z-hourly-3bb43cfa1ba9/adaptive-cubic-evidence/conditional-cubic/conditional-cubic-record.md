# Conditional high digits in a square-modulus cubic spectrum

Alexander Kolpakov — Thanksgiving 2026

Let \(n=pq\) for distinct odd primes, \(\gcd(6,n)=1\), \(M=n^2\), and \(a\) a unit modulo \(M\). Write \(e_m(x)=\exp(2\pi i x/m)\), let \(P(x)=a(3x-x^3)/2\bmod M\), and draw a frequency \(b\) with probability
\[
 M^{-2}\left|\sum_{x\bmod M} e_M(P(x)+bx)\right|^2 .
\]
Write \(b=b_0+nj\) using canonical digits \(0\le b_0,j<n\). Given a stationary root \(r\) for \(b_0\), the conditional law of the regular \(K\)-bin label of \(t\), where \(j=j_0+ut\bmod n\) and \(u\) is any supplied unit, has an exact classical sampler of expected cost \((1+K/\sqrt n)\operatorname{poly}(\log n)\). A uniform choice of \(r\bmod n\) produces the correct \(b_0\) marginal, and the two reports then come from a single original frequency. The offsets, stride and bin count may be chosen after \(r\) and \(b_0\) are known. The material below applies an existing small-root bin sampler to this conditional cubic experiment and states a public approximation when its mixed-mode tests clear.

## The same-record law

For a proposed root \(r\), take \(b_0=[3a(r^2-1)/2]_n\) and put \(\mathcal R=\{s:s^2=r^2\bmod n\}\). Using the lift \(x=s+nk\) gives the stationary condition \(P'(s)+b_0=0\bmod n\). The inner sum over \(k\) is then \(n\). Its phase \(\alpha_s=e_M(P(s)+b_0s)\) is independent of the chosen lift of \(s\). Orthogonality in \(j\) gives \(\Pr(b_0)=|\mathcal R|/n\) and
\[
 \Pr(j\mid b_0)=\frac1{n|\mathcal R|}
       \left|\sum_{s\in\mathcal R}\alpha_s e_n(js)\right|^2 .
\]
When \(r=0\) the high digit is uniform. When exactly one prime divides \(r\), the full set of roots is \(\{r,-r\}\); both are public and the squared sum gives direct rejection sampling with envelope two. When \(r\) is a unit there are four roots, including the two public ones \(r,-r\). [Earlier cubic stationary-phase calculation](https://github.com/sashakolpakov/wimmelbilder/blob/f076574cbbd42eb29fbbc38d0c4a7358eaa0a0ee/research/2026-12-09-104529-547871Z-hourly-da3d0da6977a/modulated-cubic-lags-and-full-digit-windows.md)

For the unit case, compute the public lift
\[
 c=[1+2b_0/(3a)]_M,\qquad s=r+n\big[((c-r^2)/n)(2r)^{-1}\big]_n .
\]
All stationary roots are \(sz\bmod n\) as \(z\) runs over the four roots of \(z^2=1\bmod M\). Since \(s^2=c\bmod M\), the phase at the lifted root is
\[
               P(sz)+(b_0+nj)sz=(as^3+njs)z\pmod M .
\]
Thus the high-digit intensity is precisely the unit-low Kloosterman power law of the existing root-window algorithm with power one, low residue \([as^3]_n\), high-index stride \(su\bmod n\), and the public carry from \(as^3\) incorporated into the high offset. This reduction does not require a mixed stationary root. [Earlier Kloosterman root-window sampler](https://github.com/sashakolpakov/wimmelbilder/blob/f076574cbbd42eb29fbbc38d0c4a7358eaa0a0ee/research/2026-12-09-103006-448166Z-hourly-11ae732d1259/short-frequency-windows-in-square-modulus-kloosterman-powers.md)

## What a mixed-mode search pays

Use normalized time coordinate \(t\). Put \(\gamma_s=\alpha_s e_n(j_0s)\). Keep all four diagonal terms and just the unordered cross pair of the public roots. The resulting normalized public probability is
\[
 \nu(t)=\frac1n\left(1+\tfrac12\Re\left[
             \gamma_r\overline{\gamma_{-r}}\,e_n(2ur t)\right]\right).
\]
Its mean is \(1/n\) because \(2ur\) is a unit. It lies between \(1/(2n)\) and \(3/(2n)\), and a uniform point with a real rejection coin samples the complete public site. Dropping the diagonals of the two mixed roots would change the normalization.

For each other unordered pair the signed frequency \(h=u(s-s')\) has local values from \(\{0,2ur,-2ur\}\). Only two primes occur, so \(h\) solves at least one of the three monic quadratics made by choosing two different elements \(v,w\) of that set and taking \((h-v)(h-w)=0\bmod n\). A root distinct from all three public labels reveals a proper divisor by a gcd with a difference \(h-v\). Conversely, the two nonzero public labels can occur only for the public pair: over each odd field a difference equal to \(2ur\) fixes the ordered pair uniquely, and the same holds for \(-2ur\).

To clear least signed frequencies \(|h|\le D\), tile the range by intervals of radius \(\sqrt n/32\) and use the monic, full-modulus univariate small-root theorem on each shifted polynomial. The endpoint fraction follows, for instance, by taking \(\epsilon=1/\lceil\log_2(2n)\rceil\) in the radius \(\tfrac12 n^{1/2-\epsilon}\) bound. It takes \((1+D/\sqrt n)\operatorname{poly}(\log n)\) bit work to return a verified factor or certify absence of the other differences in the band. [Cohn and Heninger, *Ideal forms of Coppersmith's theorem and Guruswami–Sudan list decoding*](https://arxiv.org/abs/1008.1284)

After clearance the normalized geometric sum over any interval \(I\) for any omitted frequency has absolute value at most \(1/(2D)\), in the convention \(n^{-1}\sum_{t\in I} e_n(ht)\). Five omitted pairs, each with coefficient modulus \(1/2\) for the real cross term, imply
\[
 |\Pr(t\in I\mid b_0)-\nu(I)|\le 5/(4D),\qquad
 \operatorname{TV}(\text{true bins},\text{public bins})\le 5K/(8D).
\]
The second conclusion applies to an entire \(K\)-interval partition, including singletons and empty pieces. For an adaptive protocol of at most \(T\) *fresh* records, choose for each query \(D\ge5TK/(8\varepsilon)\), or list the whole period if this is smaller. A discovered divisor is verified. Otherwise the sequential public-baseline simulation has at most \(\varepsilon\) total coupling failure by summing the conditional disagreement probabilities along the simulated paths. Equivalently it can be coupled to an ideal process stopped at the same public factor certificate. Conditioning a transcript after the fact on the absence of all factor exits may change its distribution. For \(T,\varepsilon^{-1}\le \exp(O(Q_n))\) and \(K\le\sqrt n\,\exp(O(Q_n))\), the total search and simulation still cost \(\exp(O(Q_n))\operatorname{poly}(\log n)\), with \(Q_n=(\log n)^{1/4}(\log\log n)^{3/4}\). Refinements on one retained physical point require a bound for the full joint partition.

For an exact sample of a regular bin propose it with its uniform-site mass \(w\ge1/(2K)\), and accept with probability \(\Pr(I\mid b_0)/(4w)\). Proposals have overall acceptance \(1/4\). After a clearance, its difference from the computable public value \(\nu(I)/(4w)\) is at most \(5/(16wD)\). Compare one retained uniform number to this enclosure and double \(D\) if ambiguous. A discovered factor gives the full four-root law and a geometric-sum comparison with the same ticket. The cost at radius \(D\) is \((1+D/\sqrt n)\operatorname{poly}(\log n)\), paid with probability \(O(\min(1,K/D))\) after the preceding stage. There are \(O(\log n)\) stages and lazy certified real comparisons have polynomial expected precision cost. This reproves the stated invoice specialized to the cubic record. A prescribed \(b_0\) without a supplied modular root has an additional root-acquisition issue.

## Independent finite controls

Across four semiprimes and two unit coefficients, a direct Fourier transform of the original cubic covered 61,256 full-frequency cells. All 620 supplied-root cases agreed with the conditional law; 488 unit cases also agreed with the Hensel transfer, and 132 nonunit cases had only their stated public roots. The normalized public-baseline bounds held in 4,392 partition tests. Two registered 150-bit tests used certified FLINT lattice reductions at radius \(2^{24}\); six four-dimensional certificates sufficed. The fixed public root cleared; the separately planted address exposed a nonpublic difference \(2^{23}+1\) and split the input. No native prime entered these two searches. At \(n=1009\cdot1013\), 64 returned labels took 253 proposal tickets, including 69 factor repairs and 184 public clearances. The actual accept/reject decision matched the independent full stationary-root law on every identical ticket. This operational stream used direct finite band searches; the large fixtures separately exercised the small-root code. None of these tests supplies a factor on arbitrary bare inputs.
