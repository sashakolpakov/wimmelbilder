# Periodized quadratic power and Fejér sampling

Multiplying the unreduced square sum by a comb of shifts through multiples of \(N\) gives a continuous power law close to the discrete Fourier power with independent Fejér jitter. The comb has a polynomial binary description. An exact rejection sampler for its normalized power on balanced semiprimes uses \(\Theta(\sqrt N)\) proposals and polynomial expected bit work per proposal.

Let \(N\) be odd and squarefree, and put \(r=\omega(N)\ge2\). Fix a full-rank quadratic naming table with least positive representatives \(u_b<N\) indexed by \(b\in\{0,1\}^r\), and signs \(\sigma_b=(-1)^{v\cdot b}\) for a tag that selects a conductor \(1<s<N\). With \(e(x)=\exp(2\pi i x)\), set
\[
F(\xi)=2^{-r}\sum_b\sigma_b\frac1N\sum_{y=0}^{N-1}e(\xi u_b y^2),
\qquad D_J(z)=\frac1J\sum_{j=0}^{J-1}e(jz),\qquad
\Psi(\xi)=F(\xi)D_J(N\xi).
\]
Write \(F=\sum_m a_m e(m\xi)\), with degree \(D<N^3\) and \(\sum_m|a_m|\le1\). The complete Gauss sums give \(|F(k/N)|^2=1/s\) if \(N/\gcd(k,N)=s\), and zero otherwise. Thus \(A=\sum_{k=0}^{N-1}|F(k/N)|^2=\varphi(s)/s\ge1/(r+1)\). For the lower bound, the \(i\)-th prime of \(s\) is at least \(i+1\). The \(2^r\) words of the supplied table are enumerated by modular multiplication and included in the costs below. [Complete Gauss sums at rational centers](unreduced-square-peaks-and-resolving-band-power.md#exact-rational-centers)

## Exact norm and total variation

Orthogonality of the integer exponents \(m+jN\) gives
\[
\|\Psi\|_2^2=\frac1{J^2}\sum_{m\equiv m'\,(\mathrm{mod}\,N)}
 a_m\overline{a_{m'}}\left(J-\frac{|m-m'|}{N}\right)_+.
\]
This counts all overlaps of lifts. For \(J>D/N\), discrete orthogonality makes the constant part of the triangle equal to \(A/(NJ)\), so
\[
\|\Psi\|_2^2=\frac{A}{NJ}-\frac1{NJ^2}\sum_{m\equiv m'\,(\mathrm{mod}\,N)}
 |m-m'|a_m\overline{a_{m'}}.
\]
The second term has absolute value at most \(D/(NJ^2)\).

Use coordinates \(\xi=(k+z)/N\bmod1\) with \(0\le k<N\) and \(-1/2\le z<1/2\). The reference law \(q_J\) has uniform \(k\) and independent \(z\) with density \(f_J(z)=J|D_J(z)|^2\). This density integrates to one. Put \(g=|F((k+z)/N)|^2\), \(g_0=|F(k/N)|^2\), \(\mu=\mathbb E_{q_J}g=J\|\Psi\|_2^2\), and \(\mu_0=\mathbb E_{q_J}g_0=A/N\). The two laws have densities \(g/\mu\) and \(g_0/\mu_0\) relative to \(q_J\). Consequently
\[
\mathrm{TV}=\tfrac12\mathbb E_{q_J}|g/\mu-g_0/\mu_0|
 \le\frac{\mathbb E_{q_J}|g-g_0|}{\mu_0}
 \le\frac{\pi D(1+2\log J)}{JA}.
\]
The first bound uses \(|\mu-\mu_0|\le\mathbb E|g-g_0|\). For the second, \(|F|\le1\) and \(|F'|\le2\pi D\) give \(|g-g_0|\le4\pi D|z|/N\). On the centered interval the sine quotient gives \(f_J(z)\le\min(J,(4Jz^2)^{-1})\). Splitting at \(|z|=1/(2J)\) gives \(\mathbb E|z|\le(1+2\log J)/(4J)\).

Take \(J=N^4\). Then \(\deg\Psi<D+NJ=O(N^5)\), every exponent has \(O(\log N)\) bits, the relative norm error from \(A/(NJ)\) is at most \(1/(NA)\), and the total variation is \(O(\log N/(NA))\). The jittered discrete law always gives a proper gcd at the center \(k/N\). The continuous power law therefore does so with probability at least one minus the displayed total variation. [Integration over an addressed cell](integrating-a-prescribed-cell-of-the-periodized-square-power.md)

## Exact rejection on balanced semiprimes

Assume now \(N=pq\) with distinct odd primes \(p<q<2p\). The selected \(s\) is either \(p\) or \(q\), so \(s>\sqrt{N/2}\) and \(\mu=\Theta(N^{-1})\). For all cells the bound at the center and \(|F((k+z)/N)-F(k/N)|\le\min(2,2\pi D|z|/N)\) give
\[
g(k,z)\le M(|z|)=B+2\min(2,L|z|)^2,\qquad
 B=4/\lfloor\sqrt N\rfloor,\quad L=7N^2 .
\]
Use a rational step envelope \(h\) for \(f_Jg\). On \(|z|\le1/J\) use height \(JM(1/J)\). On \(a<|z|\le b\), with \(a=2^i/J<1/2\), \(b=\min(2a,1/2)\) and \(i\ge0\), use height \(M(b)/(4Ja^2)\). The integrated height \(H=\int h\) is at least \(B\) because the Fejér envelope majorizes the probability density \(f_J\). The constant part integrates to \(O(B)\). The additional central mass is \(O((L/J)^2)\), and the additional shell masses are \(O(\min(1,(La)^2)/(Ja))\). Geometric summation on either side of \(a=1/L\) gives \(O(L/J)\). At \(J=N^4\) this proves \(H=\Theta(N^{-1/2})\).

Each proposal draws a uniform \(k\), selects a shell with probability proportional to its length times its height, and draws uniform \(z\) in the shell. Accept with probability \(f_J(z)g(k,z)/h(z)\). This yields the exact normalized power of \(\Psi\) under the cell map. The success probability per proposal is \(\mu/H=\Theta(N^{-1/2})\).

There are \(O(\log J)\) shells. Their endpoints and heights have \(O(\log(NJ))\) bits each, and their exact rational masses can be summed using \(O(\log J\log(NJ))\) bits even with a product denominator. Sample the shell and \(k\) using rational coins. Generate the uniform proposal and comparison reals lazily from fair bits. To enclose the comparison ratio to error \(2^{-t}\), \(O(\log(NJ)+t)\) bits of argument and function precision suffice. Indeed \(h\ge B/J\), both \(F\) and \(D_J\) have modulus at most one, and their derivative bounds are \(2\pi D\) and \(\pi(J-1)\) in their own arguments. Evaluate \(D_J\) using the sine quotient at a centered dyadic approximation, using the exact value one at zero. At a nonzero dyadic argument the sine denominator is bounded below by twice its distance from zero. The \(2^r\) normalized sums for \(F\) are truncated theta evaluations at rational frequencies. The independent uniform comparison real lies within \(O(2^{-t})\) of its threshold with probability \(O(2^{-t})\), so expected comparison work per proposal is \(2^r\operatorname{poly}(\log(NJ))\) bits. [Hiary's truncated theta evaluation, Theorem 1.1](https://annals.math.princeton.edu/wp-content/uploads/annals-v174-n2-p03-p.pdf#page=2)

The sampler can return the cell label and lazy jitter, or any requested finite dyadic bin of the circle coordinate. For a \(b\)-bit bin, refine the proposal's uniform real until its affine image lies in one bin. Within any chosen cell and shell there are at most \(2^b+2\) boundary preimages. The proposal probability of a boundary-crossing \(t\)-bit prefix is at most \(O((2^b+2)2^{-t})\) uniformly in the chosen cell and shell. Average this bound under the full proposal mixture before conditioning on acceptance; that conditioning costs at most the reciprocal overall acceptance probability \(H/\mu\). The additional expected bit cost is therefore polynomial in \(b+\log N\). Including rejections, at \(O(\log N)\) output precision the expected bit work on these inputs is \(\sqrt N\operatorname{poly}(\log N)\). This exceeds \(L_N[1/4,O(1)]\).
