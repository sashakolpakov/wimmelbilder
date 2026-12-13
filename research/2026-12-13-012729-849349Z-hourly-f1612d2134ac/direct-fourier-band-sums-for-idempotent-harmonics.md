# Fourier bands and algebraic masks for the idempotents of a composite

Alexander Kolpakov — Thanksgiving 2026

On the idempotents modulo an unfactored odd integer \(n\), the logarithm of the Fourier magnitude has little energy outside explicit quadratic congruences. With two prime-power components, these congruences give a smooth log-energy on any band of length \(\sqrt n\) to \(B\) absolute bits, or a factor, in polynomial time in \(B,\log n\). They also evaluate global polynomial unit and zero masks, including the energy of a single mixed mode selected by a quadratic character. For distinct primes \(p,q>3\), related searches sample an exact regular bin of a cubic upper digit or of the Fourier transform of eight signed sites. A fixed number of adaptive interval tests can then be sampled jointly on that frequency to prescribed total variation. On arbitrary odd composites the same quadratic search certifies a public replacement for interval reports of one mixed square root under fresh arithmetic-progression dithers. Choosing tests that recover a factor on every input remains open.

## The shell and its characters

Write \(e_m(x)=\exp(2\pi i x/m)\), and let \(\mathcal I_n=\{u\bmod n:u(u-1)=0\bmod n\}\). This set occurs as a concentration shell for a tensor of phase factors evaluated on the same residue. For \(H=2^s\),
\[
 \prod_{i=0}^{s-1}\frac{1+e_n(2^iu(u-1))}{2}
 =H^{-1}\sum_{t=0}^{H-1}e_n(tu(u-1)).
\]
Each factor has magnitude at most one, and the product equals one on \(\mathcal I_n\). On the projective line the rational function \(u(u-1)\) has divisor \([0]+[1]-2[\infty]\). Its two zero sections can be chosen independently at the prime-power components of the base ring. The output characters live on the ambient additive group of residues. Within the shell the Boolean operation is \(u\star v=u+v-2uv\), the symmetric difference of the local choices.

For each exact prime-power component \(d=p^a\parallel n\), let \(E_d=(n/d)((n/d)^{-1}\bmod d)\bmod n\). It is one at \(d\) and zero at the other components. Put
\[
 S_\ell=\sum_{u\in\mathcal I_n}e_n(\ell u)
       =\prod_d(1+e_n(\ell E_d)),\qquad
 \widehat f(h)=n^{-1}\sum_{k\bmod n}f(k)e_n(-hk).
\]
The first identity follows from the subset sums of the \(E_d\). For odd \(n\) every factor at \(\ell=2k\) is nonzero. Primality, parity and exact perfect-power tests may be performed at the outset. Below the input has at least two distinct prime factors. Components and their inverses enter the proofs alone.

A supplied band consists of \(h=a+vt\bmod n\), \(0\le t<W\le n\), with \(\gcd(v,n)=1\). This includes wrapped bands. A zero stride gives a singleton, and a proper nonunit stride exposes a divisor. For public weights \(0\le w_h\le1\), write \(\mathcal E_I(f)=\sum_{h\in I}w_h|\widehat f(h)|^2\). We consider weights with a polynomial-bit evaluation routine. Indicator and triangular weights suffice for the examples.

## An energy certificate for any number of components

Set \(L(k)=\log|S_{2k}|\), with natural logarithms. Each component contributes a function on its own cyclic factor. Its nonconstant coefficients occur only at \(h=2jE_d\), \(1\le j<d\). Frequencies from distinct components are disjoint away from zero. At that address the coefficient equals the finite Fourier coefficient of \(\log|1+e_d(x)|\) at \(j\), namely
\[
 \alpha_d(j)=\frac{(-1)^{j-1}}2\{A_d(j)-A_d(d-j)\},
 \qquad A_d(t)=\sum_{m\ge0}\frac{(-1)^m}{t+md}.
\]
Indeed expand \(\log|1+\rho e_d(x)|\), \(0<\rho<1\), and take the two residue classes of the positive and negative frequencies. Oddness of \(d\) gives alternating signs in both classes. Abel convergence at \(\rho\uparrow1\) gives the displayed expression. The integral \(A_d(t)=\int_0^1 x^{t-1}/(1+x^d)\,dx\) shows that this quantity is positive, decreasing in \(t\), and at most \(1/t\). Therefore, for \(m_j=\min(j,d-j)\),
\[
 |\alpha_d(j)|\le(2m_j)^{-1},\qquad
 |\alpha_d(1)|\ge\tfrac12[1-(1+d)^{-1}-(d-1)^{-1}]\ge1/8 .
\]
The second bound uses the first two terms of the alternating sum for \(A_d(1)\). The energy from all \(m_j>J\) is at most \(\omega(n)/(2J)\), by summing the squared first bound. In particular there is a frequency of energy at least \(1/64\) for every component.

**Theorem 1.** For \(0<\epsilon<1\), the following algorithm either returns a verified proper factor or certifies \(\mathcal E_{I\setminus\{0\}}(L)\le\epsilon\). Its bit cost is \((1+W/\sqrt n)\operatorname{poly}(\log n,1/\epsilon)\).

Choose \(J=\lceil 2\log_2(n)/\epsilon\rceil\), and trial-divide through \(4J\), stopping at a proper factor. If the clearing succeeds, every \(2j\), \(0<|j|\le J\), is a unit. A low-index frequency \(h=2jE_d\) satisfies \(h(h-2j)=0\bmod n\). It is different from 0 and \(2j\) because there are at least two components. Conversely any solution other than these two gives a proper divisor \(\gcd(h,n)\). Indeed at each prime power the factors \(h,h-2j\) cannot both be divisible by its prime, so that whole prime power divides one factor.

For each of these signed \(j\), tile the index interval into blocks of length at most \(\max(1,\lfloor\sqrt n/16\rfloor)\). Write \(t=t_0+z\) around the integer midpoint. The polynomial \(v^{-2}(a+v(t_0+z))(a+v(t_0+z)-2j)\) modulo \(n\) is monic of degree two. List its small integral roots, verify the original congruence and block limits, and test the gcd. For bounded \(n\) the blocks can be enumerated outright. For large \(n\) the full-modulus univariate small-root theorem covers this constant fraction of \(\sqrt n\) in polynomial bit time. For example one may use the \(n^{1/2-\eta}/2\) bound with \(\eta=1/\lceil\log_2(2n)\rceil\), so the dimension and bit precision remain polynomial in \(\log n\). Once all lists are clear only the estimated tail contributes. [D. Coppersmith, *Small solutions to polynomial equations, and low exponent RSA vulnerabilities*, Theorem 1 and Corollary 1](https://doi.org/10.1007/s001459900030)

The omission of the constant coefficient is substantive. The product of \(1+e_d(x)\) over \(x\bmod d\) equals two for odd \(d\), by evaluation of \(X^d-1\) at \(-1\). Thus \(\widehat L(0)=\log(2)\sum_d 1/d\). For \(n=pq\) with distinct primes, sufficiently fine accuracy here gives \(p+q\) by rounding. The certificate above avoids that unknown calibration.

## A fine band sum with two prime-power components

Suppose \(n=de\), where \(d,e\) are powers of distinct primes. They need not be supplied. Put \(D(k)=\tfrac12\log(1+|S_{2k}|^2)\). Write \(x=2kE_d/n,\ y=2kE_e/n\) modulo one. Then \(|S_{2k}|^2=16w\), where \(w=\cos^2(\pi x)\cos^2(\pi y)\).

**Theorem 2.** At any supplied band the algorithm returns a verified proper divisor or \(\mathcal E_I(D)\) to absolute error \(2^{-B}\), at cost \((1+W/\sqrt n)\operatorname{poly}(\log n,B+1)\). It can include the constant frequency. For \(D_{\rm c}(k)=\log\max(1,|S_{2k}|)\), the same conclusion to error \(\epsilon\) holds with polynomial dependence on \(1/\epsilon\).

For the smooth statistic use the polynomial
\[
 P_M(w)=\tfrac12\log9+\tfrac12\sum_{\ell=1}^M
       \frac{(-1)^{\ell+1}}{\ell}\big((16w-8)/9\big)^\ell .
\]
The uniform remainder is at most \(9(8/9)^{M+1}/[2(M+1)]\). Choosing \(M=O(B+1)\) makes it at most \(2^{-B-4}\). For the clipped statistic the function \(\psi(w)=\tfrac12\log\max(1,16w)\) is Lipschitz with constant eight on \([0,1]\). Its degree-\(M\) Bernstein polynomial is \(\mathbb E\,\psi(K/M)\), \(K\sim{\rm Bin}(M,w)\), and has uniform error at most \(4/\sqrt M\). In both cases coefficients can be formed to the required precision. Dyadic approximations to Bernstein ordinates have uniform error no greater than their individual error because the Bernstein basis is a partition of unity.

Write the chosen polynomial as \(\sum_{\ell=0}^M c_\ell w^\ell\). Local frequencies \(j,s\) range from \(-M\) to \(M\); their physical address is \(h=2jE_d+2sE_e\bmod n\). Trial division through \(4M\) ensures that each address has a unique pair of these indices. Every pair with \(j\ne s\) satisfies
\[
 (h-2j)(h-2s)=0\bmod n,\qquad h\ne2j,\ 2s\bmod n .
\]
List roots in the band as in Theorem 1, for the unordered pairs with \(j\ne s\). A nonglobal root gives the proper gcd \(\gcd(h-2j,n)\), since \(2(j-s)\) is a unit. All actual diagonal addresses \(j=s\) equal \(2j\) identically, including at prime powers. They can be handled directly, without testing roots of a squared polynomial. After clearance, for each \(j\) test band membership using \(v^{-1}\bmod n\). Its coefficient is
\[
 A_j=\sum_{\ell=|j|}^M c_\ell 16^{-\ell}\binom{2\ell}{\ell+j}^2 .
\]
This follows by expanding \(\cos^{2\ell}(\pi x)\) at frequency \(j\) and doing the same for \(y\). Return \(\sum_{2j\in I} w_{2j}|A_j|^2\). The cost includes all \(O(M^2)\) quadratics. Power-basis conversion and binomial coefficients require at most polynomially many bits in \(M,B,\log n\); for Taylor all coefficients except the constant logarithm can be handled as rationals. Finally a uniform approximation error \(\delta\) changes the weighted energy by at most \(\delta(2\|D\|_\infty+\delta)\), by Parseval and Cauchy--Schwarz. Here \(2\|D\|_\infty\le\log17\); the clipped version is also bounded by this constant. Choosing the working tolerances with this factor proves the assertion.

The smooth statistic also has an informative coefficient. After screening small primes assume \(d,e\ge13\). Write \(C=\cos(2\pi x)\), \(X=\tfrac12\log(2+2C)\), and use \(Y\) for the corresponding independent local log on the second component. Then \(D=B(X+Y)\) where \(B(t)=\tfrac12\log(1+e^{2t})\). The coefficient at \(2E_d\) is \(\mathbb E[DC]\); its sine part vanishes by symmetry. Given \(Y\), \(D\) increases with \(C\) and \(\mathbb E C=0\). Its covariance with \(C\) is thus nonnegative. The events \(C\ge1/2\) and \(C\le-1/2\) each have probability at least \(1/6\) on the uniform \(d\)-grid, by counting points on the two arcs. On the event \(Y\ge0\), of probability at least \(1/6\) by the same arc count, the gap in \(D\) between these sets is at least \((\log 3)/4\), since \(B'\ge1/2\) on \([0,\infty)\). The covariance formula using an independent copy now gives \(\widehat D(2E_d)\ge(\log3)/864\). This holds with \(e\) in place of \(d\) as well. With \(\epsilon\) sufficiently small, a band containing either frequency must produce its factor in the mixed-index search whenever the diagonal contribution alone fails to account for its energy.

## A class of bands of unrestricted length

With two components we can also compute the total energy \(T=\sum_h|\widehat D(h)|^2\) without any modular-root search. For the polynomial used in Theorem 2 its value is exactly
\[
 \sum_{j,s=-M}^M |A_{j,s}|^2,\qquad
 A_{j,s}=\sum_{\ell=\max(|j|,|s|)}^M
    c_\ell16^{-\ell}\binom{2\ell}{\ell+j}\binom{2\ell}{\ell+s}.
\]
All addresses are distinct after trial clearance, so total energy only depends on the list of coefficients. If trial division first finds a prime, it also supplies both components under the two-component promise: remove its full power from the modulus. Direct grouping of coincident addresses then permits the same total-energy computation. The same approximation bound applies. This gives, for instance, the whole band \(1\le h\le(n-1)/2\) in polynomial bit time, as its energy is \((T-|\widehat D(0)|^2)/2\). After trial clearance the approximant has DC coefficient \(A_{0,0}\); in the small-component case use its grouped DC coefficient.

More generally suppose a supplied global real weight \(0\le w\le1\) satisfies \(w(h)+w(-h)=c\) except on a specified disjoint union of \(K\) affine bands of lengths \(W_i\). The identity may be guaranteed by the representation of the weight; the algorithm uses the specified cover. Since \(D\) is real, its power spectrum is even. Thus the desired energy is \(cT/2\) plus half the sum over the exceptional bands with weights \(w(h)+w(-h)-c\). Separate the two signs and normalize weights by a constant, then apply Theorem 2. With \(0\le c\le2\), total cost is \((1+K+\sum_i W_i/\sqrt n)\operatorname{poly}(\log n,B+\log(2+K))\), allowing for the cost of evaluating the weights. The first half-band therefore has a direct answer even though it contains order \(n\) frequencies. It gives equal weight to one member of each conjugate pair and so does not identify which smaller band contains an informative member. The missing operation is an equally inexpensive asymmetric division at broad scales on every input.

## Testing a whole set of algebraic modes

The two-component calculation also evaluates global masks specified by zeros of public polynomials. Supply finitely many integer polynomials \(P_i\) as arithmetic circuits modulo \(n\). At an address \(h\), each circuit has one of three statuses: \(P_i(h)\) is a unit, a proper nonunit, or zero modulo \(n\). Supply a Boolean test, or any efficiently evaluated weight in \([0,1]\), of the ordered list of these statuses.

**Theorem 3.** For the statistic \(D\) of Theorem 2, the weighted energy over the entire frequency grid can be evaluated to \(B\) absolute bits or a factor found in polynomial time in \(B,\log n\) and the description of the mask. The cardinality of its support is unrestricted.

Use the same polynomial approximation and trial division. For every \(|j|\le M\), evaluate all \(P_i(2j)\bmod n\) and take their gcds with \(n\). Exit upon finding a proper factor. Otherwise each value is zero or a unit at both components. At the address corresponding to \((j,s)\), CRT evaluation of \(P_i\) sees \(P_i(2j)\) at \(d\) and \(P_i(2s)\) at \(e\). Two unit evaluations give a unit, two zero evaluations give zero, and one zero evaluation gives a proper nonunit. This determines the requested weight \(w_{j,s}\) without constructing the address. Sum \(w_{j,s}|A_{j,s}|^2\) over the finite index square and use the same single global Parseval error bound. This proof also applies to the clipped statistic at the numerical accuracy cost of Theorem 2.

For example, the entire set \(1<\gcd(h,n)<n\) consists of factor-exposing addresses. Its approximant energy is \(2C_M\), where \(C_M=\sum_{0<|j|\le M}|A_{j,0}|^2\). Only the pairs with exactly one zero index contribute. Each of the two hidden component sizes receives exactly \(C_M\) at this degree. Consequently the total mass of useful modes is accessible from \(n\), even though producing an address in that set would already give a factor.

There is a simple way to state what extra observable would suffice. Give the mask the additional test \(\gcd(h,n)\le T\), where \(1\le T<n\). On the approximant the energy of this restricted set is
\[
 C_M(\mathbf 1_{d\le T}+\mathbf 1_{e\le T}).
\]
Indeed the stratum \(j=0,\ s\ne0\) has gcd \(d\), and its transpose has gcd \(e\). The lower bound on \(\widehat D(2E_d)\) gives \(|A_{1,0}|\ge (\log3)/864-\delta\). Choose a single constant degree with the absolute energy error below \(10^{-8}\) and \(\delta<10^{-6}\), then screen the small prime bases as before. Thus an absolute \(10^{-8}\) oracle for these size-restricted energies, for supplied binary \(T\), distinguishes the absence of both component sizes from the presence of at least one. Binary search obtains \(\min(d,e)\) in \(O(\log n)\) readings and integer division verifies it. This is a conditional reduction; the three statuses in Theorem 3 give no ordering of the two gcd sizes.

## Selecting one mode with a quadratic character

A stronger selection is possible when the two-component input \(n\) is nonsquare. Choose a unit \(\Delta\) with Jacobi symbol \((\Delta/n)=-1\). A nonsquare odd modulus has a nonprincipal Jacobi character: on one prime with odd exponent prescribe a quadratic nonresidue and prescribe squares on the other components. Thus one half of the units have the required symbol. Random trials use gcd and the Jacobi algorithm, and a proper nonunit already splits \(n\).

Consider the following predicate on a frequency \(h\), with \(g=\gcd(h,n)\):
\[
  h(h-2)=0\bmod n,\qquad 1<g<n,\qquad (\Delta/g)=+1 .
\]
**This predicate specifies exactly one frequency.** The first two conditions select the two assignments \((0,2)\) and \((2,0)\) across \(d,e\), since 2 is a unit. Their gcds with \(n\) are \(d,e\), whose local Jacobi symbols multiply to minus one. After small-prime clearance the two addresses have respective approximant coefficients \(A_{0,1}=A_{1,0}\). It follows that the true energy on the singleton is within \(2^{-B}\) of the publicly computable \(|A_{1,0}|^2\), with the same degree and accuracy guards as above. For sufficiently large fixed \(M\) it is bounded below by a positive absolute constant. At \(n=77,\ \Delta=2\), the mixed roots are 35 and 44. The predicate selects 35 because its gcd is 7 and \((2/7)=+1\). If its energy restricted further by the ordinary address bound \(h\le T\) could be computed to absolute error \(10^{-8}\), a binary search would locate the singleton on the cleared two-component input.

There is also a class of broad interval tests for which the two labels give the same answer up to any prescribed absolute tolerance, or a public boundary already gives a factor. In this test allow the full set of frequencies with proper gcd, retaining their sign \((\Delta/g)\). Let \(I\) be a union of \(K\) intervals in the canonical circular ordering of residues. With \(\delta\) chosen as above, compare the two signed strata on \(I\). On the polynomial approximant the only contributing pairs have exactly one zero index. Pair \(h_j=2jE_d\) with \(h'_{-j}=-2jE_e\); their weights agree since \(A_{j,0}=A_{0,-j}\), and their signs are opposite. Their displacement is
\[
 h_j-h'_{-j}=2j(E_d+E_e)=2j\bmod n,\qquad |j|\le M.
\]
If the two addresses have different membership in \(I\), a boundary is within \(2M\) circular steps of a proper nonunit. Take gcds of the \(O(K(M+1))\) public residues in those boundary neighborhoods. Upon clearance the full signed approximant sum on \(I\) vanishes exactly. The signed diagonal multiplier still has operator norm at most one, so Parseval bounds the true difference by \(\delta(2\|D\|_\infty+\delta)\). This result covers an arbitrary canonical interval width. The directed condition \(h(h-2)=0\) in the singleton test removes the negative-index partner, which is precisely the cancellation used in the interval proof.

## Continuing interval readings at one Fourier frequency

The quadratic search in Theorems 1 and 2 also controls interval readings of a *single* frequency drawn from a probability distribution. The distinction matters when a second interval is chosen after seeing the first bin. We give the common sampling argument before specifying its Fourier coefficients.

Let \(\mu,\nu\) be probability masses on \(t\bmod n\), bounded by \(C/n\) for an absolute constant \(C\), with \(\nu\) computable on modulated arithmetic progressions to \(b\) bits in polynomial time in \(b\) and the written input length. Suppose \(n(\mu-\nu)\) is a finite sum of exponentials with total absolute coefficient at most \(C'\), an absolute constant. For every unit AP stride \(b\), Fourier modulation \(k\), and radius \(D\), suppose we can find a factor or certify \(\|b(h+k)\|_n>D\) for all omitted frequencies \(h\), in \((1+D/\sqrt n)\operatorname{polylog}n\) bit operations. Here \(\|\,\cdot\,\|_n\) denotes least absolute residue. With the factors we require the actual finite expansion. After clearance, on \(P_0\) disjoint APs with weight \(W(t)=\sum c_k e_n(kt)\), the two weighted masses differ by at most \(C'P_0\sum|c_k|/(2D)\): each modulated geometric sum divided by \(n\) has this \(1/(2D)\) bound. Use the actual stride of each piece and each modulation in the clearance.

For \(1\le K\le n\), partition \(t\) into \(K\) consecutive bins of lengths differing by at most one. Propose bin \(I_i\) with its uniform mass \(w_i=|I_i|/n\ge1/(2K)\); accept with probability \(\mu(I_i)/(Cw_i)\). Compare one uniform ticket to an enclosure about the public value \(\nu(I_i)/(Cw_i)\), doubling \(D\) until the enclosure decides the comparison or a factor permits direct geometric summation on the same ticket. At radius \(D\) after the first stage the chance of still comparing is \(O(\min(1,K/D))\). The \(O(\log n)\) stages cost \((1+K/\sqrt n)\operatorname{polylog}n\) in expectation. Independent uniform tickets require polynomial expected precision for outward-rounded comparisons. The acceptance rate is \(1/C\). A secondary bit with probability \((1+\cos(2\pi vt/n+\phi))/2\) is also exact: propose its value fairly, use its three-term probability as the weight on \(I_i\), and apply the shifted clearance. Its public carrier and rational-turn phase may depend on the proposed bin.

**Adaptive hard intervals.** At fixed depth \(d\), allow a new affine unit carrier and cyclic interval at each node of a binary tree on the same \(t\), after seeing the regular bin. The joint bin and bits have a sampler within total variation \(\epsilon\) in expected \((1+K/\sqrt n)\operatorname{poly}_d(\log n,\epsilon^{-1})\) work, plus the cost of the queried policy data. Moreover, if the true and public hard transcripts are at least \(\eta\) apart in total variation, independent public window searches find a factor with constant probability at the same bound with \(\eta\) in place of \(\epsilon\).

To prove this, fix a proposed bin \(I\) of length \(H\) and one test \(vt+c\in J\bmod n\). Absorb \(c\) into \(J\). Choose \(0<\beta<1/4\), \(B=\lceil16/\beta\rceil\) and \(D_1=\lceil(1+\log_2(2B))n/(H\beta)\rceil\). Small \(n=O(1/\beta)\) can be handled directly. Test \(1\le b\le B\) for \(\|bv\|_n\le D_1\). A nonunit such \(b<n\) gives a factor. For a unit hit with centered step \(z=bv\bmod n\), unwrap \(I\) by residue classes modulo \(b\). In each class the tested angle advances by \(z\). Intersections with the repeated translates of \(J\) have endpoints given by integer ceiling and floor; reversing a negative step gives the same construction. Together there are at most \(2b+H|z|/n+1\) disjoint AP runs for either binary decision.

Otherwise, the conditional uniform average on \(I\) of every \(e_n(avt)\), \(0<|a|<B\), has magnitude at most \(n/(2HD_1)\). The discrete probability kernel
\[
 K_m(x)=\frac{1}{nm}\left|\sum_{j=0}^{m-1} e_n(jx)\right|^2
\]
has frequencies \(|a|<m\) for \(m<n/2\) and tail \(O(1/(m\beta))\) outside normalized radius \(\beta\), by \(K_m(x)\le n/(4m\|x\|_n^2)\) for \(x\ne0\). Enlarge the two endpoint collars of \(J\) by \(\beta\) and convolve their indicator with \(K_B\). This convolution is at least \(1/2\) throughout the original collars. Its DC term is \(O(\beta+1/n)\), and its other coefficients have total magnitude \(O(\log(2B))\), by the interval geometric sum. The uniform fraction of visits \(vI\) to the collars is therefore \(O(\beta+n\log(2B)/(HD_1))=O(\beta)\). Replace the test by a random bit of probability \(({\bf1}_J*K_m)(vt)\), \(m=\min(n,\lceil8/\beta^2\rceil)\). For \(m=n\) this is exact; otherwise its mismatch off the collars is \(O(1/(m\beta))\). Its \(O(m)\) explicit coefficients have total magnitude \(O(\log(2m))\). These facts follow as well by expanding the square in the finite Fejér kernel. [NIST Digital Library of Mathematical Functions, §1.15(iii)](https://dlmf.nist.gov/1.15.iii)

Propose \(i\) with mass \(w_i\) and a uniform binary path \(\ell\) of length \(d\). Intersect the exact AP decisions along the path by CRT on the unwrapped bin; their strides divide the lcm of unit strides. Multiply the softened probability polynomials of its other decisions. Piece counts and coefficient sums are \(\beta^{-O(d)}\operatorname{poly}_d(\log n)\). The resulting path weights \(W_\ell\) sum to one pointwise in \(I_i\). Under either bounded-density law the global probability of a hard/soft mismatch is \(O(2^d\beta)\), summing the Haar collar errors over the nodes before conditioning on the path. Accept with probability \(\mu({\bf1}_{I_i}W_\ell)/(Cw_i)\). The overall acceptance rate is \(1/(C2^d)\), and the retained-ticket cost above acquires only the stated piece and coefficient factors. Choose \(\beta\) a sufficiently small multiple of \(\epsilon/2^d\).

For factor detection use \(\beta\) of order \(\eta/2^d\) with sufficiently small constant. The two soft laws are at least \(\eta/2\) apart, so the mean of \(|(\mu-\nu)({\bf1}_{I_i}W_\ell)|/w_i\) under the same proposal is at least \(\eta/2^d\). This variable is bounded by \(C\). A common clearance radius of order \(2^dK/\eta\) times the known maximum piece and coefficient factors bounds it by \(\eta/2^{d+1}\) on every clear. Thus a random proposed path reveals a factor with probability \(\gg\eta/(C2^d)\). Only the proposed path need be generated or searched.

## The upper digit of a cubic Fourier measurement

Take distinct primes \(p,q>3\), \(n=pq\), \(M=n^2\), a supplied unit \(a\bmod M\), and \(P(x)=a(3x-x^3)/2\bmod M\). The frequency \(b=b_0+nj\), \(0\le b_0,j<n\), has probability \(M^{-2}|\sum_{x\bmod M}e_M(P(x)+bx)|^2\). On the lift \(x=s+nk\) the \(k\)-sum is \(n\) when \(P'(s)+b_0=0\bmod n\) and zero otherwise. Draw \(r\) uniformly modulo \(n\) and set \(b_0=[3a(r^2-1)/2]_n\). With \(\mathcal R=\{s:s^2=r^2\bmod n\}\) and \(\alpha_s=e_M(P(s)+b_0s)\), independent of the lift, orthogonality gives
\[
 \Pr(b_0)=|\mathcal R|/n,\qquad
 \Pr(j\mid b_0)=\frac1{n|\mathcal R|}
               \left|\sum_{s\in\mathcal R}\alpha_s e_n(js)\right|^2 .
\]
A prescribed low digit needs a supplied stationary root. At \(r=0\) the high digit is uniform. A proper \(\gcd(r,n)\) gives the factors and just two public stationary roots \(\pm r\); here the public comparison is the true two-root law, sampled by rejection with envelope two.

For unit \(r\), take \(c=[1+2b_0/(3a)]_M\) and \(S=r+n[((c-r^2)/n)(2r)^{-1}]_n\). Then \(S^2=c\bmod M\). The four stationary roots have lifts \(Sz\) with \(z=2e-1,\ e\in\mathcal I_M\), and their phases are \(e_M((aS^3+njS)z)\). This identifies the same idempotents at Hensel-lifted phases and reduces the law to the first square-modulus Kloosterman power, with the carry from \(aS^3\) in the high offset.

Write \(j=j_0+ut\bmod n\) for any supplied unit \(u\). Keeping four diagonals and just the public pair gives
\[
 n\nu(t)=1+\tfrac12\Re\{\alpha_r\overline{\alpha_{-r}}e_n(2rj_0+2urt)\},
 \qquad 1/2\le n\nu(t)\le3/2,\qquad n\mu(t)\le4 .
\]
For each of the five omitted unordered pairs, \(h=u(s-s')\) has two local labels in \(\{0,\pm2ur\}\). They must differ: a zero global difference is diagonal, and either global extreme uniquely fixes the public ordered pair. For stride \(b\) and modulation \(k\), search the three monic products with two distinct roots from \(\{b(k+v):v=0,\pm2ur\}\) in the centered window. Any nonglobal root gives a proper gcd with a label difference. The tiles and complexity follow from the full-modulus quadratic search in Theorem 1. [Cohn and Heninger, *Ideal forms of Coppersmith’s theorem and Guruswami–Sudan list decoding*, Theorem 1.1](https://arxiv.org/abs/1008.1284) Each omitted real cross term has coefficient of modulus \(1/2\); after clearance the single-interval discrepancy is at most \(5/(4D)\) and that of a \(K\)-bin partition in total variation is at most \(5K/(8D)\). All conclusions of the preceding section apply, including the exact cosine bit and the adaptive factor guarantee.

For a prescribed primary interval of length \(H>0\), put \(K_0=\lceil n/H\rceil\). First clear at radius \(\min(\lfloor n/2\rfloor,\lceil10K_0\rceil)\). Full bandwidth finds a factor; a clear gives \(\mu(I)\ge\nu(I)-5/(4D)\ge H/(4n)\). With the bin fixed, the preceding rejection probability has mean at least \(1/(16\cdot2^d)\), and the conditional collar error is \(O(2^d\beta)\). The same work bound holds with \(K_0\) in place of \(K\). A factor found in the preliminary search permits direct CDF inversion within \(I\); one found while comparing a proposal resolves that very ticket. For the unit case the true four-root amplitude factors over \(p^2,q^2\) into terms \(2\cos(2\pi v/d^2)\), \(d=p,q\), each of magnitude at least \(1/d^2\) by oddness. Hence \(\mu(I)\ge H/(4n^5)\), giving polynomially many guard bits for CDF inversion. The two-root case likewise has an odd-denominator cosine. Thus the hard transcript for regular or prescribed intervals costs \(e^{O(Q_n)}\) at fixed depth if \(K\) (or \(K_0\)) is at most \(\sqrt n\,e^{O(Q_n)}\) and \(\epsilon^{-1}\le e^{O(Q_n)}\), where \(Q_n=(\log n)^{1/4}(\log\log n)^{3/4}\).

**Cubic checks.** For \(n=35,55,77,143\), \(a=1,2\), the full cubic DFT gave 61,256 probabilities. All 620 root cases matched; 488 were units and also matched the Hensel formula. The public bounds held in 4,392 partition tests. At \((2^{61}-1)(2^{89}-1)\), six four-dimensional lattice certificates at radius \(2^{24}\) cleared the fixed root or found the planted mixed difference \(2^{23}+1\). At \(1009\cdot1013\), direct band scans for 64 exact labels made 253 ticket decisions (69 factor repairs), each matching the independently evaluated four-root probability on the same ticket.

For \(K=4,16,64\), \(\beta=1/8\), cycle strides \(i+1,\lfloor314159n/10^6\rfloor+i^2+17,(n+1)/2+i\), advancing to the next unit. Bin \(i\)'s second interval begins at \(7921i+11\bmod n\), with length \(\lfloor n(2+(i\bmod4))/7\rfloor\). The 75 short-step branches recovered all 1,424,408 accepted sites; nine branches used smoothing. The joint errors were \(3.25,7.84,9.60\) times \(10^{-6}\), respectively. On the 150-bit input at \(K=2^{60},\beta=2^{-8}\), one stride gave a single AP and two passed all 4,096 step tests. With cosine carrier \(i^2+107i+31\bmod n\) and phase \(2\pi(11i)/n\), 16 numerical records per small-modulus resolution used 363 ticket decisions, including 35 repairs; all matched their independent grades. Factors were used to grade and to plant the designated mixed modes, while the large root windows received public inputs only.

## Eight signed sites and their Fourier bins

Let \(n=pq\) with distinct primes \(p,q>3\), and let \(e=(1+v)/2\) for either mixed root \(v^2=1\bmod n\). The signed eight-site array assigns amplitude \((-1)^{a+b}/\sqrt8\) to the two lifts \(x=(a+b\pm(b-a)v)/2\) of each \(a=0,1\), \(b=2,3\). These are the normalized products of the zero-margin projections of \(\delta_0-\delta_1\) and \(\delta_2-\delta_3\). For \(X=e_n(et)\), \(Y=e_n((1-e)t)\), summing over the two assignments of prime coordinates gives the physical Fourier law
\[
 \mu(t)=|(1-X)(1-Y)(X^2+Y^2)|^2/(8n).
\]
Its support consists of the units. Indeed \(X=1\) or \(Y=1\) exactly at a nonunit, and \(X^2/Y^2\) has odd order. Write the eight sites as \(A+Bv\). Grouping the Fourier amplitudes by \(B\) and adding the squared group amplitudes gives
\[
 \nu(t)=\{2|e_n(t)+e_n(2t)|^2+4\}/(8n)
       =\{1+\tfrac12\cos(2\pi t/n)\}/n.
\]
There are two doubletons with equal signs and four singletons. Thus \(1/2\le n\nu(t)\le3/2\) and \(n\mu(t)\le8\).

In each ungrouped cross term let \(A,B\) denote the two differences, so \(0<|2B|\le6\). After checking \(2B\) for a proper gcd, the modulated mode on a unit progression satisfies \((h-u(A+k))^2=(uB)^2\bmod n\). Its two global roots are public and every mixed root exposes a proper divisor. Clearing the centered radius \(D\) by the preceding quadratic search bounds the interval error by \(7/(2D)\), since at most 28 real cross terms have coefficient of magnitude \(1/4\), and each geometric sum is at most \(1/(2D)\). The retained-ticket argument therefore samples a regular \(K\)-bin label exactly in expected \((1+K/\sqrt n)\operatorname{poly}(\log n)\) work, with acceptance \(1/8\). A written Fourier weight of coefficient sum \(A_1\) multiplies the interval error bound by at most \(A_1\). This gives the same fixed-depth adaptive hard-cut and statistical-excess guarantees as the cubic case, with density bound eight throughout. For a prescribed primary interval of length \(H\), a preliminary radius \(\lceil28n/H\rceil\), capped at the full period, gives a factor or certifies \(\mu(I)\ge H/(4n)\). Given the factors, inclusion-exclusion detects an empty unit set; at a unit the three unsquared factors in the formula have magnitudes at least \(4/p,4/q,1/n\), respectively, so a positive interval has mass \(\gg n^{-5}\) and its conditional CDF admits polynomial-bit guards.

For arbitrary odd \(n\) strip 2 and 3 and take margins on each distinct prime field. Write \(f_r=1_{x=0\bmod r}-1_{x=1\bmod r}\), \(g_r=1_{x=2\bmod r}-1_{x=3\bmod r}\), and \(f=\delta_0-\delta_1,\ g=\delta_2-\delta_3\) for the point marks modulo \(n\). The projection away from each single-field margin acts on these centered marks by \(n\Pi f=nf-\sum_{r\mid n,\ r\ {\rm prime}}r f_r\), and likewise for \(g\); the centered one-field summands are pairwise orthogonal. Since the opposite margins vanish at every anchor and \(f_rg_r=0\),
\[
 n^2(\Pi f)(\Pi g)=\sum_{r<s}rs(f_rg_s+g_rf_s).
\]
Each pair has eight entries of magnitude \(rs\) per period \(rs\). The distinct pairs are orthogonal because an unshared coordinate has mean zero. The squared counting norm of \((\Pi f)(\Pi g)\) equals \(8E_2/n^3\), \(E_2=\sum_{r<s}rs\). If \(E_2>0\), Fourier power selects a pair with probability \(rs/E_2\) and returns \(t=(n/(rs))h\), \(h\sim\mu_{rs}\). Thus \(\gcd(t,n)=n/(rs)\) at every occupied frequency, giving a proper divisor on every such input except a squarefree semiprime. The one-base array vanishes. The site-side character reports are treated in *Two shifted copies on the idempotent shell*. Sampling this general prime-pair mixture from the modulus remains open.

**Checks.** At \(35,77,143,221,437\), direct margin projections gave 40 signed sites and all 913 Fourier probabilities matched the formula. Eleven distinct mode quadratics at radius \(2^{20}\) on \((2^{61}-1)(2^{89}-1)\) cleared at stride one and found the planted nonpublic frequency \(2^{19}+1\) at a second stride (22 four-dimensional certificates). At \(1009\cdot1013\), 24 labels at each \(K=5,23\) used carrier \(i^2+13i+17\) and phase \(2\pi(3i+2)/n\) at bin \(i\). Direct enumeration confirmed all 817 retained-ticket decisions, 21 of which obtained a factor. The scalar bound also passed all 30 small stride/bin settings. Nine further field-margin controls included two one-base inputs and six non-semiprimes with two or more bases. All 848 occupied frequencies in those six had the predicted proper gcd. The factors entered the reference computations and planting of the large stride.

## Interval readings of a fixed mixed root

Let \(w^2=1\bmod n\), \(w\ne\pm1\), at any odd \(n\). Draw a hidden \(j\) uniformly from \(0\le j<H\) and set \(t=t_0+dj\bmod n\) with \(d\) a unit. Report \(r\) cyclic interval bits of \(a_it+b_iwt+c_i\), all \(b_i\) units. As a public comparison draw the same kind of \(j\) and replace \(wt\) in **every** coordinate by one independent uniform \(z\bmod n\). A computation on the public inputs either returns a proper divisor or certifies total variation at most \(\varepsilon\), simultaneously for every possible \(w\), at cost
\[
 (1+\sqrt n/H)\bigl(\operatorname{poly}(r/\varepsilon)\bigr)^{O(r)}
                 \operatorname{poly}(L),
\]
where \(L\) is the written input length. One additional interval bit of \(j\) is permitted, with probabilities normalized by \(H\).

To prove the claim, truncate the local Fourier indices at \(D\) and put \(A=\sum h_i a_i,\ C=\sum h_i b_i\bmod n\). For \(C=0\) the two expectations agree, even on a subinterval of indices. A proper gcd of \(C\) solves the problem. Otherwise the public expectation vanishes and the hidden frequency \(y=d(A+Cw)\) satisfies \((y-dA)^2=(dC)^2\bmod n\). The unit difference \(2dC\) assigns every prime-power block to one of the two signs, hence every nonglobal root yields a proper gcd. Apply the same monic quadratic search at radius \(\min(\lfloor n/2\rfloor,\lfloor n/(2H\eta)\rfloor)\). A clearance bounds each remaining normalized geometric sum, including on an index subinterval, by \(\eta\). For an unrestricted whole number of periods only \(y=0\) needs testing.

Take \(\delta=\varepsilon/(256r)\), \(D=\lceil2^{16}r^2/\varepsilon^2\rceil\), \(M=1+4D\), \(\eta=\min(\delta/(2D+1),\varepsilon/(12M^r))\); trial division suffices at \(n\le8D+8\). The discrete Fejér kernel of degree \(D\) has normalized tail at distance greater than \(b=\lceil\delta n\rceil\) at most \(n/(2(D+1)b)\le\delta/2\), by summing its inverse-square bound. The mollified indicator of the \(2b\)-collar about both boundaries is at least \(1-\delta/2\) on the \(b\)-collar. It has coefficient sum at most \(2D+1\) and public mean at most \((8b+2)/n\), since each public affine coordinate is uniform. The frequency certificate transfers this mean to the hidden law within \(\delta\). Thus smoothing one hard bit costs at most \(12\delta\) under the hidden law and \(6\delta\) under the comparison. Summed over both binary outcomes, the smoothed coefficient norms are at most \(M\) per coordinate. The additional index bit uses at most three ordinary intervals, so the complete error is at most \(18r\delta+3\eta M^r/2<\varepsilon\). The \((2D+1)^r\) frequency checks give the claimed cost.

Canonical parity is included since \([x]_n\) is even exactly when \([2^{-1}x]_n\le(n-1)/2\). Uniformity in \(w\) permits \(T\) adaptive queries about one persistent root with fresh hidden dithers at each query, charging \(\varepsilon/T\) per step up to the first verified factor. The index interval bit does not disclose \(j\). On a distinct semiprime, a returned factor permits exact completion for a uniform choice of the two mixed roots. For a specified unknown orientation a factor is itself the exit. The transcript bound uses fresh dithers and applies before conditioning on any rare outcome. At \(H=1\) the bound retains its \(\sqrt n\) cost.

**Checks.** Direct enumeration tested 2,820 quadratic tiles (574 nontrivial lattice certificates, maximum dimension six), 104 cleared frequencies, 625 parity conversions and 28 hard-feature cases. A two-step comparison had distance \(4/77\) against a \(10/77\) bound. For \(10007\cdot10009\), \(H=n\), \(a=b=2^{-1}\), the full-period zero-alias test cleared 2,001 modes at \(D=1000,\delta=3/100,\eta=10^{-7}\). Its independent finite-grid check gave a rational hard-boundary bound below \(0.398\) at those parameters. The tests used the hidden primes only to grade the public search.

## Checks on the idempotent log spectrum

Two independent replays used exact rational polynomial arithmetic and certified lattice rows. The finite tests used tile length \(\max(1,\lfloor\sqrt n/32\rfloor)\). For the root listings use the monic quadratic \(f(z)\) in the tile coordinate. Reduce the integer coefficient lattice generated by \(z^j f(z)^i n^{m-i}\), \(j=0,1\), \(0\le i\le m\), scaling each monomial by the corresponding power of the tile radius. A nonzero returned polynomial with scaled coefficient one-norm less than \(n^m\) vanishes over the integers at every modular root in the tile: its value is a multiple of \(n^m\) of smaller magnitude. Factor it over the rationals and verify candidate roots. The finite implementation tried \(m=2,4,8,16,32\) and signalled a failure if no certificate appeared. Singleton tiles were checked by substitution.

For exact reference spectra take \(P(x,y)=1+(\cos(4\pi x)+\cos(4\pi y))/3+\cos(4\pi x)\cos(4\pi y)/5\) and its square. Map native integer Fourier indices to their simultaneous residues at the two primes. At \(n=143,221,437,667\), use strides \(1,2,5\), offsets \(0,\lfloor n/4\rfloor,\lfloor n/2\rfloor,n-1\), and lengths \(\lfloor\sqrt n/4\rfloor\) and \(\min(n,2\lfloor\sqrt n\rfloor+3)\). For \(n=1009\cdot1013\) and for the 239-bit product of
\[
 664613997892457936451903530140184963
 \quad\text{and}\quad
 996920996838686904677855295210326351
\]
use \(P\), strides 1 and 5 and length \(\lfloor\sqrt n/16\rfloor\). Test offsets zero, \(\lfloor n/7\rfloor\), and one that puts the reference mixed mode \((2,0)\) halfway along the band. The factors were used to construct that last positive control and to grade outputs. The routine performing the search received only \(n\), the band and the trigonometric coefficients. The 204 trials produced 15,426 verified root listings, 81 factor exits and 123 exact cleared energies, of which 46 were nonzero. Sixty-two listings used nonsingleton lattice certificates. Two planted 239-bit cases exposed a factor.

A separate test used the actual smooth log at the same 239-bit modulus. At \(B=12\), truncate the displayed Taylor series at the first \(M\) with remainder at most \(2^{-B-3}\) and approximate its constant to \(2^{-B-12}\). This gives \(M=65\). Clear divisors through 260 and take the public band \(h=2z,\ 0\le z\le65\). Since both local components exceed 260, a coincidence in this band implies both indices equal \(z\) as integers. The indicator weight gave energy \(0.3624780351\) and the weight \((1-|2z-M|/[2(M+1)])^2\) gave \(0.0934493857\), each within \(0.000087\) of the true value, including rounding as printed. The error follows from the analytic remainder and Parseval. Independent checks compared 15 diagonal coefficients with literal convolutions and examined 323 torus points and seven native points using interval arithmetic. The positive factor controls measure the cost of testing a supplied band. They leave its selection from an unfactored input open.

The same quadratic search thus gives two kinds of information about mixed modes. Energy on a supplied log-spectrum band or polynomial mask can be evaluated without its address. For cubic and eight-site probabilities, clearing short windows controls successive observations of one frequency; for a fixed mixed root it controls observations after a fresh dither. Scanning all \(\sqrt n\)-length bands still takes order \(\sqrt n\) tests. None of the constructions selects a distinguishing band or policy at \(L_n[1/4,O(1)]\) cost on every input.
