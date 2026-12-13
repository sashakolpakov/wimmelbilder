# Fourier bands and algebraic masks for the idempotents of a composite

Alexander Kolpakov — Thanksgiving 2026

On the idempotents modulo an unfactored odd integer \(n\), the logarithm of the Fourier magnitude has little energy outside explicit quadratic congruences. With two prime-power components, these congruences give a smooth log-energy on any band of length \(\sqrt n\) to \(B\) absolute bits, or a factor, in polynomial time in \(B,\log n\). They also evaluate global polynomial unit and zero masks, including the energy of a single mixed mode selected by a quadratic character. For distinct primes \(p,q>3\), related searches sample an exact regular bin of a cubic upper digit or of the Fourier transform of eight signed sites. A fixed number of adaptive interval tests can then be sampled jointly on that frequency to prescribed total variation. For a fixed mixed square root, full-period hard interval words of depth \(r\) admit exact completion or a factor in expected \((C\log n)^{2r}\operatorname{poly}(r,\log n)\) work. Shorter progressions admit a controlled approximation. Choosing tests that recover a factor on every input remains open.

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

Suppose \(0\le w\le1\) satisfies \(w(h)+w(-h)=c\) outside \(K\) supplied disjoint affine bands of lengths \(W_i\). Evenness of the power spectrum gives energy \(cT/2\) plus half the exceptional-band energies with weights \(w(h)+w(-h)-c\). Separate positive and negative parts and rescale for Theorem 2. For \(0\le c\le2\) the cost, including weight evaluations, is \((1+K+\sum_i W_i/\sqrt n)\operatorname{poly}(\log n,B+\log(2+K))\). The first half-band includes one member of each conjugate pair. Finding an informative asymmetric subdivision at this cost remains open.

## Testing a whole set of algebraic modes

Supply integer polynomial circuits \(P_i\bmod n\) and an efficiently evaluated weight in \([0,1]\) on their ordered statuses at \(h\). Each status is unit, proper nonunit or zero. Boolean masks are included.

**Theorem 3.** For the statistic \(D\) of Theorem 2, the weighted energy over the entire frequency grid can be evaluated to \(B\) absolute bits or a factor found in polynomial time in \(B,\log n\) and the description of the mask. The cardinality of its support is unrestricted.

Use Theorem 2's polynomial approximation and trial division. Compute \(\gcd(P_i(2j),n)\) for all \(|j|\le M\), exiting on a proper factor. Otherwise each evaluation is zero at both components or a unit at both. At address \((j,s)\), CRT uses the first status at \(d\) and the second at \(e\). Agreement gives that status and disagreement gives a proper nonunit. Sum \(w_{j,s}|A_{j,s}|^2\) on the index square and apply the global Parseval bound. The clipped statistic has the same numerical accuracy cost as in Theorem 2.

The mask \(1<\gcd(h,n)<n\) uses exactly the pairs with one zero index. Each component size contributes \(C_M=\sum_{0<|j|\le M}|A_{j,0}|^2\) to its approximant energy \(2C_M\). A numerical address in this set would give a factor immediately.

Adding \(\gcd(h,n)\le T\) for supplied \(1\le T<n\) restricts this approximant energy to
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

On the full proper-gcd set, compare the two signs \((\Delta/g)\) over a union \(I\) of \(K\) cyclic intervals. Only pairs with one zero index contribute to the approximant. Pair \(h_j=2jE_d\) with \(h'_{-j}=-2jE_e\); their weights agree since \(A_{j,0}=A_{0,-j}\), and their signs are opposite. Their displacement is
\[
 h_j-h'_{-j}=2j(E_d+E_e)=2j\bmod n,\qquad |j|\le M.
\]
If the two addresses have different membership in \(I\), a boundary is within \(2M\) circular steps of a proper nonunit. Take gcds of the \(O(K(M+1))\) public residues in those boundary neighborhoods. Upon clearance the full signed approximant sum on \(I\) vanishes exactly. The signed diagonal multiplier still has operator norm at most one, so Parseval bounds the true difference by \(\delta(2\|D\|_\infty+\delta)\). This result covers an arbitrary canonical interval width. The directed condition \(h(h-2)=0\) in the singleton test removes the negative-index partner, which is precisely the cancellation used in the interval proof.

## Continuing interval readings at one Fourier frequency

Let \(\mu,\nu\le C/n\) be probability masses on \(t\bmod n\). Suppose the public \(\nu\) is computable on modulated progressions to \(b\) bits in \(\operatorname{poly}(b,L)\) time, where \(L\) is the input length. Suppose \(n(\mu-\nu)\) has a finite exponential expansion of absolute coefficient sum \(\le C'\) for absolute \(C,C'\). After any proper-factor exit, require the true modulated progression sums to \(b\) bits in \(\operatorname{poly}(b,L)\) time. For each unit stride \(v\) and modulation \(k\), assume a search in \((1+D/\sqrt n)\operatorname{polylog}n\) finds a factor or certifies \(\|v(h+k)\|_n>D\) for all omitted frequencies, with \(\|\cdot\|_n\) the least absolute residue. On \(P_0\) disjoint progressions with weight \(\sum c_ke_n(kt)\), clearance for each stride and modulation bounds the mass difference by \(C'P_0\sum|c_k|/(2D)\), by geometric summation.

Partition into \(K\le n\) consecutive bins of lengths differing by at most one. Propose \(I_i\) with \(w_i=|I_i|/n\ge1/(2K)\), accepting with probability \(\mu(I_i)/(Cw_i)\). Double \(D\) until the enclosure about \(\nu(I_i)/(Cw_i)\) decides a uniform ticket, or evaluate the true sum on that ticket after factoring. Reaching the next radius has probability \(O(\min(1,K/D))\). The \(O(\log n)\) stages cost expected \((1+K/\sqrt n)\operatorname{polylog}n\) including outward rounding, with acceptance \(1/C\). For an additional bit with probability \((1+\cos(2\pi vt/n+\phi))/2\), propose it fairly and use its three-term weight. The carrier and rational-turn phase can depend on the bin.

**Adaptive hard intervals.** After the bin, observe a depth-\(d\) binary policy of affine unit-carrier interval tests on this same \(t\). For fixed \(d\) the joint sample costs expected \((1+K/\sqrt n)\operatorname{poly}_d(L,\epsilon^{-1})\) up to total variation \(\epsilon\), plus policy access. If true and public transcripts have distance \(\ge\eta\), independent searches find a factor with constant probability at the same bound with \(\epsilon=\eta\).

On a proposed bin \(I\) of length \(H\), absorb each affine offset into its target interval \(J\). Take \(0<\beta<1/4\), \(B=\lceil16/\beta\rceil\), \(D_1=\lceil(1+\log_2(2B))n/(H\beta)\rceil\). Handle \(n=O(1/\beta)\) directly. Test \(1\le b\le B\) for \(\|bv\|_n\le D_1\). A proper nonunit \(b\) splits \(n\). On a unit hit the unwrapped classes mod \(b\) advance by the centered step \(z=bv\bmod n\). Intersect with translates of \(J\) by integer floors, reversing a negative step. Each binary outcome uses at most \(2b+H|z|/n+1\) progression runs.

Without a hit each \(e_n(avt)\), \(0<|a|<B\), has uniform mean of magnitude \(\le n/(2HD_1)\) on \(I\). The probability kernel \(K_m(x)=|\sum_{j=0}^{m-1}e_n(jx)|^2/(nm)\) has frequencies \(|a|<m\) and normalized tail \(O(1/(m\beta))\) beyond \(\beta\), since \(K_m(x)\le n/(4m\|x\|_n^2)\) for \(x\ne0\). The indicator of the doubled endpoint collars convolved with \(K_B\) is at least \(1/2\) on the original collars of radius \(\beta\). Its constant term is \(O(\beta+1/n)\), and its other coefficients have absolute sum \(O(\log(2B))\) by geometric summation. Thus the fraction in the collars is \(O(\beta+n\log(2B)/(HD_1))=O(\beta)\). Soften the test with \({\bf1}_J*K_m\), \(m=\min(n,\lceil8/\beta^2\rceil)\), exact if \(m=n\). Off the collars its mismatch is \(O(1/(m\beta))\), and its coefficients have absolute sum \(O(\log(2m))\). [NIST Digital Library of Mathematical Functions, §1.15(iii)](https://dlmf.nist.gov/1.15.iii)

Propose the bin as above and a uniform depth-\(d\) path. Intersect the exact runs by CRT on the bin and multiply the softened weights. The strides remain units. Piece counts and coefficient sums are \(\beta^{-O(d)}\operatorname{poly}_d(L)\). These path weights \(W\) sum to one at each site. Acceptance with \(\mu({\bf1}_{I_i}W)/(Cw_i)\) has mean \(1/(2^d C)\). Summing collar and off-collar errors over nodes under either bounded density gives \(O(2^d\beta)\) before path conditioning. Choose \(\beta\) a small multiple of \(\epsilon/2^d\).

For detection use \(\eta\) in this choice. The softened laws differ by at least \(\eta/2\) in total variation. Under the proposal the absolute weighted mass difference divided by \(w_i\) is bounded by \(C\) and has mean \(\ge\eta/2^d\). At radius of order \((2^d K/\eta)P_0\sum|c_k|\) with the maximum piece and coefficient factors, clearance bounds it by \(\eta/2^{d+1}\). A random path therefore splits \(n\) with probability \(\gg\eta/(2^dC)\).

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

Let \(n\) be odd, \(w^2=1\bmod n\), \(w\ne\pm1\). For hidden uniform \(0\le j<H\) put \(t=t_0+dj\bmod n\), \(d\) a unit. Test cyclic intervals of \(a_it+b_iwt+c_i\bmod n\). The public comparison replaces \(wt\) throughout by one independent uniform residue.

**One full period.** At \(H=n\) a binary policy of depth \(r\) on one \(t\) admits a proper factor or the native word on the original ticket, simultaneously for every mixed \(w\). Expected bit cost is \((C L)^{2r}\operatorname{poly}(r,L)\) plus reading and reducing the policy data, with absolute \(C\) and \(L=\lceil\log_2(2n)\rceil\) for reduced inputs. Depth \(O(Q_n/\log L)\) costs \(\exp(O(Q_n))\), also for trits using a fixed number of interval tests each. Node coefficients may depend on previous bits. An index interval uses \(a=d^{-1}, b=0, c=-d^{-1}t_0\). Without an index cut, \(n\mid H\) gives the same law.

Fix a path, absorbing each decision into its interval. Translate the row interval by \(-c_i\) and retain its multiples of \(g_i=\gcd(n,a_i,b_i)\). Division by \(g_i\) gives a cyclic interval modulo \(m_i=n/g_i\). Its Fourier index \(h_i\) contributes \(h_i(a_i,b_i)\bmod n\), with step of order \(m_i\). Write \((A,C)=\Phi(h)\) for their sum. Orthogonality keeps \(A+wC=0\) on the native graph and only \((0,0)\) on the public grid. At every other native resonance both signs occur among prime-power blocks, so one of \(\gcd(A\pm C,n)\) is proper.

Partition centered indices into zero and signed dyadic bands, splitting truncated bands into power-of-two lengths. There are at most \(m=O(L)\) pieces per row. On each box \(D\) the interval coefficient products have magnitude \(\le1/|D|\) by geometric summation. At scale \(S\) double sides of a singleton tile \(T\subset D\), taking unions of translated images until size \(S\) or box exhaustion. If \(T=D\) with \(|\Phi(D)|<S\), screen all image points by the two gcds and compute its zero-frequency contribution below. Otherwise \(S\le|\Phi(T)|\le2S\). Screen \(\Phi(T-T)\) using at most \(2^r\) translates of \(\Phi(T)\). Two distinct resonances in any translated tile would give a nonzero resonant difference. The largest fiber \(F\) satisfies \(|F|\,|\Phi(T)|\le|T+T|\le2^r|T|\) by adding to \(F\) one representative per image. Thus dropping this box costs at most \(2^r/S\) after clearance.

In a small image every side has length \(\le S\) because each step has order at least its side length. Lift each row's points to \([0,n)^2\) with their Fourier coefficients. All integer sums lie in \([0,rn)^2\), in at most \(r^2\) lifts per known image. Encode lifts as \(x+rny\). Among the resulting \(\le r^2 S\) distinct candidates, at most \(r^2\) lie over zero. Sample uniform integers and test primality in \([Y,2Y]\), \(Y=C_0r^4 S\log(2rn)\), retrying until the residues of those targets and all other candidates are disjoint. Each target/background difference excludes \(O(\log(2rn)/\log Y)\) primes, so at least half the primes separate the targets by the prime number theorem for large absolute \(C_0\). Fold the row polynomials modulo \(X^P-1\) at the accepted prime \(P\), multiply, and sum the distinct target buckets. This computes their total even when targets coincide modulo \(P\).

Use dyadic approximations to each geometric coefficient with component errors at most \(2^{-b}\), \(b=4(r+4)\lceil\log_2(2rn)\rceil\). At nonzero \(h\) the geometric denominator \(m_i|1-e_{m_i}(h)|\) is at least two. Fast integer multiplication with packed coefficients on the scaled real and imaginary parts takes \(S\operatorname{poly}(r,L)\) bit operations in expectation including prime selection. [Agrawal, Kayal and Saxena, *PRIMES is in P*](https://annals.math.princeton.edu/wp-content/uploads/annals-v160-n2-p12.pdf), [Harvey and van der Hoeven, *Integer multiplication in time \(O(n\log n)\)*](https://annals.math.princeton.edu/2021/193-2/p04)

Even summed over \(2^r n^r\) products, rounding changes a CDF by less than \(1/(16n^2)\). Summing small boxes on at most \(2^r\) paths gives native CDF error \((4m)^r/S+1/(16n^2)\) on clearance. Compare a uniform midpoint from the \(n^2\) equal bins of \([0,1]\) to these enclosures. Double \(S\) on ambiguity. Continuation requires the ticket to lie within twice this error of one of at most \(2^r\) true boundaries, with probability \(O(2^r((4m)^r/S+1/n^2))\). Each stage costs \(S(C L)^r\operatorname{poly}(r,L)\).

Trial division ends the search at \(S\ge\sqrt n\). On a distinct semiprime with a chosen orientation, including a latent uniform choice retained across queries, continue on the same ticket using the one-dimensional map with steps \(a_i+wb_i\) and their actual orders. Only zero is resonant, so the same fiber and counting bounds apply without gcd screens. At \(S>n\) all images fit and one rounds to multiples of \(1/n\). The stage probability bound holds through this completion for each fixed orientation, giving the stated total. An externally fixed unknown orientation permits the factor exit. Rejection outside an additional index interval supplies \(H<n\) with expected overhead \(n/H\).

**General progressions.** If all \(b_i\) are units, quadratic search certifies total variation at most \(\varepsilon\) or returns a factor in \((1+\sqrt n/H)\operatorname{poly}(r/\varepsilon)^{O(r)}\operatorname{poly}(L)\), including an extra interval of \(j\) and using the full written length for this polynomial factor. Truncate the indices at \(D\). For \(C=0\) the expectations agree. A proper gcd of \(C\) exits. Otherwise the public expectation vanishes. Search \((y-dA)^2=(dC)^2\bmod n\) in centered radius \(\min(\lfloor n/2\rfloor,\lfloor n/(2H\eta)\rfloor)\). A mixed root in the window gives a factor. Clearance bounds the normalized geometric sum by \(\eta\), also on an index subinterval.

Take \(\delta=\varepsilon/(256r),\ D=\lceil 2^{16}r^2/\varepsilon^2\rceil,\ M=1+4D\) and \(\eta=\min(\delta/(2D+1),\varepsilon/(12M^r))\), handling \(n\le8D+8\) by trial division. The Fejér kernel above at degree \(D\) has tail \(\le n/(2(D+1)b)\le\delta/2\) beyond \(b=\lceil\delta n\rceil\). The convolved \(2b\)-collar indicator is \(\ge1-\delta/2\) on the \(b\)-collar, with coefficient sum \(\le2D+1\) and public mean \(\le(8b+2)/n\) by uniformity. Clearance transfers its mean within \(\delta\). The hidden and public smoothing errors per bit are thus \(\le12\delta,6\delta\). Summing both outcomes gives coefficient norm \(\le M\) per test. An index cut uses at most three intervals. The total error is \(\le18r\delta+3\eta M^r/2<\varepsilon\). Charge \(\varepsilon/T\) per adaptive query with a fresh hidden dither on the same root, before any factor exit. The canonical residue \([x]_n\) is even exactly when \([2^{-1}x]_n\le(n-1)/2\).

**Checks.** Direct enumeration tested 2,820 quadratic tiles (574 nontrivial lattice certificates, maximum dimension six), 104 cleared frequencies, 625 parity conversions and 28 hard-feature cases. A two-step comparison had distance \(4/77\) against a \(10/77\) bound. For \(10007\cdot10009\), \(H=n\), \(a=b=2^{-1}\), the full-period zero-alias test cleared 2,001 modes at \(D=1000,\delta=3/100,\eta=10^{-7}\). Its independent finite-grid check gave a rational hard-boundary bound below \(0.398\) at those parameters. The tests used the hidden primes only to grade the public search.

For the full-period calculation take \(n=35,45,105\), caps \(2,4,8\), and column pairs \(((1,0),(0,1))\), \(((1,1),(2,-1))\), \(((1,2),(1,2))\), \(((3,5),(5,7))\) and \(((0,0),(0,0))\). For the tile check use the unreduced index grids. Split the last dyadic interval largest piece first from its small-magnitude end and double sides in coordinate order. Directly enumerating differences and fibers in 9,525 boxes verified 2,656 cleared tile/orientation cases with 152 resonant tiles. For zero-based row \(i\) test \([a_it+b_iwt+3i+1]_n<\lfloor n/(i+2)\rfloor\). All 34 clear root/cap/pair cases satisfied the certificate for every word. The other 116 returned factors. On the same column pairs, reduce each row to its period and use 64 fractional bits per coefficient component. Use the first prime at least \(2^j\), \(j=1,2,\ldots\), until the target buckets separate. For all four words the resulting counts rounded correctly against 60 independent-grid and 200 native enumerations, with 1,572 rejected primes.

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

Scanning all bands of length \(\sqrt n\) still takes order \(\sqrt n\) tests. Selecting a distinguishing band or policy at \(L_n[1/4,O(1)]\) cost on every input remains open.
