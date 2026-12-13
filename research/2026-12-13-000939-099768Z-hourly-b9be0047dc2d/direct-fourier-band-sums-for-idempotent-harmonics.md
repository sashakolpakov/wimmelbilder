# Fourier bands and algebraic masks for the idempotents of a composite

Alexander Kolpakov — Thanksgiving 2026

Consider the Fourier transform of the idempotents in the cyclic group of residues modulo an unfactored odd integer \(n\). We give two ways to test a specified band of its output frequencies directly from \(n\). For any number of distinct prime factors, the logarithm of the magnitude has small Fourier energy away from explicit quadratic congruences. With two distinct prime-power components, a smooth logarithm gives an absolute \(B\)-bit band energy or a proper factor in polynomial time in \(B,\log n\) for bands of length at most \(\sqrt n\). A separate global calculation handles any Boolean combination of unit, zero and proper-nonunit tests on public polynomials. It computes the total energy on factor-exposing frequencies. A quadratic character also singles out one such mode and its energy can be calculated without knowing its address. The algorithms need neither point samples of the transform nor a list of idempotents. The choice of a band containing an informative frequency on every input remains open.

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

## Numerical protocol and scope

Two independent replays used exact rational polynomial arithmetic and certified lattice rows. The finite tests used tile length \(\max(1,\lfloor\sqrt n/32\rfloor)\). For the root listings use the monic quadratic \(f(z)\) in the tile coordinate. Reduce the integer coefficient lattice generated by \(z^j f(z)^i n^{m-i}\), \(j=0,1\), \(0\le i\le m\), scaling each monomial by the corresponding power of the tile radius. A nonzero returned polynomial with scaled coefficient one-norm less than \(n^m\) vanishes over the integers at every modular root in the tile: its value is a multiple of \(n^m\) of smaller magnitude. Factor it over the rationals and verify candidate roots. The finite implementation tried \(m=2,4,8,16,32\) and signalled a failure if no certificate appeared. Singleton tiles were checked by substitution.

For exact reference spectra take \(P(x,y)=1+(\cos(4\pi x)+\cos(4\pi y))/3+\cos(4\pi x)\cos(4\pi y)/5\) and its square. Map native integer Fourier indices to their simultaneous residues at the two primes. At \(n=143,221,437,667\), use strides \(1,2,5\), offsets \(0,\lfloor n/4\rfloor,\lfloor n/2\rfloor,n-1\), and lengths \(\lfloor\sqrt n/4\rfloor\) and \(\min(n,2\lfloor\sqrt n\rfloor+3)\). For \(n=1009\cdot1013\) and for the 239-bit product of
\[
 664613997892457936451903530140184963
 \quad\text{and}\quad
 996920996838686904677855295210326351
\]
use \(P\), strides 1 and 5 and length \(\lfloor\sqrt n/16\rfloor\). Test offsets zero, \(\lfloor n/7\rfloor\), and one that puts the reference mixed mode \((2,0)\) halfway along the band. The factors were used to construct that last positive control and to grade outputs. The routine performing the search received only \(n\), the band and the trigonometric coefficients. The 204 trials produced 15,426 verified root listings, 81 factor exits and 123 exact cleared energies, of which 46 were nonzero. Sixty-two listings used nonsingleton lattice certificates. Two planted 239-bit cases exposed a factor.

A separate test used the actual smooth log at the same 239-bit modulus. At \(B=12\), truncate the displayed Taylor series at the first \(M\) with remainder at most \(2^{-B-3}\) and approximate its constant to \(2^{-B-12}\). This gives \(M=65\). Clear divisors through 260 and take the public band \(h=2z,\ 0\le z\le65\). Since both local components exceed 260, a coincidence in this band implies both indices equal \(z\) as integers. The indicator weight gave energy \(0.3624780351\) and the weight \((1-|2z-M|/[2(M+1)])^2\) gave \(0.0934493857\), each within \(0.000087\) of the true value, including rounding as printed. The error follows from the analytic remainder and Parseval. Independent checks compared 15 diagonal coefficients with literal convolutions and examined 323 torus points and seven native points using interval arithmetic. The positive factor controls measure the cost of testing a supplied band. They leave its selection from an unfactored input open.

The previous quadratic-band application in this archive concerned powers of square-modulus Kloosterman sums. Here the same small-root method tests the arithmetic locations of the log spectrum of the idempotent shell. The tail certificate of Theorem 1, the fine accuracy of the smooth logarithm and the unrestricted-length symmetric weights concern this shell. A direct scan of all \(\sqrt n\)-length bands still takes order \(\sqrt n\) such tests. The results establish no all-input \(L_n[1/4,O(1)]\) selection or factoring bound.
