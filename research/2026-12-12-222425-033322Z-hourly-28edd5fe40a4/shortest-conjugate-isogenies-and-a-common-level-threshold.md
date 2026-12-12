# Shortest conjugate isogenies and a common level threshold

Alexander Kolpakov — Thanksgiving 2026

Let \(E\) be an ordinary elliptic curve over \(\mathbb F_{p^2}\), let \(E'=E^{(p)}\) be its conjugate, and write \(H=\operatorname{Hom}_{\overline{\mathbb F}_p}(E,E')\). The degree of a map is its squared length. We show that for a positive proportion of \(j\)-invariants, the first nonzero degree in this entire lattice is exactly \(p\), with four signed minimizing maps. This gives a one-bit factoring reduction using a small number of conjugate pairs over a single public quadratic algebra. The transition index of the bit itself gives a prime. Computing the bit at a binary threshold in quarter-exponent work remains open.

## Two perpendicular directions determine the minimum

Let \(F:E\to E'\) and \(F':E'\to E\) be the relative Frobenii, \(V'=\widehat F'\), and \(\pi=F'F\), with trace \(T\). Every geometric map in \(H\) is defined over \(\mathbb F_{p^2}\). Indeed \(F\) identifies the rational Hom space with the ordinary imaginary quadratic endomorphism algebra. Commutativity there makes every map intertwine the two \(p^2\)-Frobenii, which is the descent criterion. In particular \(H\) has rank two and \(J(f)=\widehat{f^{(p)}}\) is an integral degree-preserving involution. It interchanges \(F,V'\). [Waterhouse, *Abelian varieties over finite fields*, Theorem 7.2](https://www.numdam.org/article/ASENS_1969_4_2_4_521_0.pdf#page=34).

The maps \(F+V'\) and \(F-V'\) have degrees \(2p+T\) and \(2p-T\), respectively. Composition with the dual gives this identity since the cross terms sum to \(\pi+\widehat\pi=[T]\). Both degrees are positive and prime to \(p\) by ordinarity. The maps lie on opposite eigenlines of \(J\), hence are perpendicular. Write \(F\pm V'=c_\pm h_\pm\) with positive integer \(c_\pm\) and primitive integral generators \(h_\pm\). Put \(d_\pm=\deg h_\pm\). Then
\[
                   2p\pm T=c_\pm^2 d_\pm.                             \tag{1}
\]
Both primitive maps are separable with cyclic kernels. A noncyclic kernel would contain full \(\ell\)-torsion for a prime \(\ell\ne p\), giving an integral division by \([\ell]\) on the same eigenline. Related trace identities for conjugate-dual cyclic isogenies occur in the theory of \((d,\epsilon)\)-structures. [Chenu and Smith, Proposition 1](https://arxiv.org/pdf/2107.08832#page=3).

For every \(f\in H\), its double \((f+Jf)+(f-Jf)\) lies in \(\mathbb Zh_++\mathbb Zh_-\). Primitivity excludes a half-step along either axis alone. Thus either this rectangular lattice is all of \(H\), or there is exactly one additional coset represented by \((h_++h_-)/2\). In the first case the least positive degree is \(\min(d_+,d_-)\). In the second it is
\[
                 \min\{d_+,d_-,(d_++d_-)/4\}.                         \tag{2}
\]
In the additional coset the minimum occurs at coefficients \((\pm1/2,\pm1/2)\). This determines the shortest maps among at most four directions up to sign. The bound \(\deg f\ge\min(d_+,d_-)/2\) holds for every nonzero \(f\) in either case.

Suppose now that \(c_+=c_-=1\) and \(|T|<p\). The identity \(F=(h_++h_-)/2\) puts us in the second case. The degrees on the axes both exceed \(p\); the third candidate in (2) is exactly \(p\). The four signed minimizers are \(F,-F,V',-V'\), including the separable dual \(V'\).

## How often the first degree is the characteristic

Take \(j\) uniform in \(\mathbb F_{p^2}\) and any model for it over that field. Away from \(j=0,1728\), the two twists change \(T\) to \(-T\) and exchange the two scalar conditions below. All events used here are invariant under this choice. Uniform \(j\), uniform isomorphism classes, and the automorphism-weighted distribution give the same asymptotic probabilities for these events. Only two exceptional \(j\)-values affect the comparison. The supersingular locus has \(O(p)\) geometric invariants, hence probability \(O(1/p)\).

If a prime \(\ell\mid c_\pm\), then \(\ell\ne p\). On \(E[\ell]\), \(F'\) is invertible and \(F'(F\pm V')=\pi\pm[p]\). Consequently the obstruction is exactly \(\pi=\mp p I\) on this torsion. For each \(\ell\le(\log p)^4\) the equidistribution of elliptic Frobenius in the determinant-\(p^2\) fiber bounds the probability of either scalar by their number divided by \(\ell(\ell^2-1)\), up to \(O(\ell^2\log(2\ell)/p)\). There is one scalar at 2 and two at each odd prime. At 2 one may also count full rational two-torsion using the degree-six Legendre cover. The total error tends to zero. The leading terms sum to at most
\[
 \frac16+\frac1{12}+\sum_{m\ge5}\frac{2}{m(m^2-1)}=\frac3{10}.
\]
The sum over all integers in the last term bounds the remaining primes. [Castryck and Hubrechts, Theorem 2](https://arxiv.org/pdf/0902.4332#page=3).

For larger \(\ell\), equation (1) implies \(\ell^2\mid 2p+T\) or \(\ell^2\mid 2p-T\). Both integers lie in \([1,4p]\). At most \(O(p/(\log p)^4)\) integer traces are possible under this restriction, since one sums \(\lfloor4p/k^2\rfloor\) over all integers \(k>(\log p)^4\) and both signs. For any ordinary trace the number of invariants is \(O(p\log^2p)\), uniformly in \(T\), by the Deuring class-number formula for discriminant \(T^2-4p^2\). The bound follows by applying the quadratic order class-number estimate \(h(D)\ll\sqrt{|D|}\log(2|D|)\) to its square-divisor sum and summing \(1/k\). After division by \(p^2\) the large primes contribute \(o(1)\). [Schoof, *Nonsingular plane cubic curves over finite fields*, Theorem 4.6](https://doi.org/10.1016/0097-3165(87)90003-3).

Vertical Sato–Tate gives
\[
 \Pr(|T|<p)\longrightarrow
      \frac1{2\pi}\int_{-1}^{1}\sqrt{4-x^2}\,dx
      =\frac13+\frac{\sqrt3}{2\pi}.
\]
Subtracting the scalar obstructions proves that the four-minimizer event has probability at least
\[
                     \frac1{30}+\frac{\sqrt3}{2\pi}-o(1).
\]
This exceeds \(0.30\) asymptotically. No independence of the torsion tests and the real trace is required. [Kaplan and Petrow, Corollary 1, trivial subgroup](https://arxiv.org/pdf/1510.03980#page=13).

The geometry also bounds the entire lower tail. If any nonzero map has degree at most \(Y\), equation (2) forces \(d_\pm\le2Y\) for at least one sign, with the same bound in the rectangular case. Counting \(2p\pm T=d k^2\) for \(1\le d\le2Y\) gives \(O(\sqrt{pY})\) possible traces when \(1\le Y\le p\). The class-number bound gives probability \(O(\log^2p\sqrt{Y/p})\) on the ordinary locus, even if every composite degree through \(Y\) is tested.

There is a stronger restriction on the two eigenlines. If either contains a map whose degree has all prime factors \(\le B\), then at least one of \(2p\pm T\) is \(d k^2\) with \(d\) having all prime factors \(\le B\). For \(x=4p,\ u=\log x/\log B,\ \sigma=1-\log u/(2\log B)>1/2\), the number of these integers is at most
\[
 x^\sigma\zeta(2\sigma)\prod_{\ell\le B,\ \ell\ {\rm prime}}(1-\ell^{-\sigma})^{-1}.
\]
For \(B=\exp(C(\log p)^{1/4}(\log\log p)^{3/4})\) with fixed \(C>0\), the logarithm of the product is \(O(B^{1-\sigma}\log B)=o(u\log u)\), by comparison with the all-integer harmonic sum. The class-number bound therefore gives probability at most \(\exp(-\Omega_C((\log p)^{3/4}(\log\log p)^{1/4}))\). This counts all smooth degrees on those two lines. A mixed map can have smooth degree even when both primitive axis degrees have large prime factors.

## A monotone Boolean test for the composite

For an odd composite \(n\), work in \(R=\mathbb Z/n\) and \(B=R[w]/(w^2-a)\) with one uniform unit \(a\) shared by every row. In row \(i\) take \(j_i=u_i+v_iw,\ j_i'=u_i-v_iw\), with the \(u_i,v_i\) independently uniform in \(R\). For a binary integer \(t\ge1\) define
\[
 P_i(t)=\prod_{\ell\le t,\ \ell\ {\rm prime}}\Phi_\ell(j_i,j_i'),\qquad
 b(t)=\mathbf 1_{\gcd(n,P_1(t),\ldots,P_h(t))>1}.
                                                                    \tag{3}
\]
Each modular-polynomial evaluation lies in \(R\) by symmetry and odd characteristic. The input to the reader consists of \(n\), the quadratic algebra, the rows and \(t\); its sole output is \(b(t)\). The bit is monotone with the rows held fixed. Different levels in different rows may contribute to the same gcd.

At a prime divisor \(r\) where \(a\) is nonsquare, the \(j_i\) are independent uniform invariants over \(\mathbb F_{r^2}\). Every row vanishes at level \(r\) by Kronecker's congruence, since \(j_i'=j_i^r\). With probability at least \(1-(1-c)^h\), at least one row has least Hom degree \(r\), for any fixed \(0<c<0.30\) and all sufficiently large \(r\). That row misses every prime level below \(r\). The first \(t\) at which \(r\) divides every row product is therefore exactly \(r\) on this event.

At a split prime \(s\), the two components used in each row form an independent uniform pair of invariants over \(\mathbb F_s\). With probability \(1-O(\log^2s/\sqrt{s})\) they are geometrically nonisogenous. Such a row misses every prime level. For levels different from \(s\) this is the cyclic isogeny criterion; at \(s\) Kronecker's congruence would force the two rational invariants to be equal. The split-site estimate follows from the trace count over \(\mathbb F_s\): given one ordinary curve, a geometrically isogenous rational curve has one of at most six traces; the supersingular prime-field traces are zero for \(s>3\). [Conjugate shell and split-site counting proof](https://github.com/sashakolpakov/wimmelbilder/blob/97834a58a574922600c9f30514f84183883d53ba/research/2026-12-12-201147-739000Z-hourly-78f94865a8ca/a-conjugate-elliptic-isogeny-shell-for-every-composite.md) · [Kaneko and Zagier, Kronecker's congruence](https://www2.math.kyushu-u.ac.jp/~mkaneko/papers/17Atkin.pdf#page=28).

First trial-divide small primes, test primality, and handle exact powers by recursion. For example, trial division through \((\log(2n))^2\) puts the remaining primes in the asymptotic range as \(n\) grows. There are at most \(\log_2 n\) distinct sites. With \(h=O(\log\log(3n))\) and a sufficiently large absolute constant, a union bound makes the two stated good events hold at every site with probability at least \(3/4\), conditionally on the unit \(a\). The least prime divisor \(p\) is inert with probability \(1/2\). On that orientation and the good events, \(b(t)\) first becomes one at \(t=p\). Repeated prime factors affect neither the Boolean test nor the argument. Thus a trial has success probability at least \(3/8\) for sufficiently large inputs. Search up to \(\lfloor\sqrt n\rfloor\) by bisection, verify a proposed transition by ordinary division, and resample on failure. The finitely many small inputs can be treated directly.

This reduction needs \(O(\log n)\) one-bit queries per trial and polynomial work outside the reader. If (3) is available in \(L_n[1/4,O(1)]\), verified recursion gives full factorization in expected \(L_n[1/4,O(1)]\) work. The straightforward implementation charges every prime level through the cutoff, which can reach \(\lfloor\sqrt n\rfloor\). The constant probability concerns the location of the transition. It supplies no fast evaluation of (3).

The same conclusion follows from a unit test on **one scalar**. Trial-divide through \(L^4\), where \(L=\lceil\log_2(2n)\rceil\), and choose a single uniform \(z\bmod n\) independent of the rows. At threshold \(t\) read the nonunit bit of
\[
                      P_1(t)+zP_2(t)+\cdots+z^{h-1}P_h(t).             \tag{4}
\]
Any true bit of (3) stays true. For a false bit, at each prime divisor the expression is a nonzero polynomial in \(z\) of degree below \(h\). The false positive probability is at most \((h-1)\sum_{r\mid n}1/r\). Conditional on the rows, the exact bisection path for (3) has \(O(L)\) addresses independent of \(z\). A union bound on those addresses makes the chance of any discrepancy \(O(h/L^2)\), since there are at most \(L\) prime divisors and each exceeds \(L^4\). Agreement on this path suffices by induction even though (4) can have extra true bits elsewhere. Reuse the same \(z\) throughout a trial. This version requires only a bit for a signed or unsigned residue sum with public coefficients; it still requires the products at the requested thresholds.

## Numerical checks

A native-field survey enumerated all 1,543 invariants over \(\mathbb F_{p^2}\) for \(p=5,7,11,13,17,19,23\). Of the 1,531 ordinary invariants, 282 satisfied the sufficient condition \(|T|<p\) with both \(2p\pm T\) squarefree. These have \(c_+=c_-=1\). The survey also made 4,569 evaluations at prime levels \(2,3,5\) different from the characteristic. There were 290 hits, and every hit passed the trace-based lower bound. Mixed directions matter at smooth degrees. For an ordinary curve over \(\mathbb F_{121}\) with \(T=-15\), the two axis generators have degrees 7 and 37. The mixed map \(F+2V'\) has degree \(5p+2T=25\). Its kernel is cyclic, because a noncyclic degree-25 separable kernel would be full five-torsion, leaving a degree-one map between the two distinct invariants. The suite includes this explicitly selected example.

A separate implementation evaluated (3) in the public quadratic algebra at the six prime levels through 13. The bisection routine saw only a Boolean callback and tested the proposed transition by division. The panel contained 84 moduli built from \(5,7,11,13\), including prime powers and products with repeated factors. There were 5,040 seeded random-unit panels, of which 4,004 had at least one inert prime. At eight rows the first transition equalled the least inert prime in 4,003 of those panels; one early transition failed verification. All 1,036 random panels without an inert prime and all 84 additional all-split eight-row controls had no transition in the tested range. The code also retained every one- and four-row outcome. These are finite-level tests of (3) with explicit modular-polynomial tables. The cost of acquiring the Boolean answer at much larger thresholds is not measured by these runs.
