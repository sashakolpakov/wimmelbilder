# Dyadic information in one labeled Fourier reading on balanced semiprimes

Take a uniform integer \(N=pq\) among the products of primes satisfying
\[
     Y\le pq<(1+\eta)Y,\qquad p<q<2p,\qquad pq\equiv c\pmod M,
     \qquad M=2^b,
\]
where \(0<\eta\le1\), \(c\) is odd, and \(Y\) tends to infinity. These are equally weighted prime pairs since the ordering is unique. Write \([p]_m=\{p,-p\}\bmod m\). Suppose the coarse sign class \([p]_{2^j}\) is also given, with \(2\le j<b\). The \(K=2^{b-j}\) possible fine sign classes \([p]_M\) have nearly equal probabilities when \(\log(M/\eta)=o(\sqrt{\log Y})\). In particular the next bit that distinguishes the two lifts of the coarse class is nearly fair.

A single ideal labeled angular reading leaves **less than ten bits of conditional Shannon entropy** in the residue of the smaller prime. This second estimate holds for any distribution over odd semiprimes, every factor ratio, and every modulus. Combining the two estimates measures how much new information the reading supplies on the balanced population. The classical cost of drawing that label remains open.

## Counting the two factor residues

Put \(X=\sqrt Y\), \(\phi=\varphi(M)\). For all \(x\asymp X\) and every odd \(a\bmod M\),
\[
   \pi(x;M,a)=\operatorname{li}(x)/\phi+O(E),
   \qquad E=X\exp(-c_0\sqrt{\log Y})
\]
for an absolute \(c_0>0\), decreasing it as necessary. The prime number theorem for arithmetic progressions gives this absolute error with a possible exceptional real-character term. On a dyadic modulus every real character is trivial on squares, and every residue equal to one modulo eight is a square. The only nonprincipal primitive real conductors that occur are four and eight. Their fixed \(L\)-functions are nonzero at one, so any fixed real zero in the exceptional term is absorbed into the displayed error as \(Y\) grows. The same dyadic estimate was used earlier for an auxiliary prime with specified digits. [Montgomery and Vaughan, Corollary 11.20](https://personal.science.psu.edu/rcv4/personal/Publications/MNTI/15.0_pp_358_396_Primes_in_arithmetic_progressions_II.pdf#page=24) · [Earlier application to auxiliary primes](labeled-primes-with-prescribed-binary-digits.md)

Fix an odd \(a\bmod M\). For each prime \(p\equiv a\bmod M\), only the residue \(ca^{-1}\bmod M\) is allowed for \(q\). The admissible \(q\) interval has endpoints
\[
   L(p)=\max(p,Y/p),\qquad U(p)=\min(2p,(1+\eta)Y/p).
\]
Define \(W(p)=[\operatorname{li}(U(p))-\operatorname{li}(L(p))]_+\) on \(X/\sqrt2\le p\le X\sqrt{1+\eta}\). The inner prime count is \(W(p)/\phi+O(E+1)\), uniformly including strict endpoints. The outer interval contains \(O(X/(\phi\log Y))\) primes in class \(a\) under the stated size condition. Each of \(L,U\) has at most two monotone pieces with values comparable to \(X\). Thus \(W\) has supremum and total variation \(O(X/\log Y)\). Partial summation in \(p\) gives the count for the specified pair of residues as
\[
    \frac{\mathcal I}{\phi^2}
         +O\!\left(\frac{XE}{\phi\log Y}\right),
    \qquad
    \mathcal I=\iint_{Y\le xy<(1+\eta)Y,\ x<y<2x}
                      \frac{dx\,dy}{\log x\log y}.
\]
Indeed replacing the outer prime-count function by \(\operatorname{li}/\phi\) costs \(O(EX/(\phi\log Y))\) after the inner factor \(1/\phi\). The sum of the inner errors has the same order.

The region has area \(\eta Y\log(2)/2\), by the coordinates \(u=xy,v=y/x\) with area element \(du\,dv/(2v)\). Both variables in the logarithmic weights are comparable to \(X\). Hence the relative error on each individual pair count is at most
\[
   e_Y=O\!\left(\frac{\phi\log Y}{\eta}
                                 e^{-c_0\sqrt{\log Y}}\right)=o(1).
\]
Each fine sign class contains exactly two residues \(a\), each paired with its unique cofactor residue. Summing the counts within any specified coarse class gives probability \((1+O(e_Y))/K\) for each of its lifts. The same relative error applies to every coarse class. At fixed binary length, fixing a leading product prefix specifies an interval of the displayed type. A prefix and suffix each of length \(O((\log Y)^{1/4}(\log\log Y)^{3/4})\) satisfy the size condition. For example, the lift from modulus four to eight distinguishes \(p\equiv\pm1\) from \(p\equiv\pm3\pmod8\). The complete integer \(N\) contains additional information beyond the conditioning data in this count.

## A bound independent of the factor ratio and the modulus

Here let \(M\ge2\) be any integer and put \(b=\lceil\log_2 M\rceil\). Give \(N=pq\), \(3\le p\le q\) odd primes, any probability distribution. Conditioning on any fixed side data \(D\) about the input gives another allowed prior. The angular draw uses fresh randomness given \(N\).

Use the half-input carrier \(d=(N-1)/2\), height \(H=\lfloor\sqrt N\rfloor\), row power multiplier \(h/(h-1)\), and the least odd number of phases \(B\ge16H\sqrt b\). For a frequency \(k\) drawn from normalized angular power, retain \(V=(2k+1)\bmod M\). Relative to the earlier \(B=16H+1\), the binary description of \(B\) grows by \(O(\log(b+1))\) bits. This prices the parameter description only. [Bank and prime-row law](folded-angular-bits-at-a-single-public-carrier.md)

Let \(R=p\bmod M\). To bound \(\mathsf H(R\mid V,D)\), introduce a flag with three values according to the spatial row and the angular residue. Revealing the flag costs at most \(\log_2 3<1.6\) bits in the entropy bound. All entropies below are in bits.

1. **Row \(p\) and \(k\equiv d\bmod p\).** On this event \(V=Jp\bmod M\). The signed odd alias \(J\) at fixed \(p\) has law
   \[
     w_p(j')=\frac{4\cos^2(\pi/(2p))}{\pi^2(j'-1/p)^2}
         \le\frac94\,w_0(j'),\qquad w_0(j')=\frac{4}{\pi^2(j')^2}.
   \]
   Every mixture given this flag and \(D\) satisfies the same envelope. The reference \(w_0\) sums to one over the signed odd integers. The expected \(\log_2|J|\) under the mixture is less than \(1.4\). Indeed \(f(t)=\log_2(t)/t^2\) decreases for \(t\ge3\), giving the bound
   \[
   \frac{18}{\pi^2}\left(f(3)+\frac12\int_3^\infty f(t)\,dt\right)
   =\frac{18}{\pi^2}\left(\frac{\log_2 3}{9}
                     +\frac{1+\log 3}{6\log 2}\right)<1.4
   \]
   with natural logarithms in the last fraction. Cross-entropy against \(w_0\) bounds the mixture entropy by \(\log_2(\pi^2/4)+2\mathbb E\log_2|J|<4.2\). Given \(V,J\), the congruence for \(R\) has at most \(\gcd(J,M)\le|J|\) solutions. The remaining conditional entropy on this flag is therefore less than \(4.2+1.4=5.6\). When \(M\) is dyadic the congruence has a unique solution.

2. **Row \(p\) and a different angular residue.** At every fixed input this flag has probability at most \(1/p\). Bound the conditional entropy of \(R\) by that of the positive integer \(p\), using cross-entropy against the probability mass \(1/(m(m+1))\) for integers \(m\ge1\). The contribution *weighted by the probability of this flag* is at most
   \[
           \mathbb E\!\left[\frac{\log_2(p(p+1))}{p}\,\middle|\,D\right]\le2.
   \]
   This step also covers priors on which the smaller prime takes small values.

3. **Any other row.** The prime row has unnormalized mass one and is the only divisor row in this window, including when \(p=q\). The total unnormalized mass \(S\) of the remaining rows satisfies \(S\le 2\zeta(2)H^2/(3B^2)\). The flag probability is \(S/(1+S)\). At a cost of at most \(b\) bits for \(R\), its weighted entropy contribution is at most \(\zeta(2)/384\).

Adding the three contributions and the flag gives
\[
                 \mathsf H(p\bmod M\mid V,D)<10.
\]
This holds for each prior specified by \(D\) and averages over its inputs and readings. If all inputs satisfy \(p<M\), it bounds the remaining entropy of the smaller prime itself. A per-reading bound or an efficient method to generate \(V\) would require additional information.

Returning to the balanced population, let \(T=[p]_M\) and let \(D\) specify the product interval, product suffix and given coarse class. The count gives \(\mathsf H(T\mid D)\ge\log_2 K-O(e_Y)\). Since \(T\) is a function of \(R\), one ideal reading supplies
\[
             I(T;V\mid D)\ge\log_2 K-10-O(e_Y).
\]
The conditional entropy bound is useful when many bits remain. The counting result separately shows why even the first unresolved bit is nearly fair from the specified size and residue information alone.
