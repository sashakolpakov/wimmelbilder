# Rough denominators and aligned composite cusp rows

This joint argument extends the hard-window prime bound to composite denominators with large prime factors. A second construction produces, at every sufficiently large native bit length, polynomially many explicitly factored composite denominators for which the same estimate fails. All of their elementary contributions have positive real part on one common interval. The corresponding complete cusp rows also have positive real part there.

Use \(q=2^m\), \(m\ge12\), \(X=\sqrt{q/m}\), \(0<N\le q/(64m)\), \(8m\le V\le16m\), \(t=2\pi V/q\), and \(e(z)=\exp(2\pi iz)\), with \(m,N\) integral. Write \(A(\tau)=\sum_{\ell\ge1}\sigma_1(\ell)e(\ell\tau)\). For an interval \(I\subset[-Cm,Cm]\), the normalized row at \(c\) is the sum over reduced \(h\bmod c\) and odd integers \(a\) with \(s=a-qh/c\in I\) of
\[
 \frac{2e^{tN}}q e(-Na/q)A((a+iV)/q).
\]
Call it \(H_c(I)\). Its elementary part \(H_c^{\rm pol}(I)\) replaces \(A\) by
\[
 B_c(s)=\frac{1}{24}\left(1-\frac{q^2}{c^2(s+iV)^2}
                               -\frac{6iq}{\pi(s+iV)}\right).
\]
The companion proves a uniform bound for the rest of the row at all moduli by completing incomplete Kloosterman sums. [Hard moderate rows, including the prime case](hard-moderate-cusp-rows-and-their-resonant-prime-denominators.md)

## Divisors of the resonant integers

Fix \(\epsilon>0\). Take \(K\ge1\) distinct odd \(c\in[X/D,X]\), \(1\le D\le C'\sqrt m\), with \((c,N)=1\) and every prime dividing \(c\) at least \(X^\epsilon\). For one interval \(I_c\subset[-Cm,Cm]\) per row,
\[
 \sum_c |H_c^{\rm pol}(I_c)|
 \ll_{C,C',\epsilon} K(1+D^2)+\frac{XD}{m}\log(2K).                    \tag{1}
\]
The intervals and denominators may be selected using \(N\). Any additional coefficients of modulus at most one preserve this bound.

For odd \(c\), \(k=ca-qh\) runs once through the odd integers coprime to \(c\) with \(k/c\in I_c\). Indeed \(h\equiv-\bar q k\bmod c\) gives the unique numerator and \(a=(k+qh)/c\) is odd. The fast character is \(e(N\bar q k/c)\). The remaining normalized factor \(F_c(s)=(2e^{tN}/q)e(-Ns/q)B_c(s)\) has supremum plus total variation at most
\[
 A_c=O_C\bigl((1+X^2/c^2)/m\bigr)
\]
on the whole interval. This follows by bounding \(|s+iV|\ge V\), then bounding the derivative by \(O(1/m)\) times the same pointwise upper bound, over length \(O_C(m)\).

Insert \({\bf1}_{(k,c)=1}=\sum_{d\mid(k,c)}\mu(d)\). For \(k=d\ell\), write \(v=c/d\). The new variable is odd and satisfies \(\ell/v\in I_c\). For \(v=1\) there are \(O_C(1+m)\) terms. Otherwise let \(j_v\) be the centered representative of \(2N\bar q\bmod v\), which is nonzero since \((2N,v)=1\). Partial sums of the character over successive odd \(\ell\)'s are \(O(v/|j_v|)\) by the geometric sum. Partial summation gives, for each \(c\), a bound by
\[
 O_C(1+X^2/c^2)+O_C(A_c)\sum_{v\mid c,\ v>1}v/|j_v|.                \tag{2}
\]
The intermediate moduli \(v\) belonging to several \(c\)'s have the same \(j_v\).

For \(0<|j_v|\le K\), \(v\) divides the nonzero integer \(2N-j_vq\), of magnitude \(O(qX)\) because \(K\le X\). This integer contains \(O_\epsilon(1)\) prime factors of size at least \(X^\epsilon\), counted with multiplicities, since \(\log(qX)=O(\log X)\). Thus each signed \(j\) permits \(O_\epsilon(1)\) different \(v\)'s. For each fixed \(v\le X\), the sum over all possible integer multipliers \(d\) satisfies
\[
 \sum_{X/(Dv)\le d\le X/v,\ d\ge1}v\left(1+\frac{X^2}{d^2v^2}\right)
 \ll X+\frac{X^2}{v}\min(1,Dv/X)\ll XD.
\]
Consequently the low-\(|j_v|\) part contributes \(O_{C,\epsilon}((XD/m)\log(2K))\). For \(|j_v|>K\), each \(c\) has \(O_\epsilon(1)\) divisors by the same prime-size bound and \(\sum_{v\mid c}v=O_\epsilon(c)\). Since \(c+X^2/c\le2XD\), summing over the \(K\) rows costs \(O_{C,\epsilon}(XD/m)\). The first term of (2) gives the remaining term in (1). Together with the companion's nonconstant bound, (1) gives the same \(o(\sqrt N)\) conclusion as for primes under its native menu-size assumptions.

## Many composite rows at one frequency

At every sufficiently large integer \(L\) use the native
\[
 m=L+\lceil\log_2(L+1)\rceil+9,\qquad V=2\pi m/\log 2.
\]
The band \(2^{L-2}<N\le2^{L-1}\) gives this same \(m\) throughout, has length \(\Theta(X^2)\), and satisfies \(N\le q/(64m)\). We construct an odd composite \(N\) in its interior, together with \(K=m^4\) distinct odd composite \(c\)'s coprime to \(N\), in \([X/(6C_1),X/C_1]\) for a fixed \(C_1=1000\). We use the same closed interval \(I=[3/4,1]\) at every denominator. [Native length convention and bounds](a-single-kloosterman-heat-coefficient-for-the-divisor-sum.md#exact-identity-and-rounding)

Put \(r=\lceil12\log_2 m\rceil\), and let \(P_0\) be the product of the first \(r\) primes at least five. By Bertrand's postulate even successive doubling locates these primes and the next prime \(p'\) below \(2^{O(r)}=\operatorname{poly}(m)\). Sieving this range suffices. Also \(\log P_0=O(r^2)\). List all \(2^r=\operatorname{poly}(m)\) divisors of \(P_0\) from their known factorizations. Some dyadic bin \([Y,2Y)\) contains at least \(2^r/O(1+r^2)>m^4\) of them. Choose the largest integer \(e\ge0\) with \(2Y3^e\le X/C_1\). For large \(L\) it exists and tends to infinity, since \(Y\le P_0=q^{o(1)}\). Each selected \(d\) from the bin gives a distinct \(c=3^e d\) in the required range. Their common multiple \(M=3^eP_0\) is \(q^{1/2+o(1)}\). The CRT conditions
\[
 N\equiv q/2\pmod M,\qquad N\equiv0\pmod {p'},\qquad N\equiv1\pmod2
\]
have period \(2Mp'=q^{1/2+o(1)}=o(X^2)\). There is therefore a solution in the middle half of the band, obtainable by integer division. It exceeds \(p'\) and is composite. Every \(c\) is coprime to \(N\), and \(2N\bar q\equiv1\bmod c\). These choices, including the output factorizations, take polynomial bit work in \(m\). Comparisons involving \(X\) use its rational square.

For a fixed \(c\), let \(t_h=\{(q/2)h/c\}\). Exactly when \(t_h\in[0,1/8]\), the offset \(s=1-2t_h\) belongs to \(I\), and it is the only admitted odd-address offset for that numerator. Because \(q/2\) is a unit and \(N\equiv q/2\bmod c\), the phase \(e(-Nh/c)=e(-t_h)\) then has argument between \(-\pi/4\) and zero. The number of such numerators is at least \(\varphi(c)/8-O(2^{r+1})\), by inclusion-exclusion on the distinct primes of \(c\). Further,
\[
 \frac{\varphi(c)}{c}\ge \prod_{j=1}^{r+1}\left(1-\frac1{j+1}\right)
  =\frac1{r+2}.
\]
Since \(c\asymp X\) and \(2^r=\operatorname{poly}(m)\), the count is \(\gg c/(r+2)\).

Write \(B_*=q^2/(24c^2 V^2)>0\). For \(s\in I\), the double-pole term of \(B_c/B_*\) is \(1+O(1/m)\). The absolute ratios of the simple-pole and constant terms are at most \(96/(\pi C_1^2)\) and \(c^2 V^2/q^2=o(1)\), respectively. The additional phase \(e(-Ns/q)\) has argument \(O(1/m)\). This leaves the real part of each admitted phased elementary summand at least \(B_*/2\) for large \(m\). The exact transformed point has height \(qV/[c^2(s^2+V^2)]\ge C_1^2/17\) for large \(m\). The ratio of the omitted modular contribution to \(B_*\) in absolute value is at most
\(24\sum_{\ell\ge1}\ell^2\exp(-2\pi\ell C_1^2/17)<1/100\). Thus the real part at each site also exceeds \(B_*/3\) for the full modular value. [Exact cusp expansion](gaussian-cusp-rows-with-prime-square-denominators.md#poisson-summation-on-the-odd-numerators)

After normalization each of these rows, elementary or full, has real part \(\gg X/[m(r+2)]\). Their sum with every weight equal to one therefore has real part \(\gg X m^3/(r+2)\gg X m^2\). With fixed \(D=6C_1\), the right-hand scale in (1) for \(K=m^4\) is \(O_{C_1}(m^4+X\log(2m)/m)=o(X)\). The construction supplies full factorizations, and all these distinct divisors of \(2N-q\) share the resonant frequency. The row sum counts sites with their indicated weights and any overlaps. Its magnitude proves failure of a uniform bound for arbitrary factored composite denominators. The complementary signed mass remains undetermined.
