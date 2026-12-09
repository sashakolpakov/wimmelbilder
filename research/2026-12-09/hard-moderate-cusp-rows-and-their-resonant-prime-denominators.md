# Hard moderate cusp rows and their resonant prime denominators

Let \(q=2^m\) for an integer \(m\ge12\), \(8m\le V\le16m\), \(0<N\le q/(64m)\) with \(N\) integral, \(t=2\pi V/q\), and \(X=\sqrt{q/m}\). Write \(e(s)=\exp(2\pi i s)\), \(A(\tau)=\sum_{n\ge1}\sigma_1(n)e(n\tau)\). At an integer denominator \(1\le c\le X\) choose an interval \(I\subset[-Cm,Cm]\) for a fixed \(C\). Its normalized hard row is
\[
 H_c(I)=\frac{2e^{tN}}q\sum_{h\bmod c}^{*}
        \sum_{\substack{a\in\mathbb Z\ {\rm odd}\\s=a-qh/c\in I}}
        e(-Na/q)\,A((a+iV)/q).
\]
The same interval is used for every reduced numerator at that denominator. Different rows may use different intervals, including intervals selected from \(N\). Either boundary convention works. The normalization is the one for which the full native reading differs from \(\sigma_1(N)\) by \(o(1)\) on its canonical length bands, where \(N\asymp q/m\) and \(V=2\pi m/\log 2\). [Native normalization](a-single-kloosterman-heat-coefficient-for-the-divisor-sum.md#exact-identity-and-rounding)

Separate \(A\) into the elementary expression
\[
 B_c(s)=\frac1{24}\left(1-\frac{q^2}{c^2(s+iV)^2}
                              -\frac{6iq}{\pi(s+iV)}\right)
\]
and its transformed positive Fourier indices. Denote the corresponding row contributions by \(H_c^{\rm pol}\) and \(H_c^{+}\), respectively. For each index \(\ell\ge1\), the latter summand in \(A\) is
\[
 \sigma_1(\ell)e(-\ell\bar h/c)\frac{q^2}{c^2(s+iV)^2}
                        e\!\left(-\frac{\ell q}{c^2(s+iV)}\right).
\]
The inverse is taken modulo \(c\), with the trivial character at \(c=1\). This is the weight-two cusp identity before any window approximation. [Transformation and signs](gaussian-cusp-rows-with-prime-square-denominators.md#poisson-summation-on-the-odd-numerators)

## All denominators, after removing the elementary term

Put \(D_c=q/(mc^2)\ge1\). Uniformly in the location and length of \(I\),
\[
 |H_c^{+}(I)|\ \ll_C\
 \tau(c)\log(2c)\,(q/m)^{1/4}D_c^{3/4} e^{-\kappa_C D_c} .
 \tag{1}
\]
Here \(\tau(c)\) counts positive divisors and \(\kappa_C>0\). To see the effect of a hard edge, set
\[
 s=2j+1-2\{(q/2)h/c\},\qquad j\in\mathbb Z .
\]
Only \(O_C(m)\) values of \(j\) occur. At each \(j\), any further interval restriction on \(s\) restricts the fractional part to an interval on a grid of modulus \(c'=c/\gcd(c,q/2)\). The interval indicator on this cyclic grid has normalized Fourier coefficient sum in absolute value \(O(\log(2c'))\). Its coefficient at a centered index \(v\ne0\) is bounded by \(O(1/|v|)\) by the geometric sum, and its constant coefficient has modulus at most one.

Since \(e(-Na/q)=e(-Nh/c)e(-Ns/q)\), completion of the two numerator characters gives ordinary complete Kloosterman sums with arguments \(N+v q/2,\ell\bmod c\), after choosing the Fourier sign and negating both arguments. Here \({\rm Kl}_c(u,v)=\sum_{h\bmod c}^{*} e((uh+v\bar h)/c)\). Each sum satisfies
\[
 |{\rm Kl}_c(N+v q/2,\ell)|\ll
 \tau(c)\sqrt{c\,\gcd(c,N+v q/2,\ell)}
 \le \tau(c)\sqrt{c\ell}
\]
with an absolute implied constant. Consequently the same bound with a factor \(O(\log(2c))\) controls every partial interval sum of the numerator characters at a fixed \(j,\ell\), including grouped ties of the fractional part. This uses the Weil bound and its composite-modulus extension. [Weil, *On some exponential sums*](https://doi.org/10.1073/pnas.34.5.204) · [Estermann, *On Kloosterman's sum*](https://doi.org/10.1112/S0025579300002187)

The smooth factor left after removing the numerator characters and \(\sigma_1(\ell)\) is
\[
 F_\ell(s)= e(-Ns/q)\frac{q^2}{c^2(s+iV)^2}
                   e\!\left(-\frac{\ell q}{c^2(s+iV)}\right).
\]
On \(I\) its modulus is at most \(q^2(cV)^{-2}e^{-2\pi\ell Y(s)}\), where \(Y(s)=qV/[c^2(s^2+V^2)]\ge c_C D_c\). Its logarithmic derivative has magnitude at most \(2\pi N/q+2/V+2\pi\ell Y(s)/V\). Thus on each block of \(s\)-length at most two the supremum plus total variation is \(O_C(q^2(cV)^{-2}e^{-\kappa_C\ell D_c})\), absorbing the extra \(\ell Y(s)\) into the exponential. Partial summation applies the completed interval bound to this factor. Summing \(O_C(m)\) blocks, multiplying by \(2e^{tN}/q=O(1/q)\), and summing \(\sigma_1(\ell)\sqrt\ell\le\ell^{5/2}\) against the exponential gives (1), with a smaller positive \(\kappa_C\) if necessary. In particular \(q/(mc^{3/2})=(q/m)^{1/4}D_c^{3/4}\).

For \(K=q^{o(1)}\) such intervals, even chosen from the input and weighted by complex coefficients of modulus at most one, the total nonconstant contribution on native length bands is at most \(N^{1/4+o(1)}\). This uses \(D_c\ge1\) and the elementary bound \(\tau(c)=c^{o(1)}\) as \(c\to\infty\). For every fixed \(\epsilon>0\), \(a+1\le p^{\epsilon a}\) for all sufficiently large primes \(p\) and integers \(a\ge0\), and the finitely many smaller primes cost a constant in \(\tau(c)\ll_\epsilon c^\epsilon\). Equation (1) is a magnitude estimate. Numerical evaluation of the complete sums at arbitrary composite moduli has a separate cost.

## The elementary term on a set of large odd primes

Suppose \(1\le D\le C'\sqrt m\) with fixed \(C'\), and choose any \(K\ge1\) distinct odd primes
\[
          X/D\le c\le X,\qquad c\nmid N .
\]
Then, for one hard interval \(I_c\) per prime,
\[
 \sum_c |H_c^{\rm pol}(I_c)|
   \ll_{C,C'} K(1+D^2)+\frac{XD}{m}\log(2K).
 \tag{2}
\]
Indeed \(k=ca-qh\) runs once through all odd integers coprime to \(c\) with \(s=k/c\in I_c\). For each \(k\), the numerator is \(h\equiv-\bar q k\bmod c\), and \(a=(k+qh)/c\) is odd. The fast character is \(e(N\bar q k/c)\). The remaining factor \((2e^{tN}/q)e(-Ns/q)B_c(s)\) has supremum plus total variation on the whole interval \(O_C((1+D_c)/m)\). For the supremum use \(|s+iV|\ge V\). Differentiation costs an additional \(O(1/m)\) relative to this upper bound and the interval length is \(O_C(m)\).

Let \(j_c\) be the nonzero centered representative of \(2N\bar q\bmod c\). On successive odd \(k\)'s, the geometric sum on any subinterval has modulus \(O(c/|j_c|)\). Removing the multiples of \(c\) changes the sum by \(O_C(1+m)\). Partial summation now gives the per-prime bound
\[
 |H_c^{\rm pol}(I_c)|\ll_C (1+D^2)+\frac{XD}{m|j_c|},
\]
since \(D_c=X^2/c^2\) and \(c(1+D_c)=c+X^2/c\le 2XD\).

Each signed resonance \(j\) belongs to at most \(O_{C'}(1)\) primes in this range. They divide the nonzero integer \(2N-jq\), of magnitude \(O(qX)\). It cannot vanish because \(0<2N<q\). For all sufficiently large \(m\), every such prime is at least \(\sqrt q/(C'm)>q^{2/5}\), so the product of four distinct ones would exceed \(q^{8/5}\), eventually larger than \(|2N-jq|\). Enlarging the constant handles the bounded values of \(m\). Ordering by \(|j_c|\) gives \(\sum_c 1/|j_c|\ll_{C'}\log(2K)\), which proves (2).

On native bands, if \(\log(2K)=O(m^{1/4}(\log m)^{3/4})\), both right-hand terms of (2) are \(o(\sqrt N)\). In particular, \(D\log(2K)/m=o(1)\) and \(X\asymp\sqrt N\). Adding (1) shows that even target-specific choices of these distinct coprime primes, intervals, and coefficients of modulus at most one yield total whole-row magnitude \(o(\sqrt N)\). When \(N\) is composite, \(N\) divided by its least prime factor is a proper divisor at least \(\sqrt N\). Consequently the baseline \(N+1\) plus the selected normalized rows differs from \(\sigma_1(N)\) by at least \(\sqrt N-o(\sqrt N)\). A supplied prime \(c\mid N\) may be checked by gcd. The elementary-term estimate (2) concerns this prime range and one interval per prime. Formula (1) alone leaves the elementary terms at general composite denominators unrestricted.
