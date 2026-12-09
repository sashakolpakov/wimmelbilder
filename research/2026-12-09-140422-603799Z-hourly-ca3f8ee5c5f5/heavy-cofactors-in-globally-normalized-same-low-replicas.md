# Heavy cofactors in globally normalized same-low replicas

Let \(n\) be odd, \(L=\lceil\log_2(2n)\rceil\ge8\), and suppose every prime divisor of \(n\) exceeds \((2L)^4\). Assume that \(n\) has at least two distinct prime divisors. Write \(D=p^e\parallel n\) for its whole prime-power factors and \(D_*\) for the largest. These factors are used in the proof, not supplied to an algorithm.

Put \(F_n(U)=\sum_{z^2=1\bmod n^2}e_{n^2}(Uz)\), where \(e_q(v)=\exp(2\pi i v/q)\). Consider the following single globally normalized positive law on triples:
\[
 u\in(\mathbb Z/n)^\times,\qquad J_1,J_2\in\mathbb Z/n,
 \qquad
 \Pr(u,J_1,J_2)\ \propto
 |F_n(u+nJ_1)|^{2m}|F_n(u+nJ_2)|^{2m}.                 \tag{1}
\]
The common low is not uniform under this law: its weight is the square of its one-replica normalizer. In particular, (1) does not divide by either low-dependent normalizer.

**Visibility theorem.** There is an integer power of two \(m\) in
\[
       4D_*^2\log(2L)\le m\le8D_*^2\log(2L)                       \tag{2}
\]
such that the least signed representative of \(2(J_1-J_2)\bmod n\) equals the fixed proper cofactor \(n/D_*\) with probability at least
\[
                              (2L)^{-90}.                         \tag{3}
\]
Here and below \(\log\) is natural. In fact every integer \(m\) in (2) has the stated visibility. A public menu containing the needed power is
\[
 \{2^j:0\le j\le2L+\lceil\log_2(8L)\rceil\}.                    \tag{4}
\]
It has \(O(L)\) entries, each of \(O(L)\) bits, on the original modulus \(n\). Trial removal of primes through \((2L)^4\), recognition of a remaining prime power, and the finitely many \(L<8\) inputs all have polynomial bit cost. This theorem proves visibility under the unit-low global law (1). It does not acquire that law or assert that restricting another source to unit lows is free.

The result is distinct from a law which first chooses a uniform unit low and then independently normalizes two conditional replicas. A source returning the full signed difference in (3) would give a verified factor by a gcd on the heavy event. If it returns only residues at small recording moduli, the same fixed cofactor contributes that much mass at every such modulus; residue collisions can add mass. Acquisition and any residue-list readout retain their own stated invoices.

The proof and its unit-grid normalization were developed with ROOT and the hidden-low replica acquisition reviewer. The local coordinate conventions are those of [binary equality powers](equality-powers-of-centered-digits-and-physical-differences.md) and [the intermediate undoubled source](undoubled-coarse-digits-at-intermediate-equality-powers.md).

## Exact factorization of the globally tilted law

For each whole \(D=p^e\parallel n\), put \(P=n/D\), and take the centered representative
\[
             r_D=[2P^{-2}u]_{\mathrm{signed},D}.
\]
It ranges over the integers in \([-(D-1)/2,(D-1)/2]\) coprime to \(p\). In particular, unit low means \(p\nmid r_D\), not merely \(D\nmid r_D\). For each replica choose the unique centered \(x_D\) or \(y_D\) satisfying
\[
 2P^{-2}(u+nJ_1)\equiv r_D+D x_D\pmod{D^2},\qquad
 2P^{-2}(u+nJ_2)\equiv r_D+D y_D\pmod{D^2}.                       \tag{5}
\]
The change from \((u,J_1,J_2)\) to all these local triples is bijective by CRT. The two roots at each odd prime power give, after dropping a common factor independent of the triple,
\[
 w_D(r,x)=\cos^{2m}\!\left(\frac{\pi(x+r/D)}D\right),\qquad
 A_D=\sum_{\substack{|r|\le(D-1)/2\\p\nmid r}}
          \left(\sum_{|x|\le(D-1)/2}w_D(r,x)\right)^2.             \tag{6}
\]
Thus (1) is exactly the product of independent local laws with probability
\(w_D(r,x)w_D(r,y)/A_D\). The factors \(4^{2m}\) from the two local amplitudes cancel in normalization. No local normalizer is replaced by its average.

For ordinary integers define
\[
 H_i=\sum_{D\parallel n}P^2(r_D+D x_{D,i}),\qquad
 G_i=(H_i-2u)/n,
 \quad x_{D,1}=x_D,\ x_{D,2}=y_D.
\]
The quotients are integral and \(G_i\equiv2J_i\pmod n\). In particular,
\[
          G_1-G_2=\sum_{D\parallel n}(n/D)(x_D-y_D).               \tag{7}
\]
If all components agree except \(x_{D_*}=0,y_{D_*}=-1\), (7) is the ordinary integer \(n/D_*\). It is less than \(n/2\), so no final signed wrap changes it.

## Disagreement after global low tilting

Fix a whole \(D\ge9\), put \(\alpha=m/D^2\ge1\), and write \(\eta=r/D\). Use the reference pair weight
\[
                        S_0=\cos^{4m}(\pi/D^2).
\]
The two allowed unit rows \(r=\pm1\), with \(x=y=0\), contribute \(2S_0\). This reference is important when \(m/D^4\) is large: the raw normalizer may then be very small.

For \(|z|\le\pi/3\), \(\log\cos z\ge-z^2\), and for \(|z|<\pi/2\), \(\log\cos z\le-z^2/2\). Let \(R=D/(16\sqrt\alpha)\). If \(R\ge1\), at least \(2R/3\) signed integers with \(1\le|r|\le R\) are units modulo \(p\): among \(1,\ldots,\lfloor R\rfloor\), at most a third are multiples of \(p\). Their pair weights obey
\[
 \frac{w_D(r,0)^2}{S_0}\ge w_D(r,0)^2
       \ge e^{-4\pi^2\alpha r^2/D^2}\ge e^{-\pi^2/64}>3/4.
\]
For \(R<1\) retain the two reference rows. In both cases,
\[
                      A_D/S_0\ge\frac{1+D/\sqrt\alpha}{64}.        \tag{8}
\]

For \(x\ne y\), set \(Q=(x+\eta)^2+(y+\eta)^2\). Then \(Q\ge1/2\). The same cosine inequalities give
\[
 \begin{aligned}
 \frac{w_D(r,x)w_D(r,y)}{S_0}
 &\le \exp(-\pi^2\alpha Q+4\pi^2\alpha/D^2)\\
 &\le e^{-3\pi^2\alpha/16}\exp(-\pi^2\alpha Q/2),
 \end{aligned}                                                     \tag{9}
\]
where \(D\ge9\) ensures \(1/4-4/D^2\ge3/16\).

For \(|\eta|\le1/2\) and \(\beta\ge1\),
\[
 \sum_{x\in\mathbb Z}e^{-\beta(x+\eta)^2}
 \le e^{-\beta\eta^2}
       \left(1+2\sum_{k\ge1}e^{-\beta k(k-1)}\right)
 \le4e^{-\beta\eta^2}.
\]
Apply this with \(\beta=\pi^2\alpha/2\), square, and sum the centered \(r\)'s, allowing nonunits for an upper bound. The usual integral comparison for a decreasing Gaussian gives
\[
 \sum_r\sum_{x,y\in\mathbb Z}
       e^{-\pi^2\alpha((x+r/D)^2+(y+r/D)^2)/2}
 \le16\left(1+\frac{D}{\sqrt\alpha}\right).                         \tag{10}
\]
Combining (8)–(10) proves the uniform local estimate
\[
 \Pr_D(x\ne y)
    \le1024e^{-3\pi^2\alpha/16}\le1024e^{-\alpha}.                 \tag{11}
\]
This remains valid for arbitrarily small whole factors relative to \(\sqrt m\). The potentially large factor \(S_0^{-1}\) was paid inside (9), rather than omitted by assuming a polynomial raw normalizer.

## A visible adjacent switch at the largest component

Now take \(D=D_*\) and \(\alpha=m/D^2\) in the interval from (2). Consider positive unit rows in
\[
 \frac D2-\frac{D}{4\sqrt\alpha}
       \le r\le
 \frac D2-\frac{D}{8\sqrt\alpha}.                                 \tag{12}
\]
The interval has length \(W=D/(8\sqrt\alpha)\). The roughness assumption, \(L\ge8\), and \(\alpha\le8\log(2L)\) ensure \(D\ge96\sqrt\alpha\), so \(W\ge12\) and (12) lies within the centered integer grid. An arbitrary interval of length \(W\) contains at least
\(W(1-1/p)-2\ge W/2\) units modulo \(p\). Thus (12) contains at least \(D/(16\sqrt\alpha)\) allowed rows.

For each such row set \(x=0,y=-1\). With \(\delta=1/2-r/D\), one has
\[
 (r/D)^2+(r/D-1)^2=\tfrac12+2\delta^2
                         \le\tfrac12+\frac1{8\alpha}.
\]
Both cosine arguments have modulus at most \(3\pi/(4D)\), so
\[
                    w_D(r,0)w_D(r,-1)
                       \ge e^{-\pi^2\alpha-\pi^2/4}.               \tag{13}
\]
For an upper bound on \(A_D\), the Gaussian argument of (10), now with exponent \(\pi^2\alpha\), gives
\[
                    A_D\le16(1+D/\sqrt\alpha)
                           \le32D/\sqrt\alpha.                    \tag{14}
\]
Consequently the particular oriented event in (12)–(13) has local probability at least
\[
                         \frac{e^{-\pi^2\alpha-\pi^2/4}}{512}.    \tag{15}
\]
There is no need to assume that the two conditional probabilities at a fixed low are equal. Their product is the weight used in (13), and the entire low distribution has already been included in \(A_D\).

Every other whole component has \(m/D^2\ge4\log(2L)\). By (11), its disagreement probability is at most \(1024(2L)^{-4}\le1/(8L)\), using \(L\ge8\). There are fewer than \(L\) components. Their simultaneous agreement therefore has probability at least \(7/8\), independently of the event at \(D_*\).

Finally \(\alpha\le8\log(2L)\), \(\pi^2<10\), and
\(512e^{\pi^2/4}<(2L)^4\) for \(L\ge8\). The product of (15) and \(7/8\) is therefore at least \((2L)^{-90}\), with room in the exponent. Equation (7) proves (3).

## What is and is not acquired

The power menu (4) uses no factor information and no modulus inflation. The witness is a cofactor of the same rough input at a single menu entry, under a single globally normalized, unit-low two-replica law. Every step above is a finite sum or an inequality on that law, and holds for arbitrary exponents in the prime factorization.

This removes a per-low normalization requirement from the visibility statement. It does not evaluate the global normalizer, sample its low marginal, or contract the two-replica kernel at binary power. In particular, a draw of a uniform low followed by two independently normalized replicas is a different distribution. Also, powering the one-copy physical difference law gives different weights from first powering each replica and then taking their difference. None of those source substitutions is used in this proof.
